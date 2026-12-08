"""Check all archived JCTAS region thresholds by their small complements."""

import argparse
import base64
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import struct
import zlib

from verify_r5_foundations import ROOT


N = 48
ARCS = {"four_edge_path": tuple((i, i + 1) for i in range(4)),
        "four_source_converging_star": tuple((i, 0) for i in range(1, 5))}


def bitmask(group):
    return sum(1 << member for member in group)


def unpack(payload):
    compressed = base64.b64decode(payload["data"], validate=True)
    data = zlib.decompress(compressed)
    if (len(compressed), len(data), sha256(data).hexdigest()) != (
        payload["compressed_bytes"], payload["uncompressed_bytes"], payload["sha256"]
    ):
        raise ValueError("corrupt packed certificate")
    return data


def check(name, record):
    sites = [(3*i, 3*i+1, 3*i+2) for i in range(N // 3)]
    added = [(3*i, 3*i+1, 3*j+2) for i, j in ARCS[name]]
    domains = tuple(map(bitmask, (*sites, *added)))
    if (record["participants"], tuple(map(tuple, record["arcs"]))) != (N, ARCS[name]):
        raise ValueError("wrong topology")
    if [list(d) for d in (*sites, *added)] != [v["members"] for v in record["fault_domains"]]:
        raise ValueError("wrong domain members")
    unaffected = len(sites) - len({i for edge in ARCS[name] for i in edge})
    if unaffected < 4:
        raise ValueError("need exterior sites for the safe-triple extension argument")
    atoms = defaultdict(list)
    for i in range(N):
        incident = tuple(j for j, d in enumerate(domains) if d & 1 << i)
        atoms[incident].append(i)
    atom_records = record["member_atoms"]
    if list(atoms.items()) != [(tuple(v["domain_indices"]), v["members"]) for v in atom_records]:
        raise ValueError("membership atoms differ from the actual fault domains")
    atom_masks = tuple(map(bitmask, atoms.values()))
    atom_sizes = tuple(map(int.bit_count, atom_masks))
    full = (1 << len(atom_sizes)) - 1
    q_table = unpack(record["q_by_region"])
    if len(q_table) != full + 1 or record["allowed_nonempty_regions"] != full:
        raise ValueError("wrong number of region masks")
    sizes = bytearray(full + 1)
    members = {0: 0}
    counts = Counter()
    for outside in range(full + 1):
        head = outside & -outside
        size = 0
        if head:
            index = head.bit_length() - 1
            rest = outside ^ head
            size = sizes[rest] + atom_sizes[index]
            if size <= 4:
                members[outside] = members[rest] | atom_masks[index]
        sizes[outside] = size
        if size <= 2:
            expected = 4 - size
        elif size <= 4:
            contains_domain = any(members[outside] & d == d for d in domains)
            expected = 4 - size + int(contains_domain)
        else:
            expected = 0
        region = full ^ outside
        if q_table[region] != expected:
            raise ValueError(f"wrong threshold for {name} region {region}")
        if region:
            counts[expected] += 1
    if {str(key): val for key, val in counts.items()} != record["q_histogram_nonempty_regions"]:
        raise ValueError("incorrect q histogram")
    thresholds = {(full, 4)}
    for d in domains:
        excluded = bitmask(i for i, atom in enumerate(atom_masks) if atom & d)
        if any(atom & d and atom & d != atom for atom in atom_masks):
            raise ValueError("a domain cuts a membership atom")
        thresholds.add((full ^ excluded, 2))
    entries = record["exact_jctas_thresholds"]
    if thresholds != {(x["region_atom_mask"], x["threshold"]) for x in entries}:
        raise ValueError("incorrect JCTAS representation")
    if any(q_table[region] != value for region, value in thresholds):
        raise ValueError("a proposed threshold is outside the verified region table")

    boundary = {bitmask(group) for group in combinations(range(N), 3)
                if all((bitmask(group) & d).bit_count() <= 1 for d in domains)}
    authorized = 0
    digest = sha256()
    bad_fours = 0
    for group in combinations(range(N), 4):
        s = bitmask(group)
        if any(s & d == d for d in domains):
            boundary.add(s)
            bad_fours += 1
        else:
            authorized += 1
            digest.update(struct.pack("<Q", s))
    if (authorized, bad_fours, digest.hexdigest()) != (
        record["minimal_authorized_quartets"], record["forbidden_quartets"],
        record["minimal_authorized_sha256_u64le"]
    ):
        raise ValueError("policy does not match the archived authorization count")
    seen = set()
    packed = unpack(record["maximal_unauthorized"]["records"])
    for s, region, inside, threshold in struct.iter_unpack("<QIBB", packed):
        selected = bitmask(i for j, atom in enumerate(atoms.values()) if region & 1 << j for i in atom)
        if s in seen or not 0 < region <= full or inside != (s & selected).bit_count():
            raise ValueError("incorrect separator encoding")
        if threshold != q_table[region] or inside >= threshold:
            raise ValueError("a separator does not reject its coalition")
        seen.add(s)
    if seen != boundary or len(seen) != record["maximal_unauthorized"]["count"]:
        raise ValueError("the maximal unauthorized boundary differs")
    return {"nonempty_regions": full, "authorized_quartets": authorized,
            "maximal_unauthorized_by_size": dict(sorted(Counter(s.bit_count() for s in boundary).items())),
            "histogram": dict(sorted(counts.items()))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.loads((args.root / "results/jctas_four_edge.json").read_text())
    if report["participants_are_not_added_as_compartments"] is not True:
        raise ValueError("the record has participant-level compartments")
    text = json.dumps({name: check(name, report["topologies"][name]) for name in ARCS}, indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")
