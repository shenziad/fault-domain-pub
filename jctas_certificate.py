"""Certify the JCTAS representation of the two four-edge policies.

The compartments are exactly the manuscript's three-person fault domains.
Simple regions are the nonempty membership atoms induced by those domains.
No participant-level compartment is added.
"""

import argparse
import base64
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import struct
import zlib

from topology import Overlaps


N = 48
TOPOLOGIES = {
    "four_edge_path": tuple((i, i + 1) for i in range(4)),
    "four_source_converging_star": tuple((i, 0) for i in range(1, 5)),
}


def participant_name(member):
    return f"{'abc'[member % 3]}{member // 3}"


def domain_records(n, arcs):
    records = []
    for site in range(n // 3):
        members = (3 * site, 3 * site + 1, 3 * site + 2)
        records.append({"name": f"site_{site}", "members": list(members)})
    for source, destination in arcs:
        members = (3 * source, 3 * source + 1, 3 * destination + 2)
        records.append({"name": f"edge_{source}_{destination}", "members": list(members)})
    return records


def membership_atoms(n, domains):
    membership = defaultdict(list)
    for member in range(n):
        signature = tuple(i for i, domain in enumerate(domains) if member in domain)
        membership[signature].append(member)
    atoms = sorted(membership.items(), key=lambda item: item[1])
    atom_of = [None] * n
    records = []
    for index, (signature, members) in enumerate(atoms):
        for member in members:
            atom_of[member] = index
        records.append({
            "index": index,
            "members": members,
            "member_names": [participant_name(member) for member in members],
            "domain_indices": list(signature),
        })
    if any(index is None for index in atom_of):
        raise ValueError("the atom partition omitted a participant")
    return records, tuple(atom_of)


def member_mask(group):
    value = 0
    for member in group:
        value |= 1 << member
    return value


def atom_mask(group, atom_of):
    value = 0
    for member in group:
        value |= 1 << atom_of[member]
    return value


def is_forbidden_quartet(group_mask, domain_masks):
    return any(group_mask & domain == domain for domain in domain_masks)


def q_table(n, atoms, atom_of, domain_masks):
    count = len(atoms)
    entries = 1 << count
    best = bytearray(entries)
    minimal_authorized = 0
    digest = sha256()

    for quartet in combinations(range(n), 4):
        group = member_mask(quartet)
        if is_forbidden_quartet(group, domain_masks):
            continue
        minimal_authorized += 1
        digest.update(struct.pack("<Q", group))
        multiplicities = Counter(atom_of[member] for member in quartet)
        items = tuple(multiplicities.items())
        for selection in range(1 << len(items)):
            support = 0
            weight = 0
            for bit, (index, multiplicity) in enumerate(items):
                if selection & 1 << bit:
                    support |= 1 << index
                    weight += multiplicity
            if weight > best[support]:
                best[support] = weight

    for bit in range(count):
        step = 1 << bit
        for start in range(0, entries, 2 * step):
            stop = start + step
            for lower in range(start, stop):
                upper = lower + step
                if best[lower] > best[upper]:
                    best[upper] = best[lower]

    full = entries - 1
    values = bytearray(entries)
    for region in range(entries):
        values[region] = 4 - best[full ^ region]
    if values[0] != 0 or values[full] != 4:
        raise ValueError("unexpected empty or full-region threshold")
    return values, minimal_authorized, digest.hexdigest()


def maximal_unauthorized(n, domain_masks, atom_of, q_values, full_region):
    forbidden = set()
    for quartet in combinations(range(n), 4):
        group = member_mask(quartet)
        if is_forbidden_quartet(group, domain_masks):
            forbidden.add(group)

    five_sets_checked = 0
    for group in combinations(range(n), 5):
        mask = member_mask(group)
        if all(mask ^ (1 << member) in forbidden for member in group):
            raise ValueError("a five-set contains no minimal authorized quartet")
        five_sets_checked += 1

    maxima = []
    for triple in combinations(range(n), 3):
        group = member_mask(triple)
        if all(group | (1 << member) not in forbidden for member in range(n)
               if not group & 1 << member):
            maxima.append((group, full_region, 3, q_values[full_region]))
    for group in sorted(forbidden):
        containing = next(domain for domain in domain_masks if group & domain == domain)
        separator = full_region ^ atom_mask(
            (member for member in range(n) if containing & 1 << member), atom_of)
        inside = sum(bool(group & 1 << member) and bool(separator & 1 << atom_of[member])
                     for member in range(n))
        maxima.append((group, separator, inside, q_values[separator]))

    maxima.sort()
    for _, _, inside, threshold in maxima:
        if inside >= threshold:
            raise ValueError("a maximal unauthorized set was not separated")
    packed = b"".join(struct.pack("<QIBB", *entry) for entry in maxima)
    return maxima, packed, five_sets_checked, len(forbidden)


def atom_count_test(n, domain_masks, atom_of):
    decisions = {}
    mixed = 0
    checked = 0
    for size in range(5):
        for group in combinations(range(n), size):
            counts = bytearray(max(atom_of) + 1)
            for member in group:
                counts[atom_of[member]] += 1
            authorized = size == 4 and not is_forbidden_quartet(member_mask(group), domain_masks)
            key = bytes(counts)
            if key in decisions and decisions[key] != authorized:
                mixed += 1
            decisions[key] = authorized
            checked += 1
    return checked, mixed, len(decisions)


def encode_dense(data):
    compressed = zlib.compress(bytes(data), level=9)
    return {
        "encoding": "zlib+base64",
        "uncompressed_bytes": len(data),
        "compressed_bytes": len(compressed),
        "sha256": sha256(data).hexdigest(),
        "data": base64.b64encode(compressed).decode("ascii"),
    }


def build_topology(name, arcs):
    model = Overlaps(N, arcs)
    records = domain_records(N, arcs)
    domains = tuple(tuple(record["members"]) for record in records)
    if set(domains) != set(model.domains):
        raise ValueError("the named domains disagree with the topology model")
    domain_masks = tuple(member_mask(domain) for domain in domains)
    atoms, atom_of = membership_atoms(N, domains)
    if any(len(atom["members"]) not in (1, 2, 3) for atom in atoms):
        raise ValueError("unexpected member atom size")
    domain_atom_masks = []
    for domain in domains:
        support = atom_mask(domain, atom_of)
        members = {member for atom in atoms if support & 1 << atom["index"]
                   for member in atom["members"]}
        if members != set(domain):
            raise ValueError("a fault domain is not a union of membership atoms")
        domain_atom_masks.append(support)

    q_values, authorized_count, authorized_hash = q_table(
        N, atoms, atom_of, domain_masks)
    full = (1 << len(atoms)) - 1
    maxima, packed_maxima, five_checked, forbidden_count = maximal_unauthorized(
        N, domain_masks, atom_of, q_values, full)
    checked, mixed, vectors = atom_count_test(N, domain_masks, atom_of)
    if mixed:
        raise ValueError("equal atom-count vectors received different decisions")

    thresholds = [{"region_atom_mask": full, "threshold": 4, "kind": "all_members"}]
    for record, support in zip(records, domain_atom_masks, strict=True):
        region = full ^ support
        if q_values[region] != 2:
            raise ValueError("a domain complement does not have q=2")
        thresholds.append({
            "region_atom_mask": region,
            "threshold": 2,
            "kind": "fault_domain_complement",
            "excluded_domain": record["name"],
        })

    histogram = Counter(q_values[1:])
    maxima_by_size = Counter(group.bit_count() for group, _, _, _ in maxima)
    separator_kinds = Counter("all_members" if separator == full else "fault_domain_complement"
                              for _, separator, _, _ in maxima)

    return {
        "name": name,
        "participants": N,
        "arcs": [list(arc) for arc in arcs],
        "fault_domains": records,
        "member_atoms": atoms,
        "atom_sizes": {str(key): value for key, value in
                       sorted(Counter(len(atom["members"]) for atom in atoms).items())},
        "atom_count": len(atoms),
        "allowed_nonempty_regions": (1 << len(atoms)) - 1,
        "minimal_authorized_quartets": authorized_count,
        "minimal_authorized_sha256_u64le": authorized_hash,
        "forbidden_quartets": forbidden_count,
        "five_sets_checked": five_checked,
        "atom_count_test": {
            "coalitions_through_size_four": checked,
            "distinct_atom_count_vectors": vectors,
            "mixed_authorization_vectors": mixed,
        },
        "q_definition": "q(R)=min_A |A intersect R| over minimal authorized quartets A",
        "q_region_order": "byte at index r is q(R_r), where bit i of r selects member atom i",
        "q_histogram_nonempty_regions": {str(key): value for key, value in sorted(histogram.items())},
        "q_by_region": encode_dense(q_values),
        "maximal_unauthorized": {
            "count": len(maxima),
            "by_size": {str(key): value for key, value in sorted(maxima_by_size.items())},
            "separator_kinds": dict(sorted(separator_kinds.items())),
            "record_format": "u64 participant mask, u32 separator atom mask, u8 intersection, u8 q",
            "records": encode_dense(packed_maxima),
        },
        "exact_jctas_thresholds": thresholds,
        "representation_verified": True,
    }


def build_certificate():
    return {
        "description": "JCTAS test on the manuscript's actual fault-domain membership atoms",
        "participants_are_not_added_as_compartments": True,
        "jctas_source": "Selcuk--Yilmaz, Joint Compartmented Threshold Access Structures, Section 2",
        "region_model": "every allowed region is a nonempty union of nonempty membership atoms",
        "topologies": {name: build_topology(name, arcs) for name, arcs in TOPOLOGIES.items()},
    }


def verify_dense(record):
    packed = zlib.decompress(base64.b64decode(record["data"]))
    if (len(packed) != record["uncompressed_bytes"]
            or sha256(packed).hexdigest() != record["sha256"]):
        raise ValueError("a compressed certificate block is corrupt")
    return packed


def verify(record):
    for topology in record["topologies"].values():
        q_values = verify_dense(topology["q_by_region"])
        maxima = verify_dense(topology["maximal_unauthorized"]["records"])
        if len(q_values) != 1 << topology["atom_count"]:
            raise ValueError("the q table has the wrong length")
        if len(maxima) != 14 * topology["maximal_unauthorized"]["count"]:
            raise ValueError("the maximal-unauthorized table has the wrong length")
    expected = build_certificate()
    if record != expected:
        raise ValueError("the archived JCTAS certificate differs from a fresh derivation")
    return record


def print_summary(record):
    for name, topology in record["topologies"].items():
        print(name)
        print("  atoms / regions:", topology["atom_count"], topology["allowed_nonempty_regions"])
        print("  minimal authorized / forbidden quartets:",
              topology["minimal_authorized_quartets"], topology["forbidden_quartets"])
        print("  q histogram:", topology["q_histogram_nonempty_regions"])
        print("  maximal unauthorized:", topology["maximal_unauthorized"]["by_size"])
        print("  equal-count mixed decisions:",
              topology["atom_count_test"]["mixed_authorization_vectors"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path)
    action.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        record = json.loads(args.verify.read_text())
        verify(record)
    else:
        record = build_certificate()
        args.output.write_text(json.dumps(record, indent=2) + "\n")
    print_summary(record)


if __name__ == "__main__":
    main()
