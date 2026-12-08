"""Measure and audit same-policy TLS transfers for two matched topologies."""

import argparse
import json
from functools import partial
from itertools import combinations
from math import comb
from pathlib import Path

from access import mask, qualified
from connected import certify_layout
from signing_lab import coefficients
from three_edge_path import three_edge_path_layout
from topology import Overlaps, anchor, converging_star_layout, directed_path_three_layout, forest_layout, pair
from transport_lab import measure_transfers
from two_edge_path import two_edge_path_layout
from verify_revision import verify_exchange


def short_path_layout(model, *, seed):
    construct = {2: two_edge_path_layout, 3: three_edge_path_layout}.get(len(model.arcs), directed_path_three_layout)
    return construct(model, seed=seed)


def topology(n, k, name):
    if name == "path":
        return Overlaps(n, tuple((i, i + 1) for i in range(k))), directed_path_three_layout
    if name == "converging_star":
        return Overlaps(n, tuple((i, 0) for i in range(1, k + 1))), converging_star_layout
    raise ValueError(f"unexpected topology {name}")


def configure_case(n, k, name, seed, direction, *, fixed_path=False):
    final, build = topology(n, k, name)
    if name == "path" and fixed_path:
        build = short_path_layout
    prior = Overlaps(n, final.arcs[:-1])
    tail, head = final.arcs[-1]
    withdrawn = tuple(sorted((*pair(tail), anchor(head), 3 * (k + 1))))
    stable = (*pair(0), *pair(1))
    initial_masks, final_masks = (tuple(map(mask, policy.domains)) for policy in (prior, final))
    if not (qualified(mask(withdrawn), initial_masks) and not qualified(mask(withdrawn), final_masks)
            and qualified(mask(stable), initial_masks) and qualified(mask(stable), final_masks)):
        raise ValueError("the transition does not withdraw the designated quartet")
    if direction == "add":
        before, after, source_quorum, destination_quorum = prior, final, withdrawn, stable
    elif direction == "remove":
        before, after, source_quorum, destination_quorum = final, prior, stable, withdrawn
    else:
        raise ValueError("unexpected transition direction")
    layouts = {}
    for label, layout in (("forest", forest_layout), ("three", build)):
        source = layout(before, seed=seed)
        destination = layout(after, seed=seed + 31)
        src_weights = coefficients(source, source_quorum)
        dst_weights = coefficients(destination, destination_quorum)
        tightened = destination if direction == "add" else source
        if src_weights is None or dst_weights is None or coefficients(tightened, withdrawn) is not None:
            raise ValueError("a layout disagrees with the transition policy")
        if any(len(destination.rows[party]) != 1 for site in range(n // 3) if site not in after.touched
               for party in (*pair(site), anchor(site))):
            raise ValueError("destination layout changed an exterior width")
        layouts[label] = source, destination, src_weights, dst_weights
    return layouts, source_quorum, destination_quorum


def verify(record):
    n, k, seed = (record[field] for field in ("participants", "added_domains", "seed"))
    fixed_path = record.get("fixed_path", False)
    if not isinstance(fixed_path, bool):
        raise ValueError("the path construction flag must be boolean")
    forbidden = (n // 3 + k) * (n - 3) - k
    if record["forbidden_quartets"] != forbidden or record["authorized_quartets"] != comb(n, 4) - forbidden:
        raise ValueError("incorrect matched policy counts")
    results = {}
    for name, data in record["topologies"].items():
        policy, _ = topology(n, k, name)
        domains = tuple(map(mask, policy.domains))
        if sum(not qualified(mask(q), domains) for q in combinations(range(n), 4)) != forbidden:
            raise ValueError("enumerated policy count differs")
        if data["tls"] != "TLS 1.3":
            raise ValueError("expected TLS 1.3")
        configs = {direction: configure_case(n, k, name, seed, direction, fixed_path=fixed_path)
                   for direction in ("add", "remove")}
        withdrawn = configs["add"][1]
        cells = {}
        for row in data["records"]:
            layouts, original, replacement = configs[row["direction"]]
            source, destination, _, _ = layouts[row["layout"]]
            if (tuple(row["old_quorum"]), tuple(row["new_quorum"])) != (original, replacement):
                raise ValueError("recorded quorums disagree with the transition")
            verify_exchange(row, source, destination, original, replacement, withdrawn)
            key = (row["direction"], row["batch"], row["layout"])
            if key in cells:
                raise ValueError("duplicate measurement")
            cells[key] = row
        expected = {(direction, batch, label) for label in ("forest", "three")
                    for direction, batches in (("add", record["batches"]), ("remove", (1,))) for batch in batches}
        if set(cells) != expected:
            raise ValueError("measurement grid is incomplete")
        for direction, batch, label in cells:
            if cells[direction, batch, label]["common_handshake_bytes"] != cells[direction, batch, "forest"]["common_handshake_bytes"]:
                raise ValueError("setup costs differ within a topology")
        results[name] = cells
    if set(results) != {"path", "converging_star"}:
        raise ValueError("both matched policies must be measured")
    return results


def check_reported_lines(results, path):
    text = path.read_text()
    names = {"path": "Path", "converging_star": "Converging star"}
    methods = {"forest": "Direct forest", "three": "Peak three"}
    for topology_name, entries in results.items():
        for method in methods:
            row = entries["add", 32, method]
            totals = row["tls_to_recipients_bytes"] + row["tls_ack_bytes"]
            cold = totals + row["common_handshake_bytes"]
            line = (f"{names[topology_name]} & {methods[method]} & {row['symbols']} & "
                    f"{row['peak_symbols_per_key']} & {totals:,} & {cold:,}")
            if line not in text:
                raise ValueError(f"paper omits measured row: {line}")


def audit_destination_ranks(record):
    n, k, seed = (record[field] for field in ("participants", "added_domains", "seed"))
    for name in record["topologies"]:
        policy, _ = topology(n, k, name)
        configs, _, _ = configure_case(n, k, name, seed, "add", fixed_path=record.get("fixed_path", False))
        for label, (_, destination, _, _) in configs.items():
            checked = certify_layout(destination, policy.domains)
            print(name, label, checked, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=48)
    parser.add_argument("--k", type=int, default=3)
    parser.add_argument("--batches", nargs="+", type=int, default=(1, 32))
    parser.add_argument("--repetitions", type=int, default=11)
    parser.add_argument("--seed", type=int, default=270)
    parser.add_argument("--paper", type=Path, help="also verify the paper's 48-participant table")
    parser.add_argument("--matrix-audit", action="store_true", help="also exhaust destination coalitions through size four")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path)
    action.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        record = json.loads(args.verify.read_text())
        result = verify(record)
        if args.paper:
            if record["participants"] != 48 or record["added_domains"] != 3:
                parser.error("the table uses 48 participants and three added domains")
            check_reported_lines(result, args.paper)
        if args.matrix_audit:
            audit_destination_ranks(record)
        print("Matched policies, destination rows, TLS accounting and signature checks verified.")
        return
    if args.paper or args.matrix_audit:
        parser.error("--paper and --matrix-audit require --verify")
    if args.k < 2 or args.n < 3 * (args.k + 1) + 6 or args.n % 3 or args.n >= 2**16:
        parser.error("need two or more added domains and two intact exterior sites")
    if any(not 0 < batch < 2**16 for batch in args.batches) or args.repetitions < 1:
        parser.error("use positive batches and repetition count")
    batches = sorted(set(args.batches))
    results = {}
    for name in ("path", "converging_star"):
        configure = partial(configure_case, args.n, args.k, name, args.seed, fixed_path=True)
        results[name] = measure_transfers(args.n, batches, args.repetitions, "tcp", args.seed, configure)
    forbidden = (args.n // 3 + args.k) * (args.n - 3) - args.k
    record = {"participants": args.n, "added_domains": args.k, "seed": args.seed, "batches": batches, "fixed_path": True,
              "forbidden_quartets": forbidden, "authorized_quartets": comb(args.n, 4) - forbidden, "topologies": results}
    verify(record)
    args.output.write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
