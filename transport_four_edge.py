"""Compare four-edge path destinations at the same policy and cap over TLS/TCP."""

import argparse
import json
from itertools import combinations
from math import comb
from pathlib import Path

from access import mask, qualified
from connected import certify_layout
from four_edge_path import four_edge_path_layout
from signing_lab import coefficients
from three_edge_path import three_edge_path_layout
from topology import Overlaps, directed_path_three_layout
from transport_lab import measure_transfers
from verify_revision import verify_exchange


ARCS = tuple((i, i + 1) for i in range(4))
QUORUM = (0, 1, 3, 4)
WITHDRAWN = (9, 10, 14, 15)
DESTINATIONS = {"affine": directed_path_three_layout, "optimal": four_edge_path_layout}
DISPLAY_NAMES = {"affine": "Affine masks", "optimal": "39-row core"}


def configure(n, seed):
    old = Overlaps(n, ARCS[:-1])
    new = Overlaps(n, ARCS)
    source = three_edge_path_layout(old, seed=seed)
    source_plan = coefficients(source, QUORUM)
    if source_plan is None or coefficients(source, WITHDRAWN) is None:
        raise ValueError("old layout disagrees with the transition quorums")
    layouts = {}
    for method, build in DESTINATIONS.items():
        destination = build(new, seed=seed + 31)
        destination_plan = coefficients(destination, QUORUM)
        widths = list(map(len, destination.rows))
        extra = 28 if method == "affine" else 24
        if (sum(widths), max(widths)) != (n + extra, 3) or any(w != 1 for w in widths[15:]):
            raise ValueError(f"unexpected storage cost for {method}")
        if destination_plan is None or coefficients(destination, WITHDRAWN) is not None:
            raise ValueError(f"new layout disagrees with the transition quorums for {method}")
        layouts[method] = source, destination, source_plan, destination_plan
    return layouts


def verify(record, *, matrix_audit=False):
    n, seed = record["participants"], record["seed"]
    if record["added_domains"] != len(ARCS):
        raise ValueError("expected a four-edge destination")
    old = Overlaps(n, ARCS[:-1])
    new = Overlaps(n, ARCS)
    initial, final = (tuple(map(mask, policy.domains)) for policy in (old, new))
    withdrawn = forbidden = 0
    for quartet in combinations(range(n), 4):
        group = mask(quartet)
        if qualified(group, final):
            if not qualified(group, initial):
                raise ValueError("tightening authorizes a new quartet")
        else:
            forbidden += 1
            withdrawn += qualified(group, initial)
    if (record["forbidden_quartets"], record["authorized_quartets"], record["withdrawn_quartets"]) != (
            forbidden, comb(n, 4) - forbidden, withdrawn):
        raise ValueError("quartet counts differ from the policy")
    if record["transport"] != "tcp" or record["tls"] != "TLS 1.3":
        raise ValueError("expected TLS 1.3 over TCP")

    layouts = configure(n, seed)
    cells = {}
    for row in record["records"]:
        label = row["layout"]
        if label in cells or row["direction"] != "add" or row["batch"] != record["keys"]:
            raise ValueError("unexpected measurement cell")
        if (tuple(row["old_quorum"]), tuple(row["new_quorum"])) != (QUORUM, QUORUM):
            raise ValueError("recorded quorums differ")
        if len(row["draws"]) != record["repetitions"]:
            raise ValueError("incorrect repetition count")
        source, destination, _, _ = layouts[label]
        verify_exchange(row, source, destination, QUORUM, QUORUM, WITHDRAWN)
        cells[label] = row
    if cells.keys() != DESTINATIONS.keys() or len({r["common_handshake_bytes"] for r in cells.values()}) != 1:
        raise ValueError("measurements use different connection setup or omit a destination")

    if matrix_audit:
        source = layouts["affine"][0]
        print("old:", certify_layout(source, old.domains), flush=True)
        for label, (_, destination, _, _) in layouts.items():
            print(label, certify_layout(destination, new.domains), flush=True)
    return cells


def displayed_row(label, row):
    warm = row["tls_to_recipients_bytes"] + row["tls_ack_bytes"]
    cold = warm + row["common_handshake_bytes"]
    return (f"{DISPLAY_NAMES[label]} & {row['symbols']} & {row['peak_symbols_per_key']} & "
            f"{row['share_payload_bytes']:,} & {warm:,} & {cold:,}")


def experiment(n, keys, repetitions, seed):
    layouts = configure(n, seed)

    def configuration(_direction):
        return layouts, QUORUM, QUORUM

    measurements = measure_transfers(n, (keys,), repetitions, "tcp", seed, configuration, directions=("add",))
    forbidden = (n // 3 + len(ARCS)) * (n - 3) - len(ARCS)
    return {"participants": n, "added_domains": len(ARCS), "seed": seed, "keys": keys,
            "repetitions": repetitions, "forbidden_quartets": forbidden,
            "authorized_quartets": comb(n, 4) - forbidden, "withdrawn_quartets": n - 4, **measurements}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=48)
    parser.add_argument("--keys", type=int, default=32)
    parser.add_argument("--repetitions", type=int, default=11)
    parser.add_argument("--seed", type=int, default=270)
    parser.add_argument("--paper", type=Path, help="also check the reported 48-participant table")
    parser.add_argument("--matrix-audit", action="store_true", help="also check every coalition through size four")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path)
    action.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        record = json.loads(args.verify.read_text())
        cells = verify(record, matrix_audit=args.matrix_audit)
        if args.paper:
            if (record["participants"], record["keys"]) != (48, 32):
                parser.error("the paper table uses 48 participants and 32 keys")
            text = args.paper.read_text()
            for label, row in cells.items():
                if displayed_row(label, row) not in text:
                    raise ValueError(f"missing measured row for {label}")
        print("Four-edge policy, destination widths, TLS records and signature check counts verified.")
        return
    if args.paper or args.matrix_audit:
        parser.error("--paper and --matrix-audit require --verify")
    if not 21 <= args.n < 2**16 or args.n % 3:
        parser.error("use complete sites with at least two exterior sites")
    if not 0 < args.keys < 2**16 or args.repetitions < 1:
        parser.error("use positive key and repetition counts")
    record = experiment(args.n, args.keys, args.repetitions, args.seed)
    verify(record)
    args.output.write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
