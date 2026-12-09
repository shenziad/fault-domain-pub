"""Summarize matched ordinary and discounted trials in the prepared tree workspace."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
from statistics import median

from experiments.policy_reconfiguration.audit import distribution, read_records, verify


def measures(row):
    traffic = row["counts"]
    phases = row["phases_ms"]
    return {
        "remote_payload_bytes": traffic["share_payload_bytes"],
        "remote_tls_bytes": traffic["tls_data_bytes"] + traffic["tls_handshake_bytes"],
        "redistribution_ms": phases["redistribute"],
        "end_to_end_ms": row["elapsed_ms"],
        "rbac_ms": phases["preview_rbac"] + phases["live_rbac"],
    }


def summarize(records, rows):
    trials = defaultdict(dict)
    for row in rows:
        if row["order"] == "safe":
            trials[row["key_batch"], row["from_edges"], row["edges"], row["trial"]][row["layout"]] = row
    cells = defaultdict(list)
    for (batch, before, after, _), layouts in trials.items():
        cells[batch, before, after].append((layouts["ordinary"], layouts["discounted"]))
    comparisons = []
    for (batch, before, after), pairs in sorted(cells.items()):
        layouts = {}
        for method, runs in zip(("ordinary", "discounted"), zip(*pairs, strict=True), strict=True):
            series = [measures(row) for row in runs]
            layouts[method] = {
                "steady_symbols_per_key": runs[0]["steady_symbols"],
                "staged_symbols_per_key": runs[0]["staging_symbols"],
                "staged_signer_peak_per_key": runs[0]["staging_peak"],
                **{field: distribution([row[field] for row in series]) for field in series[0]},
            }
        differences = defaultdict(list)
        for ordinary, discounted in pairs:
            a, b = measures(ordinary), measures(discounted)
            for field in a:
                differences[field].append(a[field] - b[field])
        comparisons.append({
            "key_batch": batch, "from_edges": before, "edges": after, "pairs": len(pairs),
            "layouts": layouts,
            "ordinary_minus_discounted": {
                field: {**distribution(values), "positive": sum(x > 0 for x in values),
                        "negative": sum(x < 0 for x in values), "zero": sum(x == 0 for x in values)}
                for field, values in differences.items()
            },
        })
    return {
        "safe_transitions": records[-1]["safe"],
        "run_wall_seconds": records[-1]["wall_seconds"],
        "api_transport_retries": records[-1].get("api_transport_retries"),
        "verified_signatures": sum(row["keys_verified"] for row in rows),
        "service_probe_attempts": sum(row["service"]["attempts"] for row in rows),
        "service_probe_failures": sum(row["service"]["failed"] for row in rows),
        "worst_probe_success_gap_ms": max(row["service"]["max_success_gap_ms"] for row in rows),
        "rbac_fraction_median": median(measures(row)["rbac_ms"] / row["elapsed_ms"] for row in rows),
        "comparisons": comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = read_records(args.log)
    _, rows = verify(records)
    args.output.write_text(json.dumps(summarize(records, rows), indent=2) + "\n")


if __name__ == "__main__":
    main()
