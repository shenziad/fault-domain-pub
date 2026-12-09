"""Summarize the paired cap-three comparison and the exterior-capacity trade-off."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
from statistics import median

from .audit import distribution, read_records, require, verify
from .policy import SIGNERS, layout_for


def capacity(models, cells):
    result = []
    for (batch, edges, method), runs in sorted(cells.items()):
        if method not in ("exact", "peak2"):
            continue
        model = models[edges]
        prior = models[runs[0]["from_edges"]]
        exterior = [i for i in range(SIGNERS) if i // 3 not in model.touched]
        widths = tuple(map(len, layout_for(method, model).rows))
        previous = tuple(map(len, layout_for(method, prior).rows))
        staging = tuple(a + b for a, b in zip(widths, previous, strict=True))
        rss = {}
        for phase in ("staged", "retained"):
            samples = [row[f"{phase}_rss_kib"] for row in runs]
            rss[phase] = {"max_signer": distribution([max(values) for values in samples]),
                          "median_exterior_signer": distribution(
                              [median(values[i] for i in exterior) for values in samples])}
        result.append({"layout": method, "edges": edges, "key_batch": batch, "repetitions": len(runs),
                       "exterior_signers": len(exterior), "steady_symbols_total": sum(widths),
                       "staged_symbols_total": sum(staging), "steady_peak_symbols": max(widths),
                       "staged_peak_symbols": max(staging),
                       "exterior_steady_peak_symbols": max(widths[i] for i in exterior),
                       "exterior_staged_peak_symbols": max(staging[i] for i in exterior),
                       "steady_peak_raw_bytes": 32 * batch * max(widths),
                       "staged_peak_raw_bytes": 32 * batch * max(staging), "process_rss_kib": rss})
    return result


def matched_rootward(cells):
    result = []
    for (batch, edges, method), runs in sorted(cells.items()):
        if method != "rootward":
            continue
        exact = {run["trial"]: run for run in cells[batch, edges, "exact"]}
        deltas = defaultdict(list)
        for rootward in runs:
            other = exact[rootward["trial"]]
            for field in ("tls_data_bytes", "tls_handshake_bytes", "share_payload_bytes"):
                deltas[field].append(rootward["counts"][field] - other["counts"][field])
            deltas["tls_total_bytes"].append(deltas["tls_data_bytes"][-1] + deltas["tls_handshake_bytes"][-1])
            deltas["full_ms"].append(rootward["elapsed_ms"] - other["elapsed_ms"])
            deltas["redistribute_ms"].append(
                rootward["phases_ms"]["redistribute"] - other["phases_ms"]["redistribute"])
        result.append({"key_batch": batch, "edges": edges, "pairs": len(runs),
                       "rootward_minus_exact": {
                           field: {**distribution(values),
                                   "positive": sum(x > 0 for x in values),
                                   "negative": sum(x < 0 for x in values),
                                   "zero": sum(x == 0 for x in values)}
                           for field, values in deltas.items()}})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = read_records(args.log)
    require(records[0].get("measure_rss") is True, "the run must enable signer RSS checkpoints")
    require({"exact", "rootward", "peak2"} <= set(records[0]["layouts"]),
            "the run must include the baseline, exact, and capacity layouts")
    models, transitions = verify(records)
    cells = defaultdict(list)
    for row in transitions:
        if row["order"] == "safe":
            cells[row["key_batch"], row["edges"], row["layout"]].append(row)
    result = {"matched_rootward": matched_rootward(cells), "capacity": capacity(models, cells)}
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
