"""Instantiate degree-matched trees with one constructor and audit the actual field matrices."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
from itertools import chain, combinations
import json
from math import comb
from pathlib import Path
import platform
from random import Random
from statistics import median
from time import perf_counter, perf_counter_ns

from access import mask, members
from experiments.policy_reconfiguration.audit import contains_target
from experiments.policy_reconfiguration.policy import digest, layout_from_wire, layout_wire
from linear import RISTRETTO_ORDER
from research.verify_degree_matched_trees import statistics
from research.verify_discounted_rootward_trees import audit_family, build_two_trees
from topology import Overlaps
from verify_topologies import cover_number

from .audit import denied_fours, large_coalitions, sparse_membership, verify_five_boundary
from .policy import SEED, terminal_leaves, tree_layout


SIDES = ("high", "low")


def matched_pair(t):
    high, low, paper_leaves, _ = build_two_trees(t)
    n = 168 * t + 6
    models = {side: Overlaps(n, arcs) for side, arcs in zip(SIDES, (high, low), strict=True)}
    if terminal_leaves(models["low"]) != paper_leaves:
        raise ValueError("the common construction did not reproduce the paper's low-side leaf set")
    actual = [statistics(n, models[side].arcs) for side in SIDES]
    if actual[0] != actual[1]:
        raise ValueError(f"policy statistics disagree for t={t}")
    degrees, spans, signer_counts, removed_counts = actual[0]
    forbidden_total = sum(spans.values())
    controls = {
        "participants": n,
        "affected_sites": len(models["high"].touched),
        "exterior_sites": 2,
        "added_fault_domains": len(high),
        "in_out_degree_pairs": [[i, j, count] for (i, j), count in sorted(degrees.items())],
        "forbidden_quartets_by_site_span": spans,
        "forbidden_quartets": forbidden_total,
        "authorized_quartets": comb(n, 4) - forbidden_total,
        "forbidden_quartet_count_per_signer_multiset": dict(sorted(Counter(signer_counts).items())),
        "authorized_quartets_after_single_site_removal_multiset": dict(sorted(Counter(
            comb(n - 3, 4) - forbidden_total + count for count in removed_counts).items())),
        "scalar_field_prime": str(RISTRETTO_ORDER),
        "peak_cap": 3,
        "exterior_symbols_per_signer": 1,
    }
    bounds = audit_family(t)
    return models, controls, bounds


def benchmark(models, repetitions):
    durations = {side: [] for side in SIDES}
    for model in models.values():
        tree_layout(model, terminal_leaves(model))
    for repetition in range(repetitions):
        for side in SIDES if repetition % 2 == 0 else SIDES[::-1]:
            tree_layout.cache_clear()
            model = models[side]
            begin = perf_counter_ns()
            layout = tree_layout(model, terminal_leaves(model))
            durations[side].append((perf_counter_ns() - begin) / 1_000_000)
            del layout
    return {side: {"milliseconds": times, "median_ms": median(times), "min_ms": min(times), "max_ms": max(times)}
            for side, times in durations.items()}


def matrix_record(out, t, side, model, bounds, timings):
    leaves = terminal_leaves(model)
    layout = tree_layout(model, leaves)
    upper = model.n + 6 * len(model.touched) - 2 - 2 * len(leaves)
    generic_lower = model.n + 3 * len(model.touched) + cover_number(model)
    lower = bounds["cost_lower"] if side == "high" else generic_lower
    if side == "low" and upper != bounds["cost_upper"]:
        raise ValueError("the constructive upper bound disagrees with the archived theorem")
    widths = tuple(map(len, layout.rows))
    if sum(widths) != upper or not generic_lower <= lower <= upper or max(widths) != 3:
        raise ValueError("the layout and bounds disagree")
    if any(width != 1 for i, width in enumerate(widths) if i // 3 not in model.touched):
        raise ValueError("the exterior-width control was violated")
    label = f"t{t}-{side}"
    file = out / f"{label}.json.gz"
    wire = {"field_prime": str(RISTRETTO_ORDER), "seed": SEED, "arcs": model.arcs,
            "discounted_leaf_sites": sorted(leaves), **layout_wire(layout)}
    file.write_bytes(gzip.compress(json.dumps(wire, separators=(",", ":")).encode(), mtime=0))
    return {"side": side, "proven_lower_bound": lower,
            "lower_bound_basis": "R11 degree-matched separation" if side == "high" else "forest vertex cover",
            "constructive_upper_bound": upper, "instantiated_layout_symbols": sum(widths),
            "width_histogram": dict(sorted(Counter(widths).items())), "peak": max(widths),
            "discounted_leaf_count": len(leaves), "discounted_leaf_sites": sorted(leaves),
            "matrix_columns": len(layout.targets[0]), "matrix_sha256": digest(layout), "matrix_file": file.name,
            "generation": timings}


def audit(task):
    t, record, file, other = task
    start = perf_counter()
    wire = json.loads(gzip.decompress(file.read_bytes()))
    model = Overlaps(len(wire["rows"]), tuple(map(tuple, wire["arcs"])))
    layout = layout_from_wire(wire)
    if wire["field_prime"] != str(RISTRETTO_ORDER) or digest(layout) != record["matrix_sha256"]:
        raise ValueError(f"matrix serialization mismatch for {file.name}")
    denied = denied_fours(model)
    other_denied = denied_fours(other)
    authorized_only_here = other_denied - denied
    samples, cohorts = large_coalitions(model, denied, 512, SEED)
    quartets = {group for group in samples if len(group) == 4}
    quartets.update(members(group) for group in authorized_only_here)
    quartet_order = sorted(quartets)
    # For t=1, exhaust all smaller coalitions as well as all barred quartets.
    if t == 1:
        smaller = chain.from_iterable(combinations(range(model.n), k) for k in range(4))
    else:
        smaller = (group for group in samples if len(group) != 4)
    check = sparse_membership(layout)
    counts = Counter()
    for group in chain(smaller, quartet_order):
        allowed = len(group) == 4 and mask(group) not in denied
        if check(group) != allowed:
            raise ValueError(f"rank failure in {file.name} at coalition {group}")
        counts[len(group), allowed] += 1
    dense = Random(SEED).sample(quartet_order, 512)
    witness = min(authorized_only_here)
    dense.append(members(witness))
    for group in dense:
        if contains_target(layout, group) != check(group):
            raise ValueError(f"sparse and dense checks differ in {file.name} at {group}")
    if counts[4, False] != len(denied) or counts[4, True] < len(authorized_only_here):
        raise ValueError("required quartet coverage was incomplete")
    result = {"counts_by_size": {k: {"authorized": counts[k, True], "unauthorized": counts[k, False]}
                                  for k in range(5)},
              "all_forbidden_quartets": len(denied), "all_quartets_authorized_only_here": len(authorized_only_here),
              "explicit_quartet_authorized_only_here": members(witness),
              "all_coalitions_below_four": t == 1, "dense_cross_checks": len(dense),
              "stratified_sample_before_union": cohorts,
              "five_boundary_extensions_visited": verify_five_boundary(model.n, denied),
              "five_coalitions_covered_by_boundary": comb(model.n, 5),
              "seconds": perf_counter() - start}
    return t, record["side"], result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repetitions", type=int, default=21)
    parser.add_argument("--jobs", type=int, default=6)
    args = parser.parse_args()
    if min(args.repetitions, args.jobs) < 1:
        parser.error("repetitions and jobs must be positive")
    args.output.mkdir(parents=True, exist_ok=True)
    results, tasks = {}, []
    for t in (1, 2, 3):
        models, controls, bounds = matched_pair(t)
        timing = benchmark(models, args.repetitions)
        records = {side: matrix_record(args.output, t, side, models[side], bounds, timing[side]) for side in SIDES}
        for side, other in (SIDES, SIDES[::-1]):
            tasks.append((t, records[side], args.output / records[side]["matrix_file"], models[other]))
        results[t] = {"t": t, "matched_controls": controls, "trees": records,
                      "proved_optimum_gap_lower_bound": bounds["gap_lower"],
                      "instantiated_layout_gap": records["high"]["instantiated_layout_symbols"] -
                      records["low"]["instantiated_layout_symbols"]}
        print(t, [(s, records[s]["instantiated_layout_symbols"], round(timing[s]["median_ms"], 2))
                  for s in SIDES], flush=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        checks = [pool.submit(audit, task) for task in tasks]
        for future in as_completed(checks):
            t, side, record = future.result()
            results[t]["trees"][side]["rank_audit"] = record
            print(t, side, "rank audit passed", round(record["seconds"], 2), "seconds", flush=True)
    output = {"projection_seed": SEED, "timing_repetitions": args.repetitions,
              "timing_order": "alternating paired order with construction cache cleared",
              "python": platform.python_version(), "platform": platform.machine(),
              "instances": list(results.values())}
    (args.output / "summary.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
