"""Time generation and rank validation with a growing number of path edges."""

import argparse
from collections import Counter
from itertools import chain, combinations
import json
from math import comb
from pathlib import Path
from random import Random
import resource
from statistics import median
from time import perf_counter

from linear import RISTRETTO_ORDER
from research.verify_repeated_path_layout import project_path, read_lifts

from .audit import contains_target
from .policy import ROOT, SEED, digest


def sample_groups(draw, limit, accept):
    result = set()
    while len(result) < limit:
        group = tuple(sorted(draw()))
        if accept(group):
            result.add(group)
    return result


def stratified_groups(model, qualified, sample, seed):
    rng = Random(seed)
    people = range(model.n)
    affected = 3 * (len(model.arcs) + 1)
    exterior = range(affected, model.n)
    sites = affected // 3
    cohorts = {}
    for size in range(4):
        if comb(model.n, size) <= sample:
            groups = set(combinations(people, size))
        else:
            groups = sample_groups(lambda: rng.sample(people, size), sample, lambda _: True)
        cohorts[f"size_{size}"] = groups

    near, outside = set(), set()
    for domain in model.domains:
        first_site = min(domain) // 3
        neighborhood = range(3 * max(0, first_site - 1), min(model.n, 3 * (first_site + 2)))
        local_signer = next(i for i in neighborhood if i not in domain)
        outside_signer = next(i for i in exterior if i not in domain)
        near.add(tuple(sorted((*domain, local_signer))))
        outside.add(tuple(sorted((*domain, outside_signer))))
    cohorts["domain_with_nearby_signer"] = near
    cohorts["domain_with_exterior_signer"] = outside
    if any(qualified(group) for group in near | outside):
        raise ValueError("expected these quartets to contain a fault domain")

    # The two designated pairs straddle a cut without completing any domain.
    across_cuts = {(3*i, 3*i+1, 3*i+3, 3*i+4) for i in range(sites - 1)}
    if not all(qualified(group) for group in across_cuts):
        raise ValueError("a planned authorized cut witness is forbidden")
    cohorts["authorized_across_each_cut"] = across_cuts
    local_quartets = {group for site in range(sites - 2)
                      for group in combinations(range(3 * site, 3 * site + 9), 4) if qualified(group)}
    cohorts["authorized_nearby"] = set(rng.sample(sorted(local_quartets), min(sample, len(local_quartets))))
    cohorts["authorized_anywhere"] = sample_groups(lambda: rng.sample(people, 4), sample, qualified)

    def mixed():
        core_count = rng.randint(1, 3)
        return rng.sample(range(affected), core_count) + rng.sample(exterior, 4 - core_count)

    cohorts["authorized_core_and_exterior"] = sample_groups(mixed, sample, qualified)
    return sorted(set().union(*cohorts.values()), key=lambda group: (len(group), group)), {
        name: len(groups) for name, groups in cohorts.items()}


def verify(model, layout, *, exhaustive, sample, seed):
    start = perf_counter()
    domains = {tuple(sorted(domain)) for domain in model.domains}

    def qualified(group):
        return len(group) == 4 and not any(triple in domains for triple in combinations(group, 3))

    if exhaustive:
        groups = chain.from_iterable(combinations(range(model.n), size) for size in range(5))
        cohorts = {f"size_{size}": comb(model.n, size) for size in range(5)}
    else:
        groups, cohorts = stratified_groups(model, qualified, sample, seed)
    authorized, forbidden = Counter(), Counter()
    for group in groups:
        allowed = qualified(group)
        if contains_target(layout, group) != allowed:
            raise ValueError(f"rank disagrees with the policy for {group}")
        (authorized if allowed else forbidden)[len(group)] += 1
    return {"mode": "exhaustive_up_to_four" if exhaustive else "stratified",
            "seconds": perf_counter() - start, "cohorts_before_deduplication": cohorts,
            "authorized_by_size": dict(authorized), "forbidden_by_size": dict(forbidden),
            "total_unique_checked": sum(authorized.values()) + sum(forbidden.values())}


def benchmark(edges, repetitions, exhaustive, sample, seed):
    participants = 3 * (edges + 1) + 6
    expected = participants + 5 * edges + 4 + edges % 2
    lifts = read_lifts(ROOT)
    generation_ms = []
    for _ in range(repetitions):
        start = perf_counter()
        model, layout = project_path(ROOT, lifts, edges, participants, RISTRETTO_ORDER, seed)
        generation_ms.append((perf_counter() - start) * 1_000)
        widths = tuple(map(len, layout.rows))
        if sum(widths) != expected or max(widths) != 3 or widths[-6:] != (1,) * 6:
            raise ValueError("generated widths disagree with the optimum and the exterior constraint")
        # Keep only the last projection for rank verification.
        if len(generation_ms) != repetitions:
            del model, layout
    rss_generation = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    audit = verify(model, layout, exhaustive=exhaustive, sample=sample, seed=seed)
    rss_verification = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {"edges": edges, "signers": participants, "exterior_sites": 2,
            "symbols": expected, "max_symbols_per_signer": max(widths),
            "quartets": comb(participants, 4), "field_prime": str(RISTRETTO_ORDER),
            "seed": seed, "sample_per_stratum": sample, "layout_sha256": digest(layout),
            "generation_ms": {"samples": generation_ms, "median": median(generation_ms),
                              "min": min(generation_ms), "max": max(generation_ms)},
            "rss_through_generation_kib": rss_generation,
            "rss_through_verification_kib": rss_verification,
            "verification": audit}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edges", type=int, required=True)
    parser.add_argument("--repetitions", type=int, default=7)
    parser.add_argument("--sample", type=int, default=512)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--exhaustive", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.edges < 9 or args.repetitions < 1 or not 1 <= args.sample <= 512:
        parser.error("need at least 9 edges, positive repetitions and a sample in [1, 512]")
    result = benchmark(args.edges, args.repetitions, args.exhaustive, args.sample, args.seed)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
        print(f"{args.edges} edges: {result['generation_ms']['median']:.3f} ms, "
              f"{result['verification']['total_unique_checked']} coalitions verified", flush=True)
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
