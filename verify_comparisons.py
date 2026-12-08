"""Recount the policy statistics in the three storage comparisons."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb
from pathlib import Path

from topology import Overlaps
from verify_topologies import chain


def policy_statistics(model):
    domains = {tuple(sorted(domain)) for domain in model.domains}
    forbidden = {tuple(sorted((*domain, i))) for domain in domains
                 for i in range(model.n) if i not in domain}
    spans, signer_incidence, site_incidence = Counter(), Counter(), Counter()
    for quartet in forbidden:
        sites = {i // 3 for i in quartet}
        spans[len(sites)] += 1
        signer_incidence.update(quartet)
        site_incidence.update(sites)

    # Also select four signers from every pair of sites and test their triples.
    # This scan does not use the domain extensions or their deduplication.
    site_count = model.n // 3
    two_site_count = sum(
        any(triple in domains for triple in combinations(quartet, 3))
        for i, j in combinations(range(site_count), 2)
        for quartet in combinations((*range(3 * i, 3 * i + 3), *range(3 * j, 3 * j + 3)), 4)
    )
    if two_site_count != spans[2]:
        raise ValueError("the independent two-site counts differ")

    authorized_after_removal = Counter(
        comb(model.n - 3, 4) - len(forbidden) + site_incidence[site]
        for site in range(site_count)
    )
    return {
        "added_domains": len(model.extra_domains),
        "touched_sites": len(model.touched),
        "forbidden_quartets": len(forbidden),
        "authorized_quartets": comb(model.n, 4) - len(forbidden),
        "forbidden_quartets_by_site_span": dict(sorted(spans.items())),
        "forbidden_quartets_per_signer_histogram": dict(Counter(
            signer_incidence[i] for i in range(model.n)
        )),
        "authorized_quartets_after_one_site_removed_histogram": dict(authorized_after_removal),
    }


def check_growing_connected(t):
    n, k, r = 96 * t + 72, 24 * t + 17, 21 * t + 15
    star = policy_statistics(Overlaps(n, tuple((0, i) for i in range(1, k + 1))))
    path = policy_statistics(Overlaps(n, chain(r)))
    original = n * (n - 3) // 3
    if (star["forbidden_quartets_by_site_span"] != {2: original + 2 * k, 3: k * (n - 6) - comb(k, 2)}
            or path["forbidden_quartets_by_site_span"] != {2: original + 2 * r, 3: r * (n - 6)}
            or star["authorized_quartets"] != path["authorized_quartets"]):
        raise ValueError("unexpected statistics in the growing connected comparison")
    return {"t": t, "participants": n, "common_source_star": star, "path": path}


def check_four_edge_connected(n):
    path = policy_statistics(Overlaps(n, chain(4)))
    star = policy_statistics(Overlaps(n, tuple((i, 0) for i in range(1, 5))))
    expected_spans = {2: n * (n - 3) // 3 + 8, 3: 4 * (n - 6)}
    for stats in (path, star):
        if (stats["added_domains"] != 4 or stats["touched_sites"] != 5
                or stats["forbidden_quartets_by_site_span"] != expected_spans):
            raise ValueError("unexpected matches in the four-edge comparison")
    for key, gap in (("forbidden_quartets_per_signer_histogram", 3 * (n - 5)),
                     ("authorized_quartets_after_one_site_removed_histogram", 2 * (n - 7))):
        if max(star[key]) - max(path[key]) != gap:
            raise ValueError(f"unexpected difference in {key} in the four-edge comparison")
    return {"participants": n, "path": path, "converging_star": star}


def path_forest(n, lengths):
    arcs = []
    offset = 0
    for length in lengths:
        arcs.extend((i + offset, j + offset) for i, j in chain(length))
        offset += length + 1
    return Overlaps(n, tuple(arcs))


def check_growing_forests(n, t):
    mixed_lengths, equal_lengths = (1, 3) * t, (2,) * (2 * t)
    mixed, equal = (policy_statistics(path_forest(n, lengths))
                    for lengths in (mixed_lengths, equal_lengths))
    expected_spans = {2: n * (n - 3) // 3 + 8 * t, 3: 4 * t * (n - 6)}
    if (mixed != equal or mixed["forbidden_quartets_by_site_span"] != expected_spans
            or mixed["added_domains"] != 4 * t or mixed["touched_sites"] != 6 * t):
        raise ValueError("unexpected statistics in the matched forests")
    return {
        "t": t,
        "participants": n,
        "path_lengths": [mixed_lengths, equal_lengths],
        "statistics_in_each_policy": mixed,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {
        "growing_connected": [check_growing_connected(t) for t in (0, 1)],
        "four_edge_connected": [check_four_edge_connected(n) for n in (21, 48)],
        "growing_forests": [check_growing_forests(n, t) for n, t in ((24, 1), (33, 1), (42, 2))],
    }
    result = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
