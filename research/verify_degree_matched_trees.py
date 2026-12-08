"""Count the matching statistics for the two connected arm families."""

import argparse
from collections import Counter
from itertools import chain, product
import json
from pathlib import Path

from check_path_width_language import CHOICES, HEAVY, LIGHT, allowed_tail


def toward_root(lengths):
    next_site = 1
    arcs = []
    for length in lengths:
        parent = 0
        for site in range(next_site, next_site + length):
            arcs.append((site, parent))
            parent = site
        next_site += length
    return tuple(arcs)


def statistics(n, arcs):
    sites = n // 3
    incoming = Counter(j for _, j in arcs)
    outgoing = Counter(i for i, _ in arcs)
    originals = [tuple(range(3*i, 3*i+3)) for i in range(sites)]
    added = [(3*i, 3*i+1, 3*j+2) for i, j in arcs]
    forbidden = {tuple(sorted((*domain, extra))) for domain in chain(originals, added)
                 for extra in range(n) if extra not in domain}
    spans = Counter()
    signers = Counter()
    removed = Counter()
    for quartet in forbidden:
        occupied = {i // 3 for i in quartet}
        spans[len(occupied)] += 1
        signers.update(quartet)
        removed.update(occupied)
    return (Counter((incoming[i], outgoing[i]) for i in range(sites)),
            dict(sorted(spans.items())), sorted(signers[i] for i in range(n)),
            sorted(removed[i] for i in range(sites)))


def check(t):
    r = 4*t + 1
    n = 3*r + 6
    first = statistics(n, toward_root((2,) * (2*t)))
    second = statistics(n, toward_root((1, 3) * t))
    if first != second:
        raise ValueError(f"comparison is not matched at t={t}")
    degrees, spans, _, _ = first
    wanted = {2: n * (n-3) // 3 + 8*t, 3: 4*t * (n-6)}
    if spans != wanted:
        raise ValueError("the site-span formula did not reproduce")

    lower_extras = [10*t - 1, 9*t, 9*t + 1, 8*t + 2]
    upper = n + 6*r - 2 - 4*t
    lower = n + 3*r + min(lower_extras)
    return {"t": t, "sites": r, "participants": n, "added_domains": 4*t,
            "inout_degree_counts": [[*degree, k] for degree, k in sorted(degrees.items())],
            "forbidden_quartets_by_site_span": spans,
            "per_signer_and_site_removal_distributions_agree": True,
            "two_edge_arms_upper": upper, "mixed_arm_lower": lower,
            "lower_by_root_extra": [n + 3*r + v for v in lower_extras]}


def five_edge_profiles():
    """Minimize the necessary width cost on the five sites outside the root."""
    minima = {}
    for root in CHOICES:
        normal = []
        exceptional = []
        for nonroot in product(CHOICES, repeat=5):
            path = (*nonroot, root)
            if not all(allowed_tail(path[:i]) for i in range(2, len(path)+1)):
                continue
            if sum(nonroot[-1]) >= 2:
                normal.append((sum(map(sum, nonroot)), path))
            elif sum(nonroot[-1]) == 1:
                exceptional.append(sum(map(sum, nonroot)))
        least = min(cost for cost, _ in normal)
        tight = [path for cost, path in normal if cost == least]
        minima[root] = (least, min(exceptional, default=None), tight)
    heavy, exception, patterns = minima[HEAVY]
    if (heavy, exception, patterns) != (10, 9, [(LIGHT, HEAVY, LIGHT, HEAVY, (1, 1), HEAVY)]):
        raise ValueError("unexpected five-edge arms at the heavy root")
    for root, (least, exceptional, _) in minima.items():
        if root != HEAVY and (least < 11 or (exceptional is not None and exceptional < 11)):
            raise ValueError("a five-edge arm is unexpectedly cheap at a lighter root")
    return minima


def check_five_edge_arms(t, minima):
    r = 8*t + 1
    n = 3*r + 6
    first = statistics(n, toward_root((2,) * (4*t)))
    second = statistics(n, toward_root((1, 1, 1, 5) * t))
    if first != second:
        raise ValueError(f"five-edge arm comparison is not matched at t={t}")
    degrees, spans, _, _ = first
    if spans != {2: n*(n-3)//3 + 16*t, 3: 8*t*(n-6)}:
        raise ValueError("five-edge arm counts disagree with the formula")
    upper = n + 6*r - 2 - 8*t
    baseline = n + 3*r
    with_root = []
    for root, (normal, exceptional, _) in minima.items():
        # At most one near-root site can use fewer than two extras.
        discount = max(1, normal-exceptional) if exceptional is not None else 1
        lower = baseline + sum(root) + t*normal + 6*t - discount
        with_root.append({"root": root, "lower": lower, "normal_long_arm": normal,
                          "exceptional_long_arm": exceptional})
    minimum = min(row["lower"] for row in with_root)
    if minimum != upper + 1:
        raise ValueError("the unconditional bound on the mixed-arm gap differs")
    return {
        "t": t, "core_sites": r, "participants": n, "added_domains": 8*t,
        "inout_degree_counts": [[*degree, count] for degree, count in sorted(degrees.items())],
        "forbidden_quartets_by_site_span": spans,
        "per_signer_and_site_removal_distributions_agree": True,
        "two_edge_arms_upper": upper, "five_edge_arms_lower": minimum,
        "five_edge_arms_lower_by_root": with_root,
        "smallest_profile_at_heavy_root": minima[HEAVY][2][0],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--five-edge-arms", action="store_true")
    args = parser.parse_args()
    if args.five_edge_arms:
        minima = five_edge_profiles()
        records = [check_five_edge_arms(t, minima) for t in (2, 3, 7, 16)]
    else:
        records = [check(t) for t in (2, 3, 7, 16)]
    report = json.dumps(records, indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")
