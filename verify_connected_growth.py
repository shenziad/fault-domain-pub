"""Verify the longer-path bounds and the cap-three star hub condition."""

import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

from access import mask
from connected import certify_layout
from four_edge_interface import DATA as INTERFACE_DATA
from four_edge_path import ROWS as FOUR_EDGE_ROWS
from linear import RISTRETTO_ORDER, basis
from path_geometry_bounds import check_path_geometry
from projected_bounds import (
    ANCHOR_DATA,
    ANCHOR_PROFILES,
    STAR_DESTINATION_LINE,
    STAR_LINE,
    anchor_line_rank,
    check_line_records,
    rank_row,
)
from topology import Overlaps, converging_star_layout, directed_path_three_layout
from two_edge_path import ROWS as TWO_EDGE_ROWS
from verify_comparisons import policy_statistics
from verify_components import check_four_edge_profiles
from verify_topologies import chain


def verify_hub_rank_sum():
    """Check the rank identity after the two outer-line increments are fixed."""
    cases = json.loads(ANCHOR_DATA.read_text())
    keys = ("light-hub-outer-equal", "light-hub-low-signer")
    checked = check_line_records({key: cases[key] for key in keys},
                                 {key: ANCHOR_PROFILES[key] for key in keys}, STAR_LINE)
    names = ("u", "v", "d", "a", "b", "c", "A", "B", "C", "V", "L")
    positions = {name: i for i, name in enumerate(names)}

    def bits(group):
        return mask(positions[name] for name in group)

    monotonicity = (("bABC", "d"), ("abc", "d"), ("dbAB", "c"))
    rows = [(("monotonicity", bits(base + "V"), bits(base + extra + "V")), 1)
            for base, extra in monotonicity]
    mutual_information = (
        ("d", "a", "bV", 1), ("d", "B", "bcAV", 1),
        ("d", "c", "ab", 1), ("d", "C", "bAB", 1),
        ("b", "c", "", 1), ("c", "A", "db", 1),
        ("d", "b", "L", 2), ("d", "c", "Lb", 1),
        ("d", "A", "Lb", 1), ("c", "B", "LbA", 1),
    )
    rows.extend((("submodularity", bits(context), bits(a), bits(b)), weight)
                for a, b, context, weight in mutual_information)

    coefficients = Counter()
    constant = 0
    for row, weight in rows:
        terms, _ = rank_row(row, 2048)
        for group, sign in terms:
            projected, value = anchor_line_rank(
                group, {0: 1, bits("c"): 1, bits("C"): 1}, STAR_DESTINATION_LINE
            )
            for var, coefficient in projected:
                coefficients[var] += sign * weight * coefficient
            constant += sign * weight * value
    identity = {var: value for var, value in coefficients.items() if value and var != 0}
    if identity != {bits("d"): 2, bits("c"): 1} or constant != -4:
        raise ValueError("the hub rank sum does not prove 2q(d) + q(c) >= 4")
    return {"outer_line_exclusion_rows": checked[keys[0]], "source_pair_exclusion_rows": checked[keys[1]],
            "weighted_rank_sum_rows": len(rows),
            "identity": "2q(d) + q(c) - 4"}


def verify_site_join_obstruction():
    """Check the two distinct left requirements and the single right line."""
    anchor = tuple(map(tuple, json.loads(INTERFACE_DATA.read_text())["saturated_initial_anchor_rows"]))
    saturated = (*TWO_EDGE_ROWS[:2], anchor, *TWO_EDGE_ROWS[3:])

    def mask_rows(core, holders):
        return tuple(row[4:] for i in holders for row in core[i])

    def primary_rows(core, holders):
        return tuple(core[i][0][:4] for i in holders)

    def rank(rows):
        return len(basis(rows, RISTRETTO_ORDER))

    def intersection_dimension(x, y):
        return rank(x) + rank(y) - rank((*x, *y))

    # Entries 14 and 2 are the two cores' anchors at the shared site.
    if FOUR_EDGE_ROWS[8][0] != FOUR_EDGE_ROWS[11][0] or saturated[2][0] != saturated[5][0]:
        raise ValueError("the coincident primary anchor lines have changed")
    planar_views = ((9, 10, 14), (8, 9), (9, 11), (8, 9, 14), (9, 11, 14))
    if any(rank(primary_rows(FOUR_EDGE_ROWS, group)) != 2 for group in planar_views):
        raise ValueError("one of the required repairs no longer starts on a plane")

    left = mask_rows(FOUR_EDGE_ROWS, (14,))
    nonprimary = left[1:]
    if rank(nonprimary) != 2:
        raise ValueError("the two left interface directions coincide")
    for group, line in (((8, 9), nonprimary[1]), ((9, 11), nonprimary[0])):
        rows = mask_rows(FOUR_EDGE_ROWS, group)
        if intersection_dimension(rows, left) != 1 or rank((*rows, line)) != rank(rows):
            raise ValueError("a left repair needs a different mask line")
    right = mask_rows(saturated, (5,))
    if (intersection_dimension(right, mask_rows(saturated, (0, 1, 2))) != 1
            or intersection_dimension(right, mask_rows(saturated, (2,))) != 1):
        raise ValueError("the right anchor does not supply the claimed interface line")
    return {"left_two_person_views": [[8, 9], [9, 11]], "new_anchor": 17,
            "required_distinct_lines": 2, "lines_in_shared_site": 1}


WIDTH_CHOICES = tuple(product(range(3), range(2)))


def path_window_minima():
    """Apply necessary conditions to every window, including overlapping ones."""
    exact_three = set(check_path_geometry()["remaining_eight_extra_allocations"])
    exact_four = set(check_four_edge_profiles()["remaining_profiles"])
    if {tuple(map(sum, a)) for a in exact_three} != {(1, 3, 1, 3), (1, 3, 3, 1), (3, 1, 3, 1)}:
        raise ValueError("the exact three-edge weights differ from the parity proof")
    if {tuple(map(sum, a)) for a in exact_four} != {(1, 3, 1, 3, 1)}:
        raise ValueError("the exact four-edge weights differ from the parity proof")

    def allows_end(profile):
        pairs, anchors = zip(*profile[-5:], strict=True)
        if len(pairs) >= 2 and not (anchors[-2] or pairs[-2] == 2 or pairs[-1] == 2):
            return False
        if len(pairs) >= 3:
            a, b, c = pairs[-3:]
            x, y, z = anchors[-3:]
            if (not (x or y or a == 2) or a + b < 2 or (not y and (a, b) != (2, 2))
                    or (min(a, b) == 0 and not (x and z))):
                return False
            if b + c == 0 or (not z and (b, y) != (2, 1)) or a + b + c + x + y + z < 5:
                return False
        for length, minimum, exact in ((4, 8, exact_three), (5, 9, exact_four)):
            if len(profile) >= length:
                window = profile[-length:]
                weight = sum(map(sum, window))
                if weight < minimum or (weight == minimum and window not in exact):
                    return False
        return True

    profiles = [()]
    reports = {}
    for sites in range(1, 9):
        profiles = [grown for profile in profiles for choice in WIDTH_CHOICES
                    if allows_end(grown := (*profile, choice))]
        if sites >= 6:
            bins = Counter(sum(map(sum, profile)) for profile in profiles)
            best = min(bins)
            reports[sites - 1] = {"minimum_extras": best, "profiles_at_minimum": bins[best]}
    if [report["minimum_extras"] for report in reports.values()] != [12, 13, 16]:
        raise ValueError("the longer path allocation counts have changed")
    return reports


def star_window_minimum(k):
    """Check cost profiles for a three-symbol hub up to source permutation."""
    def feasible(destination_pair, sources):
        for i, (p, x) in enumerate(sources):
            if not x and p < 2 and (destination_pair < 2 or any(q < 2 for j, (q, _) in enumerate(sources) if i != j)):
                return False
        for (p, x), (q, y) in combinations(sources, 2):
            if p + q < 2 or (min(p, q) == 0 and not (x and y)):
                return False
            if not destination_pair and p + x == q + y == 2:
                return False
        cheapest = sorted(map(sum, sources))
        return all(1 + destination_pair + sum(cheapest[:r]) >= bound
                   for r, bound in ((2, 5), (3, 8), (4, 10)))

    weights = Counter(1 + pair + sum(map(sum, sources))
                      for pair in range(3) for sources in combinations_with_replacement(WIDTH_CHOICES, k)
                      if feasible(pair, sources))
    best = min(weights)
    repeated_cheap_sources = ((1, 1),) * k
    if best != 2 * k + 2 or not feasible(1, repeated_cheap_sources):
        raise ValueError("the three-symbol hub diagnostic changed")
    return {"minimum_extras": best, "profiles_at_minimum": weights[best],
            "candidate_destination_and_sources": [(1, 1), *repeated_cheap_sources]}


def verify_constructions(path_profiles):
    """Check both existing global constructions and the matched policies at k=5,6,7."""
    evidence = []
    p = 2**61 - 1
    for k, path_profile in path_profiles.items():
        n = 3 * (k + 3)
        path = Overlaps(n, chain(k))
        star = Overlaps(n, tuple((i, 0) for i in range(1, k + 1)))
        span = policy_statistics(path)["forbidden_quartets_by_site_span"]
        if policy_statistics(star)["forbidden_quartets_by_site_span"] != span:
            raise ValueError("the path and star no longer match by site span")
        upper = {}
        for name, model, constructor, expected in (
            ("path", path, directed_path_three_layout, n + 6 * k + 4),
            ("star", star, converging_star_layout, n + 6 * k + 2),
        ):
            layout = constructor(model, p=p)
            if any(len(block) != 1 for block in layout.rows[3 * (k + 1):]):
                raise ValueError("an exterior signer uses more than one symbol")
            result = certify_layout(layout, model.domains, check_fives=True)
            if (result["symbols"], result["max"]) != (expected, 3):
                raise ValueError("the checked construction has unexpected storage")
            upper[name] = result
        evidence.append({"edges": k, "participants": n, "prime": str(p), "touched_sites": k + 1,
                         "forbidden_quartets_by_site_span": span,
                         "necessary_path_widths": path_profile, "necessary_star_widths": star_window_minimum(k),
                         "path_layout": upper["path"], "star_layout": upper["star"]})
    return evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    evidence = {"two_symbol_hub": verify_hub_rank_sum(), "site_join_obstruction": verify_site_join_obstruction(),
                "longer_matched_pairs": verify_constructions(path_window_minima())}
    report = json.dumps(evidence, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
