"""Audit the widths, graph counts, and cap-three layouts for the connected gap."""

import argparse
import json
from itertools import combinations, product
from pathlib import Path

from connected import certify_layout
from connected_separation import BLOCK_SITES, matched_trees, rootward_layout, star_block_arcs
from path_geometry_bounds import check_path_geometry
from projected_bounds import STAR_DESTINATION_LINE, STAR_TARGET_DATA, check_line_bounds, star_target_profiles
from topology import Overlaps, forest_order
from verify_capacity import check_star_plane_motif
from verify_comparisons import policy_statistics
from verify_connected_growth import verify_hub_rank_sum


PRIME = 2**61 - 1


def check_lower_bound():
    """Recheck the local evidence and the width implication at the two linked stars."""
    hub = verify_hub_rank_sum()
    check_line_bounds(STAR_TARGET_DATA, star_target_profiles(), STAR_DESTINATION_LINE)
    check_star_plane_motif()
    allowed_path = check_path_geometry()["remaining_eight_extra_allocations"]
    path_weights = {tuple(map(sum, a)) for a in allowed_path}
    if path_weights != {(1, 3, 1, 3), (1, 3, 3, 1), (3, 1, 3, 1)}:
        raise ValueError("the three-edge eight-extra profiles changed")

    surviving_weights = set()
    for hub_type, *sources in product(product(range(3), range(2)), repeat=5):
        if sum(hub_type) + sum(map(sum, sources)) != 10:
            continue
        if not hub_type[1] and any(source != (2, 1) for source in sources):
            continue
        if any(not x and p != 2 for p, x in sources):
            continue  # The incoming and outgoing edge meet at a two-symbol anchor.
        if any(p + q < 2 or (min(p, q) == 0 and not (x and y))
               for (p, x), (q, y) in combinations(sources, 2)):
            continue
        if any(sum(hub_type) + sum(map(sum, triple)) < 8 for triple in combinations(sources, 3)):
            continue
        surviving_weights.add(tuple(map(sum, (hub_type, *sources))))
    if surviving_weights != {(2, 2, 2, 2, 2)}:
        raise ValueError("a four-source star with an incoming edge at each source has another weight profile")

    arcs = frozenset(star_block_arcs())
    path = (6, 5, 1, 0)
    for hub_site in (0, 5):
        sources = {i for i, j in arcs if j == hub_site}
        if sources != set(range(hub_site + 1, hub_site + 5)) or any(
            not any(j == i for _, j in arcs) for i in sources
        ):
            raise ValueError("a selected star is missing a required incoming edge")
    induced = {(i, j) for i, j in arcs if i in path and j in path}
    if induced != set(zip(path, path[1:])):
        raise ValueError("the two minimum-width stars do not induce the claimed path")
    return {"two_symbol_hub_rank_sum_rows": hub["weighted_rank_sum_rows"],
            "tight_star_weights_with_incoming_edges": sorted(surviving_weights),
            "induced_path": path, "allowed_tight_path_weights": sorted(path_weights),
            "proved_extras_lower_per_45_site_block": 91}


def check_family_counts():
    reports = []
    for copies in (1, 2, 3):
        expensive, cheap, special = matched_trees(copies)
        r = BLOCK_SITES * copies
        n = expensive.n
        k = r - 1
        expected_sites = frozenset(range(r))
        expected_spans = {2: n * (n - 3) // 3 + 2 * k, 3: k * (n - 6)}
        for model in (expensive, cheap):
            forest_order(model.lines)
            if (model.touched != expected_sites or len(model.arcs) != k
                    or len(dict(model.arcs)) != k):
                raise ValueError("the affected sites do not form a distinct-source tree")
            if policy_statistics(model)["forbidden_quartets_by_site_span"] != expected_spans:
                raise ValueError("the site-span counts differ")
        lower = n + 5 * r + copies
        cheap_upper = n + 6 * r - 2 - 2 * len(special)
        reports.append({"copies": copies, "participants": n, "added_domains": k,
                        "affected_sites": r, "forbidden_quartets_by_site_span": expected_spans,
                        "first_tree_lower": lower, "second_tree_upper": cheap_upper,
                        "proved_gap_lower": lower - cheap_upper})
    return reports


def check_layout(model, special=(), *, sample=None):
    layout = rootward_layout(model, special, p=PRIME)
    ordinary = model.touched - set(special)
    root = next(iter(model.touched - dict(model.arcs).keys()))
    for site in range(model.n // 3):
        widths = tuple(len(layout.rows[3 * site + i]) for i in range(3))
        expected = (2, 2, 3) if site == root or site in special else (
            (3, 3, 3) if site in ordinary else (1, 1, 1)
        )
        if widths != expected:
            raise ValueError("a layout violates its width prescription")
    result = certify_layout(layout, model.domains, sample=sample, check_fives=sample is None)
    return {"participants": model.n, "sample_per_large_coalition_size": sample, **result}


def check_layouts():
    binary_arcs = ((1, 0), (2, 0), (3, 1), (4, 1), (5, 2), (6, 2))
    ordinary = Overlaps(27, binary_arcs)
    ordinary_stem = tuple((i, 0) for i in range(1, 6))
    special_stem = tuple((i + 5, i) for i in range(1, 5))
    subdivided = Overlaps(36, (*ordinary_stem, *special_stem))
    expensive, cheap, special = matched_trees(1)
    return {
        "prime": str(PRIME),
        "ordinary_small_tree": check_layout(ordinary),
        "small_star_with_four_subdivisions_and_one_short_arm": check_layout(subdivided, range(6, 10)),
        "first_tree": check_layout(expensive, sample=512),
        "second_tree": check_layout(cheap, special, sample=512),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {"lower_bound": check_lower_bound(), "families": check_family_counts(), "layouts": check_layouts()}
    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
