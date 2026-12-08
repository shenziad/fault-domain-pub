"""Replay the mixed-mask interface conditions on the archived path layouts."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from verify_path_interfaces import intersection, projected
from verify_r5_foundations import ROOT, integer_rank, primary_basis


def check(rows):
    primary = primary_basis(len(rows[0][0]))
    sites = len(rows) // 3

    def view(*people):
        return tuple(row for i in people for row in rows[i])

    def pure(*people):
        return intersection(view(*people), primary)

    windows = []
    for shared in range(1, sites):
        for light, other in ((shared-1, shared), (shared, shared-1)):
            a, b = 3*light, 3*light+1
            if len(rows[a]) != 2 or len(rows[b]) != 2:
                continue
            own = 3*light+2 if light < shared else 3*light+5
            owns_outer = own < len(rows)
            outer_is_shared = owns_outer and own != 2
            other_branch = [3*other, 3*other+1]
            opposite = 3*other+2 if other < shared else 3*other+5
            if opposite < len(rows):
                other_branch.append(opposite)
            pair_masks = projected(view(a,b))
            if integer_rank(pair_masks) != 2:
                raise ValueError("the light-pair masks are dependent")
            same_primary = owns_outer and integer_rank((*pure(own), *pure(3*shared+2))) == 1
            branch_checks = []
            for two in combinations(other_branch, 2):
                projected_pair = projected(view(*two))
                mask_line = intersection(pair_masks, projected_pair)
                if len(mask_line) != 1 or any(
                    intersection(mask_line, projected(view(i))) for i in (a, b)
                ):
                    raise ValueError(f"wrong mixed-mask line for {two} and {(a,b)}")
                case = {"other_branch_view": two, "mixed_mask_line_rank": len(mask_line)}
                if outer_is_shared:
                    outer_masks = projected(view(own))
                    if intersection(pair_masks, outer_masks):
                        raise ValueError("both light mask lines must be disjoint from the outer anchor")
                    k = intersection((*pair_masks,*outer_masks), projected_pair)
                    k0 = intersection(outer_masks, projected_pair)
                    common_primary = (*pure(a,b), *pure(*two))
                    if integer_rank(common_primary) != 3:
                        raise ValueError("the adjacent planes must span three dimensions")
                    added_pure = integer_rank((*common_primary, *pure(*two,own))) - 3
                    if not same_primary and added_pure:
                        raise ValueError("a distinct outer primary line already fills the three-dimensional view")
                    if added_pure == 0 and len(k) - len(k0) != 2:
                        raise ValueError("both light mask projections are needed when the outer view does not repair")
                    case.update(outer_view_repairs=bool(added_pure), mask_intersection_rank=len(k),
                                mask_intersection_inside_outer_view_rank=len(k0))
                branch_checks.append(case)
            windows.append({"light_site": light, "shared_anchor_site": shared,
                            "other_branch_site": other, "outer_anchor_shared": outer_is_shared,
                            "outer_anchor_collinear": same_primary,
                            "views": branch_checks})
    return windows


def dual_domain_checks(rows):
    primary = primary_basis(len(rows[0][0]))
    heavy = [i for i in range(0, len(rows), 3) if len(rows[i]) == len(rows[i+1]) == 3]
    checks = []
    for a, b in combinations(heavy, 2):
        left = (*rows[a], *rows[a+1])
        right = (*rows[b], *rows[b+1])
        left_primary = intersection(left, primary)
        right_primary = intersection(right, primary)
        if integer_rank((*left_primary, *right_primary)) != 3:
            continue
        if any(integer_rank((*left_primary, *intersection(rows[j], primary))) != 3 for j in (b, b+1)):
            continue
        if any(integer_rank((*right_primary, *intersection(rows[j], primary))) != 3 for j in (a, a+1)):
            continue
        k = intersection(projected(left), projected(right))
        left_domain = projected((*left, *rows[a+2]))
        right_domain = projected((*right, *rows[b+2]))
        left_forced = tuple(v for j in (b, b+1) for v in intersection(left_domain, projected(rows[j])))
        right_forced = tuple(v for j in (a, a+1) for v in intersection(right_domain, projected(rows[j])))
        forced = integer_rank((*intersection(k,left_forced), *intersection(k,right_forced)))
        if forced >= len(k):
            raise ValueError("the two-domain conditions exhausted the joint mask space")
        checks.append({"sites": (a//3, b//3), "joint_mask_rank": len(k),
                       "forced_zero_lift_rank": forced})
    return checks


def report(root):
    result = {}
    heavy_checks = {}
    for label in ("two", "three", "four"):
        rows = json.loads((root / f"results/path_{label}_edge.json").read_text())
        if isinstance(rows, dict):
            rows = rows["core_rows"]
        result[label+"_edge_width_windows"] = check(rows)
        heavy_checks[label] = dual_domain_checks(rows)
    result["heavy_pairs_with_three_dimensional_primary_sum"] = heavy_checks
    four = json.loads((root / "results/path_four_edge.json").read_text())
    initial_pair = projected((*four[0], *four[1]))
    initial_anchor_intersection = intersection(initial_pair, projected(four[2]))
    if len(initial_anchor_intersection) != 1:
        raise ValueError("the archived first station no longer has the one-dimensional obstruction")
    result["four_edge_prepend_obstruction"] = {
        "initial_light_pair_mask_rank": integer_rank(initial_pair),
        "intersection_with_initial_anchor_masks": initial_anchor_intersection,
        "intersection_rank": len(initial_anchor_intersection),
    }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.dumps(report(args.root), indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")
