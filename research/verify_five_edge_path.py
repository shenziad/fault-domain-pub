"""Construct and independently audit the optimal five-edge directed path."""

import argparse
from fractions import Fraction
from itertools import product
import json
from math import lcm
from pathlib import Path

from check_path_width_language import CHOICES, HEAVY, LIGHT, allowed_tail
from verify_path_interfaces import intersection, projected
from verify_r5_foundations import ROOT, audit_core, integer_basis, integer_rank


SATURATED_ANCHOR = (
    (1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (0, 0, 17, 52, 3, 6, 3, 0, 3, -3, 0, 0, 0),
    (0, 0, 0, 8, 0, 0, 0, 1, 0, 0, 0, 0, 0),
)
MASKS = (
    (1, 1, 0, 0, 0, 0, 0, 0, 0),  # x + y
    (0, 0, 0, 1, 0, 0, 0, 0, 0),  # u
    (0, 0, 1, 0, 0, 0, 0, 0, 0),  # r
    (1, 2, 1, 0, 1, -1, 0, 0, 0),  # w
)
LIFTS = (
    (-1, Fraction(13, 3), 3, 3),
    (-1, 0, Fraction(-27, 2), -1),
    (0, -18, Fraction(-21, 2), 1),
    (-3, 2, 0, -3),
)
NEW_PRIMARY = ((7, 0, 6, 4), (10, 0, 9, 6), (3, 0, 3, 2))
NEW_MASK_COEFFICIENTS = ((3, 2, 1, 0), (-3, 4, 1, 0), (-4, 0, -4, 1))
FOUR_WIDTHS = (2, 2, 3, 3, 3, 3, 2, 2, 3, 3, 3, 3, 2, 2, 3)
FIVE_WIDTHS = (3, 3, 3, *FOUR_WIDTHS)
TARGET = (1, -3, 9, -27, *(0,) * 10)


def integral(row):
    multiplier = lcm(*(Fraction(x).denominator for x in row))
    return tuple(int(multiplier * x) for x in row)


def linear_combination(coefficients, rows):
    return tuple(sum(a * b for a, b in zip(coefficients, column, strict=True))
                 for column in zip(*rows, strict=True))


def saturated_four_core(root):
    data = json.loads((root / "results/path_four_edge.json").read_text())
    rows = tuple(tuple(map(tuple, block)) for block in data)
    return (*rows[:2], SATURATED_ANCHOR, *rows[3:])


def prepend_core(suffix, primaries, masks, lifts, coefficients):
    new_site = []
    for label, primary, second_mask in zip((2, 3, 4), primaries, coefficients, strict=True):
        point = (*primary, *(0,) * (len(masks[0])+1))
        evaluation = (*(label*x for x in (*lifts[0], *masks[0])), 1)
        rows = [point, evaluation]
        if second_mask is not None:
            rows.append((*linear_combination(second_mask, lifts),
                         *linear_combination(second_mask, masks), 0))
        new_site.append(tuple(map(integral, rows)))
    return (*new_site, *(tuple((*row, 0) for row in block) for block in suffix))


def five_core(saturated):
    return prepend_core(saturated, NEW_PRIMARY, MASKS, LIFTS, NEW_MASK_COEFFICIENTS)


def audit_saturated_boundary(rows):
    pair_masks = integer_basis(projected((*rows[0], *rows[1])))
    anchors = tuple(integer_basis(projected(rows[i])) for i in (2, 5))
    together = integer_basis((*anchors[0], *anchors[1]))
    if len(pair_masks) != 2 or len(together) != 3 or intersection(pair_masks, together):
        raise ValueError("the saturated head has the wrong three independent mask directions")
    if rows[2][0] != rows[5][0] or len(intersection(*anchors)) != 1:
        raise ValueError("the first anchors must share their primary line and one mask line")
    return {"first_site_mask_rank": integer_rank((*pair_masks, *anchors[0])),
            "coincident_anchor_lines": True,
            "light_pair_mask_rank": len(pair_masks),
            "two_anchor_mask_rank": len(together),
            "first_pair_mask_intersection_with_both_anchors": 0}


def audit_width_lower_bound():
    feasible = (w for w in product(CHOICES, repeat=6)
                if all(allowed_tail(w[:i]) for i in range(2, len(w)+1)))
    least = 18
    equality = []
    for widths in feasible:
        cost = sum(map(sum, widths))
        if cost < least:
            least, equality = cost, []
        if cost == least:
            equality.append(widths)
    if least != 12 or any(w not in (LIGHT, HEAVY) for v in equality for w in v):
        raise ValueError("the short-window lower bound did not produce the expected cases")
    tags = {LIGHT: "L", HEAVY: "H"}
    profiles = sorted("".join(tags[w] for w in widths) for widths in equality)
    if profiles != ["HLHLHL", "LHHLHL", "LHLHHL", "LHLHLH"]:
        raise ValueError("an equality profile changed")
    return {"extra_symbols_above_two_per_core_holder": least,
            "core_store_lower_bound": 36+least, "equality_profiles": profiles}


def report(root):
    sat = saturated_four_core(root)
    rows = five_core(sat)
    sat_report = audit_core(sat, (0, 0, 1, 1, *(0,) * 9), FOUR_WIDTHS)
    five_report = audit_core(rows, TARGET, FIVE_WIDTHS)
    return {"saturated_four_edge": {**sat_report, **audit_saturated_boundary(sat)},
            "five_edge": {**five_report, "target": TARGET, "core_rows": rows},
            "width_lower_bound": audit_width_lower_bound()}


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

