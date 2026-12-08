"""Construct and independently audit the optimal seven- and eight-edge paths."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from check_path_width_language import report as width_report
from verify_five_edge_path import TARGET, audit_saturated_boundary, five_core, prepend_core, saturated_four_core
from verify_six_edge_path import WIDTHS as SIX_WIDTHS, six_core
from verify_r5_foundations import ROOT, audit_core


SATURATED_SIX_ANCHOR = (
    (3, 0, 3, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (0, -249, 0, 0, 4, 4, 0, 0, 0, 0, 0, 0, 0, 1, 0),
    (0, 42, -51, 0, 18, 18, 2, 0, 0, 0, 0, 0, 0, 0, 0),
)
SEVEN_PRIMARIES = ((5, 6, -1, -6), (6, 9, -3, -10), (1, 3, -2, -4))
SEVEN_LIFTS = (
    (Fraction(7117, 102), 0, 0, 0),
    (0, -249, 0, 0),
    (Fraction(-2669, 24), Fraction(65921, 72), 0, 0),
    (Fraction(18169, 102), 0, 0, 0),
)
SEVEN_MASK_COEFFICIENTS = ((4, 4, 1, 0), (-2, 3, 1, 0), (-1, 2, 0, 1))
SEVEN_WIDTHS = (3, 3, 3, *SIX_WIDTHS)
EIGHT_PRIMARIES = ((9, -45, 10, -34), (13, -69, 16, -49), (4, -24, 6, -15))
EIGHT_MASKS = (
    (1205, 1206, 77, 480, 1, -1, 0, 0, 0, 482, 32, 6),
    (-595, -594, -43, -240, 1, -1, 0, 0, 0, -238, -16, 0),
)
EIGHT_ANCHOR_LIFT = (Fraction(-5383723, 8721), Fraction(1507738, 2907), 0, 0)
EIGHT_WIDTHS = (2, 2, 3, *SEVEN_WIDTHS)


def saturated_six_core(six):
    return (*six[:2], SATURATED_SIX_ANCHOR, *six[3:])


def seven_core(saturated):
    mixed = tuple(a+b for a,b in zip(saturated[0][1][4:], saturated[1][1][4:], strict=True))
    common = (4, 4, 0, 0, 0, 0, 0, 0, 0, 1, 0)
    outer = tuple(x//3 for x in saturated[5][2][4:])
    other = (9, 9, 1, 0, 0, 0, 0, 0, 0, 0, 0)
    return prepend_core(saturated, SEVEN_PRIMARIES, (mixed, common, outer, other),
                        SEVEN_LIFTS, SEVEN_MASK_COEFFICIENTS)


def eight_core(seven):
    return prepend_core(seven, EIGHT_PRIMARIES, EIGHT_MASKS,
                        ((0, 0, 0, 0), EIGHT_ANCHOR_LIFT), (None, None, (0, 1)))


def report(root):
    six = six_core(five_core(saturated_four_core(root)))
    saturated = saturated_six_core(six)
    saturated_info = audit_core(saturated, (*TARGET, 0), SIX_WIDTHS)
    seven = seven_core(saturated)
    eight = eight_core(seven)
    widths = width_report(9)["sites"]
    result = {"saturated_six_edge": {**saturated_info, **audit_saturated_boundary(saturated)}}
    for name, rows, profile, minimum in (("seven", seven, SEVEN_WIDTHS, 16),
                                          ("eight", eight, EIGHT_WIDTHS, 17)):
        target = (*TARGET, *(0,) * (len(rows[0][0])-len(TARGET)))
        sites = len(rows)//3
        if widths[str(sites)]["minimum_extras"] != minimum:
            raise ValueError(f"the lower bound changed for {name} edges")
        certificate = audit_core(rows, target, profile)
        if certificate["stored"] != 2*len(rows)+minimum:
            raise ValueError(f"the audited layout does not attain the lower bound for {name} edges")
        result[name+"_edge"] = {**certificate, "target": target, "core_rows": rows,
                                "width_lower_bound": widths[str(sites)]}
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

