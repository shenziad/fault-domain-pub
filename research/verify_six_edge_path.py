"""Construct and independently audit the optimal six-edge directed path."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from check_path_width_language import HEAVY, LIGHT, report as width_report
from verify_five_edge_path import FIVE_WIDTHS, TARGET, five_core, prepend_core, saturated_four_core
from verify_r5_foundations import ROOT, audit_core


NEW_PRIMARY = ((-25, 44, 41, 26), (-39, 66, 60, 38), (-14, 22, 19, 12))
MIXED_MASK = (15, 15, 1, 6, 0, 0, 0, 0, 0, 6)
ANCHOR_MASK = (-9, -9, 1, 6, 0, 0, 0, 0, 0, 0)
ANCHOR_LIFT = (0, Fraction(-1465, 12), Fraction(-1763, 24), 0)
WIDTHS = (2, 2, 3, *FIVE_WIDTHS)


def six_core(five):
    return prepend_core(five, NEW_PRIMARY, (MIXED_MASK, ANCHOR_MASK),
                        ((0, 0, 0, 0), ANCHOR_LIFT), (None, None, (0, 1)))


def report(root):
    five = five_core(saturated_four_core(root))
    rows = six_core(five)
    target = (*TARGET, 0)
    certificate = audit_core(rows, target, WIDTHS)
    width = width_report(7)["sites"]["7"]
    if (width["minimum_extras"] != 13 or width["profile_count"] != 1
            or width["profiles"] != [(LIGHT, HEAVY, LIGHT, HEAVY, LIGHT, HEAVY, LIGHT)]):
        raise ValueError("the seven-site width bound differs from the optimal layout")
    return {"six_edge": {**certificate, "target": target, "core_rows": rows},
            "width_lower_bound": {"extra_symbols_above_two_per_core_holder": 13,
                                  "core_store_lower_bound": 55,
                                  "equality_profile": "LHLHLHL"}}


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

