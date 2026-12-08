"""Expand scalar proof certificates without the unit-width case substitutions."""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path

from verify_r5_foundations import ROOT, conditional_inequality


PATH = (9, (7, 56, 448, 35, 280))
STAR = (7, (14, 7, 112, 49))
STAR_WITH_DESTINATION = (9, (7, 56, 448, 28, 196))


def rank_terms(row, limit):
    kind, *values = row
    if kind == "monotonicity":
        a, b = values
        if a & b != a:
            raise ValueError("monotonicity is missing containment")
        return ((b, 1), (a, -1))
    if kind == "submodularity":
        c, a, b = values
        if not a or not b or c & (a | b) or a & b:
            raise ValueError("a submodularity row has unexpected intersections")
        return ((a | c, 1), (b | c, 1), (a | b | c, -1), (c, -1))
    if kind != "ingleton":
        raise ValueError(f"unsupported rank row {kind}")
    terms, rhs = conditional_inequality(row, None, limit=limit)
    if rhs:
        raise ValueError("unexpected constant in a conditional Ingleton expression")
    return terms


def primary_dimension(group, domains):
    size = group.bit_count()
    return 4 if size >= 5 else size - int(any(group & d == d for d in domains))


def increment(group, domains, hub, branches):
    if not group:
        return (), 1
    if group & hub or any((group & branch).bit_count() >= 2 for branch in branches):
        return (), 0
    if primary_dimension(group, domains) == 4:
        return (), 0
    return (("t", group),), 0


def rank_expression(full, n, domains, anchored):
    if not 0 <= full < (4 << n):
        raise ValueError("rank row has an unknown variable")
    mask = (1 << n) - 1
    s = full & mask
    terms = (("q", s),) if s else ()
    if full & (mask + 1):
        return terms, 4
    dim = primary_dimension(s, domains)
    if not full & (2 * (mask + 1)):
        return terms, dim
    if anchored is None:
        return terms, dim + int(dim < 4)
    more, value = increment(s, domains, *anchored)
    return (*terms, *more), dim + value


def sum_rows(rows, motif, anchored=None):
    n, domains = motif
    coefficients = defaultdict(Fraction)
    constant = Fraction()
    for row, weight in rows:
        weight = Fraction(weight)
        if weight <= 0:
            raise ValueError("sum contains a nonpositive weight")
        kind, *values = row
        if kind == "dimension":
            # Width caps enter the manuscript's contradiction only after the
            # uncapped inequality has been obtained.
            continue
        if kind == "increment":
            s, sign = values
            if sign not in (-1, 1) or anchored is None or not 0 < s < 1 << n:
                raise ValueError("bad increment bound")
            terms, value = increment(s, domains, *anchored)
            for term in terms:
                coefficients[term] += weight * sign
            constant += weight * (sign * value + int(sign == -1))
            continue
        for group, sign in rank_terms(row, 4 << n):
            terms, value = rank_expression(group, n, domains, anchored)
            constant += weight * sign * value
            for term in terms:
                coefficients[term] += weight * sign
    return {f"{name}({mask})": str(value) for (name, mask), value in sorted(coefficients.items()) if value}, str(constant)


def hub_source_anchor_sum():
    """Expand the thirteen rows in the longer-paths and stars appendix."""
    holders = "uvdabcABCVL"

    def mask(names):
        return sum(1 << holders.index(name) for name in names)

    rows = [(("monotonicity", mask(a + "V"), mask(a + b + "V")), 1)
            for a, b in (("bABC", "d"), ("abc", "d"), ("dbAB", "c"))]
    shannon_rows = (
        ("d", "a", "bV", 1), ("d", "B", "bcAV", 1), ("d", "c", "ab", 1),
        ("d", "C", "bAB", 1), ("b", "c", "", 1), ("c", "A", "db", 1),
        ("d", "b", "L", 2), ("d", "c", "Lb", 1), ("d", "A", "Lb", 1),
        ("c", "B", "LbA", 1),
    )
    rows.extend((("submodularity", mask(e), mask(a), mask(b)), weight)
                for a, b, e, weight in shannon_rows)
    derived = sum_rows(rows, STAR_WITH_DESTINATION, (4, (3, 56, 448)))
    if derived != ({"q(4)": "2", "q(32)": "1"}, "-4"):
        raise ValueError("the hub to source rank identity did not reproduce")
    return derived


def report(root):
    data = root / "results"

    def load(name):
        return json.loads((data / f"{name}.json").read_text())

    projected_motifs = {"consecutive_path_anchors": PATH, "internal_path_anchor": PATH,
                        "converging_star_hub": STAR, "light_destination_anchor": STAR_WITH_DESTINATION}
    projected = {name: sum_rows(rows, projected_motifs[name])
                 for name, rows in load("projected_bounds").items()}
    if projected != {
        "consecutive_path_anchors": ({"q(2)": "1", "q(4)": "1", "q(32)": "1"}, "-4"),
        "internal_path_anchor": ({"q(16)": "1", "q(32)": "2"}, "-4"),
        "converging_star_hub": ({"q(1)": "4", "q(16)": "1", "q(32)": "2"}, "-8"),
        "light_destination_anchor": ({"q(2)": "1", "q(4)": "1", "q(32)": "1"}, "-4"),
    }:
        raise ValueError("a projected identity differs from the manuscript")
    branch = {name: sum_rows(rows, STAR, (1, (14, 112)))
              for name, rows in load("anchor_line_bounds").items()}
    if branch["light-hub-outer-equal"] != ({"q(1)": "1", "t(8)": "1"}, "-2"):
        raise ValueError("the outer-anchor increment bound did not reproduce")
    if branch["light-hub-low-signer"] != ({"q(1)": "1", "q(32)": "1", "t(64)": "-1"}, "-2"):
        raise ValueError("the pair width bound did not reproduce")
    if (branch["light-pair-low-outer-0-1"] != ({"q(2)": "1", "q(4)": "1", "q(64)": "1", "t(8)": "1"}, "-4")
            or branch["light-pair-low-outer-1-1"] != ({"q(2)": "2", "q(4)": "1", "q(64)": "1", "t(8)": "-1"}, "-4")):
        raise ValueError("the two low-pair sums did not cancel the outer increment")
    terminal = {name: sum_rows(rows, PATH, (32, (7, 280)))
                for name, rows in load("path_endpoint_line_bounds").items()}
    if terminal["two_light_final_anchors"] != ({"q(32)": "2", "q(256)": "1"}, "-4"):
        raise ValueError("the last two anchors' bound did not reproduce")
    return {"group_codes": "decimal subset masks in the r5 certificate order",
            "constant_units": "dimension of the secret",
            "projected": projected, "shared_anchor": branch, "terminal": terminal,
            "hub_to_source_anchor": hub_source_anchor_sum()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(report(args.root), indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")
