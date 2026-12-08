"""Replay the exterior-square obstruction for the fixed 39-row path core."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from sympy import Poly, QQ, Symbol, factor_list

from verify_r5_foundations import ROOT, expected_primary_dimension, path_domains


STEPS = (
    ((12, 14), "force_mask_meet"),
    ((13, 14), "force_mask_meet"),
    ((8, 9, 12), "force_mask_meet"),
    ((9, 11, 12), "force_mask_meet"),
    ((11, 14), "zero_increment"),
    ((9, 10, 11), "zero_increment"),
    ((9, 10, 14), "zero_increment"),
    ((11, 12, 14), "one_increment"),
    ((14,), "zero_increment"),
    ((8, 9), "zero_increment"),
    ((8, 10), "zero_increment"),
    ((9, 10), "zero_increment"),
    ((9, 11), "zero_increment"),
    ((12, 14), "one_increment"),
)


class RowSpace:
    """Exact echelon space retaining every parameter-dependent pivot."""

    def __init__(self, width, field, pivots):
        self.width = width
        self.field = field
        self.rows = {}
        self.parameter_pivots = pivots

    def remainder(self, row):
        reduced = list(row)
        for pivot in sorted(self.rows):
            factor = reduced[pivot]
            if factor:
                for i, value in enumerate(self.rows[pivot]):
                    if value:
                        reduced[i] -= factor*value
        return reduced

    def add(self, row):
        reduced = self.remainder(row)
        pivot = next((i for i, value in enumerate(reduced) if value), None)
        if pivot is None:
            return
        value = reduced[pivot]
        numerator = getattr(value, "numer", None)
        if numerator is not None and numerator.degree() > 0:
            self.parameter_pivots.add(numerator.monic())
        self.rows[pivot] = tuple(term/value for term in reduced)

    def contains(self, rows):
        return all(not any(self.remainder(row)) for row in rows)

    def annihilator(self):
        for column in sorted(set(range(self.width)) - self.rows.keys()):
            form = [self.field.zero]*self.width
            form[column] = self.field.one
            for pivot in reversed(sorted(self.rows)):
                form[pivot] = -sum(
                    (a*b for a, b in zip(self.rows[pivot][pivot+1:], form[pivot+1:], strict=True)),
                    self.field.zero,
                )
            yield tuple(form)


def verify_case(rows, terminal_line, field, parameter_pivots):
    primary_pivot = next(i for i, value in enumerate(terminal_line) if value)
    terminal_line = tuple(value/terminal_line[primary_pivot] for value in terminal_line)
    primary = tuple(i for i in range(4) if i != primary_pivot)
    domains = (*path_domains(5), frozenset((12, 13, 15)))
    pairs = tuple(combinations(range(12), 2))
    standard = tuple(tuple(field(i == j) for i in range(12)) for j in range(12))
    equations = RowSpace(len(pairs), field, parameter_pivots)

    def wedge(a, b):
        return tuple(a[i]*b[j]-a[j]*b[i] for i, j in pairs)

    result = []
    for members, method in STEPS:
        full = RowSpace(12, field, parameter_pivots)
        masks = RowSpace(9, field, parameter_pivots)
        for participant in members:
            for row in rows[participant]:
                coordinates = tuple(field(row[i])-field(row[primary_pivot])*terminal_line[i]
                                    for i in primary)
                mask = tuple(map(field, row[4:]))
                full.add((*coordinates, *mask))
                masks.add(mask)

        # The primary quotient removes the proposed anchor line. Restore its
        # dimension once in the primary rank before calculating the increment.
        old_primary_rank = len(full.rows) - len(masks.rows) + 1
        f = expected_primary_dimension(frozenset((*members, 15)), domains)
        increment = f - old_primary_rank
        if increment != (0 if method == "zero_increment" else 1):
            raise ValueError(f"unexpected required increment at {members}")

        mask_normals = tuple((field.zero,)*3 + form for form in masks.annihilator())
        full_normals = tuple(full.annihilator())
        meet_mask = tuple(wedge(a, b) for a, b in combinations(mask_normals, 2))
        meet_full = tuple(wedge(a, b) for a, b in combinations(full_normals, 2))
        if method == "force_mask_meet":
            added = meet_mask
        elif method == "zero_increment":
            if not equations.contains(meet_mask):
                raise ValueError(f"the plane is not yet known to meet the mask preimage at {members}")
            added = meet_full
        else:
            if not equations.contains(meet_full):
                raise ValueError(f"the plane is not yet known to meet the lifted space at {members}")
            added = tuple(wedge(form, coordinate) for form in mask_normals for coordinate in standard)

        before = len(equations.rows)
        for constraint in added:
            equations.add(constraint)
        if len(equations.rows) == before:
            raise ValueError(f"the listed step adds no equations at {members}")
        result.append({"old_holders": members, "step": method, "constraint_rank": len(equations.rows)})

    mask_coordinates = (tuple(field(p == q) for q in pairs) for p in pairs if p[0] >= 3)
    if not equations.contains(mask_coordinates):
        raise ValueError("the mask projection of the new bivector may be nonzero")
    return result


def report(root):
    rows = json.loads((root / "results/path_four_edge.json").read_text())
    d = tuple(rows[14][0][:4])
    g = tuple(a-b for a, b in zip(rows[12][0][:4], d, strict=True))
    if not d[0] or g[0]:
        raise ValueError("the primary quotient chart needs a constant nonzero pivot")
    field = QQ.frac_field("z")
    z, = field.gens
    pivots = set()
    generic = verify_case(rows, tuple(field(a)+z*field(b) for a, b in zip(d, g, strict=True)), field, pivots)

    # Every division in the symbolic replay is by a constant or one of these
    # pivot factors. Specialize all nonzero roots, then check the line at infinity.
    symbol = Symbol("z")
    roots = set()
    for element in pivots:
        for factor, _ in factor_list(element.as_expr(), symbol)[1]:
            polynomial = Poly(factor, symbol, domain=QQ)
            if polynomial.degree() != 1:
                raise ValueError("a non-linear exceptional pivot requires another field case")
            slope, constant = polynomial.all_coeffs()
            roots.add(QQ.from_sympy(-constant/slope))
    if QQ.zero not in roots:
        raise ValueError("the equal anchor line must be outside the generic replay")
    cases = {}
    for value in sorted(roots - {QQ.zero}):
        line = tuple(QQ(a)+value*QQ(b) for a, b in zip(d, g, strict=True))
        cases[str(value)] = verify_case(rows, line, QQ, set())[-1]["constraint_rank"]
    cases["infinity"] = verify_case(rows, tuple(map(QQ, g)), QQ, set())[-1]["constraint_rank"]
    return {
        "old_terminal_primary_vector": d,
        "direction_in_its_pair_plane": g,
        "symbolic_chart": "D(z) = d + z*g",
        "generic_rank_trace": generic,
        "ordinary_exterior_square_coordinates": 66,
        "projected_exterior_square_coordinates_forced_zero": 36,
        "nonzero_exceptional_parameters_verified": cases,
        "remaining_primary_line": "z = 0",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    text = json.dumps(report(args.root), indent=2) + "\n"
    if args.output is None:
        print(text, end="")
    else:
        args.output.write_text(text)
