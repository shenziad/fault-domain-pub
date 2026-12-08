"""Classify necessary next-anchor mask incidences for the fixed four-edge core."""

import argparse
from collections import defaultdict
from itertools import combinations
import json
from math import gcd
from pathlib import Path

from verify_path_interfaces import annihilator, intersection, projected
from verify_r5_foundations import (
    ROOT, expected_primary_dimension, integer_basis, integer_rank,
    path_domains, primary_basis,
)


def primitive(vector):
    divisor = gcd(*vector)
    if next(x for x in vector if x) < 0:
        divisor = -divisor
    return tuple(x // divisor for x in vector)


def wedge(a, b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i, j in combinations(range(len(a)), 2))


def incidence_summary(groups, mask_dimension):
    subspace = None
    equations = ()
    generated = []
    empty_at = None
    for members, masks in sorted(groups, key=lambda item: (len(item[0]), item[0])):
        dual = annihilator(masks, mask_dimension)
        rows = tuple(wedge(a, b) for a, b in combinations(dual, 2))
        next_equations = integer_basis((*equations, *rows))
        if len(next_equations) > len(equations):
            generated.append((members, len(next_equations)))
        equations = next_equations
        if subspace is None:
            subspace = masks
        elif subspace:
            subspace = intersection(subspace, masks)
            if not subspace:
                empty_at = members
    return {
        "forcing_views": len(groups),
        "linear_constraint_rank": len(equations),
        "generating_views": generated,
        "common_mask_intersection_dimension": len(subspace) if subspace is not None else mask_dimension,
        "common_intersection_zero_by": empty_at,
    }, equations


def check(root):
    rows = json.loads((root / "results/path_four_edge.json").read_text())
    dimension = len(rows[0][0])
    terminal = tuple(tuple(row) for i in (12, 13) for row in rows[i])
    terminal_plane = intersection(terminal, primary_basis(dimension))
    anchor = primitive(tuple(rows[14][0]))
    if len(terminal_plane) != 2 or integer_rank((*terminal_plane, anchor)) != 2:
        raise ValueError("unexpected primary geometry at the end of the four-edge core")
    old_domains = path_domains(5)
    new_domains = (*old_domains, frozenset((12, 13, 15)))
    always = []
    special = defaultdict(list)
    for size in range(1, 4):
        for members in combinations(range(15), size):
            group = frozenset(members)
            if expected_primary_dimension(group | {15}, new_domains) != (
                expected_primary_dimension(group, old_domains) + 1
            ):
                continue
            shares = tuple(tuple(row) for i in members for row in rows[i])
            seen = intersection(shares, terminal_plane)
            if not seen:
                continue
            masks = integer_basis(projected(shares))
            entry = (members, masks)
            if len(seen) == 2:
                always.append(entry)
            else:
                special[primitive(seen[0])].append(entry)

    generic, _ = incidence_summary(always, dimension-4)
    if generic["forcing_views"] != 37 or generic["linear_constraint_rank"] != 26:
        raise ValueError("the generic next-anchor conditions differ")
    if generic["common_mask_intersection_dimension"]:
        raise ValueError("a new anchor might use a dimension outside the old mask space")

    equal_equations = None
    reports = []
    for line, extra in sorted(special.items()):
        record, equations = incidence_summary((*always, *extra), dimension-4)
        if line == anchor:
            equal_equations = equations
        reports.append({"line": line[:4], "old_terminal_anchor": line == anchor, **record})
    if equal_equations is None or len(equal_equations) != 31:
        raise ValueError("the equal-line constraint space is not five-dimensional")

    # Use the archived auxiliary column order. The kernel consists of t wedge W
    # and one bivector spanning a two-plane in W.
    t = (0, 0, 0, 0, 0, 0, 0, 1, 0)
    W = (
        (-3, -6, -1, 3, 0, 0, 0, 0, 0),
        (0, 0, 0, 0, 1, 0, 0, 0, 0),
        (0, 0, 0, 0, 0, 1, 0, 0, 0),
        (0, 0, 4, 0, 0, 0, 5, 0, 0),
    )
    p0 = (12, 24, 0, -12, 4, 6, -5, 0, 0)
    p1 = (0, 0, 4, 0, 4, 0, 5, 0, 0)
    if integer_rank((*W, p0, p1)) != 4 or integer_rank((p0, p1, t)) != 3:
        raise ValueError("the distinguished plane is not contained in W")
    generators = (*tuple(wedge(w, t) for w in W), wedge(p0, p1))
    if integer_rank(generators) != len(generators):
        raise ValueError("the exterior-square generators are dependent")
    if any(sum(a*b for a, b in zip(row, vec, strict=True))
           for row in equal_equations for vec in generators):
        raise ValueError("an exterior-square generator violates an incidence equation")
    return {
        "projected_coordinates": dimension-4,
        "generic_primary_line": generic,
        "exceptional_primary_lines": reports,
        "equal_line_plane_families": {
            "common_mask_vector": t,
            "four_space_complement": W,
            "distinguished_two_plane": (p0, p1),
            "family_containing_common_vector_parameter_dimension": 3,
            "family_inside_distinguished_three_space_parameter_dimension": 2,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(check(args.root), indent=2) + "\n"
    if args.output is None:
        print(report, end="")
    else:
        args.output.write_text(report)
