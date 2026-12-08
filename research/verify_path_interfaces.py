"""Check the interface identity and the actual overlap in the 39-row layout."""

import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from math import lcm
from pathlib import Path

from verify_r5_foundations import (ROOT, expected_primary_dimension, integer_basis,
                                   integer_rank, path_domains, primary_basis)


def intersection(left, right):
    """Return a rational basis of two integer row spans' intersection."""
    if not left or not right:
        return ()
    width = len(left[0])
    zero = (0,) * width
    tagged = [(*row, *zero) for row in left]
    tagged.extend((*row, *row) for row in right)
    return tuple(row[width:] for row in integer_basis(tagged) if not any(row[:width]))


def projected(rows):
    return tuple(tuple(row[4:]) for row in rows)


def annihilator(rows, width):
    """A rational basis of the linear forms vanishing on the given rows."""
    echelon = integer_basis(rows)
    pivots = tuple(next(i for i, value in enumerate(row) if value) for row in echelon)
    vectors = []
    for free in sorted(set(range(width)) - set(pivots)):
        vector = [Fraction(0) for _ in range(width)]
        vector[free] = Fraction(1)
        for row, pivot in reversed(tuple(zip(echelon, pivots, strict=True))):
            tail = sum((row[j] * vector[j] for j in range(pivot+1, width)), Fraction())
            vector[pivot] = -tail / row[pivot]
        scale = lcm(*(value.denominator for value in vector))
        vectors.append(tuple(int(scale * value) for value in vector))
    return tuple(vectors)


def join_audit(rows):
    width = len(rows[0][0])
    primary = primary_basis(width)
    left_holders = frozenset(range(9))
    right_holders = frozenset(range(6, 15))
    common_holders = left_holders & right_holders

    def shares(holders):
        return tuple(tuple(row) for i in sorted(holders) for row in rows[i])

    left = integer_basis((*primary, *shares(left_holders)))
    right = integer_basis((*primary, *shares(right_holders)))
    interface = intersection(left, right)
    shared_site = integer_basis((*primary, *shares(common_holders)))
    if integer_rank((*interface, *shared_site)) != len(interface):
        raise ValueError("the overlap does not contain the shared site")

    @lru_cache(maxsize=None)
    def trace(holders):
        return intersection(shares(holders), interface)

    domains = path_domains(5)
    target = (0, 0, 1, 1, *(0,) * (width - 4))
    views = 0
    mixed = 0
    for size in range(5):
        for members in combinations(range(15), size):
            holders = frozenset(members)
            a, b = holders & left_holders, holders & right_holders
            traces = integer_basis((*trace(a), *trace(b)))
            full = shares(holders)
            if len(traces) != len(intersection(full, interface)):
                raise ValueError(f"wrong trace dimension at {members}")
            if integer_rank((*full, *traces)) != integer_rank(full):
                raise ValueError(f"trace is not contained in its view at {members}")
            primary_part = intersection(traces, primary)
            required = expected_primary_dimension(holders, domains)
            if len(primary_part) != required:
                raise ValueError(f"wrong primary dimension at {members}")
            if (integer_rank((*primary_part, target)) == required) != (required == 4):
                raise ValueError(f"wrong recovery at {members}")

            # The quotient correction also checks the lifted intersections.
            aa, bb = shares(a), shares(b)
            mask_rank_a, mask_rank_b = integer_rank(projected(aa)), integer_rank(projected(bb))
            f_a = integer_rank(aa) - mask_rank_a
            f_b = integer_rank(bb) - mask_rank_b
            mask_overlap = mask_rank_a + mask_rank_b - integer_rank(projected((*aa, *bb)))
            lift_overlap = integer_rank(aa) + integer_rank(bb) - integer_rank((*aa, *bb))
            if f_a + f_b + mask_overlap - lift_overlap != required:
                raise ValueError(f"wrong quotient correction at {members}")
            views += 1
            mixed += not (holders <= left_holders or holders <= right_holders)
    return {"left_ambient_rank": len(left), "right_ambient_rank": len(right),
            "joined_ambient_rank": integer_rank((*left, *right)),
            "intersection_rank": len(interface), "shared_site_with_primary_rank": len(shared_site),
            "extra_shared_mask_dimensions": len(interface) - len(shared_site),
            "left_stored": len(shares(left_holders)), "right_stored": len(shares(right_holders)),
            "shared_site_stored": len(shares(common_holders)),
            "views_checked": views, "crossing_views_checked": mixed}


def minimal_seam_obstruction(left, right, shared_site):
    """Return the two distinct left mask lines and the right seam capacity."""
    left_anchor = left[shared_site[-1]]
    right_site = tuple(row for i in (0, 1, 2) for row in right[i])
    left_projection = projected(left_anchor)
    right_projection = projected(right_site)
    pair_member = shared_site[0] - 3
    left_views = ((pair_member - 1, pair_member), (pair_member, pair_member + 2))
    left_rows = [tuple(row for i in view for row in left[i]) for view in left_views]
    lines = [intersection(projected(view), left_projection) for view in left_rows]
    if tuple(map(len, lines)) != (1, 1) or integer_rank((*lines[0], *lines[1])) != 2:
        raise ValueError("the two crossing views do not demand distinct directions")
    left_primary = primary_basis(len(left_anchor[0]))
    attached_line = intersection(left_anchor, left_primary)
    for view in left_rows:
        plane = intersection(view, left_primary)
        if len(plane) != 2 or integer_rank((*plane, *attached_line)) != 2:
            raise ValueError("the attached anchor's primary line could repair the triple")
    c1 = projected(right[5])
    overlap = intersection(c1, right_projection)
    if (integer_rank(c1) != 2 or len(overlap) != 1
            or len(intersection(c1, projected(right[2]))) != 1):
        raise ValueError("the right window has a different active interface")
    right_primary = primary_basis(len(right[2][0]))
    if integer_rank((*intersection(right[2], right_primary), *intersection(right[5], right_primary))) != 1:
        raise ValueError("the right window's anchor primary lines differ")
    return {"left_pair_views": left_views, "left_required_mask_lines": lines,
            "right_anchor_mask_rank": integer_rank(c1),
            "right_anchor_mask_rank_inside_shared_site": len(overlap)}


def equal_anchor_extension_constraints(rows):
    """Necessary Plücker equations for the next anchor with the same primary line."""
    width = len(rows[0][0])
    mask_width = width - 4
    pairs = tuple(combinations(range(mask_width), 2))
    original_domains = path_domains(5)
    next_domains = (*original_domains, frozenset((12, 13, 15)))
    anchor_line = intersection(rows[14], primary_basis(width))
    if len(anchor_line) != 1:
        raise ValueError("the terminal anchor must have a single primary line")
    generators = []
    equations = ()
    forced_views = 0
    for size in range(1, 4):
        for members in combinations(range(15), size):
            people = frozenset(members)
            if expected_primary_dimension(people | {15}, next_domains) != (
                expected_primary_dimension(people, original_domains) + 1
            ):
                continue
            view = tuple(row for i in members for row in rows[i])
            if integer_rank((*view, *anchor_line)) != integer_rank(view):
                continue
            forced_views += 1
            normal_forms = annihilator(projected(view), mask_width)
            # The plane must meet this projected view. Its exterior square
            # therefore has zero pairing with every wedge of two annihilators.
            constraints = [tuple(a[i] * b[j] - a[j] * b[i] for i, j in pairs)
                           for a, b in combinations(normal_forms, 2)]
            new_basis = integer_basis((*equations, *constraints))
            if len(new_basis) > len(equations):
                generators.append({"members": members, "rank_after": len(new_basis)})
                equations = new_basis
    return {"forcing_left_views": forced_views, "plucker_coordinates": len(pairs),
            "linear_constraint_rank": len(equations),
            "linear_solution_space_dimension": len(pairs) - len(equations),
            "generating_left_views": generators}


def run(root):
    data = root / "results"
    two = json.loads((data / "path_two_edge.json").read_text())["core_rows"]
    saturated_anchor = json.loads((data / "four_edge_interface.json").read_text())["saturated_initial_anchor_rows"]
    saturated = (*two[:2], saturated_anchor, *two[3:])
    four = json.loads((data / "path_four_edge.json").read_text())
    return {"actual_four_edge_interface": join_audit(four),
            "minimal_interface_at_the_end_of_four_edges": minimal_seam_obstruction(four, saturated, (12, 13, 14)),
            "equal_anchor_extension_constraints": equal_anchor_extension_constraints(four)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    text = json.dumps(run(arguments.root), indent=2) + "\n"
    if arguments.output is None:
        print(text, end="")
    else:
        arguments.output.write_text(text)
