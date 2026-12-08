"""Audit the terminal-plane case space using exact affine rank tests."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from verify_path_interfaces import annihilator
from verify_r5_foundations import integer_rank


# Coordinates d1, d2, g0, g2. The last basis row is optional.
FIXED = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
         (0, 0, 1, 1), (1, 0, 1, 0), (0, 1, 0, 1))
LINES = ((1, 0, 0), (0, 1, 0), (1, -1, 0), (1, 0, 1), (1, -1, 1))
REPRESENTATIVES = (
    (0, 0), (-1, 0), (0, -1), (0, 1), (1, 0), (-1, -1), (-1, 1), (1, -1), (1, 1), (-1, -2),
)
COARSE_REPRESENTATIVES = ((0, 0), (-1, 0), (0, -1), (-1, -1), (-1, 1))


def normalized(rows):
    return annihilator(annihilator(rows, 3), 3)


def incidence_conditions(size):
    patterns = Counter()
    lines = set()
    points = set()
    for state in range(1 << size):
        vectors = tuple(v for bit, v in enumerate(FIXED[:size]) if state & 1 << bit)
        # v(x,y)=(1,0,x,y) belongs to the fixed span iff its dot product
        # with every annihilator vanishes.
        constraints = tuple((v[2], v[3], -v[0]) for v in annihilator(vectors, 4))
        affine_rank = integer_rank(row[:2] for row in constraints)
        if integer_rank(constraints) > affine_rank:
            patterns["empty"] += 1
        elif affine_rank == 0:
            patterns["all"] += 1
        elif affine_rank == 1:
            lines.add(normalized(constraints))
            patterns["line"] += 1
        else:
            points.add(normalized(constraints))
            patterns["point"] += 1
    if lines != {normalized((line,)) for line in LINES}:
        raise ValueError("an affine line was missing from the terminal incidence arrangement")
    known_intersections = {normalized((a, b)) for a, b in combinations(LINES, 2)
                           if integer_rank((a[:2], b[:2])) == 2}
    if not points <= known_intersections:
        raise ValueError("a terminal rank test has an extra point condition")
    return {"fixed_vector_subsets": 1 << size, "nominal_rank_tests": dict(patterns),
            "line_equations_ax_plus_by_equals_c": sorted(lines),
            "point_equation_systems": sorted(points)}


def verify_representatives(lines, points):
    generated = set()
    for flags in range(1 << len(lines)):
        chosen = tuple(row for bit, row in enumerate(lines) if flags & 1 << bit)
        rank = integer_rank(row[:2] for row in chosen)
        if integer_rank(chosen) != rank:
            continue
        forced = tuple(i for i, row in enumerate(lines) if integer_rank((*chosen, row)) == rank)
        if tuple(i for i in range(len(lines)) if flags & 1 << i) == forced:
            generated.add(forced)
    sampled = {tuple(i for i, (a, b, c) in enumerate(lines) if a*x+b*y == c) for x, y in points}
    if generated != sampled or len(sampled) != len(points):
        raise ValueError("the representative cases are incomplete")
    return {"patterns": len(generated), "representatives": points}


def check():
    return {"no_optional_outer_line": incidence_conditions(6),
            "with_optional_outer_line": incidence_conditions(7),
            "fixed_scale": verify_representatives(LINES, REPRESENTATIVES),
            "free_scale": verify_representatives(LINES[:3], COARSE_REPRESENTATIVES)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(check(), indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")
