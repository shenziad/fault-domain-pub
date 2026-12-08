"""Cross-check the geometric proof primitives on the archived motifs."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path

from access import instance, mask
from certificates import information, rank_inequality
from constructions import local_pair
from four_edge_path import four_edge_path_layout
from linear import RISTRETTO_ORDER as P, basis, dot, nullspace, solve
from projected_bounds import offset
from topology import Overlaps, converging_star_layout, directed_path_three_layout
from verify_r9_sparse_ranks import SINGLE, SPECS, exact, expand


ROOT = Path(__file__).resolve().parents[1]


def pure(rows, dimension):
    masks = tuple(row[dimension:] for row in rows)
    dependencies = nullspace(tuple(zip(*masks)), len(rows), P)
    return basis((tuple(dot(weights, col, P) for col in zip(*rows))[:dimension] for weights in dependencies), P)


def mask_intersection(a, b):
    if not a or not b:
        return ()
    coordinates = tuple(zip(*a, *b))
    dependencies = nullspace(coordinates, len(a) + len(b), P)
    return basis((tuple(dot(v[:len(a)], col, P) for col in zip(*a)) for v in dependencies), P)


def projected_overlap_rows(archive):
    checks = {}
    for label, result in archive.items():
        n, domains, _, _ = SPECS[label]
        core = (1 << n) - 1
        assert exact(label, result["rows"]) == result["verified_bound"]
        checked = 0
        for (op, *terms), _ in result["rows"]:
            if op != "ingleton" or terms[1] != 1 << n:
                continue
            a, _, c, d, e = terms
            f = lambda s: offset(s, core, domains)
            delta = f(a | e) + f(c | d | e) - f(a | c | e) - f(a | d | e)
            row, bound = expand(n, domains, (op, *terms))
            assert dict(row) == linear_combination([(1, information(c, d, e))])
            assert bound == delta
            checked += 1
        checks[label] = checked
    return checks


def linear_combination(terms):
    combined = Counter()
    for weight, row in terms:
        for col, coeff in row:
            if col:
                combined[col] += weight * coeff
    return {col: value for col, value in combined.items() if value}


def pair_identity():
    a, c, d, u = 1, 4, 8, 16
    M = lambda x, y: ((x | y, 1), (x, -1))
    gap = rank_inequality("ingleton", (a, d, c, u, 0), 64)[0]
    lhs = [(1, ((a, 1), (c, 1), (u, 1))), (-1, gap),
           (-2, information(a, u, 0)), (-1, information(c, d, 0))]
    rhs = [(1, row) for row in (M(a | c, u), M(a | d, c), information(a, c, u), M(d | u, a))]
    assert linear_combination(lhs) == linear_combination(rhs)


def tests_on_layout(layout, domains, people):
    checker = Counter()
    dimension = 4

    @lru_cache
    def parts(group):
        rows = layout.group_rows(group)
        return rows, pure(rows, dimension), basis((r[dimension:] for r in rows), P)

    for size in range(2, 5):
        for coalition in combinations(range(people), size):
            first = 1 << coalition[0]
            for own in product((False, True), repeat=size - 1):
                a = first | mask(j for j, marked in zip(coalition[1:], own, strict=True) if marked)
                union = mask(coalition)
                b = union ^ a
                if not b:
                    continue
                A, pure_a, qa = parts(a)
                B, pure_b, qb = parts(b)
                both, pure_both, _ = parts(union)
                f_val = offset(union, (1 << people) - 1, domains)
                assert len(pure_both) == f_val
                k = mask_intersection(qa, qb)
                primary = (*pure_a, *pure_b)
                differences = []
                for trace in k:
                    def lift(rows):
                        weights, = solve(tuple(r[dimension:] for r in rows), (trace,), P)
                        return tuple(dot(weights, values, P) for values in zip(*rows))
                    one, two = lift(A), lift(B)
                    differences.append(tuple((u - v) % P for u, v in zip(one[:dimension], two[:dimension], strict=True)))
                assert len(basis((*primary, *differences), P)) == len(pure_both)
                image = len(pure_both) - len(basis(primary, P))
                projected_intersection = len(basis(A, P)) + len(basis(B, P)) - len(basis(both, P))
                dimension_primary_intersection = len(pure_a) + len(pure_b) - len(basis(primary, P))
                assert len(k) - image == projected_intersection - dimension_primary_intersection
                checker["exact_sequences"] += 1
                checker["nonzero_release"] += int(image > 0)
    return dict(checker)


def main():
    rank_archive = json.loads((ROOT / "results/r9_sparse_rank_certificates.json").read_text())
    pair_identity()
    path = Overlaps(15, ((0, 1), (1, 2)))
    star = Overlaps(15, ((1, 0), (2, 0)))
    four = Overlaps(21, tuple((i, i + 1) for i in range(4)))
    layouts = {"single_edge": (local_pair(12), instance("pair", 6), 6),
               "two_edge_path": (directed_path_three_layout(path), path.domains[:3] + path.extra_domains, 9),
               "converging_star": (converging_star_layout(star), star.domains[:3] + star.extra_domains, 9),
               "four_edge_exact": (four_edge_path_layout(four), four.domains[:5] + four.extra_domains, 15)}
    result = {"forced_mask_intersections": projected_overlap_rows(rank_archive),
              "single_edge_nonnegative_remainder": True, "test_layouts": {}}
    for name, (layout, domains, core) in layouts.items():
        result["test_layouts"][name] = tests_on_layout(layout, tuple(map(mask, domains)), core)
    # Equal primary and mask dimensions, even the same masks, need not give equal interfaces.
    assert len(pure(((0, 1), (0, 1)), 1)) == 0
    assert len(pure(((0, 1), (1, 1)), 1)) == 1
    result["equal_dimensions_incompatible_interface_witness"] = True
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
