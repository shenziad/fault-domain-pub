"""Independently rebuild the graph witnesses, endpoint sums and star layout."""

import argparse
from itertools import combinations, permutations
import json
from pathlib import Path
from random import Random

from verify_r5_foundations import (
    ROOT, combine, expected_primary_dimension, integer_rank, marginal_rows,
    path_domains, primary_basis,
)


def authorization(n, domains):
    masks = [sum(1 << i for i in d) for d in domains]
    return tuple(
        s.bit_count() >= 5 or (s.bit_count() == 4 and all(s & d != d for d in masks))
        for s in range(1 << n)
    )


def witness_edges(n, domains):
    allowed = authorization(n, domains)
    universe = set(range(n))
    edges = set()
    for fixed in combinations(range(n), 2):
        q = sum(1 << i for i in fixed)
        for vertices in permutations(sorted(universe - set(fixed)), 4):
            a, b, c, d = (1 << i for i in vertices)
            if (not allowed[q | b] and not allowed[q | a | c]
                    and allowed[q | a | b] and allowed[q | b | c]):
                if allowed[q | c | d] and not allowed[q | a | d]:
                    edges.add(tuple(sorted(vertices[1:3])))
                if allowed[q | a | c | d] and not allowed[q | c | d]:
                    edges.add(tuple(sorted(vertices[:2])))
    return edges


def verify_witnesses():
    motif = tuple(map(frozenset, ((0, 1, 2), (0, 1, 3), (3, 4, 5))))
    pair_edges = witness_edges(7, motif)
    representatives = ((0, 2), (2, 4), (3, 4), (4, 6), (0, 6), (2, 6), (3, 6))
    if not set(representatives) <= pair_edges:
        raise ValueError("a common-source witness is missing")
    if any((i, 6) not in pair_edges for i in range(6)):
        raise ValueError("the pair restriction lost an exterior edge")
    core_path_edges = witness_edges(9, path_domains(3))
    required = set(combinations(range(9), 2)) - {(0, 1), (3, 4), (6, 7)}
    if core_path_edges != required:
        raise ValueError("the path witness graph differs on three sites")
    return {
        "pair_motif_witness_edges": len(pair_edges),
        "pair_motif_exterior_edges": 6,
        "common_source_representative_edges": [list(e) for e in representatives],
        "three_site_path_witness_edges": len(core_path_edges),
    }


def verify_endpoints(root):
    records = json.loads((root / "results/chain-endpoints.json").read_text())
    keep = (0, 1, 3, 4, 5, 6, 7, 8)
    index = {i: j for j, i in enumerate(keep)}
    domains = tuple(frozenset(index[i] for i in group)
                    for group in path_domains(3) if set(keep) >= group)
    base = tuple(marginal_rows(len(keep), authorization(len(keep), domains)))
    targets = {
        (0, 1): {0: 1, 1: 4, 5: 1, 6: 1, 8: 1},
        (6, 7): {0: 1, 1: 1, 6: 3, 7: 2, 8: 1},
    }
    checked = {}
    for record in records:
        light = tuple(record["one_symbol"])
        if (tuple(record["keep"]) != keep or light in checked
                or record["sites"] != [0, 1, 2] or record["proved"] != "1"):
            raise ValueError("incorrect data for an endpoint certificate")
        caps = tuple((((1 << pos, -1),), -1 if name in light else -2)
                     for pos, name in enumerate(keep))
        if combine((*base, *caps), record["terms"]) != ({}, 1):
            raise ValueError("endpoint certificate failed under the share caps")
        unrestricted = tuple((i, w) for i, w in record["terms"] if i < len(base))
        expected = {1 << index[i]: value for i, value in targets[light].items()}
        if combine(base, unrestricted) != (expected, 12):
            raise ValueError("endpoint certificate did not give the stated entropy inequality")
        checked[light] = {"ordinary_rows": len(unrestricted), "rhs": 12}
    if set(checked) != set(targets):
        raise ValueError("missing an endpoint certificate")
    return {f"{a}-{b}": result for (a, b), result in checked.items()}


def localized_star(k, exterior_sites):
    """Read the affine and split-form recipe and test it over the rationals."""
    n = 3 * (k + 1 + exterior_sites)
    dimension = 8 + 2*k
    rng = Random(23203 + k)
    basis = [tuple(int(i == j) for i in range(dimension)) for j in range(dimension)]
    u0, u1, t0, t1, r0, r1, a0, b0 = basis[:8]

    def sum_rows(*terms):
        return tuple(sum(c*r[j] for c, r in terms) for j in range(dimension))

    def poly(t):
        return sum_rows((1, r0), (t, r1), (t*t, t0), (t*t*t, t1))

    anchors = (2,) + tuple(3*i for i in range(1, k+1))
    center = (0, 1, *anchors)
    rows = [[] for _ in range(n)]
    for i, participant in enumerate(center):
        rows[participant].append(sum_rows((1, u0), (i+1, u1)))
    rows[0].extend((poly(0), a0))
    rows[1].extend((poly(0), b0))
    for i, anchor in enumerate(anchors):
        rows[anchor].append(poly(i+1))
        if not i:
            continue
        y = sum_rows((rng.randrange(-2000, 2001), u0), (rng.randrange(-2000, 2001), u1),
                     (1, t0), (3*(k+1)+i, t1))
        m, b = basis[6+2*i:8+2*i]
        rows[anchor+1].extend((sum_rows((1, rows[anchor][0]), (1, y)), m, b))
        rows[anchor+2].extend((sum_rows((1, rows[anchor][0]), (2, y)),
                               sum_rows((1, poly(i+1)), (1, y), (-1, m)),
                               sum_rows((1, a0), (1, b0), (1, t1), (-1, b))))
    for j in range(3*(k+1), n, 3):
        x, y = (tuple(rng.randrange(-2000, 2001) for _ in range(4)) + (0,)*(dimension-4)
                for _ in range(2))
        for i in range(3):
            rows[j+i].append(sum_rows((1, x), (i+1, y)))

    domains = tuple(frozenset(range(j, j+3)) for j in range(0, n, 3)) + tuple(
        frozenset((0, 1, anchor)) for anchor in anchors[1:])
    target = tuple(rng.randrange(-2000, 2001) for _ in range(4)) + (0,)*(dimension-4)
    count = authorized = 0
    for size in range(5):
        for holders in combinations(range(n), size):
            view = tuple(row for i in holders for row in rows[i])
            rank = integer_rank(view)
            dims = rank + 4 - integer_rank((*view, *primary_basis(dimension)))
            expected = expected_primary_dimension(frozenset(holders), domains)
            if dims != expected or (integer_rank((*view, target)) == rank) != (expected == 4):
                raise ValueError(f"incorrect localized-star rank at {holders}")
            count += 1
            authorized += expected == 4
    widths = tuple(map(len, rows))
    if sum(widths) != n+5*k+5 or max(widths) != 3 or any(w != 1 for w in widths[3*(k+1):]):
        raise ValueError("incorrect storage charge")
    return {"participants": n, "stored": sum(widths), "views_through_four": count,
            "authorized_quartets": authorized}


def check(root):
    return {
        "witnesses": verify_witnesses(),
        "path_endpoints": verify_endpoints(root),
        "localized_stars": {k: localized_star(k, 2) for k in (2, 3, 4)},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    text = json.dumps(check(args.root), indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")
