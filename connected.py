"""Scalar layouts for domains joined through a common pair of signers."""

import argparse
import json
import math
import random
from itertools import combinations
from pathlib import Path

from access import connected_domains, mask, masks, members, qualified
from constructions import make_sharing, partition_rows, point, vector
from linear import RISTRETTO_ORDER
from witnesses import witness_constraints


def two_symbol(n, leaves, p=RISTRETTO_ORDER, seed=71):
    """The OR of a collapsed-pair layout and an explicit pair-plus-two gate."""
    connected_domains(n, leaves)
    if p <= n:
        raise ValueError("need distinct evaluation points")
    rng = random.Random(seed)
    shared, center = vector(rng, p), vector(rng, p)
    primary = partition_rows(n, rng, p, (shared, shared, center))
    secret = vector(rng, p)
    rows = [[(*row, 0, 0, 0)] for row in primary]
    rows[0].append((0, 0, 0, 0, 1, 0, 0))
    rows[1].append((0, 0, 0, 0, 0, 1, 0))
    anchors = {2, *(3 * i for i in range(1, leaves + 1))}
    for i in range(2, n):
        if i not in anchors:
            rows[i].append((*secret, -1, -1, i + 1))
    return make_sharing(p, (*secret, 0, 0, 0), rows)


def local_connected(n, leaves, p=RISTRETTO_ORDER, seed=71):
    """Use one row outside the component and at most three anywhere."""
    connected_domains(n, leaves)
    if p <= max(n, 4 * leaves + 4):
        raise ValueError("field too small for the chosen evaluation points and directions")
    rng = random.Random(seed)
    width = 8 + 2 * leaves
    zero_masks = (0,) * (width - 4)
    core = [(1, i + 1, 0, 0) for i in range(3)]
    directions = []
    for i in range(1, leaves + 1):
        anchor = (1, 3 * i + 1, 0, 0)
        slope = 3 * (leaves + 1) + i
        direction = (rng.randrange(p), rng.randrange(p), 1, slope)
        directions.append(direction)
        core.extend((anchor, point(anchor, direction, 1), point(anchor, direction, 2)))
    rows = [[(*row, *zero_masks)] for row in partition_rows(n, rng, p, core)]

    def coordinate(index):
        row = [0] * width
        row[index] = 1
        return row

    def evaluate(t):
        return [0, 0, t * t, t**3, 1, t, *([0] * (width - 6))]

    for j in (0, 1):
        rows[j].extend((evaluate(0), coordinate(6 + j)))
    rows[2].append(evaluate(1))
    for i, direction in enumerate(directions, start=1):
        anchor = evaluate(i + 1)
        rows[3 * i].append(anchor)
        pad1, pad2 = 8 + 2 * (i - 1), 9 + 2 * (i - 1)
        rows[3 * i + 1].extend((coordinate(pad1), coordinate(pad2)))
        evaluated = anchor.copy()
        for j, val in enumerate(direction):
            evaluated[j] += val
        evaluated[pad1] = -1
        special = coordinate(3)
        special[6] = special[7] = 1
        special[pad2] = -1
        rows[3 * i + 2].extend((evaluated, special))
    return make_sharing(p, (*vector(rng, p), *zero_masks), rows)


def storage_bounds(n, leaves):
    """The layer and entropy bounds, in integral field symbols."""
    connected_domains(n, leaves)
    if leaves < 2:
        raise ValueError("connected-star bounds here are for at least two added domains")
    core = 3 * (leaves + 1)
    two_exact = 2 * n - leaves - 1
    sparse_case_lower = n + core + 1
    exterior = n - core
    local_lower = n + core + int(exterior >= 4) if exterior else two_exact
    local_upper = n + 5 * leaves + 5
    return {"two_symbol": [two_exact, two_exact],
            "localized": [local_lower, local_upper if exterior else two_exact],
            "unconstrained": [min(two_exact, sparse_case_lower), min(two_exact, local_upper)]}


def check_entropy_graph(n, leaves):
    """Validate the six-participant witnesses used uniformly in the lower bound."""
    dm = tuple(mask(d) for d in connected_domains(n, leaves))
    edges = set()

    def verify(kind, fixed, residual):
        good, bad = witness_constraints(kind, fixed, residual)
        if not (all(qualified(q, dm) for q in good) and not any(qualified(q, dm) for q in bad)):
            raise ValueError((kind, fixed, residual))
        ij = residual[1:3] if kind == "path" else residual[:2]
        edges.add(tuple(sorted(ij)))

    centers = (2, *(3 * i for i in range(1, leaves + 1)))
    exterior = range(3 * (leaves + 1), n)
    for d in centers[1:]:
        u, v = d + 1, d + 2
        w = next(j + 1 for j in centers[1:] if j != d)
        for x in centers:
            if x == d:
                continue
            for a, b in ((0, 1), (1, 0)):
                verify("fork", (d, u), (a, x, b, v))
            for y, z in ((u, v), (v, u)):
                verify("path", (0, z), (1, y, x, d))
        for y, z in ((u, v), (v, u)):
            verify("path", (0, w), (1, y, d, 2))
            for j in centers[1:]:
                if j != d:
                    for x in (j + 1, j + 2):
                        verify("path", (0, z), (d, x, y, 1))
            for x in exterior:
                verify("path", (0, z), (d, x, y, 1))
        for x in exterior:
            verify("path", (0, u), (1, x, d, 2))
    for x in exterior:
        verify("path", (0, 4), (1, x, 2, 3))
        for a, b in ((0, 1), (1, 0)):
            verify("path", (b, 4), (3, x, a, 5))

    core = set(range(3 * (leaves + 1)))
    satellites = core - {0, 1, *centers}
    required = {(i, j) for i in core for j in exterior}
    required.update(tuple(sorted((i, j))) for i in centers for j in {0, 1, *satellites})
    required.update((i, j) for i, j in combinations(sorted(satellites), 2) if i // 3 != j // 3)
    if edges != required:
        raise ValueError("the entropy graph does not cover exactly the claimed pairs")
    return len(edges)


def certify_layout(scheme, domains, *, sample=None, seed=71, check_fives=False):
    """Verify rank against the policy for every set of size at most four or a sample."""
    n = len(scheme.rows)
    dm = tuple(mask(d) for d in domains)
    rng = random.Random(seed)
    group_count = [0, 0]
    for size in range(5):
        if sample is not None and math.comb(n, size) > sample:
            groups = set(d | (1 << j) for d in dm for j in range(n) if not d & (1 << j)) if size == 4 else set()
            requested = len(groups) + sample
            while len(groups) < min(requested, math.comb(n, size)):
                groups.add(mask(rng.sample(range(n), size)))
            groups = sorted(groups)
        else:
            groups = masks(n, size)
        for group in groups:
            expected = int(qualified(group, dm))
            if scheme.leakage(group) != expected:
                raise ValueError(f"layout disagrees with policy for {members(group)}")
            group_count[expected] += 1
    five_count = 0
    if check_fives:
        for group in masks(n, 5):
            if not any(qualified(group ^ (1 << j), dm) for j in members(group)):
                raise ValueError(f"five-set {members(group)} has no authorized four-set")
            five_count += 1
    counts = tuple(map(len, scheme.rows))
    return {"symbols": sum(counts), "max": max(counts), "forbidden_checked": group_count[0],
            "authorized_checked": group_count[1], "five_sets_checked": five_count}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, required=True)
    parser.add_argument("--leaves", type=int, required=True)
    parser.add_argument("--prime", type=int, default=RISTRETTO_ORDER)
    parser.add_argument("--seed", type=int, default=71)
    parser.add_argument("--sample", type=int)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    n, leaves = args.n, args.leaves
    if leaves < 2:
        parser.error("the connected-family bounds require at least two added domains")
    if args.sample is not None and args.sample < 1:
        parser.error("the per-size sample must be positive")
    domains = connected_domains(n, leaves)
    layouts = {}
    for build in (two_symbol, local_connected):
        scheme = build(n, leaves, args.prime, args.seed)
        layouts[build.__name__] = certify_layout(scheme, domains, sample=args.sample,
                                                  seed=args.seed, check_fives=n <= 15)
    record = {"n": n, "leaves": leaves, "prime": str(args.prime), "seed": args.seed,
              "sample_per_size": args.sample, "domains": domains,
              "bounds": storage_bounds(n, leaves), "graph_edges_verified": check_entropy_graph(n, leaves),
              "layouts": layouts}
    output = json.dumps(record, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
