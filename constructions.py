"""Scalar layouts for disjoint and overlapping failure domains."""

import random

from access import CORE_SIZE, OVERLAP, independent_clusters, instance
from linear import RISTRETTO_ORDER, Sharing, basis, dot


def vector(rng, p):
    return tuple(rng.randrange(p) for _ in range(4))


def point(x, y, t):
    return tuple(a + t * b for a, b in zip(x, y, strict=True))


def partition_rows(n, rng, p, core=()):
    rows = list(core)
    for start in range(len(rows), n, 3):
        x, y = vector(rng, p), vector(rng, p)
        rows.extend(point(x, y, t) for t in range(1, min(3, n - start) + 1))
    return rows


def make_sharing(p, target, rows):
    return Sharing(p, (tuple(x % p for x in target),),
                   tuple(tuple(tuple(x % p for x in row) for row in block) for block in rows))


def disjoint(n, p=RISTRETTO_ORDER, seed=71):
    rng = random.Random(seed)
    rows = partition_rows(n, rng, p)
    return make_sharing(p, vector(rng, p), [(row,) for row in rows])


def two_gates(name, n, p=RISTRETTO_ORDER, seed=71):
    """The disjoint layout and an independent 2-of-outside gate."""
    if p <= n:
        raise ValueError("the field must support distinct nonzero Shamir evaluation points")
    base = disjoint(n, p, seed)
    rows = [[(*block[0], 0, 0)] for block in base.rows]
    for i, block in enumerate(rows):
        if i not in OVERLAP[name]:
            block.append((0, 0, 0, 0, 1, i + 1))
    return make_sharing(p, (*base.targets[0], 1, 0), rows)


def conjunctive(name, n, p=RISTRETTO_ORDER):
    """Baseline with one global and one outside threshold per domain."""
    if p <= n:
        raise ValueError("the field must support distinct nonzero Shamir evaluation points")
    domains = instance(name, n)
    rows = []
    for i in range(n):
        x = i + 1
        block = [(1, x, x**2, x**3, *([0] * (2 * len(domains))))]
        for j, domain in enumerate(domains):
            if i not in domain:
                gate = [0] * (4 + 2 * len(domains))
                gate[4 + 2 * j:6 + 2 * j] = (1, x)
                block.append(gate)
        rows.append(block)
    return make_sharing(p, (1, 0, 0, 0, *([1, 0] * len(domains))), rows)


def local_pair(n, p=RISTRETTO_ORDER, seed=71):
    """Append seven rows on the six participants in the two touched domains."""
    if n < 6 or p <= 5:
        raise ValueError("the construction needs six core players and characteristic above five")
    rng = random.Random(seed)
    core = [(1, i, 0, 0) for i in range(1, 5)] + [(1, 4, 1, 0), (1, 4, 2, 0)]
    rows = [[(*row, 0, 0, 0, 0)] for row in partition_rows(n, rng, p, core)]
    half = pow(2, -1, p)
    # Coordinates are the four primary forms followed by masks r1, r2, r3, r4.
    auxiliary = (
        ((0, 0, 0, 0, 1, 0, 0, 0),),
        ((0, 0, 0, 0, 0, 1, 0, 0),),
        ((0, 0, 0, 0, 1, -1, 0, 0), (0, 0, 0, 0, 0, 0, 1, 0)),
        ((0, 0, 0, 1, -1, 0, -1, 0),),
        ((0, 0, 0, 0, 0, 0, 0, 1),),
        ((0, 0, 0, 1, -half, -half, 0, -1),),
    )
    for block, extra in zip(rows[:6], auxiliary, strict=True):
        block.extend(extra)
    return make_sharing(p, (*vector(rng, p), 0, 0, 0, 0), rows)


def local_transversal(n, p=RISTRETTO_ORDER, seed=71):
    """Append one row on each of the nine participants in the touched domains."""
    if n < 9 or p <= 3:
        raise ValueError("the construction needs nine core players and characteristic above three")
    rng = random.Random(seed)
    core = []
    for i in range(3):
        x, y = (1, i + 1, 0, 0), vector(rng, p)
        core.extend((x, point(x, y, 1), point(x, y, 2)))
    rows = [[(*row, *([0] * 6))] for row in partition_rows(n, rng, p, core)]
    target = (*vector(rng, p), *([0] * 6))
    for i in range(3):
        center_pad = [0] * 10
        center_pad[4 + i] = 1
        rows[3 * i].append(center_pad)
        satellite_pad = [0] * 10
        satellite_pad[7 + i] = 1
        rows[3 * i + 1].append(satellite_pad)
        masked = list(target)
        masked[4:7] = [int(i != j) for j in range(3)]
        masked[7 + i] = -1
        rows[3 * i + 2].append(masked)
    return make_sharing(p, target, rows)


def local(name, n, p=RISTRETTO_ORDER, seed=71):
    return {"pair": local_pair, "transversal": local_transversal}[name](n, p, seed)


def multi_local(kinds, untouched, p=RISTRETTO_ORDER, seed=71):
    """Use separate masks and independent four-dimensional coordinates per cluster."""
    n, _ = independent_clusters(kinds, untouched)
    rng = random.Random(seed)
    masks = sum(4 if kind == "pair" else 6 for kind in kinds)
    target = vector(rng, p)
    rows = []
    offset = 0
    for kind in kinds:
        source = local(kind, CORE_SIZE[kind], p, rng.randrange(2**64))
        transform = tuple(vector(rng, p) for _ in range(4))
        while len(basis(transform, p)) < 4:
            transform = tuple(vector(rng, p) for _ in range(4))
        count = len(source.targets[0]) - 4
        for i, block in enumerate(source.rows):
            out = []
            for slot, row in enumerate(block):
                # The last satellite's second row directly masks the common signing secret.
                if kind == "transversal" and i % 3 == 2 and slot == 1:
                    form = target
                else:
                    form = tuple(dot(row[:4], axis, p) for axis in transform)
                out.append((*form, *([0] * offset), *row[4:], *([0] * (masks - offset - count))))
            rows.append(out)
        offset += count
    exterior = partition_rows(n - len(rows), rng, p)
    rows.extend([(*form, *([0] * masks))] for form in exterior)
    return make_sharing(p, (*target, *([0] * masks)), rows)
