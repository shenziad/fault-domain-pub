"""Embed and verify fixed integer matrices for short directed paths."""

import random
from itertools import combinations

from access import mask, qualified
from constructions import make_sharing, partition_rows
from linear import RISTRETTO_ORDER, basis
from projected_bounds import offset
from topology import Overlaps, path_sites


def embed_path_core(model, core_rows, target, p, seed):
    """Place the core on the path, with one primary row at every other holder."""
    sites = path_sites(model)
    if 3 * len(sites) != len(core_rows):
        raise ValueError("the path and integer core have different lengths")
    rows = [()] * model.n
    owners = (3 * site + j for site in sites for j in range(3))
    for owner, block in zip(owners, core_rows, strict=True):
        rows[owner] = block
    exterior = tuple(i for i in range(model.n) if not rows[i])
    padding = (0,) * (len(target) - 4)
    primary = partition_rows(len(exterior), random.Random(seed), p)
    for owner, row in zip(exterior, primary, strict=True):
        rows[owner] = ((*row, *padding),)
    return make_sharing(p, target, rows)


def check_integer_path_core(rows, target, expected_widths, norm_bound):
    """Transfer checked ranks through an integer bound on all minors."""
    width = len(target)
    primary = tuple(tuple(int(i == j) for j in range(width)) for i in range(4))
    field_bound = norm_bound**width
    p = RISTRETTO_ORDER
    vectors = (target, *primary, *(row for block in rows for row in block))
    if p <= field_bound or any(len(row) != width or sum(x*x for x in row) > norm_bound**2 for row in vectors):
        raise ValueError("the rank audit exceeds its integer minor bound")
    widths = tuple(map(len, rows))
    if widths != expected_widths or any(len(basis(block, p)) != len(block) for block in rows):
        raise ValueError("incorrect core widths")
    n = len(rows)
    domains = tuple(map(mask, Overlaps(n, tuple((i, i + 1) for i in range(n // 3 - 1))).domains))
    full = (1 << n) - 1
    checked = []
    for size in range(5):
        count = 0
        for people in combinations(range(n), size):
            group = mask(people)
            view = tuple(row for i in people for row in rows[i])
            rank = len(basis(view, p))
            if rank + 4 - len(basis((*view, *primary), p)) != offset(group, full, domains):
                raise ValueError(f"wrong primary rank for coalition {people}")
            if (len(basis((*view, target), p)) == rank) != qualified(group, domains):
                raise ValueError(f"wrong target containment for coalition {people}")
            count += 1
        checked.append(count)
    return {"core_widths": widths, "subsets_by_size": checked, "prime_field_bound": field_bound}
