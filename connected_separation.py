"""Strictly matched connected examples at peak three."""

from collections import Counter
from random import Random

from constructions import vector
from linear import RISTRETTO_ORDER
from topology import Overlaps, RowBuilder, anchor, forest_order, forest_primary, pair


STAR_SITES = 5
STARS_PER_BLOCK = 9
BLOCK_SITES = STAR_SITES * STARS_PER_BLOCK


def star_block_arcs():
    """Join nine disjoint four-source stars, feeding all sources of stars 0 and 1."""
    arcs = [
        (STAR_SITES * block + leaf, STAR_SITES * block)
        for block in range(STARS_PER_BLOCK)
        for leaf in range(1, STAR_SITES)
    ]
    arcs.extend((STAR_SITES * child, leaf) for child, leaf in zip(range(1, 5), range(1, 5), strict=True))
    arcs.extend((STAR_SITES * child, STAR_SITES + leaf)
                for child, leaf in zip(range(5, 9), range(1, 5), strict=True))
    return tuple(arcs)


def matched_trees(copies, n=None):
    """Return the repeated-star tree, the two-edge-arm tree, and its special leaves."""
    if copies < 1:
        raise ValueError("need at least one block")
    sites = BLOCK_SITES * copies
    n = 3 * sites + 6 if n is None else n
    if n % 3 or n < 3 * sites + 6:
        raise ValueError("need complete sites and at least two exterior sites")
    block = star_block_arcs()
    repeat = [(u + offset, v + offset) for offset in range(0, sites, BLOCK_SITES) for u, v in block]
    repeat.extend((i * BLOCK_SITES, (i - 1) * BLOCK_SITES) for i in range(1, copies))

    arms = (sites - 1) // 2
    ordinary_children = sites - 1 - arms
    special = frozenset(range(ordinary_children + 1, sites))
    subdivided = tuple((i, 0) for i in range(1, ordinary_children + 1))
    subdivided += tuple((i, i - ordinary_children) for i in sorted(special))
    return Overlaps(n, tuple(repeat)), Overlaps(n, subdivided), special


def rootward_layout(model, special=(), *, p=RISTRETTO_ORDER, seed=71):
    """Sample a cap-three layout with optional savings at terminal leaves."""
    if p <= 3:
        raise ValueError("need three distinct nonzero evaluation labels")
    successors = dict(model.arcs)
    touched = model.touched
    if len(successors) != len(model.arcs) or len(touched) != len(model.arcs) + 1:
        raise ValueError("need a nonempty rooted tree oriented toward the root")
    root, = touched - successors.keys()
    lines = model.lines
    order, rootward, _, _ = forest_order(lines)

    special = frozenset(special)
    incoming = Counter(successors.values())
    if not special <= successors.keys() or any(
        incoming[leaf] or successors[leaf] == root or incoming[successors[leaf]] != 1
        for leaf in special
    ):
        raise ValueError("each discounted leaf needs a nonroot parent with exactly one child")

    rng = Random(seed)
    primary = forest_primary(lines, order, rootward, rng, p)
    rows = RowBuilder(p, primary, vector(rng, p))
    global_mask, root_slope = rows.masks(2)
    u, v, m, first = {}, {}, {}, {}

    def add(*forms):
        return rows.evaluate(forms, 1)

    for i in sorted(touched - special):
        u[i], v[i] = rows.masks(2)
        m[i] = add(global_mask, u[i], v[i])
        first[i] = add(m[i], rows.form(vector(rng, p)))
        rows.rows[anchor(i)].extend((u[i], v[i]))

    rows.give((first[root], root_slope), pair(root), (1, 2))
    for i, parent in model.arcs:
        offset = rows.form(vector(rng, p))
        if i in special:
            slope, = rows.masks(1)
            rows.give((add(m[parent], offset), slope), (*pair(i), anchor(i)), (1, 2, 3))
            rows.rows[anchor(i)].append(add(first[parent], v[parent]))
        else:
            rows.give((first[i], u[parent]), pair(i), (1, 2))
            rows.give((add(m[parent], offset), v[i]), pair(i), (1, 2))
    return rows.finish()
