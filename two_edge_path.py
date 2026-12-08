"""Explicit optimal layout and exact lower certificate for a two-edge path."""

import json
from pathlib import Path

from access import mask
from linear import RISTRETTO_ORDER
from path_geometry_bounds import expand_rank_inequality, expand_sum, q_rank
from path_integer_core import check_integer_path_core, embed_path_core
from projected_bounds import line_increment, offset
from topology import Overlaps


DATA = Path(__file__).with_name("results") / "path_two_edge.json"
PROOF = json.loads(DATA.read_text())
ROWS = tuple(tuple(map(tuple, rows)) for rows in PROOF["core_rows"])
WIDTH = 11
TARGET = (0, 0, 1, 1, *(0,) * (WIDTH - 4))
DOMAINS = tuple(map(mask, Overlaps(9, ((0, 1), (1, 2))).domains))


def two_edge_path_layout(model, *, p=RISTRETTO_ORDER, seed=71):
    """Sample the exterior embedding of the fixed nine-person core."""
    return embed_path_core(model, ROWS, TARGET, p, seed)


def check_core():
    """Certify exact ranks over every prime above the integer minor bound."""
    return check_integer_path_core(ROWS, TARGET, (2, 2, 3, 3, 3, 3, 2, 2, 3), 8)


def check_lower_bound():
    """Exclude the unique four-extra allocation surviving the local bounds."""
    widths = (2, 1, 1, 2, 2, 2, 1, 1, 1)
    line = 1 << len(widths)
    base = line - 1
    ambient = 2 * line
    hub = 1 << 5
    branches = (mask((0, 1, 2, 5)), mask((3, 4, 5, 8)))
    increments = {0: 1, 1 << 1: 1}
    motif = (base, DOMAINS, hub, branches)

    def decode(group):
        if not 0 <= group < 2 * ambient:
            raise ValueError("rank reference lies outside the two-edge path")
        return group

    def rank(group):
        s = group & base
        terms, value = q_rank(s, widths)
        if group & ambient:
            return terms, value + 4
        value += offset(s, base, DOMAINS)
        if group & line:
            added, constant = line_increment(s, increments, motif)
            increments_with_tags = tuple((("t", bit), weight) for bit, weight in added)
            return (*terms, *increments_with_tags), value + constant
        return terms, value

    def expand(row):
        if row[0] == "upper":
            _, family, s, bound = row
            if family != "q" or not 0 <= s <= base or bound != sum(w for i, w in enumerate(widths) if s >> i & 1):
                raise ValueError("invalid bound on a projected rank")
            terms, value = q_rank(s, widths)
            return tuple((key, -w) for key, w in terms), bound - value
        terms = []
        value = 0
        for group, factor in expand_rank_inequality(row, decode, int.__or__):
            indices, constant = rank(group)
            terms.extend((key, factor * w) for key, w in indices)
            value += factor * constant
        return terms, value

    rows = PROOF["lower_certificate"]
    expand_sum(rows, expand)
    return len(rows)


if __name__ == "__main__":
    print(json.dumps({**check_core(), "lower_certificate_rows": check_lower_bound()}, indent=2))
