"""Exact geometry and a saturated two-edge window for the four-edge path."""

import json
from itertools import combinations
from pathlib import Path

from access import mask
from linear import RISTRETTO_ORDER, basis
from path_geometry_bounds import (
    branch_bound,
    domain_pairs,
    geometry_sum,
    primary_closure,
    primary_dimension,
    q_rank,
)
from path_integer_core import check_integer_path_core
from two_edge_path import DOMAINS, ROWS, TARGET


DATA = Path(__file__).with_name("results") / "four_edge_interface.json"
PROJECTED_WIDTHS = (1, 1, 2, 2, 2, 2, 1, 1, 2)


def check_initial_anchor(records):
    """In the alternating window, q(a0 b0 c0)=4 forces D0=D1."""
    # The earlier local sums give D1 != D2 and P0 + P2 = V. If D0 is
    # distinct from D1, privacy of c0 a2 b2 also excludes D0=<g0>.
    # The basis can therefore be normalized to make D0=<d1+g0>.
    def close(x):
        return primary_closure(x) & 63

    def join(a, b):
        return close(a | b)

    planes = (close(5), close(3), close(10))
    pairs = (domain_pairs(0), domain_pairs(1), tuple(map(mask, combinations((6, 7, 8), 2))))
    anchors = ((4, 32), (32, 1), (256, 2))

    def bounds(s, x, f):
        known = 0
        for owner, line in anchors:
            if s & owner:
                known = join(known, line)
        for plane, neighbors in zip(planes, pairs, strict=True):
            if any(s & two == two for two in neighbors):
                known = join(known, plane)
        guaranteed = join(known, x)
        # Saturation makes each a0,b0 mask line independent of c0's masks.
        # The rank-two pair with c0 then distinguishes their primary lines.
        if s & 3 and guaranteed & 33:
            guaranteed = join(guaranteed, planes[0])
        own = 0
        if s.bit_count() == 1:
            own = next((close(line) for owner, line in anchors if owner == s), 0)
            if not own:
                own = planes[(s.bit_length() - 1) // 3]
        return branch_bound(f, x, known, guaranteed, own, close(16), join, primary_dimension)

    def projection(s, widths):
        if s & ~7 == 0:
            return (), sum(widths[i] for i in range(3) if s >> i & 1)
        return q_rank(s, widths)

    def decode(group):
        s, x = group
        if not 0 <= s < 512 or not 0 <= x < 64 or close(x) != x:
            raise ValueError("invalid rank reference in the saturated window")
        return s, x

    geometry_sum(records, PROJECTED_WIDTHS, DOMAINS, bounds, join, decode, projection=projection)
    return len(records)


def check_saturated_window(anchor_rows):
    """Verify the 23-row window with D0=D1 and projected rank four at both ends."""
    rows = (*ROWS[:2], tuple(map(tuple, anchor_rows)), *ROWS[3:])
    widths = tuple(w + 1 for w in PROJECTED_WIDTHS)
    report = check_integer_path_core(rows, TARGET, widths, 8)
    endpoints = tuple(len(basis((r[4:] for block in site for r in block), RISTRETTO_ORDER))
                      for site in (rows[:3], rows[-3:]))
    anchors = (*rows[2], *rows[5])
    anchor_projection = len(basis((row[4:] for row in anchors), RISTRETTO_ORDER))
    if endpoints != (4, 4) or anchor_projection != 3 or rows[2][0] != rows[5][0]:
        raise ValueError("the saturated window has incorrect interfaces")
    return {**report, "endpoint_projected_ranks": endpoints, "equal_initial_anchor_lines": True,
            "initial_anchor_mask_intersection": 1}


def check_four_edge_interface():
    proof = json.loads(DATA.read_text())
    return {"initial_anchor_certificate_rows": check_initial_anchor(proof["initial_anchor_certificate"]),
            "saturated_two_edge_window": check_saturated_window(proof["saturated_initial_anchor_rows"])}


if __name__ == "__main__":
    print(json.dumps(check_four_edge_interface(), indent=2))
