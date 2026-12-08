"""Verify the repeated path by closing the two subspace traces at each cut."""

import argparse
from collections import Counter, deque
from itertools import combinations
import json
from math import gcd
from pathlib import Path
from typing import NamedTuple

from linear import RISTRETTO_ORDER, basis
from check_repeated_path_masks import combination, units
from verify_five_edge_path import saturated_four_core
from verify_r5_foundations import ROOT, integer_basis, path_domains
from verify_repeated_path_layout import (
    INPUT, MAX_MODULES, MIN_MODULES, STATE, determinant, formal_layout, read_lifts,
    verify_state_transition,
)


def rational_basis(rows):
    """Give each rational row space a unique primitive reduced basis."""
    reduced = list(integer_basis(rows))
    for pos in reversed(range(len(reduced))):
        row = reduced[pos]
        pivot = next(i for i, value in enumerate(row) if value)
        divisor = gcd(*row)
        if row[pivot] < 0:
            divisor = -divisor
        row = reduced[pos] = tuple(value // divisor for value in row)
        for i in range(pos):
            previous = reduced[i]
            if previous[pivot]:
                reduced[i] = tuple(row[pivot] * a - previous[pivot] * b
                                   for a, b in zip(previous, row, strict=True))
    return tuple(reduced)


def small_groups(size):
    return tuple(group for count in range(5) for group in combinations(range(size), count))


def trace(reduced, retired):
    """Restrict to the subspace where the leading, retiring coordinates vanish."""
    return tuple(row[retired:] for row in reduced if not any(row[:retired]))


def initial_coordinates(row):
    x, y, r, u, s, v, z7, z8, z9 = row[4:]
    return (y-x-s, v+s, z7, z8, z9, u, r-s, s, x-s, *row[:4], 0, 0, 0, 0)


def adjugate(matrix):
    size = len(matrix)
    return tuple(
        tuple((-1)**(i+j) * determinant(tuple(
            tuple(matrix[row][col] for col in range(size) if col != i)
            for row in range(size) if row != j)) for j in range(size))
        for i in range(size)
    )


STATE_DETERMINANT = determinant(STATE)
STATE_ADJUGATE = adjugate(STATE)


def cut_coordinates(row, *, full):
    """Change basis and put the retiring directions first, clearing det(STATE)."""
    old_state, inputs = row[:4], row[4:6]
    state = tuple(sum(a*b for a, b in zip(old_state, column, strict=True))
                  for column in zip(*STATE_ADJUGATE, strict=True))
    residual = tuple(STATE_DETERMINANT * new - sum(a*b for a, b in zip(state, column, strict=True))
                     for new, column in zip(inputs, zip(*INPUT, strict=True), strict=True))
    if not full:
        return (*residual, *state)
    previous_plane = tuple(STATE_DETERMINANT * value for value in row[6:10])
    next_planes = tuple(STATE_DETERMINANT * value for value in row[10:])
    return (*residual, *previous_plane, *state, *next_planes)


def block_rows(lifts, kind):
    """Rows in coordinates (entering state, fresh inputs, previous/current/next planes)."""
    terminal = kind == "terminal"
    u, r, w, m, t, p = units(6)
    new_u = combination((1, t), (4, m))
    new_r = combination((-4, m), (-4, r), (1, w))
    new_w = combination((9, m), (1, r))
    v = combination((6, t), (15, m), (1, r), (6, u))
    light_anchor = (combination((1, p), (4, v)), combination((1, v), (-6, new_u))) \
        if terminal else (new_u, new_w)
    masks = ((combination((1, p), (2, v)),), (combination((1, p), (3, v)),), light_anchor,
             (combination((1, t), (2, m)), combination((3, m), (2, u), (1, r))),
             (combination((1, t), (3, m)), combination((-3, m), (4, u), (1, r))),
             (new_u, new_r))
    left_d, d, g = (units(12)[index] for index in (0, 4, 5))
    points = (combination((1, d), (2, g)), combination((1, d), (3, g)), g if terminal else d,
              combination((1, left_d), (2, d)), combination((1, left_d), (3, d)), d)
    table = iter(lifts["first" if kind == "first" else "repeated"])
    holders = []
    for point, auxiliary in zip(points, masks, strict=True):
        rows = [(0,)*6 + point]
        for mask in auxiliary:
            left, middle, right = next(table)
            lift = (*left, *middle, *((0,)*4 if terminal else right))
            rows.append(tuple(lifts["scale"] * value for value in mask) + lift)
        holders.append(tuple(rows))
    if next(table, None) is not None:
        raise ValueError("unused auxiliary lift")
    return tuple(holders)


LOCAL_DOMAINS = ((0, 1, 2), (0, 1, 5), (3, 4, 5))
CROSS_PAIR = (3, 4)
PRECEDING_ANCHOR = 2


def row_and_policy_cross_check(lifts):
    """Embed the local coefficients and compare each old integer row, before rank."""
    windows = []
    old_core = saturated_four_core(ROOT)
    local = {kind: block_rows(lifts, kind) for kind in ("first", "inner", "terminal")}
    for modules in range(MIN_MODULES, MAX_MODULES+1):
        primary_dim, reference = formal_layout(ROOT, modules, lifts)
        mask_dim = 9 + 2*modules
        x, y, r, u, s, v, *_ = axes = units(mask_dim)
        state = (u, r, combination((1, x), (2, y), (1, r), (1, s), (-1, v)), combination((1, x), (1, y)))
        core_start = 6*modules
        rows = [()] * core_start + [
            tuple((*row[:4], *((0,)*(primary_dim-4)), *row[4:], *((0,)*(mask_dim-9))) for row in holder)
            for holder in old_core
        ]
        domains = {tuple(core_start + i for i in group) for group in map(sorted, path_domains(5))}
        for module in range(1, modules+1):
            start = 6*(modules-module)
            kind = "first" if module == 1 else "terminal" if module == modules else "inner"
            mask_axes = (*state, *axes[9+2*(module-1):9+2*module])
            for offset, holder in enumerate(local[kind]):
                lifted = []
                for row in holder:
                    mask = combination(*zip(row[:6], mask_axes, strict=True))
                    primary = (0,)*(4*(module-1)) + row[6:]
                    if module == modules:
                        primary = primary[:-4]
                    primary += (0,)*(primary_dim-len(primary))
                    lifted.append((*primary, *mask))
                rows[start+offset] = tuple(lifted)
            state = tuple(combination(*zip((*a, *b), mask_axes, strict=True))
                          for a, b in zip(STATE, INPUT, strict=True))
            domains.update(tuple(start+i for i in group) for group in LOCAL_DOMAINS)
            domains.add((*[start+i for i in CROSS_PAIR], start+6+PRECEDING_ANCHOR))
        if tuple(rows) != reference or domains != {tuple(sorted(s)) for s in path_domains(len(rows)//3)}:
            raise ValueError(f"the cut construction differs from the archived rows or policy at {modules} blocks")
        windows.append({"blocks": modules, "signers": len(rows), "rows": sum(map(len, rows))})
    return windows


class Cut(NamedTuple):
    selected: int
    domain: bool
    anchor: bool
    full: tuple
    masks: tuple


class CutAudit:
    def __init__(self, lifts, prime):
        if prime is not None and STATE_DETERMINANT % prime == 0:
            raise ValueError("the coordinate change is singular in the selected field")
        self.reduce = rational_basis if prime is None else lambda rows: basis(rows, prime)
        self.choices = {}
        self.transitions = {}
        self.counts = Counter()
        self.prime = prime
        for kind in ("first", "inner", "terminal"):
            holders = block_rows(lifts, kind)
            choices = {}
            for group in small_groups(len(holders)):
                rows = tuple(row for i in group for row in holders[i])
                full = self.reduce(tuple(cut_coordinates(row, full=True) for row in rows))
                masks = self.reduce(tuple(cut_coordinates(row[:6], full=False) for row in rows))
                selected = set(group)
                local_domain = any(selected.issuperset(domain) for domain in LOCAL_DOMAINS)
                if len(group) == 1 and len(full) != len(rows):
                    raise ValueError(f"dependent share rows in the {kind} block at {group}")
                choices[group] = full, masks, local_domain, selected.issuperset(CROSS_PAIR)
            self.choices[kind] = choices

    def base(self):
        holders = tuple(tuple(map(initial_coordinates, holder)) for holder in saturated_four_core(ROOT))
        domains = path_domains(5)
        states = set()
        for group in small_groups(len(holders)):
            rows = tuple(row for i in group for row in holders[i])
            full = self.reduce(rows)
            masks = self.reduce(tuple(row[:9] for row in rows))
            domain = any(set(group).issuperset(part) for part in domains)
            if min(4, len(full)-len(masks)) != len(group)-domain or (len(group) == 1 and len(full) != len(rows)):
                raise ValueError(f"incorrect release or dependent share rows in block zero at {group}")
            if len(group) < 4:
                states.add(Cut(len(group), domain, PRECEDING_ANCHOR in group, trace(full, 5), trace(masks, 5)))
            self.counts["base_views"] += 1
        return states

    def advance(self, cut, kind):
        old_full = tuple(cut_coordinates((*row[:4], 0, 0, *row[4:], 0, 0, 0, 0), full=True)
                         for row in cut.full)
        old_masks = tuple(cut_coordinates((*row, 0, 0), full=False) for row in cut.masks)
        for group, (full, masks, local_domain, cross_pair) in self.choices[kind].items():
            selected = cut.selected + len(group)
            if selected > 4:
                continue
            domain = cut.domain or local_domain or (cut.anchor and cross_pair)
            self.counts[f"{kind}_decisions"] += 1
            key = kind, cut.full, cut.masks, group
            value = self.transitions.get(key)
            if value is None:
                whole = self.reduce((*old_full, *full))
                projected = self.reduce((*old_masks, *masks))
                increment = len(whole) - len(old_full) - len(projected) + len(old_masks)
                value = self.transitions[key] = increment, trace(whole, 6), trace(projected, 2)
                self.counts[f"{kind}_span_computations"] += 1
            increment, full_trace, mask_trace = value
            if min(4, cut.selected-cut.domain+increment) != selected-domain:
                raise ValueError(f"incorrect release over {self.prime} at {kind} transition from {cut} with {group}")
            if selected < 4 and kind != "terminal":
                yield Cut(selected, domain, PRECEDING_ANCHOR in group, full_trace, mask_trace)

    def certificate(self):
        base = self.base()
        first = {next_cut for cut in base for next_cut in self.advance(cut, "first")}
        second = {next_cut for cut in first for next_cut in self.advance(cut, "inner")}
        reachable = set(second)
        queue = deque(second)
        while queue:
            cut = queue.popleft()
            if list(self.advance(cut, "terminal")):
                raise ValueError("terminal transition returned an active state")
            for next_cut in self.advance(cut, "inner"):
                if next_cut not in reachable:
                    reachable.add(next_cut)
                    queue.append(next_cut)
        return {"prime": self.prime, **dict(sorted(self.counts.items())),
                "base_active_states": len(base), "first_active_states": len(first),
                "second_active_states": len(second), "reachable_states": len(reachable),
                "reachable_by_signers": sorted(Counter(cut.selected for cut in reachable).items()),
                "distinct_subspace_pairs": len({(cut.full, cut.masks) for cut in reachable})}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    lifts = read_lifts(ROOT)
    report = {
        "state_minors": verify_state_transition(),
        "archived_row_and_policy_checks": row_and_policy_cross_check(lifts),
        "fields": {name: CutAudit(lifts, prime).certificate()
                   for name, prime in (("rational", None), ("ristretto255", RISTRETTO_ORDER))},
    }
    data = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
