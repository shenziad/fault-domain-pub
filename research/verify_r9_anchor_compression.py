"""Verify state-independent anchor bounds and search for short line certificates."""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
from random import Random

from entropy import verify
from projected_bounds import (
    ANCHOR_DATA, ANCHOR_PROFILES, ENDPOINT_DATA, ENDPOINT_PROFILES, PATH_LINE, STAR_LINE,
    anchor_line_rank, check_line_bounds, line_increment, offset, rank_row,
)


ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT / "results/r9_anchor_compression.json"


@dataclass(frozen=True)
class Case:
    model: tuple
    caps: tuple
    fixed: tuple
    objective: tuple
    bound: Fraction
    seeds: tuple

    def f(self, group):
        core, domains, _, _ = self.model
        return offset(group, core, domains)

    def increment(self, group):
        return line_increment(group, {0: 1, **dict(self.fixed)}, self.model)


def case(model, caps, fixed, seeds, objective=(), bound=1):
    return Case(model, caps, tuple(fixed.items()), tuple(objective), Fraction(bound), tuple(seeds))


ANCHOR_CASES = {
    "pair_lower_cut": case(STAR_LINE, (None, 1, 1, 2, None, 1, 2), {2: 1, 4: 1},
                           ("two-low-pairs-outer-equal",), ((136, 1),), "1/14"),
    "pair_upper_cut": case(STAR_LINE, (None, 1, 1, 2, None, 1, 2), {2: 1, 4: 1},
                           ("two-low-pairs-outer-distinct",), ((136, -1),), "-3/4"),
    "light_hub_pair": case(STAR_LINE, (1, None, None, None, None, 1, None), {8: 1, 64: 1},
                           ("light-hub-low-signer",)),
    "light_outer_own": case(STAR_LINE, (None, 1, 1, 1, None, None, 2), {2: 1, 4: 1, 8: 0, 64: 1},
                            ("light-branch",)),
    "light_outer_other": case(STAR_LINE, (None, 1, 1, None, None, None, 1), {2: 1, 4: 1},
                              ("light-pair-low-outer-0-1", "light-pair-low-outer-1-1")),
    **{name: case(PATH_LINE, caps, fixed, (name,)) for name, (caps, fixed) in ENDPOINT_PROFILES.items()},
}


def normalized(terms):
    result = Counter()
    for group, coefficient in terms:
        if group:
            result[group] += coefficient
    return tuple(sorted((group, value) for group, value in result.items() if value))


def primary_inclusion(cs, bit, group):
    core, _, hub, branches = cs.model
    if bit & group or cs.f(group) == 4:
        return True
    if cs.increment(bit) == ((), 0) and cs.increment(group) == ((), 0):
        return True
    # All domain pairs on the same branch carry the branch's primary plane.
    return any(bit & (branch | hub) and (group & branch).bit_count() >= 2 for branch in branches)


@lru_cache(maxsize=65536)
def expand(cs, description):
    kind, *values = description
    core = cs.model[0]
    width = core + 1
    cap = lambda bit: cs.caps[bit.bit_length() - 1]
    if kind == "dimension":
        member, sign = values
        assert sign == -1 and cs.caps[member] is not None
        return ((1 << member, -1),), -cs.caps[member]
    if kind == "increment":
        group, sign = values
        assert sign in (-1, 1) and 1 <= group <= core
        terms, constant = cs.increment(group)
        return normalized((i, sign * a) for i, a in terms), -int(sign == -1) - sign * constant
    if kind in ("private_mask", "mask_tradeoff"):
        bit, small, big = values
        assert bit.bit_count() == 1 and 1 <= bit <= core and 0 <= small <= big <= core
        assert not big & bit and small & big == small
        delta = cs.f(big | bit) - cs.f(big) - cs.f(small | bit) + cs.f(small)
        assert delta > 0
        if kind == "private_mask":
            return normalized(((small | bit, 1), (small, -1))), delta
        assert cap(bit) is not None
        return normalized(((big, 1), (big | bit, -1))), delta - cap(bit)
    if kind == "primary_inclusion":
        bit, group = values
        assert bit.bit_count() == 1 and 1 <= bit <= core and 0 <= group <= core and not bit & group
        assert cap(bit) is not None and primary_inclusion(cs, bit, group)
        return normalized(((group, 1), (group | bit, -1))), cs.f(group | bit) - cs.f(group) - cap(bit)
    terms, bound = rank_row(description, 4 * width)
    projection = []
    for group, weight in terms:
        coordinates, constant = anchor_line_rank(group, {0: 1, **dict(cs.fixed)}, cs.model)
        projection.extend((i, multiplier * weight) for i, multiplier in coordinates)
        bound -= constant * weight
    return normalized(projection), bound


def exact(cs, certificate):
    rows = [expand(cs, tuple(description)) for description, _ in certificate]
    got = verify(rows, dict(cs.objective), [(i, weight) for i, (_, weight) in enumerate(certificate)])
    assert got >= cs.bound
    return got


def seed_data():
    out = json.loads(ANCHOR_DATA.read_text())
    out.update(json.loads(ENDPOINT_DATA.read_text()))
    return out


def initial_witness(cs, archive):
    witness = [row for name in cs.seeds for row in archive[name]]
    scale = 1
    if cs == ANCHOR_CASES["pair_lower_cut"]:
        scale = 14
    if cs == ANCHOR_CASES["pair_upper_cut"]:
        scale = 4
    witness = [[d, str(Fraction(w) / scale)] for d, w in witness]
    if len(cs.seeds) > 1:
        merged = Counter()
        for desc, weight in witness:
            merged[tuple(desc)] += Fraction(weight)
        witness = [[desc, str(value)] for desc, value in merged.items()]
    exact(cs, witness)
    return witness


def pool(cs, archive, witness):
    width = cs.model[0] + 1
    terms = {key for key, _ in cs.objective}
    raw = set()
    for name in cs.seeds:
        for description, _ in archive[name]:
            raw.add(tuple(description))
    # Local Ingleton choices from neighboring cases remain valid for this motif.
    siblings = ANCHOR_PROFILES if cs.model == STAR_LINE else ENDPOINT_PROFILES
    raw.update(tuple(desc) for name in siblings for desc, _ in archive[name] if desc[0] == "ingleton")
    for desc, _ in witness:
        row, _ = expand(cs, tuple(desc))
        terms.update(key for key, _ in row)
    core_groups = sorted({group % width for group in terms} | {0} | {1 << i for i in range(width.bit_length()-1)})
    terms.update(core_groups)
    choices = {}

    def add(desc):
        row, rhs = expand(cs, desc)
        if not row or any(i not in terms for i, _ in row):
            return
        incumbent = choices.get(row)
        if incumbent is None or rhs > incumbent[1]:
            choices[row] = (desc, rhs)

    for desc in sorted(raw):
        add(desc)
    groups = sorted(c + prefix * width for c in core_groups for prefix in range(4))
    for a, b in combinations(groups, 2):
        c = a & b
        if c == a:
            add(("monotonicity", a, b))
        else:
            add(("submodularity", c, a ^ c, b ^ c))

    for index, cap in enumerate(cs.caps):
        bit = 1 << index
        if cap is not None:
            add(("dimension", index, -1))
        for a in core_groups:
            if a & bit or a | bit not in terms:
                continue
            if cap is not None and primary_inclusion(cs, bit, a):
                add(("primary_inclusion", bit, a))
            for b in core_groups:
                if b & bit or a & b != a or b | bit not in terms:
                    continue
                delta = cs.f(b | bit) - cs.f(b) - cs.f(a | bit) + cs.f(a)
                if delta > 0:
                    add(("private_mask", bit, a, b))
                    if cap is not None:
                        add(("mask_tradeoff", bit, a, b))
    for s in core_groups:
        if s:
            for sign in (-1, 1):
                add(("increment", s, sign))
    return [(desc, rhs, row) for row, (desc, rhs) in choices.items()]


def search(cs, archive, attempts, time_limit):
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, linprog, milp
    from scipy.sparse import csr_matrix, diags, eye, hstack, vstack

    winner = initial_witness(cs, archive)
    candidates = pool(cs, archive, winner)
    groups = sorted(set(dict(cs.objective)) | {i for _, _, row in candidates for i, _ in row})
    index = {i: j for j, i in enumerate(groups)}
    lhs, rhs, values = [], [], []
    for k, (_, _, row) in enumerate(candidates):
        for group, coefficient in row:
            lhs.append(index[group])
            rhs.append(k)
            values.append(coefficient)
    matrix = csr_matrix((values, (lhs, rhs)), shape=(len(groups), len(candidates)))
    objective = np.array([dict(cs.objective).get(i, 0) for i in groups])
    bounds = np.array([b for _, b, _ in candidates])
    required = float(cs.bound)
    supports = set()

    def accept(solution):
        nonlocal winner
        if solution is None:
            return
        selected = np.flatnonzero(solution > 1e-8)
        supports.update(map(int, selected))
        if len(selected) >= len(winner):
            return
        witness = [[candidates[j][0], str(Fraction(float(solution[j])).limit_denominator(100000))]
                   for j in selected]
        try:
            exact(cs, witness)
        except (ValueError, AssertionError):
            return
        winner = witness

    weights = np.ones(len(candidates))
    rng = Random(71)
    for _ in range(attempts):
        ans = linprog(weights, A_eq=matrix, b_eq=objective, A_ub=[-bounds], b_ub=[-required], method="highs")
        if not ans.success:
            break
        accept(ans.x)
        weights = np.array([rng.uniform(0.45, 1.55) for _ in candidates]) / (np.sqrt(np.maximum(ans.x, 0)) + 0.3)
    if supports and time_limit:
        keep = sorted(supports)
        n = len(keep)
        cap = np.full(n, 64)
        inequalities = vstack((hstack((matrix[:, keep], csr_matrix((len(groups), n)))),
                               hstack((csr_matrix(bounds[keep].reshape(1, -1)), csr_matrix((1, n)))),
                               hstack((eye(n), -diags(cap))))).tocsr()
        proof = milp(np.r_[[1e-5] * n, np.ones(n)], integrality=np.r_[np.zeros(n), np.ones(n)],
                     bounds=Bounds(np.zeros(2*n), np.r_[cap, np.ones(n)]),
                     constraints=LinearConstraint(inequalities, np.r_[objective, required, [-np.inf] * n],
                                                  np.r_[objective, np.inf, np.zeros(n)]),
                     options={"time_limit": time_limit})
        if proof.x is not None:
            solution = np.zeros(len(candidates))
            solution[keep] = proof.x[:n]
            accept(solution)
    value = exact(cs, winner)
    return {"archived_rows": sum(len(archive[name]) for name in cs.seeds),
            "searched_rows": len(candidates), "bound": str(value), "rows": winner}


def check_switches():
    cs = ANCHOR_CASES["light_hub_pair"]
    # d, c, C, A, B in the converging pair motif.
    d, c, C, A, B = 1, 8, 64, 16, 32
    a, b = 2, 4
    # A shared hub retains a private mask relative to either outer anchor.
    assert cs.f(c | A | B | d) == cs.f(c | A | B)
    assert cs.f(c | A | B | C | d) == cs.f(c | A | B | C) + 1
    assert cs.f(C | a | b | d) == cs.f(C | a | b)
    assert cs.f(C | a | b | c | d) == cs.f(C | a | b | c) + 1
    # The two outer anchors likewise require a private mask if the tested one has width two.
    assert cs.f(a | b | c | C) == cs.f(a | b | C)
    assert cs.f(a | b | c | C | d) == cs.f(a | b | C | d) + 1
    assert cs.f(c | A | B | C) == cs.f(c | A | B)
    assert cs.f(c | d | A | B | C) == cs.f(c | d | A | B) + 1
    # The source light pair has no mask trace in common with the shared hub.
    assert cs.f(a | b | d) == cs.f(b | d)
    assert cs.f(a | b | d | A | B) == cs.f(b | d | A | B) + 1
    assert cs.f(a | b | d) == cs.f(a | d)
    assert cs.f(a | b | d | A | B) == cs.f(a | d | A | B) + 1



def check_analytic():
    star = ANCHOR_CASES["light_hub_pair"]
    d, a, b, c, A, B, C = (1 << i for i in range(7))
    abC = a | b | C
    x = a | B | C
    assert [star.f(S) for S in (d | B, d | a | B, d | b | B, d | a | b | B,
                                d | b | A | B, a | b | A | B)] == [2, 3, 3, 3, 3, 4]
    assert [star.f(S) for S in (x, x | d)] == [3, 4]
    row, lower = expand(star, ("submodularity", C | 256, a | b, B))
    assert row == normalized(((C, -1), (abC, 1), (B | C, 1), (abC | B, -1))) and lower == 1

    final = ANCHOR_CASES["two_light_final_anchors"]
    a0, b0, c0, a, b, d, A, B, c = (1 << i for i in range(9))
    pair, other, shared = a | b, A | B, c
    assert [final.f(S) for S in (pair, pair | d, pair | d | A, pair | d | B,
                                  other, other | d, other | a | d, other | b | d,
                                  pair | other, pair | other | d)] == [2, 2, 3, 3, 2, 3, 4, 4, 4, 4]
    assert [final.f(S) for S in (a | d, b | d, A | shared, B | shared)] == [2, 2, 2, 2]
    # The predecessor pair shares d with a,b; the terminal pair shares c.
    assert {pair | d, pair | c, other | c, a0 | b0 | d} <= set(final.model[1])
    assert final.f(b | d | a) == final.f(b | d)
    assert final.f(b | d | a0 | b0 | a) == final.f(b | d | a0 | b0) + 1
    U = a0 | a
    U2 = U | b0
    assert final.f(U2 | d) == final.f(U2)
    assert final.f(U2 | c0 | d) == final.f(U2 | c0) + 1
    assert [final.f(S) for S in (U, U2, U | c, U2 | c, U | c | d)] == [2, 3, 3, 4, 4]
    row, lower = expand(final, ("submodularity", U | 1024, b0, c))
    assert row == normalized(((U, -1), (U2, 1), (U | c, 1), (U2 | c, -1), (512 + U, -1)))
    assert lower == 0
    assert primary_inclusion(final, d, U | c)

def audit(data):
    archive = seed_data()
    original_anchors = check_line_bounds(ANCHOR_DATA, ANCHOR_PROFILES, STAR_LINE)
    original_endpoints = check_line_bounds(ENDPOINT_DATA, ENDPOINT_PROFILES, PATH_LINE)
    assert data.keys() == ANCHOR_CASES.keys()
    check_switches()
    check_analytic()
    results = {}
    for name, cs in ANCHOR_CASES.items():
        row = data[name]
        old = sum((original_anchors | original_endpoints)[seed] for seed in cs.seeds)
        assert row["archived_rows"] == old and len(row["rows"]) <= old
        assert str(exact(cs, row["rows"])) == row["bound"]
        initial_witness(cs, archive)
        results[name] = {"archived_rows": old, "current_rows": len(row["rows"]), "bound": row["bound"]}
    lower = Fraction(data["pair_lower_cut"]["bound"])
    upper = -Fraction(data["pair_upper_cut"]["bound"])
    assert all(not lower <= value <= upper for value in (0, 1))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", action="store_true")
    parser.add_argument("--output", type=Path, default=RESULT)
    parser.add_argument("--attempts", type=int, default=14)
    parser.add_argument("--milp-seconds", type=float, default=6)
    args = parser.parse_args()
    if args.search:
        archive = seed_data()
        data = {}
        for name, cs in ANCHOR_CASES.items():
            result = search(cs, archive, args.attempts, args.milp_seconds)
            data[name] = result
            print(name, result["archived_rows"], len(result["rows"]), result["bound"], flush=True)
        args.output.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = json.loads(args.output.read_text())
    print(json.dumps(audit(data), indent=2))


if __name__ == "__main__":
    main()
