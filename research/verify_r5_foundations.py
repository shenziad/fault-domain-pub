"""Independently audit the integer cores and the indexed rank and entropy sums.

This script consumes the original data, with separate access predicates,
integer elimination, and rational certificate expansion. It imports no
construction or verification code from the manuscript artifact.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
from math import gcd, isqrt, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def integer_basis(rows):
    """A fraction-free row echelon basis for a rational span."""
    pivots = {}
    for row in rows:
        row = tuple(row)
        while any(row):
            column = next(i for i, value in enumerate(row) if value)
            if column not in pivots:
                divisor = gcd(*row)
                pivots[column] = tuple(value // divisor for value in row)
                break
            pivot = pivots[column]
            row = tuple(pivot[column] * a - row[column] * b
                        for a, b in zip(row, pivot, strict=True))
            divisor = gcd(*row)
            if divisor > 1:
                row = tuple(value // divisor for value in row)
    return tuple(pivots[column] for column in sorted(pivots))


def integer_rank(rows):
    return len(integer_basis(rows))


def path_domains(sites):
    originals = [frozenset((3*i, 3*i+1, 3*i+2)) for i in range(sites)]
    added = [frozenset((3*i, 3*i+1, 3*i+5)) for i in range(sites-1)]
    return (*originals, *added)


def expected_primary_dimension(group, domains):
    complete = any(domain <= group for domain in domains)
    return len(group) - int(complete)


def primary_basis(width):
    return tuple(tuple(int(j == i) for j in range(width)) for i in range(4))


def one_edge_rows():
    """Read the appendix's symbolic construction in site order."""
    primaries = ((1, 1, 0, 0), (1, 2, 0, 0), (1, 3, 0, 0),
                 (1, 4, 1, 0), (1, 4, 2, 0), (1, 4, 0, 0))
    auxiliaries = (((0, 1, 0, 0, 0),), ((0, 0, 1, 0, 0),),
                   ((0, 1, -1, 0, 0), (0, 0, 0, 1, 0)),
                   ((0, 0, 0, 0, 1),), ((2, -1, -1, 0, -2),),
                   ((1, -1, 0, -1, 0),))
    return tuple(((p + (0,) * 4), *((0, 0, 0, *row) for row in aux))
                 for p, aux in zip(primaries, auxiliaries, strict=True))


def audit_core(rows, target, expected_widths):
    widths = tuple(map(len, rows))
    if widths != expected_widths or len(rows) % 3 or len(target) < 4 or any(target[4:]):
        raise ValueError("unexpected core width or target")
    primary = primary_basis(len(target))
    domains = path_domains(len(rows) // 3)
    counts = []
    allowed = 0
    for size in range(5):
        checked = 0
        for people in combinations(range(len(rows)), size):
            group = frozenset(people)
            view = tuple(row for i in people for row in rows[i])
            rank = integer_rank(view)
            primary_dimension = rank + 4 - integer_rank((*view, *primary))
            wanted = expected_primary_dimension(group, domains)
            if primary_dimension != wanted or (size == 1 and rank != len(view)):
                raise ValueError(f"wrong primary intersection for {people}: {primary_dimension} vs {wanted}")
            authorized = wanted == 4
            if (integer_rank((*view, target)) == rank) != authorized:
                raise ValueError(f"wrong target containment for {people}")
            checked += 1
            allowed += authorized
        counts.append(checked)
    squared_norms = sorted((sum(x*x for x in row) for row in
                            (*primary, target, *(r for block in rows for r in block))), reverse=True)
    # All nonzero minors are integers and their absolute values are bounded by
    # Hadamard using the largest row norms in this common stack.
    bound_squared = prod(max(1, value) for value in squared_norms[:len(target)])
    prime_bound = isqrt(bound_squared)
    return {"widths": widths, "stored": sum(widths), "authorized_quartets": allowed,
            "groups_by_size": counts, "prime_greater_than": prime_bound}


def one_edge_target(rows):
    auxiliary = len(rows[0][0]) - 4
    for t in range(32):
        target = (1, t, t*t, t*t*t, *(0,)*auxiliary)
        for group in combinations(range(len(rows)), 4):
            if expected_primary_dimension(frozenset(group), path_domains(2)) == 4:
                continue
            view = tuple(row for i in group for row in rows[i])
            if integer_rank((*view, target)) == integer_rank(view):
                break
        else:
            # A forbidden triple in this motif lies in a forbidden quartet,
            # or is also checked by audit_core.
            return target
    raise ValueError("no integer target in the chosen range")


def coalition_policy(n, motif):
    domains = [7 << i for i in range(0, n-2, 3)]
    if motif == "pair":
        domains.append(11)
    if motif == "transversal":
        domains.append(73)
    return tuple(group.bit_count() >= 4 and all((group & d) != d or group.bit_count() >= 5
                                               for d in domains)
                 for group in range(1 << n))


def marginal_rows(n, policy):
    """Enumerate the Shannon constraints in the archive's index order."""
    for s in range(1 << n):
        missing = [1 << i for i in range(n) if not s & (1 << i)]
        for i in missing:
            yield ((s | i, 1), (s, -1)), int(policy[s | i] > policy[s])
        for i, j in combinations(missing, 2):
            yield ((s | i, 1), (s | j, 1), (s, -1), (s | i | j, -1)), int(
                policy[s | i] and policy[s | j] and not policy[s])


def projected_rows():
    """Eight labels are six signers, their four-dimensional witness, and the target."""
    for s in range(256):
        if s < 8:
            yield ((255, 1), (255 - (1 << s), -1)), 0
        missing = [1 << i for i in range(8) if not s & (1 << i)]
        for i, j in combinations(missing, 2):
            yield ((s | i, 1), (s | j, 1), (s | i | j, -1), (s, -1)), 0

    def equality(coefficients, rhs):
        yield coefficients, rhs
        yield tuple((i, -a) for i, a in coefficients), -rhs

    yield from equality(((64, 1),), 4)
    yield from equality(((128, 1),), 1)
    domains = (7, 11, 56)
    policy = coalition_policy(6, "pair")
    for s, authorized in enumerate(policy):
        k = s.bit_count()
        yield from equality(((s | 128, 1), (s, -1)), int(not authorized))
        yield from equality(((s | 192, 1), (s | 64, -1)), 0)
        if k == 1:
            yield from equality(((s, 1),), 2)
        if 1 <= k <= 3:
            yield from equality(((s | 64, 1), (s, -1)), 4 - k + int(s in domains))
        if k == 4:
            yield (((s, 1), (s | 64, -1)), -2) if authorized else (((s | 64, 1), (s, -1)), 1)


def information(a, b, e, weight=1):
    return ((a | e, weight), (b | e, weight), (a | b | e, -weight), (e, -weight))


def conditional_inequality(record, policy, *, limit=None):
    name, a, b, c, d, e = record
    if limit is None:
        limit = 256 if policy is None else 2 * len(policy)
    if any(not 0 < x < limit for x in (a, b, c, d)) or not 0 <= e < limit:
        raise ValueError("invalid group in conditional inequality")
    coeffs = [*information(a, b, c | e), *information(a, b, d | e),
              *information(c, d, e), *information(a, b, e, -1)]
    if name == "zhang_yeung":
        coeffs.extend((*information(a, b, c | e), *information(a, c, b | e),
                       *information(b, c, a | e)))
    elif name != "ingleton":
        raise ValueError("unrecognized conditional inequality")
    rhs = 0
    terms = []
    for group, weight in coeffs:
        if policy is not None and group & len(policy):
            group -= len(policy)
            rhs -= weight * int(not policy[group])
        terms.append((group, weight))
    return tuple(terms), rhs


def combine(rows, weights):
    coefficients = defaultdict(Fraction)
    rhs = Fraction()
    for index, raw in weights:
        weight = Fraction(raw)
        if not 0 <= index < len(rows) or weight <= 0:
            raise ValueError("invalid row index or weight")
        terms, value = rows[index]
        rhs += weight * value
        for i, a in terms:
            if i:
                coefficients[i] += weight * a
    return {i: a for i, a in coefficients.items() if a}, rhs


def audit_certificates(records):
    audits = {}
    for record in records:
        name, n, measure = (record[key] for key in ("case", "n", "measure"))
        policy = None if name == "exterior_projection" else coalition_policy(n, name)
        rows = list(projected_rows() if policy is None else marginal_rows(n, policy))
        objective = {}
        if measure == "total":
            objective = {1 << i: 1 for i in range(n)}
        if measure == "max":
            objective = {1 << n: 1}
            rows.extend((((1 << n, 1), (1 << i, -1)), 0) for i in range(n))
        number_of_base_rows = len(rows)
        if measure == "four_light_contradiction":
            rows.extend((((1 << i, -1),), -1 if i in (0, 1, 4, 5) else -2) for i in range(n))
        number_of_ordinary_rows = len(rows)
        rows.extend(conditional_inequality(item, policy) for item in record["additional_inequalities"])
        weights = record["terms"]
        if combine(rows, weights) != (objective, Fraction(record["proved"])):
            raise ValueError(f"certificate identity mismatch: {record['label']}")
        if measure == "contradiction":
            # Which singleton equalities appear matters when the cap is discarded.
            negative_singletons = {i for i, _ in weights if i < number_of_ordinary_rows
                                   and len(rows[i][0]) == 1 and rows[i][0][0][1] == -1}
            if len(negative_singletons) != 3:
                raise ValueError("unexpected singleton assumptions in the projected proof")
            uncapped = [(i, w) for i, w in weights if i not in negative_singletons]
            if combine(rows, uncapped) != ({1: 1, 4: 1, 16: 1}, 7):
                raise ValueError("the exterior certificate does not imply the uncapped bound")
        if measure == "four_light_contradiction":
            weighted_caps = [(i, w) for i, w in weights if number_of_base_rows <= i < number_of_ordinary_rows]
            if combine(rows, weighted_caps) != ({1: -2, 2: -4, 16: -4, 32: -4}, -14):
                raise ValueError("the four-light certificate uses an extra width assumption")
        audits[record["label"]] = {"proved": record["proved"], "terms": len(weights)}
    return audits


def run(root):
    data = root / "results"

    def read(name):
        return json.loads((data / f"{name}.json").read_text())

    twice = read("path_two_edge")["core_rows"]
    saturated = (*twice[:2], read("four_edge_interface")["saturated_initial_anchor_rows"], *twice[3:])
    short = one_edge_rows()
    short_report = audit_core(short, one_edge_target(short), (2, 2, 3, 2, 2, 2))
    target_three = (0, 0, 1, 1, *([0] * 9))
    target_two = target_three[:11]
    return {"cores": {
                "one_edge": short_report,
                "two_edge": audit_core(twice, target_two, (2, 2, 3, 3, 3, 3, 2, 2, 3)),
                "two_edge_saturated": audit_core(saturated, target_two, (2, 2, 3, 3, 3, 3, 2, 2, 3)),
                "three_edge": audit_core(read("path_three_edge"), target_three,
                                         (2, 2, 3, 3, 3, 3, 3, 3, 3, 2, 2, 3)),
                "four_edge": audit_core(read("path_four_edge"), target_three,
                                        (2, 2, 3, 3, 3, 3, 2, 2, 3, 3, 3, 3, 2, 2, 3))},
            "indexed_inequalities": audit_certificates(read("certificates"))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    report = json.dumps(run(arguments.root), indent=2) + "\n"
    if arguments.output is None:
        print(report, end="")
    else:
        arguments.output.write_text(report)
