"""Exact verification of entropy and linear-rank certificates using the standard library."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from access import instance, mask, policy
from entropy import inequalities, verify


def information(a, b, context):
    return ((a | context, 1), (b | context, 1),
            (a | b | context, -1), (context, -1))


def rank_inequality(family, arguments, width, allowed=None):
    """Expand conditional Ingleton or Zhang--Yeung, optionally eliminating the dealer."""
    a, b, c, d, e = arguments
    if any(not 0 < x < width for x in (a, b, c, d)) or not 0 <= e < width:
        raise ValueError("invalid subset in rank inequality")
    groups = [*information(a, b, c | e), *information(a, b, d | e),
              *information(c, d, e), *((i, -x) for i, x in information(a, b, e))]
    if family == "zhang_yeung":
        groups.extend((*information(a, b, c | e), *information(a, c, b | e),
                       *information(b, c, a | e)))
    elif family != "ingleton":
        raise ValueError(f"unknown inequality family {family}")

    coeffs = Counter()
    constant = 0
    for group, factor in groups:
        if allowed is not None and group & len(allowed):
            group ^= len(allowed)
            constant += factor * int(not allowed[group])
        if group:
            coeffs[group] += factor
    return tuple(sorted((group, x) for group, x in coeffs.items() if x)), -constant


def projection_inequalities():
    """Eight subspaces: six core shares, the exterior span V, and the secret line."""
    full, exterior, dealer = 255, 64, 128
    domains = instance("pair", 6)
    domain_masks = {mask(d) for d in domains}
    allowed = policy(6, domains)
    for group in range(full + 1):
        if group < 8:
            yield ((full, 1), (full ^ (1 << group), -1)), 0
        missing = [1 << i for i in range(8) if not group & (1 << i)]
        for i, j in combinations(missing, 2):
            yield ((group | i, 1), (group | j, 1), (group | i | j, -1), (group, -1)), 0

    def equality(terms, value):
        yield terms, value
        yield tuple((group, -factor) for group, factor in terms), -value

    yield from equality(((exterior, 1),), 4)
    yield from equality(((dealer, 1),), 1)
    for group in range(64):
        size = group.bit_count()
        yield from equality(((group | dealer, 1), (group, -1)), int(not allowed[group]))
        yield from equality(((group | exterior | dealer, 1), (group | exterior, -1)), 0)
        if size == 1:
            yield from equality(((group, 1),), 2)
        if 1 <= size <= 3:
            value = 4 - size + int(group in domain_masks)
            yield from equality(((group | exterior, 1), (group, -1)), value)
        if size == 4 and not allowed[group]:
            yield ((group | exterior, 1), (group, -1)), 1
        if size == 4 and allowed[group]:
            yield ((group, 1), (group | exterior, -1)), -2


def row_system(kind, n, measure):
    if kind == "exterior_projection":
        if n != 8 or measure != "contradiction":
            raise ValueError("invalid exterior projection model")
        return list(projection_inequalities()), {}, 255, None
    allowed = policy(n, instance(kind, n))
    rows = list(inequalities(n, allowed))
    width = (1 << n) - 1
    if measure == "total":
        objective = {1 << i: 1 for i in range(n)}
    elif measure == "max":
        width += 1
        objective = {width: 1}
        rows.extend((((width, 1), (1 << i, -1)), 0) for i in range(n))
    elif measure == "four_light_contradiction" and kind == "pair":
        objective = {}
        rows.extend(((((1 << i), -1),), -1 if i in (0, 1, 4, 5) else -2) for i in range(n))
    else:
        raise ValueError(f"invalid measure {measure}")
    return rows, objective, width, allowed


def check(record):
    rows, objective, _, allowed = row_system(record["case"], record["n"], record["measure"])
    rank_width = 256 if allowed is None else 2 * len(allowed)
    for family, *arguments in record["additional_inequalities"]:
        rows.append(rank_inequality(family, arguments, rank_width, allowed))
    certified = verify(rows, objective, record["terms"])
    if str(certified) != record["proved"] or (not objective and certified <= 0):
        raise ValueError(f"incorrect claim in {record['label']}")
    return certified


def check_point(record):
    rows, objective, width, _ = row_system(record["case"], record["n"], record["measure"])
    values = tuple(Fraction(x) for x in record["values"])
    if len(values) != width + 1 or values[0] != 0:
        raise ValueError("bad Shannon feasibility point dimensions")
    for terms, rhs in rows:
        if sum(values[group] * coefficient for group, coefficient in terms) < rhs:
            raise ValueError("a purported Shannon point violates an inequality")
    if objective:
        n = record["n"]
        weights = [values[1 << i] for i in range(n)]
        return max(weights), sum(weights)
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", type=Path,
                        default=Path(__file__).parent / "results" / "certificates.json")
    parser.add_argument("--points", type=Path)
    args = parser.parse_args()
    for record in json.loads(args.path.read_text()):
        print(record["label"], check(record), f"({len(record['terms'])} exact terms)")
    if args.points:
        for record in json.loads(args.points.read_text()):
            print("Shannon feasible", record["case"], record["n"], record["measure"], check_point(record))


if __name__ == "__main__":
    main()
