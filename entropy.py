"""Search and exactly verify Shannon lower bounds for perfect secret sharing."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations

from access import instance, members, policy


def inequalities(n, allowed):
    """Rows a·h >= b. h(empty)=0 is eliminated, h(secret)=1 is substituted."""
    full = (1 << n) - 1
    for group in range(full + 1):
        missing = tuple(1 << i for i in members(full ^ group))
        for x in missing:
            added = group | x
            yield ((added, 1), (group, -1)), int(allowed[added] and not allowed[group])
        for x, y in combinations(missing, 2):
            left, right, both = group | x, group | y, group | x | y
            strict = allowed[left] and allowed[right] and not allowed[group]
            yield ((left, 1), (right, 1), (group, -1), (both, -1)), int(strict)


def verify(rows, objective, certificate):
    """Verify an exact rational nonnegative sum of valid inequalities."""
    combined = Counter()
    value = Fraction()
    for index, raw_weight in certificate:
        weight = Fraction(raw_weight)
        if weight <= 0 or not 0 <= index < len(rows):
            raise ValueError(f"invalid certificate entry {index}: {weight}")
        coeffs, rhs = rows[index]
        for group, factor in coeffs:
            if group:
                combined[group] += factor * weight
        value += rhs * weight
    if {key: weight for key, weight in combined.items() if weight} != objective:
        raise ValueError("certificate does not imply the requested objective")
    return value


def search(n, allowed, costs, minimax=False):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    full = (1 << n) - 1
    width = full + int(minimax)
    objective = {1 << i: cost for i, cost in enumerate(costs) if cost}
    rows = list(inequalities(n, allowed))
    if minimax:
        rows.extend((((width, 1), (1 << i, -1)), 0) for i in range(n))
        objective = {width: 1}
    row_ids, columns, values = [], [], []
    for idx, (coeffs, _) in enumerate(rows):
        for group, factor in coeffs:
            if group:
                row_ids.append(idx)
                columns.append(group - 1)
                values.append(-factor)
    matrix = coo_matrix((values, (row_ids, columns)), shape=(len(rows), width)).tocsr()
    obj = np.zeros(width)
    for group, cost in objective.items():
        obj[group - 1] = cost
    result = linprog(obj, A_ub=matrix, b_ub=[-rhs for _, rhs in rows],
                     bounds=(None, None), method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    certificate = [[i, str(Fraction(float(-weight)).limit_denominator(100000))]
                   for i, weight in enumerate(result.ineqlin.marginals) if weight < -1e-8]
    exact = verify(rows, objective, certificate)
    if abs(float(exact) - result.fun) > 1e-7:
        raise RuntimeError(f"solver returned {result.fun}, but certificate gives {exact}")
    return {"bound": str(exact), "sizes": [round(result.x[(1 << i) - 1], 8) for i in range(n)],
            "objective": objective, "certificate": certificate}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("disjoint", "pair", "transversal"))
    parser.add_argument("-n", type=int, default=9)
    parser.add_argument("--costs", type=int, nargs="+")
    parser.add_argument("--certificate", action="store_true")
    args = parser.parse_args()
    allowed = policy(args.n, instance(args.case, args.n))
    costs = args.costs or [1] * args.n
    if len(costs) != args.n or min(costs) < 0:
        parser.error("provide n nonnegative costs")
    for objective in ("total", "max"):
        result = search(args.n, allowed, costs, minimax=objective == "max")
        if not args.certificate:
            result["certificate_rows"] = len(result.pop("certificate"))
        print(json.dumps({"case": args.case, "n": args.n, "measure": objective, **result}))


if __name__ == "__main__":
    main()
