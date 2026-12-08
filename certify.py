"""Search for bounds and emit independently checkable certificates."""

import argparse
import ctypes as ct
import json
import subprocess
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack

from certificates import check, check_point, rank_inequality, row_system
from entropy import verify


class Violation(ct.Structure):
    _fields_ = [("value", ct.c_double), *((letter, ct.c_int) for letter in "abcde")]


def matrix_for(rows, width):
    ids, groups, changes = [], [], []
    for i, (terms, _) in enumerate(rows):
        for group, factor in terms:
            if group:
                ids.append(i)
                groups.append(group - 1)
                changes.append(factor)
    return coo_matrix((changes, (ids, groups)), shape=(len(rows), width)).tocsr()


def rational_solution(matrix, target, guess):
    """Repair floating point dual coefficients by sparse exact elimination."""
    matrix = matrix.tocsr()
    equations = []
    for i, rhs in enumerate(target):
        start, end = matrix.indptr[i:i + 2]
        eq = {int(j): Fraction(int(value)) for j, value in
              zip(matrix.indices[start:end], matrix.data[start:end], strict=True) if value}
        if eq or rhs:
            equations.append([eq, Fraction(rhs)])
    pivots = []
    for column in range(matrix.shape[1]):
        _, index = min(((len(eq), i) for i, (eq, _) in enumerate(equations) if column in eq),
                       default=(0, None))
        if index is None:
            continue
        eq, rhs = equations.pop(index)
        lead = eq.pop(column)
        pivots.append((column, eq, rhs, lead))
        for equation in equations:
            other, _ = equation
            if column in other:
                factor = other.pop(column) / lead
                for j, entry in eq.items():
                    replacement = other.get(j, 0) - factor * entry
                    if replacement:
                        other[j] = replacement
                    else:
                        other.pop(j, None)
                equation[1] -= factor * rhs
    if any(rhs for _, rhs in equations):
        raise ValueError("the selected dual support cannot certify the exact objective")
    solution = list(guess)
    for column, eq, rhs, lead in reversed(pivots):
        solution[column] = (rhs - sum(x * solution[j] for j, x in eq.items())) / lead
    if any(value < 0 for value in solution):
        raise ValueError("exact dual reconstruction has a negative weight")
    return solution


def exact_terms(rows, objective, matrix, rhs, weights, bound):
    indices = [i for i, weight in enumerate(weights) if weight > 1e-10]
    proposed = [Fraction(float(weights[i])).limit_denominator(100000) for i in indices]
    terms = [[i, str(weight)] for i, weight in zip(indices, proposed, strict=True) if weight]
    try:
        if verify(rows, objective, terms) == bound:
            return terms
    except ValueError:
        pass
    target = [objective.get(i + 1, 0) for i in range(matrix.shape[1])] + [bound]
    system = vstack([matrix[indices].T, coo_matrix(rhs[indices].reshape((1, -1)))])
    repaired = rational_solution(system, target, proposed)
    terms = [[i, str(weight)] for i, weight in zip(indices, repaired, strict=True) if weight]
    if verify(rows, objective, terms) != bound:
        raise ValueError("exact dual reconstruction gave an incorrect bound")
    return terms


def compact_record(case, n, measure, family, base_rows, extra, terms, bound, history):
    retained = sorted({i for i, _ in terms if i >= base_rows})
    new_indices = {old: base_rows + pos for pos, old in enumerate(retained)}
    record = {"label": "/".join((case, str(n), measure, family)), "case": case,
              "n": n, "measure": measure, "proved": str(bound), "search": history,
              "terms": [[new_indices.get(i, i), w] for i, w in terms],
              "additional_inequalities": [extra[i - base_rows] for i in retained]}
    check(record)
    return record


def discover(case, n, measure, family, separate):
    rows, objective, width, allowed = row_system(case, n, measure)
    base_rows = len(rows)
    rank_size = 8 if allowed is None else n + 1
    used = set()
    extra = []
    cost = np.array([objective.get(i, 0) for i in range(1, width + 1)])
    output = (Violation * 500000)()
    history = []
    for step in range(50):
        matrix = matrix_for(rows, width)
        rhs = np.array([b for _, b in rows])
        res = linprog(cost, A_ub=-matrix, b_ub=-rhs, bounds=(None, None), method="highs")
        if res.status == 2 and not objective:
            bound = Fraction(1)
            system = vstack([matrix.T, coo_matrix(rhs.reshape((1, -1)))])
            target = np.r_[np.zeros(width), 1]
            best = None
            rng = np.random.default_rng(71)
            for trial in range(40):
                prices = np.ones(len(rows)) if trial == 0 else rng.random(len(rows)) ** 2 + 0.1
                dual = linprog(prices, A_eq=system, b_eq=target, bounds=(0, None), method="highs")
                if dual.success:
                    terms = exact_terms(rows, objective, matrix, rhs, dual.x, bound)
                    if best is None or len(terms) < len(best):
                        best = terms
            if best is None:
                raise RuntimeError("no exact infeasibility certificate recovered")
            return compact_record(case, n, measure, family, base_rows, extra, best, bound, history)
        if not res.success:
            raise RuntimeError(res.message)
        found = 0
        if family != "shannon":
            end = width if allowed is None else len(allowed) - 1
            h = np.r_[0.0, res.x[:end]]
            if allowed is not None:
                h = np.r_[h, h + np.logical_not(allowed)]
            found = separate(rank_size, h.ctypes.data_as(ct.POINTER(ct.c_double)), output,
                             len(output), int(family == "zhang_yeung"))
        history.append({"iteration": step, "rows": len(rows), "lp_objective": float(res.fun),
                        "violated_candidates": found})
        if found == 0:
            if not objective:
                return None
            bound = Fraction(float(res.fun)).limit_denominator(10000)
            terms = exact_terms(rows, objective, matrix, rhs, -res.ineqlin.marginals, bound)
            return compact_record(case, n, measure, family, base_rows, extra, terms, bound, history)
        for violation in sorted(output[:found], key=lambda x: x.value)[:2500]:
            args = [getattr(violation, key) for key in "abcde"]
            inequality = rank_inequality(family, args, 1 << rank_size, allowed)
            if inequality not in used:
                used.add(inequality)
                rows.append(inequality)
                extra.append([family, *args])
    raise RuntimeError(f"cutting-plane iteration limit in {case}, {measure}, {family}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--points", type=Path, help="write exact Shannon feasibility points")
    args = parser.parse_args()
    jobs = [(case, 9, objective, "shannon")
            for case in ("disjoint", "pair", "transversal") for objective in ("max", "total")]
    jobs.extend((case, 9, objective, family)
                for case in ("pair", "transversal") for objective in ("max", "total")
                for family in ("ingleton", "zhang_yeung"))
    jobs += [("pair", 7, "four_light_contradiction", "zhang_yeung"),
             ("exterior_projection", 8, "contradiction", "ingleton")]
    records = []
    with TemporaryDirectory() as directory:
        lib = Path(directory) / "separate.so"
        subprocess.run(["cc", "-O3", "-shared", "-fPIC", str(Path(__file__).with_name("separate.c")),
                        "-o", str(lib)], check=True)
        separate = ct.CDLL(str(lib)).find_violations
        separate.argtypes = (ct.c_int, ct.POINTER(ct.c_double), ct.POINTER(Violation), ct.c_int, ct.c_int)
        separate.restype = ct.c_int
        for job in jobs:
            record = discover(*job, separate)
            if record is None and job[:3] == ("pair", 7, "four_light_contradiction"):
                record = discover("pair", 9, job[2], job[3], separate)
            if record is None:
                raise RuntimeError(f"no certificate found for {job}")
            print(record["label"], record["proved"], len(record["terms"]), flush=True)
            records.append(record)
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(records, separators=(",", ":")) + "\n")
    if args.points:
        cases = [(case, 9, "max") for case in ("disjoint", "pair", "transversal")]
        cases.extend((("pair", 7, "four_light_contradiction"), ("exterior_projection", 8, "contradiction")))
        points = []
        for case, n, measure in cases:
            rows, target, width, _ = row_system(case, n, measure)
            matrix = matrix_for(rows, width)
            result = linprog([target.get(i, 0) for i in range(1, width + 1)], A_ub=-matrix,
                             b_ub=[-rhs for _, rhs in rows], bounds=(None, None), method="highs")
            if not result.success:
                raise RuntimeError(result.message)
            point = {"case": case, "n": n, "measure": measure,
                     "values": ["0", *(str(Fraction(float(x)).limit_denominator(100000)) for x in result.x)]}
            check_point(point)
            points.append(point)
        args.points.write_text(json.dumps(points, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
