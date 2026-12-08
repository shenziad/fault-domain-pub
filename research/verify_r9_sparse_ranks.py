"""Search for and exactly replay sparse certificates for the projected rank bounds."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from random import Random

from access import instance, mask
from certificates import check, projection_inequalities, rank_inequality
from entropy import verify
from projected_bounds import CLAIMS, offset, rank_row


ROOT = Path(__file__).resolve().parents[1]
SINGLE = "single_edge"
SPECS = {SINGLE: (6, tuple(map(mask, instance("pair", 6))), {1: 1, 4: 1, 16: 1}, 4), **CLAIMS}


def projected(n, domains, terms, bound):
    core = (1 << n) - 1
    coefficients = Counter()
    for group, factor in terms:
        if group & core:
            coefficients[group & core] += factor
        bound -= factor * offset(group, core, domains)
    return tuple(sorted((group, value) for group, value in coefficients.items() if value)), bound


def expand(n, domains, description):
    terms, bound = rank_row(description, 4 << n)
    return projected(n, domains, terms, bound)


def old_single(file):
    record = next(row for row in json.loads(file.read_text()) if row["case"] == "exterior_projection")
    assert check(record) == 1
    rows = list(projection_inequalities())
    rows.extend(rank_inequality(name, masks, 256) for name, *masks in record["additional_inequalities"])
    n, domains, objective, target = SPECS[SINGLE]
    weights = []
    for index, weight in record["terms"]:
        terms, bound = rows[index]
        if terms in (((1, -1),), ((4, -1),), ((16, -1),)) and bound == -2:
            continue
        weights.append((index, weight))
    translated = [projected(n, domains, terms, rhs) for terms, rhs in rows]
    assert verify(translated, objective, weights) >= target
    return record, weights, translated, [tuple(row) for row in record["additional_inequalities"]]


def source_data(root):
    rows = json.loads((root / "results/projected_bounds.json").read_text())
    return rows, old_single(root / "results/certificates.json")


def exact(label, certificate):
    n, domains, objective, want = SPECS[label]
    rows = [expand(n, domains, desc) for desc, _ in certificate]
    got = verify(rows, objective, [(i, weight) for i, (_, weight) in enumerate(certificate)])
    assert got >= want
    return str(got)


def candidates(label, archive, single):
    n, domains, objective, _ = SPECS[label]
    terms = set(objective) | {0}
    retained = {}
    if label == SINGLE:
        record, weights, original, ingleton = single
        extra = ingleton
        selected = [original[i] for i, _ in weights]
    else:
        selected = [expand(n, domains, description) for description, _ in archive[label]]
        extra = [tuple(d) for d, _ in archive[label] if d[0] == "ingleton"]
    terms.update(group for row, _ in selected for group, _ in row)

    def add(description):
        row, rhs = expand(n, domains, description)
        if row and all(group in terms for group, _ in row):
            old = retained.get(row)
            if old is None or rhs > old[1]:
                retained[row] = description, rhs

    for type_row in extra:
        add(type_row)
    if label != SINGLE:
        for description, _ in archive[label]:
            add(tuple(description))
    # The extra flags adjoin the primary space and/or the secret line.
    groups = sorted(a | (flags << n) for a, flags in product(terms, range(4)))
    for i, x in enumerate(groups):
        for y in groups[i + 1:]:
            common = x & y
            if common == x:
                add(("monotonicity", x, y))
            else:
                add(("submodularity", common, x ^ common, y ^ common))
    return [(description, rhs, row) for row, (description, rhs) in retained.items()]


def sparsify(label, archive, single, trials, seconds):
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, linprog, milp
    from scipy.sparse import csr_matrix, diags, eye, hstack, vstack

    _, _, objective, want = SPECS[label]
    pool = candidates(label, archive, single)
    groups = sorted(set(objective) | {g for _, _, row in pool for g, _ in row})
    indices = {g: i for i, g in enumerate(groups)}
    positions, columns, entries = [], [], []
    for j, (_, _, row) in enumerate(pool):
        for group, value in row:
            positions.append(indices[group])
            columns.append(j)
            entries.append(value)
    matrix = csr_matrix((entries, (positions, columns)), shape=(len(groups), len(pool)))
    rhs = np.array([bound for _, bound, _ in pool])
    target = np.array([objective.get(group, 0) for group in groups])
    previous = None if label == SINGLE else archive[label]
    viable = set()
    rng = Random(71)

    def test(solution):
        nonlocal previous
        if solution is None:
            return
        support = np.flatnonzero(solution > 1e-8)
        viable.update(int(j) for j in support)
        entry = [(pool[j][0], str(Fraction(float(solution[j])).limit_denominator(50000))) for j in support]
        if previous is None or len(entry) < len(previous):
            try:
                exact(label, entry)
            except (ValueError, AssertionError):
                return
            previous = entry

    costs = np.ones(len(pool))
    for attempt in range(trials):
        result = linprog(costs, A_eq=matrix, b_eq=target, A_ub=[-rhs], b_ub=[-want], method="highs")
        if not result.success:
            if attempt == 0:
                raise RuntimeError(f"{label}: {result.message}")
            break
        test(result.x)
        costs = np.array([rng.uniform(0.4, 1.6) for _ in pool]) / (np.sqrt(np.maximum(result.x, 0)) + 0.5)
    if seconds and viable:
        active = sorted(viable)
        size = len(active)
        limits = np.full(size, 12)
        block = vstack((hstack((matrix[:, active], csr_matrix((len(groups), size)))),
                        hstack((csr_matrix(rhs[active].reshape(1, -1)), csr_matrix((1, size)))),
                        hstack((eye(size), -diags(limits))))).tocsr()
        constraints = LinearConstraint(block, np.r_[target, want, [-np.inf] * size],
                                       np.r_[target, np.inf, np.zeros(size)])
        solver = milp(np.r_[[1e-5] * size, np.ones(size)], integrality=np.r_[np.zeros(size), np.ones(size)],
                      bounds=Bounds(np.zeros(2 * size), np.r_[limits, np.ones(size)]), constraints=constraints,
                      options={"time_limit": seconds})
        if solver.x is not None:
            result = np.zeros(len(pool))
            result[active] = solver.x[:size]
            test(result)
    if previous is None:
        raise ValueError(f"{label}: no rational certificate was reconstructed")
    before = len(single[1]) if label == SINGLE else len(archive[label])
    return {"archived_rows": before, "candidate_rows": len(pool), "verified_bound": exact(label, previous),
            "rows": previous}


def cross_check(source, archive, single):
    assert source.keys() == SPECS.keys()
    counts = {}
    for label, value in source.items():
        before = len(single[1]) if label == SINGLE else len(archive[label])
        if label != SINGLE:
            exact(label, archive[label])
        rows = value["rows"]
        assert value["archived_rows"] == before and len(rows) <= before
        assert exact(label, rows) == value["verified_bound"]
        counts[label] = [before, len(rows)]
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/r9_sparse_rank_certificates.json")
    parser.add_argument("--search", action="store_true")
    parser.add_argument("--lp-trials", type=int, default=12)
    parser.add_argument("--milp-seconds", type=float, default=12)
    args = parser.parse_args()
    archive, single = source_data(ROOT)
    if args.search:
        source = {}
        for label in SPECS:
            source[label] = sparsify(label, archive, single, args.lp_trials, args.milp_seconds)
            current = source[label]
            print(f"{label}: {current['archived_rows']} to {len(current['rows'])} rows", flush=True)
        args.output.write_text(json.dumps(source, indent=2) + "\n")
    else:
        source = json.loads(args.output.read_text())
    print(json.dumps(cross_check(source, archive, single)))


if __name__ == "__main__":
    main()
