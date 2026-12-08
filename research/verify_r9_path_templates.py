"""Verify the original path construction through exact mask and primary templates."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from hashlib import sha256
from itertools import chain
import json
from math import gcd, lcm
from pathlib import Path
from time import perf_counter

from linear import RISTRETTO_ORDER, basis, nullspace
from verify_r5_foundations import ROOT, integer_basis, integer_rank
from verify_repeated_path_layout import (
    MAX_MODULES, MIN_MODULES, formal_layout, read_lifts, representatives, target_rank, verify_state_transition,
)


def balanced(value, prime):
    if prime is None:
        return value
    value %= prime
    return value - prime if value > prime // 2 else value


def sparse(row, prime):
    result = []
    for j, value in enumerate(row):
        if value:
            value = balanced(value, prime)
            if value:
                result.append((j, value))
    return tuple(result)


def primitive(column):
    common = gcd(*column)
    first = next(value for value in column if value)
    scale = common if first > 0 else -common
    return tuple(value // scale for value in column)


def column_entries(rows):
    columns = defaultdict(list)
    for i, row in enumerate(rows):
        for j, value in row:
            columns[j].append((i, value))
    return columns


def small_pivots(rows, prime, lifts=None):
    """Use equations on at most three coefficients before the residual template test."""
    rows = list(rows)
    lifts = list(lifts) if lifts is not None else None
    pivots = [0, 0, 0]
    while rows:
        columns = column_entries(rows)
        pivot = min(columns.values(), key=len, default=())
        if not pivot or len(pivot) > len(pivots):
            break
        pivots[len(pivot) - 1] += 1
        first, x = pivot[0]
        for other, y in pivot[1:]:
            common = gcd(x, y)
            weights = (x // common, -y // common)
            # Parametrize this equation using the nonpivot coefficients.
            rows[other] = lift_combination(weights, (rows[other], rows[first]), prime)
            if lifts is not None:
                lifts[other] = lift_combination(weights, (lifts[other], lifts[first]), prime)
        del rows[first]
        if lifts is not None:
            del lifts[first]
    signatures = set()
    for entries in column_entries(rows).values():
        column = [0] * len(rows)
        for index, value in entries:
            column[index] = value
        signatures.add(primitive(column))
    columns = tuple(sorted(signatures))
    return len(rows), columns, lifts, pivots


def split_columns(width, columns):
    """Split independent connected components in the row-column support."""
    components = [1 << i for i in range(width)]
    supports = [sum(1 << i for i, value in enumerate(col) if value) for col in columns]
    for bits in supports:
        touched = [part for part in components if part & bits]
        if len(touched) > 1:
            components = [part for part in components if not part & bits] + [sum(touched)]
    for bits in components:
        indices = tuple(i for i in range(width) if bits & (1 << i))
        piece = tuple(sorted(tuple(column[i] for i in indices)
                             for support, column in zip(supports, columns, strict=True) if support & bits))
        yield indices, piece


def rational_nullspace(columns, width):
    rows = integer_basis(columns)
    pivots = tuple(next(i for i, value in enumerate(row) if value) for row in rows)
    vectors = []
    for free in sorted(set(range(width)) - set(pivots)):
        result = [Fraction(0)] * width
        result[free] = Fraction(1)
        for row, pivot in reversed(tuple(zip(rows, pivots, strict=True))):
            result[pivot] = -sum((row[j] * result[j] for j in range(pivot + 1, width)), Fraction(0)) / row[pivot]
        scale = lcm(*(value.denominator for value in result))
        vectors.append(tuple(int(value * scale) for value in result))
    return tuple(vectors)


def lift_combination(weights, rows, prime):
    result = defaultdict(int)
    for weight, row in zip(weights, rows, strict=True):
        for j, value in row:
            result[j] += weight * value
    return tuple((j, value) for j, raw in sorted(result.items()) if (value := balanced(raw, prime)))


def signature_hash(key):
    return sha256(repr(key).encode()).hexdigest()


class Templates:
    def __init__(self, prime):
        self.prime = prime
        self.primary = {}
        self.kernel = {}
        self.full_rank = integer_rank if prime is None else lambda rows: len(basis(rows, prime))
        self.counts = Counter()

    def rank(self, rows):
        remaining, columns, _, pivots = small_pivots(rows, self.prime)
        rank = sum(pivots)
        new = False
        self.counts["primary_unary_pivots"] += pivots[0]
        self.counts["primary_binary_pivots"] += pivots[1]
        self.counts["primary_ternary_pivots"] += pivots[2]
        if not columns:
            return rank, new
        for _, key in split_columns(remaining, columns):
            if not key:
                continue
            if key not in self.primary:
                self.primary[key] = self.full_rank(key)
                new = True
            rank += self.primary[key]
            self.counts["primary_template_queries"] += 1
        return rank, new

    def release(self, lifts, masks):
        remaining, columns, lifts, pivots = small_pivots(masks, self.prime, lifts)
        self.counts["mask_unary_pivots"] += pivots[0]
        self.counts["mask_binary_pivots"] += pivots[1]
        self.counts["mask_ternary_pivots"] += pivots[2]
        if not remaining:
            return (), sum(pivots), False
        new = False
        released = []
        for positions, component in split_columns(remaining, columns):
            selected = tuple(lifts[i] for i in positions)
            if not component:
                assert len(selected) == 1
                released.extend(selected)
                continue
            self.counts["mask_template_queries"] += 1
            key = (len(positions), component)
            if key not in self.kernel:
                self.kernel[key] = (rational_nullspace(component, len(positions)) if self.prime is None
                                    else nullspace(component, len(positions), self.prime))
                new = True
            released.extend(lift_combination(weights, selected, self.prime) for weights in self.kernel[key])
        return tuple(released), remaining + sum(pivots) - len(released), new


def audit_window(task):
    modules, prime = task
    started = perf_counter()
    lifts = read_lifts(ROOT)
    old_path = ROOT / "results/path_repeated_layout_20261202.json"
    old = json.loads(old_path.read_text())["rational" if prime is None else "ristretto"]
    original = next(row for row in old["representatives"] if row["modules"] == modules)
    dimension, rows = formal_layout(ROOT, modules, lifts)
    primary = tuple(sparse(rows_i[0][:dimension], prime) for rows_i in rows)
    auxiliary_lifts = tuple(tuple(sparse(row[:dimension], prime) for row in rows_i[1:]) for rows_i in rows)
    auxiliary_masks = tuple(tuple(sparse(row[dimension:], prime) for row in rows_i[1:]) for rows_i in rows)
    certificate = Templates(prime)
    counts = Counter()
    raw_rechecks = 0
    repairs = 0
    mask_steps = 0
    for people in representatives(modules):
        chosen = tuple(primary[i] for i in people)
        wanted = target_rank(people)
        counts[len(people), wanted] += 1
        pure, new_pure = certificate.rank(chosen)
        if wanted == 4 and pure == 4:
            if new_pure:
                assert certificate.full_rank(tuple(rows[i][0][:dimension] for i in people)) == pure
                raw_rechecks += 1
            continue
        mask_steps += 1
        lifts = tuple(chain.from_iterable(auxiliary_lifts[i] for i in people))
        masks = tuple(chain.from_iterable(auxiliary_masks[i] for i in people))
        released, mask_rank, new_mask = certificate.release(lifts, masks)
        actual, new_residue = certificate.rank((*chosen, *released)) if released else (pure, False)
        if pure < actual:
            repairs += 1
        if min(4, actual) != wanted:
            raise ValueError(f"{modules} blocks, {people}, {prime}: expected {wanted}, got {actual}")
        if new_pure or new_mask or new_residue or len(people) == 1:
            full = tuple(row for i in people for row in rows[i])
            original_masks = tuple(row[dimension:] for i in people for row in rows[i][1:])
            original_rank = certificate.full_rank(full)
            if mask_rank != certificate.full_rank(original_masks) or original_rank - mask_rank != actual:
                raise ValueError(f"inconsistent template at view {people}")
            if len(people) == 1 and original_rank != len(full):
                raise ValueError(f"dependent shares for {people}")
            raw_rechecks += 1

    summary = [[*key, count] for key, count in sorted(counts.items())]
    if (summary != original["types_by_holders_and_rank"] or mask_steps != original["full_rank_differences"]
            or sum(counts.values()) != original["groups_checked"]):
        raise ValueError(f"representative coverage changed for {modules} blocks")
    return {"modules": modules, "prime": prime, "groups": sum(counts.values()), "mask_steps": mask_steps,
            "repairs": repairs, "original_elimination_cross_checks": raw_rechecks,
            **certificate.counts,
            "primary_signatures": sorted(map(signature_hash, certificate.primary)),
            "mask_signatures": sorted(map(signature_hash, certificate.kernel)),
            "seconds": round(perf_counter() - started, 3)}


def label(prime):
    return "rational" if prime is None else "ristretto255"


def run(modules, fields, workers, checkpoints):
    tasks = [(m, field) for m in modules for field in fields]
    completed = {}
    if checkpoints:
        checkpoints.mkdir(parents=True, exist_ok=True)
        for m, field in tasks:
            save = checkpoints / f"{label(field)}-{m}.json"
            if save.is_file():
                row = json.loads(save.read_text())
                assert (row["modules"], row["prime"]) == (m, field)
                completed[m, field] = row
    if len(completed) < len(tasks):
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(audit_window, key): key for key in tasks if key not in completed}
            for future in as_completed(futures):
                row = future.result()
                m, field = futures[future]
                if checkpoints:
                    save = checkpoints / f"{label(field)}-{m}.json"
                    save.write_text(json.dumps(row) + "\n")
                completed[m, field] = row
                print(f"{label(field)}/{m}: {row['groups']} views, {len(row['primary_signatures'])} primary, "
                      f"{len(row['mask_signatures'])} mask templates, {row['seconds']} s", flush=True)
    report = {}
    for field in fields:
        records = [completed[m, field] for m in modules]
        report[label(field)] = {
            "field_prime": field,
            **{key: sum(row.get(key, 0) for row in records) for key in (
                "groups", "mask_steps", "repairs", "original_elimination_cross_checks",
                "primary_template_queries", "mask_template_queries", "primary_unary_pivots", "primary_binary_pivots",
                "mask_unary_pivots", "mask_binary_pivots", "mask_ternary_pivots", "primary_ternary_pivots")},
            **{key.replace("_signatures", "_templates"): len(set(chain.from_iterable(row[key] for row in records)))
               for key in ("primary_signatures", "mask_signatures")},
            "windows": [{key: len(value) if key.endswith("_signatures") else value for key, value in row.items()
                         if key != "seconds"} for row in records],
        }
    return {"state_minors": verify_state_transition(), "fields": report}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modules", nargs="+", type=int, choices=range(MIN_MODULES, MAX_MODULES + 1),
                        default=list(range(MIN_MODULES, MAX_MODULES + 1)))
    parser.add_argument("--field", choices=("both", "rational", "ristretto255"), default="both")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--checkpoints", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    fields = [p for p in (None, RISTRETTO_ORDER) if args.field in ("both", label(p))]
    result = json.dumps(run(args.modules, fields, args.workers, args.checkpoints), indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")
