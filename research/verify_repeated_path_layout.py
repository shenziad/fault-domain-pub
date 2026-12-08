"""Replay the finite certificate for an optimal directed path of arbitrary length."""

import argparse
from collections import Counter
from itertools import combinations, permutations, product
import json
from math import comb, prod
from pathlib import Path
from random import Random

from check_repeated_path_masks import forms
from verify_five_edge_path import saturated_four_core
from verify_r5_foundations import ROOT, integer_rank


# State (u, r, w, m) before adding the next heavy-light pair.
STATE = ((0, 0, 0, 4), (0, -4, 1, -4), (0, 1, 0, 9), (30, 5, 0, 75))
INPUT = ((1, 0), (0, 0), (0, 0), (30, 2))
MAX_GAP = 3
FIRST_VISIBLE_MODULE = 2
MAX_END_DISTANCE = 1
MIN_MODULES = 3
MAX_MODULES = FIRST_VISIBLE_MODULE + 3 * MAX_GAP + MAX_END_DISTANCE


def multiply(matrix, column):
    return tuple(sum(x*y for x, y in zip(row, column, strict=True)) for row in matrix)


def determinant(matrix):
    size = len(matrix)
    return sum(
        (-1)**sum(order[i] > order[j] for i in range(size) for j in range(i+1, size))
        * prod(matrix[i][j] for i, j in enumerate(order))
        for order in permutations(range(size))
    )


def verify_state_transition():
    t, p = tuple(zip(*INPUT))
    ap = multiply(STATE, p)
    reach = determinant(tuple(zip(t, p, ap, multiply(STATE, ap), strict=True)))
    memory = determinant(STATE)
    if (memory, reach) != (120, -1672):
        raise ValueError("the state separation determinant changed")
    return memory, reach


def read_lifts(root):
    data = json.loads((root / "results/path_repeated_lifts_20261202.json").read_text())
    for key in ("first", "repeated"):
        table = data[key]
        if len(table) != 10 or any(len(r) != 3 or any(len(c) != 4 for c in r) for r in table):
            raise ValueError(f"invalid lift table {key}")
    if data["scale"] <= 0:
        raise ValueError("invalid denominator")
    return data


def formal_layout(root, modules, lifts):
    """Build the even path's integer rows, keeping four formal axes per pair."""
    primary, masks = forms(root, 4 + 2 * modules)
    old_core = saturated_four_core(root)
    dimension = 4 * (1 + modules)
    mask_dimension = 9 + 2 * modules
    groups = [[] for _ in primary]
    scale = lifts["scale"]

    for i, point in enumerate(primary):
        padded = (*point[:4], *(coordinate for j in range(4, len(point), 2)
                                 for coordinate in (*point[j:j+2], 0, 0)))
        groups[i].append((*padded, *(0,) * mask_dimension))
    for module in range(1, modules + 1):
        table = iter(lifts["first" if module == 1 else "repeated"])
        start = 6 * (modules - module)
        for i in range(start, start + 6):
            for mask in masks[i]:
                blocks = next(table)
                lift = [0] * dimension
                for offset, coordinates in zip((-1, 0, 1), blocks, strict=True):
                    other = module + offset
                    if 0 <= other <= modules:
                        lift[4*other:4*(other+1)] = coordinates
                groups[i].append((*lift, *(scale*x for x in mask)))
        if next(table, None) is not None:
            raise ValueError("a repeated pair did not use exactly ten lifts")

    for i, holder in enumerate(old_core, 6*modules):
        for old_row in holder[1:]:
            groups[i].append((*old_row[:4], *(0,) * (4*modules),
                              *old_row[4:], *(0,) * (2*modules)))
    widths = (2, 2, 3, 3, 3, 3)*modules + (2, 2, 3, 3, 3, 3)*2 + (2, 2, 3)
    if tuple(map(len, groups)) != widths:
        raise ValueError("the path's widths changed")
    return dimension, tuple(tuple(group) for group in groups)


def module_groups(modules):
    ranges = [range(6*modules, 6*modules + 15)]
    ranges.extend(range(6*(modules-i), 6*(modules-i+1)) for i in range(1, modules+1))
    return [tuple(tuple(combinations(people, n)) for n in range(5)) for people in ranges]


def multiplicities(module_count, budget):
    if not module_count:
        if not budget:
            yield ()
        return
    for n in range(1, budget-module_count+2):
        for rest in multiplicities(module_count-1, budget-n):
            yield (n, *rest)


def representatives(modules):
    """Enumerate the compressed connected groups, with up to four holders."""
    choices = module_groups(modules)
    for occupied in range(1, 5):
        for sites in combinations(range(modules + 1), occupied):
            if (modules > MIN_MODULES
                    and (sites[0] > FIRST_VISIBLE_MODULE or modules-sites[-1] > MAX_END_DISTANCE)):
                continue
            if any(right-left > MAX_GAP for left, right in zip(sites, sites[1:])):
                continue
            for size in range(occupied, 5):
                for counts in multiplicities(occupied, size):
                    for parts in product(*(choices[site][n] for site, n in zip(sites, counts, strict=True))):
                        yield tuple(sorted(i for part in parts for i in part))


def target_rank(people):
    group = frozenset(people)
    domain = any(i % 3 == 0 and i+1 in group and (i+2 in group or i+5 in group)
                 for i in people)
    return len(people) - int(domain)


def core_rank_statistics(dimension, rows, groups, rank):
    counts = Counter()
    eliminated = 0
    for people in groups:
        wanted = target_rank(people)
        counts[len(people), wanted] += 1
        if wanted == 4 and rank(tuple(rows[i][0][:dimension] for i in people)) == 4:
            continue
        full = tuple(row for i in people for row in rows[i])
        masks = tuple(row[dimension:] for i in people for row in rows[i][1:])
        actual = rank(full) - rank(masks)
        eliminated += 1
        if min(4, actual) != wanted:
            raise ValueError(f"coalition {people}: primary rank {actual}, expected {wanted}")
        if len(people) == 1 and rank(full) != len(full):
            raise ValueError(f"holder {people} does not have independent share rows")
    return {"types_by_holders_and_rank": [[*key, count] for key, count in sorted(counts.items())],
            "groups_checked": sum(counts.values()), "full_rank_differences": eliminated}


def certificate(root, lifts, prime=None):
    state_det, reach_det = verify_state_transition()
    rank = integer_rank
    if prime is not None:
        from linear import basis
        if prime < 2 or state_det * reach_det * lifts["scale"] % prime == 0:
            raise ValueError("the selected field can make the interface singular")
        rank = lambda rows: len(basis(rows, prime))
    records = []
    max_squared_norm = 0
    for modules in range(MIN_MODULES, MAX_MODULES+1):
        dimension, rows = formal_layout(root, modules, lifts)
        try:
            info = core_rank_statistics(dimension, rows, representatives(modules), rank)
        except ValueError as error:
            raise ValueError(f"{modules} modules: {error}") from error
        max_squared_norm = max(max_squared_norm, max(sum(x*x for x in row)
                               for holder in rows for row in holder))
        records.append({"modules": modules, **info})
    # At most twelve rows lie in a view. Bound all its nonzero minors
    # and those of its mask or primary submatrices by Hadamard.
    return {"field_prime": prime, "state_determinant": state_det,
            "separation_determinant": reach_det, "lift_denominator": lifts["scale"],
            "min_repeated_layout_modules": MIN_MODULES,
            "max_representative_modules": MAX_MODULES,
            "prime_greater_than_for_integer_minor_transfer": max_squared_norm**6,
            "total_groups_checked": sum(record["groups_checked"] for record in records),
            "total_rank_differences": sum(record["full_rank_differences"] for record in records),
            "representatives": records}


def project_path(root, lifts, edges, participants, prime, seed):
    """Instantiate the formal rows and two or more exterior domains for an audit."""
    from constructions import make_sharing, partition_rows, vector
    from topology import Overlaps

    if edges < 9 or participants < 3*(edges+1)+6 or participants % 3:
        raise ValueError("use at least nine edges and two complete exterior sites")
    if prime <= 4 * sum(comb(participants, i) for i in range(5)):
        raise ValueError("the field is below the projection bound")
    dimension, core = formal_layout(root, (edges-3)//2, lifts)
    if edges % 2:
        core = core[3:]
    rng = Random(seed)
    image = tuple(vector(rng, prime) for _ in range(dimension))
    columns = tuple(zip(*image, strict=True))
    rows = [tuple((*[sum(a*b for a, b in zip(row[:dimension], col, strict=True))
                    for col in columns], *row[dimension:]) for row in holder)
            for holder in core]
    padding = (0,) * (len(core[0][0])-dimension)
    exterior = partition_rows(participants-len(core), rng, prime)
    rows.extend(((*row, *padding),) for row in exterior)
    model = Overlaps(participants, tuple((i, i+1) for i in range(edges)))
    return model, make_sharing(prime, (*vector(rng, prime), *padding), rows)


def verify_examples(root, lifts):
    from connected import certify_layout
    from linear import RISTRETTO_ORDER

    examples = []
    seed = 2301
    for edges in (9, 10):
        n = 3*(edges+1)+6
        model, sharing = project_path(root, lifts, edges, n, RISTRETTO_ORDER, seed)
        run = certify_layout(sharing, model.domains, check_fives=True)
        expected = n + 5*edges + 4 + edges % 2
        if run["symbols"] != expected or run["max"] != 3:
            raise ValueError("the implemented layout does not attain the lower bound")
        examples.append({"edges": edges, "participants": n, **run})
    return {"field_prime": RISTRETTO_ORDER, "projector_seed": seed, "examples": examples}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--ristretto", action="store_true", help="replay directly in the Ristretto255 scalar field")
    parser.add_argument("--examples", action="store_true", help="check two projected layouts with exterior sites")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    prime = None
    if args.ristretto and not args.examples:
        from linear import RISTRETTO_ORDER
        prime = RISTRETTO_ORDER
    lifts = read_lifts(args.root)
    result = verify_examples(args.root, lifts) if args.examples else certificate(args.root, lifts, prime)
    data = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
