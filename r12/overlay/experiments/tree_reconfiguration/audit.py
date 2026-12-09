"""Audit deployable tree matrices and replay same-key tree migrations offline."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from itertools import chain, combinations
import json
from math import comb
from pathlib import Path
from random import Random
import secrets
from time import perf_counter

from access import mask, members
from experiments.policy_reconfiguration.audit import contains_target
from experiments.policy_reconfiguration.policy import digest, order_ranks
from linear import RISTRETTO_ORDER
from research.verify_discounted_rootward_trees import rooted_tree
from signing_lab import Ristretto, coefficients, redistribute, secret_rows, sign, weighted_points
from topology import Overlaps

from .policy import QUORUM, SEED, SMALL_STAGES, fixtures, tree_layout


def sparse_membership(layout):
    """Return an exact target-membership check with shared coalition prefixes."""
    prime = layout.p
    row_lists = tuple(tuple(tuple((i, x) for i, x in enumerate(row) if x) for row in rows)
                      for rows in layout.rows)
    target = tuple((i, x) for i, x in enumerate(layout.targets[0]) if x)

    def reduce(row, basis):
        result = dict(row)
        for pivot, vector in basis:
            if factor := result.get(pivot):
                for column, value in vector:
                    remaining = (result.get(column, 0) - factor * value) % prime
                    if remaining:
                        result[column] = remaining
                    else:
                        result.pop(column, None)
        return result

    @lru_cache(maxsize=256)
    def prefix(people):
        if not people:
            return ()
        return extend(prefix(people[:-1]), people[-1])

    def extend(basis, signer):
        rows = dict(basis)
        for row in row_lists[signer]:
            remainder = reduce(row, sorted(rows.items()))
            if remainder:
                pivot = min(remainder)
                inverse = pow(remainder[pivot], -1, prime)
                rows[pivot] = tuple((i, value * inverse % prime) for i, value in remainder.items())
        return tuple(sorted(rows.items()))

    def contains(people):
        basis = extend(prefix(people[:-1]), people[-1]) if people else ()
        return not reduce(target, basis)

    return contains


def denied_fours(model):
    bits = tuple(1 << i for i in range(model.n))
    domains = tuple(mask(domain) for domain in model.domains)
    return {domain | bit for domain in domains for bit in bits if not domain & bit}


def verify_five_boundary(n, denied):
    """Every five-set either has no barred four-set or is visited here."""
    bits = tuple(1 << i for i in range(n))
    checks = 0
    for quartet in denied:
        removals = tuple(quartet ^ bits[i] for i in members(quartet))
        for bit in bits:
            if quartet & bit:
                continue
            if all((triple | bit) in denied for triple in removals):
                raise ValueError(f"a five-set has no authorized four-set: {members(quartet | bit)}")
            checks += 1
    return checks


def large_coalitions(model, denied, sample, seed):
    rng = Random(seed)
    people = range(model.n)
    cohorts = {}
    for size in range(4):
        if comb(model.n, size) <= sample:
            groups = set(combinations(people, size))
        else:
            groups = set()
            while len(groups) < sample:
                groups.add(tuple(sorted(rng.sample(people, size))))
        cohorts[f"size_{size}"] = groups
    cohorts["all_forbidden_quartets"] = {tuple(members(group)) for group in denied}
    global_allowed = set()
    while len(global_allowed) < sample:
        candidate = tuple(sorted(rng.sample(people, 4)))
        if mask(candidate) not in denied:
            global_allowed.add(candidate)
    cohorts["authorized_global"] = global_allowed

    branch_groups = set()
    sites, parents, _, children = rooted_tree(model.arcs)
    for site in sorted(sites):
        if len(children[site]) < 2:
            continue
        nearby = {site, *children[site]}
        if site in parents:
            nearby.add(parents[site])
        local = sorted(i for j in nearby for i in range(3*j, 3*j+3))
        candidates = [group for group in combinations(local, 4) if mask(group) not in denied]
        branch_groups.update(rng.sample(candidates, min(32, len(candidates))))
    cohorts["authorized_near_each_branch"] = branch_groups

    core = [i for i in people if i // 3 in model.touched]
    exterior = [i for i in people if i // 3 not in model.touched]
    mixed = set()
    while len(mixed) < sample:
        candidate = tuple(sorted((*rng.sample(core, 2), *rng.sample(exterior, 2))))
        if mask(candidate) not in denied:
            mixed.add(candidate)
    cohorts["authorized_mixed_core_exterior"] = mixed
    return sorted(set().union(*cohorts.values())), {name: len(groups) for name, groups in cohorts.items()}


def audit_matrix(task):
    name, variant, model, selected, sample = task
    start = perf_counter()
    layout = tree_layout(model, selected)
    check = sparse_membership(layout)
    denied = denied_fours(model)
    verify_sessions = verify_five_boundary(model.n, denied)
    exhaustive = model.n == 48
    if exhaustive:
        groups = chain.from_iterable(combinations(range(model.n), size) for size in range(5))
        cohorts = {f"size_{size}": comb(model.n, size) for size in range(5)}
        total = sum(cohorts.values())
    else:
        groups, cohorts = large_coalitions(model, denied, sample, SEED)
        total = len(groups)
    cross_checks = set(Random(SEED).sample(range(total), min(512, total)))
    counts = [0, 0]
    for index, group in enumerate(groups):
        expected = len(group) == 4 and mask(group) not in denied
        actual = check(group)
        if actual != expected:
            raise ValueError(f"{name}/{variant} disagrees with the policy at {group}")
        if index in cross_checks and actual != contains_target(layout, group):
            raise ValueError(f"{name}/{variant} sparse and dense ranks disagree at {group}")
        counts[expected] += 1
    return {"fixture": name, "layout": variant, "participants": model.n, "edges": len(model.arcs),
            "symbol_count": sum(map(len, layout.rows)), "peak": max(map(len, layout.rows)),
            "exterior_width": 1, "discounted_leaves": sorted(selected), "matrix_sha256": digest(layout),
            "coverage": "exhaustive_up_to_four" if exhaustive else "all_forbidden_four_and_stratified",
            "group_cohorts": cohorts, "four_forbidden_policy_total": len(denied),
            "forbidden_checked": counts[0], "authorized_checked": counts[1],
            "dense_cross_checks": len(cross_checks), "five_subsets_covered": comb(model.n, 5),
            "five_supersets_visited_with_duplicates": verify_sessions, "seconds": perf_counter() - start}


def replay(chain_cases, variant, key_count):
    group = Ristretto()
    old_model = Overlaps(chain_cases[0][1].n, ())
    old_layout = tree_layout(old_model)
    keys = tuple(1 + secrets.randbelow(RISTRETTO_ORDER - 1) for _ in range(key_count))
    public_keys = tuple(group.base(key) for key in keys)
    shares = [secret_rows(old_layout, key) for key in keys]
    result = []
    for name, new_model, selected in chain_cases:
        layout = tree_layout(new_model, selected if variant == "discounted" else frozenset())
        old_plan, new_plan = coefficients(old_layout, QUORUM), coefficients(layout, QUORUM)
        if old_plan is None or new_plan is None:
            raise ValueError("the stable test signing group is unavailable")
        new_domain = sorted(set(new_model.extra_domains) - set(old_model.extra_domains))[-1]
        observer = max(i for i in range(new_model.n) if i // 3 not in new_model.touched)
        witness = tuple(sorted((*new_domain, observer)))
        if coefficients(old_layout, witness) is None or coefficients(layout, witness) is not None:
            raise ValueError("the grant change did not withdraw the selected recovery witness")
        ranks = order_ranks(old_layout, layout, old_plan, (observer,), witness)
        shares = [redistribute(old, old_plan, layout) for old in shares]
        for i, (material, public_key) in enumerate(zip(shares, public_keys, strict=True)):
            points = {j: tuple(group.base(value) for value in material[j]) for j in new_plan}
            public_shares = weighted_points(group, new_plan, points)
            if group.sum(tuple(public_shares.values())) != public_key:
                raise ValueError("redistribution changed the public key")
            sign(group, public_key, f"tree-offline/{name}/{i}".encode(), new_plan, material, public_shares)
        result.append({"fixture": name, "layout": variant, "key_batch": key_count,
                       "signatures_verified_under_initial_key": key_count,
                       "old_edges": len(old_model.arcs), "new_edges": len(new_model.arcs),
                       "stable_quorum": QUORUM, "joint_observation_ranks": ranks})
        old_model, old_layout = new_model, layout
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--sample", type=int, default=512,
                        help="sample per large coalition stratum in addition to every forbidden quartet")
    args = parser.parse_args()
    if args.jobs < 1 or not 1 <= args.sample <= 512:
        parser.error("use positive jobs and a sample in [1, 512]")
    args.output.mkdir(parents=True, exist_ok=True)
    snapshots = fixtures()
    manifest = {}
    tasks = []
    for name, (model, grants, selected) in snapshots.items():
        manifest[name] = {"participants": model.n, "arcs": model.arcs, "grants": grants,
                          "discounted_leaves": sorted(selected)}
        if name != "matched-low":
            tasks.append((name, "ordinary", model, frozenset(), args.sample))
        if selected:
            tasks.append((name, "discounted", model, selected, args.sample))
    (args.output / "fixtures.json").write_text(json.dumps(manifest, indent=2) + "\n")
    start = perf_counter()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        work = {pool.submit(audit_matrix, task): task[:2] for task in tasks}
        matrices = {}
        for future in as_completed(work):
            result = future.result()
            matrices[work[future]] = result
            print(f"{result['fixture']}/{result['layout']}: "
                  f"{result['authorized_checked'] + result['forbidden_checked']} rank checks, "
                  f"{result['symbol_count']} symbols", flush=True)
    cases = [(f"fork-{k}", snapshots[f"fork-{k}"][0], snapshots[f"fork-{k}"][2]) for k in SMALL_STAGES[1:]]
    migrations = [item for variant in ("ordinary", "discounted") for batch in (1, 32)
                  for item in replay(cases, variant, batch)]
    for name, variant in (("matched-high", "ordinary"), ("matched-low", "discounted")):
        model, _, selected = snapshots[name]
        migrations.extend(replay([(name, model, selected)], variant, 1))
    result = {"field_prime": str(RISTRETTO_ORDER), "projection_seed": SEED,
              "mode": "offline_fixture_grants_and_in_memory_redistribution",
              "matrix_audits": [matrices[task[:2]] for task in tasks], "migrations": migrations,
              "signatures_verified": sum(item["signatures_verified_under_initial_key"] for item in migrations),
              "wall_seconds": perf_counter() - start}
    (args.output / "audit.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"{len(matrices)} matrices and {result['signatures_verified']} offline signatures verified", flush=True)


if __name__ == "__main__":
    main()
