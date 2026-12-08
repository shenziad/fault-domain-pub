"""Check all relevant coalitions and measure the existing Schnorr signing prototype."""

import argparse
import hashlib
import json
import os
import platform
import random
import secrets
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from access import OVERLAP, independent_clusters, instance, mask, masks, members, policy, qualified
from constructions import conjunctive, disjoint, local, multi_local, two_gates
from linear import RISTRETTO_ORDER, Sharing, basis
import signing_lab as schnorr


METHODS = {"per_domain": conjunctive, "two_gates": two_gates, "local": local}


def verify_case(name, n, p, seed):
    domains = instance(name, n)
    domain_masks = tuple(mask(domain) for domain in domains)
    # At most two domains can be contained in any five-set. They can invalidate
    # at most four of its five four-subsets, so every authorized set contains a good four-set.
    if any((a | b | c).bit_count() <= 5 for a, b, c in combinations(domain_masks, 3)):
        raise ValueError("the small-coalition proof does not apply to these domains")
    groups = list(range(1 << n)) if n <= 12 else [group for k in range(5) for group in masks(n, k)]
    models = {"per_domain": conjunctive(name, n, p),
              "two_gates": two_gates(name, n, p, seed), "local": local(name, n, p, seed)}
    ranks, counts = {}, Counter()
    for label, scheme in models.items():
        if len(basis(scheme.targets, p)) != 1:
            raise ValueError("the dealer line is degenerate")
        sizes = [len(block) for block in scheme.rows]
        goal = {"per_domain": n + len(domains) * (n - 3), "two_gates": 2 * n - 3,
                "local": n + (7 if name == "pair" else 9)}[label]
        if sum(sizes) != goal:
            raise ValueError("unexpected row count")
        for group in groups:
            expected = int(qualified(group, domain_masks))
            received = scheme.leakage(group)
            if expected != received:
                raise ValueError(f"{name} {n} {label} disagrees on {members(group)}")
            if label == "local":
                counts[(group.bit_count(), expected)] += 1
        ranks[label] = {"per_player": sizes, "total": sum(sizes), "maximum": max(sizes),
                        "checked_coalitions": len(groups)}
    baseline = disjoint(n, p, seed)
    mistaken = [group for group in masks(n, 4)
                if baseline.leakage(group) != int(qualified(group, domain_masks))]
    miss = n - 3 - int(name == "pair")
    if len(mistaken) != miss or not all(not qualified(g, domain_masks) for g in mistaken):
        raise ValueError("unexpected control for the removed overlap gate")
    local_model = models["local"]
    uncorrected = Sharing(p, local_model.targets, tuple((block[0],) for block in local_model.rows))
    failures = Counter()
    for group in masks(n, 4):
        have = uncorrected.leakage(group)
        if have != int(qualified(group, domain_masks)):
            failures["false_authorization" if have else "false_denial"] += 1
    return {"case": name, "n": n, "field_order": str(p), "seed": seed, "domains": domains,
            "boundary_argument": "Every five-set contains an authorized four-set",
            "minimal_authorized": counts[(4, 1)], "forbidden_fours": counts[(4, 0)],
            "per_size": [{"size": k, "authorized": counts[(k, 1)], "forbidden": counts[(k, 0)]}
                         for k in sorted({size for size, _ in counts})],
            "schemes": ranks, "without_overlap_gate_bad_authorizations": len(mistaken),
            "without_local_auxiliary_on_fours": dict(failures)}


def all_placements(p):
    base = instance("disjoint")
    counts = Counter()
    tests = {name: (two_gates(name, 9, p), local(name, 9, p)) for name in OVERLAP}
    for extra in combinations(range(9), 3):
        if extra in base:
            continue
        name = "transversal" if all(len(set(domain) & set(extra)) == 1 for domain in base) else "pair"
        canonical = OVERLAP[name]
        order = sorted(base, key=lambda domain: -len(set(domain) & set(extra)))
        permutation = [0] * 9
        for source, dest in zip(base, order, strict=True):
            s = sorted(source, key=lambda node: (node not in canonical, node))
            t = sorted(dest, key=lambda node: (node not in extra, node))
            for i, j in zip(s, t, strict=True):
                permutation[j] = i
        allowed = policy(9, (*base, extra))
        for layout in tests[name]:
            permuted = Sharing(p, layout.targets, tuple(layout.rows[i] for i in permutation))
            permuted.verify(allowed, exhaustive=True)
        counts[name] += 1
    return {"field_order": str(p), "placements": dict(counts),
            "tests": sum(counts.values()) * 512 * 2}


def check_clusters(p, seed):
    records = []
    for kinds in (("pair", "pair"), ("pair", "transversal"), ("transversal", "transversal")):
        untouched = 6
        n, domains = independent_clusters(kinds, untouched)
        scheme = multi_local(kinds, untouched, p, seed)
        domain_masks = tuple(mask(domain) for domain in domains)
        if any((a | b | c).bit_count() <= 5 for a, b, c in combinations(domain_masks, 3)):
            raise ValueError("a five-set might lack an authorized four-subset")
        sizes = [len(block) for block in scheme.rows]
        additions = 7 * kinds.count("pair") + 9 * kinds.count("transversal")
        if sum(sizes) != n + additions or sizes[-untouched:] != [1] * untouched:
            raise ValueError("the independent clusters did not preserve the expected layout")
        checked = Counter()
        for k in range(5):
            for coalition in masks(n, k):
                expected = int(qualified(coalition, domain_masks))
                if scheme.leakage(coalition) != expected:
                    raise ValueError(f"failure on {kinds}, coalition {members(coalition)}")
                checked[expected] += 1
        records.append({"kinds": kinds, "untouched": untouched, "n": n, "domains": domains,
                        "rows": sizes, "total": sum(sizes), "checked": dict(checked)})
    return {"field_order": str(p), "seed": seed, "cases": records}


def signing(repetitions):
    group = schnorr.Ristretto()
    key = 1 + secrets.randbelow(RISTRETTO_ORDER - 1)
    public_key = group.base(key)
    rng = random.Random(260071)

    def prepare(layout, quorum, public):
        coefficients = schnorr.coefficients(layout, quorum)
        if coefficients is None or any(not any(values) for values in coefficients.values()):
            raise ValueError("invalid reconstruction plan")
        points = schnorr.weighted_points(group, coefficients, public)
        if group.sum(points.values()) != public_key:
            raise ValueError("invalid reconstruction of the aggregate public key")
        return coefficients, points

    cases = []
    for n in (9, 24):
        for name in OVERLAP:
            domain_masks = tuple(mask(d) for d in instance(name, n))
            all_quorums = [members(g) for g in masks(n, 4) if qualified(g, domain_masks)]
            if n == 9:
                quorums = all_quorums
            else:
                # Retain quorums both within and outside the overlapping domains.
                strata = defaultdict(list)
                for quorum in all_quorums:
                    strata[sum(i < (6 if name == "pair" else 9) for i in quorum)].append(quorum)
                quorums = sorted(q for values in strata.values()
                                 for q in rng.sample(values, min(16, len(values))))
            models = {label: build(name, n) for label, build in METHODS.items()}
            material = {label: schnorr.deal(model, key, group) for label, model in models.items()}
            checks, cached = {}, {}
            for label, model in models.items():
                shares, public = material[label]
                delta, _ = schnorr.deal(model, 0, group)
                refreshed = [[(a + b) % RISTRETTO_ORDER for a, b in zip(x, y, strict=True)]
                             for x, y in zip(shares, delta, strict=True)]
                outputs = []
                for state in (shares, refreshed):
                    row_points = [[group.base(value) for value in block] for block in state]
                    for quorum in quorums:
                        plan, points = prepare(model, quorum, row_points)
                        signature = schnorr.sign(group, public_key, b"check", plan, state, points)
                        if schnorr.verify_signature(group, public_key, b"changed", signature):
                            raise ValueError("signature verified against a changed message")
                        outputs.append(len(signature[0]) + len(schnorr.scalar(signature[1])))
                compiled = {q: prepare(model, q, public) for q in quorums}
                cached[label] = compiled
                checks[label] = {"stored_scalars": sum(map(len, model.rows)),
                                 "verified_before_and_after_refresh": len(outputs),
                                 "signature_bytes": sorted(set(outputs)),
                                 "nonzero_weights": dict(Counter(sum(w != 0 for item in plan.values() for w in item)
                                                                 for plan, _ in compiled.values()))}

            samples = {label: {"deal": [], "compile_and_derive_public": [], "hot_sign": []}
                       for label in models}
            for _ in range(61):
                labels = list(models)
                rng.shuffle(labels)
                for label in labels:
                    schnorr.measure(samples[label]["deal"], schnorr.deal, models[label], key, group)
            for _ in range(repetitions):
                for quorum in rng.sample(quorums, len(quorums)):
                    labels = list(models)
                    rng.shuffle(labels)
                    for label in labels:
                        shares, commitments = material[label]
                        schnorr.measure(samples[label]["compile_and_derive_public"],
                                        prepare, models[label], quorum, commitments)
                        plan, points = cached[label][quorum]
                        schnorr.measure(samples[label]["hot_sign"], schnorr.sign, group, public_key,
                                        b"timing", plan, shares, points)
            for label in models:
                count = checks[label]["stored_scalars"]
                checks[label]["private_deal_bytes"] = count * 32
                checks[label]["stats"] = {phase: schnorr.summarize(values)
                                          for phase, values in samples[label].items()}
            cases.append({"n": n, "case": name, "quorums": len(quorums),
                          "all_minimal_quorums": len(all_quorums), "quorum_members": quorums,
                          "layouts": checks, "samples_thread_ns": samples})

    migrations = []
    for source_case, destination_case in (("pair", "transversal"), ("transversal", "pair")):
        n = 24
        source_domains = tuple(mask(g) for g in instance(source_case, n))
        dest_domains = tuple(mask(g) for g in instance(destination_case, n))
        old_quorum = next(members(g) for g in masks(n, 4)
                          if qualified(g, source_domains) and not qualified(g, dest_domains))
        new_quorum = next(members(g) for g in masks(n, 4)
                          if qualified(g, dest_domains) and not qualified(g, source_domains))
        values = {}
        for name, build in METHODS.items():
            source, dest = (build(case, n) for case in (source_case, destination_case))
            if (schnorr.coefficients(source, new_quorum) is not None
                    or schnorr.coefficients(dest, old_quorum) is not None):
                raise ValueError("chosen quorums must differ in authorization")
            source_shares, _ = schnorr.deal(source, key, group)
            shares = schnorr.redistribute(source_shares, schnorr.coefficients(source, old_quorum), dest)
            points = [[group.base(share) for share in node] for node in shares]
            plan, public = prepare(dest, new_quorum, points)
            schnorr.sign(group, public_key, b"migration", plan, shares, public)
            values[name] = {"private_payload_4_dealers_bytes": 4 * 32 * sum(map(len, dest.rows)),
                            "same_public_key_signature": True}
        migrations.append({"source": source_case, "destination": destination_case,
                           "source_quorum": old_quorum, "destination_quorum": new_quorum,
                           "layouts": values})
    return {"n_repetitions": repetitions, "timer": "single-thread CPU nanoseconds", "python": platform.python_version(),
            "libsodium": group.version, "cpu_affinity": sorted(os.sched_getaffinity(0)),
            "signing_backend_sha256": hashlib.sha256(Path(schnorr.__file__).read_bytes()).hexdigest(),
            "scope": "Trusted dealer and honest signers over local transport", "cases": cases,
            "same_key_reconfiguration": migrations}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check", "placements", "clusters", "sign"))
    parser.add_argument("--case", choices=OVERLAP, default="pair")
    parser.add_argument("--n", type=int, default=9)
    parser.add_argument("--seed", type=int, default=71)
    parser.add_argument("--field", choices=("small", "ristretto"), default="small")
    parser.add_argument("--repetitions", type=int, default=8)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    p = 65537 if args.field == "small" else RISTRETTO_ORDER
    if args.action == "check":
        record = verify_case(args.case, args.n, p, args.seed)
    elif args.action == "placements":
        record = all_placements(p)
    elif args.action == "clusters":
        record = check_clusters(p, args.seed)
    else:
        record = signing(args.repetitions)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(record, separators=(",", ":")) + "\n")
    print(args.output, flush=True)


if __name__ == "__main__":
    main()
