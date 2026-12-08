"""Recheck the rank layouts and the local witnesses for overlap topologies."""

import argparse
import json
import math
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

from access import mask, members, policy, qualified
from certificates import check
from connected import certify_layout
from entropy import inequalities, verify
from linear import RISTRETTO_ORDER
from topology import (
    Overlaps, anchor, cover_layout, forest_cost, forest_layout, incident_lines, pair,
    partition_conjunction, single_outgoing_layout, triple_cover_layout,
)
from witnesses import find_edges, witness_constraints


def chain(k):
    return tuple((i, i + 1) for i in range(k))


def chain_proof_table(records):
    """Verify two endpoint inequalities and render their ordinary Shannon rows."""
    model = Overlaps(9, chain(2))
    keep = (0, 1, 3, 4, 5, 6, 7, 8)
    idx = {j: i for i, j in enumerate(keep)}
    domains = tuple(tuple(idx[j] for j in group) for group in model.domains if set(group) <= idx.keys())
    base = list(inequalities(len(keep), policy(len(keep), domains)))
    objectives = {
        (0, 1): {0: 1, 1: 4, 5: 1, 6: 1, 8: 1},
        (6, 7): {0: 1, 1: 1, 6: 3, 7: 2, 8: 1},
    }
    proofs = {}
    for record in records:
        lights = tuple(record["one_symbol"])
        if tuple(record["keep"]) != keep or record["sites"] != [0, 1, 2] or lights in proofs:
            raise ValueError("invalid chain proof restriction")
        rows = base + [(((1 << i, -1),), -1 if j in lights else -2) for i, j in enumerate(keep)]
        if verify(rows, {}, record["terms"]) != 1 or record["proved"] != "1":
            raise ValueError("chain obstruction certificate did not verify")
        terms = [(i, w) for i, w in record["terms"] if i < len(base)]
        objective = {1 << idx[j]: weight for j, weight in objectives[lights].items()}
        if verify(base, objective, terms) != 12:
            raise ValueError("wrong inequality after removing the width caps")
        printed = []
        for index, weight in terms:
            coeffs, rhs = base[index]
            plus = ",".join(str(s) for s, v in sorted(coeffs) if s and v == 1) or "-"
            minus = ",".join(str(s) for s, v in sorted(coeffs) if s and v == -1) or "-"
            printed.append((weight, plus, minus, str(rhs)))
        proofs[lights] = printed
    left, right = (proofs[lights] for lights in objectives)
    table = [r"\begin{tabular}{@{}rrrr@{\qquad}rrrr@{}}", r"\toprule",
             r"\multicolumn{4}{c}{First endpoint} & \multicolumn{4}{c}{Last endpoint}\\",
             r"$w$ & $P$ & $N$ & $b$ & $w$ & $P$ & $N$ & $b$\\", r"\midrule"]
    for a, b in zip(left, right, strict=True):
        table.append(" & ".join((*a, *b)) + r"\\")
    return "\n".join((*table, r"\bottomrule", r"\end{tabular}", ""))


def check_witness(templates, mapping, endpoints, domains):
    inverse = {node: i for i, node in enumerate(mapping)}
    edge = tuple(sorted(inverse[node] for node in endpoints))
    kind, fixed, residual = templates[edge]
    good, bad = witness_constraints(kind, tuple(mapping[j] for j in fixed), tuple(mapping[j] for j in residual))
    if not (all(qualified(g, domains) for g in good) and not any(qualified(g, domains) for g in bad)):
        raise ValueError(f"witness does not transfer to {endpoints}")


@lru_cache
def pair_witnesses():
    motif = ((0, 1, 2), (0, 1, 3), (3, 4, 5))
    templates = find_edges(7, policy(7, motif))
    if any((j, 6) not in templates for j in range(6)):
        raise ValueError("missing an exterior cross edge on the pair motif")
    return templates


def motif_map(i, j):
    return (*pair(i), anchor(i), anchor(j), *pair(j))


def check_lower_motifs(model):
    """Check the copies of the pair policy used by the vertex-cover lower bound."""
    domains = set(map(mask, model.domains))
    exterior = sorted(set(range(model.n // 3)) - model.touched)
    templates = pair_witnesses()
    for i, j in model.arcs:
        six = motif_map(i, j)
        six_mask = mask(six)
        relevant = {d for d in domains if d & six_mask == d}
        expected = {mask(six[k] for k in group) for group in ((0, 1, 2), (0, 1, 3), (3, 4, 5))}
        if relevant != expected:
            raise ValueError(f"the arc {(i, j)} does not induce the pair policy")
        for site in exterior:
            for outsider in (*pair(site), anchor(site)):
                for participant in six:
                    check_witness(templates, (*six, outsider), (participant, outsider), domains)
    return len(model.arcs)


@lru_cache
def three_site_witnesses():
    model = Overlaps(9, chain(2))
    edges = find_edges(9, policy(9, model.domains))
    if set(edges) != set(combinations(range(9), 2)) - {pair(i) for i in range(3)}:
        raise ValueError("the three-site chain has an unexpected witness graph")
    return edges


def check_chain_witnesses(model):
    """Check all core edges used in the two-symbol lower bound."""
    k = len(model.arcs)
    if k < 2 or model.arcs != chain(k):
        raise ValueError("the witness argument requires a consistently directed chain")
    domains = tuple(map(mask, model.domains))
    core = 3 * (k + 1)
    seen = 0
    for x, y in combinations(range(core), 2):
        i, j = x // 3, y // 3
        if (x, y) == pair(i):
            continue
        if j - i <= 2:
            first = min(i, k - 2)
            check_witness(three_site_witnesses(), tuple(range(3 * first, 3 * first + 9)), (x, y), domains)
        else:
            check_witness(pair_witnesses(), (*motif_map(i, i + 1), y), (x, y), domains)
        seen += 1
    if seen != math.comb(core, 2) - (k + 1):
        raise ValueError("missed core witness")
    return seen


def cover_number(model):
    """Minimum vertex cover by rooted-tree dynamic programming."""
    neighbors = {i: [] for i in model.touched}
    for i, j in model.arcs:
        neighbors[i].append(j)
        neighbors[j].append(i)
    take, omit, visited = {}, {}, set()
    total = 0
    for root in sorted(neighbors):
        if root in visited:
            continue
        parent = {root: None}
        order = [root]
        for site in order:
            for child in neighbors[site]:
                if child == parent[site]:
                    continue
                if child in parent:
                    raise ValueError("vertex-cover calculation requires a forest")
                parent[child] = site
                order.append(child)
        for site in reversed(order):
            children = [i for i in neighbors[site] if parent[i] == site]
            take[site] = 1 + sum(min(take[i], omit[i]) for i in children)
            omit[site] = sum(take[i] for i in children)
        total += min(take[root], omit[root])
        visited.update(order)
    return total


def check_cover(model, family):
    domain_masks = tuple(map(mask, model.domains))
    touched = [3 * i + offset for i in sorted(model.touched) for offset in range(3)]
    for group in family:
        if any(group & d == d for d in domain_masks):
            raise ValueError("cover contains a domain")
    needed = 0
    for size in (3, 4):
        for group in map(mask, combinations(touched, size)):
            if all(group & d != d for d in domain_masks):
                if not any(group & block == group for block in family):
                    raise ValueError(f"cover omitted {members(group)}")
                needed += 1
    return needed


def record_case(name, model, methods, prime, seed, sample=None):
    found = {}
    for method in methods:
        if method in ("forest", "rooted"):
            rooted = method == "rooted"
            sharing = forest_layout(model, rooted=rooted, p=prime, seed=seed)
            expected = forest_cost(model, rooted=rooted)
            if rooted and expected > model.n + 17 * len(model.arcs):
                raise ValueError("the rooted forest exceeds the uniform storage guarantee")
        elif method == "two_slots":
            sharing = partition_conjunction(model, p=prime, seed=seed)
            expected = 2 * model.n
        elif method == "independent_cover":
            sharing, family = cover_layout(model, p=prime, seed=seed)
            expected = model.n + 3 * len(model.touched) + sum(
                len(members(group)) * (int(group.bit_count() >= 3) + int(group.bit_count() >= 4))
                for group in family
            )
            covered = check_cover(model, family)
        elif method == "single_outgoing":
            sharing = single_outgoing_layout(model, p=prime, seed=seed)
            destinations = dict(model.arcs)
            triangles = sum(destinations.get(destinations.get(j)) == i for i, j in model.arcs) // 3
            lines = model.lines
            branches = sum(len(lines[i]) - 1 for js in incident_lines(lines).values()
                           if len(js) >= 2 for i in js)
            expected = model.n + 4 * len(model.arcs) + branches + 15 * triangles
            if expected > model.n + 10 * len(model.arcs) + 15 * triangles:
                raise ValueError("the single-outgoing bound failed")
        else:
            raise ValueError(f"unknown method {method}")
        sizes = tuple(map(len, sharing.rows))
        if method != "two_slots" and any(count != 1 for i, count in enumerate(sizes) if i // 3 not in model.touched):
            raise ValueError("a localized layout assigned extra rows outside the affected sites")
        ranks = certify_layout(sharing, model.domains, sample=sample, seed=seed, check_fives=model.n <= 15)
        if ranks["symbols"] != expected:
            raise ValueError("matrix row counts disagree with the theorem")
        if method == "independent_cover":
            ranks.update({"independent_sets": len(family), "covered_sets": covered})
        found[method] = ranks
    record = {"case": name, "participants": model.n, "arcs": model.arcs, "field": str(prime),
              "seed": seed, "sample": sample, "touched_sites": len(model.touched), "layouts": found}
    if any(method in ("forest", "rooted") for method in methods):
        tau = cover_number(model)
        record.update({"pair_restrictions_checked": check_lower_motifs(model), "vertex_cover": tau})
        if model.n - 3 * len(model.touched) >= 4:
            record["exterior_one_lower_bound"] = model.n + 3 * len(model.touched) + tau
        if name.startswith("directed_chain"):
            record["core_witness_edges"] = check_chain_witnesses(model)
            record["two_slot_lower_bound"] = 2 * model.n - (2 if model.n == 3 * len(model.touched) else 3)
            if found["forest"]["max"] > 5 or found["forest"]["symbols"] != model.n + 10 * len(model.arcs) - 1:
                raise ValueError("chain storage guarantee failed")
    return record


def enumerate_short_orientations():
    tested = 0
    for base in (chain(3), ((0, 1), (0, 2), (0, 3))):
        for flips in product((False, True), repeat=len(base)):
            arcs = tuple((j, i) if reverse else (i, j) for (i, j), reverse in zip(base, flips, strict=True))
            model = Overlaps(12, arcs)
            for rooted in (False, True):
                sharing = forest_layout(model, rooted=rooted, p=RISTRETTO_ORDER, seed=308 + tested)
                cert = certify_layout(sharing, model.domains)
                if cert["symbols"] != forest_cost(model, rooted=rooted):
                    raise ValueError("wrong storage in short orientation test")
                if base == chain(3) and not rooted and (cert["symbols"] > 41 or cert["max"] > 5):
                    raise ValueError("arbitrary-orientation path bound failed")
                tested += 1
    return tested


def record_triple_example(name, n, added, seed):
    scheme, domains, family = triple_cover_layout(n, added, p=65537, seed=seed)
    domain_masks = tuple(map(mask, domains))
    sites = {j // 3 for d in added for j in d}
    if any(len(block) != 1 for i, block in enumerate(scheme.rows) if i // 3 not in sites):
        raise ValueError("triple compiler gave an exterior participant extra rows")
    tested = 0
    minimal_fives = 0
    for size in range(6):
        for nodes in combinations(range(n), size):
            group = mask(nodes)
            want = qualified(group, domain_masks)
            if scheme.leakage(group) != int(want):
                raise ValueError(f"triple compiler disagrees with the policy for {nodes}")
            tested += 1
            if size == 5 and not any(qualified(group ^ (1 << j), domain_masks) for j in nodes):
                minimal_fives += 1
    sizes = tuple(map(len, scheme.rows))
    return {"case": name, "participants": n, "added_domains": added, "field": 65537, "seed": seed,
            "tested_through_five": tested, "minimal_fives": minimal_fives, "covering_sets": len(family),
            "symbols": sum(sizes), "max": max(sizes)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("quick", "forests", "large", "cycles", "triples", "all"), default="quick")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--certificate-table", type=Path, help="write the verified Shannon certificate table")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    path = root / "results/certificates.json"
    proofs = [record for record in json.loads(path.read_text()) if record["measure"] == "contradiction"]
    if len(proofs) != 1 or check(proofs[0]) != 1:
        raise ValueError("the pair projection certificate did not verify")
    table = chain_proof_table(json.loads((root / "results/chain-endpoints.json").read_text()))
    table_path = root / "submission/chain_certificate_data.tex"
    if args.certificate_table:
        args.certificate_table.write_text(table)
    elif table_path.read_text() != table:
        raise ValueError("the printed chain certificate table differs from the exact rows")
    tasks = {
        "quick": [
            ("directed_chain_small", Overlaps(12, chain(3)), ("forest", "rooted", "two_slots"), 65537, 69, None),
            ("two_centers", Overlaps(21, ((0, 1), (0, 2), (2, 3), (2, 4))), ("forest", "rooted"), 65537, 73, None),
            ("three_cycle", Overlaps(12, (*chain(2), (2, 0))),
             ("two_slots", "single_outgoing", "independent_cover"), 65537, 95, None),
        ],
        "forests": [
            ("converging_centers", Overlaps(21, ((0, 1), (2, 1), (3, 1), (1, 4))),
             ("forest", "rooted"), RISTRETTO_ORDER, 95, None),
            ("separate_components", Overlaps(24, ((0, 1), (2, 1), (3, 4), (4, 5))),
             ("forest", "rooted"), RISTRETTO_ORDER, 121, None),
        ],
        "large": [
            ("directed_chain_large", Overlaps(54, chain(11)), ("forest", "two_slots"), RISTRETTO_ORDER, 128, 2400),
            ("directed_chain_large_exterior", Overlaps(90, chain(5)), ("forest", "two_slots"),
             RISTRETTO_ORDER, 209, 1200),
            ("two_high_fanout_centers", Overlaps(78, (*((0, j) for j in range(1, 12)),
                                                  *((1, j) for j in range(12, 23)))),
             ("forest", "rooted"), RISTRETTO_ORDER, 321, 1200),
        ],
        "cycles": [
            ("reciprocal", Overlaps(12, ((0, 1), (1, 0))), ("two_slots", "independent_cover"), 65537, 27, None),
            ("directed_four_cycle", Overlaps(18, (*chain(3), (3, 0))),
             ("two_slots", "single_outgoing"), RISTRETTO_ORDER, 78, None),
            ("cycle_with_branches", Overlaps(21, (*chain(2), (2, 0), (3, 1), (4, 3))),
             ("single_outgoing",), RISTRETTO_ORDER, 116, None),
            ("two_cycles_shared_center", Overlaps(21, ((0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0))),
             ("independent_cover",), 65537, 119, 1500),
        ],
    }
    cases = [job for suite in tasks.values() for job in suite] if args.suite == "all" else tasks.get(args.suite, ())
    records = [record_case(*job) for job in cases]
    output = {"cases": records}
    if args.suite in ("forests", "all"):
        output["short_orientation_layouts"] = enumerate_short_orientations()
    if args.suite in ("triples", "all"):
        boundary = record_triple_example("different_source_pairs", 9, ((0, 1, 3), (0, 2, 3), (1, 2, 3)), 85)
        if boundary["minimal_fives"] == 0:
            raise ValueError("the example must separate safety at sizes four and five")
        output["arbitrary_triple_cases"] = [
            boundary,
            record_triple_example("transversal_and_pair", 12, ((0, 3, 6), (1, 4, 8), (2, 3, 4)), 103),
        ]
    result = json.dumps(output, indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
