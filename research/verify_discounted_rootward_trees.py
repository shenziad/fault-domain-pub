"""Check a cap-three leaf construction and the degree-matched tree gap."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
from random import Random

from connected import certify_layout
from connected_separation import BLOCK_SITES, matched_trees, star_block_arcs
from linear import Sharing
from topology import Overlaps
from verify_degree_matched_trees import statistics
from verify_oriented_forest_constructions import Coordinates, check_views, combination


def rooted_tree(arcs):
    parents = dict(arcs)
    sites = {site for arc in arcs for site in arc}
    roots = sites - parents.keys()
    if len(parents) != len(arcs) or len(roots) != 1:
        raise ValueError("an inward tree has one root and one parent per other site")
    root, = roots
    children = defaultdict(list)
    for site, parent in arcs:
        children[parent].append(site)
    queue = [root]
    for site in queue:
        queue.extend(children[site])
    if set(queue) != sites:
        raise ValueError("the inward arcs are disconnected")
    return sites, parents, root, children


def add(*forms):
    return combination((1, form) for form in forms)


def evaluate(intercept, slope, label):
    return combination(((1, intercept), (label, slope)))


def formal_layout(site_count, arcs, special):
    """Build the primary and mask rows over the integers before projection."""
    sites, parents, root, children = rooted_tree(arcs)
    if not special <= sites - {root} or any(children[i] for i in special):
        raise ValueError("only leaves can use the discounted rows")
    light_child = {parents[i]: i for i in special}
    if len(light_child) != len(special):
        raise ValueError("select at most one leaf per parent")

    ambient = Coordinates()
    target = ambient.unit()
    anchor = [ambient.unit() for _ in range(site_count)]
    extra = {i: ambient.unit() for i in sorted(set(range(site_count)) - parents.keys())}
    offsets = {i: ambient.unit() for i in sorted(sites)}
    ordinary = sorted(sites - special)
    child_offsets = {}
    for j in ordinary:
        siblings = [i for i in sorted(children[j]) if i not in special]
        for label, i in enumerate(siblings, 1):
            if j in light_child:
                child_offsets[i] = evaluate(offsets[j], anchor[light_child[j]], label)
            else:
                child_offsets[i] = ambient.unit()
    primary_dimension = ambient.width
    rows = []
    for i in range(site_count):
        second = anchor[parents[i]] if i in parents else extra[i]
        rows.extend([[evaluate(anchor[i], second, label)] for label in (1, 2)])
        rows.append([anchor[i]])

    common, root_slope = ambient.unit(), ambient.unit()
    r = {i: ambient.unit() for i in ordinary}
    s = {i: ambient.unit() for i in ordinary}
    center = {i: add(common, r[i], s[i]) for i in ordinary}
    for i in ordinary:
        rows[3*i+2].extend((r[i], s[i]))
    for u, signer in enumerate(range(3*root, 3*root+2), 2):
        rows[signer].append(evaluate(add(center[root], offsets[root]), root_slope, u))
    for i, j in arcs:
        if i in special:
            slope = ambient.unit()
            first = add(center[j], offsets[i])
            for u, signer in enumerate(range(3*i, 3*i+3), 1):
                rows[signer].append(evaluate(first, slope, u))
            rows[3*i+2].append(add(center[j], offsets[j], r[j]))
        else:
            first = add(center[i], offsets[i])
            second = add(center[j], child_offsets[i])
            for u, signer in enumerate(range(3*i, 3*i+2), 2):
                rows[signer].extend((evaluate(first, r[j], u), evaluate(second, r[i], u)))

    def dense(form):
        return tuple(form.get(i, 0) for i in range(ambient.width))

    return tuple(tuple(map(dense, block)) for block in rows), primary_dimension, dense(target)


def audit_layout(arcs, special, *, exterior=0):
    site_count = len(arcs) + 1 + exterior
    rows, primary_dimension, target = formal_layout(site_count, arcs, special)
    domains = [{3*i, 3*i+1, 3*i+2} for i in range(site_count)]
    domains.extend({3*i, 3*i+1, 3*j+2} for i, j in arcs)
    _, _, root, _ = rooted_tree(arcs)
    for site in range(site_count):
        wanted = (2, 2, 3) if site == root or site in special else (
            (1, 1, 1) if site >= site_count - exterior else (3, 3, 3)
        )
        if tuple(map(len, rows[3*site:3*site+3])) != wanted:
            raise ValueError(f"wrong widths at site {site}")
    stored = sum(map(len, rows))
    if stored != len(rows) + 6*(len(arcs)+1) - 2 - 2*len(special):
        raise ValueError("storage and the discount count disagree")
    return {"arcs": arcs, "selected_leaves": sorted(special), "exterior_sites": exterior,
            "stored": stored, **check_views(rows, primary_dimension, target, domains)}


def build_two_trees(copies):
    if copies < 1:
        raise ValueError("at least one block is required")
    base, _, _ = matched_trees(copies)
    original_sites = BLOCK_SITES * copies
    extra = 11 * copies
    base_sites, _, _, base_children = rooted_tree(base.arcs)
    leaf = min(i for i in base_sites if not base_children[i])
    path = tuple(range(original_sites, original_sites + extra))
    expensive = (*base.arcs, *zip(path, (leaf, *path[:-1]), strict=True))
    sites, _, root, children = rooted_tree(expensive)
    hubs = [root, *(i for i in sorted(sites - {root}) if len(children[i]) >= 2)]
    cheap = [(i, i-1) for i in range(1, len(hubs))]
    next_site = len(hubs)
    selected = set()
    for index, parent in enumerate(hubs):
        cheap.append((next_site, index))
        selected.add(next_site)
        next_site += 1
        number_of_two_edge_arms = len(children[parent]) - 1 - int(index+1 < len(hubs))
        for _ in range(number_of_two_edge_arms):
            cheap.extend(((next_site, index), (next_site+1, next_site)))
            selected.add(next_site+1)
            next_site += 2
    if next_site != len(sites) or len(selected) != 28*copies:
        raise ValueError("the comparator does not have the prescribed sites")
    return expensive, tuple(cheap), frozenset(selected), path


def audit_family(copies):
    expensive, cheap, selected, path = build_two_trees(copies)
    r = 56*copies
    n = 3*r + 6
    _, _, _, low_children = rooted_tree(cheap)
    path_sites = frozenset(path)
    induced_path = {(i, j) for i, j in expensive if i in path_sites and j in path_sites}
    if induced_path != set(zip(path[1:], path)):
        raise ValueError("the additional sites do not form an induced directed path")
    originals = frozenset(star_block_arcs())
    for begin in range(0, BLOCK_SITES*copies, BLOCK_SITES):
        if {(i-begin, j-begin) for i, j in expensive
            if begin <= i < begin+BLOCK_SITES and begin <= j < begin+BLOCK_SITES} != originals:
            raise ValueError("growing the path changed an induced lower-bound block")
    if any(sum(leaf in selected for leaf in low_children[i]) != 1
           for i in range(r) if low_children[i]):
        raise ValueError("every nonleaf of the comparator should have one selected leaf")
    expensive_stats = statistics(n, expensive)
    cheap_stats = statistics(n, cheap)
    if expensive_stats != cheap_stats:
        raise ValueError("the two connected policies differ on a matching invariant")
    degrees, spans, _, _ = expensive_stats
    if spans != {2: n*(n-3)//3 + 2*(r-1), 3: (r-1)*(n-6)}:
        raise ValueError("the forbidden-quartet span totals differ from the formula")
    path_lower = 2*len(path) - len(path) % 2
    lower = n + 3*r + 91*copies + path_lower
    upper = n + 6*r - 2 - 2*len(selected)
    if lower - upper != copies+2-copies%2:
        raise ValueError("the algebraic separation does not match the counted sites")
    return {"copies": copies, "sites": r, "participants": n, "added_domains": r-1,
            "degree_pair_counts": [[*d, count] for d, count in sorted(degrees.items())],
            "forbidden_quartets_by_site_span": spans,
            "per_signer_and_site_removal_distributions_agree": True,
            "lower_by_disjoint_blocks": 91*copies, "lower_on_added_path": path_lower,
            "discounted_leaves": len(selected), "cost_lower": lower, "cost_upper": upper,
            "gap_lower": lower-upper}


def audit_projected_comparator():
    _, arcs, selected, _ = build_two_trees(1)
    sites = len(arcs) + 1
    model = Overlaps(3*sites + 6, arcs)
    rows, primary_dimension, target = formal_layout(sites+2, arcs, selected)
    prime = 2**61 - 1
    seed = 23543
    sample = 512
    rng = Random(seed)
    columns = [tuple(rng.randrange(prime) for _ in range(primary_dimension)) for _ in range(4)]

    def image(row):
        head = tuple(sum(a*b for a,b in zip(row[:primary_dimension], column, strict=True)) % prime
                     for column in columns)
        return (*head, *row[primary_dimension:])

    sharing = Sharing(prime, (image(target),), tuple(tuple(map(image, block)) for block in rows))
    result = certify_layout(sharing, model.domains, sample=sample, seed=seed)
    added = len(arcs)
    forbidden_quartets = model.n*(model.n-3)//3 + added*(model.n-4)
    expected_cost = model.n + 6*sites - 2 - 2*len(selected)
    if result["symbols"] != expected_cost or result["max"] != 3 or result["authorized_checked"] != sample:
        raise ValueError("the projected instance does not match the proved comparator or sample size")
    return {"participants": model.n, "prime": str(prime), "seed": seed,
            "random_groups_per_large_size": sample, "all_forbidden_quartets": forbidden_quartets,
            **result}


def report():
    return {"formal_layouts": {
        "root_with_ordinary_siblings": audit_layout(((1,0),(2,0),(3,0),(4,0)), {1}, exterior=2),
        "selected_leaves_at_both_ends_of_an_edge": audit_layout(
            ((1,0),(2,0),(3,1),(4,1),(5,4),(6,4)), {2,3,5}),
        "all_leaves_selected_on_a_hub_chain": audit_layout(
            ((1,0),(2,0),(3,0),(4,1),(5,1),(6,3),(7,5)), {2,4,6,7}),
    }, "matched_families": [audit_family(t) for t in (1, 2, 3)],
        "four_dimensional_comparator": audit_projected_comparator()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.dumps(report(), indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")
