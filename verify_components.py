"""Check the matched forests and short-path constraints with exact arithmetic."""

import argparse
import json
from collections import Counter
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random

from access import mask, qualified
from connected import certify_layout
from constructions import local_pair, make_sharing, partition_rows, vector
from entropy import verify
from four_edge_interface import check_four_edge_interface
from four_edge_path import check_core as check_four_edge_core, four_edge_path_layout
from linear import RISTRETTO_ORDER, basis, dot, nullspace
from path_geometry_bounds import check_path_geometry
from projected_bounds import excluded_at_terminal, offset, path_width_profiles
from three_edge_path import three_edge_path_layout
from topology import Overlaps, path_mask_system
from two_edge_path import ROWS as TWO_EDGE_ROWS, two_edge_path_layout
from verify_topologies import check_witness


PRIME = 2**61 - 1


def compose_paths(lengths, exterior, seed):
    """Identify the dealer and keep the component mask spaces independent."""
    rng = Random(seed)
    components = []
    arcs = []
    site = 0
    for length in lengths:
        inner = tuple((i, i + 1) for i in range(length))
        core_size = 3 * (length + 1)
        model = Overlaps(core_size + 6, inner)
        if length == 1:
            local = local_pair(model.n, p=PRIME, seed=rng.randrange(PRIME))
            # That construction puts the destination anchor before its pair.
            blocks = (*local.rows[:3], local.rows[4], local.rows[5], local.rows[3])
        else:
            maker = {2: two_edge_path_layout, 3: three_edge_path_layout, 4: four_edge_path_layout}[length]
            local = maker(model, p=PRIME, seed=rng.randrange(PRIME))
            blocks = local.rows[:core_size]
        components.append((local.targets[0], blocks))
        arcs.extend((a + site, b + site) for a, b in inner)
        site += length + 1

    target = (1, 0, 0, 0)
    masks = sum(len(dealer) - 4 for dealer, _ in components)
    rows = []
    before = 0
    for dealer, blocks in components:
        pivot = next(j for j, value in enumerate(dealer[:4]) if value)
        scale = pow(dealer[pivot], -1, PRIME)
        complement = tuple(j for j in range(4) if j != pivot)
        images = (target, *(vector(rng, PRIME) for _ in complement))
        while len(basis(images, PRIME)) != 4:
            images = (target, *(vector(rng, PRIME) for _ in complement))
        coordinates = tuple(zip(*images, strict=True))
        after = masks - before - (len(dealer) - 4)
        for block in blocks:
            embedded = []
            for row in block:
                lead = row[pivot] * scale % PRIME
                coefficients = (lead, *(row[j] - lead * dealer[j] for j in complement))
                primary = tuple(dot(coefficients, column, PRIME) for column in coordinates)
                embedded.append((*primary, *(0,) * before, *row[4:], *(0,) * after))
            rows.append(tuple(embedded))
        before += len(dealer) - 4
    rows.extend(((*row, *(0,) * masks),) for row in partition_rows(exterior, rng, PRIME))
    return Overlaps(len(rows), tuple(arcs)), make_sharing(PRIME, (*target, *(0,) * masks), rows)


def policy_counts(model):
    """Enumerate the matching statistics independently of the rank audit."""
    domains = tuple(map(mask, model.domains))
    by_signer = [0] * model.n
    by_site = [0] * (model.n // 3)
    by_span = Counter()
    for group in combinations(range(model.n), 4):
        if qualified(mask(group), domains):
            continue
        sites = {i // 3 for i in group}
        by_span[len(sites)] += 1
        for i in group:
            by_signer[i] += 1
        for j in sites:
            by_site[j] += 1
    total = sum(by_span.values())
    outage = Counter(comb(model.n - 3, 4) - total + count for count in by_site)
    return {"forbidden_quartets": total, "site_span": dict(by_span),
            "signer_incidence": dict(Counter(by_signer)), "single_site_outage": dict(outage)}


def check_matched_forests(n):
    """Check every coalition through size four in both layouts."""
    statistics = []
    results = []
    for lengths, excess in (((1, 3), 27), ((2, 2), 28)):
        model, layout = compose_paths(lengths, n - 18, seed=201)
        rank = certify_layout(layout, model.domains, check_fives=n == 24)
        if rank["symbols"] != n + excess or rank["max"] != 3:
            raise ValueError("unexpected capacity in a matched forest")
        if any(len(block) != 1 for block in layout.rows[18:]):
            raise ValueError("exterior width is greater than one")
        statistics.append(policy_counts(model))
        results.append({"path_lengths": lengths, **rank})
    if statistics[0] != statistics[1]:
        raise ValueError("the forbidden-quartet distributions differ")
    return {"participants": n, "statistics": statistics[0], "layouts": results}


def check_star_witnesses():
    """Verify the representatives printed for the two-source star."""
    cases = (("02", "36", "2045"), ("35", "02", "3541"), ("03", "16", "0327"),
             ("05", "13", "0524"), ("23", "06", "2378"), ("25", "06", "2578"),
             ("36", "02", "3641"), ("38", "02", "3841"), ("58", "03", "4852"))
    domains = tuple(map(mask, Overlaps(9, ((1, 0), (2, 0))).domains))
    seen = set()
    for edge, fixed, residual in cases:
        endpoints = tuple(map(int, edge))
        kind = "path" if edge == "58" else "fork"
        template = {endpoints: (kind, tuple(map(int, fixed)), tuple(map(int, residual)))}
        for sites in ((0, 1, 2), (0, 2, 1)):
            for swaps in product((0, 1), repeat=3):
                mapping = tuple(3 * site + j for site, swap in zip(sites, swaps, strict=True)
                                for j in (swap, 1 - swap, 2))
                pair = tuple(sorted(mapping[i] for i in endpoints))
                check_witness(template, mapping, pair, domains)
                seen.add(pair)
    expected = set(combinations(range(9), 2)) - {(0, 1), (3, 4), (6, 7)}
    if seen != expected:
        raise ValueError("the two-source witnesses leave an unexpected pair")
    return len(seen)


def check_terminal_rank():
    """Check q(a_2 b_2 c_2) >= q(c_2) + 2 over a two-edge restriction."""
    domains = tuple(map(mask, Overlaps(9, ((0, 1), (1, 2))).domains))
    core = (1 << 9) - 1
    data = (("q", 256, 272, 384), ("q", 272, 336, 400), ("q", 384, 392, 448),
            ("r", 336, 344, 464), ("r", 392, 408, 456))
    rows = [(((472, 1), (small, -1)), 0) for small in (344, 408)]
    for kind, base, a, b in data:
        terms = ((a, 1), (b, 1), (a | b, -1), (base, -1))
        correction = sum(coef * offset(group, core, domains) for group, coef in terms)
        rows.append((terms, -correction if kind == "r" else 0))
    bound = verify(rows, {448: 1, 256: -1}, [(i, 1) for i in range(len(rows))])
    if bound != 2:
        raise ValueError("the terminal rank sum gives the wrong bound")
    return len(rows)


def check_two_edge_interface():
    """The published two-edge matrix has unequal ranks at its endpoints."""
    ranks = tuple(len(basis((row[4:] for block in rows for row in block), PRIME))
                  for rows in (TWO_EDGE_ROWS[:3], TWO_EDGE_ROWS[-3:]))
    if ranks != (3, 4):
        raise ValueError("the two-edge interface ranks changed")
    return ranks


def check_affine_mask_compression():
    """Check the endpoint coefficient lines in the two repair patterns."""
    _, evaluations, relations = path_mask_system(4)
    lines = []
    for group in ((0, 2, 5), (0, 1, 3, 4)):
        observed = tuple(row for i in group for _, _, _, row in evaluations[i])
        stacked = (*observed, *relations)
        dependencies = nullspace(zip(*stacked, strict=True), len(stacked), PRIME)
        # Participant a_0 owns the first two auxiliary rows in both groups.
        (direction,) = basis((row[:2] for row in dependencies), PRIME)
        lines.append(direction)
    if lines != [(1, 2), (0, 1)]:
        raise ValueError("the affine-mask coefficient lines changed")
    return lines


def check_four_edge_profiles():
    """Filter the nine-extra budget by restrictions to smaller paths."""
    small = check_path_geometry()["remaining_eight_extra_allocations"]
    local_windows = {profile for profile in path_width_profiles(8)
                     if sum(map(sum, profile)) == 8 and not excluded_at_terminal(profile)}
    choices = tuple(product(range(3), range(2)))
    local_count = 0
    remaining = []
    for profile in product(choices, repeat=5):
        p, x = zip(*profile, strict=True)
        costs = tuple(a + b for a, b in profile)
        if sum(costs) != 9:
            continue
        if any(not (x[i] or p[i] == 2 or p[i + 1] == 2) for i in range(4)):
            continue
        if any(not (x[i] or x[i + 1] or p[i] == 2) for i in range(3)):
            continue
        if any(p[j - 1] + p[j] < 2 or (not x[j] and p[j - 1:j + 1] != (2, 2))
               or (min(p[j - 1:j + 1]) == 0 and not (x[j - 1] and x[j + 1]))
               for j in (1, 2, 3)):
            continue
        if any(p[j] + p[j + 1] == 0 or (not x[j + 1] and (p[j], x[j]) != (2, 1))
               or sum(costs[j - 1:j + 2]) < 5 for j in (1, 2, 3)):
            continue
        windows = tuple(profile[start:start + 4] for start in (0, 1))
        weights = tuple(sum(map(sum, window)) for window in windows)
        if any(weight < 8 or (weight == 8 and window not in local_windows)
               for weight, window in zip(weights, windows, strict=True)):
            continue
        local_count += 1
        if all(weight > 8 or window in small for weight, window in zip(weights, windows, strict=True)):
            remaining.append(profile)
    expected = [((0, 1), (2, 1), (0, 1), (2, 1), (0, 1))]
    if local_count != 8 or remaining != expected:
        raise ValueError("unexpected profiles at the four-edge lower bound")
    return {"local_profiles": local_count, "remaining_profiles": remaining}


def check_four_edge_extension():
    """Check the path with two exterior sites and match the star's site-span counts."""
    n = 21
    path = Overlaps(n, tuple((i, i + 1) for i in range(4)))
    star = Overlaps(n, tuple((i, 0) for i in range(1, 5)))
    layout = four_edge_path_layout(path)
    report = certify_layout(layout, path.domains, check_fives=True)
    if report["symbols"] != n + 24 or report["max"] != 3 or any(len(b) != 1 for b in layout.rows[15:]):
        raise ValueError("the four-edge embedding has incorrect capacity")
    path_stats, star_stats = policy_counts(path), policy_counts(star)
    if path_stats["site_span"] != star_stats["site_span"]:
        raise ValueError("the four-edge policies differ in forbidden counts by site span")
    return {"participants": n, "prime": str(RISTRETTO_ORDER),
            "forbidden_quartets_by_site_span": path_stats["site_span"], **report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {"audit_prime": str(PRIME), "star_witness_edges": check_star_witnesses(),
              "terminal_rank_terms": check_terminal_rank(),
              "two_edge_interface_ranks": check_two_edge_interface(),
              "four_edge_path": {**check_four_edge_profiles(),
                                 **check_four_edge_interface(),
                                 "core": check_four_edge_core(),
                                 "exterior_embedding": check_four_edge_extension(),
                                 "affine_mask_coefficient_lines": check_affine_mask_compression()},
              "matched_forests": [check_matched_forests(n) for n in (24, 33)]}
    encoded = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
