"""Verify the matched three-symbol capacity theorem with exact ranks."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path

from access import mask, qualified
from certificates import check, rank_inequality, row_system
from connected import certify_layout
from linear import RISTRETTO_ORDER, basis
from path_geometry_bounds import check_path_geometry
from projected_bounds import STAR, offset
from three_edge_path import check_core as check_three_edge_core
from three_edge_path import three_edge_path_layout
from topology import Overlaps, anchor, converging_star_layout, directed_path_three_layout, pair, path_mask_system
from two_edge_path import check_core as check_two_edge_core
from two_edge_path import check_lower_bound as check_two_edge_lower
from two_edge_path import two_edge_path_layout
from verify_topologies import check_lower_motifs


def check_mask_patterns():
    """Audit representative support intervals after cutting at two empty cells."""
    prime = 65537
    by_span = []
    for k in range(9):
        _, tagged, relations = path_mask_system(k)
        if len(basis(relations, prime)) != k:
            raise ValueError(f"the {k} path relations must be independent")
        domains = [mask((*pair(i), anchor(i))) for i in range(k + 1)]
        domains.extend(mask((*pair(i), anchor(i + 1))) for i in range(k))
        collinear = [mask((member, anchor(i), anchor(i + 1))) for i in range(k) for member in pair(i)]
        tested = 0
        allowed_intersections = 0
        for size in (1, 2, 3, 4):
            for coalition in combinations(range(3 * (k + 1)), size):
                sites = tuple(member // 3 for member in coalition)
                if sites[0] != 0 or sites[-1] != k or any(b - a > 4 for a, b in zip(sites, sites[1:])):
                    continue
                group = mask(coalition)
                if size == 4 and not any(group & d == d for d in domains):
                    continue
                wanted = int(any(group & t == t for t in collinear))
                observations = [evaluation for member in coalition for evaluation in tagged[member]]
                counts = Counter((i + int(side == "right"), side) for i, side, _, _ in observations)
                cells = {j for j, _ in counts}
                dimension = sum(min(3, min(2, counts[j, "left"]) + min(2, counts[j, "right"])) for j in cells)
                rows = [row for _, _, _, row in observations]
                if len(basis(rows, prime)) != dimension:
                    raise ValueError(f"wrong observation rank for {k}, {coalition}")
                gained = dimension + k - len(basis((*rows, *relations), prime))
                if gained != wanted:
                    raise ValueError(f"unexpected mask intersection for {k}, {coalition}: {gained}")
                tested += 1
                allowed_intersections += wanted
        by_span.append({"span": k, "checked": tested, "one_dimension": allowed_intersections})
    if sum(x["checked"] for x in by_span) != 597:
        raise ValueError("the mask pattern audit is incomplete")
    return {"audit_prime": prime, "representatives": by_span}


def check_matched_instance(n, k, *, sample=None, p=RISTRETTO_ORDER, seed=71):
    """Check the peak, outside widths, policy counts, and exact matrix ranks."""
    expected_bad = (n // 3 + k) * (n - 3) - k
    affected = 3 * (k + 1)
    layouts = {}
    path_layout = {2: two_edge_path_layout, 3: three_edge_path_layout}.get(k, directed_path_three_layout)
    path_total = n + {2: 14, 3: 20}.get(k, 6 * k + 4)
    cases = (
        ("path", tuple((i, i + 1) for i in range(k)), path_layout, path_total),
        ("converging_star", tuple((i, 0) for i in range(1, k + 1)), converging_star_layout, n + 6 * k + 2),
    )
    for label, arcs, construct, symbols in cases:
        model = Overlaps(n, arcs)
        if n - affected < 6 or check_lower_motifs(model) != k:
            raise ValueError("the capacity lower bound requires the pair motif and two untouched sites")
        domains = tuple(map(mask, model.domains))
        bad = {domain | (1 << j) for domain in domains for j in range(n) if not domain & (1 << j)}
        if len(bad) != expected_bad:
            raise ValueError("matched topology counts differ")
        if n <= 48:
            counted = sum(not qualified(mask(group), domains) for group in combinations(range(n), 4))
            if counted != expected_bad:
                raise ValueError("quartet enumeration disagrees with the domain count")
        matrix = construct(model, p=p, seed=seed)
        widths = tuple(map(len, matrix.rows))
        if any(width != 1 for width in widths[affected:]):
            raise ValueError("an exterior participant received extra symbols")
        observed = certify_layout(matrix, model.domains, sample=sample, seed=seed, check_fives=n <= 18)
        if observed["max"] != 3 or observed["symbols"] != symbols:
            raise ValueError(f"unexpected width or total for {label}")
        layouts[label] = observed
    return {"participants": n, "added_domains": k, "exterior": n - affected,
            "field": str(p), "seed": seed, "sample_per_size": sample,
            "forbidden_quartets": expected_bad, "authorized_quartets": comb(n, 4) - expected_bad,
            "layouts": layouts}


def check_star_plane_motif():
    """Check the access and projection data for the two-plane arguments."""
    names = {name: i for i, name in enumerate("dabcABC")}

    def group(label):
        return mask(names[name] for name in label)

    core = group("dabcABC")
    protected = ("dcC", "dabC", "abcC", "cABC")
    for label in (*protected, "dbc", "dBC", "daA", "daB", "dAb", "dabA", "daAB"):
        if offset(group(label), core, STAR) != 3 or qualified(group(label), STAR):
            raise ValueError(f"unexpected forbidden rank for {label}")
    for label in ("abBC", "bcBC", "abAB"):
        if offset(group(label), core, STAR) != 4 or not qualified(group(label), STAR):
            raise ValueError(f"unexpected authorized rank for {label}")
    for label in ("da", "dA", "dc", "dC", "abc", "abd", "ABC", "ABd"):
        if offset(group(label), core, STAR) != 2:
            raise ValueError(f"unexpected two-dimensional intersection for {label}")
    differences = (("dbc", 0, "b"), ("dBC", 0, "B"), ("dBC", 1, "B"),
                   ("abBC", 1, "B"), ("abBC", 2, "B"), ("bcBC", 2, "B"),
                   ("bcBC", 0, "bB"), ("bcBC", 3, "b"))
    for label, index, remainder in differences:
        if group(label) & ~group(protected[index]) != group(remainder):
            raise ValueError(f"unexpected reconstruction support for {label}")


def check_projection_statuses():
    """Recheck the local access conditions in the lower-bound proof."""
    domains = tuple(map(mask, ((0, 1, 2), (0, 1, 3), (3, 4, 5))))
    for size in (1, 2, 3):
        for core in combinations(range(6), size):
            for exterior in combinations((6, 7, 8), 4 - size):
                expected = mask(core) not in domains
                if qualified(mask((*core, *exterior)), domains) != expected:
                    raise ValueError("an exterior completion in the projection proof has the wrong status")
    all_proofs = json.loads((Path(__file__).parent / "results/certificates.json").read_text())
    matching = [record for record in all_proofs if record["case"] == "exterior_projection"
                and record["measure"] == "contradiction"]
    if len(matching) != 1 or check(matching[0]) != 1:
        raise ValueError("the pair projection certificate did not verify")
    record = matching[0]
    rows, _, width, allowed = row_system(record["case"], record["n"], record["measure"])
    rows.extend(rank_inequality(family, arguments, width + 1, allowed)
                for family, *arguments in record["additional_inequalities"])
    caps = {((member, -1),): member for member in (1, 4, 16)}
    removed = Counter()
    coefficients = Counter()
    rhs = Fraction(0)
    for index, raw_weight in record["terms"]:
        terms, bound = rows[index]
        weight = Fraction(raw_weight)
        if terms in caps and bound == -2:
            removed[caps[terms]] += weight
            continue
        for group, sign in terms:
            if group:
                coefficients[group] += weight * sign
        rhs += weight * bound
    expected = Counter({1: 1, 4: 1, 16: 1})
    if removed != expected or coefficients != expected or rhs != 7:
        raise ValueError("the projection rows do not prove rank(a) + rank(c) + rank(u) >= 7")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="exhaustively verify the 48-node instance")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    patterns = check_mask_patterns()
    check_projection_statuses()
    check_star_plane_motif()
    two_edge = {**check_two_edge_core(), "lower_certificate_rows": check_two_edge_lower()}
    three_edge = check_three_edge_core()
    path_geometry = check_path_geometry()
    cases = [
        check_matched_instance(12, 1, p=65537, seed=71),
        check_matched_instance(15, 2, seed=73),
        check_matched_instance(18, 3, seed=117),
        check_matched_instance(48, 3, sample=None if args.full else 2200, seed=301),
        check_matched_instance(72, 15, sample=1300, seed=831),
    ]
    report = {"mask_patterns": patterns, "two_edge_path": two_edge,
              "three_edge_path": three_edge, "three_edge_path_geometry": path_geometry,
              "matched_instances": cases}
    result = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
