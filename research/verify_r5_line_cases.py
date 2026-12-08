"""Reconstruct line-based width certificates from the archived rank sums."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

from verify_r5_foundations import ROOT
from verify_homogeneous_sums import rank_terms


def mask(indices):
    return sum(1 << i for i in indices)


def triples(sites, arcs):
    originals = [tuple(range(3*i, 3*i+3)) for i in range(sites)]
    added = [(3*i, 3*i+1, 3*j+2) for i, j in arcs]
    return tuple(mask(group) for group in (*originals, *added))


PATH_DOMAINS = triples(3, ((0, 1), (1, 2)))
STAR_DOMAINS = tuple(mask(group) for group in ((0, 1, 2), (1, 2, 3), (0, 4, 5), (4, 5, 6)))
DESTINATION_DOMAINS = triples(3, ((1, 0), (2, 0)))


def primary_dimension(group, domains):
    size = group.bit_count()
    if size >= 5:
        return 4
    return size - any(group & d == d for d in domains)


def width_profiles(total):
    """Apply the arc, shared-anchor and terminal necessary conditions."""
    options = tuple(product(range(3), range(2)))
    profiles = []
    for profile in product(options, repeat=4):
        if sum(p+x for p, x in profile) != total:
            continue
        p, x = zip(*profile, strict=True)
        if any(x[i] == 0 and max(p[i], p[i+1]) < 2 for i in range(3)):
            continue
        if any(p[i] < 2 and x[i]+x[i+1] == 0 for i in range(2)):
            continue
        if any(
            p[i-1]+p[i] < 2
            or (x[i] == 0 and p[i-1]+p[i] < 4)
            or (min(p[i-1],p[i]) == 0 and x[i-1]*x[i+1] == 0)
            or (x[i+1] == 0 and max(p[i-1],p[i]) < 2)
            for i in (1, 2)
        ):
            continue
        if p[2]+p[3] == 0 or (x[3] == 0 and (p[2], x[2]) != (2, 1)):
            continue
        profiles.append(profile)
    return profiles


def projected_widths(profile):
    return tuple(w for p, x in profile for w in (1+(p>0), 1+(p==2), 1+x))


def add_weighted(total, terms, weight):
    coefficients, constant = terms
    for key, value in coefficients:
        total[key] += weight*value
    return weight*constant


def contradiction(rows, evaluate):
    total = defaultdict(Fraction)
    constant = Fraction(0)
    kinds = Counter()
    for description, weight in rows:
        factor = Fraction(weight)
        if factor <= 0:
            raise ValueError("weight is not positive")
        constant += add_weighted(total, evaluate(description), factor)
        kinds[description[0]] += 1
    if any(total.values()) or constant >= 0:
        raise ValueError(f"rank sum leaves {constant} and {[(k,v) for k,v in total.items() if v]}")
    return {"terms": len(rows), "constant": str(constant), "positive_weight_counts": dict(kinds)}


def line_cert(rows, domains, hub, branches, caps, singleton_increments):
    count = 1 << len(caps)
    known_pairs = tuple(mask(pair) for b in branches for pair in combinations(b, 2))

    def line_increment(group):
        if not group:
            return (), 1
        if (group >> hub & 1 or primary_dimension(group, domains) == 4
                or any(group & pair == pair for pair in known_pairs)):
            return (), 0
        if group.bit_count() == 1 and group.bit_length()-1 in singleton_increments:
            return (), singleton_increments[group.bit_length()-1]
        return ((("t", group), 1),), 0

    def rank(group):
        s = group % count
        projected = ((("q", s), 1),) if s else ()
        if group & count:
            return projected, 4
        d = primary_dimension(s, domains)
        if group & (2*count):
            terms, value = line_increment(s)
            return (*projected, *terms), d+value
        return projected, d

    def evaluate(row):
        kind, *indices = row
        if kind == "dimension":
            member, sign = indices
            if sign != -1 or caps[member] is None:
                raise ValueError("share-width cap is missing")
            return ((("q", 1 << member), -1),), caps[member]
        if kind == "increment":
            group, sign = indices
            if sign not in (-1, 1) or not 0 < group < count:
                raise ValueError("unexpected increment reference")
            terms, value = line_increment(group)
            return tuple((tag, sign*a) for tag, a in terms), sign*value + int(sign < 0)
        total = Counter()
        constant = sum(add_weighted(total, rank(s), a) for s, a in rank_terms(row, 4*count))
        return tuple(total.items()), constant

    return contradiction(rows, evaluate)


STAR_BRANCHES = ((1, 2, 3), (4, 5, 6))
PATH_BRANCHES = ((0, 1, 2), (3, 4, 8))
DESTINATION_BRANCHES = ((0, 1), (3, 4, 5), (6, 7, 8))
TERMINAL_BRANCHES = ((1, 2, 3), (4, 5))


def window_cases(candidates):
    windows = {i: int(i == 1) for i in (1, 3, 4, 5, 6, 9, 10, 11, 12, 13)}
    specs = {}
    for index, start in windows.items():
        caps = projected_widths(candidates[index][start:start+3])
        distinct = {i: 1 for i in (0, 1, 3, 4) if caps[i] == 1}
        if caps[5] == 1:
            distinct.update({2: 1, 8: 1})
        specs[str(index)] = start, caps, distinct
    return specs


def verify_line_families(data):
    def load(file):
        return json.loads((data / f"{file}.json").read_text())

    family = {}

    anchor_case_caps = {
        "light-branch": ((None,1,1,1,None,None,2), {}),
        "light-signer-at-hub": ((None,1,None,None,None,None,None), {1:0}),
        "two-low-pairs-outer-equal": ((None,1,1,2,None,1,2), {1:1,2:1,3:0}),
        "two-low-pairs-outer-distinct": ((None,1,1,2,None,1,2), {1:1,2:1,3:1}),
        "light-hub-outer-equal": ((1,None,None,None,None,None,None), {3:0}),
        "light-hub-low-signer": ((1,None,None,None,None,1,None), {3:1,6:1}),
    }
    for left, right in ((0,0),(0,1),(1,1)):
        anchor_case_caps[f"{left}-{right}"] = ((None,1,1,2,1,1,2), {3:left,6:right})
    for left, right in product((0,1), repeat=2):
        anchor_case_caps[f"light-pair-low-outer-{left}-{right}"] = (
            (None,1,1,None,None,None,1), {3:left,6:right},
        )
    family["anchor_line_bounds"] = (STAR_DOMAINS, 0, STAR_BRANCHES, anchor_case_caps)

    endpoints = {
        "light_terminal_pairs": ((None,None,None,1,1,None,1,1,None), {3:1,4:1}),
        "light_terminal_anchor_and_pair_member": ((None,None,2,None,1,None,None,None,1), {4:1}),
        "two_light_final_anchors": ((None,None,None,None,None,1,None,None,1), {2:1,8:1}),
    }
    family["path_endpoint_line_bounds"] = (PATH_DOMAINS, 5, PATH_BRANCHES, endpoints)

    destination = {}
    for prefix, placements, distinct in (
        ("one_extra_on_each_pair", ((0,0),(0,1)), {4:1,7:1}),
        ("different_outer_widths", tuple(product((0,1), repeat=2)), {4:1}),
        ("two_light_outer_anchors", tuple(product((0,1), repeat=2)), {}),
    ):
        source_widths = (2,1,2) if distinct else (2,2,1)
        other_widths = (2,1,2) if 7 in distinct else (2,2,1)
        for left, right in placements:
            destination[f"{prefix}-{left}-{right}"] = (
                (1,1,2, *source_widths, *other_widths), {**distinct,5:left,8:right},
            )
    family["star_target_line_bounds"] = (
        DESTINATION_DOMAINS, 2, DESTINATION_BRANCHES, destination,
    )

    seven = width_profiles(7)
    eight = width_profiles(8)
    if any(width_profiles(n) for n in range(7)) or len(seven) != 14 or len(eight) != 33:
        raise ValueError("unexpected local width list")
    specs = window_cases(seven)
    family["path_seven_extra_bounds"] = (PATH_DOMAINS, 5, PATH_BRANCHES,
                                          {key: (caps, distinct)
                                           for key, (_, caps, distinct) in specs.items()})

    reports = {}
    for file, (domains, hub, branches, cases) in family.items():
        records = load(file)
        if records.keys() != cases.keys():
            raise ValueError(f"certificate cases and geometry disagree for {file}")
        for name, raw in records.items():
            try:
                reports[f"{file}/{name}"] = line_cert(raw, domains, hub, branches, *cases[name])
            except ValueError as error:
                raise ValueError(f"{file}/{name}: {error}") from error

    raw = load("path_geometry_bounds")["eight_extra_terminal"]["light_terminal_signer"]
    reports["path_geometry_bounds/light_terminal_signer"] = line_cert(
        raw, (14,7,49), 0, TERMINAL_BRANCHES, (None,None,None,None,None,1), {5:0},
    )

    old = load("path_seven_extra_bounds")
    compatible = {}
    for index, profile in enumerate(eight):
        for key, (start, caps, distinct) in specs.items():
            widths = projected_widths(profile[start:start+3])
            if any(widths[5 if member in (2,8) else member] != 1 for member in distinct):
                continue
            if any(widths[row[1]] > caps[row[1]] for row, _ in old[key] if row[0] == "dimension"):
                continue
            new_caps = tuple(None if c is None else w for c, w in zip(caps, widths, strict=True))
            result = line_cert(old[key], PATH_DOMAINS, 5, PATH_BRANCHES, new_caps, distinct)
            compatible[index] = {"certificate": key, "window_start": start, **result}
            break
    return {
        "line_certificate_cases": reports,
        "seven_extra_profiles": seven,
        "eight_extra_profiles": eight,
        "eight_extra_exclusions_by_restriction": compatible,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    text = json.dumps(verify_line_families(options.root/"results"), indent=2) + "\n"
    if options.output:
        options.output.write_text(text)
    else:
        print(text, end="")
