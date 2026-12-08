"""Verify local rank inequalities for the directed path and converging star."""

import argparse
import json
from fractions import Fraction
from itertools import product, zip_longest
from pathlib import Path

from access import mask, qualified
from certificates import rank_inequality
from entropy import verify


PATH = tuple(map(mask, ((0, 1, 2), (3, 4, 5), (6, 7, 8), (0, 1, 5), (3, 4, 8))))
STAR = tuple(map(mask, ((1, 2, 3), (0, 1, 2), (4, 5, 6), (0, 4, 5))))
STAR_WITH_DESTINATION = tuple(map(mask, ((0, 1, 2), (3, 4, 5), (6, 7, 8), (3, 4, 2), (6, 7, 2))))
CLAIMS = {
    "consecutive_path_anchors": (9, PATH, {2: 1, 4: 1, 32: 1}, 4),
    "internal_path_anchor": (9, PATH, {16: 1, 32: 2}, 4),
    "converging_star_hub": (7, STAR, {1: 4, 16: 1, 32: 2}, 8),
    "light_destination_anchor": (9, STAR_WITH_DESTINATION, {2: 1, 4: 1, 32: 1}, 4),
}
DATA = Path(__file__).parent / "results/projected_bounds.json"
ANCHOR_DATA = DATA.with_name("anchor_line_bounds.json")
ENDPOINT_DATA = DATA.with_name("path_endpoint_line_bounds.json")
STAR_TARGET_DATA = DATA.with_name("star_target_line_bounds.json")
PATH_SEVEN_DATA = DATA.with_name("path_seven_extra_bounds.json")
ANCHOR_CASES = ("0-0", "0-1", "1-1")
ANCHOR_PROFILES = {
    "0-0": ((None, 1, 1, 2, 1, 1, 2), {8: 0, 64: 0}),
    "0-1": ((None, 1, 1, 2, 1, 1, 2), {8: 0, 64: 1}),
    "1-1": ((None, 1, 1, 2, 1, 1, 2), {8: 1, 64: 1}),
    "light-branch": ((None, 1, 1, 1, None, None, 2), {}),
    "light-signer-at-hub": ((None, 1, None, None, None, None, None), {2: 0}),
    "two-low-pairs-outer-equal": ((None, 1, 1, 2, None, 1, 2), {2: 1, 4: 1, 8: 0}),
    "two-low-pairs-outer-distinct": ((None, 1, 1, 2, None, 1, 2), {2: 1, 4: 1, 8: 1}),
    "light-hub-outer-equal": ((1, None, None, None, None, None, None), {8: 0}),
    "light-hub-low-signer": ((1, None, None, None, None, 1, None), {8: 1, 64: 1}),
    "light-pair-low-outer-0-0": ((None, 1, 1, None, None, None, 1), {8: 0, 64: 0}),
    "light-pair-low-outer-0-1": ((None, 1, 1, None, None, None, 1), {8: 0, 64: 1}),
    "light-pair-low-outer-1-0": ((None, 1, 1, None, None, None, 1), {8: 1, 64: 0}),
    "light-pair-low-outer-1-1": ((None, 1, 1, None, None, None, 1), {8: 1, 64: 1}),
}
ENDPOINT_PROFILES = {
    "light_terminal_pairs": ((None, None, None, 1, 1, None, 1, 1, None), {8: 1, 16: 1}),
    "light_terminal_anchor_and_pair_member": ((None, None, 2, None, 1, None, None, None, 1), {16: 1}),
    "two_light_final_anchors": ((None, None, None, None, None, 1, None, None, 1), {4: 1, 256: 1}),
}
STAR_LINE = (127, STAR, 1, (14, 112))
PATH_LINE = (511, PATH, 32, (7, 280))
STAR_DESTINATION_LINE = (511, STAR_WITH_DESTINATION, 4, (3, 56, 448))


def offset(group, core, domains):
    """Constant part of rank after projecting all core shares modulo V."""
    if group & (core + 1):
        return 4
    players = group & core
    count = players.bit_count()
    rank_in_v = min(4, count)
    if count in (3, 4) and any(players & d == d for d in domains):
        rank_in_v -= 1
    has_target = group & (2 * (core + 1))
    return rank_in_v + int(bool(has_target) and not qualified(players, domains))


def rank_row(description, limit):
    """Expand a valid monotonicity, submodularity, or Ingleton inequality."""
    kind, *groups = description
    if any(not isinstance(g, int) or not 0 <= g < limit for g in groups):
        raise ValueError("rank inequality references an unavailable subspace")
    if kind == "monotonicity":
        smaller, larger = groups
        if smaller & larger != smaller:
            raise ValueError("sets in monotonicity row are not nested")
        return ((larger, 1), (smaller, -1)), 0
    if kind == "submodularity":
        common, a, b = groups
        if not a or not b or a & b or (a | b) & common:
            raise ValueError("incorrect submodularity intersection")
        return ((common | a, 1), (common | b, 1), (common | a | b, -1), (common, -1)), 0
    if kind == "ingleton":
        return rank_inequality("ingleton", groups, limit)
    raise ValueError(f"unknown rank row {kind}")


def check_projected_bounds():
    records = json.loads(DATA.read_text())
    if records.keys() != CLAIMS.keys():
        raise ValueError("projected rank claims and certificate data differ")
    checked = {}
    for label, (n, domains, objective, want) in CLAIMS.items():
        core = (1 << n) - 1
        rows = []
        weights = []
        for description, weight in records[label]:
            terms, rhs = rank_row(description, 4 * (core + 1))
            rhs -= sum(sign * offset(group, core, domains) for group, sign in terms)
            rows.append((tuple((group & core, sign) for group, sign in terms), rhs))
            weights.append((len(rows) - 1, Fraction(weight)))
        if verify(rows, objective, weights) != want:
            raise ValueError(f"certificate does not prove {label}")
        checked[label] = len(rows)
    return checked


def line_increment(players, known, model):
    core, domains, hub, branches = model
    if players in known:
        return (), known[players]
    two_in_branch = any((players & branch).bit_count() >= 2 for branch in branches)
    if players & hub or two_in_branch or offset(players, core, domains) == 4:
        return (), 0
    return ((core + 1 + players, 1),), 0


def anchor_line_rank(group, increments, model):
    core, domains, _, _ = model
    exterior = core + 1
    players = group & core
    terms = ((players, 1),)
    if group & exterior:
        return terms, 4
    rank_in_v = offset(players, core, domains)
    if group & (2 * exterior):
        additional, constant = line_increment(players, increments, model)
        return (*terms, *additional), rank_in_v + constant
    return terms, rank_in_v


def check_line_bounds(file, profiles, model):
    return check_line_records(json.loads(file.read_text()), profiles, model)


def check_line_records(records, profiles, model):
    """Verify exact sums using the intersection with a specified primary line."""
    if records.keys() != profiles.keys():
        raise ValueError("the required line certificate cases are incomplete")
    core, _, _, _ = model
    counts = {}
    for case, certificate in records.items():
        caps, fixed = profiles[case]
        increments = {0: 1, **fixed}
        rows = []
        weighted = []
        for description, weight in certificate:
            kind, *values = description
            if kind == "dimension":
                member, sign = values
                if sign != -1 or caps[member] is None:
                    raise ValueError("a certificate uses an unsupported share cap")
                row = (((1 << member, -1),), -caps[member])
            elif kind == "increment":
                group, sign = values
                if sign not in (-1, 1) or not 1 <= group <= core:
                    raise ValueError("invalid bound on the increment of a line")
                terms, constant = line_increment(group, increments, model)
                row = (tuple((i, sign * a) for i, a in terms), -(sign == -1) - sign * constant)
            else:
                terms, rhs = rank_row(description, 4 * (core + 1))
                projected = []
                for group, factor in terms:
                    indices, constant = anchor_line_rank(group, increments, model)
                    projected.extend((i, factor * a) for i, a in indices)
                    rhs -= factor * constant
                row = (tuple(projected), rhs)
            rows.append(row)
            weighted.append((len(rows) - 1, Fraction(weight)))
        if verify(rows, {}, weighted) != 1:
            raise ValueError(f"anchor-line case {case} does not give a contradiction")
        counts[case] = len(rows)
    return counts


def star_target_profiles():
    cases = (
        ("one_extra_on_each_pair", (1, 1, 2, 2, 1, 2, 2, 1, 2), {16: 1, 128: 1}, ((0, 0), (0, 1))),
        ("different_outer_widths", (1, 1, 2, 2, 1, 2, 2, 2, 1), {16: 1}, product((0, 1), repeat=2)),
        ("two_light_outer_anchors", (1, 1, 2, 2, 2, 1, 2, 2, 1), {}, product((0, 1), repeat=2)),
    )
    return {f"{label}-{first}-{second}": (caps, {**known, 32: first, 256: second})
            for label, caps, known, cases_by_anchor in cases for first, second in cases_by_anchor}


def path_width_profiles(extra_limit):
    """Enumerate the profiles satisfying the local inequalities."""
    candidates = []
    sites = tuple(product(range(3), range(2)))
    for allocation in product(sites, repeat=4):
        pair_count, anchor_count = zip(*allocation, strict=True)
        total = sum(pair_count) + sum(anchor_count)
        if total > extra_limit:
            continue
        complete = tuple(count == 2 for count in pair_count)
        if any(not (anchor_count[i] or complete[i] or complete[i + 1]) for i in range(3)):
            continue
        if any(not (anchor_count[i] or anchor_count[i + 1] or complete[i]) for i in range(2)):
            continue
        for j in (1, 2):
            if not (anchor_count[j + 1] or complete[j - 1] or complete[j]):
                break
            if pair_count[j - 1] + pair_count[j] < 2:
                break
            if not anchor_count[j] and not (complete[j - 1] and complete[j]):
                break
            if min(pair_count[j - 1], pair_count[j]) == 0 and not (anchor_count[j - 1] and anchor_count[j + 1]):
                break
        else:
            candidates.append(allocation)
    return candidates


def excluded_at_terminal(allocation):
    (penultimate_pair, penultimate_anchor), (last_pair, last_anchor) = allocation[-2:]
    return (penultimate_pair == last_pair == 0
            or (penultimate_pair < 2 and not last_anchor)
            or (not penultimate_anchor and not last_anchor))


def three_edge_path_profiles():
    """Verify the terminal exclusion for all six-extra profiles."""
    candidates = path_width_profiles(6)
    if len(candidates) != 7 or any(sum(p + x for p, x in allocation) != 6 for allocation in candidates):
        raise ValueError("unexpected number of remaining allocation profiles")
    if not all(map(excluded_at_terminal, candidates)):
        raise ValueError("a six-extra profile survives the endpoint certificates")
    return candidates


def check_seven_extra_path_profiles():
    """Verify the two-edge certificate covering each eliminated seven-extra profile."""
    candidates, cases = seven_extra_line_cases()
    check_line_bounds(PATH_SEVEN_DATA, {name: (caps, increments) for name, (_, caps, increments) in cases.items()},
                      PATH_LINE)
    return [allocation for index, allocation in enumerate(candidates) if str(index) not in cases]


def seven_extra_line_cases():
    """Return the window and rank assumptions used by each seven-extra sum."""
    candidates = [allocation for allocation in path_width_profiles(7) if not excluded_at_terminal(allocation)]
    if len(candidates) != 14 or any(sum(p + x for p, x in allocation) != 7 for allocation in candidates):
        raise ValueError("unexpected seven-extra allocation profiles")
    suffix_profile = 1
    prefix_profiles = (3, 4, 5, 6, 9, 10, 11, 12, 13)
    windows = {**dict.fromkeys(prefix_profiles, 0), suffix_profile: 1}
    profiles = {}
    for index, start in windows.items():
        local = candidates[index][start:start + 3]
        caps = tuple(value for pair_count, anchor_count in local
                     for value in (1 + (pair_count >= 1), 1 + (pair_count == 2), 1 + anchor_count))
        increments = {1 << i: 1 for i in (0, 1, 3, 4) if caps[i] == 1}
        if caps[5] == 1:
            increments.update({4: 1, 256: 1})
        profiles[str(index)] = (start, caps, increments)
    return candidates, profiles


def latex_table(records, names):
    notation = {"monotonicity": "M", "submodularity": "S", "ingleton": "I",
                "dimension": "C", "increment": "L"}
    headers = " & ".join(rf"\multicolumn{{3}}{{c}}{{{name}}}" for name in names)
    columns = r"@{\quad}".join(["lrr"] * len(names))
    titles = " & ".join(["Type & Indices & $w$"] * len(names))
    lines = [r"\begin{tabular}{@{}" + columns + "@{}}", r"\toprule",
             headers + r"\\", titles + r"\\", r"\midrule"]
    for row in zip_longest(*records.values()):
        fields = []
        for item in row:
            if item is None:
                fields.extend(("", "", ""))
            else:
                (kind, *masks), weight = item
                fields.extend((notation[kind], ",".join(map(str, masks)), str(weight)))
        lines.append(" & ".join(fields) + r"\\")
    lines.extend((r"\bottomrule", r"\end{tabular}"))
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    tables = parser.add_mutually_exclusive_group()
    tables.add_argument("--table", action="store_true", help="print the verified projected bounds table")
    tables.add_argument("--anchor-table", action="store_true", help="print the verified anchor-line table")
    tables.add_argument("--branch-table", action="store_true", help="print the certificate for a two-symbol branch")
    tables.add_argument("--destination-table", action="store_true", help="print the certificate using the destination pair")
    opts = parser.parse_args()
    validated = {"projected": check_projected_bounds(),
                 "anchor_line": check_line_bounds(ANCHOR_DATA, ANCHOR_PROFILES, STAR_LINE),
                 "path_endpoint": check_line_bounds(ENDPOINT_DATA, ENDPOINT_PROFILES, PATH_LINE),
                 "star_lower_total": check_line_bounds(STAR_TARGET_DATA, star_target_profiles(), STAR_DESTINATION_LINE),
                 "path_six_extra_profiles_excluded_at_endpoint": three_edge_path_profiles(),
                 "remaining_path_seven_extra_profiles": check_seven_extra_path_profiles()}
    if opts.table:
        records = json.loads(DATA.read_text())
        labels = ("consecutive_path_anchors", "internal_path_anchor", "converging_star_hub")
        print(latex_table({label: records[label] for label in labels},
                          ("First path bound", "Second path bound", "Star bound")), end="")
    elif opts.anchor_table:
        records = json.loads(ANCHOR_DATA.read_text())
        print(latex_table({label: records[label] for label in ANCHOR_CASES},
                          ("Both equal", "One equal", "Neither equal")), end="")
    elif opts.branch_table or opts.destination_table:
        path, label, title = ((ANCHOR_DATA, "light-branch", "Two-symbol branch") if opts.branch_table
                              else (DATA, "light_destination_anchor", "Destination pair"))
        rows = json.loads(path.read_text())[label]
        middle = (len(rows) + 1) // 2
        print(latex_table({"first": rows[:middle], "second": rows[middle:]},
                          (title, "Continued")), end="")
    else:
        print(json.dumps(validated))
