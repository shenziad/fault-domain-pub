"""Exact rank sums for the three-edge path's primary-line cases."""

import json
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from access import mask, qualified
from linear import basis
from projected_bounds import (PATH_SEVEN_DATA, STAR, check_line_records, check_seven_extra_path_profiles,
                              excluded_at_terminal, offset, path_width_profiles, seven_extra_line_cases)
from topology import Overlaps


DATA = Path(__file__).with_name("results") / "path_geometry_bounds.json"
LOCAL_WIDTHS = {"two_light_pairs": (2, 2, 1, 2, 2, 1, 2),
                "one_all_light_pair": (2, 1, 1, 2, 2, 2, 2)}
PATH_DOMAINS = tuple(map(mask, Overlaps(12, ((0, 1), (1, 2), (2, 3))).domains))
# Local order (c3, a2, b2, c2, a3, b3). Both branches omit the hub.
TERMINAL_LINE = (63, (14, 7, 49), 1, (14, 48))
TERMINAL_CASES = {
    0: ((0, 0), (-1, 0), (0, -1), (-1, -1), (-1, 1)),
    1: ((0, 0), (-1, 0), (0, -1), (0, 1), (1, 0), (-1, -1),
        (-1, 1), (1, -1), (1, 1), (-1, -2)),
}


def expand_rank_inequality(row, decode, join):
    """Expand a rank inequality on sums of core and primary subspaces."""
    kind, *raw_groups = row
    groups = tuple(map(decode, raw_groups))
    if kind == "M":
        a, b = groups
        if join(a, b) != b:
            raise ValueError("monotonicity requires nested subspaces")
        return ((b, 1), (a, -1))
    if kind == "S":
        base, a, b = groups
        if join(base, a) != a or join(base, b) != b:
            raise ValueError("submodularity requires each sum to contain the context")
        return ((a, 1), (b, 1), (join(a, b), -1), (base, -1))
    if kind == "I":
        a, b, c, d, e = groups
        def conditioned(first, second, base):
            return ((join(first, base), 1), (join(second, base), 1),
                    (join(join(first, second), base), -1), (base, -1))
        return (*conditioned(a, b, join(c, e)), *conditioned(a, b, join(d, e)),
                *conditioned(c, d, e), *((g, -w) for g, w in conditioned(a, b, e)))
    raise ValueError(f"unrecognized rank inequality {kind}")


def expand_sum(records, expand):
    coeff = Counter()
    value = Fraction(0)
    for row, factor in records:
        weight = Fraction(factor)
        if weight <= 0:
            raise ValueError("rank sums use positive weights")
        terms, constant = expand(row)
        value += weight * constant
        for tag, a in terms:
            coeff[tag] += weight * a
    if any(coeff.values()) or value != -1:
        raise ValueError(f"rank sum does not prove 0 >= 1: {value}")


def widths_of(profile):
    return tuple(q for p, x in profile for q in (1 + (p >= 1), 1 + (p == 2), 1 + x))


def q_rank(s, widths):
    if not s:
        return (), 0
    if s.bit_count() == 1:
        return (), widths[s.bit_length() - 1]
    return ((("q", s), 1),), 0


def geometry_sum(records, widths, domains, pure_bounds, join_primary, decode, *, projection=q_rank):
    core = (1 << len(widths)) - 1

    def join(a, b):
        return a[0] | b[0], join_primary(a[1], b[1])

    def rank(s, x):
        q, value = projection(s, widths)
        f = offset(s, core, domains)
        lower, upper = pure_bounds(s, x, f)
        if lower > upper:
            raise ValueError("inconsistent bounds on the primary span")
        if lower == upper:
            return q, value + lower
        return (*q, (("f", s, x), 1)), value

    def expand(row):
        kind, *args = row
        if kind in ("low", "high"):
            family, *data, endpoint = args
            sign = 1 if kind == "low" else -1
            s = data[0]
            if family == "q":
                if len(data) != 1 or not 0 <= s <= core:
                    raise ValueError("invalid projected rank bound")
                bounds = (0, sum(w for i, w in enumerate(widths) if s >> i & 1))
                terms, value = projection(s, widths)
            else:
                if family != "f" or len(data) != 2:
                    raise ValueError("invalid primary rank bound")
                s, x = decode(data)
                bounds = pure_bounds(s, x, offset(s, core, domains))
                terms, value = ((("f", s, x), 1),), 0
            if endpoint != bounds[kind == "high"]:
                raise ValueError("invalid bound on an intersection dimension")
            return tuple((tag, sign * a) for tag, a in terms), sign * (value - endpoint)
        terms = []
        constant = 0
        for group, factor in expand_rank_inequality(row, decode, join):
            components, value = rank(*group)
            terms.extend((tag, factor * a) for tag, a in components)
            constant += factor * value
        return terms, constant

    expand_sum(records, expand)


def domain_pairs(site):
    """Pairs within either domain on a source line."""
    a, b, c = (1 << (3 * site + j) for j in range(3))
    d = c << 3
    return (a | b, a | c, b | c, a | d, b | d)


def branch_bound(f, x, known, guaranteed, own, secret, join, dimension):
    """Bound dim((W_S intersect V) + X) using guaranteed primary directions."""
    if f == 4 or dimension(x) == 4:
        return 4, 4
    if x == secret:
        return f + 1, f + 1
    if f == 3 and join(x, secret) == x:
        return 4, 4
    if not x or join(x, known) == known:
        return f, f
    if own and join(own, x) == x:
        return dimension(x), dimension(x)
    lower = max(f, dimension(guaranteed))
    upper = min(4, f + dimension(join(x, known)) - dimension(known))
    return lower, upper


def check_local(records, kind, anchors):
    """The seven participants lie on two distinct planes through the hub."""
    d, a, b, c, A, B, C = (1 << i for i in range(7))
    widths = LOCAL_WIDTHS[kind]
    outer = (2 if anchors[0] else 1, 4 if anchors[1] else 1)
    planes = (3, 5)
    join = int.__or__
    dimension = int.bit_count

    def bounds(s, x, f):
        known = 1 if s & d else 0
        if s & c:
            known |= outer[0]
        if s & C:
            known |= outer[1]
        for P, group, both_anchors, different in zip(planes, (d | a | b | c, d | A | B | C),
                                                      (d | c, d | C), anchors, strict=True):
            members = s & group
            if members.bit_count() >= 2 and (members != both_anchors or different):
                known |= P
        guaranteed = known | x
        light = ((b, B) if kind == "two_light_pairs" else (a | b, 0))
        for holders, plane in zip(light, planes, strict=True):
            if s & holders and guaranteed & plane == 1:
                guaranteed |= plane
        own = (planes[0] if s & (d | a | b | c) else planes[1]) if s.bit_count() == 1 else 0
        return branch_bound(f, x, known, guaranteed, own, 8, join, dimension)

    def decode(raw):
        if not isinstance(raw, int) or not 0 <= raw < 2048:
            raise ValueError("rank reference is outside the two-source motif")
        return raw % 128, raw // 128

    geometry_sum(records, widths, STAR, bounds, join, decode)


def check_common_line(records, profile, anchor_sites):
    """All specified anchor primaries coincide with one line D."""
    widths = widths_of(profile)
    common = mask(3 * site + 2 for site in anchor_sites)
    neighbors = set()
    light = set()
    for i in range(3):
        if i in anchor_sites or i + 1 in anchor_sites:
            neighbors.update(domain_pairs(i))
        if any(j in anchor_sites and i in (j - 1, j) for j in (1, 2)):
            light.update(1 << j for j in (3 * i, 3 * i + 1) if widths[j] == 1)
    if 3 in anchor_sites:
        neighbors.update(mask(ids) for ids in combinations((9, 10, 11), 2))
    for hub in (1, 2):
        if hub in anchor_sites and widths[3 * hub + 2] == 1:
            light.update(1 << (3 * site + 2) for site in (hub - 1, hub + 1))
    count = 4096

    def rank(tag):
        s = tag % count
        flags = tag // count
        q, value = q_rank(s, widths)
        f = offset(s, count - 1, PATH_DOMAINS)
        if flags & 2:
            return q, value + 4
        if not flags & 1:
            return q, value + (min(f + 1, 4) if flags & 4 else f)
        if not s:
            t, inc = (), 1
        elif f == 4 or common & s or any(s & pair == pair for pair in neighbors):
            t, inc = (), 0
        elif s in light:
            t, inc = (), 1
        else:
            t, inc = ((("t", s), 1),), 0
        if not flags & 4:
            return (*q, *t), value + f + inc
        if f >= 3:
            return q, value + 4
        if any(not qualified(s | (1 << (3 * j + 2)), PATH_DOMAINS) for j in anchor_sites):
            return (*q, *t), value + f + inc + 1
        return (*q, (("te", s), 1)), value + f + 1

    def decode(tag):
        if not isinstance(tag, int) or not 0 <= tag < count * 8:
            raise ValueError("rank reference is outside the three-edge path")
        return tag

    def expand(row):
        kind, *args = row
        if kind == "upper":
            family, s, bound = args
            if family != "q" or not 0 < s < count or bound != sum(w for i, w in enumerate(widths) if s >> i & 1):
                raise ValueError("invalid upper bound on the projected rank")
            q, c = q_rank(s, widths)
            return tuple((tag, -a) for tag, a in q), bound - c
        parts = []
        constant = 0
        for group, factor in expand_rank_inequality(row, decode, int.__or__):
            terms, value = rank(group)
            parts.extend((tag, factor * a) for tag, a in terms)
            constant += factor * value
        return parts, constant

    expand_sum(records, expand)


@lru_cache(maxsize=None)
def primary_dimension(tag):
    """Rank of coordinate lines and of the edges of the path 1--3--4--2."""
    components = [1, 2, 4, 8]
    for flag, endpoints in ((16, 12), (32, 5), (64, 10)):
        if tag & flag:
            first, second = [component for component in components if component & endpoints]
            components.remove(first)
            components.remove(second)
            components.append(first | second)
    # Each component has one free annihilator coordinate unless a coordinate
    # line fixes it to zero. A tree has no further sign consistency conditions.
    return 4 - sum((component & tag & 15) == 0 for component in components)


@lru_cache(maxsize=None)
def primary_closure(tag):
    rank = primary_dimension(tag)
    return sum(flag for flag in (1, 2, 4, 8, 16, 32, 64)
               if primary_dimension(tag | flag) == rank)


def terminal_subspaces(coordinates, right_distinct=False):
    """Represent the terminal plane types by small integer coordinates."""
    x, y = coordinates
    atoms = ((1, (1, 0, 0, 0)), (2, (0, 1, 0, 0)), (4, (0, 0, 1, 0)),
             (8, (0, 0, 0, 1)), (16, (0, 0, 1, 1)), (32, (1, 0, 1, 0)), (128, (1, 0, x, y)))
    if right_distinct:
        atoms += ((64, (0, 1, 0, 1)),)

    @lru_cache(maxsize=None)
    def dimension(tag):
        # Original generators have norm at most sqrt(6), so each nonzero
        # minor has magnitude at most 36. The ranks agree in all primes >36.
        return len(basis((row for flag, row in atoms if tag & flag), 65537))

    @lru_cache(maxsize=None)
    def closure(tag):
        rank = dimension(tag)
        return sum(flag for flag, _ in atoms if dimension(tag | flag) == rank)

    return dimension, closure


def check_terminal_cases():
    """Check the affine incidence cases of the terminal plane in V/D2."""
    for first, representatives in TERMINAL_CASES.items():
        equations = ((1, 0, 0), (0, 1, 0), (1, -1, 0))
        if first:
            equations += ((1, 0, 1), (1, -1, 1))
        patterns = set()
        for flags in range(1 << len(equations)):
            chosen = tuple(row for i, row in enumerate(equations) if flags >> i & 1)
            rank = len(basis(chosen, 65537))
            if len(basis((row[:2] for row in chosen), 65537)) != rank:
                continue
            implied = mask(i for i, row in enumerate(equations)
                           if len(basis((*chosen, row), 65537)) == rank)
            if flags == implied:
                patterns.add(flags)
        represented = {mask(i for i, (a, b, c) in enumerate(equations) if a * x + b * y == c)
                       for x, y in representatives}
        if patterns != represented or len(represented) != len(representatives):
            raise ValueError("terminal-plane incidence cases are incomplete or duplicated")


def check_middle_plane(records, profile, geometry, outer=None, terminal=None, *,
                       left_equal=False, terminal_signer_distinct=False):
    """The projected lines of c1 and c2 are distinct."""
    widths = widths_of(profile)
    dimension, closure = (primary_dimension, primary_closure)
    if terminal is not None:
        dimension, closure = terminal_subspaces(terminal, bool(outer[1]))

    def join(a, b):
        return closure(a | b)

    planes = tuple(map(closure, (3 if left_equal else 5, 3, {"equal": 3, "three": 6, "four": 10}[geometry])))
    secret = closure(16 if geometry == "four" else 8)
    outer_lines = {} if outer is None else {4: 32 if outer[0] else 1, 2048: 64 if outer[1] else 2}
    known_anchors = {32: 1, 256: 2, **outer_lines}
    pairs = tuple(domain_pairs(i) for i in range(3))
    member_masks = tuple(mask(range(3 * i, 3 * i + 3)) | (1 << (3 * i + 5)) for i in range(3))
    light = tuple(mask(j for j in (3 * i, 3 * i + 1) if widths[j] == 1) for i in range(3))
    if terminal is not None:
        right_anchor = 64 if outer[1] else 2
        planes += (closure(128 | right_anchor),)
        pairs += (tuple(map(mask, combinations((9, 10, 11), 2))),)
        member_masks += (3584,)
        if terminal_signer_distinct:
            light += (mask(j for j in (9, 10) if widths[j] == 1),)

    def bounds(s, x, f):
        known = 0
        for owner, line in known_anchors.items():
            if s & owner:
                known = join(known, line)
        for j, plane in enumerate(planes):
            if any(s & pair == pair for pair in pairs[j]):
                known = join(known, plane)
        if outer is not None and outer[1] == 0 and (s & 3584).bit_count() >= 2:
            known = join(known, 2)
        guaranteed = join(known, x)
        # With two disjoint outer planes, secret privacy also excludes the
        # projection of e onto either outer plane as a singleton's primary line.
        pivots = (5, 3, 10) if outer is not None else (1, 3, 2)
        if terminal_signer_distinct:
            pivots += (right_anchor,)
        for plane, signers, anchor in zip(planes[:len(light)], light, pivots, strict=True):
            if s & signers and guaranteed & anchor:
                guaranteed = join(guaranteed, plane)
        own = 0
        if s.bit_count() == 1:
            if s in known_anchors:
                own = closure(known_anchors[s])
            else:
                for members, plane in zip(member_masks, planes, strict=True):
                    if s & members:
                        own = join(own, plane)
        return branch_bound(f, x, known, guaranteed, own, secret, join, dimension)

    def decode(code):
        s, x = code
        unused = 128 if terminal is None else (0 if outer[1] else 64)
        valid = not x & unused
        if not 0 <= s < 4096 or not 0 <= x <= 255 or not valid or closure(x) != x:
            raise ValueError("invalid reference in the middle-plane rank sum")
        return s, x

    geometry_sum(records, widths, PATH_DOMAINS, bounds, join, decode)


def check_path_geometry():
    """Verify the four case reductions after the two-edge allocation filter."""
    profiles = check_seven_extra_path_profiles()
    expected = [
        ((0, 1), (2, 1), (0, 1), (1, 1)),
        ((0, 1), (2, 1), (2, 1), (0, 0)),
        ((1, 1), (1, 1), (1, 1), (0, 1)),
        ((1, 1), (1, 1), (2, 1), (0, 0)),
    ]
    if profiles != expected:
        raise ValueError("path allocations differ from the primary-line cases")
    records = json.loads(DATA.read_text())
    local_cases = (("two_light_pairs", (0, 1)), ("one_all_light_pair", (0, 0)),
                   ("one_all_light_pair", (1, 0)))
    for kind, anchors in local_cases:
        key = f"{kind}-{anchors[0]}{anchors[1]}"
        check_local(records["local"][key], kind, anchors)
    check_common_line(records["common"]["7"], profiles[2], (0, 1, 2, 3))
    check_common_line(records["common"]["8"], profiles[3], (0, 1, 2))
    check_middle_plane(records["middle"]["0-three"], profiles[0], "three")
    for geometry in ("equal", "three", "four"):
        check_middle_plane(records["middle"][f"2-{geometry}"], profiles[1], geometry)
    for first in (0, 1):
        check_middle_plane(records["outer"][f"{first}1"], profiles[0], "four", (first, 1))
    check_terminal_cases()
    keys = {f"{first}:{x}:{y}" for first, cases in TERMINAL_CASES.items() for x, y in cases}
    if records["terminal"].keys() != keys:
        raise ValueError("the terminal-plane certificate cases are incomplete")
    for first, cases in TERMINAL_CASES.items():
        for x, y in cases:
            check_middle_plane(records["terminal"][f"{first}:{x}:{y}"], profiles[0],
                               "four", (first, 0), (x, y))
    return {"excluded_allocations": profiles, "terminal_plane_cases": len(keys),
            "remaining_eight_extra_allocations": check_eight_extra_profiles(
                records["eight_extra"], records["eight_extra_terminal"])}


def check_eight_extra_profiles(records, terminal):
    """Reuse smaller-window sums and verify the remaining common-line cases."""
    candidates = [profile for profile in path_width_profiles(8)
                  if sum(p + x for p, x in profile) == 8 and not excluded_at_terminal(profile)]
    if len(candidates) != 33:
        raise ValueError("unexpected number of eight-extra allocations")
    _, cases = seven_extra_line_cases()
    earlier = json.loads(PATH_SEVEN_DATA.read_text())

    def covered(profile, name):
        start, caps, increments = cases[name]
        widths = widths_of(profile[start:start + 3])
        if any((widths[5] != 1 if bit in (4, 256) else widths[bit.bit_length() - 1] != 1)
               for bit in increments):
            return False
        return all(widths[row[0][1]] <= caps[row[0][1]] for row in earlier[name] if row[0][0] == "dimension")

    initial = {index: profile for index, profile in enumerate(candidates)
               if not any(covered(profile, name) for name in cases)}
    merges = {"3": (2,), "9": (0, 1, 2, 3), "10": (0, 1, 2), "11": (0, 1, 2), "14": (1,),
              "15": (2,), "25": (1,), "26": (2,), "29": (1,), "31": (1,), "32": (1,)}
    if records.keys() != merges.keys():
        raise ValueError("eight-extra certificate cases are incomplete")
    for name, sites in merges.items():
        profile = initial.pop(int(name))
        if len(sites) > 1:
            for hub in set(sites) - {min(sites), max(sites)}:
                if any(profile[site] != (1, 1) for site in (hub - 1, hub)) or profile[hub + 1][1] != 1:
                    raise ValueError("the adjacent light pairs do not imply a common line")
        check_common_line(records[name], profile, sites)

    profiles = {
        "1": (((0, 1), (2, 1), (1, 1), (1, 1)), "right", ((0, 0), (0, 1), (1, 0), (1, 1))),
        "12": (((1, 1), (2, 1), (0, 1), (1, 1)), "left", ((0, 0), (1, 0))),
        "23": (((2, 0), (2, 1), (0, 1), (1, 1)), "left", ((1, 0),)),
    }
    check_line_records({"light_terminal_signer": terminal["light_terminal_signer"]},
                       {"light_terminal_signer": ((None, None, None, None, None, 1), {32: 0})},
                       TERMINAL_LINE)
    for name, (profile, equal_side, terminal_cases) in profiles.items():
        if initial.pop(int(name)) != profile:
            raise ValueError("terminal case does not have the required widths")
        check_terminal_profile(terminal[name], profile, equal_side, terminal_cases)
    return list(initial.values())


def check_terminal_profile(records, profile, equal_side, terminal_cases):
    """Exclude an eight-extra profile with a light terminal signer."""
    if equal_side == "left":
        check_middle_plane(records["equal"], profile, "three", left_equal=True)
    else:
        check_middle_plane(records["equal"], profile, "equal")
    check_middle_plane(records["three"], profile, "three")
    outer = set((first, last) for first in (0, 1) for last in (0, 1)) - set(terminal_cases)
    if records["outer"].keys() != {f"{first}:{last}" for first, last in outer}:
        raise ValueError("eight-extra outer anchor cases are incomplete")
    for first, last in sorted(outer):
        check_middle_plane(records["outer"][f"{first}:{last}"], profile, "four", (first, last))
    cases = records["terminal"]
    keys = {f"{first}:{last}:{x}:{y}" for first, last in terminal_cases for x, y in TERMINAL_CASES[first]}
    if cases.keys() != keys:
        raise ValueError("eight-extra terminal plane cases are incomplete")
    for first, last in terminal_cases:
        for x, y in TERMINAL_CASES[first]:
            check_middle_plane(cases[f"{first}:{last}:{x}:{y}"], profile, "four", (first, last), (x, y),
                               terminal_signer_distinct=True)


if __name__ == "__main__":
    print(json.dumps(check_path_geometry()))

