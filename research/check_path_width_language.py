"""Exhaust the small bases of the path width-profile recurrence.

The inequalities apply to every induced window with the original exterior
witnesses retained. Bounds and equality cases for four and five sites
are the independently recorded geometric claims of the r5 manuscript.
"""

import argparse
from itertools import product
import json
from pathlib import Path


LIGHT = (0, 1)
HEAVY = (2, 1)
CHOICES = tuple(product(range(3), range(2)))
TIGHT_FOUR = {(LIGHT, HEAVY, LIGHT, HEAVY), (LIGHT, HEAVY, HEAVY, LIGHT),
              (HEAVY, LIGHT, HEAVY, LIGHT)}
TIGHT_FIVE = {(LIGHT, HEAVY, LIGHT, HEAVY, LIGHT)}


def allowed_tail(profile):
    if len(profile) >= 2:
        (a, x), (b, _) = profile[-2:]
        if a < 2 and b < 2 and x == 0:
            return False
    if len(profile) >= 3:
        (a, x), (b, y), (c, z) = profile[-3:]
        if (a < 2 and x == y == 0) or a + b < 2:
            return False
        if y == 0 and (a, b) != (2, 2):
            return False
        if min(a, b) == 0 and (x == 0 or z == 0):
            return False
        if b == c == 0 or (z == 0 and (b, y) != (2, 1)):
            return False
        if a + b + c + x + y + z < 5:
            return False
    for size, minimum, tight in ((4, 8, TIGHT_FOUR), (5, 9, TIGHT_FIVE)):
        if len(profile) >= size:
            suffix = profile[-size:]
            cost = sum(map(sum, suffix))
            if cost < minimum or (cost == minimum and suffix not in tight):
                return False
    return True


def extrema(sites, previous):
    """Propagate minima and counts on the final four sites."""
    next_states = {}
    for tail, (cost, count, examples) in previous.items():
        for width in CHOICES:
            appended = (*tail, width)
            if not allowed_tail(appended):
                continue
            key = appended[-4:]
            new_cost = cost + sum(width)
            traces = [(*example, width) for example in examples]
            if key not in next_states or new_cost < next_states[key][0]:
                next_states[key] = new_cost, count, traces[:40]
            elif new_cost == next_states[key][0]:
                _, incumbent_count, incumbent = next_states[key]
                next_states[key] = new_cost, count + incumbent_count, (incumbent + traces)[:40]
    minimum = min(cost for cost, _, _ in next_states.values())
    reports = [(count, examples) for cost, count, examples in next_states.values() if cost == minimum]
    count = sum(count for count, _ in reports)
    profiles = {item for _, examples in reports for item in examples}
    if sites >= 4:
        desired_count = 1 if sites % 2 else sites // 2 + 1
        if minimum != 2 * sites - sites % 2 or count != desired_count:
            raise ValueError(f"the width language has a different minimum at {sites} sites")
        if len(profiles) != count:
            raise ValueError("not all minimum profiles were recorded")
        for profile in profiles:
            if any(w not in (LIGHT, HEAVY) for w in profile) or (LIGHT, LIGHT) in tuple(zip(profile, profile[1:])):
                raise ValueError("a minimum profile has another width or two consecutive light sites")
    return next_states, minimum, count, profiles


def report(max_sites):
    states = {(): (0, 1, [()])}
    records = {}
    for sites in range(1, max_sites + 1):
        states, minimum, count, minima = extrema(sites, states)
        if sites >= 4:
            records[str(sites)] = {"minimum_extras": minimum, "profile_count": count}
            if sites in (4, 5, 6, 7):
                records[str(sites)]["profiles"] = sorted(minima)
    return {"semantics": "minimum over the necessary local width constraints",
            "sites": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-sites", type=int, default=20, choices=range(7, 65))
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    data = json.dumps(report(arguments.max_sites), indent=2) + "\n"
    if arguments.output:
        arguments.output.write_text(data)
    else:
        print(data, end="")
