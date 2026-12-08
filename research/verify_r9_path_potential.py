"""Check the pair potential and equality induction against the archived width language."""

import argparse
from itertools import product
import json
from pathlib import Path

from check_path_width_language import CHOICES, HEAVY, LIGHT, TIGHT_FIVE, TIGHT_FOUR, allowed_tail, extrema


def locally_admitted(word):
    return all(allowed_tail(word[:end]) for end in range(1, len(word) + 1))


def pair_premises(first, second):
    p, x = first
    q, y = second
    return (x or p == 2 or q == 2) and p + q >= 2 and (
        y or p == q == 2) and (min(p, q) > 0 or x)


def cost(word):
    return sum(map(sum, word))


def equality_words(sites):
    if sites % 2:
        return {((LIGHT, HEAVY) * (sites // 2) + (LIGHT,))}
    half = sites // 2
    words = set()
    for gap in range(half + 1):
        word = (LIGHT, HEAVY) * (half - 1) + (LIGHT,)
        index = 2 * gap - 1 if gap else 0
        words.add(word[:index] + (HEAVY,) + word[index:])
    return words


def audit(limit):
    legal = {(a, b) for a, b in product(CHOICES, repeat=2) if pair_premises(a, b)}
    assert all(cost(pair) >= 4 for pair in legal)
    triples = [word for word in product(CHOICES, repeat=3) if locally_admitted(word)]
    assert all(word[:2] in legal for word in triples)
    assert min(map(cost, triples)) == 5
    for sites, want, equality in ((4, 8, TIGHT_FOUR), (5, 9, TIGHT_FIVE)):
        words = [word for word in product(CHOICES, repeat=sites) if locally_admitted(word)]
        assert min(map(cost, words)) == want
        assert {word for word in words if cost(word) == want} == equality
    assert all(cost(word[:2]) == 4 and cost(word[-2:]) == 4 for word in TIGHT_FOUR)
    assert all(word[-2:] != (LIGHT, LIGHT) for word in TIGHT_FOUR)

    # Finite-state invariant: the first letter carries its excess as potential,
    # and the next letter pays at least the cost of resetting to the even state.
    potential = {state: sum(state) - 2 for state in CHOICES}
    assert all(sum(b) - 2 >= -potential[a] for a, b in legal)
    states = {(): (0, 1, [()])}
    summaries = {}
    for size in range(1, limit + 1):
        states, minimum, count, minima = extrema(size, states)
        if size >= 4:
            expected = 2 * size - size % 2
            words = equality_words(size)
            assert minimum == expected and count == len(words) and minima == words
            summaries[str(size)] = {"extras": minimum, "minimum_words": count}
    return {"pair_premise_count": len(legal), "balanced_pairs": sum(cost(pair) == 4 for pair in legal),
            "potential_range": sorted(set(potential.values())), "terminal_window_by_parity": [4, 3],
            "minimum_terminal_costs": [8, 5], "cost_and_all_equality_words_cross_checked": summaries}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-sites", type=int, choices=range(5, 65), default=64)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.dumps(audit(args.max_sites), indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")
