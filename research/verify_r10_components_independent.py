"""Check the mixed minimal-authorized view used in the R10 component audit.

One core contributes four signers whose four triples are all domains.
One exterior signer completes the view. This is a local rank witness,
with two secret coordinates, rather than a layout for an entire policy.
"""

from itertools import combinations


PRIME = 101
SECRET_WIDTH = 2


def rank(rows):
    pivots = {}
    for row in rows:
        reduced = [entry % PRIME for entry in row]
        for index, basis_row in sorted(pivots.items()):
            factor = reduced[index]
            if factor:
                reduced = [(entry - factor * basis_entry) % PRIME
                           for entry, basis_entry in zip(reduced, basis_row, strict=True)]
        pivot = next((index for index, value in enumerate(reduced) if value), None)
        if pivot is not None:
            inverse = pow(reduced[pivot], -1, PRIME)
            pivots[pivot] = [entry * inverse % PRIME for entry in reduced]
    return len(pivots)


def lift_coordinates(coefficients):
    return [tuple(value if slot == coordinate else 0
                  for value in coefficients for slot in range(SECRET_WIDTH))
            for coordinate in range(SECRET_WIDTH)]


def check_mixed_view():
    holders = []
    for holder in range(4):
        primary = lift_coordinates((1, holder, 0, 0, 0, 0, 0))
        mask = tuple(int(holder == index or holder == 3) for index in range(3))
        auxiliary = lift_coordinates((0, 0, int(holder == 3), 0, *mask))
        holders.append(primary + auxiliary)
    holders.append(lift_coordinates((0, 0, 0, 1, 0, 0, 0)))
    target = lift_coordinates((1, 1, 1, 1, 0, 0, 0))
    views_checked = 0
    for size in range(len(holders) + 1):
        for group in combinations(range(len(holders)), size):
            rows = [row for holder in group for row in holders[holder]]
            target_increment = rank(rows + target) - rank(rows)
            expected = 0 if size == len(holders) else SECRET_WIDTH
            if target_increment != expected:
                raise ValueError(f"Unexpected target rank increment for view {group}")
            views_checked += 1
    return views_checked


if __name__ == "__main__":
    print(f"GF({PRIME}), s={SECRET_WIDTH}: {check_mixed_view()} mixed-view subsets verified")
