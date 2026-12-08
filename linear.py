"""Exact linear secret sharing over prime fields."""

from dataclasses import dataclass

from access import boundary, members


RISTRETTO_ORDER = 2**252 + 27742317777372353535851937790883648493


def rref(rows, p, pivots_before=None):
    """Reduce a row matrix, with an optional non-pivoting right-hand block."""
    matrix = [list(row) for row in rows]
    if not matrix:
        return matrix, ()
    width = len(matrix[0]) if pivots_before is None else pivots_before
    pivots = []
    for col in range(width):
        first = len(pivots)
        pivot = next((index for index in range(first, len(matrix)) if matrix[index][col] % p), None)
        if pivot is None:
            continue
        matrix[first], matrix[pivot] = matrix[pivot], matrix[first]
        scale = pow(matrix[first][col] % p, -1, p)
        lead = [x * scale % p for x in matrix[first]]
        matrix[first] = lead
        for i, row in enumerate(matrix):
            factor = row[col] % p
            if i != first and factor:
                matrix[i] = [(x - factor * y) % p for x, y in zip(row, lead)]
        pivots.append(col)
        if len(pivots) == len(matrix):
            break
    return matrix, tuple(pivots)


def basis(rows, p):
    matrix, pivots = rref(rows, p)
    return tuple(tuple(row) for row in matrix[:len(pivots)])


def nullspace(rows, width, p):
    matrix, pivots = rref(rows, p)
    free = set(range(width)) - set(pivots)
    vectors = []
    for j in sorted(free):
        vector = [0] * width
        vector[j] = 1
        for row, pivot in zip(matrix, pivots):
            vector[pivot] = -row[j] % p
        vectors.append(tuple(vector))
    return tuple(vectors)


def dot(left, right, p):
    return sum(x * y for x, y in zip(left, right, strict=True)) % p


def solve(rows, targets, p):
    """Coefficients expressing each target row in the span of rows, or None."""
    n = len(rows)
    matrix, pivots = rref(zip(*(*rows, *targets)), p, pivots_before=n)
    if any(any(x % p for x in row[n:]) for row in matrix[len(pivots):]):
        return None
    result = [[0] * n for _ in targets]
    for row, pivot in zip(matrix, pivots):
        for j, coefficients in enumerate(result):
            coefficients[pivot] = row[n + j]
    return tuple(tuple(row) for row in result)


@dataclass(frozen=True)
class Sharing:
    p: int
    targets: tuple
    rows: tuple

    @property
    def secret_size(self):
        return len(self.targets)

    def group_rows(self, group):
        return tuple(row for i in members(group) for row in self.rows[i])

    def weights(self, group):
        return solve(self.group_rows(group), self.targets, self.p)

    def leakage(self, group):
        rows = self.group_rows(group)
        return self.secret_size + len(basis(rows, self.p)) - len(basis((*rows, *self.targets), self.p))

    def verify(self, allowed, exhaustive=False):
        """Test exact correctness and perfect privacy through an intersection rank."""
        n = len(self.rows)
        if len(allowed) != 1 << n or len(basis(self.targets, self.p)) != self.secret_size:
            raise ValueError("inconsistent sharing or access table")
        minimal, maximal = boundary(n, allowed)
        coalitions = range(len(allowed)) if exhaustive else (*minimal, *maximal)
        for group in coalitions:
            want = self.secret_size if allowed[group] else 0
            have = self.leakage(group)
            if have != want:
                raise ValueError(f"coalition {members(group)} learns {have} scalars, expected {want}")
        return {"verified": len(coalitions), "minimal_allowed": len(minimal),
                "maximal_forbidden": len(maximal), "allowed": sum(allowed),
                "forbidden": len(allowed) - sum(allowed)}
