"""Small entropy certificates and share-count consequences."""

from itertools import combinations, permutations

from access import mask


def witness_constraints(kind, anchor, vertices):
    if len(anchor) != 2 or len(set((*anchor, *vertices))) != 6:
        raise ValueError("a witness needs six distinct participants")
    a, b, c, d = vertices
    q = mask(anchor)
    if kind == "path":
        good = ((a, b), (b, c), (c, d))
        bad = ((b,), (a, c), (a, d))
    elif kind == "fork":
        good = ((a, b), (b, c), (a, c, d))
        bad = ((b,), (a, c), (c, d))
    else:
        raise ValueError(f"unknown witness family: {kind}")
    return tuple(q | mask(group) for group in good), tuple(q | mask(group) for group in bad)


def witness_holds(allowed, kind, anchor, vertices):
    if len(set((*anchor, *vertices))) != 6:
        return False
    good, bad = witness_constraints(kind, anchor, vertices)
    return all(allowed[group] for group in good) and all(not allowed[group] for group in bad)


def find_edges(n, allowed):
    """An edge certifies h(i)+h(j)>=3 by one of two six-player witnesses."""
    edges = {}
    for anchor in combinations(range(n), 2):
        remaining = set(range(n)) - set(anchor)
        for vertices in permutations(sorted(remaining), 4):
            a, b, c, _ = vertices
            for kind, supports in (("path", (b, c)), ("fork", (a, b))):
                edge = tuple(sorted(supports))
                if edge not in edges and witness_holds(allowed, kind, anchor, vertices):
                    edges[edge] = (kind, anchor, vertices)
    return edges


def independent_sets(n, edges):
    """Largest subsets in which integer shares can all have size one."""
    for k in range(n, -1, -1):
        choices = [nodes for nodes in combinations(range(n), k)
                   if all(edge not in edges for edge in combinations(nodes, 2))]
        if choices:
            return choices
    raise AssertionError("the empty set is independent")
