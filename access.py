"""Four-person access policies with three-person failure domains."""

from itertools import combinations


PARTITION = ((0, 1, 2), (3, 4, 5), (6, 7, 8))
OVERLAP = {"pair": (0, 1, 3), "transversal": (0, 3, 6)}
CORE_SIZE = {"pair": 6, "transversal": 9}


def mask(nodes):
    return sum(1 << node for node in nodes)


def members(coalition):
    return tuple(i for i in range(coalition.bit_length()) if coalition & (1 << i))


def masks(n, k):
    return (mask(group) for group in combinations(range(n), k))


def qualified(group, domain_masks):
    return group.bit_count() >= 4 and all((group & ~domain).bit_count() >= 2 for domain in domain_masks)


def policy(n, domains):
    domain_masks = tuple(mask(domain) for domain in domains)
    return tuple(qualified(group, domain_masks) for group in range(1 << n))


def boundary(n, allowed):
    full = (1 << n) - 1
    minimal, maximal = [], []
    for group, qualified in enumerate(allowed):
        if qualified and all(not allowed[group ^ (1 << i)] for i in members(group)):
            minimal.append(group)
        if not qualified and all(allowed[group | (1 << i)] for i in members(full ^ group)):
            maximal.append(group)
    return minimal, maximal


def instance(name, n=9):
    partition = tuple(tuple(range(i, i + 3)) for i in range(0, n - 2, 3))
    if name == "disjoint":
        return partition
    extra = OVERLAP[name]
    if max(extra) >= n:
        raise ValueError("too few participants for the additional domain")
    return (*partition, extra)


def independent_clusters(kinds, untouched):
    """Label clusters consecutively, followed by untouched three-person domains."""
    if untouched < 0 or untouched % 3 or not kinds:
        raise ValueError("use at least one cluster and a whole number of untouched domains")
    start = 0
    additional = []
    for kind in kinds:
        additional.append(tuple(start + i for i in OVERLAP[kind]))
        start += CORE_SIZE[kind]
    n = start + untouched
    return n, (*instance("disjoint", n), *additional)


def connected_domains(n, leaves):
    """Original triples and one added domain (0, 1, 3i) for each leaf i."""
    if leaves < 1 or n % 3 or n < 3 * (leaves + 1):
        raise ValueError("need a central domain and one original domain per leaf")
    return (*instance("disjoint", n), *((0, 1, 3 * i) for i in range(1, leaves + 1)))
