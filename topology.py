"""Scalar sharing for directed overlaps of three-person fault domains."""

import math
import random
from dataclasses import dataclass
from itertools import combinations

from access import instance, mask, members
from constructions import make_sharing, partition_rows, point, vector
from linear import RISTRETTO_ORDER, rref


def pair(site):
    return 3 * site, 3 * site + 1


def anchor(site):
    return 3 * site + 2


@dataclass(frozen=True)
class Overlaps:
    n: int
    arcs: tuple

    def __post_init__(self):
        if self.n < 6 or self.n % 3:
            raise ValueError("use at least two original three-person domains")
        if len(set(self.arcs)) != len(self.arcs):
            raise ValueError("duplicate directed overlap")
        if any(i == j or not (0 <= i < self.n // 3 and 0 <= j < self.n // 3) for i, j in self.arcs):
            raise ValueError("invalid directed overlap")

    @property
    def extra_domains(self):
        return tuple((*pair(i), anchor(j)) for i, j in self.arcs)

    @property
    def domains(self):
        return (*instance("disjoint", self.n), *self.extra_domains)

    @property
    def touched(self):
        return frozenset(site for edge in self.arcs for site in edge)

    @property
    def lines(self):
        lines = [[*pair(i), anchor(i)] for i in range(self.n // 3)]
        for source, destination in self.arcs:
            lines[source].append(anchor(destination))
        return tuple(tuple(sorted(line)) for line in lines)


def incident_lines(lines):
    incident = {anchor(i): [] for i in range(len(lines))}
    for i, line in enumerate(lines):
        for node in line:
            if node % 3 == 2:
                incident[node].append(i)
    return incident


def forest_order(lines):
    """Root each line–anchor incidence tree and identify parent lines of anchors."""
    incident = incident_lines(lines)
    rootward = {}
    owner = {}
    order = []
    for root in range(len(lines)):
        if root in rootward:
            continue
        rootward[root] = None
        pending = [root]
        while pending:
            i = pending.pop()
            parent_anchor = rootward[i]
            order.append(i)
            for node in lines[i]:
                if node % 3 != 2 or node == parent_anchor:
                    continue
                if node in owner:
                    raise ValueError("the overlap incidence graph must be a forest")
                owner[node] = i
                for child in incident[node]:
                    if child == i:
                        continue
                    if child in rootward:
                        raise ValueError("the overlap incidence graph must be a forest")
                    rootward[child] = node
                    pending.append(child)
    return order, rootward, owner, incident


def forest_primary(lines, order, rootward, rng, p):
    """Choose a four-dimensional image of the abstract lines glued at anchors."""
    primary = {}
    for i in order:
        attach = rootward[i]
        x = vector(rng, p) if attach is None else primary[attach]
        y = vector(rng, p)
        new_nodes = (j for j in lines[i] if j != attach)
        for t, j in enumerate(new_nodes, 1):
            primary[j] = point(x, y, t)
    return tuple(primary[j] for j in range(3 * len(lines)))


class RowBuilder:
    """Compose several linear gates with independent auxiliary coordinates."""

    def __init__(self, p, primary, target):
        self.p = p
        self.rows = [[self.form(row)] for row in primary]
        self.target = target
        self.width = 4

    @staticmethod
    def form(row):
        return dict(enumerate(row))

    def masks(self, count):
        masks = tuple({idx: 1} for idx in range(self.width, self.width + count))
        self.width += count
        return masks

    def polynomial(self, degree, leading):
        masks = self.masks(degree)
        return (*masks, leading)

    @staticmethod
    def evaluate(polynomial, t):
        value = {}
        for degree, coefficient in enumerate(polynomial):
            for idx, scalar in coefficient.items():
                value[idx] = value.get(idx, 0) + t**degree * scalar
        return value

    def give(self, polynomial, nodes, labels=None):
        labels = range(1, len(nodes) + 1) if labels is None else labels
        for j, t in zip(nodes, labels, strict=True):
            self.rows[j].append(self.evaluate(polynomial, t))

    def two_branches(self, branches):
        """Give a view of the target only when two branches each have two holders."""
        if len(branches) < 2:
            return
        outer = self.polynomial(1, self.form(self.target))
        for t, nodes in enumerate(branches, 1):
            inner = self.polynomial(1, self.evaluate(outer, t))
            self.give(inner, nodes)

    def finish(self):
        rows = ((tuple(row.get(i, 0) for i in range(self.width)) for row in block) for block in self.rows)
        return make_sharing(self.p, (*self.target, *([0] * (self.width - 4))), rows)


def forest_layout(model, *, rooted=False, p=RISTRETTO_ORDER, seed=71):
    """Localize added symbols on an arbitrary orientation of a forest."""
    if p <= model.n + 1:
        raise ValueError("field too small for distinct evaluation labels")
    rng = random.Random(seed)
    lines = model.lines
    order, rootward, owner, incident = forest_order(lines)
    primary = forest_primary(lines, order, rootward, rng, p)
    rows = RowBuilder(p, primary, vector(rng, p))
    anchor_tags, directions = line_ramps(rows, lines, rng)

    links = {j: tuple(i for i in line_indices if i != owner[j]) for j, line_indices in incident.items()}
    link_polynomials = {}
    if rooted:
        for j, children in links.items():
            i = owner[j]
            if children and i not in link_polynomials:
                t0, t1 = (directions[i] if i in directions else
                          (rows.form(vector(rng, p)), rows.form(vector(rng, p))))
                link_polynomials[i] = (*rows.polynomial(3, t0), t1)
                tags = {**anchor_tags[i], pair(i)[0]: 1, pair(i)[1]: -1}
                labels = tuple(tags[member] for member in lines[i])
                rows.give(link_polynomials[i], lines[i], labels)
    for j, line_indices in incident.items():
        if rooted:
            children = links[j]
            if not children:
                continue
            i = owner[j]
            polynomial = link_polynomials[i]
            labels = (anchor_tags[i][j], len(lines[i]) + 1)
            branches = [tuple(x for x in lines[child] if x != j) for child in children]
            for t in labels:
                value = rows.evaluate(polynomial, t)
                for branch in branches:
                    rows.give(rows.polynomial(1, value), branch)
        else:
            branches = [tuple(x for x in lines[i] if x != j) for i in line_indices]
        rows.two_branches(branches)
    return rows.finish()


def line_ramps(rows, lines, rng):
    """Repair safe collinear triples and quartets on each designated line."""
    tags = [{j: t for t, j in enumerate((x for x in line if x % 3 == 2), 2)} for line in lines]
    directions = {}
    for i, line in enumerate(lines):
        if len(line) > 3:
            labels = tuple(tags[i].get(j, 0) for j in line)
            t0, t1 = (rows.form(vector(rng, rows.p)) for _ in range(2))
            directions[i] = t0, t1
            rows.give((*rows.polynomial(2, t0), t1), line, labels)
    return tags, directions


def forest_cost(model, *, rooted=False):
    """Compute the exact number of stored rows of the chosen construction."""
    lines = model.lines
    _, _, owner, incident = forest_order(lines)
    ramps = sum(len(line) for line in lines if len(line) > 3)
    if not rooted:
        branches = sum(len(lines[i]) - 1 for js in incident.values() if len(js) >= 2 for i in js)
        return model.n + ramps + branches
    parents = {owner[j] for j, js in incident.items() if len(js) >= 2}
    link_rows = sum(len(lines[i]) for i in parents)
    offshoots = sum((2 + int(len(js) >= 3)) * (len(lines[i]) - 1)
                    for j, js in incident.items() for i in js if i != owner[j])
    return model.n + ramps + link_rows + offshoots


def converging_star_layout(model, p=RISTRETTO_ORDER, seed=71):
    """Combine both repairs on one source branch, with peak three."""
    destinations = {j for _, j in model.arcs}
    if len(destinations) != 1:
        raise ValueError("the nonempty set of arcs must have a common destination")
    if p <= model.n + 1:
        raise ValueError("field too small for distinct labels")
    destination, = destinations
    junction = anchor(destination)
    special_source = min(i for i, _ in model.arcs)
    rng = random.Random(seed)
    lines = model.lines
    order, parent, _, incident = forest_order(lines)
    primary = forest_primary(lines, order, parent, rng, p)
    rows = RowBuilder(p, primary, vector(rng, p))
    ramp_mask, hub_mask, branch_mask = rows.masks(3)
    rows.rows[junction].extend((ramp_mask, hub_mask))
    special_direction = rows.form(vector(rng, p))
    special_anchor = anchor(special_source)
    shared_direction = rows.form(primary[special_anchor])
    for tag, site in enumerate(incident[junction], 1):
        branch = tuple(x for x in lines[site] if x != junction)
        direction = special_direction if site == special_source else shared_direction
        value = rows.evaluate((branch_mask, direction), 1 if site == special_source else tag)
        rows.give(rows.polynomial(1, value), branch)
        if site == special_source:
            rows.rows[special_anchor].append(rows.evaluate((branch_mask, hub_mask), 1))
        elif site != destination:
            slope, = rows.masks(1)
            rows.give((ramp_mask, slope, rows.form(vector(rng, p))),
                      (*pair(site), anchor(site)), (1, 1, 2))
    return rows.finish()


def path_mask_system(k):
    """Give the two affine evaluations per member and the path's mask relations."""
    width = 3 * (k + 3)

    def form(line, side, tag, intercept=1):
        # Cell j contains the common intercept, left slope at j, and right slope at j-1.
        cell = 3 * (line + 1 + int(side == "right"))
        row = [0] * width
        row[cell] = intercept
        row[cell + (1 if side == "left" else 2)] = tag
        return tuple(row)

    tagged = []
    for i in range(k + 1):
        for labels in (
            ((i, "left", 2), (i, "right", 2)),
            ((i, "left", 3), (i, "right", 3)),
            ((i - 1, "left", 1), (i, "right", 1)),
        ):
            tagged.append(tuple((*label, form(*label)) for label in labels))
    relations = []
    for i in range(k):
        parts = (form(i - 1, "left", 1), form(i, "left", 1, intercept=2),
                 form(i, "right", 1, intercept=3), form(i + 1, "right", 1))
        relations.append(tuple(map(sum, zip(*parts, strict=True))))
    return width, tagged, relations


def path_sites(model):
    """Return the sites in order along a consistently directed path."""
    successor = dict(model.arcs)
    destinations = set(successor.values())
    k = len(model.arcs)
    starts = successor.keys() - destinations
    if k == 0 or len(successor) != k or len(destinations) != k or len(starts) != 1:
        raise ValueError("need a consistently directed path")
    sites = [next(iter(starts))]
    while sites[-1] in successor:
        sites.append(successor[sites[-1]])
    if len(sites) != k + 1:
        raise ValueError("the arcs must make a single path")
    return tuple(sites)


def directed_path_three_layout(model, p=RISTRETTO_ORDER, seed=71):
    """Sample the three-symbol layout for a consistently directed path."""
    sites = path_sites(model)
    k = len(model.arcs)
    if p <= 3:
        raise ValueError("need distinct nonzero labels 1, 2, and 3")

    rng = random.Random(seed)
    lines = model.lines
    order, parent, _, _ = forest_order(lines)
    primary = forest_primary(lines, order, parent, rng, p)
    width, tagged, relations = path_mask_system(k)
    normal, pivots = rref(relations, p)
    free = tuple(i for i in range(width) if i not in pivots)
    padding = (0,) * len(free)
    rows = [[(*row, *padding)] for row in primary]
    affine = {}
    for local, evaluations in enumerate(tagged):
        node = 3 * sites[local // 3] + local % 3
        for line, side, tag, mask_row in evaluations:
            if local // 3 == k and local % 3 != 2 and side == "right":
                continue  # The terminal pair joins only the real interface on its left.
            label = line, side
            if label not in affine:
                affine[label] = vector(rng, p), vector(rng, p)
            value = list(mask_row)
            for relation, pivot in zip(normal, pivots, strict=True):
                scale = value[pivot]
                if scale:
                    value = [(a - scale * b) % p for a, b in zip(value, relation, strict=True)]
            public = point(*affine[label], tag)
            rows[node].append((*public, *(value[j] for j in free)))
    return make_sharing(p, (*vector(rng, p), *padding), rows)


def single_outgoing_layout(model, p=RISTRETTO_ORDER, seed=71):
    """Localize storage when every source has at most one arc and no arc is reciprocal."""
    targets = dict(model.arcs)
    if len(targets) != len(model.arcs) or any(targets.get(j) == i for i, j in model.arcs):
        raise ValueError("need at most one outgoing arc and no reciprocal arcs")
    if p <= model.n + 1:
        raise ValueError("field too small for distinct evaluation labels")
    rng = random.Random(seed)
    lines = model.lines
    anchors = [vector(rng, p) for _ in lines]
    primary = []
    for i, x in enumerate(anchors):
        y = anchors[targets[i]] if i in targets else vector(rng, p)
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        while b == a:
            b = rng.randrange(1, p)
        primary.extend((point(x, y, a), point(x, y, b), x))
    rows = RowBuilder(p, primary, vector(rng, p))
    line_ramps(rows, lines, rng)
    for j, indices in incident_lines(lines).items():
        rows.two_branches([tuple(x for x in lines[i] if x != j) for i in indices])
    for i, j in model.arcs:
        k = targets.get(j)
        if k is None or not (i < min(j, k) and targets.get(k) == i):
            continue
        # A triangle requires a quorum of four and at least one member of each pair.
        pads = rows.masks(3)
        target = rows.form(rows.target)
        for site, pad in zip((i, j, k), pads, strict=True):
            target[next(iter(pad))] = -1
            for member in pair(site):
                rows.rows[member].append(pad)
        participants = tuple(3 * site + t for site in (i, j, k) for t in range(3))
        rows.give(rows.polynomial(3, target), participants)
    return rows.finish()


def partition_conjunction(model, p=RISTRETTO_ORDER, seed=71):
    """Two scalar slots when the added domains form a matching of participants."""
    extra = [j for group in model.extra_domains for j in group]
    if len(extra) != len(set(extra)):
        raise ValueError("the added domains must be disjoint")
    if p <= model.n:
        raise ValueError("field too small for the primary geometry")
    rng = random.Random(seed)
    original = partition_rows(model.n, rng, p)
    added = [vector(rng, p) for _ in range(model.n)]
    for domain in model.extra_domains:
        x, y = vector(rng, p), vector(rng, p)
        for t, j in enumerate(domain, 1):
            added[j] = point(x, y, t)
    padded = [((*a, 0, 0, 0, 0), (0, 0, 0, 0, *b)) for a, b in zip(original, added, strict=True)]
    return make_sharing(p, (*vector(rng, p), *vector(rng, p)), padded)


def independent_cover(model, rng):
    """Cover safe affected triples and quartets using sets without a full domain."""
    sites = sorted(model.touched)
    covered_pairs = {j: {j} for j in sites}
    for i, j in model.arcs:
        covered_pairs[j].add(i)
    degree = max(map(len, covered_pairs.values()), default=1)
    participants = tuple(3 * i + t for i in sites for t in range(3))
    blocked = tuple(map(mask, model.domains))
    no_anchors = mask(j for i in sites for j in pair(i))
    missing = {group for size in (3, 4) for nodes in combinations(participants, size)
               if (group := mask(nodes)) & ~no_anchors and all(group & d != d for d in blocked)}
    trials = math.ceil(16 * math.e * (4 * degree + 1) * math.log(2 * max(1, len(missing))))
    cover = [no_anchors]
    for _ in range(trials):
        if not missing:
            return cover
        full = {i for i in sites if rng.randrange(4 * degree + 1) == 0}
        group = mask(j for i in sites for j in (pair(i) if i in full else (3 * i + rng.randrange(2),)))
        group |= mask(anchor(j) for j in sites if not (covered_pairs[j] & full))
        matched = {need for need in missing if need & group == need}
        if matched:
            cover.append(group)
            missing.difference_update(matched)
    if missing:
        raise ValueError(f"seed failed to cover {len(missing)} safe triples and quartets")
    return cover


def layout_from_cover(n, domains, touched, cover, rng, p, *, allow_five=False):
    primary = partition_rows(n, rng, p)
    for j in touched:
        primary[j] = (1, 0, 0, 0)
    rows = RowBuilder(p, primary, vector(rng, p))
    if touched:
        rows.give(rows.polynomial(1, {1: 1}), touched)
        if allow_five:
            rows.give(rows.polynomial(3, {2: 1}), touched)
            rows.give(rows.polynomial(4, {3: 1}), touched)
    blocked = tuple(map(mask, domains))
    for block in cover:
        nodes = members(block)
        if any(block & d == d for d in blocked):
            raise ValueError("an independent cover cannot contain a domain")
        for threshold in (3, 4):
            if len(nodes) >= threshold:
                rows.give(rows.polynomial(threshold - 1, {threshold - 1: 1}), nodes)
    return rows.finish()


def cover_layout(model, p=RISTRETTO_ORDER, seed=71):
    """A local scalar sharing layout for arbitrary directed overlaps, including cycles."""
    if p <= model.n + 1:
        raise ValueError("field too small for polynomial evaluation")
    rng = random.Random(seed)
    cover = independent_cover(model, rng) if model.arcs else []
    touched = tuple(3 * i + t for i in sorted(model.touched) for t in range(3))
    return layout_from_cover(model.n, model.domains, touched, cover, rng, p), cover


def triple_cover_layout(n, extra_domains, p=RISTRETTO_ORDER, seed=71):
    """Keep one share outside arbitrary three-person overlaps, allowing minimum quorums of size five."""
    if n < 6 or n % 3 or p <= n + 1:
        raise ValueError("need whole original domains and a sufficiently large field")
    extras = {tuple(sorted(d)) for d in extra_domains}
    if any(len(set(d)) != 3 or len(d) != 3 or not (0 <= d[0] and d[-1] < n) for d in extras):
        raise ValueError("each added domain must be three distinct participants")
    original = instance("disjoint", n)
    extras.difference_update(original)
    domains = (*original, *sorted(extras))
    sites = {j // 3 for domain in extras for j in domain}
    touched = tuple(3 * i + t for i in sorted(sites) for t in range(3))
    rng = random.Random(seed)
    by_participant = {j: [] for j in touched}
    blocked = tuple(mask(d) for d in domains if d[0] // 3 in sites)
    for domain in blocked:
        for j in members(domain):
            by_participant[j].append(domain)
    missing = {group for size in (3, 4) for group in map(mask, combinations(touched, size))
               if all(group & d != d for d in blocked)}
    degree = max(map(len, by_participant.values()), default=1)
    trials = math.ceil((math.e * (2 * degree + 1))**4 * math.log(2 * max(1, len(missing))))
    cover = []
    for _ in range(trials):
        if not missing:
            break
        chosen = mask(j for j in touched if rng.randrange(2 * degree + 1) == 0)
        removed = 0
        for domain in blocked:
            if chosen & domain == domain:
                removed |= domain
        group = chosen & ~removed
        order = list(touched)
        rng.shuffle(order)
        for j in order:
            candidate = group | (1 << j)
            if all(candidate & d != d for d in by_participant[j]):
                group = candidate
        matched = {need for need in missing if need & group == need}
        if matched:
            cover.append(group)
            missing.difference_update(matched)
    if missing:
        raise ValueError(f"seed failed to cover {len(missing)} safe triples and quartets")
    return layout_from_cover(n, domains, touched, cover, rng, p, allow_five=True), domains, cover
