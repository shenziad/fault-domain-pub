"""Deployment fixtures and scalar layouts for inward-oriented fault-domain trees."""

from functools import lru_cache
from random import Random

from constructions import disjoint, make_sharing
from linear import RISTRETTO_ORDER
from research.verify_discounted_rootward_trees import build_two_trees, formal_layout, rooted_tree
from topology import Overlaps, anchor, pair


SEED = 71
SMALL_STAGES = (0, 4, 8, 12)
# Every prefix listed in SMALL_STAGES is connected and has at least two exterior sites.
SMALL_RELEASES = ((2, 6), (0, 6), (1, 2), (4, 0), (9, 1), (3, 4),
                  (5, 2), (7, 0), (11, 9), (8, 3), (12, 5), (10, 7))
QUORUM = (0, 1, 3, 4)


def fixture_grants(n, releases, active):
    """Build a named grant snapshot for an offline fixture."""
    if not 0 <= active <= len(releases):
        raise ValueError("the active release count is outside the fixture")
    grants = {f"ops-{i}": (*pair(i), anchor(i)) for i in range(n // 3)}
    for i, (child, parent) in enumerate(releases, 1):
        grants[f"release-{i}"] = tuple(sorted((*pair(child), anchor(parent)))) if i <= active else ()
    return grants


def tree_from_grants(n, grants, release_count):
    """Recover the oriented tree from named groups, including empty release grants."""
    expected = ({f"ops-{i}" for i in range(n // 3)} |
                {f"release-{i}" for i in range(1, release_count + 1)})
    if set(grants) != expected:
        raise ValueError("the snapshot did not cover the declared identities")
    for i in range(n // 3):
        if tuple(sorted(grants[f"ops-{i}"])) != (*pair(i), anchor(i)):
            raise ValueError(f"incorrect operations grant at site {i}")
    arcs = []
    for i in range(1, release_count + 1):
        people = tuple(sorted(grants[f"release-{i}"]))
        if not people:
            continue
        if len(people) != 3 or len(set(people)) != 3 or any(not 0 <= j < n for j in people):
            raise ValueError(f"release-{i} must influence exactly three named signers")
        anchors = tuple(j for j in people if j % 3 == 2)
        designated = tuple(j for j in people if j % 3 != 2)
        if len(anchors) != 1 or designated != pair(designated[0] // 3):
            raise ValueError(f"release-{i} does not describe a pair and a parent anchor")
        arcs.append((designated[0] // 3, anchors[0] // 3))
    model = Overlaps(n, tuple(arcs))
    if arcs:
        rooted_tree(model.arcs)
        if n // 3 - len(model.touched) < 2:
            raise ValueError("the experiment requires two complete exterior sites")
    return model


def terminal_leaves(model):
    if not model.arcs:
        return frozenset()
    sites, _, _, children = rooted_tree(model.arcs)
    return frozenset(min(leaves) for i in sites if (leaves := [j for j in children[i] if not children[j]]))


@lru_cache(maxsize=32)
def tree_layout(model, selected=frozenset(), *, seed=SEED):
    """Project the archived degree-matched tree construction to the signing field."""
    prime = RISTRETTO_ORDER
    if not model.arcs:
        if selected:
            raise ValueError("the initial policy has no discountable leaves")
        return disjoint(model.n, p=prime, seed=seed)
    rows, dimension, target = formal_layout(model.n // 3, model.arcs, selected)
    rng = Random(seed)
    columns = tuple(tuple(rng.randrange(prime) for _ in range(dimension)) for _ in range(4))

    def image(row):
        head = tuple(sum(a * b for a, b in zip(row[:dimension], col, strict=True)) % prime for col in columns)
        return (*head, *row[dimension:])

    layout = make_sharing(prime, image(target), (tuple(map(image, group)) for group in rows))
    widths = tuple(map(len, layout.rows))
    expected = model.n + 6 * len(model.touched) - 2 - 2 * len(selected)
    if sum(widths) != expected or max(widths) != 3:
        raise ValueError("the projected tree has unexpected storage")
    if any(width != 1 for i, width in enumerate(widths) if i // 3 not in model.touched):
        raise ValueError("an exterior signer has the wrong width")
    return layout


def fixtures():
    """Return a staged 48-signer fork and the theorem's 174-signer matched pair."""
    snapshots = {}
    for k in SMALL_STAGES:
        grants = fixture_grants(48, SMALL_RELEASES, k)
        model = tree_from_grants(48, grants, len(SMALL_RELEASES))
        if model.arcs != SMALL_RELEASES[:k]:
            raise ValueError("the extracted staged tree disagrees with its fixture")
        snapshots[f"fork-{k}"] = (model, grants, terminal_leaves(model))
    high, low, selected, _ = build_two_trees(1)
    for name, arcs, leaves in (("matched-high", high, frozenset()), ("matched-low", low, selected)):
        grants = fixture_grants(174, arcs, len(arcs))
        model = tree_from_grants(174, grants, len(arcs))
        if model.arcs != arcs or (leaves and leaves != terminal_leaves(model)):
            raise ValueError("the extracted matched tree disagrees with its fixture")
        snapshots[name] = (model, grants, leaves)
    return snapshots
