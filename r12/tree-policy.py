"""Policy module installed in a separate, 48-signer tree deployment workspace."""

from functools import lru_cache

from experiments.tree_reconfiguration.policy import (
    SMALL_RELEASES, terminal_leaves, tree_from_grants, tree_layout,
)

from .path_policy import (CONTROL, ROOT, SCOPE, SEED, SIGNERS, SITES, SOURCE, STAGES, SUBJECTS,
                          deployment, digest, forbidden_fours, host, layout_from_wire,
                          layout_wire, namespace, order_ranks, order_witness, summary)


RELEASES = SMALL_RELEASES
DEFAULT_LAYOUTS = ("ordinary", "discounted")
LAYOUTS = DEFAULT_LAYOUTS


def path_from_grants(grants):
    """Provide the runner's policy input by extracting a certified tree epoch."""
    model = tree_from_grants(SIGNERS, grants, len(RELEASES))
    k = len(model.arcs)
    if k not in STAGES or model.arcs != RELEASES[:k]:
        raise ValueError("the effective RBAC graph does not match a verified tree epoch")
    return model


@lru_cache(maxsize=16)
def layout_for(method, model):
    if method not in LAYOUTS:
        raise ValueError("unknown tree layout")
    selected = terminal_leaves(model) if method == "discounted" else frozenset()
    return tree_layout(model, selected, seed=SEED)
