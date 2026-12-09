"""Map effective named Kubernetes grants to the artifact's path layouts."""

import hashlib
import json
import os
import re
from functools import lru_cache
from math import comb
from pathlib import Path

from access import mask
from connected_separation import rootward_layout
from constructions import disjoint, make_sharing
from four_edge_path import four_edge_path_layout
from linear import RISTRETTO_ORDER as L, Sharing
from path_integer_core import embed_path_core
from research.verify_repeated_path_layout import project_path, read_lifts
from topology import Overlaps, directed_path_three_layout, partition_conjunction, path_sites
from verify_internal_review import audited_transition, evaluate_form
from verify_permission_timeline import view_ranks


ROOT = Path(__file__).resolve().parents[2]
SITES = 16
SIGNERS = SITES * 3
SCOPE = os.environ.get("ODSS_EXPERIMENT_SCOPE", "odss")
if not re.fullmatch(r"[a-z](?:[a-z0-9-]{0,18}[a-z0-9])?", SCOPE):
    raise ValueError("ODSS_EXPERIMENT_SCOPE must be a DNS label of at most 20 characters")
CONTROL = f"{SCOPE}-control"
STAGES = (0, 4, 8, 12)
SOURCE = (0, 1, 3, 4)
# Reordering the touched sites exercises the API-to-matrix signer mapping on every run.
TREATMENT_SITES = (2, 0, 6, 1, 4, 9, 3, 5, 7, 11, 8, 12, 10)
RELEASES = tuple(zip(TREATMENT_SITES, TREATMENT_SITES[1:]))
SUBJECTS = (*(f"ops-{site}" for site in range(SITES)), *(f"release-{i}" for i in range(1, 13)))
DEFAULT_LAYOUTS = ("affine", "exact")
LAYOUTS = (*DEFAULT_LAYOUTS, "rootward", "peak2")
SEED = 71


def namespace(site, preview=False):
    return f"{SCOPE}-{'preview' if preview else 'site'}-{site}"


def deployment(signer):
    return f"signer-{signer % 3}"


def host(signer):
    return f"{deployment(signer)}.{namespace(signer // 3)}.svc.cluster.local"


def path_from_grants(grants):
    """Accept only the scoped policy for which the experiment has certified layouts."""
    if set(grants) != set(SUBJECTS):
        raise ValueError("the review did not cover the declared identities")
    domains = set()
    for who, group in grants.items():
        group = tuple(sorted(group))
        if who.startswith("ops-"):
            first = 3 * int(who.removeprefix("ops-"))
            if group != (first, first + 1, first + 2):
                raise ValueError(f"unexpected operations grant for {who}")
        if group:
            if len(group) != 3 or len(set(group)) != 3:
                raise ValueError(f"unsupported fault domain for {who}")
            if group in domains:
                raise ValueError(f"unexpected duplicate fault domain for {who}")
            domains.add(group)
    originals = {tuple(range(3 * site, 3 * site + 3)) for site in range(SITES)}
    arcs = []
    for domain in sorted(domains - originals):
        pair = tuple(i for i in domain if i % 3 != 2)
        anchor = tuple(i for i in domain if i % 3 == 2)
        if len(pair) != 2 or len(anchor) != 1 or pair[0] // 3 != pair[1] // 3:
            raise ValueError("unsupported release grant geometry")
        arcs.append((pair[0] // 3, anchor[0] // 3))
    model = Overlaps(SIGNERS, tuple(arcs))
    if model.arcs:
        order = path_sites(model)
        model = Overlaps(SIGNERS, tuple(zip(order, order[1:])))
    if set(map(tuple, map(sorted, model.domains))) != domains or len(model.arcs) not in STAGES:
        raise ValueError("the extracted policy has no configured exact path layout")
    return model


def forbidden_fours(model):
    return {mask((*domain, i)) for domain in model.domains for i in range(SIGNERS) if i not in domain}


def summary(model):
    denied = len(forbidden_fours(model))
    allowed = comb(SIGNERS, 4) - denied
    return {"arcs": model.arcs, "domains": model.domains, "forbidden_four": denied,
            "authorized_four": allowed,
            "shamir_4_false_accepts": denied, "shamir_5_false_rejects": allowed}


@lru_cache
def layout_for(method, model):
    k = len(model.arcs)
    if method not in LAYOUTS:
        raise ValueError("unknown layout")
    if k == 0:
        return disjoint(SIGNERS, seed=SEED)
    if method == "affine":
        layout = directed_path_three_layout(model, seed=SEED)
    elif method == "rootward":
        layout = rootward_layout(model, (path_sites(model)[0],), seed=SEED)
    elif method == "peak2":
        layout = partition_conjunction(model, seed=SEED)
    elif k == 4:
        layout = four_edge_path_layout(model, seed=SEED)
    elif k == 8:
        file = ROOT / "results/path_seven_eight_edge_20261202.json"
        core = json.loads(file.read_text())["eight_edge"]
        layout = embed_path_core(model, core["core_rows"], core["target"], L, SEED)
    elif k == 12:
        _, canonical = project_path(ROOT, read_lifts(ROOT), k, SIGNERS, L, SEED)
        order = (*path_sites(model), *sorted(set(range(SITES)) - model.touched))
        rows = [None] * SIGNERS
        for canonical_site, site in enumerate(order):
            rows[3 * site:3 * site + 3] = canonical.rows[3 * canonical_site:3 * canonical_site + 3]
        layout = make_sharing(L, canonical.targets[0], rows)
    else:
        raise ValueError("the path is outside the experiment stages")
    widths = tuple(map(len, layout.rows))
    expected = {
        "affine": SIGNERS + 6*k + 4,
        "rootward": SIGNERS + 6*k + 2,
        "exact": SIGNERS + 5*k + 4,
        "peak2": 2*SIGNERS,
    }
    peak, exterior = (2, 2) if method == "peak2" else (3, 1)
    if sum(widths) != expected[method] or max(widths) != peak:
        raise ValueError("constructed layout has unexpected storage")
    if any(width != exterior for i, width in enumerate(widths) if i // 3 not in model.touched):
        raise ValueError("an exterior signer has the wrong share width")
    return layout


def layout_wire(layout):
    return {"target": layout.targets[0], "rows": layout.rows}


def layout_from_wire(data):
    return Sharing(L, (tuple(data["target"]),), tuple(
        tuple(tuple(row) for row in holder) for holder in data["rows"]))


def digest(layout):
    return hashlib.sha256(json.dumps(layout_wire(layout), separators=(",", ":")).encode()).hexdigest()


def order_witness(old_model, new_model):
    """Choose a newly barred quartet with the additional signer outside the path."""
    new_domain = sorted(set(new_model.extra_domains) - set(old_model.extra_domains))[-1]
    observer = max(i for i in range(SIGNERS) if i // 3 not in new_model.touched)
    after = tuple(sorted((*new_domain, observer)))
    if not mask(after) in forbidden_fours(new_model) - forbidden_fours(old_model):
        raise ValueError("the observation witness is not newly barred")
    return (observer,), after


def order_ranks(old, new, old_plan, before, after):
    """Replay joint views in formal coordinates, using hypothetical test exposure only."""
    start = len(old.targets[0])
    variables = start + len(old_plan) * (len(new.targets[0]) - 1)
    state = tuple(tuple(int(i == j) for j in range(variables)) for i in range(start))
    target = evaluate_form(old.targets[0], state)
    installed, transition, used = audited_transition(state, old, new, old_plan, before, variables, start)
    if used != variables or evaluate_form(new.targets[0], installed) != target:
        raise ValueError("the transcript changed the key target")
    new_view = tuple(evaluate_form(row, installed) for row in new.group_rows(mask(after)))
    old_view = tuple(evaluate_form(row, state) for row in old.group_rows(mask(after)))
    safe = (*transition, *new_view)
    result = {"safe": view_ranks(safe, target, L), "early": view_ranks((*safe, *old_view), target, L)}
    if result["safe"]["recovers_key"] or not result["early"]["recovers_key"]:
        raise ValueError("unexpected joint observation ranks")
    return {"before": before, "after": after, **result}
