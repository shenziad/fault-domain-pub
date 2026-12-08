"""Check the permission-change timeline against the archived sharing matrices."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from access import mask, qualified
from linear import basis
from topology import Overlaps
from transport_four_edge import ARCS, QUORUM, WITHDRAWN, configure
from verify_internal_review import audited_transition, evaluate_form


ARCHIVE = Path(__file__).with_name("results") / "tls-four-edge-48.json"
BEFORE_GRANT = WITHDRAWN[:2] + WITHDRAWN[3:]


def view_ranks(rows, secret, p):
    visible = len(basis(rows, p))
    augmented = len(basis((*rows, secret), p))
    return {"visible_rank": visible, "rank_with_target": augmented,
            "recovers_key": visible == augmented}


def check_layout(old, new, old_plan):
    exposures = {"before_grant": (BEFORE_GRANT, (0, 0)),
                 "after_grant": (WITHDRAWN, (1, 0)),
                 "migration_quorum": (QUORUM, (1, 1))}
    leakage = {}
    for name, (group, expected) in exposures.items():
        leakage[name] = [old.leakage(mask(group)), new.leakage(mask(group))]
        if leakage[name] != list(expected):
            raise ValueError(f"the archived share views differ for {name}")

    old_width = len(old.targets[0])
    variables = old_width + len(old_plan) * (len(new.targets[0]) - 1)
    initial = tuple(tuple(int(i == j) for j in range(variables)) for i in range(old_width))
    secret = evaluate_form(old.targets[0], initial)
    installed, transition_view, used = audited_transition(
        initial, old, new, old_plan, BEFORE_GRANT, variables, old_width
    )
    if used != variables or evaluate_form(new.targets[0], installed) != secret:
        raise ValueError("the audited redistribution did not preserve the target")

    # The transition view already includes the initial and installed shares of B.
    final_view = tuple(evaluate_form(row, installed) for row in new.group_rows(mask(WITHDRAWN)))
    safe = (*transition_view, *final_view)
    old_when_activated_early = tuple(
        evaluate_form(row, initial) for row in old.group_rows(mask(WITHDRAWN))
    )
    safe_ranks = view_ranks(safe, secret, old.p)
    early_ranks = view_ranks((*safe, *old_when_activated_early), secret, old.p)
    if safe_ranks["recovers_key"] or not early_ranks["recovers_key"]:
        raise ValueError("the full transcript rank disagrees with the timeline")
    return {"leakage_symbols_by_epoch": leakage,
            "joint_views": {"install_erase_activate": safe_ranks,
                            "install_activate_before_erasure": early_ranks}}


def check_timeline():
    record = json.loads(ARCHIVE.read_text())
    n, seed = record["participants"], record["seed"]
    old_domains, new_domains = (tuple(map(mask, Overlaps(n, arcs).domains))
                                for arcs in (ARCS[:-1], ARCS))
    cases = ((BEFORE_GRANT, (False, False)), (WITHDRAWN, (True, False)), (QUORUM, (True, True)))
    for group, expected in cases:
        if tuple(qualified(mask(group), domains) for domains in (old_domains, new_domains)) != expected:
            raise ValueError(f"the policy disagrees on coalition {group}")
    quartets = map(mask, combinations(range(n), 4))
    withdrawn = sum(qualified(group, old_domains) and not qualified(group, new_domains)
                    for group in quartets)
    if withdrawn != 44 or withdrawn != record["withdrawn_quartets"]:
        raise ValueError("the policy no longer withdraws 44 quartets")

    return {"participants": n, "seed": seed, "added_arc": ARCS[-1],
            "withdrawn_quartets": withdrawn, "migration_quorum": QUORUM,
            "before_grant_observer": BEFORE_GRANT, "after_grant_observer": WITHDRAWN,
            "epoch_unions": {"install_erase_activate": [BEFORE_GRANT, WITHDRAWN],
                             "install_activate_before_erasure": [WITHDRAWN, WITHDRAWN]},
            "layouts": {name: check_layout(old, new, old_plan)
                        for name, (old, new, old_plan, _) in configure(n, seed).items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(check_timeline(), indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
