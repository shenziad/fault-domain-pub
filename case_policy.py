"""Derive the example access policy from a synthetic set of namespaced grants."""

import argparse
import json
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

from access import connected_domains
from topology import Overlaps


def permission_objects(n, leaves):
    """Generate the Role and RoleBinding objects for the controlled experiment."""
    connected_domains(n, leaves)
    return permissions_for_releases(n, ((0, i, 0) for i in range(1, leaves + 1)))


def permissions_for_releases(n, releases):
    """Give each release identity a source pair and a named destination signer."""
    api_group = "rbac.authorization.k8s.io"
    objects = []

    def grant(site, user, signers):
        metadata = {"name": user, "namespace": f"site-{site}"}
        objects.append({"apiVersion": f"{api_group}/v1", "kind": "Role", "metadata": metadata,
                        "rules": [{"apiGroups": ["apps"], "resources": ["deployments"],
                                   "resourceNames": [f"signer-{i}" for i in signers],
                                   "verbs": ["update", "patch"]}]})
        objects.append({"apiVersion": f"{api_group}/v1", "kind": "RoleBinding", "metadata": metadata,
                        "roleRef": {"apiGroup": api_group, "kind": "Role", "name": user},
                        "subjects": [{"apiGroup": api_group, "kind": "User", "name": user}]})

    for site in range(n // 3):
        grant(site, f"operations-{site}", range(3))
    for i, (source, destination, signer) in enumerate(releases, 1):
        grant(source, f"release-{i}", (0, 1))
        grant(destination, f"release-{i}", (signer,))
    return objects


def read_permissions(objects, n):
    """Read the additive update/patch grants in this fixture's object vocabulary."""
    signers = {(f"site-{i // 3}", f"signer-{i % 3}"): i for i in range(n)}
    roles = {(obj["metadata"]["namespace"], obj["metadata"]["name"]): obj["rules"]
             for obj in objects if obj["kind"] == "Role"}
    subjects = {}
    for binding in objects:
        if binding["kind"] != "RoleBinding":
            continue
        namespace = binding["metadata"]["namespace"]
        ref = binding["roleRef"]
        if ref["kind"] != "Role":
            raise ValueError("the fixture requires named roles")
        controlled = set()
        for rule in roles[namespace, ref["name"]]:
            if ("apps" in rule["apiGroups"] and "deployments" in rule["resources"]
                    and {"update", "patch"} & set(rule["verbs"])):
                controlled.update(signers[namespace, name] for name in rule["resourceNames"])
        for subject in binding["subjects"]:
            subjects.setdefault(subject["name"], set()).update(controlled)
    return {name: sorted(nodes) for name, nodes in subjects.items()}


def case_fixture(n, leaves):
    if leaves < 2:
        raise ValueError("the reference transition adds the second or a later release identity")
    after = permission_objects(n, leaves)
    before = permission_objects(n, leaves - 1)
    after_grants = read_permissions(after, n)
    before_grants = read_permissions(before, n)

    def forbidden(grants):
        domains = list(grants.values())
        return {tuple(sorted((*domain, j))) for domain in domains for j in range(n) if j not in domain}

    old_fours, new_fours = forbidden(before_grants), forbidden(after_grants)
    if {tuple(nodes) for nodes in after_grants.values()} != set(connected_domains(n, leaves)):
        raise ValueError("permissions disagree with the connected-domain policy")
    if {tuple(nodes) for nodes in before_grants.values()} != set(connected_domains(n, leaves - 1)):
        raise ValueError("permissions disagree with the policy before transition")
    withdrawn = (0, 1, 4, 3 * leaves)
    stable = (0, 1, 4, 5)
    if withdrawn not in new_fours - old_fours or stable in new_fours | old_fours:
        raise ValueError("unexpected status for the example quorums")
    return {"n": n, "leaves": leaves, "permission_objects": after, "control_by_subject": after_grants,
            "added_subject": f"release-{leaves}", "forbidden_fours_before": len(old_fours),
            "forbidden_fours_after": len(new_fours), "authorized_fours_after": comb(n, 4) - len(new_fours),
            "withdrawn_four_count": len(new_fours - old_fours),
            "withdrawn_quorum": list(withdrawn), "stable_quorum": list(stable)}


def check_all_quartets(record):
    """Independently enumerate quartets and test whether a subject controls three members."""
    n = record["n"]
    grants = [frozenset(nodes) for nodes in record["control_by_subject"].values()]
    denied = [group for group in (frozenset(four) for four in combinations(range(n), 4))
              if any(domain.issubset(group) for domain in grants)]
    if len(denied) != record["forbidden_fours_after"]:
        raise ValueError("permission-derived quartet counts disagree")
    if "forbidden_fours_by_signer" in record:
        appearances = [sum(i in group for group in denied) for i in range(n)]
        spans = Counter(str(len({i // 3 for i in group})) for group in denied)
        out_per_site = comb(n - 3, 4)
        after_loss = [out_per_site - sum(group.isdisjoint(range(start, start + 3)) for group in denied)
                      for start in range(0, n, 3)]
        if (appearances != record["forbidden_fours_by_signer"]
                or ("forbidden_fours_by_sites" in record and spans != record["forbidden_fours_by_sites"])
                or out_per_site != record["site_loss_quartets_per_site"]
                or after_loss != record["authorized_fours_after_site_loss"]):
            raise ValueError("permission-derived site-loss counts disagree")
    return len(denied)


def matched_fixture(n, edges):
    """Derive matched path and converging-star policies and site-outage counts."""
    if edges < 1 or n % 3 or n < 3 * (edges + 1):
        raise ValueError("the matched fixture needs one complete site per path vertex")
    topologies = {
        "path": tuple((i, i + 1) for i in range(edges)),
        "converging_star": tuple((i, 0) for i in range(1, edges + 1)),
    }
    layouts = {}
    for name, arcs in topologies.items():
        objects = permissions_for_releases(n, ((source, destination, 2) for source, destination in arcs))
        grants = read_permissions(objects, n)
        domains = {tuple(group) for group in grants.values()}
        if domains != {tuple(sorted(domain)) for domain in Overlaps(n, arcs).domains}:
            raise ValueError("permissions disagree with the matched-domain policy")
        quartets = {tuple(sorted((*domain, j))) for domain in domains for j in range(n) if j not in domain}
        appearances = [0] * n
        spans = Counter()
        denied_during_site_loss = [len(quartets)] * (n // 3)
        for group in quartets:
            for member in group:
                appearances[member] += 1
            sites = {member // 3 for member in group}
            spans[len(sites)] += 1
            for site in sites:
                denied_during_site_loss[site] -= 1
        expected = Counter({2: n // 3 * (n - 3) + 2 * edges, 3: edges * (n - 6)})
        if spans != expected:
            raise ValueError("quartet site counts disagree with the edge formula")
        record = {
            "n": n, "permission_objects": objects, "control_by_subject": grants,
            "forbidden_fours_after": len(quartets), "forbidden_fours_by_signer": appearances,
            "forbidden_fours_by_sites": {str(count): total for count, total in sorted(spans.items())},
            "site_loss_quartets_per_site": comb(n - 3, 4),
            "authorized_fours_after_site_loss": [comb(n - 3, 4) - count for count in denied_during_site_loss],
        }
        check_all_quartets(record)
        layouts[name] = record
    return {"participants": n, "added_domains": edges, "topologies": layouts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=48)
    parser.add_argument("--leaves", type=int, default=3)
    parser.add_argument("--matched", action="store_true", help="derive both matched topology policies")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.matched:
        record = matched_fixture(args.n, args.leaves)
    else:
        record = case_fixture(args.n, args.leaves)
        check_all_quartets(record)
    args.output.write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
