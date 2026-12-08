"""Verify the exact proofs and reported measurements without third-party packages."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from math import ceil, comb
from pathlib import Path
from statistics import median

from access import connected_domains, mask
from case_policy import case_fixture, check_all_quartets, matched_fixture
from certificate_table import table
from certificates import check, check_point, row_system
from connected import certify_layout, check_entropy_graph, local_connected, storage_bounds, two_symbol


ROOT = Path(__file__).resolve().parent
BUILDERS = {build.__name__: build for build in (two_symbol, local_connected)}


def load(path):
    return json.loads((ROOT / path).read_text())


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def verify_certificates():
    records = load("results/certificates.json")
    for record in records:
        check(record)
    for record in load("results/shannon_feasible.json"):
        check_point(record)

    proofs = {r["measure"]: r for r in records if r["proved"] == "1" and r["additional_inequalities"]}
    for name, gaps, weights, rows_used in (
        ("four_light_contradiction", [["zhang_yeung", 3, 8, 48, 4, 64]], (1,), 33),
        ("contradiction", [["ingleton", 1, 8, 4, 16, 34], ["ingleton", 8, 64, 1, 16, 34],
                           ["ingleton", 1, 64, 4, 8, 34]], (1, 2, 1), 39),
    ):
        proof = proofs[name]
        ordinary, _, _, _ = row_system(proof["case"], proof["n"], name)
        extra = {idx - len(ordinary): Fraction(w) for idx, w in proof["terms"] if idx >= len(ordinary)}
        require(proof["additional_inequalities"] == gaps and extra == dict(enumerate(weights)), name)
        require(len(proof["terms"]) == rows_used, f"term count in {name}")
        if name == "four_light_contradiction":
            cap_start = len(ordinary) - proof["n"]
            cap_weights = Counter()
            rhs = Fraction(0)
            for idx, raw_weight in proof["terms"]:
                if cap_start <= idx < len(ordinary):
                    weight = Fraction(raw_weight)
                    ((participant, _),), bound = ordinary[idx]
                    cap_weights[participant] += weight
                    rhs += weight * bound
            require(cap_weights == {1: 2, 2: 4, 16: 4, 32: 4} and rhs == -14,
                    "the manuscript's four-light bound must not use the three other caps")
    require(table(records) == (ROOT / "submission/certificate_data.tex").read_text(),
            "printed certificate table differs from the verified rows")
    print(f"Exact certificates and manuscript table verified ({len(records)} certificates)")


def verify_rank_records(full):
    for path in sorted((ROOT / "results/connected").glob("*.json")):
        record = load(path)
        n, k = record["n"], record["leaves"]
        domains = connected_domains(n, k)
        require(record["domains"] == [list(d) for d in domains], f"domains in {path.name}")
        require(record["bounds"] == storage_bounds(n, k), f"bounds in {path.name}")
        require(record["graph_edges_verified"] == check_entropy_graph(n, k), f"graph in {path.name}")
        for name, build in BUILDERS.items():
            scheme = build(n, k, int(record["prime"]), record["seed"])
            widths = list(map(len, scheme.rows))
            measured = record["layouts"][name]
            require((sum(widths), max(widths)) == (measured["symbols"], measured["max"]), path.name)
            if name == "local_connected":
                require(all(w == 1 for w in widths[3 * (k + 1):]), f"exterior width in {path.name}")
            if full or n <= 18:
                exact = certify_layout(scheme, domains, sample=record["sample_per_size"],
                                       seed=record["seed"], check_fives=n <= 15)
                require(exact == measured, f"rank counts for {name} in {path.name}")
        print(f"Ranks {'recomputed' if full or n <= 18 else 'sample metadata checked'}, n={n}, k={k}")


def timing_report(values):
    values = sorted(values)
    return {"n": len(values), "median_us": median(values) / 1000,
            "p95_us": values[ceil(0.95 * len(values)) - 1] / 1000}


def verify_exchange(row, src, dst, original, replacement, withdrawn):
    add = row["direction"] == "add"
    tightened = dst if add else src
    require(src.leakage(mask(original)) == dst.leakage(mask(replacement)) == 1
            and tightened.leakage(mask(withdrawn)) == 0, "transition ranks")
    widths, batch = list(map(len, dst.rows)), row["batch"]
    require((row["rows_per_participant"], row["symbols"], row["peak_symbols_per_key"])
            == (widths, sum(widths), max(widths)), "incorrect measured layout footprint")

    n = len(widths)
    n_sources = len(original)
    connections = n_sources * n
    header, tls_overhead, chunk = 20, 22, 16384
    payload = 32 * batch * sum(widths) * n_sources
    outgoing_records = n_sources * sum(ceil((header + 32 * batch * w) / chunk) for w in widths)
    counts = {"share_payload_bytes": payload, "plaintext_with_acks_bytes": payload + 2 * header * connections,
              "tls_to_recipients_bytes": payload + header * connections + tls_overhead * outgoing_records,
              "tls_ack_bytes": (header + tls_overhead) * connections}
    require(row["authenticated_connections"] == connections and row["common_handshake_bytes"] > 0,
            "missing connection or handshake count")
    require(row["same_public_key_checks"] == batch * (len(row["draws"]) + int(add)),
            "inconsistent number of signature checks")
    for field, value in counts.items():
        require(row[field] == value and all(draw[field] == value for draw in row["draws"]),
                f"incorrect record byte count for {field}")
    for field in ("distribution", "verification"):
        require(row[field] == timing_report(draw[field + "_ns"] for draw in row["draws"]),
                f"incorrect timing summary for {field}")


def verify_transport(record):
    n, k, seed = (record[field] for field in ("n", "leaves", "seed"))
    require(record["tls"] == "TLS 1.3", "unexpected TLS version")
    forbidden = (n // 3 + k) * (n - 3) - comb(k + 1, 2)
    require(record["forbidden_fours"] == forbidden and record["authorized_fours"] == comb(n, 4) - forbidden,
            "transport policy counts")
    withdrawn, stable = (0, 1, 4, 3 * k), (0, 1, 4, 5)
    cells = {}
    for row in record["records"]:
        add = row["direction"] == "add"
        require(add or row["direction"] == "remove", "unexpected transition")
        before, after = (k - 1, k) if add else (k, k - 1)
        original, replacement = (withdrawn, stable) if add else (stable, withdrawn)
        require((tuple(row["old_quorum"]), tuple(row["new_quorum"])) == (original, replacement),
                "quorums differ from the permission transition")
        build = BUILDERS[row["layout"]]
        src, dst = build(n, before, seed=seed), build(n, after, seed=seed + 31)
        verify_exchange(row, src, dst, original, replacement, withdrawn)
        batch = row["batch"]
        cells[row["direction"], batch, row["layout"]] = row
    for direction, batch, _ in cells:
        first = cells[direction, batch, "two_symbol"]
        second = cells[direction, batch, "local_connected"]
        require(first["common_handshake_bytes"] == second["common_handshake_bytes"], "unequal setup costs")
    return cells


def verify_paper_table():
    tex = (ROOT / "submission/transport_details.tex").read_text()
    for n, name in ((48, "n48_k3_tls_destination.json"), (96, "n96_k6_tls_destination_sample.json")):
        record = load(f"results/tls-connected-{n}.json")
        matrix_check = load(f"results/connected/{name}")
        require(record["transport"] == "tcp", "paper uses TCP samples")
        require((matrix_check["n"], matrix_check["leaves"], matrix_check["seed"])
                == (n, record["leaves"], record["seed"] + 31), "rank checks must cover the benchmark destination matrix")
        for (direction, batch, label), row in verify_transport(record).items():
            if direction == "remove":
                continue
            checked = matrix_check["layouts"][label]
            require(checked["symbols"] == row["symbols"] and checked["forbidden_checked"] >= record["forbidden_fours"],
                    "inconsistent rank checks for the benchmark destination")
            name = "two symbols" if label == "two_symbol" else "localized"
            total = row["tls_to_recipients_bytes"] + row["tls_ack_bytes"]
            dist = row["distribution"]
            line = (f"$({n},{record['leaves']})$ {name} & {batch} & {row['symbols']} & {total:,} & "
                    f"{dist['median_us'] / 1000:.2f} & {dist['p95_us'] / 1000:.2f}")
            require(line in tex, f"missing measurement in manuscript: {line}")
        print(f"TCP record accounting and manuscript table verified, n={n}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="re-run the larger exhaustive and sampled rank tests")
    parser.add_argument("--transport-result", type=Path, help="optionally verify a newly measured run")
    args = parser.parse_args()
    verify_certificates()
    verify_rank_records(args.full)
    example = load("results/case-policy-48.json")
    require(example == case_fixture(48, 3), "permission fixture differs from its generator")
    print(f"Permission fixture and all quartets checked ({check_all_quartets(example)} forbidden)")
    require(load("results/case-policy-matched-48.json") == matched_fixture(48, 3),
            "matched permissions or site-loss counts differ from the exhaustive audit")
    print("Matched permission fixtures and site-loss counts verified")
    verify_paper_table()
    if args.transport_result:
        verify_transport(json.loads(args.transport_result.read_text()))
        print("Additional transport record verified")


if __name__ == "__main__":
    main()
