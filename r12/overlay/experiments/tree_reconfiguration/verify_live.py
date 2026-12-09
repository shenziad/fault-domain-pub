"""Match a completed 48-signer RBAC tree run against the offline matrix audit."""

import argparse
import json
from pathlib import Path

from experiments.policy_reconfiguration.audit import read_records, summarize, verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("offline_audit", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = read_records(args.log)
    _, rows = verify(records)
    checks = {(item["edges"], item["layout"]): item["matrix_sha256"]
              for item in json.loads(args.offline_audit.read_text())["matrix_audits"]
              if item["fixture"].startswith("fork-")}
    for row in rows:
        if row["matrix_sha256"] != checks[row["edges"], row["layout"]]:
            raise ValueError("the installed matrix did not match the offline tree audit")
    result = summarize(records, rows)
    result["matched_offline_tree_matrices"] = len(rows)
    result["signatures_verified_under_original_public_keys"] = sum(row["keys_verified"] for row in rows)
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
