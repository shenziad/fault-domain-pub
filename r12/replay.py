"""Replay R12 results without modifying the archived root artifact."""
import argparse
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent


def equal(got, expected):
    if got.read_bytes() != expected.read_bytes():
        raise ValueError(f"archive mismatch at {expected.name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-construction", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="odss-r12-") as name:
        work = Path(name) / "work"
        shutil.copytree(HERE.parent, work, ignore=shutil.ignore_patterns(".git", "r12", "__pycache__"))
        shutil.copytree(HERE / "overlay", work, dirs_exist_ok=True)
        shutil.copytree(HERE / "results", work / "results", dirs_exist_ok=True)
        env = {**os.environ, "PYTHONPATH": f"{work}:{work/'research'}", "PYTHONDONTWRITEBYTECODE": "1"}
        temp = Path(name)

        def run(*args):
            subprocess.run([sys.executable, *map(str, args)], cwd=work, env=env, check=True)

        run("research/verify_r5_plane_cases.py", "--root", work, "--output", temp / "cases.json")
        equal(temp / "cases.json", HERE / "proof-case-map.json")
        path = work / "results/r11-supplement-20261208"
        run("-m", "experiments.policy_reconfiguration.audit", path / "full.jsonl", "--summary", temp / "path.json")
        equal(temp / "path.json", path / "summary.json")
        run("-m", "experiments.policy_reconfiguration.supplement_summary", path / "full.jsonl",
            "--output", temp / "path-effects.json")
        equal(temp / "path-effects.json", path / "supplement-summary.json")
        matrices = work / "results/r11-matched-tree-construction-20261209"
        run("-c", """
import gzip,json,sys
from pathlib import Path
from experiments.policy_reconfiguration.policy import digest,layout_from_wire
p=Path(sys.argv[1])
cases=json.loads((p/'summary.json').read_text())['instances']
for case in cases:
    for row in case['trees'].values():
        content=json.loads(gzip.decompress((p/row['matrix_file']).read_bytes()))
        a=layout_from_wire(content)
        assert digest(a)==row['matrix_sha256']
        assert sum(map(len,a.rows))==row['instantiated_layout_symbols']
print('Verified six materialized field matrices.')
""", matrices)
        if args.full_construction:
            run("-m", "experiments.tree_reconfiguration.matched_construction", "--output",
                temp / "matched", "--repetitions", 1)
            def normalize(file):
                cases = json.loads(file.read_text())["instances"]
                for case in cases:
                    for row in case["trees"].values():
                        row.pop("generation")
                        row["rank_audit"].pop("seconds")
                return cases
            if normalize(matrices / "summary.json") != normalize(temp / "matched/summary.json"):
                raise ValueError("matched-tree replay differs")
        policy = work / "experiments/policy_reconfiguration/policy.py"
        shutil.copyfile(policy, policy.with_name("path_policy.py"))
        shutil.copyfile(HERE / "tree-policy.py", policy)
        tree = work / "results/r11-tree-reconfiguration-20261209"
        offline = work / "results/r11-tree-offline-20261208/audit.json"
        run("-m", "experiments.tree_reconfiguration.verify_live", tree / "full.jsonl", offline,
            "--output", temp / "tree.json")
        equal(temp / "tree.json", tree / "tree-summary.json")
        run("-m", "experiments.policy_reconfiguration.audit", tree / "full.jsonl",
            "--summary", temp / "tree-replay.json")
        equal(temp / "tree-replay.json", tree / "replay-summary.json")
        run(tree / "summarize_pairs.py", tree / "full.jsonl", "--output", temp / "tree-paired.json")
        equal(temp / "tree-paired.json", tree / "paired-summary.json")
        print("R12 certificate and deployment replay passed.")


if __name__ == "__main__":
    main()
