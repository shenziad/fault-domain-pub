"""Print the exact row multisets used in the two infeasibility proofs."""

import argparse
import json
from pathlib import Path

from certificates import check, row_system


def certificate_rows(records, name):
    record = next(item for item in records if item["measure"] == name)
    check(record)
    equations, _, _, _ = row_system(record["case"], record["n"], name)
    expanded = []
    for index, weight in record["terms"]:
        if index >= len(equations):
            continue
        terms, rhs = equations[index]
        plus = sorted(group for group, sign in terms if group and sign == 1)
        minus = sorted(group for group, sign in terms if group and sign == -1)
        if any(abs(sign) != 1 for _, sign in terms):
            raise ValueError("ordinary row is not represented by two unit multisets")
        expanded.append((weight, ",".join(map(str, plus)) or "-", ",".join(map(str, minus)) or "-", str(rhs)))
    return expanded


def table(records):
    left = certificate_rows(records, "four_light_contradiction")
    right = certificate_rows(records, "contradiction")
    lines = [r"\begin{tabular}{@{}r r r r@{\qquad}r r r r@{}}", r"\toprule",
             r"\multicolumn{4}{c}{Entropy certificate} & \multicolumn{4}{c}{Rank certificate}\\",
             r"$w$ & $P$ & $N$ & $b$ & $w$ & $P$ & $N$ & $b$\\", r"\midrule"]
    for i in range(max(len(left), len(right))):
        a = left[i] if i < len(left) else ("",) * 4
        b = right[i] if i < len(right) else ("",) * 4
        lines.append(" & ".join((*a, *b)) + r"\\")
    lines.extend((r"\bottomrule", r"\end{tabular}"))
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("results/certificates.json"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(table(json.loads(args.input.read_text())))


if __name__ == "__main__":
    main()
