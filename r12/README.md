# R12 preprint reproduction artifact

This directory accompanies *The Cost of Overlap: Exact Storage in Linear Secret Sharing for Fault-Domain Policies*. It adds the matched-tree field matrices, branching-tree deployment traces, stronger path comparator, capacity and scale checks, and editable draw.io figures. The root of this repository retains the proof inputs and original path-deployment replay on which R12 also relies.

From the repository root, use Python 3.10 or later, Bash, and libsodium with Ristretto255 for the signing controls.

```sh
sha256sum -c --quiet SHA256SUMS
(cd r12 && sha256sum -c --quiet SHA256SUMS)
bash verify.sh proof
bash verify.sh deployment
python3 r12/replay.py
python3 r12/replay.py --full-construction
```

The last command reruns the six matched-tree matrix rank audits. Numerical comparisons ignore machine-dependent timing samples and compare the field matrices, coverage and storage. The shorter command verifies the saved matrix digests, the supplementary deployment traces, and the explicit incidence-case certificate map. Both replay paths use a temporary workspace so the archived sources and data stay usable.

| Result | Location |
| --- | --- |
| Short-window lower bounds | [Certificate map](certificate-map.md), [explicit audit output](proof-case-map.json), and the root rank inputs |
| Stronger same-policy path baseline, exterior-width sensitivity and scale | [Path results](results/r11-supplement-20261208) |
| Small and degree-matched tree fixtures | [Offline tree results](results/r11-tree-offline-20261208) |
| Branching-tree permission extraction and same-key redistribution | [48-signer run](results/r11-tree-reconfiguration-20261209) |
| Degree-matched field constructions and timing | [Six matrices and paired bounds](results/r11-matched-tree-construction-20261209) |
| Editable and exported illustrations | [draw.io and PDF files](figures) |

The archived traces use disposable test keys in a single-host kind cluster. They contain policy snapshots, matrix fingerprints and aggregate counters. Model and deployment statements use the honest-execution, passive-observation and timely-erasure assumptions in the paper.

## Figure sources

The `.drawio` files use native editable cells. The matching PDF files were exported using draw.io Desktop. To regenerate the XML geometry, copy `make_figures.py` alongside the `figures/` directory and run it with Python. To re-export after editing, use draw.io Desktop's export command or open the file in draw.io and export a cropped PDF.
