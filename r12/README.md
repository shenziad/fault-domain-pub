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

[Open all ten diagrams](figures/R12-figures.drawio) in draw.io Desktop, or choose one of the individual files below. Each page separates the labels from the geometry. Hide the **Labels** layer to inspect the drawing without text. Keep the **Print area** layer to preserve the margins. The combined document and the individual files are separate copies.

| Figure | Editable source | Vector PDF |
| --- | --- | --- |
| 1 | [Domain membership and recovery](figures/overview.drawio) | [PDF](figures/overview.pdf) |
| 2 | [Mask cancellation](figures/masks.drawio) | [PDF](figures/masks.pdf) |
| 3 | [Mixed recovery](figures/components.drawio) | [PDF](figures/components.pdf) |
| 4 | [Path windows](figures/path.drawio) | [PDF](figures/path.pdf) |
| 5 | [Degree-matched trees](figures/trees.drawio) | [PDF](figures/trees.pdf) |
| 6 | [Bounds and realized storage](figures/matched-costs.drawio) | [PDF](figures/matched-costs.pdf) |
| 7 | [Path storage](figures/storage.drawio) | [PDF](figures/storage.pdf) |
| 8 | [Redistribution](figures/transfer.drawio) | [PDF](figures/transfer.pdf) |
| 9 | [Activation order](figures/timeline.drawio) | [PDF](figures/timeline.pdf) |
| 10 | [Vector frontier](figures/frontier.drawio) | [PDF](figures/frontier.pdf) |

Figure 5 draws both 56-site cores from the archived 174-signer matrices. The solid bars in Figure 6 give lower bounds on the gap between optima. The hatched bars compare the two instantiated layouts. Figures 7 and 8 use the original 48-signer path experiment.

From the repository root, verify the editable XML without writing files, then optionally rebuild a separate copy.

```sh
python3 r12/make_figures.py --check
python3 r12/make_figures.py --output rebuilt-figures
```

The script uses the Python standard library and the data in this checkout. Running without options rewrites the draw.io files in `r12/figures/`. To export an edited diagram, use a cropped vector PDF. The supplied PDFs were exported with draw.io Desktop 32.8.0 using Arial and Times New Roman, then converted to PDF 1.5 with Ghostscript 10.02.1. For example, after generating the separate copy, export Figure 1 with these commands.

```sh
drawio --export --format pdf --crop --border 2 --output rebuilt-figures/raw.pdf rebuilt-figures/overview.drawio
gs -q -dSAFER -dBATCH -dNOPAUSE -sDEVICE=pdfwrite -dAutoRotatePages=/None -dCompatibilityLevel=1.5 -dEmbedAllFonts=true -dSubsetFonts=true -sOutputFile=rebuilt-figures/overview.pdf rebuilt-figures/raw.pdf
```

The XML check is byte-for-byte. PDF export metadata, fonts and tool versions can affect the resulting PDF bytes. The PDF hashes in `SHA256SUMS` identify the files supplied with this revision.
