# Certificate map for local windows

Run the root-level independent geometry check and the explicit case enumerator.

```sh
export PYTHONPATH=.:research
python3 research/verify_r10_path_geometry_independent.py
python3 research/verify_r5_plane_cases.py --root . --output /tmp/r12-proof-cases.json
cmp /tmp/r12-proof-cases.json r12/proof-case-map.json
```

The profile indices below are zero-based and lexicographic in the respective cost class. The checked profiles, normalized incidence instances, weighted contradictions, and surviving width words are recorded in [proof-case-map.json](proof-case-map.json). The [geometric reductions](geometry-notes.tex) give the corresponding line and plane decisions before evaluating the rank sums.

| Claim | Certificate selection |
| --- | --- |
| Four sites, seven extras | `path_seven_extra_bounds.json` indices 3–6 and 9–13 on sites 0–2, and index 1 on sites 1–3. |
| Remaining profiles 7 and 8 | Common line exclusions `path_geometry_bounds.json` keys `common/7` and `common/8`. |
| Remaining profile 2 | `middle/2-equal`, `middle/2-three`, `middle/2-four`, with the adjacent-plane alternatives in the geometric reductions and the distinct-plane step in the manuscript. |
| Remaining profile 0 | `middle/0-three`, `outer/01`, `outer/11`, and `terminal/<left>:<x>:<y>` for the normalized terminal representatives. |
| Four sites, eight extras | The `eight_extra_exclusions_by_restriction` map records the three-site restrictions. The remaining exclusions use `eight_extra/<index>` and terminal families 1, 12 and 23 in `path_geometry_bounds.json`. The `plane_certificate_cases` map enumerates the geometry branches for these families. |
| Five-site equality and the four-edge lower bound | The width-window checks in `verify_r5_plane_cases.py` use the three surviving four-site profiles, the four-edge case exclusions, and the shared endpoint witnesses. The JSON output records the surviving four-edge profiles. |
| Single-edge, mask, and anchor inequalities | `r9_sparse_rank_certificates.json`, `r9_anchor_compression.json`, and the independently reconstructed homogeneous sums. |
| Construction for arbitrary path length | `verify_r9_path_interface.py` and `verify_r10_path_independent.py` check the two interface traces and the 131-state closure. The paper specifies the separate integer-minor bound for field transfer. |

The local lower-bound sums and the rank checks of projected construction matrices use different inputs and obligations.
