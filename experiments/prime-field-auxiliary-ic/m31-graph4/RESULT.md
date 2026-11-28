# Frozen shifted four-term graph comparison

Source and protocol were frozen at `987cec506` before measurement. `MANIFEST.json` records exact source, fixture, control and binary hashes. The raw 90-arm JSONL stream has SHA-256 `a42d8348f2e2fa456f01f255cc0f857458952350541c851df29b32108199f34e`; `RAW.jsonl.gz` is a deterministic, lossless gzip of that stream, SHA-256 `290463f5524778bf10a2ddf0cfdbe0faa0e5b05df4669e5bbd25040e8e9480f1`. Five frozen public M31 targets × three seeds × six fresh-process arms completed without timeout, error or replacement. Every reported scalar passed independent Python generator multiplication, and every seed row in all 45 shifted runs and 15 grouped runs passed independent Python affine replay. All shifted seed rows had nonzero generator coefficients and four signed terms.

Median fresh-process times in milliseconds. Wall includes process startup, setup, collection, elimination, certificate replay, JSON parse and independent scalar verification. Child CPU covers the worker process only. Independent seed-row replay was performed after the timed fields. Compilation and frozen fixture loading were outside the clocks.

| Arm | Wall | Child CPU | Median indexed queries | Seed rows |
| --- | ---: | ---: | ---: | ---: |
| Shifted graph4 B160, 4 roots | 9.002 | 7.466 | 11 | 156 |
| Shifted graph4 B192, 4 roots | 8.476 | 5.719 | 5 | 188 |
| Shifted graph4 B224, 4 roots | 8.251 | 6.188 | 4 | 220 |
| Grouped m2 B384 | 8.761 | 6.399 | 13,269 | 383 |
| Archived C++ rho | 12.401 | 10.450 | — | — |
| Batched BSGS | 5.010 | 3.358 | — | — |

Median **paired control/candidate** ratios and candidate win counts across the 15 matched target-seed blocks:

| Candidate | Control | Wall ratio | Wall wins | CPU ratio | CPU wins |
| --- | --- | ---: | ---: | ---: | ---: |
| B160 | Grouped m2 | 1.000 | 7/15 | 0.873 | 6/15 |
| B160 | Rho | 1.316 | 9/15 | 1.205 | 9/15 |
| B160 | BSGS | 0.585 | 1/15 | 0.462 | 0/15 |
| B192 | Grouped m2 | 1.093 | 10/15 | 1.103 | 10/15 |
| B192 | Rho | 1.764 | 12/15 | 1.927 | 12/15 |
| B192 | BSGS | 0.571 | 1/15 | 0.543 | 0/15 |
| B224 | Grouped m2 | 1.103 | 10/15 | 1.053 | 9/15 |
| B224 | Rho | 1.628 | 13/15 | 1.774 | 13/15 |
| B224 | BSGS | 0.598 | 1/15 | 0.543 | 0/15 |

B192 and B224 clear the frozen rho comparison but fail the grouped m2 and BSGS gates. The strongest known control remains faster on both clocks. The unshifted graph4 pilot showed severe pair-sum collisions at low root count; independent generator shifts reduced collisions to a median of zero at B192, but they also make this construction approach known-shift meet-in-the-middle. The frozen run therefore supports a local constant-factor collector result against rho, not a novel index-calculus performance breakthrough.

The measured B192 internal median was 3.883 ms from worker entry to report preparation: 0.200 ms basis construction, 0.776 ms pair index, 2.689 ms online work and 0.139 ms extra certificate replay (medians need not add exactly). Its online phase generated a median 244,736 candidates. A pair-index micro-optimization would have to overcome both that cost and the still-faster BSGS worker to change the end-to-end conclusion. A new proof obligation would also be needed to distinguish any future shifted-graph gain from a conventional meet-in-the-middle implementation; timing arithmetic cannot settle that question.
