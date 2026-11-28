# Public M31 known-log signed-pair meet-in-the-middle

The first panel's source and protocol were frozen at `87b030e4f` before timed
outcomes. The program takes only public Q coordinates and a basis seed. It
constructs a target-independent known-log basis, builds the existing exact
signed-pair index, tests `Q+[j]G`, and derives a scalar from a four-term
witness. This is a known meet-in-the-middle construction with chosen basis
logarithms; it does not implement index calculus's unknown-log relation
collection. The comparison charges basis generation, index construction,
search, answer verification and process exit in each fresh arm. Compilation
precedes the clocks. [pcc:unverified]

All 45 timed arms and both fixed admissions completed. `verify.py` independently
regenerated each basis from its seed and replayed the 32 known-log witness
payloads with Python affine group operations. It also checked all 47 public
answers and the scalar agreement among B195, B256 and archived rho in every
target/seed block. No arm failed, timed out or returned bounded unknown.
`MANIFEST.json`, `ADMISSION.jsonl`, `RAW.jsonl` and `SUMMARY.json` retain
source/binary hashes, schedule, process output, failures and all ratios.
[pcc:unverified]

| Metric | B195 | B256 | Archived rho |
| --- | ---: | ---: | ---: |
| Median charged wall | 5.124 ms | 5.042 ms | 15.143 ms |
| Median child CPU | 3.672 ms | 3.611 ms | 13.136 ms |
| Median internal basis generation | 0.165 ms | 0.217 ms | — |
| Median internal pair-index build | 0.839 ms | 1.372 ms | — |
| Median internal full solve | 1.850 ms | 1.812 ms | — |
| Median shift j | 1 | 0 | — |
| Maximum observed shift j | 4 | 0 | — |
| Median paired rho/candidate wall | 2.530 | 2.589 | 1.000 |
| Median paired rho/candidate CPU | 2.939 | 2.953 | 1.000 |
| Candidate wins versus rho, wall / CPU | 14/15 / 14/15 | 15/15 / 14/15 | — |

Both candidates passed the frozen first-panel rule of at least 2.0 median
paired wall and CPU ratios and 12/15 wins on both. B256 has the larger median
paired wall ratio and is the prespecified selection for independent-seed
confirmation. The largest rho/B256 wall ratio was 35.544 in one block; it is
retained, and the conclusion uses the median of all 15 paired ratios rather
than removing or replacing it. The archived rho implementation is a specific
comparator, not a lower bound or a strongest-known reference. The result has
local producer standing only and requires fresh-seed confirmation plus a
Lean proof of the payload identity before a broader performance claim.
[pcc:unverified]
