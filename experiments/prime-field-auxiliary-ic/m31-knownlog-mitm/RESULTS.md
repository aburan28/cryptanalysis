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

## Fresh-seed confirmation

`CONFIRM_PROTOCOL.md` froze three new basis seeds, the same five public
targets and unchanged 2.0 paired wall/CPU plus 12/15 win gates before the
confirmation ran. `knownlog.rs` matched the first panel's source hash
byte-for-byte. All 30 fresh-process B256/rho arms completed. The independent
`confirm_verify.py` replayed all 15 B256 bases and exact signed witnesses and
checked all 30 public answers; each matched pair recovered the same scalar.
There were no failures, timeouts or bounded-unknown outcomes. [pcc:unverified]

| Confirmation metric | B256 | Archived rho |
| --- | ---: | ---: |
| Median charged wall | 5.681 ms | 12.722 ms |
| Median child CPU | 4.346 ms | 10.429 ms |
| Median internal B256 full solve | 2.552 ms | — |
| Median / maximum shift j | 0 / 2 | — |
| Median paired rho/B256 wall | 2.075 | 1.000 |
| Median paired rho/B256 CPU | 2.338 | 1.000 |
| B256 wins, wall / CPU | 14/15 / 15/15 | — |

The independent-seed panel passed the unchanged local gate, narrowly on the
wall median. One wall loss, rho/B256 ratio 0.418, remains in the 15-pair
median. `CONFIRM_MANIFEST.json`, `CONFIRM_RAW.jsonl` and
`CONFIRM_SUMMARY.json` preserve the exact source/binary hashes and every arm.
These two panels compare against one archived rho implementation on this
Apple M4 Pro, not against the best possible meet-in-the-middle implementation
or a general ECDLP complexity bound. [pcc:unverified]

`KnownLog.lean` kernel-checks `recover` in the Mathlib environment. Given a
valid signed witness, a recorded scalar for each basis point, and a
`ZMod n` action on the group, it proves that subtracting the known shift
from the signed scalar sum yields Q. Its printed axioms are Lean's standard
`propext`, `Classical.choice` and `Quot.sound`; there is no `sorryAx`.
The theorem does not prove that the compiled Rust program always emits a
valid witness, that the M31 curve has the stated group order, or any timing
inequality. Independent Python payload replay and Rust final multiplication
checks cover these tested public arms, with local producer standing.

## Cold batched BSGS control

The later `BSGS_PROTOCOL.md` froze a direct classical meet-in-the-middle
comparison before its outcomes. The BSGS control builds an exact 46,342-point
baby table and advances both baby and giant sequences in 64-lane affine
batches using the same M31 field library. Its table, lookup, final scalar
check and process exit are charged. B256 and archived rho were run on the
same five targets and three newly derived seeds; the BSGS repetition at a
fixed Q is deterministic and is not an independent new problem sample.
[pcc:unverified]

All 45 arms completed. `bsgs_verify.py` independently checked every public
answer, every B256 basis and signed payload, and BSGS's `i*46342+j` scalar
equation. All target/seed blocks agreed on the scalar. There were no failures,
timeouts or censored arms. `BSGS_MANIFEST.json`, `BSGS_RAW.jsonl` and
`BSGS_SUMMARY.json` preserve the exact source/binary hashes and all outcomes.
[pcc:unverified]

| Strong-control metric | B256 known-log | Batched BSGS | Archived rho |
| --- | ---: | ---: | ---: |
| Median charged wall | 5.783 ms | 5.173 ms | 16.630 ms |
| Median child CPU | 4.228 ms | 3.605 ms | 14.299 ms |
| Median internal full solve | 2.282 ms | 1.606 ms | — |
| Median internal table/index build | 1.484 ms | 1.263 ms | — |

Median paired BSGS/B256 ratios were **0.895 wall** and **0.860 child CPU**;
B256 won only 5/15 wall and 2/15 CPU blocks. It failed the frozen 1.20 and
12/15 strong-control gate. The earlier two rho panels remain valid local
comparisons against that archived rho binary, but this matched BSGS control
shows that they do **not** establish a novel ECDLP algorithmic improvement.
The BSGS implementation itself is a bounded control, not a universal optimum.
The practical result is that a classical, batched meet-in-the-middle route
outperformed both the known-log pair index and the archived rho control on
these public M31 workloads. [pcc:unverified]
