# Report: Cheon screen-set study — dependency-screen prime-set minimality

Study `CHEON-SCREEN-SET-20261215`, thread `prime_field_relation_next_20261211`
(lane 9a cost-polish successor).  Every result here is a producer-side
assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted, no PCC claim
is made, and no timing claim is made.  Raw evidence: `results.json`
(SHA-256 `fb8c9e7e17bb147e8926b01bf9542c881de7a44a8be60ce92e9537076b83c616`,
abbreviated `fb8c9e7e...c616`), byte-identical replay `results-replay.json`,
`summary.json`, `validation.json`, `environment.json`, run logs.

## 1. Question and decision

**Question.**  The certification-screen study (#2953) closed P4 with an exact
mechanism: the frozen dependency screen passes a cell at the first prime that
finds a relation-box witness (or when reduction is bad), so a rejection
requires *every* prime in the set to fail.  Two theorems of that logic
follow: subset monotonicity (for `S ⊆ T`, `rejections(S) ⊇ rejections(T)`),
and losslessness for any set (a cell with a rational relation passes every
set).  Do the singleton screens `{1009}` (arm D) and `{1013}` (arm E) reject
at least as many cells as the frozen pair on every prime of the frozen
tail-screen corpus, and does the full stack — a singleton plus the
certification screen (arm F) — strictly cut the rational tail?

**Decision** `[pcc:unverified]`.  The singleton screen plus the
certification stack is adopted for the tail: P1-P5 all hold on every cell of
the frozen corpus.  Subset monotonicity holds everywhere (theorem-backed — a
violation would have been an implementation bug, never a mathematical
result); the single-prime screen rejects 60.0-78.5% of cells against the
pair's 44.2-59.5%; the full stack cuts the rational tail by 20.8-51.5%
against the frozen pair on every non-vacuous prime, with no change to a
single relation row or target recovery set.  The singleton choice is
measured, not assumed: `{1013}` dominates `{1009}` on this corpus (rejections
at least as many, tail strictly lower at p=101/103/107); `{1013}` plus the
certification screen is a named next step, not a frozen arm.

## 2. Corpus and protocol

Frozen before outcomes (freeze commit `acb3a1621`, base
`4581225ab38d6f75d4ba8692759ca66ef0086e3b`): `PROTOCOL.md`,
`PREDICTIONS.json`, `input.json`, `seed_manifest.json`, `FREEZE.json`.
Corpus: the frozen tail-screen panel carried over unchanged — development
primes 31, 43; held-out primes 59, 83, 101, 103, 107, 109; source curve
`E0: y^2 = x(x^2 - x + 16)`; bound `|a|,|b|<=8`; cell domain `t_max=64`,
four representatives, shifts `[-8,8]`, base `[G,...,kG]`, `k=min(6,r-1)`.

Arms: **A** = frozen pair `{1009,1013}` (continuity control against the
frozen reference, SHA-256 `186a3c97...75ed`); **D** = `{1009}`; **E** =
`{1013}`; **F** = `{1009}` + the certification screen at `ell_c=1009` (the
full cost-polish stack).  Coordinate-only targets at bound 8 on arms A and
F.  The original H-XEDN-4a5b50 32-pair corpus is VLT1 ciphertext remotely
and is not claimed to be replayed.

The driver composes the existing frozen instruments (`evaluate_cell_selector`
per prime set; `evaluate_cell_cert_screen` for F, with its dev-phase rational
re-certification control); no change to the screen or certification code.
The dependency screen's small-field work and the certification screen's
mod-add work stay in their own counter classes, never folded into rational
totals.  Charged API operations only; no timing claim.

## 3. Results

### 3.1 Relations, tails and screen activity by prime

All four arms produce identical ordered relation rows on every prime (P1,
hard control in the driver and re-checked from the rows by the committed
validation script).  `[pcc:unverified]` throughout.

| p | phase | relations A/D/E/F | tail A | tail D | tail E | tail F | cert fires/screened | skips | inconclusive | mod-adds | dep reject A | dep reject D | dep reject E |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 31 | dev | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0 (vacuous) | 0 | 0 | 0 | 0/0 | 0/0 | 0/0 |
| 43 | dev | 16/16/16/16 | 43,176 | 26,544 | 26,544 | 20,944 | 56/56 (100%) | 0 | 0 | 1,232 | 116/208 | 152/208 | 152/208 |
| 59 | held | 2/2/2/2 | 960 | 960 | 960 | 760 | 2/2 (100%) | 0 | 0 | 44 | 0/2 | 0/2 | 0/2 |
| 83 | held | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0 (vacuous) | 0 | 0 | 0 | 0/0 | 0/0 | 0/0 |
| 101 | held | 1/1/1/1 | 52,272 | 32,868 | 31,020 | 27,268 | 56/60 (93.3%) | 4 | 0 | 1,232 | 144/242 | 186/242 | 190/242 |
| 103 | held | 4/4/4/4 | 22,412 | 15,020 | 13,172 | 12,020 | 30/32 (93.8%) | 0 | 2 | 678 | 38/86 | 54/86 | 58/86 |
| 107 | held | 4/4/4/4 | 11,252 | 9,404 | 5,708 | 7,404 | 20/20 (100%) | 0 | 0 | 440 | 26/50 | 30/50 | 38/50 |
| 109 | held | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0 (vacuous) | 0 | 0 | 0 | 0/0 | 0/0 | 0/0 |

### 3.2 Coordinate-only targets (bound 8, arms A and F identical)

`[pcc:unverified]`: recovery sets identical across arms on every prime (P5):
p=31: 0/1; p=43: 4/4; p=59: 2/2; p=83: 0/2; p=101: 5/10; p=103: 4/6;
p=107: 4/6; p=109: 0/1.  Every returned candidate coordinate-checked and
correct.

### 3.3 Prediction verdicts (frozen, recomputed independently)

The committed validation script recomputes every verdict from the raw rows
and reports it matches the driver's summary (`validation.json`,
`valid: true`):

- **P1 continuity + losslessness — holds.**  Arm A's ordered relation rows
  equal the frozen tail-screen reference on every held-out prime and the
  frozen lifting panel's rows on the dev primes, with matching rational
  tails and screen statistics; arms D, E and F produce identical rows
  (provenance field stripped) on every prime.
- **P2 subset monotonicity — holds** (theorem-backed).  Singleton rejection
  counts are at least the pair's on every prime: 152 vs 116 (p=43), 186/190
  vs 144 (p=101), 54/58 vs 38 (p=103), 30/38 vs 26 (p=107); equal on the
  primes with no screen activity.
- **P3 tail reduction — holds.**  tail(D) and tail(E) are at most tail(A) on
  every prime, strict wherever rejections strictly increase: -38.5% (D and
  E, p=43), -37.1% (D) / -40.7% (E, p=101), -33.0% (D) / -41.2% (E,
  p=103), -16.4% (D) / -49.3% (E, p=107).  tail(F) is strictly below
  tail(D) on every firing prime (-21.1%, -20.8%, -17.0%, -20.0%, -21.3% at
  p=43/59/101/103/107) and equal elsewhere.
- **P4 the stack — holds.**  Arm F's rational tail is strictly below arm
  A's on every active prime: -51.5% (p=43), -20.8% (p=59), -47.8% (p=101),
  -46.4% (p=103), -34.2% (p=107); equal on the three vacuous primes.
- **P5 targets — holds** (section 3.2).

## 4. Observations (measurements, not predictions)

1. **The singleton screen raises the cumulative rejection rate to
   60.0-78.5%** (p=43: 73.1%; p=101: 76.9% D / 78.5% E; p=103: 62.8% D /
   67.4% E; p=107: 60.0% D / 76.0% E) against the pair's 44.2-59.5%.  The
   p=103 rejection rate crosses 60% — the bet the certification-screen P4
   missed under the pair (44.2%) and under the triple (30.2%) — achieved by
   *shrinking* the set.  `[pcc:unverified]`
2. **`{1013}` dominates `{1009}` on this corpus.**  Arm E rejects at least
   as many cells as arm D everywhere and has the lower tail everywhere;
   strictly lower at p=101 (-1,848), p=103 (-1,848) and p=107 (-3,696);
   equal at p=43 and p=59.  This is post-hoc (the frozen study did not bet
   on it) and must be frozen before it becomes a bet.  `[pcc:unverified]`
3. **The certification cost constant reproduces exactly: 100 charged
   rational operations per certified cell** in this pipeline — the tail
   delta divided by the firing count is 100.0 on every firing prime (p=43:
   5,600/56; p=59: 200/2; p=101: 5,600/56; p=103: 3,000/30; p=107:
   2,000/20), matching the certification-screen study.  `[pcc:unverified]`
4. **Bad-reduction skips and inconclusives are rare.**  p=101: 4 cells with
   singular reduction mod 1009 (rational certification taken); p=103: 2
   inconclusive (a Mazur order annihilates a reduction).  `[pcc:unverified]`
5. **The dev-phase rational re-certification control agrees in full**: at
   p=43 all 56 implication-certified cells were re-certified rationally
   with 56/56 agreement.  `[pcc:unverified]`
6. **p=31, 83, 109 are vacuous for this study** (no cell reaches the
   dependency screen / no eligible representative pair), matching the frozen
   panels.  `[pcc:unverified]`
7. **Measured wall time, disclosed.**  One complete panel run (8 primes x
   4 arms + targets) took ~53 s under `exp compute` on the shared machine;
   the certification-screen driver's ~21 min was dominated by its own
   dev-phase path.  Two frozen sequential runs plus a third foreground
   timing-control run produced byte-identical output three times.  No
   timing claim is made.  `[pcc:unverified]`

## 5. Interpretation (labelled separately from measurements)

The stack is a strict improvement on the frozen tail [pcc:unverified]: same
relation output (row-identical), same targets, 20.8-51.5% less rational tail
work on every non-vacuous prime, for the dependency screen's small-field
work plus ~22 mod-adds per screened cell in separate counter classes, at the
same 100-rational-ops-per-certified-cell price the pair study measured.

The two theorems turn the design space into a lattice: every prime set is
lossless, and smaller sets reject more (subset monotonicity).  The remaining
choices are which singleton to keep (measured here: 1013 >= 1009 on this
corpus) and whether to spend the ~22 mod-adds per cell on the certification
screen (yes: it cuts a further 17.0-21.3% of the singleton's tail).  The
certification-screen P4 negative is now two-sided and exact: adding primes
weakens the screen (OR of passes), shrinking it strengthens it (subset
monotonicity).  The uniform-cut goal the tail-screen line pursued through
more primes is reachable with fewer primes — but the per-prime rejection
rates are still not uniform (60.0-78.5% across the active primes).

## 6. Limits and retained negatives

- Toy fields only (p <= 109), bound 8, this source curve.  No asymptotic
  rate, no wall-time gain, no general arbitrary-target algorithm, no
  impossibility theorem.
- `{1013}` + certification screen is not a frozen arm; the dominance
  observation (section 4.2) is post-hoc and opens a named next step, not a
  result.
- Per-prime rejection rates remain non-uniform even under the singleton
  (60.0-78.5%); the uniform-cut goal is closer, not met.
- The certification screen reuses the dependency screen's prime 1009; a
  dedicated cert prime was not tested.
- Toolchain disclosure: this study's binary was built with the default
  rustup toolchain, rustc 1.98.1; the frozen references it is compared
  against were produced by rustc 1.100.1 (stable), so arm A's byte-identity
  against them is also a cross-toolchain reproducibility data point for this
  deterministic panel.
- No `PCC-*` id is minted; the original 32-pair corpus is not replayed; no
  timing or isolation-tier claim is made.

## 7. Sources checked

- research-kb `search_knowledge` 2026-12-15 (negative-form queries on screen
  prime-set selection; kb snapshot dated 2026-11-20 predates the Cheon
  thread): no prior art found on dependency-screen prime-set minimality; a
  miss is not evidence of absence (recorded in the freeze-time research
  notes).
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed, as in every predecessor study).
- Frozen predecessor evidence (read-only): `cheon_tail_screen_20261214/
  results.json` (SHA-256 `186a3c97...75ed`), `cheon_lifting/results.json`
  (`aced3ff...f229`), certification-screen REPORT (the P4 mechanism this
  study acts on).

## 8. Reproduction

```sh
# unit control (1 test in suite/src/cryptanalysis/cheon_screen_set.rs:
# p=43 small-run continuity, all four arms agree row-for-row, the frozen
# panel's 16 relations at p=43 reproduced):
cd suite && cargo test --release --lib cryptanalysis::cheon_screen_set

# panel (two complete sequential runs, ~53 s each; results.json and
# results-replay.json must be byte-identical), then:
cargo build --release --manifest-path research/prime_field_relation_next_20261211/cheon_screen_set_20261215/Cargo.toml
./suite/target/release/cheon-screen-set-replay --input research/prime_field_relation_next_20261211/cheon_screen_set_20261215/input.json --output results.json
python3 research/prime_field_relation_next_20261211/cheon_screen_set_20261215/validate_evidence.py
python3 research/prime_field_relation_next_20261211/cheon_screen_set_20261215/render_report.py
```