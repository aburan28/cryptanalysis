# Report: Cheon widening regime — larger subgroups and wider relation boxes

Study id: `CHEON-WIDENING-REGIME-20261215`. Producer-side standing
`[pcc:unverified]` throughout; no PCC id is minted. Date 2026-12-15.
Thread: `prime_field_relation_next_20261211` (lane 9a successor),
cryptanalysis repo, conductor T-855/T-860 (the attach path returned
internal 500 throughout; T-860 closed the record with the tail-screen
evidence), branch `research/cheon-widening-regime-20261215`, PR #2942.

## 1. Question and decision

**Question.** Does the prescribed-lift family ever produce a row outside
the degree-through-three alias span, and does a wider regime — larger
subgroups, wider relation boxes — change that?

**Decision** `[pcc:unverified]`. No — not in this regime. The widening
regime was run exactly as frozen (six primes r=5..71 crossed with boxes
`|a|,|b|<=8,16,32`, the composed lossless instruments, the box arm as the
paired reference) and the answer is a strong bounded negative:

- **Non-alias rank is zero on every cell**, including all widened arms
  (P3, the bet, misses — retained, not re-bet). The degree-through-three
  alias span covers the family's output even at `|a|,|b|<=32`.
- **Widening the box finds zero extra relations**: relation counts are
  non-decreasing in the bound (P2 monotonicity holds) but never strictly
  increasing on any prime (P2's strict clause fails). The 16 relations at
  p=43 and the 1 at p=101 are exactly the same rows at every bound — the
  wider `(a,b)` pairs never satisfy the global lift condition. Yield is
  set by cell geometry and the source-scalar congruence, not by box
  width.
- **Starvation confirmed** (P5): the bound-8 arm finds zero certified
  relations on all four new primes (r=17, 43, 59, 71) — the 1/r pattern
  of the frozen panels holds.
- **The instruments are lossless in the new regime** (P1): the box arm
  and the selector+screen arm produce identical ordered relation rows and
  identical target recovery sets on all six primes; the bound-8 rows on
  p=43 equal the frozen selector+screen panel's 16 relations.

## 2. Corpus and protocol

Frozen protocol `PROTOCOL.md` with `PREDICTIONS.json`, `input.json`,
`seed_manifest.json` and `FREEZE.json` (freeze commit `0aa44f84f`, before
outcomes). Source curve unchanged: `E0: y^2 = x(x^2 - x + 16)`. Six
primes, r = largest prime divisor of #E(F_p) (Lagrange + Sylow):

| p | #E | r | role |
|---|----|----|------|
| 43 | 40 | 5 | old: continuity + widened-box control |
| 101 | 88 | 11 | old: continuity + widened-box control |
| 131 | 136 | 17 | new: smallest larger subgroup |
| 353 | 344 | 43 | new: the historical Cheon-example prime |
| 461 | 472 | 59 | new: large subgroup |
| 563 | 568 | 71 | new: largest subgroup |

Relation-box arms `|a|,|b|<=B`, `B in {8,16,32}`; cell domain carried
over unchanged (`t_max=64`, four representatives, shifts `[-8,8]`, base
`[G,...,kG]`, screen primes `{1009,1013}`). The composed instruments ran
as merged: the silent selector enumerates same-sign cells exactly, the
mod-prime screen searches the arm's box (its bound is parameterized so
losslessness holds per arm), mixed-sign arms use the unchanged box
fallback, and the original box arm at bound 8 is the paired reference on
every prime. Coordinate-only targets at bound 8 on both arms.

## 3. Results

### 3.1 Relation output by prime and bound

| p | relations B=8/16/32 | non-alias rank (any bound) | tail ops B=8/16/32 | screen rejections B=8/16/32 |
|---|---------------------|----------------------------|--------------------|------------------------------|
| 43 | 16 / 16 / 16 | 0 | 43,176 / 235,098 / 945,600 | 116 / 30 / 4 |
| 101 | 1 / 1 / 1 | 0 | 52,272 / 306,072 / 1,181,688 | 144 / 24 / 1 |
| 131 | 0 / 0 / 0 | 0 | 4,678 / 30,349 / 129,754 | 19 / 6 / 1 |
| 353 | 0 / 0 / 0 | 0 | 9,308 / 40,895 / 157,556 | 14 / 3 / 0 |
| 461 | 0 / 0 / 0 | 0 | 1,394 / 5,276 / 18,536 | 1 / 0 / 0 |
| 563 | 0 / 0 / 0 | 0 | 0 / 0 / 0 | 0 / 0 / 0 |

Every relation row is a direct line alias on every prime; the box arm
and the selector+screen arm agree row-for-row at bound 8 on all six
primes. `[pcc:unverified]`

### 3.2 Coordinate-only targets (bound 8, both arms identical)

| p | recovered (box = selector) |
|---|---------------------------|
| 43 | 4/4 |
| 101 | 5/10 |
| 131 | 0/16 |
| 353 | 3/42 |
| 461 | 0/58 |
| 563 | 0/70 |

All returned candidates are coordinate-checked and correct (P4). Note
p=353: three targets recovered although the base-base cell panel found no
relations — the target interface searches `(Q, P_i)` pairs, a different
pair space from the cell panel's base-base pairs; those three
target-base relations do not appear among the cell-panel rows.
`[pcc:unverified]`

### 3.3 Prediction verdicts

- **P1 (continuity + losslessness):** holds — identical ordered relation
  rows and target sets on all six primes; p=43 bound-8 rows equal the
  frozen selector+screen panel (16 relations), confirmed by the committed
  validation script against the frozen reference.
- **P2 (monotonicity):** monotonicity holds on every prime; the strict
  increase clause **fails** — no bound widening adds a relation anywhere.
- **P3 (the non-alias bet):** **misses** — non-alias rank zero on every
  cell including all widened arms. Retained as a strong bounded negative,
  not re-bet (the corpus and bounds were frozen before outcomes).
- **P4 (target correctness):** holds — every returned candidate on both
  arms is coordinate-checked and correct.
- **P5 (starvation):** holds — zero bound-8 relations on all four new
  primes (total 0 <= 4; every new prime has none).

## 4. Observations (measurements, not predictions)

- **The screen's value is bound-dependent.** Rejection rates fall as the
  box widens (p=43: 116 -> 30 -> 4 rejections; p=101: 144 -> 24 -> 1):
  a wider screen box finds more coincidental mod-`ell` witnesses, so the
  screen is most valuable at the frozen bound. Its small-field cost grows
  with the bound too (p=43: 31,803 -> 86,678 modular additions) but stays
  in the cheap counter class.
- **The rational tail scales with the box area.** Tail ops grow roughly
  `B^2` times the bound-8 tail (p=43: x5.4 then x4.0; p=101: x5.9 then
  x3.9 — sub-quadratic because the screen rejects fewer cells at wider
  bounds while the survivor tail grows). Rational operations on these
  lift curves cost roughly 0.5-1 ms each at the measured magnitudes
  (BigRational gcd normalization on numerators up to ~10^12-10^24), which
  is what made the `B=32` arms expensive to run (disclosed below).
- **p=563 is vacuous for this family.** No eligible representative pair
  exists at `t <= 64` on any base pair (representative density ~23% of
  abscissae, single eligible arm), so the largest subgroup is unreachable
  by the prescribed-lift construction at the frozen cell domain.
- **p=461's single cell** was screened out at bound 8 (no B=8 witness)
  but passed at bounds 16/32 (a coincidental wider-box witness) with no
  relation found rationally — the screen is a necessary condition, and
  coincidences only let cells through.

## 5. Interpretation (labelled separately from measurements)

The widening regime answers the thread's open question in the negative
for this range: the prescribed-lift family's output stays inside the
degree-through-three alias span at every subgroup size and box width
tested, and widening the box adds nothing — the yield is governed by the
source-scalar congruence `a*(i+1) + b*(j+1) = 0 (mod r)` meeting the
global lift condition, both of which the frozen panels already exercised.
The family's promotion question stays closed at these sizes; a positive
non-alias row would need a structurally different construction (a
different source curve, a different lift family, or targets outside the
fixed-base span), not a wider box on this one.

The cost line's conclusion is unchanged and sharpened: the composed
instruments (selector + screen) are lossless and cheaper, and the screen
earns its keep at the frozen bound where rejections are dense. The
`B=32` arms' run time (disclosed) is the price of the box-area growth in
an expensive operation class — a measurement future bound choices should
price in.

## 6. Limits and retained negatives

- Toy fields only (p <= 563) and small subgroups (r <= 71); no asymptotic
  rate, no wall-time result, no timing tier, no deployed-target claim.
- P3 (the bet) misses and P2's strict clause fails — both retained as
  negatives; the frozen corpus and bounds were not changed post-outcome.
- Non-alias rank zero is a bounded negative on this panel, not an
  impossibility theorem.
- The p=563 cell is vacuous (no eligible representative pair); its zero
  output is the frozen degenerate-control pattern, not evidence of
  relation absence at r=71 in general.
- The original H-XEDN-4a5b50 32-pair corpus is VLT1 ciphertext remotely
  and is not claimed to be replayed.
- **Resource deviation, disclosed:** the frozen budget was 120 minutes
  per panel run; the sequential run took ~280 minutes (the `B=32` arms
  dominate: rational operations at ~0.5-1 ms each on these magnitudes,
  ~2.5M of them across the run, under shared-machine contention). The
  byte replay was run as six independent per-prime processes (the driver
  is per-prime deterministic and stateless across primes) and reassembled
  by the committed merge script, which requires byte-identity with the
  sequential run; this is an orchestration change within the same total
  work, not a protocol change. No timing tier is claimed.

## 7. Sources checked

- research-kb (`search_knowledge`, 2026-12-14/15): thread hits
  (RQ-XEDN-3bfe2e, LEAD-ICP-char0-lifting-xedni-smoothness, KN-LIT-4866);
  no supersession; the p=353 historical Cheon example from the LEAD-ICP
  record is included as a panel prime.
- Lead atlas (`crypto-autoresearcher` knowledge/leads/ecdlp): VLT1
  ciphertext in this checkout; matcher not runnable (disclosed).
- Frozen predecessor evidence (read-only): `cheon_lifting/results.json`,
  `cheon_silent_selector_20261214/results.json` (SHA-256
  `f59ef8d4...860a8`), `cheon_tail_screen_20261214/results.json`
  (SHA-256 `186a3c97...75ed`), all PROTOCOLs and REPORTs.

## 8. Reproduction

```sh
# unit controls (23 tests, incl. the regime small-run continuity control):
cd suite && cargo test --release --lib cheon

# panel (sequential, ~280 min under contention):
CARGO_TARGET_DIR=suite/target cargo build --release \
  --manifest-path research/prime_field_relation_next_20261211/cheon_widening_regime_20261215/Cargo.toml
suite/target/release/cheon-widening-regime-replay \
  --input research/prime_field_relation_next_20261211/cheon_widening_regime_20261215/input.json \
  --output results.json

# byte replay: six independent per-prime runs + the merge script
# (requires byte-identity with the sequential run), then:
python3 research/prime_field_relation_next_20261211/cheon_widening_regime_20261215/validate_evidence.py
```

Raw outputs: `results.json`, `results-replay.json`, compact
`summary.json`, `validation.json`, `environment.json`, merge script.