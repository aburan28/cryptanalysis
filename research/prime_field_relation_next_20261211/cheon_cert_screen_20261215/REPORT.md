# Report: Cheon certification screen — a mod-prime Mazur test for the rational tail

Study `CHEON-CERT-SCREEN-20261215`, thread `prime_field_relation_next_20261211`
(lane 9a cost-polish successor).  Every result here is a producer-side
assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted, no PCC claim
is made, and no timing claim is made.  Raw evidence: `results.json`
(SHA-256 `f4d546f8d828ffbe3321ac6e48bda9a59d200a7242571eb5cc4f6b5e9593421a`,
abbreviated `f4d546f8...421a`), byte-identical replay `results-replay.json`,
`summary.json`, `validation.json`, `environment.json`, run logs.

## 1. Question and decision

**Question.** Can a mod-prime Mazur certification screen — check
`[k]P_bar != O` and `[k]Q_bar != O` in `E(F_ell_c)` for every Mazur torsion
order `k` in `{2,...,10,12}` — certify both lifted points non-torsion and
skip the rational certification, losslessly?  And does a third
dependency-screen prime `{1009,1013,1019}` raise the cumulative rejection
rate toward a uniform cut?

**Decision** `[pcc:unverified]`.  The certification screen is adopted for
the tail: P1, P2, P3 and P5 hold on every cell of the frozen corpus, and
the screen changes certification cost without changing a single relation
row.  The third prime is **not** adopted: P4 misses, and the miss has an
exact mechanism — the frozen dependency screen passes a cell when the
first prime finds a box witness (or reduction is bad), so a rejection
requires *every* prime to fail; adding a prime can only pass *more*
cells, never more than they already pass.  The design-time reasoning that
predicted P4 had the direction backwards; the frozen protocol caught it.
The result is retained as a disclosed negative, not re-bet.

## 2. Corpus and protocol

Frozen before outcomes (freeze commit `27fb1cd95`, base
`4243f4d4080ea2eba3ee2d27eeb45791501ba3df`): `PROTOCOL.md`,
`PREDICTIONS.json`, `input.json`, `seed_manifest.json`, `FREEZE.json`.
Corpus: the frozen tail-screen panel carried over unchanged — development
primes 31, 43; held-out primes 59, 83, 101, 103, 107, 109; source curve
`E0: y^2 = x(x^2 - x + 16)`; bound `|a|,|b|<=8`; cell domain `t_max=64`,
four representatives, shifts `[-8,8]`, base `[G,...,kG]`, `k=min(6,r-1)`.
Arms: **A** = frozen tail-screen configuration (dependency screen
`{1009,1013}`, no certification screen; continuity control against the
frozen reference, SHA-256 `186a3c97...75ed`); **B** = A plus the
certification screen at `ell_c=1009`; **C** = dependency screen
`{1009,1013,1019}`, no certification screen.  Coordinate-only targets at
bound 8 on arms A and B.  The original H-XEDN-4a5b50 32-pair corpus is
VLT1 ciphertext remotely and is not claimed to be replayed.

The screen's soundness argument (PROTOCOL section 2): reduction modulo a
good prime is a group homomorphism on the integer lift points, so a
rational torsion point of order `n` reduces to a point of order dividing
`n`; Mazur's finite list caps rational torsion orders at 12.  If no Mazur
order annihilates either reduction, both points are non-torsion
[by implication — a two-line argument, not a heuristic].  The screen costs
~22 small-field additions per cell; the dependency screen's small-field
work and the certification screen's stay in their own counter classes,
never folded into rational totals.

## 3. Results

### 3.1 Relations, tails and screen activity by prime

All arms produce identical ordered relation rows on every prime (P1,
hard control in the driver and re-checked from the rows by the committed
validation script).  `[pcc:unverified]` throughout.

| p | phase | relations A/B/C | tail A | tail B | tail C | cert fires/screened | cert skips | inconclusive | mod-adds | dep reject A | dep reject C |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 31 | dev | 0/0/0 | 0 | 0 | 0 | 0/0 (vacuous) | 0 | 0 | 0 | 0/0 | 0/0 |
| 43 | dev | 16/16/16 | 43,176 | 34,376 | 52,416 | 88/92 (95.7%) | 0 | 4 | 1,970 | 116/208 | 96/208 |
| 59 | held | 2/2/2 | 960 | 760 | 960 | 2/2 (100%) | 0 | 0 | 44 | 0/2 | 0/2 |
| 83 | held | 0/0/0 | 0 | 0 | 0 | 0/0 (vacuous) | 0 | 0 | 0 | 0/0 | 0/0 |
| 101 | held | 1/1/1 | 52,272 | 42,472 | 63,360 | 98/102 (96.1%) | 4 | 0 | 2,156 | 144/242 | 120/242 |
| 103 | held | 4/4/4 | 22,412 | 17,812 | 27,956 | 46/48 (95.8%) | 0 | 2 | 1,030 | 38/86 | 26/86 |
| 107 | held | 4/4/4 | 11,252 | 8,852 | 11,252 | 24/24 (100%) | 0 | 0 | 528 | 26/50 | 26/50 |
| 109 | held | 0/0/0 | 0 | 0 | 0 | 0/0 (vacuous) | 0 | 0 | 0 | 0/0 | 0/0 |

### 3.2 Coordinate-only targets (bound 8, arms A and B identical)

`[pcc:unverified]`: recovery sets identical across arms on every prime
(P5): p=31: 0/1; p=43: 4/4; p=59: 2/2; p=83: 0/2; p=101: 5/10;
p=103: 4/6; p=107: 4/6; p=109: 0/1.  Every returned candidate
coordinate-checked and correct.

### 3.3 Prediction verdicts (frozen, recomputed independently)

The committed validation script recomputes every verdict from the raw
rows and reports it matches the driver's summary (`validation.json`,
`valid: true`):

- **P1 continuity + losslessness — holds.** Arm A's ordered relation rows
  equal the frozen tail-screen reference on every held-out prime and the
  frozen lifting panel's rows on the dev primes, with matching rational
  tails and screen statistics; arms B and C produce identical rows
  (provenance field stripped) on every prime.
- **P2 the screen fires — holds.** 95.7% / 100% / 96.1% / 95.8% / 100% on
  the five primes with dependency-screen survivors (floor: 90%).
- **P3 tail reduction — holds.** Arm B's rational tail is strictly below
  arm A's on every prime where the screen fired and equal elsewhere:
  -20.4% (p=43), -20.8% (p=59), -18.7% (p=101), -20.5% (p=103),
  -21.3% (p=107).
- **P4 third prime — misses** (retained, not re-bet).  Arm C rejects
  *fewer* cells than arm A everywhere: 46.2% vs 55.8% (p=43), 49.6% vs
  59.5% (p=101), 30.2% vs 44.2% (p=103), 52.0% vs 52.0% (p=107, where
  prime 1019 found no additional witness).  The p=103 bet (>= 60%) misses
  in both directions.
- **P5 targets — holds** (section 3.2).

## 4. Observations (measurements, not predictions)

1. **Rational certification costs exactly 100 charged rational operations
   per certified cell** in this pipeline: the tail delta divided by the
   firing count is 100.0 on every prime where the screen ran (p=43:
   8,800/88; p=59: 200/2; p=101: 9,800/98; p=103: 4,600/46; p=107:
   2,400/24).  `[pcc:unverified]`
2. **The third prime weakens the dependency screen, exactly as the OR-pass
   logic predicts.**  The frozen `screen_cell` passes a cell at the first
   prime that finds a box witness (or when reduction is bad), so
   rejection requires every prime to fail; adding 1019 turned 20
   (p=43), 24 (p=101), 12 (p=103) and 0 (p=107) would-be rejections into
   passes.  `[pcc:unverified]`
3. **Design-time estimate miss, disclosed.**  The research note estimated
   a 23-25% tail reduction at p=101 from a 26% certification share; the
   measured share is 18.75% (9,800/52,272) and the measured reduction
   18.7%.  The firing-rate prediction (>= 90%) held; the cost-share
   prediction did not.  `[pcc:unverified]`
4. **Bad-reduction skips and inconclusives are rare.**  p=101: 4 cells
   with singular reduction mod 1009 (rational certification taken);
   p=43: 4 inconclusive (a Mazur order annihilates a reduction);
   p=103: 2 inconclusive.  `[pcc:unverified]`
5. **p=31, 83, 109 are vacuous for this study** (no cell reaches the
   dependency screen / no eligible representative pair), matching the
   frozen panels.  `[pcc:unverified]`

## 5. Interpretation (labelled separately from measurements)

The certification screen is a strict improvement on the frozen tail [pcc:unverified]: same
relation output (row-identical), same targets, ~19-21% less rational tail
work on every non-vacuous prime, for ~22 small-field additions per cell
in a separate counter class.  The soundness argument is a proof, and the
dev-phase control re-certified all 88 implication-certified cells at p=43
rationally with full agreement.

The third-prime experiment closes a direction the tail-screen line had
left open: more screen primes do not move the rejection rate toward a
uniform cut, because the screen is an OR of passes, not an AND of
rejects.  The data point the other way is now exact: a *single*
dependency prime `{1009}` would be lossless (a rational relation gives a
witness at every good-reduction prime, and bad-reduction cells pass) and
would maximize rejections — the opposite of what P4 assumed.  This is a
named next step, not a prediction: the frozen arms did not include it.

## 6. Limits and retained negatives

- Toy fields only (p <= 109), bound 8, this source curve.  No asymptotic
  rate, no wall-time gain, no general arbitrary-target algorithm, no
  impossibility theorem.
- P4 is a retained negative with an exact mechanism (section 4.2); the
  uniform-cut goal of the tail-screen line is not met by adding primes.
- The p=103 60% bet missed under arm A too (44.2%); the corpus's
  per-prime rejection rates are simply not uniform.
- The certification screen reuses the dependency screen's prime 1009; a
  dedicated cert prime was not tested.
- No `PCC-*` id is minted; the original 32-pair corpus is not replayed;
  no timing or isolation-tier claim is made.

## 7. Sources checked

- research-kb `search_knowledge` 2026-12-15 (thread hits RQ-XEDN-3bfe2e,
  LEAD-ICP-char0-lifting-xedni-smoothness, KN-LIT-4866): no supersession;
  nothing in the kb performs Mazur-order checks mod a small prime as a
  certification screen for lifted rational points.
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed, as in every predecessor study).
- Frozen predecessor evidence (read-only): `cheon_tail_screen_20261214/
  results.json` (SHA-256 `186a3c97...75ed`), `cheon_silent_selector_20261214/
  results.json` (`f59ef8d4...860a8`), `cheon_lifting/results.json`
  (`aced3ff...f229`); widening-regime REPORT.

## 8. Reproduction

```sh
# unit controls (5 tests in suite/src/cryptanalysis/cheon_cert_screen.rs:
# two-torsion inconclusive, bad-reduction skip, brute-force oracle
# agreement, Mazur-order-list mutation, p=43 small-run continuity):
cd suite && cargo test --release --lib cryptanalysis::cheon_cert_screen

# frozen-panel regressions after the parameterization (both byte-identical):
cargo build --release --manifest-path research/prime_field_relation_next_20261211/cheon_silent_selector_20261214/Cargo.toml
cargo build --release --manifest-path research/prime_field_relation_next_20261211/cheon_tail_screen_20261214/Cargo.toml
# run each against its committed input.json; compare to results.json

# panel (two complete runs, ~21 min each; results.json and
# results-replay.json must be byte-identical), then:
python3 research/prime_field_relation_next_20261211/cheon_cert_screen_20261215/validate_evidence.py
python3 research/prime_field_relation_next_20261211/cheon_cert_screen_20261215/render_report.py
```
