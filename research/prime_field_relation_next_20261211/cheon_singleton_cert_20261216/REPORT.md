# Report: Cheon singleton-cert study — {1013} + certification screen

Study `CHEON-SINGLETON-CERT-20261216`, thread `prime_field_relation_next_20261211`
(lane 9a cost-polish successor).  Every result here is a producer-side
assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted, no PCC claim
is made, and no timing claim is made.  Raw evidence: `results.json`
(SHA-256 `ecaab15769756b6a88bd85594a534d9823d14ebd82ba0264219b47aca07ec2f4`,
abbreviated `ecaab157...2f4`), byte-identical replay `results-replay.json`,
`summary.json`, `validation.json`, `environment.json`, run logs.

## 1. Question and decision

**Question.**  The screen-set study (#2960) measured that the singleton
`{1013}` dominates `{1009}` on the frozen corpus: arm E rejected at least
as many cells as arm D everywhere and had the lower rational tail
everywhere, strictly lower at p=101 (-1,848), p=103 (-1,848) and p=107
(-3,696).  Does that dominance survive in the full stack (arm G =
`{1013}` + certification screen at `ell_c=1009` versus arm F = `{1009}` +
certification screen at `ell_c=1009`), and does a dedicated certification
prime (arm H = `{1013}` + cert screen at `ell_c=1013`, never tested
before) change the stack's behavior?

**Decision** `[pcc:unverified]`.  The dominance bet **misses at exactly one
prime** (p=43) and is retained as a disclosed negative with an exact
mechanism: the two singleton screens reject the same *count* of cells at
p=43 (152) but *different sets*, and the certification screen amplifies
the difference — arm G's four inconclusive survivors each pay rational
certification (+400 rational ops = 4 x 100, the 100-op constant
reproducing).  The bet held at all three strict primes (p=101/103/107:
-1,848/-1,648/-2,896 versus arm F).  P1, P2, P4 and P5 all hold on every
cell, including arm F's exact reproduction of the screen-set study's
frozen arm-F numbers (the cross-study control) and the exact
cross-study rejection equalities.  Arm H is **adopted on its recorded
numbers** per the frozen decision rule: the dedicated certification prime
fixes the p=43 mechanism (those four cells fire at 1013), arm H's tail is
at most arm G's everywhere and strictly lower at p=43, and arm H cuts the
frozen pair's rational tail by 20.8-59.9% on every non-vacuous prime —
an observation, not a frozen bet.

## 2. Corpus and protocol

Frozen before outcomes (freeze commit `e348f5743`, base
`d8ad8c4a63aa8fd14362e35db57fe28e24424c60`): `PROTOCOL.md`,
`PREDICTIONS.json`, `input.json`, `seed_manifest.json`, `FREEZE.json`.
Corpus: the frozen tail-screen panel carried over unchanged — development
primes 31, 43; held-out primes 59, 83, 101, 103, 107, 109; source curve
`E0: y^2 = x(x^2 - x + 16)`; bound `|a|,|b|<=8`; cell domain `t_max=64`,
four representatives, shifts `[-8,8]`, base `[G,...,kG]`, `k=min(6,r-1)`.

Arms: **A** = frozen pair `{1009,1013}` (continuity control against the
frozen references, SHA-256 `186a3c97...75ed` and `aced3ff...f229`);
**F** = `{1009}` + cert screen @ `ell_c=1009` (cross-study control — must
reproduce the screen-set study's frozen arm-F numbers exactly, reference
SHA-256 `fb8c9e7e...c616`); **G** = `{1013}` + cert screen @
`ell_c=1009` (isolates the dependency singleton); **H** = `{1013}` + cert
screen @ `ell_c=1013` (dedicated cert prime; measured without a frozen
bet).  Coordinate-only targets at bound 8 on arms A and G.  The driver
composes the existing frozen instruments; no change to the screen or
certification code.  Charged API operations only; the dependency screen's
small-field work and the cert screen's mod-add work stay in their own
counter classes.  No timing claim.

The frozen PREDICTIONS.json anticipated the miss: the survivor sets of
`{1009}` and `{1013}` need not be nested (a cell rejected by one can pass
the other), so the tail ordering of the stacks is a bet with an explicit
falsifier, not a theorem.  The third structural fact — the certification
screen runs after the dependency screen, so it never changes the
dependency screen's rejection counts — is theorem-backed and was checked
as an exact cross-study equality (P2).

## 3. Results

### 3.1 Relations, tails and screen activity by prime

All four arms produce identical ordered relation rows on every prime (P1,
hard control in the driver and re-checked from the rows by the committed
validation script).  `[pcc:unverified]` throughout.

| p | phase | relations A/F/G/H | tail A | tail F | tail G | tail H | rejections A/F/G/H | cert F fires/screened (skips, inconc) | cert G fires/screened (skips, inconc) | cert H fires/screened (skips, inconc) |
|---|---|---|---|---|---|---|---|---|---|---|
| 31 | dev | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0/0/0 | 0/0 (0, 0) | 0/0 (0, 0) | 0/0 (0, 0) |
| 43 | dev | 16/16/16/16 | 43,176 | 20,944 | 21,344 | 20,944 | 116/152/152/152 | 56/56 (0, 0) | 52/56 (0, 4) | 56/56 (0, 0) |
| 59 | held | 2/2/2/2 | 960 | 760 | 760 | 760 | 0/0/0/0 | 2/2 (0, 0) | 2/2 (0, 0) | 2/2 (0, 0) |
| 83 | held | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0/0/0 | 0/0 (0, 0) | 0/0 (0, 0) | 0/0 (0, 0) |
| 101 | held | 1/1/1/1 | 52,272 | 27,268 | 25,420 | 25,420 | 144/186/190/190 | 56/60 (4, 0) | 56/56 (0, 0) | 56/56 (0, 0) |
| 103 | held | 4/4/4/4 | 22,412 | 12,020 | 10,372 | 10,372 | 38/54/58/58 | 30/32 (0, 2) | 28/28 (0, 0) | 28/28 (0, 0) |
| 107 | held | 4/4/4/4 | 11,252 | 7,404 | 4,508 | 4,508 | 26/30/38/38 | 20/20 (0, 0) | 12/12 (0, 0) | 12/12 (0, 0) |
| 109 | held | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0/0/0 | 0/0 (0, 0) | 0/0 (0, 0) | 0/0 (0, 0) |

### 3.2 Coordinate-only targets (bound 8, arms A and G identical)

`[pcc:unverified]`: recovery sets identical across arms on every prime
(P5): p=31: 0/1; p=43: 4/4; p=59: 2/2; p=83: 0/2; p=101: 5/10;
p=103: 4/6; p=107: 4/6; p=109: 0/1.  Every returned candidate
coordinate-checked and correct.

### 3.3 Prediction verdicts (frozen, recomputed independently)

The committed validation script recomputes every verdict from the raw
rows and reports it matches the driver's summary (`validation.json`,
`valid: true`; the P3b miss is a recorded verdict, not an error):

- **P1 continuity + cross-study continuity + losslessness — holds.**  Arm
  A equals the frozen tail-screen reference on every held-out prime and
  the frozen lifting rows on the dev primes, with matching rational tails
  and screen statistics; arm F reproduces the screen-set study's frozen
  arm-F numbers exactly on every prime — relation count, rational tail,
  rejection and pass counts, and the full certification statistic block
  (fires, cells_screened, skips, inconclusive, mod_add_calls, dev
  re-certification counts); arms G and H produce identical rows to arm A
  on every prime.
- **P2 subset monotonicity + exact cross-study equalities — holds**
  (theorem-backed).  Every stack arm rejects at least the pair's cells on
  every prime; rejections(F) equals the frozen screen-set arm-D counts
  (152/0/186/54/30) and rejections(G) = rejections(H) equal the frozen
  arm-E counts (152/0/190/58/38) exactly — the certification screen
  never changes the dependency screen's rejection counts.
- **P3 tail reduction — P3a holds, P3b misses.**  P3a: tail(G) and
  tail(H) are at most tail(A) on every prime, strict wherever rejections
  strictly increase: -50.6% (G, p=43), -20.8% (p=59), -51.4% (p=101),
  -53.7% (p=103), -59.9% (p=107).  P3b (the measured dominance bet):
  tail(G) == tail(F) held at p=31/59/83/109 and tail(G) < tail(F) held
  at all three strict primes (-1,848 at p=101, -1,648 at p=103, -2,896 at
  p=107), but **missed at p=43**: tail(G) = 21,344 > tail(F) = 20,944.
- **P4 the stack — holds.**  Arm G's rational tail is strictly below arm
  A's on every active prime: -50.6% (p=43), -20.8% (p=59), -51.4%
  (p=101), -53.7% (p=103), -59.9% (p=107); equal on the three vacuous
  primes.
- **P5 targets — holds** (section 3.2).

## 4. Observations (measurements, not predictions)

1. **The p=43 miss has an exact mechanism.**  At p=43 the singletons
   `{1009}` and `{1013}` reject the same count of cells (152) but
   different sets.  Arm F's 56 survivors all fire at 1009; arm G's 56
   survivors include 4 cells that are **inconclusive** at 1009 (a Mazur
   order annihilates the reduction) and each pays rational certification
   instead: the tail delta is exactly +400 = 4 x 100, so the
   100-rational-ops-per-certified-cell constant reproduces on the
   inconclusive path too.  `[pcc:unverified]`
2. **The dedicated cert prime fixes the mechanism.**  Arm H (cert @
   1013) has zero inconclusives at p=43 — those four cells fire at 1013 —
   and its tail there equals arm F's (20,944).  Arm H's tail is at most
   arm G's on every prime (strictly lower at p=43 by 400) and equals arm
   G's at p=59/101/103/107.  `[pcc:unverified]`
3. **Arm H versus the frozen pair (observation, not a frozen bet).**
   tail(H) cuts tail(A) by -51.5% (p=43), -20.8% (p=59), -51.4% (p=101),
   -53.7% (p=103), -59.9% (p=107).  `[pcc:unverified]`
4. **The dominance bet held at every strict prime.**  tail(G) versus
   tail(F): -1,848 (p=101), -1,648 (p=103), -2,896 (p=107) — the
   screen-set study's measured E-over-D dominance transferred to the
   stack tail at all three primes where it was strict; it broke only
   where the no-cert tails were equal (p=43), because equal tail *totals*
   do not imply equal survivor-set composition with respect to the cert
   screen's per-cell behavior.  `[pcc:unverified]`
5. **Bad-reduction skips move with the survivor set.**  p=101: arm F has
   4 skips (singular reduction mod 1009) among its survivors; arm G's
   survivors have none (those cells are rejected by `{1013}` first).
   p=103: arm F has 2 inconclusives; arm G has none (rejected by
   `{1013}` before the cert screen).  `[pcc:unverified]`
6. **The dev-phase rational re-certification control agrees in full on
   all three cert arms**: at p=43, F re-checks 56/56, G 52/52, H 56/56.
   `[pcc:unverified]`
7. **p=31, 83, 109 are vacuous for this study** (no cell reaches the
   dependency screen / no eligible representative pair), matching the
   frozen panels.  `[pcc:unverified]`
8. **Measured wall time, disclosed.**  One complete panel run (8 primes x
   4 arms + targets) took ~1 min under `exp compute` on the shared
   machine (the debug-mode unit test took 498 s).  Two frozen sequential
   runs produced byte-identical output.  No timing claim is made.
   `[pcc:unverified]`

## 5. Interpretation (labelled separately from measurements)

The dominance bet was directionally right and structurally incomplete:
the singleton `{1013}` does reject more cells and does cut the stack tail
wherever the no-cert dominance was strict, but equal no-cert tail totals
do not transfer to the stack when the survivor sets differ — the cert
screen's per-cell behavior (inconclusive -> rational certification,
skips, fires) is sensitive to *which* cells survive, not just how many.
The frozen protocol caught this exactly as designed: the bet had an
explicit falsifier, the miss is retained as a disclosed negative, and the
mechanism is exact down to the 100-op constant.

The dedicated certification prime (arm H) is the clean outcome of this
study: it dominates arm G on this corpus (tail at most G everywhere,
strictly lower at p=43), it removes the inconclusive amplification, and
it cuts the frozen pair's tail by 20.8-59.9% on every non-vacuous prime
at the same counter-class boundaries as the frozen stack.  Per the frozen
decision rule (H adopted when its numbers are recorded and no hard
control fails), H is the adopted cost-polish stack of this line; its
advantage over F and G is an observation on this corpus, not a frozen
bet.

The cert-prime x survivor-set interaction (section 4.1) is the new open
mechanism: the certification prime's quality on *the cells that survive
the dependency screen* is corpus- and bound-dependent.  A bound-8 corpus
showed one such interaction (p=43); whether it persists when the box
widens is the named next step.

## 6. Limits and retained negatives

- Toy fields only (p <= 109), bound 8, this source curve.  No asymptotic
  rate, no wall-time gain, no general arbitrary-target algorithm, no
  impossibility theorem.
- The P3b dominance bet is a **retained negative** with an exact
  mechanism (section 4.1): equal no-cert tail totals do not imply equal
  stack tails when the survivor sets differ.  The bet held at every
  strict prime; it broke at the one equality prime it was frozen on.
- Arm H's adoption is measurement-based (frozen decision rule), not a
  frozen bet: no prediction was frozen on H versus F or H versus A.
- The p=43 inconclusive interaction is one data point; whether the
  cert-prime x survivor-set mechanism persists at wider bounds or other
  corpora is open (named next step).
- Toolchain disclosure: this study's binary was built with the default
  rustup toolchain, rustc 1.98.1; the frozen references were produced by
  rustc 1.100.1 (stable), so arm A's byte-identity against them and arm
  F's byte-identity against the screen-set frozen numbers are also
  cross-toolchain reproducibility data points for this deterministic
  panel.
- No `PCC-*` id is minted; the original 32-pair corpus is not replayed;
  no timing or isolation-tier claim is made.

## 7. Sources checked

- research-kb `search_knowledge` 2026-12-16 (catalog revision
  `60cbb2d67f504d5689d28ad66770ed53`): three queries on certification
  primes, dependency-screen prime sets and mod-prime non-torsion checks —
  all hits are this thread's own internal notes; no prior art on the
  dedicated certification prime or the singleton dominance bet; a miss is
  not evidence of absence (recorded in the freeze-time research notes).
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed, as in every predecessor study).
- Frozen predecessor evidence (read-only): `cheon_tail_screen_20261214/
  results.json` (SHA-256 `186a3c97...75ed`), `cheon_lifting/results.json`
  (`aced3ff...f229`), `cheon_screen_set_20261215/results.json`
  (`fb8c9e7e...c616`); certification-screen REPORT (the untested
  dedicated cert prime).

## 8. Reproduction

```sh
# unit control (1 test in suite/src/cryptanalysis/cheon_singleton_cert.rs:
# p=43 small-run continuity, all four arms agree row-for-row, the frozen
# panel's 16 relations at p=43 reproduced; debug mode, ~8 min):
cd suite && cargo test --release --lib cryptanalysis::cheon_singleton_cert

# panel (two complete sequential runs, ~1 min each; results.json and
# results-replay.json must be byte-identical), then:
cargo build --release --offline --manifest-path research/prime_field_relation_next_20261211/cheon_singleton_cert_20261216/Cargo.toml
./suite/target/release/cheon-singleton-cert-replay --input research/prime_field_relation_next_20261211/cheon_singleton_cert_20261216/input.json --output results.json
python3 research/prime_field_relation_next_20261211/cheon_singleton_cert_20261216/validate_evidence.py
python3 research/prime_field_relation_next_20261211/cheon_singleton_cert_20261216/render_report.py
```