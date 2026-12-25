# Report: Cheon bound-16 certification-prime interaction study

Study `CHEON-BOUND16-CERT-20261216`, thread `prime_field_relation_next_20261211`
(lane 9a cost-polish successor).  Every result here is a producer-side
assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted, no PCC claim
is made, and no timing claim is made.  Raw evidence: `results.json`
(SHA-256 `58d9b018249c54b4b3a217f5b2e3519e4b91b573467b74e9a40b6ce208cd01da`,
abbreviated `58d9b018...01da`), byte-identical replay `results-replay.json`,
`summary.json`, `validation.json`, `environment.json`, run logs.

## 1. Question and decision

**Question.**  The singleton-cert study (#2966) closed with an exact
mechanism at p=43: the two singleton screens reject the same count of
cells but *different sets*, and the certification screen amplifies the
difference — inconclusive survivors pay rational certification,
+400 = 4×100 rational ops.  The dependency screen's witness box scales
with the relation bound, so at bound 16 the rejection structure itself
changes.  Does the cert-prime × survivor-set interaction persist at the
wider box, and does the adopted stack H (`{1013}` + cert @ 1013) still
dominate G (`{1013}` + cert @ 1009) and cut the frozen pair's rational
tail on every active prime?

**Decision** `[pcc:unverified]`.  P1-P5 all hold on every cell, including
both frozen monotonicities: the bound-16 relation counts equal the frozen
bound-8 counts (box containment, equality — no new relations at the wider
box) and every arm's bound-16 rejection count is at most its bound-8
count (the wider witness box finds witnesses for more cells: arm A's
rejection rate falls from 55.8%/59.5%/44.2%/52.0% to
14.4%/9.9%/9.3%/8.0% at p=43/101/103/107).  The interaction **persists**
(arm G's inconclusive survivors pay +800 = 8×100 at p=43 and p=101; the
100-op constant reproduces), and the dedicated certification prime still
resolves it (H ≤ G everywhere).  But the singleton dominance **flipped**:
`{1009}` rejects *more* than `{1013}` at p=101/103/107 at bound 16 — the
reverse of bound 8 — so the G-versus-F tail comparison flips sign per
prime, and F (`{1009}`+cert@1009) now beats H at p=101/103/107 while H
beats F at p=43.  Per the frozen decision rule (P1-P4 hold), H is
adopted at bound 16; the flip is an observation, and the singleton choice
is bound-dependent — a named next step, not a frozen bet.

## 2. Corpus and protocol

Frozen before outcomes (freeze commit `b9d2c619d`, base
`9659d62820e65f08a92e9b15f8aab9d07e20062d`): `PROTOCOL.md`,
`PREDICTIONS.json`, `input.json`, `seed_manifest.json`, `FREEZE.json`.
Corpus: the frozen tail-screen panel's structure carried over —
development primes 31, 43; held-out primes 59, 83, 101, 103, 107, 109;
source curve `E0: y^2 = x(x^2 - x + 16)`; cell domain `t_max=64`, four
representatives, shifts `[-8,8]`, base `[G,...,kG]`, `k=min(6,r-1)` —
with the relation coefficient bound widened to `|a|,|b|<=16` (a new
held-out cell domain, frozen before any run).

Arms: **A** = frozen pair `{1009,1013}` (control); **F** = `{1009}` +
cert screen @ `ell_c=1009`; **G** = `{1013}` + cert screen @
`ell_c=1009`; **H** = `{1013}` + cert screen @ `ell_c=1013` (the adopted
stack of the singleton-cert study).  Coordinate-only targets at bound 16
on arms A and H.  The driver composes the existing frozen instruments; no
change to the screen or certification code.  Charged API operations only;
screen work in separate counter classes.  No timing claim.

The frozen theorems checked: subset monotonicity (`S ⊆ T` ⇒
`rejections(S) ⊇ rejections(T)`); bound monotonicity of rejections (a
cell rejected at the wider bound found no witness in the wider box at
every prime, hence also in the narrower box:
`rejections(bound 16) ⊆ rejections(bound 8)` per arm); box-containment
monotonicity of relation counts (the bound-8 box is contained in the
bound-16 box, so the count is non-decreasing).  A violation of any of
these is an implementation finding, never a mathematical result.

## 3. Results

### 3.1 Relations, tails and screen activity by prime

All four arms produce identical ordered relation rows on every prime (P1,
hard control in the driver and re-checked from the rows by the committed
validation script).  `[pcc:unverified]` throughout.

| p | phase | relations A/F/G/H | tail A | tail F | tail G | tail H | rejections A/F/G/H | cert F fires/screened (skips, inconc) | cert G fires/screened (skips, inconc) | cert H fires/screened (skips, inconc) |
|---|---|---|---|---|---|---|---|---|---|---|
| 31 | dev | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0/0/0 | 0/0 (0, 0) | 0/0 (0, 0) | 0/0 (0, 0) |
| 43 | dev | 16/16/16/16 | 235,098 | 180,788 | 169,418 | 168,618 | 30/60/70/70 | 148/148 (0, 0) | 130/138 (0, 8) | 138/138 (0, 0) |
| 59 | held | 2/2/2/2 | 2,670 | 2,470 | 2,470 | 2,470 | 0/0/0/0 | 2/2 (0, 0) | 2/2 (0, 0) | 2/2 (0, 0) |
| 83 | held | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0/0/0 | 0/0 (0, 0) | 0/0 (0, 0) | 0/0 (0, 0) |
| 101 | held | 1/1/1/1 | 306,072 | 213,686 | 223,822 | 223,022 | 24/82/74/74 | 160/164 (4, 0) | 164/172 (4, 4) | 172/172 (0, 0) |
| 103 | held | 4/4/4/4 | 102,962 | 66,154 | 76,090 | 76,090 | 8/32/24/24 | 52/54 (0, 2) | 58/62 (0, 4) | 58/62 (0, 4) |
| 107 | held | 4/4/4/4 | 60,746 | 39,108 | 41,542 | 41,542 | 4/18/16/16 | 32/32 (0, 0) | 34/34 (0, 0) | 34/34 (0, 0) |
| 109 | held | 0/0/0/0 | 0 | 0 | 0 | 0 | 0/0/0/0 | 0/0 (0, 0) | 0/0 (0, 0) | 0/0 (0, 0) |

### 3.2 Coordinate-only targets (bound 16, arms A and H identical)

`[pcc:unverified]`: recovery sets identical across arms on every prime
(P5), with the same recovery counts as the frozen bound-8 panel
(p=31: 0/1; p=43: 4/4; p=59: 2/2; p=83: 0/2; p=101: 5/10; p=103: 4/6;
p=107: 4/6; p=109: 0/1).  Every returned candidate coordinate-checked
and correct.

### 3.3 Prediction verdicts (frozen, recomputed independently)

The committed validation script recomputes every verdict from the raw
rows and reports it matches the driver's summary (`validation.json`,
`valid: true`):

- **P1 losslessness + bound monotonicity — holds.**  Arms F, G and H
  produce identical rows to arm A on every prime; every arm's bound-16
  relation count equals its frozen bound-8 count (0/16/2/0/1/4/4/0 —
  box containment with equality: the wider box adds no relations,
  consistent with the widening-regime finding that the family stays in
  the degree-through-three alias span).
- **P2 subset monotonicity + bound monotonicity of rejections — holds**
  (theorem-backed).  Every stack arm rejects at least the pair's cells on
  every prime; and every arm's bound-16 rejection count is at most its
  bound-8 count: arm A 116→30 (p=43), 144→24 (p=101), 38→8 (p=103),
  26→4 (p=107); arm F 152→60, 186→82, 54→32, 30→18; arms G/H
  152→70, 190→74, 58→24, 38→16.
- **P3 tail reduction — holds.**  tail(F/G/H) ≤ tail(A) on every prime,
  strict wherever rejections strictly increase: cuts vs arm A are
  23.1%/27.9%/28.3% (F/G/H, p=43), 7.5% (all, p=59),
  30.2%/26.9%/27.1% (p=101), 35.7%/26.1%/26.1% (p=103),
  35.6%/31.6%/31.6% (p=107).
- **P4 the stack — holds.**  Arm H's tail is strictly below arm A's on
  every active prime: -28.3% (p=43), -7.5% (p=59), -27.1% (p=101),
  -26.1% (p=103), -31.6% (p=107); equal on the three vacuous primes.
- **P5 targets — holds** (section 3.2).

## 4. Observations (measurements, not predictions)

1. **The interaction persists at bound 16, and the dedicated
   certification prime still resolves it.**  Arm G's inconclusive
   survivors: 8 at p=43, 4 inconclusive + 4 skips at p=101, 4 at p=103,
   0 at p=107.  Arm H (cert @ 1013) has zero inconclusives at p=43 and
   p=101 (fires 138/138 and 172/172) — the tail deltas are exactly
   +800 = 8×100 at both primes, so the 100-rational-ops-per-certified-
   cell constant reproduces at the wider box.  At p=103 the same 4 cells
   are inconclusive at *both* cert primes (a Mazur order annihilates the
   reduction mod 1009 and mod 1013 alike), so G and H tie there.
   `[pcc:unverified]`
2. **The singleton dominance flipped.**  At bound 8, `{1013}` rejected
   more than `{1009}` at p=101/103/107 (190>186, 58>54, 38>30).  At
   bound 16 the order reverses at those primes: `{1009}` rejects 82/32/18
   versus `{1013}`'s 74/24/16 — and at p=43 `{1013}` still rejects more
   (70 vs 60).  The G-versus-F tail comparison flips sign per prime:
   -11,370 (G better, p=43), +10,136/+9,936/+2,434 (F better,
   p=101/103/107).  `[pcc:unverified]`
3. **H versus F is mixed at bound 16.**  H beats F at p=43 (-12,170) and
   loses at p=101/103/107 (+9,336/+9,936/+2,434) — a consequence of
   observation 2.  H still dominates G everywhere (the dedicated cert
   prime's structural win is bound-independent), but the dependency
   singleton choice is bound-dependent.  `[pcc:unverified]`
4. **The wider box collapses the rejection rate.**  Arm A's cumulative
   rejection rate falls from 55.8%/59.5%/44.2%/52.0% (bound 8) to
   14.4%/9.9%/9.3%/8.0% (bound 16): the 33×33 witness box finds a
   relation-box witness for most cells that the 17×17 box rejected.  The
   rational tail grows with it (arm A p=43: 43,176→235,098) because more
   cells reach the tail.  `[pcc:unverified]`
5. **The dev-phase rational re-certification control agrees in full on
   all three cert arms**: at p=43, F re-checks 148/148, G 130/130, H
   138/138 (p=31 is vacuous).  `[pcc:unverified]`
6. **p=31, 83, 109 are vacuous for this study**, matching the frozen
   panels.  `[pcc:unverified]`
7. **Measured wall time, disclosed.**  One complete panel run took
   ~32-36 min under `exp compute` at bound 16 (the bound-8 panel took
   ~1 min; the debug-mode unit control took 7891 s).  Two frozen
   sequential runs produced byte-identical output.  No timing claim.
   `[pcc:unverified]`

## 5. Interpretation (labelled separately from measurements)

The bound widening moved three things at once, and the frozen protocol
separated them cleanly.  The relation output is invariant (box
containment, equality — the family stays in the alias span, matching the
widening regime).  The rejection structure moved exactly as the theorem
says (more witnesses in the wider box, fewer rejections, per arm).  And
the certification interaction persisted in its exact arithmetic
(+800 = 8×100 at two primes), with the dedicated certification prime
still the structural fix — that part is bound-independent.

What did *not* transfer is the singleton choice: which dependency prime
rejects more is a property of the corpus *and the box width*, not of the
prime alone.  The bound-8 dominance of `{1013}` reversed at three of
four active primes at bound 16.  The cost-polish line now has a
two-parameter design space — dependency singleton × certification prime —
whose optimum is bound-dependent, and the missing corner
(`{1009}` + cert @ 1013, not a frozen arm here) is unmeasured.

## 6. Limits and retained negatives

- Toy fields only (p ≤ 109), bounds 8 and 16, this source curve.  No
  asymptotic rate, no wall-time gain, no general arbitrary-target
  algorithm, no impossibility theorem.
- The singleton dominance flip (observation 2) is a bound-16 measurement
  on this corpus; bound 32 was not run.  The per-bound singleton
  selection is a named next step and must be frozen before it becomes a
  bet.
- The missing corner (`{1009}` + cert @ 1013) was not a frozen arm; its
  numbers are unknown, not zero.
- At p=103 the cert-prime choice is inert (the same 4 cells inconclusive
  at both primes) — the interaction's resolution is prime-dependent, not
  universal.
- Toolchain disclosure: this study's binary was built with the default
  rustup toolchain, rustc 1.98.1; the frozen bound-8 reference was
  produced by rustc 1.100.1 (stable), so the bound monotonicity checks
  against it are also cross-toolchain reproducibility data points.
- No `PCC-*` id is minted; the original 32-pair corpus is not replayed;
  no timing or isolation-tier claim is made.

## 7. Sources checked

- research-kb `search_knowledge` 2026-12-16 (catalog revision
  `60cbb2d67f504d5689d28ad66770ed53`): two queries — relation-bound /
  witness-box widening monotonicity, and certification-screen
  inconclusive amplification — all hits internal notes from other
  threads; no prior art on the box-width × certification-screen
  interaction; a miss is not evidence of absence (recorded in the
  freeze-time research notes).
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed, as in every predecessor study).
- Frozen predecessor evidence (read-only):
  `cheon_singleton_cert_20261216/results.json` (SHA-256
  `ecaab157...2f4` — the bound-8 reference for the monotonicity checks),
  `cheon_screen_set_20261215/results.json` (`fb8c9e7e...c616`);
  widening-regime REPORT (the alias-span finding cited in section 3.3).

## 8. Reproduction

```sh
# unit control (1 test in suite/src/cryptanalysis/cheon_bound16_cert.rs:
# p=43 bound-16 small-run continuity, all four arms agree row-for-row,
# box containment holds; debug mode, ~2h 11min):
cd suite && cargo test --release --lib cryptanalysis::cheon_bound16_cert

# panel (two complete sequential runs, ~32-36 min each; results.json and
# results-replay.json must be byte-identical), then:
cargo build --release --offline --manifest-path research/prime_field_relation_next_20261211/cheon_bound16_cert_20261216/Cargo.toml
./suite/target/release/cheon-bound16-cert-replay --input research/prime_field_relation_next_20261211/cheon_bound16_cert_20261216/input.json --output results.json
python3 research/prime_field_relation_next_20261211/cheon_bound16_cert_20261216/validate_evidence.py
python3 research/prime_field_relation_next_20261211/cheon_bound16_cert_20261216/render_report.py
```