# Frozen protocol: bound-16 certification-prime interaction study for the Cheon tail

Study id: `CHEON-BOUND16-CERT-20261216`. Frozen 2026-12-16 before
implementation outcomes or relation rows. Toy/public mathematics only.
Every result is producer-side `[pcc:unverified]`; no PCC claim,
asymptotic rate, wall-time result or deployed-target experiment is
permitted.

Successor of the merged cost line (`CHEON-TAIL-SCREEN-20261214` ->
`CHEON-WIDENING-REGIME-20261215` -> `CHEON-CERT-SCREEN-20261215` ->
`CHEON-SCREEN-SET-20261215` -> `CHEON-SINGLETON-CERT-20261216`, PRs
#2928, #2942, #2953, #2960, #2966). The singleton-cert study closed with
an exact mechanism at p=43: the two singleton screens `{1009}` and
`{1013}` reject the same count of cells (152) but *different sets*, and
the certification screen amplifies the difference — arm G's four
inconclusive survivors (a Mazur order annihilates the reduction at the
cert prime) each pay rational certification instead of skipping it,
+400 = 4 x 100 rational ops. That is one data point at bound 8.

Two structural facts drive this study:

1. **The witness box scales with the relation bound.** The frozen
   `screen_cell` scans `ai in 1..=bound`, `bi in -bound..=bound` for a
   relation-box witness at each prime. At bound 16 the scanned box is
   33 x 33 per prime instead of 17 x 17, so the rejection structure
   itself changes with the bound.
2. **Bound monotonicity of rejections (theorem).** A cell rejected at
   the wider bound found no witness in the wider box at every prime;
   the narrower box is contained in the wider box, so the cell is also
   rejected at the narrower bound: `rejections(bound 16) ⊆
   rejections(bound 8)` per arm, count-wise. Box containment plus the
   frozen instrument's exhaustive enumeration makes the relation-count
   monotonicity (bound 16 count >= bound 8 count) part of the same
   argument. A violation is an implementation finding, never a
   mathematical result.

The singleton-cert study's adopted stack is arm H (`{1013}` +
certification screen at `ell_c=1013`). This study freezes the same
corpus structure at bound 16 and measures whether the cert-prime x
survivor-set interaction persists at the wider box and whether H still
dominates G.

## 1. Question and corpus

Does the cert-prime × survivor-set interaction (inconclusive
amplification) persist at bound 16, and does the adopted stack H
(`{1013}` + cert @ 1013) still dominate G (`{1013}` + cert @ 1009) and
cut the frozen pair's rational tail on every active prime?

Corpus: the frozen tail-screen panel's structure carried over —
development primes 31, 43 and held-out primes 59, 83, 101, 103, 107,
109, source curve `E0: y^2 = x(x^2 - x + 16)`, cell domain `t_max=64`,
four representatives, shifts `[-8,8]`, base `[G,...,kG]`, `k=min(6,r-1)`
— with the relation coefficient bound widened to `|a|,|b|<=16`. The
bound-16 cell domain is a new held-out input set, committed and frozen
here before any run. The original H-XEDN-4a5b50 32-pair corpus is VLT1
ciphertext remotely and is not claimed to be replayed.

## 2. Arms

Each arm runs the full selector pipeline (same-sign solver + mixed-sign
box fallback) on the corpus, paired on identical inputs:

- **Arm A (control):** dependency screen `{1009,1013}`, no certification
  screen.
- **Arm F:** dependency screen `{1009}` plus the certification screen at
  `ell_c=1009`.
- **Arm G:** dependency screen `{1013}` plus the certification screen at
  `ell_c=1009`.
- **Arm H:** dependency screen `{1013}` plus the certification screen at
  `ell_c=1013` (the adopted stack of the singleton-cert study).

Targets: coordinate-only, bound 16, on every prime, every nonzero `d` in
`1..r-1`, on arms A and H. Recovery sets must be identical across arms.

The driver composes the existing frozen instruments
(`evaluate_cell_selector` per prime set; `evaluate_cell_cert_screen` with
its dev-phase rational re-certification control); no change to the screen
or certification code.

## 3. Controls and invalid-run rules

- **Losslessness:** arms F, G and H produce identical relation rows and
  target recovery sets to arm A on every prime (row-level, provenance
  fields stripped where present).
- **Theorem controls:** subset monotonicity is checked per prime —
  `rejections(F) >= rejections(A)`, `rejections(G) >= rejections(A)` and
  `rejections(H) >= rejections(A)`; bound monotonicity is checked per
  arm against the frozen bound-8 evidence (committed reference
  `cheon_singleton_cert_20261216/results.json`, SHA-256
  `ecaab15769756b6a88bd85594a534d9823d14ebd82ba0264219b47aca07ec2f4`):
  `rejections(arm, bound 16) <= rejections(arm, bound 8)` and
  `relations(arm, bound 16) >= relations(arm, bound 8)` on every prime.
  A violation is an implementation finding, never a mathematical result.
- **Dev-phase re-certification:** every implication-certified cell of
  arms F, G and H on the dev primes is independently re-certified
  rationally; disagreement is a hard failure (carried from the
  certification-screen study).
- **Mutation controls** carry over from the certification-screen study.
- **Byte replay:** run the complete panel twice; `results.json` and
  `results-replay.json` must be byte-identical. The second run is
  repeatability, not independent replication.
- Any crash, timeout, incomplete enumeration or invalid control is
  inconclusive/failed infrastructure, never a mathematical zero.

## 4. Predictions

`PREDICTIONS.json` is frozen before outcomes. Summary:

- **P1 (losslessness + bound monotonicity):** arms F, G and H produce
  identical relation rows to arm A on every prime; every arm's relation
  count at bound 16 is at least its frozen bound-8 count (box
  containment + exhaustive enumeration).
- **P2 (subset monotonicity + bound monotonicity of rejections):**
  `rejections(F/G/H) >= rejections(A)` on every prime, and
  `rejections(arm, bound 16) <= rejections(arm, bound 8)` against the
  frozen bound-8 evidence, per arm (theorem-backed).
- **P3 (tail reduction):** `tail(F) <= tail(A)`, `tail(G) <= tail(A)`
  and `tail(H) <= tail(A)` on every prime, strict wherever the rejection
  count strictly increases.
- **P4 (the stack):** `tail(H) < tail(A)` on every prime with at least
  one dependency-screen rejection or one certification-screen firing on
  arm H; tails equal on primes with neither.
- **P5 (targets):** identical recovery sets across arms A and H on every
  prime; every returned candidate coordinate-checked and correct.

**No frozen bet** on the interaction itself: the per-prime comparison of
`tail(G)` versus `tail(F)` and the inconclusive counts at bound 16 are
recorded as a measurement either way — the survivor-set composition at
the wider box has no frozen direction.

## 5. Cost model and resources

Charged API operations only; the dependency screen's and the
certification screen's small-field work stay in their own counter
classes and are never folded into rational totals. The compared quantity
is the rational tail. No cross-class total, no timing tier, no benchrec
benchmark.

One local CPU process per run under `exp compute` (the driver is
per-prime deterministic), no GPU/cloud, at most 45 minutes per release
build, 120 minutes per complete panel run, 2 GiB memory. Retain
`results.json`, `results-replay.json`, compact `summary.json`,
`environment.json`, source/binary hashes, `REPORT.md`, `diagram.svg` and
`REPORT.pdf`, the validation script, plus
`research_notes/prime_field_relation_next_20261211/cheon_bound16_cert_20261216.md`.

Any protocol, corpus, parameter, prediction or cost-boundary change
requires a dated pre-outcome amendment and new hashes; post-outcome
changes cannot redefine the frozen gates.