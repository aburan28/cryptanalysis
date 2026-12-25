# Frozen protocol: singleton-certification study for the Cheon tail

Study id: `CHEON-SINGLETON-CERT-20261216`. Frozen 2026-12-16 before
implementation outcomes or relation rows. Toy/public mathematics only.
Every result is producer-side `[pcc:unverified]`; no PCC claim,
asymptotic rate, wall-time result or deployed-target experiment is
permitted.

Successor of the merged cost line (`CHEON-TAIL-SCREEN-20261214` ->
`CHEON-WIDENING-REGIME-20261215` -> `CHEON-CERT-SCREEN-20261215` ->
`CHEON-SCREEN-SET-20261215`, PRs #2928, #2942, #2953, #2960). The
screen-set study measured that the singleton `{1013}` dominates the
singleton `{1009}` on the frozen corpus: arm E rejected at least as many
cells as arm D everywhere and had the lower rational tail everywhere,
strictly lower at p=101 (-1,848), p=103 (-1,848) and p=107 (-3,696). The
certification-screen study's limits noted a dedicated certification prime
was never tested (the screen reuses the dependency prime 1009). This
study freezes both questions: does the measured dominance survive in the
full stack, and does a dedicated certification prime change anything?

The two theorems of the frozen screen logic carry over unchanged:

1. **Subset monotonicity.** For prime sets `S ⊆ T`, `rejections(S) ⊇
   rejections(T)` — a smaller set rejects at least as many cells.
2. **Losslessness for any set.** A cell with a rational relation `(a,b)`
   in the box passes every set: at each prime, either reduction is bad
   (the cell passes unconditionally) or the relation reduces to a witness
   in the screen's box convention.

A third structural fact, also theorem-backed given the instrument order
(dependency screen first, certification screen second): the certification
screen never changes the dependency screen's rejection counts. So arm G's
dependency rejections must equal the screen-set study's frozen arm-E
counts exactly, and arm F's must equal its frozen arm-D counts.

## 1. Question and corpus

Does the measured `{1013}`-over-`{1009}` dominance survive in the full
stack (arm G = `{1013}` + certification screen at `ell_c=1009`, versus
arm F = `{1009}` + certification screen at `ell_c=1009`), and does a
dedicated certification prime (arm H = `{1013}` + certification screen at
`ell_c=1013`) change the stack's behavior?

Corpus: the frozen tail-screen panel's, carried over unchanged —
development primes 31, 43 and held-out primes 59, 83, 101, 103, 107,
109, all at the frozen bound `|a|,|b|<=8`, cell domain `t_max=64`, four
representatives, shifts `[-8,8]`, base `[G,...,kG]`, `k=min(6,r-1)`,
source curve `E0: y^2 = x(x^2 - x + 16)`. The original H-XEDN-4a5b50
32-pair corpus is VLT1 ciphertext remotely and is not claimed to be
replayed.

## 2. Arms

Each arm runs the full selector pipeline (same-sign solver + mixed-sign
box fallback) on the corpus, paired on identical inputs:

- **Arm A (continuity control):** the frozen tail-screen configuration —
  dependency screen `{1009,1013}`, no certification screen. Its relation
  rows must equal the frozen tail-screen results row-for-row (committed
  reference SHA-256
  `186a3c9710acbfc2673e81896ec00df24023c6763872c9ff8c04959fc93e75ed`) on
  the held-out primes and the frozen lifting panel's rows on the dev
  primes (reference SHA-256
  `aced3ffba4464b72c6a7610642e9f4dbc7f6232c50d1d475e8a5d5c45dd8f229`).
- **Arm F (cross-study control):** dependency screen `{1009}` plus the
  certification screen at `ell_c=1009`. Its per-prime numbers must
  reproduce the screen-set study's frozen arm-F numbers exactly
  (reference SHA-256
  `fb8c9e7e17bb147e8926b01bf9542c881de7a44a8be60ce92e9537076b83c616`):
  relation count, rational tail, rejection and pass counts, and the
  certification screen's full statistic block (fires, cells_screened,
  skips, inconclusive, mod_add_calls, dev re-certification counts).
- **Arm G:** dependency screen `{1013}` plus the certification screen at
  `ell_c=1009` — the same certification prime as arm F, so G-versus-F
  isolates the dependency singleton choice.
- **Arm H:** dependency screen `{1013}` plus the certification screen at
  `ell_c=1013` — the dedicated certification prime; H-versus-G isolates
  the certification-prime choice. This dimension is a measurement, not a
  bet: no prediction is frozen on it.

Targets: coordinate-only, bound 8, on every prime, every nonzero `d` in
`1..r-1`, on arms A and G. Recovery sets must be identical across arms.

The driver composes the existing frozen instruments
(`evaluate_cell_selector` per prime set; `evaluate_cell_cert_screen` with
its dev-phase rational re-certification control); no change to the screen
or certification code.

## 3. Controls and invalid-run rules

- **Continuity:** arm A equals the frozen tail-screen results row-for-row
  on the held-out primes and the frozen lifting rows on the dev primes
  (committed validation script against the frozen references, including
  rational tails and screen statistics).
- **Cross-study continuity:** arm F reproduces the screen-set study's
  frozen arm-F numbers exactly on every prime (committed validation
  script against the frozen screen-set results).
- **Losslessness:** arms F, G and H produce identical relation rows and
  target recovery sets to arm A on every prime (row-level, provenance
  fields stripped where present).
- **Theorem controls:** subset monotonicity is checked per prime —
  `rejections(F) >= rejections(A)`, `rejections(G) >= rejections(A)` and
  `rejections(H) >= rejections(A)`. Exact cross-study equalities are
  checked against the frozen screen-set arm-D/arm-E counts. Both are
  theorems of the frozen screen logic; a violation is an implementation
  bug, never a mathematical result.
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

- **P1 (continuity + losslessness):** arm A equals the frozen references;
  arms F, G and H produce identical relation rows to arm A on every
  prime; arm F reproduces the screen-set study's frozen arm-F numbers.
- **P2 (subset monotonicity + exact cross-study equalities):**
  `rejections(F) >= rejections(A)`, `rejections(G) >= rejections(A)` and
  `rejections(H) >= rejections(A)` on every prime; `rejections(G) ==
  rejections(E_screen_set)` and `rejections(H) == rejections(E_screen_set)`
  and `rejections(F) == rejections(D_screen_set)` on every prime
  (theorem-backed: the certification screen runs after the dependency
  screen and never changes its rejection counts).
- **P3 (tail reduction):** `tail(G) <= tail(A)` and `tail(H) <= tail(A)`
  on every prime, strict wherever the rejection count strictly increases;
  and the measured dominance bet: `tail(G) == tail(F)` at
  p=31/43/59/83/109 and `tail(G) < tail(F)` at p=101/103/107 (the primes
  where the screen-set study measured `tail(E) < tail(D)`).
- **P4 (the stack):** `tail(G) < tail(A)` on every prime with at least
  one dependency-screen rejection or one certification-screen firing;
  tails equal on primes with neither.
- **P5 (targets):** identical recovery sets across arms A and G on every
  prime; every returned candidate coordinate-checked and correct.

No prediction is frozen on the arm-H-versus-arm-G certification-prime
dimension; it is recorded as a measurement either way.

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
`research_notes/prime_field_relation_next_20261211/cheon_singleton_cert_20261216.md`.

Any protocol, corpus, parameter, prediction or cost-boundary change
requires a dated pre-outcome amendment and new hashes; post-outcome
changes cannot redefine the frozen gates.