# Frozen protocol: dependency-screen prime-set study for the Cheon tail

Study id: `CHEON-SCREEN-SET-20261215`. Frozen 2026-12-15 before
implementation outcomes or relation rows. Toy/public mathematics only.
Every result is producer-side `[pcc:unverified]`; no PCC claim,
asymptotic rate, wall-time result or deployed-target experiment is
permitted.

Successor of the merged cost line (`CHEON-TAIL-SCREEN-20261214` ->
`CHEON-WIDENING-REGIME-20261215` -> `CHEON-CERT-SCREEN-20261215`, PRs
#2928, #2942, #2953). The certification-screen study closed P4 with an
exact mechanism: the frozen dependency screen passes a cell at the first
prime that finds a relation-box witness (or when reduction is bad), so a
rejection requires *every* prime in the set to have good reduction and no
witness. Two consequences, both theorems of the frozen `screen_cell`
logic:

1. **Subset monotonicity.** For prime sets `S ⊆ T`, every cell rejected
   by `T` is rejected by `S` (the rejection condition is strictly weaker
   for the smaller set): `rejections(S) ⊇ rejections(T)`.
2. **Losslessness for any set.** A cell with a rational relation
   `(a,b)` in the box passes every set: at each prime, either reduction
   is bad (the cell passes unconditionally) or the relation reduces to a
   witness in the screen's box convention.

So a *smaller* dependency-screen set is the direction the P4 data
points, and the certification-screen REPORT names it as the next step.
This study measures it.

## 1. Question and corpus

Does the single-prime dependency screen `{1009}` (and `{1013}`) reject
at least as many cells as the frozen pair `{1009,1013}` on every prime
of the frozen tail-screen corpus, does it cut the rational tail, and
does the full stack (single prime + certification screen) strictly beat
the frozen pair screen?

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

- **Arm A (control):** the frozen tail-screen configuration — dependency
  screen `{1009,1013}`, no certification screen. Its relation rows and
  target controls must equal the frozen tail-screen results byte-for-byte
  (committed reference SHA-256 `186a3c9710acbfc2673e81896ec00df24023c6763872c9ff8c04959fc93e75ed`).
- **Arm D:** dependency screen `{1009}` (single), no certification
  screen.
- **Arm E:** dependency screen `{1013}` (single), no certification
  screen — the data-driven choice between singletons is measured, not
  assumed.
- **Arm F:** dependency screen `{1009}` plus the certification screen at
  `ell_c=1009` (the full cost-polish stack; the certification screen is
  the merged `CHEON-CERT-SCREEN-20261215` instrument, placed after the
  dependency screen as there).

Targets: coordinate-only, bound 8, on every prime, every nonzero `d` in
`1..r-1`, on arms A and F. Recovery sets must be identical across arms.

## 3. Controls and invalid-run rules

- **Continuity:** arm A equals the frozen tail-screen results row-for-row
  (committed validation script against the frozen reference, including
  rational tails and screen statistics).
- **Losslessness:** arms D, E and F produce identical relation rows and
  target recovery sets to arm A on every prime (row-level, provenance
  fields stripped where present).
- **Theorem control:** subset monotonicity is checked per prime —
  `rejections(D) >= rejections(A)` and `rejections(E) >= rejections(A)`.
  This is a theorem of the frozen screen logic; a violation is an
  implementation bug, never a mathematical result.
- **Dev-phase re-certification:** every implication-certified cell of
  arm F on the dev primes is independently re-certified rationally;
  disagreement is a hard failure (carried from the certification-screen
  study).
- **Mutation controls** carry over from the certification-screen study.
- **Byte replay:** run the complete panel twice; `results.json` and
  `results-replay.json` must be byte-identical. The second run is
  repeatability, not independent replication.
- Any crash, timeout, incomplete enumeration or invalid control is
  inconclusive/failed infrastructure, never a mathematical zero.

## 4. Predictions

`PREDICTIONS.json` is frozen before outcomes:

- **P1 (continuity + losslessness):** arm A equals the frozen
  tail-screen results; arms D, E and F produce identical relation rows
  and target recovery sets to arm A on every prime.
- **P2 (subset monotonicity):** `rejections(D) >= rejections(A)` and
  `rejections(E) >= rejections(A)` on every prime (theorem-backed).
- **P3 (tail reduction):** `tail(D) <= tail(A)` and `tail(E) <= tail(A)`
  on every prime, strict wherever the rejection count strictly increases;
  `tail(F) < tail(D)` wherever the certification screen fired at least
  once on the prime, equal otherwise.
- **P4 (the stack):** `tail(F) < tail(A)` on every prime with at least
  one dependency-screen rejection or one certification-screen firing;
  tails equal on primes with neither.
- **P5 (targets):** identical recovery sets across arms A and F on every
  prime; every returned candidate coordinate-checked and correct.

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
`research_notes/prime_field_relation_next_20261211/cheon_screen_set_20261215.md`.

Any protocol, corpus, parameter, prediction or cost-boundary change
requires a dated pre-outcome amendment and new hashes; post-outcome
changes cannot redefine the frozen gates.
