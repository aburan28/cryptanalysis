# Frozen protocol: mod-prime Mazur certification screen for the Cheon tail

Study id: `CHEON-CERT-SCREEN-20261215`. Frozen 2026-12-15 before
implementation outcomes or relation rows. Toy/public mathematics only.
Every result is producer-side `[pcc:unverified]`; no PCC claim,
asymptotic rate, wall-time result or deployed-target experiment is
permitted.

This is the documented cost-polish successor of the merged line
(`CHEON-H-XEDN-4A5B50-FIXEDBASE-20261211` -> `CHEON-SILENT-SELECTOR-
20261214` -> `CHEON-TAIL-SCREEN-20261214` -> `CHEON-WIDENING-REGIME-
20261215`, PRs #2895, #2928, #2942). The widening regime closed the
family's promotion question at these sizes (alias-only, strong bounded
negative); the remaining lever is the rational tail's fixed cost: on
every cell that survives the dependency screen, the pipeline certifies
both points non-torsion over the rationals (Mazur orders, ~140-280
rational operations per cell) before searching the `|a|,|b|<=8` box.
This study replaces part of that fixed cost with a cheap exact screen
and measures a third dependency-screen prime for a uniform cut.

## 1. Question and corpus

Can a **mod-prime Mazur certification screen** prove both lifted points
non-torsion in `E(F_ell)` — skipping the rational certification for most
cells — losslessly, and does a **third dependency-screen prime** raise
the cumulative rejection rate toward a uniform cut?

The corpus is the frozen tail-screen panel's: development primes 31, 43
(pairwise control cells) and held-out primes 59, 83, 101, 103, 107, 109,
all at the frozen bound `|a|,|b|<=8`, cell domain carried over unchanged
(`t_max=64`, four representatives, shifts `[-8,8]`, base `[G,...,kG]`,
`k=min(6,r-1)`), source curve `E0: y^2 = x(x^2 - x + 16)`. The original
H-XEDN-4a5b50 32-pair corpus is VLT1 ciphertext remotely and is not
claimed to be replayed.

## 2. The certification screen (exact, sound by reduction + Mazur)

For a cell whose lift curve is `E: Y^2=X(X^2+AX+B)` with integer global
points `P=(sigma*t^2, t*w)`, `Q=(tau*u^2, u*z)`, and the frozen
certification prime `ell_c = 1009`:

1. If `ell_c | disc(E) = B(A^2-4B)`: the screen cannot decide; the cell
   takes the rational certification (counted as a skip).
2. Reduce `P`, `Q` modulo `ell_c` (non-negative residues; affine integer
   points reduce to affine points on the nonsingular reduction).
3. Compute `[k]P_bar` and `[k]Q_bar` for every `k` in Mazur's torsion
   order list `{2,3,4,5,6,7,8,9,10,12}` by iterated addition.
4. If `[k]P_bar = O` or `[k]Q_bar = O` for any such `k`: inconclusive —
   the point may be non-torsion with `k | ord(P_bar)`; take the rational
   certification. If no `k` in the list annihilates either reduction:
   **both points are certified non-torsion by implication** — a rational
   torsion point of order `n <= 12` would reduce to a point of order
   dividing `n`, so `[n]P = O` forces `[n]P_bar = O`; none of the Mazur
   orders does, and order 1 is the identity, excluded because the lifted
   points are affine and nonzero. The rational certification is skipped.

The screen is sound (the argument above is a proof, not a heuristic);
an implication-certified cell produces exactly the relation rows the
rational certification would have produced, because the rows depend only
on the points and the box, not on the certification path. The relation
rows record which certification path fired (`certification_path`:
`"rational"` or `"mod_prime_mazur"`); the frozen schema is unchanged
when the screen is disabled.

**Screen placement.** After the dependency screen passes (a cell the
dependency screen rejects never reaches certification) and before the
rational certification and the `|a|,|b|<=8` dependency search. The
dependency search itself is unchanged.

**Cost model.** Charged API operations only; the screen's small-field
work is a separate counter class (`cert_mod_add_calls`,
`cert_witness_checks`) and is never folded into rational totals. The
compared quantity is the rational tail. No cross-class total, no timing
tier, no benchrec benchmark.

## 3. Arms

Each arm runs the full selector pipeline (same-sign solver + mixed-sign
box fallback) on the corpus, paired on identical inputs:

- **Arm A (control):** the frozen tail-screen configuration — dependency
  screen primes `{1009, 1013}`, no certification screen. Its relation
  rows and target controls must equal the frozen tail-screen results
  byte-for-byte (the committed reference is in-tree at SHA-256
  `186a3c9710acbfc2673e81896ec00df24023c6763872c9ff8c04959fc93e75ed`).
- **Arm B:** dependency screen `{1009, 1013}` **plus the certification
  screen** at `ell_c = 1009`.
- **Arm C:** dependency screen `{1009, 1013, 1019}` (third prime), no
  certification screen.

Targets: coordinate-only, bound 8, on every prime, every nonzero
`d` in `1..r-1`, on arms A and B (arm C's target runs are optional and
not part of the frozen predictions). Recovery sets must be identical
across arms.

## 4. Controls and invalid-run rules

- **Continuity:** arm A equals the frozen tail-screen results row-for-row
  (committed validation script against the frozen reference).
- **Losslessness:** arms B and C produce identical relation rows and
  target recovery sets to arm A on every prime.
- **Soundness control:** every implication-certified cell is
  independently re-certified rationally in the dev-phase cells (p=31, 43)
  and the two certifications must agree; on held-out cells the
  implication is accepted by the proof obligation (REPORT section).
- **Mutation controls** carry over (on-curve `+1`, coefficient `a+1`,
  off-curve generator; perturbing the Mazur check's order list must
  change the fired set).
- **Byte replay:** run the complete panel twice; `results.json` and
  `results-replay.json` must be byte-identical.
- Any crash, timeout, incomplete enumeration or invalid control is
  inconclusive/failed infrastructure, never a mathematical zero.

## 5. Predictions

`PREDICTIONS.json` is frozen before outcomes:

- **P1 (continuity + losslessness):** arm A equals the frozen
  tail-screen results; arms B and C produce identical relation rows and
  target sets to arm A on every prime.
- **P2 (the screen fires):** on cells where the dependency screen
  passed, the certification screen proves non-torsion for at least 90%
  of cells on both points.
- **P3 (tail reduction):** arm B's rational tail is strictly below arm
  A's on every non-vacuous cell where the certification screen fired at
  least once; cells with zero firings have an equal tail.
- **P4 (third prime):** arm C's cumulative rejection rate is at least
  arm A's on every cell and at least 60% on p=103 (the cell where the
  frozen two-prime screen reached 44.2%).
- **P5 (targets):** identical recovery sets across arms; every returned
  candidate coordinate-checked and correct.

## 6. Resources and artifacts

One local CPU process per arm under `exp compute` (arms may run in
parallel processes; the driver is per-arm deterministic), no GPU/cloud,
at most 45 minutes per release build, 120 minutes per complete arm run,
2 GiB memory. Retain `results.json`, `results-replay.json`, compact
`summary.json`, `environment.json`, source/binary hashes, `REPORT.md`,
`diagram.svg` and `REPORT.pdf`, the validation script, plus
`research_notes/prime_field_relation_next_20261211/cheon_cert_screen_
20261215.md`.

Any protocol, corpus, parameter, prediction or cost-boundary change
requires a dated pre-outcome amendment and new hashes; post-outcome
changes cannot redefine the frozen gates.