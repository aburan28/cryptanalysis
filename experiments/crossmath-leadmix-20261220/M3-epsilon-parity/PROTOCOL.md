# M3 — Global-lift audit: root numbers and Sha phantoms versus hardcore bits

**Lead**: Mythos v3 Lead 3 (answers/mythos-v3.md; claude-mythos-5-1) —
EPSILON-PARITY
**Fields mixed**: analytic number theory (root number w(E_0) = product of local
Tate numbers; Helfgott equidistribution) x Galois cohomology / arithmetic
statistics (2-descent, Sel^2, Cassels-Tate; Delaunay-Poonen-Rains distribution of
Sha[2]) x complexity (Blum-Micali halving; Goldreich-Levin: a predictor of
LSB(k) or any Z/2-linear function of the bits of k with advantage delta gives an
ECDLP algorithm in O(delta^-2 log N) oracle calls; to beat rho one needs
delta > p^-1/4).
**Status**: `open` — pre-registered, not run

## Claim

A global lift E_0/Q through integer lifts (x-hat_P, y-hat_P, x-hat_R, y-hat_R;
a_4, a_6 solved linearly) does not carry k in its root number or 2-Selmer/Sha
structure. Two obstructions: (1) decoupling — w_p = +1 because E_0 reduces to E at
p, and for l != p, w_l depends on the l-adic data of a_4, a_6 in Q, i.e. on
residues of the integer lifts mod l^j, which are a free lifting choice independent
of k once x_R mod p is fixed; (2) any correlation that survives is an efficiently
computable predicate of (P, kP) with advantage delta, hence a bit-security break.
Same for dim Sel^2 and the Sha[2] indicator: DPR heuristics give lift-independent
distributions. The lane is a hardcore-bit conjecture in disguise; it deserves one
empirical number, not a program.

## Cheapest discriminating test

p ~ 2^20, N prime; 10^4 random (P, k); two lifting rules (minimal lifts in [0,p);
randomized lifts). Compute w(E_0) with PARI `ellrootno` (the discriminant ~ p^6
factors in ~1 s; Tate's algorithm is 200 lines of Rust if PARI is absent).
Correlate w with LSB(k), MSB(k), (k/N), and 16 random Z/2-linear functions of the
bits of k. On a 10^3 subsample at p ~ 2^12 run `ellrank` for Sel^2 and correlate
dim Sel^2 and the Sha[2] indicator the same way. Cost: <= 3 core-hours. Expected
signal: all |rho| <= 0.03 (3 sigma), and no dependence on lifting rule.

## Pre-registered falsifier

|rho| > 0.05 for any fixed predicate, reproduced on a second curve with the
randomized lifting rule. Pass => both lanes close; fail => a bit-security break of
ECDLP, the most valuable outcome in the document.

## Merge map

Subsumes root number of a lift as a bit of k (IDEA-20261109-d9715b, unexamined)
and phantom points of Sha[2] (IDEA-20261109-d448ce, unexamined). Independent of
M2 (local) and M4 (function-field).

## Prior-art check

Refuted, not duplicated: IDEA-20261109-ccbcdc (dependent two-point lift — the
compatible-lift obstruction; different configuration — this lead measures
independent lifts and adds the Sel^2/Sha indicator and the hardcore-bit framing).
"hardcore": 0 hits in both corpora (verified 2026-12-21). Helfgott equidistribution
is about averages, not correlation with k — the null expectation is heuristic and
labelled as such.

## Cost and hardware

<= 3 core-hours; `exp compute`. Rust-first: Tate's algorithm in Rust if PARI is
absent (the suite may already carry reduction data — check before writing); the
Goldreich-Levin reduction is theorem-grade (Lean candidate).

## Launch

1. ecdb lookup for p ~ 2^20 prime-N curve.
2. Root-number correlation panel (two lifting rules, two curves).
3. Sel^2/Sha subsample at p ~ 2^12.
4. Apply the falsifier; close or celebrate.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 3.
- RESULT.md (pending — create when run).
