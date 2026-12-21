# M1 — Sidon ceiling on factor-base yield (theorem-grade yield bound)

**Lead**: Mythos v3 Lead 1 (answers/mythos-v3.md; claude-mythos-5-1, bounded retry,
2026-12-21) — SIDON-CEILING
**Fields mixed**: additive combinatorics (B_m/Sidon sets; the exact identity
sum_R D_m(R)^2 = N^-1 sum_chi |V-hat(chi)|^{2m}) x analytic number theory / l-adic
sheaves (Kohel-Shparlinski interval character-sum bound via the Lang-torsor sheaf)
x complexity (Goldreich-Levin / Akavia-Goldwasser-Safra list decoding).
**Status**: `open` — pre-registered, not run

## Claim

Let G = E(F_p), |G| = N, V subset G, v = |V|, D_m(R) = #{(P_1..P_m) in V^m :
sum P_i = R}. The number of unordered m-multisets is M = C(v+m-1, m), so
#{R : D_m(R) > 0} <= M for ANY V, while a uniformly random V of the same size
decomposes N(1-e^{-lambda})(1+o(1)) targets, lambda = M/N. Hence the yield beat of
any factor base over a random one is <= lambda/(1-e^{-lambda}) <= e/(e-1) ~ 1.58
in the balanced regime lambda <= 1, with equality iff V is a B_m set in G. This is
a theorem, independent of how V is defined, and it subsumes the refuted algebraic-
locus class and anything MOON-8 could learn. The second-moment identity sharpens
it: given Parseval sum |V-hat|^2 = Nv, the 2m-th moment is minimized at a flat
spectrum, which intervals already achieve up to (1+o(1)) by Kohel-Shparlinski. The
only way to deviate from flatness is correlation of 1_V with some nontrivial
chi; for N prime that is a hardcore predicate, so any coordinate-decidable V with
non-flat spectrum is already an ECDLP break. Corollary for Gowers: U^2 structure
of the log image is exactly the Pohlig-Hellman part; the U^3 residual is a sum over
the 4-dimensional eight-fold fibre product, and Deligne-type cancellation predicts
it indistinguishable from random.

## Cheapest discriminating test

ecdb curve with p ~ 2^20, N prime; full log table (16 MB). Bases of size
v ~ sqrt(N): V_rand, V_int = {x < v}, V_sidon = {aP : a in a Bose-Chowla B_2 set}
(needs the log table, fine for a toy), and on a second curve with rational E[2],
V_desc = 2E(F_p). For m = 2 compute the decomposable fraction exactly and
sum |V-hat|^4 by a length-N FFT in log-space. Cost: < 1 minute. Expected signal:
V_rand ~ V_int to within 1% (both near-flat), V_sidon at the ceiling
lambda/(1-e^{-lambda}), V_desc exactly the PH gain and nothing else. One-off U^3
check: exact ||.||_{U^3}^8 via p FFTs at p ~ 2^18 (hours on 64 threads), compared
against a random-function control.

## Pre-registered falsifier

Any coordinate-decidable base from the lab catalogue whose measured beat exceeds
lambda/(1-e^{-lambda}) at two primes (would contradict the theorem =>
implementation bug), or MOON-8 recovering on a prime-N curve a character
correlation > 4/sqrt(N) (would be a hardcore-bit break; publish immediately).

## Merge map

Subsumes Gowers U3 of the log image (6a9a3d), F1 unsupervised U2 character
learning (MOON-8), torsor/deck period (the deck group of the Lang torsor is E(F_p);
the period of a fibre point over R is ord(R), i.e. the DLP), and Lange-Winterhof
interpolation (their degree lower bounds are the same Weil-bound family; with the
ceiling, interpolating log on a structured base has no target). Independent of the
slope lanes.

## Cross-references (house lane)

L1 Quenched census measures the empirical rate function and tilt gain G; the
ceiling bounds G from above (<= 1.58 in the balanced regime) — L1 becomes the
measurement of where inside the proved ceiling the lab sits, and of the higher
cumulants the counting argument does not see. L5 Cubic inverse's band test is the
U^3 check predicted by this lead's corollary (both predict: indistinguishable from
random). Run the cheap L5/M1 FFT once to calibrate MOON-8 and the yield instrument
against the proved ceiling.

## Prior-art check

Refuted, not duplicated: b8d3b0 (energy of x(kP), L<p — different statistic),
algebraic-locus FB class (K1 counting — subsumed here as the random-base bound),
9b7fa3 (variance identity — reused as the kappa_2 floor). Heatmap: "sidon",
"bose-chowla", "hardcore": 0 hits (verified 2026-12-21). Kohel-Shparlinski interval
bound: standard theorem, cited not re-derived.

## Cost and hardware

< 1 minute per curve panel (log table + FFTs); U^3 one-off hours on 64 threads;
`exp compute`. Rust-first: the log-table FFT machinery exists (GM-1-style census);
the ceiling itself is a two-line counting + Fourier theorem (Lean candidate).

## Launch

1. ecdb lookup for a prime-N curve p ~ 2^20; build the log table.
2. Run the four-base panel; verify the ceiling numerically.
3. Optional one-off U^3 exact check at p ~ 2^18 with random-function control.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 1.
- RESULT.md (pending — create when run).
