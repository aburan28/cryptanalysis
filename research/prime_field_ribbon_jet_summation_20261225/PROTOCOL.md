# Protocol: Ribbon-Augmented Summation Systems (EXP-RIBBON-JET-SUMMATION-001)

**Status:** frozen pre-registration. No experiment has been run. All predictions are `[pcc:unverified]`.

Closes the question left open by `PADIC-VALUATION-JET-RAMIFICATION-20261223` (ECDLP-IDEA-004):
deformation-jet *cocycle invariants* vanish, but that audit never tested whether jet-extended
summation equations add **independent Macaulay rank** to the relation-search system itself.

## Construction

For ordinary prime-field curves E(F_p) of prime order N, take the standard m = 3 summation
system S_3(x_1, x_2, x_3) (Semaev polynomial and its Weil-descent / single-chart coordinate
forms, exactly as implemented in the repository's existing summation code). Lift each point
P_i to the first-order ribbon Spec F_p[e]/(e^2): attach a tangent coordinate v_i in T_{P_i}E
via the formal-log parameter t_i and its differential dt_i. Augment S_3 with the jet-extended
summation equations dS_3 = 0, i.e. the tangent-map condition that (P_i + e v_i) sums to
O + e*0 on the ribbon.

Two arms, identical curves, identical triples, identical seeds:

- **Arm BASE:** S_3 alone.
- **Arm JET:** S_3 union dS_3.

## Primary measurement

Exact sparse Macaulay-matrix rank and degree of first fall (via exact GF(p) row reduction at
each degree step d = 2..5, zero-dep Rust) for both arms on identical inputs.

- `rank_drop = first_fall_degree(BASE) - first_fall_degree(JET)`
- `rank_reduction = 1 - rank(JET)/rank(BASE)` at the first degree where BASE is underdetermined
- `differential_consequence`: rank(JET) == rank(BASE) + n_jet_rows exactly (pure Taylor
  consequence, zero independent content)

## Hypotheses

- **H1 (support):** jet equations cut the tangent space of the solution variety;
  first-fall degree drops by >= 1 OR rank reduction >= 10% at 95% CI on natural targets,
  with fully charged per-relation cost (jet setup + extra M/S/A/I) <= direct S_3.
- **H0 (null, expected):** dS_3 lies in the differential ideal of S_3;
  `differential_consequence` holds on >= 95% of instances; charged cost strictly dominates.

## Matrix

- Primes: 12, 14, 16, 18-bit (p the largest prime below 2^bits with a prime-order ordinary
  curve from the frozen generator; j != 0, 1728; D_0 not in {-3, -4}).
- 32 curves per bit size, 64 random triples per curve (uniform out-of-base, fixed seed stream).
- Streams A and A' (independent seed streams, replay arm).

## Controls (mandatory, must pass 100% before any arm comparison is read)

1. **Planted colliding triple:** system built from a known relation triple; both arms must
   recover it; JET arm must show the planted rank drop if the rank machinery can see anything.
2. **Dual-number unit control:** e^2 = 0 arithmetic, tangent-map correctness, and formal-log
   additivity verified on synthetic curve-independent fixtures.
3. **Gauge control:** random projective rescaling of every input must leave all rank outputs
   bit-identical (0 projective gauge drift).

Invalidation: any control failure voids the run; no arm comparison is reported.

## Cost boundary (fully charged, both arms)

Jet/tangent setup, factor-base construction, rejected candidates, M/S/A/I, Macaulay assembly,
exact GF(p) elimination, matching and memory, and verification. Cold and amortized reported
separately. Peak RSS is a hard constraint. Per-relation charged cost of JET is compared against
direct S_3 PDP, the best existing same-curve IC arm, and same-target W = 16
`cyclefree_pollard_rho` at common certified rank only.

## Statistics (frozen)

- Primary endpoint: `rank_drop` (paired per instance).
- 32 curves x 64 triples x 4 bit sizes = 8,192 paired instances per stream; clustering:
  rung = bit size -> curve instance -> triple; cluster-robust 95% CI on mean rank_drop.
- Multiplicity: two co-primary comparisons (rank_drop, rank_reduction), Holm correction.
- KEEP gate: lower 95% CI bound of mean rank_drop >= 1, OR lower CI of rank_reduction >= 0.10,
  AND charged per-relation cost(JET) <= cost(BASE).
- KILL gate: differential_consequence holds on >= 95% of instances, OR charged
  cost(JET) >= 2x cost(BASE) at 18b.
- CI containing the null on both endpoints with neither gate met = inconclusive, not
  equivalence. Censoring (any instance exceeding 40 s total suite budget share) is recorded
  as censored, not as failure.
- Zero-rank handling: an underdetermined BASE system at d = 2 is excluded from rank_drop and
  counted separately (pre-registered).

## Replay and audit

Frozen SEEDS.json; deterministic binary emits measurements.json; `otto audit --reverify`
must exit 0; benchrec record required. Core Lean 4 obligations (0 sorry, v4.34.1, standard
axioms only): if H0 confirmed, formalize "dS_3 in differential ideal of S_3"; if H1
confirmed, formalize the tangent-space dimension bound instead.

## Evidence taxonomy

Result is filed as exactly one of: algebraic identity (H0, differential consequence),
natural mechanism + component gain (H1 with rank drop but no cost win), end-to-end gain
(H1 with cost win), or inconclusive/blocked. Extra Macaulay rank alone is not an attack.
