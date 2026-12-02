# Three relation-finding leads for prime-field ECDLP (REL-LEADS-20261202)

**Date:** 2026-12-02.

**Standing:** every number here is `[pcc:unverified]` and comes from toy or
synthetic parameters. There is no speed claim and no claim about rho.

**Where things are:**
- Frozen protocol, with amendment A1 filed before any measurement:
  [`PROTOCOL.md`](PROTOCOL.md).
- Seeds: [`seed_manifest.json`](seed_manifest.json), policy
  `isogeny-labs/experiment-seeds/v1`, sha256 `da714a77…`.
- PRs: tracking isogeny-labs/cryptanalysis#2226 (merged) and work PR #2227.

The owner asked to chase three ideas for index calculus on elliptic curves
over prime fields:

1. relations as **principal divisors**;
2. **lifting points** to another object (Xedni-style) to *find relations*,
   not to solve the ECDLP outright;
3. a **parallel, Pollard-rho-like** process that finds relations.

All three were taken from the lab's prior art to the piece that had never
been measured. Each was decided at a gate frozen before its data.

## Result

| lead | what was new here | verdict | the number | obstruction named |
|---|---|---|---|---|
| L1 principal divisors | The Riemann–Roch norm parametrisation as a *presentation* of the PKM tower system (`rr`, and `rrsub` with E^(0) eliminated). It replaces Semaev's S̃_{m+1}, of degree 2^{m−1}, with m quadrics in the m − 1 coefficients of f ∈ L((m+1)O). | **pending** (phase-1 sweeps running) | – | – |
| L2 lift for relations | Factor-base-only relations harvested across 12,000 two-point Weierstrass lifts. This is the gap in Theorem X remark (b). | **FAIL as predicted** | Every relation found is a line over Q, i.e. a mod-p line relation. Lifts gave 2 distinct factor-base relations at b ≤ 14 and none at b ≥ 16, against mod-p line ranks of 7–114. Non-collinear relations: 0 (95% upper bound 1.5e-3 per lift). | Theorem X′: lifts only *decode* short relations that already hold mod q. |
| L3 rho for relations | A walk whose steps are factor-base points of *unknown* log, so each collision is a relation among factor-base logs. | **FAIL as predicted** | 576 solves, all verified. Cost over plain rho in the same code is 0.78–0.94·√(r+1). The slope in log(r+1) is 0.46–0.56; the birthday bound predicts 0.5. No r ≥ 1 arm is cheaper than rho at any size. | Generic birthday bound: c relations by collision need √(2cq) points. |

## 1. Prior art read first (three lab surveys, 2026-12-02)

**L1, principal divisors.** The lab had tested this lead's direct forms at
toy size:
- crypto `research/primefield_ic_elliptic_normal_*_20261130`: L(5O) through
  −R with V = μ_n (series 004–017), and the geometric decoder;
- crypto `research/prime31_rr5_quartic_20261122` and
  `research/prime31_rr9_and_closures_20261119`: 9.9·10^8 × rho at M31.

Two background results frame it:
- **The yield identity** (crypto `research/lever2_closure_20261031`). For
  any factor base, the expected number of decompositions of a uniform target
  is #(m-multisets)/|G|. A principal-divisor or algebraic base can lower only
  the *search* cost.
- **No prime-field Gröbner run of this encoding existed.** The `det`
  presentation (workspace `husemoller-lead-assessment-20261128`, KT-002) uses
  the same criterion with per-point unknowns, and is exactness-only. The crypto
  `nagao_relations` work is binary-field and SAT-based. The `remainder_ideal`
  arm (006) never finished.

**L2, lifting.**
- cryptanalysis `research/xedni_*` (nine studies) and crypto
  `research/exotic_ecdlp_20261021/xedni_*`: lift-for-relations was measured
  three times, at about 1.2/p per trial; 83% of successes are lines, and
  66 of 67 plane-cubic relations were collinear before lifting.
- crypto `research/prime_leads_chase_20261113/L4-lifting/PROOF.md`
  (Theorems X and F) bounds relations that involve a masked point.

**L3, rho for relations.** Each of these lands on the generic collision
bound:
- crypto `RESEARCH_RESIDUAL_WALKS.md`: residual walks;
- `fp31` large-prime graphs: 2LP saves 3.5–4.5% with no exponent change;
- multi-log, batch and precomputed rho;
- per-step m = 2 decomposition (`ic bench --targets walk`).

**Sources not reached.** research-kb (no MCP server in this session) and the
lead atlas (crypto-autoresearcher not cloned). These are recorded as gaps.

## 2. L1: the Riemann–Roch presentation of the PKM tower system

**Construction.** A decomposition ΣP_i = −Q is the zero divisor of one
f = φ_top + Σ_{j=1}^{m−1} u_j φ_j + a_0 ∈ L((m+1)O) with f(Q) = 0, where
φ is the Weierstrass basis 1, x, y, x², xy, … and a_0 is linear in u. Write
f = A(X) + B(X)y and take the norm N(f) = A² − B²(X³ + aX + b), which equals
±(X − x_R)·Π(X − x_i). So the elementary symmetric functions e^(0) of the
abscissae are **quadratic** in u, and no summation polynomial is built.

Two presentations use this, both with the symmetrised Graeffe tower of
`sym`:
- `rr` (`rr_system`) keeps the variables E^(0) and imposes the m quadrics;
- `rrsub` (`rrsub_system`, amendment A1) eliminates E^(0), so the first
  level has degree 4 in u.

Exactness tests, all passing:
- planted solutions satisfy every equation, for Kummer, Dickson and
  degree-2 Vélu towers at m = 2..5;
- on 12 small cells, the F_p solution set projected to abscissa multisets
  equals sym's.

**Phase-1 lead sweeps (pending):**
- the frozen gate against raw;
- descriptive pairing with sym on the same cells;
- the duplicate raw arm as a replay check.

## 3. L2: harvesting factor-base relations across many lifts

**Setup.**
- **Curves.** E/F_p of prime order q.
- **Factor base.** F = points with integer abscissa in [0, ⌈√p⌉).
- **Lifts.** Each lift E~ : y² = x³ + A~x + B~ over Q passes through two
  integer lifts of factor-base points, so A~ ≡ A and B~ ≡ B (mod p).
- **Harvest.** Every rational point of E~ with integral abscissa in
  [0, ⌈√p⌉), found by an exact rational square test.
- **Relations.** Found from the canonical-height Gram matrix by `lindep`
  plus a bounded search (|n_i| ≤ 4). Each one is verified exactly over Q and
  again mod p.
- **Classification.**
  - Per lift: the number of independent relations, k − rank, and how many
    of them the collinear triples over Q span.
  - Across lifts: the rank mod q of the factor-base relations.
- **Reference.** The rank of the mod-p line relations among F.
- **Panel.** 2,000 lifts per p, b = 10, 12, …, 20.

| b | p | factor-base columns | P(3rd point) | independent relations | of which collinear | not collinear | distinct factor-base relations (rank) | mod-p line rank |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 1117 | 20 | 0.0465 | 36 | 36 | 0 | 2 | 7 |
| 12 | 4177 | 34 | 0.0330 | 11 | 11 | 0 | 2 | 7 |
| 14 | 18119 | 74 | 0.0085 | 5 | 5 | 0 | 2 | 21 |
| 16 | 68171 | 122 | 0.0010 | 0 | 0 | 0 | 0 | 16 |
| 18 | 318523 | 288 | 0.0020 | 0 | 0 | 0 | 0 | 39 |
| 20 | 1102537 | 538 | 0.0010 | 0 | 0 | 0 | 0 | 114 |

**Checks.**
- Positive control: two points dependent by construction, −(T_a + T_b) and
  2T_a − T_b, appended on the first 20 lifts per prime. Found 20/20 at every
  b.
- Every relation was verified mod p; none failed.
- Replay of b = 10 and 12: identical.
- Figure: [`l2_lift_harvest/figures/l2_harvest.pdf`](l2_lift_harvest/figures/l2_harvest.pdf).

**Reading.**
- The harvest sees only lines. That is what Theorem X′
  ([`l2_lift_harvest/THEOREM_X_PRIME.md`](l2_lift_harvest/THEOREM_X_PRIME.md))
  allows: every relation a bounded family of lifts can supply lies in the
  span of the short relations that already hold mod q. Lifting can at best
  *decode* them. Rank-1 and rank-2 lifts cannot supply enough of them for an
  index calculus that beats rho, even when the relations cost nothing.
- **The decoding is worse than mod-p line enumeration.** About |F|²/2 point
  additions find every line relation among F. The 2,000 lifts found 2 of the
  7–21 available at b ≤ 14, and none above.
- **Deviation.** The first run's classifier counted multiples of collinear
  relations as "other", and its b = 20 positive control overflowed PARI's
  stack on a spurious `lindep` vector. Both were fixed in the analysis and
  the candidate guard, and the run was repeated. The failed log is kept in
  `l2_lift_harvest/run1_classifier_bug.log`.

## 4. L3: factor-base-step walks ("rho that harvests relations")

**Setup.**
- 16 interleaved walkers with distinguished points (θ = 2^{−⌊log₂q/4⌋}).
- 32 r-adding steps: r factor-base points of unknown log and 32 − r known
  combinations c P + d Q.
- Each collision gives the relation
  Δa + kΔb + ΣΔc_j u_j ≡ 0 (mod q).
- Incremental elimination (u columns first) until k is determined; k is then
  checked by scalar multiplication.
- Trail starts cost one addition each, after 16 initial scalar
  multiplications that are charged.
- r = 0 is plain rho in the same code.
- 24 shared targets per q.

| q | r = 1 | r = 3 | r = 7 | r = 15 | r = 31 | slope vs log(r+1) |
|--:|--:|--:|--:|--:|--:|--:|
| 1131103 (2^20.1) | 1.33 [1.11, 1.56] | 1.72 [1.51, 1.94] | 2.28 [1.95, 2.58] | 3.13 [2.66, 3.62] | 4.76 [4.31, 5.28] | 0.455 |
| 4252799 (2^22.0) | 1.14 [0.96, 1.39] | 1.64 [1.35, 2.01] | 2.20 [1.75, 2.70] | 3.35 [2.91, 3.89] | 4.82 [4.14, 5.61] | 0.518 |
| 16813843 (2^24.0) | 1.15 [0.97, 1.38] | 1.75 [1.47, 2.12] | 2.50 [2.09, 2.97] | 3.44 [2.91, 4.11] | 4.82 [4.13, 5.66] | 0.510 |
| 80879977 (2^26.3) | 1.14 [0.95, 1.35] | 1.68 [1.40, 2.04] | 2.67 [2.35, 3.05] | 3.77 [3.30, 4.35] | 5.23 [4.62, 5.94] | 0.556 |

- **Table entries.** Each is the paired geometric mean of counted group
  operations over r = 0, with a 95% bootstrap interval (10,000 resamples).
- **Plain rho in the same code** has S = 2.32, 2.11, 2.01 and 1.71. That is
  above the ideal 1.25 because of distinguished-point overhead at 16
  walkers.
- **Relations used.** At r = 31 it is 32.0, i.e. k plus all 31
  factor-base logs. At small r it is below r + 1, because some collisions
  involve no factor-base step.
- **Replay.** One target per arm was replayed and was identical.
- **Figure:** [`l3_fb_walk/figures/l3_ratio.pdf`](l3_fb_walk/figures/l3_ratio.pdf).

**Reading.** Collisions harvest relations at exactly the generic rate.
Making the step logs unknown turns rho into Kuhn–Struik multi-log rho over
k and the u_j: it pays √(r+1) for logs nobody asked for. Reusing the
factor-base logs on a second target does not help either, because rho with
known steps costs the same. The lever a prime-order group lacks is the one
that makes generalised-birthday (k-tree) relation search beat collisions: a
cheap homomorphism onto a smaller quotient. E(F_p) of prime order has none.

## 5. What the three have in common

Every relation is a principal divisor (L1's view), and its expected yield
per target is fixed by the factor base's size alone (the yield identity).
So the three leads can differ only in how cheaply they *search*:
- **L3** searches generically, and is bound by birthday.
- **L2** searches through characteristic 0. It finds only what lines mod p
  already show, at a rate that falls with p.
- **L1** searches algebraically. It is the only one whose cost is not fixed
  by a generic bound, which is why it got the instrument and the lead-sweep
  run.

## 6. Reproduction

```sh
# L1 (cryptanalysis checkout, release build of the pilot; workspace checkout for the runner)
cargo build --release --example pkm_tower_pilot --manifest-path suite/Cargo.toml
cargo test  --release --example pkm_tower_pilot -- rr_ tower_presentation
research/relation_leads_20261202/l1_rr_presentation/run_phase1.sh
# L2 and L3 (python3 with cypari2; matplotlib for the figures)
(cd research/relation_leads_20261202/l2_lift_harvest && python3 harvest.py && python3 analyze.py)
(cd research/relation_leads_20261202/l3_fb_walk && python3 fbwalk.py && python3 analyze.py)
```

Hashes of the L2 and L3 raw results: `SHA256SUMS.l2l3`.

**Run conditions.** L2 and L3 ran single-threaded at `nice 10`, on the same
4-vCPU host and during the first minutes of the L1 sweep's raw arm. L1's
gate reads `max_cols`, which is host-independent. Its 60 s per-solve budget
is wall time, so that overlap is recorded here.
