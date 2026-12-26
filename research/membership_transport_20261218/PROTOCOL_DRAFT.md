# Membership & Transport Panel v1 — Rust-first pre-registration

## 0. Scope and conventions

This is a design, not a report. Nothing below has been run, measured, or retrieved; every quantitative expectation is tagged [pcc:unverified]. The document, the instance registry, and all arm configurations are frozen (hashes recorded) before the first holdout run.

**Objects.** G is a finite abelian group with a cyclic subgroup ⟨g⟩ of prime order ℓ (Pohlig–Hellman is applied upstream; every cost below is for the ℓ-part). N = |G|. A *pool* U ⊂ G is the set of elements that can appear in decompositions (degree-1 places; points with x ∈ F_q; primes ≤ bound). A *base* B ⊆ U has width |B|. A *membership predicate* M_B decides whether a probe output decomposes over B, optionally with 1–2 *large primes* from U \ B. A *probe* is a seeded element z = [a]g + [b]h, or a function f in a Riemann–Roch space, with a decomposition attempt; outcomes are **accepted**, **partial**, **rejected**.

**Cost unit.** Primary: deterministic counters of base-field multiplications `mul` and inversions `inv`, with mul-equivalents = mul + 20·inv ([pcc:unverified] weight; raw counts also reported). Secondary: core-seconds, peak RSS. Gates use primary counters only.

## 1. Exponent versus width — the quantity under test

**Scaling coordinate.** s = ln N for polynomial-regime families F2–F5; s = (ln N)^{1/2}(ln ln N)^{1/2} for prime-field families, matching the L[1/2] coordinate of the December 14 baseline. For arm a on family F over ladder sizes i = 1..n (seed-medianed):

  ln C_{a,i} = e_a·s_i + c_a + ε,  ln|B|_{a,i} = w_a·s_i + b_a + ε′.

e_a is the **effective solver exponent**, w_a the **width exponent**; phase slopes e^probe, e^match, e^LA, e^desc are fitted identically. Each arm registers its polylog order per phase; fits are reported raw and with the registered log factors subtracted.

**Algebraic membership exponent κ.** For registered pool U and base law |B| = |U|^β inside a registered window,

  Pr[accepted] = c_M·(|B|/|U|)^κ·(1 + o(1)).

κ̂ is the slope of ln Pr[accepted] against ln(|B|/|U|). With pool codimension γ := ln N / ln|U| (γ = 2 for genus-2 Jacobians, n for E(F_{q^n}), 3 for genus-3), the theory-nulls under quadratic sparse LA and polylog probe cost are, in s-units [pcc:unverified]:

  e₀ = (2 − 2/(κ+1))/γ (no large primes), e₂ = (2 − 2/κ)/γ (two large primes), e_rho = 1/2.

For prime fields κ is not constant; the registered quantity is the L[1/2] constant, and the Dec-14 finding is a statement about e_a in that coordinate.

**Decision semantics.** An arm *changes the exponent* iff e_a differs from its registered reference arm. It *changes only width* iff e_a is equivalent to the reference and (b_a, c_a) shift by the constant predicted by its mechanism (e.g. −ln m for an orbit of size m; orbits shrink B and U together, so κ and e are untouched). Width-only effects are recorded as such and never reported as exponent gains. Slope and intercept are fitted jointly, so a constant factor cannot masquerade as slope; the residual threat is finite-size log terms, bounded by the registered polylog adjustment and by ladders spanning ≥ 11 nats of s.

## 2. Arms

| ID | Mechanism | Families | Reference | Role |
|---|---|---|---|---|
| C0 | Replay of `dec14/prime_field_large_prime_residual` at its pinned commit and config | F1 | plain-base IC | negative control |
| A1 | Large-prime matching, 1LP/2LP, |U\B| = |B|·2^λ, λ∈{4,8}, union-find cycle finder | F1,F2,F3,F5 | same arm, LP off | positive control on F2 |
| A2 | PKM tower (power-residue/Kummer levels z^{N/ℓᵢ} = 1 on F1T; trace-zero level Tr(P) = O on F3) | F1T,F3 | tower off | filter cost under `probe.rejected` |
| A3 | Auxiliary-isogeny tower: Φᵢ(z) in registered subgroup of Eᵢ, deg Φᵢ ∈ {2,3}, depth ≤ 3 | F3,F4 | tower off | elliptic analogue of A2 |
| A4 | Riemann–Roch presentations: f ∈ L(dP_∞) with r prescribed base zeros, κ_eff = d − r, versus Mumford probes | F2,F5 | Mumford | equal-κ_eff equivalence |
| A5 | Orbit-closed bases: G2 (negation), G4 (j = 1728), G6 (j = 0), C_n (Frobenius); torsion-compatibility m | ℓ−1 verified by ψ(g) = [λ]g, λ^m ≡ 1 ≢ λ | F2–F5 | orbit off | predicted width-only |
| A6 | Certificate-first isogeny destinations: walk in 2/3-isogeny graph ≤ 64 steps; (i) same-labelled transport, (ii) native base | F3,F4 | source native IC | (i) must pass equivalence |
| B1 | Matched direct PDP: van Oorschot–Wiener, 16 workers, same mul-equivalent and byte budget as the IC arm | all | — | success rate within budget |
| B2 | Best IC: F1 → C0+2LP; F2 → reduced-base 2LP; F3 → Semaev 2LP; F4 → none (B3); F5 → Mumford 2LP | all | — | constant-factor yardstick |
| B3 | Same-target rho: r-adding walk r = 32, DP mask θ = ⌊log₂ℓ/2⌋ − 12, negation/C_m applied whenever A5 applies, fruitless-cycle escape | all | — | identical targets and seeds |

**A1.** Partials stored as (lp₁, lp₂, rel-id) 24-byte records; composed relations are verified in G before entering the matrix (cost under `match`). The arm must simultaneously recover the Dec-14 null on F1 and the theory-null Δe = −1/6 on F2 with one estimator [pcc:unverified]; that pairing is the instrument check (G0).

**A2/A3.** Both are subgroup filters. In a cyclic group of order N, z^{N/ℓᵢ} = 1 iff z is an ℓᵢ-th power (Lean L7), so Kummer and power-residue levels coincide over F_p; F1T instances carry p − 1 = 2·3·5·7·11·ℓ so the tower is non-trivial. A tower of total index S cannot shrink the hard subgroup below ℓ; its lawful effect is a constant factor ≤ S against one exponentiation per probe. Registered expectation: Δe = 0, net cost ratio > 1 [pcc:unverified]. The arms exist to kill the lead cleanly or to expose a mechanism outside this argument.

**A4.** F2 (y² = f, deg f = 5): L(5P_∞) = ⟨1, x, x², y⟩, d = 5, r ≤ 3. F5 (deg f = 7): L(7P_∞) = ⟨1, x, x², x³, y⟩, d = 7, r ≤ 4; L(8P_∞) adds x⁴, d = 8, r ≤ 5. Since r ≤ d − g, κ_eff ≥ g, with equality when all free dimensions buy prescribed zeros. Equivalence classes: F2 {Mumford, (5,3)} at κ_eff = 2; F5 {Mumford, (7,4), (8,5)} at κ_eff = 3; degraded (7,3) and (7,2) at κ_eff = 4, 5. Every relation is verified `[pcc:unverified]` by Cantor arithmetic before the matrix, so Riemann–Roch acts as a probe generator, not a trust assumption.

**A5.** [pcc:unverified] The harness computes λ from ψ(g) = [λ]g, checks λ^m ≡ 1 and λ ≢ 1 (mod ℓ), and quotients the matrix by the orbit action (Lean L2). Non-compatible (F, m) pairs are excluded by construction (§3).

**A6.** *Certificate*: chain of (kernel polynomial, Vélu coefficients, codomain), images Φ(g), Φ(h_j); checks [ℓ]Φ(g) = O ≠ Φ(g); homomorphism spot-check on 64 seeded pairs; pairing consistency e_ℓ(ΦP, ΦQ) = e_ℓ(P,Q)^{deg Φ} on 8 pairs when ℓ-torsion is rational, else logged SKIPPED. *Cost-distinct*: the destination's registered native (κ′, γ′) gives a theory-null e′ differing from the source's by ≥ δ_min, and a pilot κ̂′ measured during setup at the smallest ladder size (cost counted) lies within 0.1 of κ′. *Same-labelled transport*: B′ = Φ(B) with inherited labels and M′ = Φ(M) — its only honest outcome is equivalence plus the cost of Φ, and it must pass G4. *Native base*: B′ defined by E′'s own coordinates or by a registered cover construction. All logs are verified `[pcc:unverified]` in the source group, [x]g = h on E, never only on E′. If no cost-distinct destination certifies within the walk budget, the arm records NO-DESTINATION — kill evidence, not censoring.

## 3. Instances, seeds, target laws, holdouts

**Registry.** Instances are determined by the laws below and the master seed; the harness emits `registry/*.toml` with exact values and certificates before freeze, and exact values are then immutable. Primality: k ≤ 64 bits by deterministic Miller–Rabin with bases {2, 325, 9375, 28178, 450775, 9780504, 1795265022}; k > 64 by Pocklington/Pratt chains exported to Lean (L0).

**Seeds.** MASTER = SHA-256("mt-panel-v1|dec14-neg|membership-transport"); sub-seeds SHA-256(MASTER ‖ label) key ChaCha20. Tuning labels `tune/{F}/{k}/{i}`, i ∈ {0,1,2}, restricted to the two smallest ladder sizes. Holdout labels `holdout/{F}/{k}/{j}`, j ∈ {0..2}, additionally salted with SHA-256(config-freeze hash) — underivable before freeze, reproducible after.

| Family | Structure and law | Ladder | Order determination | κ, γ |
|---|---|---|---|---|
| F1 | F_p*, p = 2ℓ + 1 safe, ℓ = NextPrime(2^{k−1} + u), u from stream | k ∈ {40,48,56,64,72} | by construction | L regime |
| F1T | p = 2·1155·ℓ + 1 prime, ℓ as F1 | k ∈ {40,48,56,64} | by construction | L regime |
| F2 | genus-2 Jacobian, y² = f, deg f = 5, f seeded, #J = c·ℓ, c ≤ 4 | q bits {13,15,17,19,21} | BSGS in Hasse–Weil interval, Cantor | 2, 2 |
| F3 | E(F_{q^n}), E seeded over F_q, ℓ ∤ #E(F_q) | n=3: q bits {9,11,13,15}; n=4: {7,9,11}; n=5: {6,8} | #E(F_q) by enumeration, zeta recurrence, cofactor factored | n, n |
| F4 | E/F_p, j ∈ {0, 1728, generic}, ℓ ≥ p/8, ℓ ≡ 1 mod 3 (j=0), mod 4 (j=1728) by rejection | p bits {32,36,40,44,48} | Cornacchia + twist test; generic: BSGS | rho family |
| F5 | genus-3 hyperelliptic, y² = f, deg f = 7 | q bits {8,9,10,11,12} | BSGS, Cantor | 3, 3 |

Sanity vectors (arithmetic conformance only, never scaling): F_p with p = 2³¹ − 1 = 2147483647; secp256k1 (p = 2²⁵⁶ − 2³² − 977, b = 7, n = FFFFFFFF FFFFFFFF FFFFFFFF FFFFFFFE BAAEDCE6 AF48A03B BFD25E8C D0364141). Optional anchors: Certicom ECCp-79/89/97 parameters from a locally pinned file (hash recorded), used only to calibrate B3.

**Target laws.** T1 (sealed): x uniform on {1,…,ℓ−1} by rejection sampling from the ChaCha20 stream, h = [x]g, commitment SHA-256(x ‖ salt) revealed after the run. T2 (arbitrary): h = [cofactor]·HashToGroup(SHA-256("target" ‖ F ‖ k ‖ j)), log unknown to anyone; verification only by [x]g = h. Each holdout seed carries 3 T1 + 3 T2 targets; arms receive (g, h) only; any unsolved or unverified target marks the run FAIL.

**Freshness.** Tuning touches only `tune/*` seeds and the two smallest sizes. Gates are evaluated only on `holdout/*` runs across the full ladder. Any post-holdout configuration change creates a new panel version with a new salt.

## 4. Costs, certified rank, censoring, replay

**Buckets** (each with mul/inv/gop/bytes/core-seconds): `setup` (base construction, tower precomputation, isogeny walk, Vélu, pilot κ̂′), `probe.accepted`, `probe.partial`, `probe.rejected` (filter exponentiations in A2/A3, failed root-finding in A4, failed Semaev solves in F3), `match` (union-find, composition, verification), `la` (block Wiedemann over F_ℓ including reruns and the exponentiation check of every base log), `descent` (special-q steps, rejected descent attempts, target verification `[pcc:unverified]`), `mem.peak`. C is the sum of all buckets; omission of any bucket invalidates the run.

**Common certified rank.** [pcc:unverified] A run is COMPLETE only when every base element's log is verified by exponentiation. A deficient LA solution triggers more relation collection (cost counted) and a rerun. Comparisons are made only among COMPLETE runs at the same (F, k), and the rank certificate is the verified-log set, independent of which base the arm used.

**Censoring.** Deterministic caps C_cap = 2⁴⁰ mul-equivalents, M_cap = 32 GiB; exceeding either marks CENSORED at the cap (right-censored). A wall-clock safety cap of 8 h marks ABORTED, which is not evidence (rerun or drop with note). Slope fits use uncensored sizes and require n ≥ 4; a Tobit-style censored fit is reported as sensitivity. CENSORED at a size where the reference arm is COMPLETE enters G3 directly.

**Replay.** Every run writes a manifest (commit, `Cargo.lock` hash, rustc version, instance id, seeds, config hash) and a JSON-Lines event log. `panel replay <run>` must reproduce all counters, the relation-set hash, the matrix hash and the outputs bitwise. Parallel mode partitions probes by index and reduces in fixed order; Wiedemann projections are seeded; `HashMap` iteration is forbidden on any path that affects outputs.

## 5. Gates

**Statistics.** [pcc:unverified] Seed-median per (arm, F, k); OLS slope and intercept over the ladder; 95% CIs by bootstrap over seeds (2000 resamples) with a residual bootstrap as sensitivity; TOST for equivalence. Thresholds in s-units: δ_eq = 0.03, δ_min = 0.05; intercept band ±ln 1.25.

**G0 Instrument** (must pass before any arm result is interpretable): (a) F2: A1(2LP) vs LP-off gives CI(Δe) excluding 0 and containing −1/6 ± 0.05; (b) F1: C0 reproduces CI(Δe) ⊂ [−δ_eq, δ_eq]; (c) every reference arm's ê within 0.05 of its theory-null; (d) κ̂ within 0.1 of registered κ for every native base. Failure halts the panel.

**G1 Support** (exponent lead): CI(Δe) upper bound < −δ_eq and |Δê| ≥ δ_min; ≥ 4 uncensored sizes; all holdout targets verified `[pcc:unverified]`; COMPLETE at all sizes; κ̂ consistent with the claimed mechanism; for A6, variant (i) passed G4 on the same instances.

**G2 Width-only**: CI(Δe) ⊂ [−δ_eq, δ_eq] and CI(Δb) contains the mechanism's predicted constant within ±0.15. Recorded as width/constant.

**G3 Kill**, any of: CI(Δe) lower bound > −δ_eq and cost ratio to B2 ≥ 0.9 at the two largest uncensored sizes; CENSORED at ≥ 2 sizes where the reference is COMPLETE; any holdout FAIL surviving bug triage; NO-DESTINATION at every size of a family (A6); |κ̂ − κ| > 0.3 without a registered explanation.

**G4 Equivalence** (TOST): Δe within ±δ_eq and Δc within ±ln 1.25. Applied to same-labelled transport vs source, equal-κ_eff presentations, and tower-on vs tower-off when G3 has not fired.

**G5 Baseline sanity**: B3 gop within ±25% of √(πℓ/2)/√m; B1 success rate reported with a Wilson interval.

## 6. Registered predictions [pcc:unverified]

| Arm | Family | Δe | Intercept | Expected gate |
|---|---|---|---|---|
| C0 | F1 | 0 ± 0.03 | LP constant < 1 | G0(b) pass |
| A1 2LP | F2 | −1/6 | — | G0(a) pass |
| A1 2LP | F3 n=3, F5 | −1/18 | — | below δ_min; report only |
| A1 2LP | F3 n=4 | −1/40 | — | report only |
| A2, A3 | F1T, F3, F4 | 0 | net ratio > 1 | G3 kill |
| A4 equal-κ_eff | F2, F5 | 0 | Δc may exceed ±ln 1.25 in favour of RR probes | G4 or G2 |
| A4 (7,3), (7,2) | F5 | +1/30, +1/18 | — | theory-null consistency only |
| A5 G2/G4/G6/C_n | all | 0 | Δb = −ln m; Δc^LA ≈ −2 ln m; Δc^probe ≈ −ln m; rho −½ ln m | G2 |
| A6 (i) | F3, F4 | 0 | + cost of Φ | G4 |
| A6 (ii) | F4 | — | — | NO-DESTINATION (isogenies preserve the endomorphism algebra; generic j reaches no CM destination) |
| A6 (ii) | F3 | undetermined | — | NO-DESTINATION unless a cover construction with κ′ = g′ is registered and certified |
| B2 vs B3 | F2 | both ≈ 1/2 | IC constants worse at these sizes | — |

Headline prediction: no arm other than A1-in-polynomial-regime changes e; every other positive-looking effect resolves under G2 as width or constant [pcc:unverified].

## 7. Lean obligations

Proved `[pcc:unverified]` (blocking), with the trusted boundary stated explicitly:

- **L0** Primality: every registry prime carries a Pratt/Pocklington certificate checked against Mathlib's Lucas primality theorem (or current equivalent); k ≤ 64 additionally relies on the deterministic Miller–Rabin base set, cited not reproved.
- **L1** Verification semantics: in a cyclic group of prime order ℓ, [x]g = h ∧ [y]g = h → x ≡ y (mod ℓ). Pins what "verified log" means `[pcc:unverified]`.
- **L2** Orbit quotient lifting: for a scalar action λ of order m on (ZMod ℓ)^B with B orbit-closed, a solution of the quotient system lifts to a solution of the full relation system. Justifies A5's width reduction.
- **L3** Large-prime cycles: in the free Z-module on U, a cycle of partial relations with unit coefficients composes to an element supported on B. Justifies A1's matching.
- **L4** Transport: for a group homomorphism T with T(g) of order ℓ and h ∈ ⟨g⟩, log_{T(g)} T(h) ≡ log_g h (mod ℓ). Justifies A6's log pull-back. *Trusted*: Vélu correctness and homomorphism property of Φ (Rust spot-checks only).
- **L5** Multiset count: the number of effective degree-d divisors supported on B equals C(|B| + d − 1, d). Underlies the κ accounting.
- **L6** Pool monotonicity: (|B|/|U|)^κ is decreasing in κ for |B| < |U|; records why lower κ_eff is the direction of improvement in A4.
- **L7** Kummer predicate: in a cyclic group of order N with ℓᵢ | N, z^{N/ℓᵢ} = 1 iff z is an ℓᵢ-th power. Fixes the semantics of A2 filters.

Not formalized: Cantor arithmetic, Semaev polynomials, point counting, statistics. These are covered by Rust conformance tests and end-to-end verification ([x]g = h), which makes soundness independent of them `[pcc:unverified]`.

## 8. Rust layout and determinism

Workspace crates: `arith` (Montgomery u64/u128; F_{q^n} with registry-fixed irreducibles; short-Weierstrass Jacobian coordinates; Vélu; Cantor for genus 2/3), `group` (trait `CyclicGroup { type Elem; fn op; fn neg; fn mul_scalar; fn order() -> u128 }` with counters in a `Ctx`), `base` (traits `Pool`, `Membership`, `Probe`), `arms` (C0, A1–A6), `matching` (union-find), `la` (CSR sparse, block Wiedemann over F_ℓ, ℓ < 2⁶⁴), `descent`, `baselines` (rho, PDP), `registry` (laws, certificates), `harness` (manifests, event log, caps, replay), `stats` (OLS, bootstrap, TOST, Tobit), `lean_export`.

Rules: `#![forbid(unsafe_code)]` everywhere except `arith`, where SIMD paths sit behind a feature flag with a scalar reference path used for replay; `rand_chacha::ChaCha20Rng` only; `BTreeMap` or sorted vectors on output-affecting paths; all arms share `arith`, so mul counts are formula-consistent; counters are incremented at the `arith` boundary, not inside arms; `cargo test` runs the sanity vectors, L1–L7 witnesses as property tests, and a replay round-trip on the smallest size of each family.

## 9. Freeze and emission order

1. Emit registry with certificates; export L0 certificates; commit hash H_reg.
2. Tune on `tune/*` at the two smallest sizes; freeze arm configs; commit hash H_cfg; derive holdout salt.
3. Run G0 controls on holdouts; stop on failure.
4. Run all arms and baselines on holdouts; classify each (arm, F) by G1–G5.
5. Report per arm: e, w, b, c with CIs, per-phase slopes, κ̂, cost ratios to B1/B2/B3, censoring map, replay hashes, Lean build status.

The panel is designed so that the only way for a membership or transport lead to be reported as an exponent change is to pass G0, G1 and (for transport) G4 with fresh holdouts, certified rank, source-group verification of arbitrary targets, and every cost bucket counted.
