# Membership & Transport Panel v2 — corrected pre-registration (Rust-first)

## 0. Status and conventions

Design only. Nothing below has been run, measured, built, browsed or retrieved; every quantitative expectation is [pcc:unverified]. v2 supersedes v1 and integrates review items B1–B12; no v1 gate outcome is interpretable. Freeze requires §9's implementation matrix to read END-TO-END for every gated arm and §8's Lean obligations to build.

Objects: G finite abelian; ⟨g⟩ its ℓ-Sylow subgroup, ℓ prime, with ℓ ∥ |G| registered for every family (so every automorphism of G acts on ⟨g⟩ as a scalar). N := |G|, c := N/ℓ. Pool U ⊂ G; base B ⊆ U; large-prime pool L ⊆ U∖B, registered separately from B. Base elements enter matrices cofactor-cleared, b̂ := [c]b ∈ ⟨g⟩; "log of b" means x with [x]g = b̂. Pohlig–Hellman is upstream.

## 1. Models and nulls (B1, B2)

**Two regimes, two symbols.**
- Polynomial regime (F2, F3, F5): ln C = e·ln N + c_a + ε. e is the *effective slope over the registered finite window*; phase slopes e^probe, e^match, e^la, e^desc fitted identically; ln|B| = w·ln N + b.
- Prime fields (F1, F1T): ln C = A·√(ln N·ln ln N) + c + ε. A is a *finite-window L[1/2]-constant estimate*. No slope null exists in this coordinate (ln C_rho/s diverges); F1/F1T are excluded from every theory-null slope check.
- Rho families (F4, F3T): no slope model; only G5 per-size counts.

e_rho = 1/2 is asserted only in the polynomial model. Registered ln N spans: F2 ≈18–29, F3 n=3 ≈19–31, F3 n=4 ≈19–31, F5 ≈17–25; F1/F1T span ≈3 nats in s. No asymptotic claim is made.

**Registered heuristic cost equations** (polynomial regime; |U| = N^{1/γ}, |B| = |U|^β, |L| = |U|^{β_L}, β_L = 1 meaning L = U∖B; per-probe decomposition cost is a registered constant per (family, n) measured in tuning, not assumed polylog):
- acceptance with exactly j large primes: Pr_j = c_j·(|B|/|U|)^{κ−j}·(|L|/|U|)^j;
- rows needed |B_eff| (§4); sparse quadratic LA exponent 2β/γ;
- LP-off probe exponent (β + κ(1−β))/γ; balance β0 = κ/(κ+1), e0 = 2κ/((κ+1)γ);
- 1LP: collisions ≈ E²/(2|L|) ⇒ E ≈ √(2|B||L|) partials; probe exponent ((1+β)/2 + (κ−1)(1−β))/γ;
- 2LP: cycle yield needs E ≥ |L| partials (giant-component threshold); probe exponent (1 + (κ−2)(1−β))/γ; balance β2 = (κ−1)/κ, e2 = 2(κ−1)/(κγ).

Two contrasts, never mixed:
- **(I) mechanism contrast**, fixed common B at β0: Δe^probe_2LP = −1/((κ+1)γ), Δe^probe_1LP = −1/(2(κ+1)γ), Δe^la = 0, total Δe = 0 (LA dominates).
- **(II) mechanism+width contrast**, β0 versus β2 separately optimized: Δe = e2 − e0 = −2/(κ(κ+1)γ).

F2 (κ=γ=2): (I) −1/6 on the probe phase, (II) −1/6 total. F5 and F3 n=3: −1/12, −1/18. F3 n=4: −1/20, −1/40 [pcc:unverified]. These are heuristic diagnostics whose assumptions (acceptance law, E = |L| threshold with cycle count ≥ |B_eff|, row density ≤ κ+2, sparse quadratic LA) are registered and checked on tuning data before freeze.

**Decision semantics.** An arm changes the exponent iff its paired Δe (§6) differs from its registered reference; it is width/constant-only iff Δe is equivalent and per-size paired log-cost differences match the mechanism's predicted constant. Polylog orders per phase are registered per arm; fits reported raw and adjusted.

## 2. Arms

| ID | Mechanism | Families | Reference | Role |
|---|---|---|---|---|
| C0 | Bitwise replay of pinned Dec-14 run: commit H_dec14, config hash, comparator = plain-base IC, statistic = rank per mul-equivalent, pinned tolerance | F1, Dec-14 sizes | pinned | negative control; ΔA reported, not gated |
| A1 | 1LP/2LP, L = U∖B, union-find cycles; contrasts (I), (II) | F2, F3 (n=3,4), F5 | same arm, LP off, same B | positive control (G0a on F2) |
| A2 | Power-residue levels z^{N/m} = 1, m ∈ {2,3,5,7,11}, mixed radix | F1T | off | triviality control |
| A3 | Trace-zero level; isogeny-subgroup levels (deg 2/3, depth ≤ 3) | F3T; F4 | off | triviality control |
| A4 | Riemann–Roch presentations with l(dP∞) − r ≥ 2 | F2, F5 | Mumford, same B | theory-null consistency |
| A5 | Orbit quotient: G2 (F2–F5), G4/G6 (F4, j=1728/0), G2×C_n (F3T, rho only) | as listed | orbit off | predicted width/constant-only |
| A6(i) | Same-labelled transport through certified 2/3-isogeny chain ≤ 64 steps | F3, F4 | source | transport correctness and cost (G4) |
| A6(ii) | Native-base destination | — | — | NOT IMPLEMENTED; F4 removed (no native IC); F3 needs a registered cover with (κ′,γ′) ≠ (n,n) |
| B1 | PDP (van Oorschot–Wiener), 16 workers, frozen budget | all | — | success rate |
| B2 | Best IC, selected on tuning only, frozen | F1, F1T, F2, F3, F5 | — | yardstick |
| B3 | r-adding rho, r = 32, DP mask ⌊log₂ℓ/2⌋ − 12, orbit when A5 applies | all | — | sanity; comparator for F4, F3T |

**A1.** Partials are 24-byte (lp₁, lp₂, rel_id) records; referenced partial rows are stored and charged too. 1LP edges are (lp, ⊥); at most two large primes per row, both in L. Cycles are found by union-find with path compression, composed along the tree path with ±1 orientation (L3), recomputed in G before storage (charged to match). The online-elimination matcher in the current Rust is not the instrument and is excluded.

**A2/A3.** On ⟨g⟩ with ℓ prime and gcd(m,ℓ) = 1 every element is an m-th power (L8); any proper-subgroup predicate is accept-all or identity-only (L9); on F3T, g ∈ ker Tr because ℓ ∤ #E(F_q), so the trace level is accept-all. Registered run-level assertions [pcc:unverified]: power-residue levels and the F3T trace-zero level accept every nonidentity probe, hence `probe.rejected = 0`; a certified identity-only isogeny level rejects every nonidentity probe, hence `probe.accepted = 0` and `probe.rejected` equals the number of nonidentity probes. Added cost is asserted separately for both controls. The v1 "constant factor ≤ S" claim is withdrawn. Roots-of-unity cosets (z^m = 1) and power-residue cosets (z^{N/m} = 1) are distinct predicates; the binary `SmallPkmTower` is excluded; `character_exponent` replaces the misnamed `kappa` and never enters κ̂.

**A4.** l(dP∞) = d − g + 1 for d ≥ 2g − 1. With r independent prescribed zeros at distinct base points the projective pencil has (q^{l−r} − 1)/(q − 1) functions; l − r = 1 yields one divisor per r-subset, so v1 classes (5,3), (7,4), (8,5) are deleted. Admitted: F2 (5,2), κ_eff = 3; F5 (7,3) and (8,4), κ_eff = 4; F5 (7,2), κ_eff = 5. A probe is (r-subset of B, pencil function); functions of pole order < d or with a repeated zero are rejected and charged; the residual degree-(d−r) divisor must split over B, acceptance c·(|B|/|U|)^{d−r}; for every admitted `(F,d,r,k)`, the registry enumerates the exact projective-function space before and after exclusions; tests independence of the prescribed zero conditions; removes lower-pole functions, repeated-zero divisors, duplicate divisors and duplicate rows; and defines sampling without replacement plus its duplicate model. `required` means the number of distinct admissible probes needed by the relation/rank schedule, not the number of projective functions or raw subsets. The expected accepted distinct-row yield is derived from that deduplicated stream and the heuristic splitting law, never from κ_eff alone. The registry checks distinct available probes ≥ 8× those required at every admitted size. RR rows are homogeneous in B; the arm adds Mumford anchoring rows for [a]g and Mumford descent for h, all charged. Cantor verification of every row is a soundness check, not evidence of yield.

**A5.** The harness computes ψ(g) = [λ]g and requires λ^m = 1 and λ^{m/p} ≠ 1 for every prime p | m (exact order, L10), certifies ψ(b̂) = [λ]b̂ for every b ∈ B and the induced action on row coefficients, quotients to orbit representatives B_eff, lifts (L2) and verifies logs of all original columns. Elements with [c]b = O or orbit size < m are excluded from B at construction (fixed points of the hyperelliptic involution, x = 0 on j = 0 curves); poles are never in U. F4 laws require p ≡ 1 (mod 3) for G6 and p ≡ 1 (mod 4) for G4; F2/F5 carry only G2; C_n exists only on subfield curves and is tested on F3T with B3. Predicted constants are ideals under test, not consequences of compatibility. [pcc:unverified]

**A6(i).** Certificate: deterministic recomputation of every kernel polynomial, Vélu codomain and rational map; gcd(deg Φ, ℓ) = 1; explicit images Φ(g), Φ(h), Φ(b) for all b ∈ B; [ℓ]Φ(g) = O ≠ Φ(g); images nonidentity and pairwise distinct; the dual Φ̂ with Φ̂∘Φ = [deg Φ]. The transported predicate is exactly M′(z′) := M([deg Φ]^{−1} mod ℓ · Φ̂(z′)); logs pull back by L4 and are verified in the source group, [x]g = h on E. The 64-pair homomorphism spot-check and 8-pair Weil-pairing check (independent ℓ-torsion inputs only, else SKIPPED) are supplemental. Failure is recorded as "no certified destination within the 64-step walk and certificate rules", never as a CM or graph theorem. Implemented scope at this writing: one prime-field rational 2-isogeny; degree-3 maps, chains, walks and extension-field maps are Stage-3 deliverables. [pcc:unverified]

## 3. Instances, streams, custody (B6, B11)

Widths: k is the bit-length of ℓ. Arithmetic: Montgomery u64 for moduli < 2^64, u128 for moduli < 2^127; F_ℓ scalars u128 throughout. Sizes needing u128 are admitted only after Stage-1 conformance passes; otherwise removed before freeze. A feasibility audit at freeze may demote any family to report-only; demotions are recorded.

Public streams: key = SHA-256("mt-panel-v2|public|" ‖ domain ‖ "|" ‖ label); ChaCha20 (IETF), nonce = SHA-256("nonce|" ‖ label)[0..12], counter 0; domains instance, probe, walk, la, boot. Integer in [0,M): draw ⌈bitlen(M)/8⌉ bytes, mask to bitlen(M) bits, reject ≥ M. A/B inputs are paired by hashes of materialized inputs, never by equal seeds.

Registry laws; every entry carries L0 certificates for all primes, exact #G, ℓ ∥ #G, c, g ≠ O, [ℓ]g = O:

| Family | Law | Ladder | (κ,γ) / role |
|---|---|---|---|
| F1 | ℓ = NextPrime(2^{k−1} + u), u uniform < 2^{k−2}; p = 2ℓ+1; redraw u until ℓ and p both prime | k ∈ {40,48,56,64} (64 needs u128) | A regime |
| F1T | p = 2310ℓ + 1, same joint rejection | k ∈ {40,48,56,64} (≥52 needs u128) | triviality control |
| F2 | y² = f, f monic deg 5 seeded, gcd(f,f′) = 1; #J by BSGS in Hasse–Weil interval; #J = cℓ, c ≤ 4; g = [c]D ≠ O | q bits {13,15,17,19,21} | (2,2) |
| F3 | E/F_{q^n}, a,b ∈ F_{q^n} seeded, j(E) ∉ F_{q^d} for proper d | n; U = {P : x(P) ∈ F_q}; #E by BSGS; ℓ ∥ #E, c ≤ 16 | n=3: {9,11,13,15}; n=4: {7,8,9,10,11}; n=5: {6,7,8} report-only | (n,n) |
| F3T | E/F_q seeded; G = ℓ-Sylow of E(F_{q^n}) ⊂ ker Tr; ℓ ∥ #E(F_{q^n}), ℓ ∤ #E(F_q); n ∈ {3,5} | n=3: {11,13,15}; n=5: {7,9} | rho; A3, A5 C_n |
| F4 | E/F_p, p seeded; j = 0 (p ≡ 1 mod 3), j = 1728 (p ≡ 1 mod 4), generic; Cornacchia + twist test / BSGS; ℓ ∥ #E, ℓ ≥ p/8 | p bits {32,36,40,44,48} | rho |
| F5 | as F2 with deg f = 7 | q bits {8,9,10,11,12} | (3,3) |

Sanity vectors (p = 2³¹ − 1; secp256k1) are conformance only.

**Custody.** After config freeze H_cfg, an evaluator who never runs arms draws K_eval (256 bits, OS CSPRNG) and publishes Cm = SHA-256("commit|" ‖ K_eval ‖ H_cfg). Holdout instances and targets derive from SHA-256(K_eval ‖ "holdout|" ‖ F ‖ k ‖ j ‖ domain). Solvers receive only materialized (registry entry, g, h) and their hashes; manifests contain no K_eval-derived seed; K_eval is revealed after all arms, baselines and result tables are hashed. Public MASTER seeds serve tuning and conformance only: freshness, not secrecy. Evaluator streams use ChaCha20-IETF with key SHA-256(K_eval‖label), nonce=SHA-256('nonce|'‖label)[0..12], counter=0; labels are `instance/<F>/<k>/<j>`, `target-x/<F>/<k>/<j>/<t>`, `t2/<F>/<k>/<j>/<t>`, and `salt/<F>/<k>/<j>/<t>`. Integers use fixed-width unsigned big-endian encoding and rejection sampling; salts are 32 bytes revealed with K_eval and all consumed-stream metadata. Commitments are ordered by (F,k,j,t), with x encoded as 16-byte big-endian before `SHA-256(x‖salt)`. These rules support independent bitwise regeneration without exposing x to solvers.

**Targets.** T1: x uniform in [1, ℓ−1] by rejection from the K_eval stream, h = [x]g, commitment SHA-256(x ‖ salt) published before runs. T2: h = [c]·HashToGroup(the registered `t2/<F>/<k>/<j>/<t>` evaluator-stream output); F1 maps to [1, p−1]; curves and Jacobians use try-and-increment on x with parity-selected y, D = P − P∞ on Jacobians; h = O is rejected and resampled with all consumed stream bytes logged; h ∈ ⟨g⟩ because ℓ ∥ #G. Verification only by [x]g = h.

**Workloads.** Primary: one cold target per run (setup + collection + LA + descent); one T1 run and one T2 run per holdout seed. Secondary, exploratory: one setup + six descents (3 T1, 3 T2) per instance, every baseline receiving the same total budget and required to solve all six. Any post-holdout change creates a new panel version with a fresh K_eval; repeated holdouts are never selected among.

**Primary target-type rule.** At each size, compute the paired log-cost difference separately for T1 and T2, then take their arithmetic mean on the log-cost scale before fitting each seed's OLS slope. The two runs share a seed and are clustered within it; censoring is handled by §6's censoring-aware primary fit. Secondary cold six-descent workloads are exploratory only. Equivalence tests and tuning-derived J use the same log-averaged observations and within-seed clustering, not independent 2J samples. No separate T1/T2 confirmatory hypotheses are added; all target-type-specific results are exploratory.

## 4. Relations, rank, verified logs (B7)

Column universe B_eff (orbit representatives, else B). Rows: [a_j]g = Σ_i c_{ji} b̂_i (probe rows); 0 = Σ_i c_{ji} b̂_i (RR rows); LP-composed rows. h never enters the matrix. Every row is recomputed in G before storage, composed rows after composition; both charged. Rank certificate: rank(M) = |B_eff| by a randomized sparse-rank algorithm (Kaltofen–Saunders preconditioning, block Wiedemann, projections from F_{ℓ^d} with d chosen so the registered error bound is ≤ 2^{−40}), charged to la; deficiency ⇒ more rows (charged) and rerun. Logs by block Wiedemann, lifted to every original column; [x_b]g = b̂ checked for all b ∈ B; then descent and [x]g = h. COMPLETE iff rank certificate, all base logs and the target verify. Verified logs certify the answer set; the rank certificate certifies the matrix; both are required and reported separately. Row rank of supplied rows (`RelationRank`) and dense elimination are not substitutes. [pcc:unverified]

## 5. Costs, memory, censoring, replay (B10)

Counters at the `arith` boundary (extension-field ops decomposed into base-field ops): mul, sqr, add, inv; F_ℓ scalar ops lmul; word operations wop for union-find, hash/table probes, comparisons, record moves, DP-table work. Registered cost C = mul + sqr + 0.1·add + 20·inv + lmul + 0.1·wop; sensitivity weights inv ∈ {10,40}, wop ∈ {0.05,0.5} are reported, any gate decision that flips under a sensitivity weight is flagged model-dependent, and the field-only component is reported separately. Buckets: setup (base, tower, walk, Vélu, pilot), probe.accepted/partial/rejected (filter exponentiations, failed roots, failed Semaev solves, rejected RR functions), match, la (rank certificate, Wiedemann, reruns), descent, verify; every executed path is charged, including setup exponentiations; omission invalidates. Memory: a counting allocator with explicit per-type sizes gives live and peak bytes (mem.peak, including partial records and relation store); RSS is secondary. [pcc:unverified]

Censoring: C_cap = 2^40, M_cap = 32 GiB ⇒ CENSORED at cap, retained in every paired analysis and failure map. Wall-clock 8 h ⇒ ABORTED (infrastructure); the harness reruns once automatically before any result is inspected; a second abort is recorded as CENSORED at the observed C. No post hoc drops.

Replay: bitwise for mathematical outputs, public seeds, discrete counters, relation/matrix hashes and decisions; core-seconds within ±10% and RSS within ±5% as tolerance checks. Fixed probe partitioning and reduction order, seeded projections, no HashMap on output-affecting paths.

B1 budget(F,k) is fixed at freeze from B2's tuning medians at the two smallest sizes. For polynomial-regime F2/F3/F5, extrapolate with B2's fitted polynomial e on the registered s=ln N coordinate. For prime-field F1/F1T, extrapolate with the fitted L[1/2] constant A on s=√(ln N·ln ln N). For F4/F3T, use B3's measured same-target rho medians and its registered per-size model instead of B2. Each family's named reference workload, fitted model, two tuning medians and resulting numeric budget are frozen before evaluator-key generation; the same budget serves every comparison.

## 6. Statistics and gates (B5)

κ̂: on two fixed tuning instances per family (smallest and largest admitted size), nested bases at β ∈ {0.55, 0.65, 0.75, 0.85}, one fixed probe stream of 2^16 probes, Clopper–Pearson 95% intervals, weighted LS of ln Pr versus ln(|B|/|U|). Applies to F2, F3 (n = 3, 4), F5 only.

Seeds: tuning j ∈ {0,1,2} at the two smallest sizes. Holdout J per (F,k) is chosen at freeze as the smallest of {6, 8, 12, 16} whose predicted 95% half-width for Δe — from the tuning standard deviation of paired log-cost differences and the ladder's Σ(s_i − s̄)² — is ≤ 0.015; expected J = 12 for F2 [pcc:unverified].

Estimator: within each holdout seed both arms run the full ladder on identical instances; Δe_j is the difference of per-seed OLS slopes; primary CI is Student-t over the J values; secondary are a paired seed-cluster bootstrap (seeds resampled with their entire ladders, 2000 resamples) and a residual bootstrap. The primary estimator is a censoring-aware interval-censored paired slope likelihood retaining every capped observation and common registered cap; uncensored-only OLS and Tobit are sensitivity analyses only. At least 4 uncensored sizes per seed are required for the sensitivity fit, not to delete caps from the primary fit. G1's COMPLETE-everywhere requirement independently prevents a censored arm from earning support. TOST at α = 0.05 uses the 90% two-sided CI. Margins: δ_eq = 0.03, δ_min = 0.05 on e; δ_A = 0.03 on A. The confirmatory family contains exactly one G1 hypothesis: A1 on F2, contrast (II), total cold cost, using the log-averaged T1/T2 target rule, with Holm adjustment at α = 0.05 across that single declared hypothesis. Every other arm, phase, contrast, family, and target-type analysis is exploratory/report-only. A4's positive Δe predictions are worsening claims evaluated by G4/consistency, not improvements and not members of G1. Comparators: B2 for F1, F2, F3, F5; B3 for F4, F3T.

- **G0 Instrument** (halt on failure): (a) F2 contrast (I): CI(Δe^probe_2LP) ⊆ [−1/6 − 0.05, −1/6 + 0.05] and CI(Δe^la) ⊆ [−δ_eq, δ_eq]; contrast (II) CI reported as diagnostic. (b) C0 replays bitwise and its pinned statistic lies within pinned tolerance. (c) References at β0 on F2, F3 n=3, F3 n=4, F5: ê within 0.05 of 2/3, 1/2, 2/5, 1/2. (d) |κ̂ − κ| ≤ 0.1 on the β-grid. [pcc:unverified]
- **G1 Support**: Holm-adjusted CI(Δe) upper bound < −δ_eq and |Δê| ≥ δ_min; ≥ 4 uncensored sizes in every seed; COMPLETE everywhere; both cold targets verified; κ̂ consistent with the mechanism; A6 additionally passes G4.
- **G2 Width/constant-only**: TOST Δe ⊆ ±δ_eq and per-size, per-phase paired log-cost differences within ±0.15 of the predicted constant.
- **G3 Kill**, any of: CI(Δe) lower bound > −δ_eq with cost ratio to the comparator ≥ 0.9 at the two largest uncensored sizes; CENSORED at ≥ 2 sizes where the reference is COMPLETE; holdout FAIL surviving triage (a reproducing harness/arith defect with a test; a fix creates a new version); no certified destination at every size (A6); |κ̂ − κ| > 0.3 without registered explanation.
- **G4 Equivalence**: TOST Δe ⊆ ±δ_eq and paired per-size log-cost differences within ±ln 1.25 at every registered size (Φ cost included, reported separately); for A6(i) also identical recovered x.
- **G5 Baselines**: B3 gop within ±25% of √(πℓ/(2m)) per size; B1 success rate with a Wilson 95% interval at the frozen budget.

## 7. Registered predictions — all [pcc:unverified]

| Arm | Family | Prediction | Gate |
|---|---|---|---|
| C0 | F1 | bitwise replay; pinned statistic within tolerance; ΔA ≈ 0 | G0b |
| A1 2LP (I) | F2 | Δe^probe = −1/6, Δe^la = 0, Δe = 0 | G0a |
| A1 2LP (II) | F2 | Δe = −1/6 (mechanism+width) | G1 (sole confirmatory hypothesis) |
| A1 1LP (I) | F2 | Δe^probe = −1/12 | report |
| A1 2LP (I)/(II) | F5, F3 n=3; F3 n=4 | −1/12/−1/18; −1/20/−1/40 | report (below δ_min) |
| A2, A3 | F1T; F3T, F4 | power-residue/trace accept-all gives probe.rejected = 0; certified identity-only isogeny gives probe.accepted = 0 and all nonidentity probes rejected; cost ratio > 1 | control |
| A4 (5,2) | F2 | +1/6 common B; +1/12 optimized | consistency |
| A4 (7,3), (8,4) | F5 | +1/12 common B; +1/30 optimized; mutually equivalent | consistency; G4 |
| A4 (7,2) | F5 | +1/6 common B; +1/18 optimized | consistency |
| A5 G2 | F2–F5 | Δe = 0; probe −ln 2, la −2 ln 2; B3 gop −½ ln 2 | G2, G5 |
| A5 G4/G6; G2×C_n | F4; F3T | B3 gop −½ ln 4, −½ ln 6; −½ ln(2n) | G5 |
| A6(i) | F3, F4 | Δe = 0; identical x; cost within ln 1.25 including Φ | G4 |
| B2 vs B3 | F2 | both e ≈ 1/2 (B2 at β2); IC constants worse at these sizes | — |

Headline: no arm other than A1 is predicted to improve e; A1's contrast-(II) gain is mechanism+width; A4 is a predicted worsening evaluated for consistency; every other positive-looking effect resolves under G2/G4 as constant or width [pcc:unverified].

## 8. Lean obligations (B12) — required before freeze; none claimed proved here

Deliverable: `lean/MAP.md` with file path, declaration, hypotheses and `#print axioms` output per item; CI `lake build` is a freeze blocker.

- L0 `Registry.primeCert_sound`: Pocklington/Pratt certificate ⇒ `Nat.Prime`, via Mathlib's Lucas primality theorem (declaration recorded at freeze); MR base set for k ≤ 64 cited, not reproved.
- L1 `Log.unique`: prime-order cyclic group, [x]g = h ∧ [y]g = h ⇒ x ≡ y (mod ℓ).
- L2 `Orbit.lift`: λ ∈ (ZMod ℓ)ˣ of exact order m acting freely on B (every orbit of size m), rows equivariant ⇒ any quotient-system solution lifts to the full system.
- L3 `LP.cycleCompose`: in the free Z-module on U, a cycle of partials with coefficients ±1 on L composes to an element supported on B.
- L4 `Transport.pullback`: T a homomorphism, T(g) of order ℓ, h ∈ ⟨g⟩ ⇒ log_{Tg} Th ≡ log_g h; corollary for Φ̂∘Φ = [d], gcd(d,ℓ) = 1. Trusted: Vélu correctness (Rust recomputation).
- L5 `Divisor.multisetCount`: effective degree-d divisors supported on B (degree-1 places) number C(|B| + d − 1, d).
- L6 `Pool.monotone`: (|B|/|U|)^κ decreasing in κ for |B| < |U|.
- L7 `Kummer.pred`: cyclic of order N, m | N: z^{N/m} = 1 ⇔ z is an m-th power.
- L8 `Trivial.mthPower`: cyclic of prime order ℓ, gcd(m,ℓ) = 1 ⇒ every element is an m-th power.
- L9 `Trivial.subgroup`: every subgroup of a prime-order cyclic group is ⊥ or ⊤.
- L10 `Scalar.exactOrder`: λ^m = 1 ∧ (∀ prime p | m, λ^{m/p} ≠ 1) ⇔ orderOf λ = m.

Not formalized: Cantor arithmetic, Semaev systems, point counting, statistics — covered by conformance tests and end-to-end verification [x]g = h.

## 9. Implementation matrix and stages (B12)

Default status is NOT IMPLEMENTED; a row enters a gate only at END-TO-END (cold arbitrary target solved and verified, replay round-trip, all buckets charged). [pcc:unverified]

| Component | Needed by | Status now |
|---|---|---|
| u64 field arithmetic; small-curve exhaustive 2-isogeny test | all | CONFORMANCE-ONLY |
| u128 field/F_ℓ arithmetic; F_{q^n} towers; Cantor g = 2,3; Vélu deg 2/3 over F_{q^n} | F1 k=64, F1T, F2, F3, F5, A6 | NOT IMPLEMENTED |
| Streams, registry laws, certificates, L0 export; evaluator custody tool | all | NOT IMPLEMENTED |
| Mumford/Semaev decomposition, β0/β2 base laws, β-grid κ̂ | F2, F3, F5 | NOT IMPLEMENTED |
| Union-find 1LP/2LP, row verification, relation store | A1 | NOT IMPLEMENTED |
| Block Wiedemann, rank certificate, lift, verified logs, descent | all IC | NOT IMPLEMENTED |
| RR presentations; orbit actions with exact-order checks | A4, A5 | NOT IMPLEMENTED |
| Isogeny-chain certificate, Φ̂, M′ | A6(i) | NOT IMPLEMENTED |
| Rho, PDP, frozen budgets | B1, B3 | NOT IMPLEMENTED |
| Counting allocator, buckets, caps, manifests, replay | all | NOT IMPLEMENTED |
| Stats: per-seed slopes, t-CI, cluster bootstrap, TOST, Tobit, Holm | gates | NOT IMPLEMENTED |
| Online-elimination matcher, `RelationRank`, `SmallPkmTower`, abscissa `OrbitClosure` | — | EXCLUDED |

Stages, each closing only on its acceptance tests: [pcc:unverified]
0. Foundations: arith (u64/u128, towers, Cantor, Vélu), counters, allocator, streams, registry+certificates, harness/replay. Accept: sanity vectors; replay round-trip at the smallest size of every family.
1. Instrument: F2 Mumford IC end-to-end at β0 and β2, A1 union-find, rank certificate, verified logs, descent; β-grid tool; B3, B1. Accept: G0(a),(c),(d) analogues on tuning seeds (not holdout evidence).
2. Breadth: F5; F3 n=3,4 Semaev with registered per-probe cost; A4; A5 G2; A1 on F3/F5. Accept: cold targets verified on tuning instances; A4 probe-count check.
3. Controls and transport: F1/F1T plain-base IC with C0 replay harness; A2/A3 triviality controls; F4 orders with G4/G6; F3T with C_n; A6(i) chains over F_p then F_{q^n}. Accept: A2/A3 assertions hold; A6(i) identical x on tuning instances.
4. Gates and custody: stats crate, implementation-matrix sign-off, Lean build, evaluator tool. Accept: every row END-TO-END, EXCLUDED, or report-only.

## 10. Freeze and emission order

1. Stages 0–4 complete; L0–L10 build; implementation matrix signed; commit H_impl.
2. Public registry and tuning instances emitted with certificates; commit H_reg.
3. Tuning on tune/* at the two smallest sizes: select B2 per family, confirm β laws and cost-equation assumptions, fix J; freeze configs; commit H_cfg.
4. Evaluator draws K_eval, publishes Cm, materializes holdout instances and targets (certificates public, x sealed).
5. G0 on holdouts; failure halts and requires a new panel version.
6. All arms and baselines; classification G1–G5; reveal K_eval; report e or A, w, b, c with CIs, phase slopes, κ̂, cost ratios, censoring map, replay hashes, Lean status, implementation matrix.

The only route for a membership or transport effect to be reported as an exponent change is G0 → G1 (Holm-adjusted) → G4 where transport is involved, on evaluator-custody holdouts, with rank certificate, all base logs verified, cold arbitrary targets verified in the source group, and every bucket charged. [pcc:unverified]
