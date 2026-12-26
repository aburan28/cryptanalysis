# Prime-field ECDLP toy panel v1 (Rust-first, Lean-checked)

## 0. Ground rules

**Evidence binding.** This document asserts nothing about the repository's current contents. The runner must emit `evidence.json` listing `(path, git_commit, blake3)` for every compiled source file and every artifact; any stage whose required input artifact is absent reports `BLOCKED`, never a scientific verdict. Final report claims cite `(path, commit, line-range)` only.

**Two check classes.** *T-checks* are theorem-backed: a failure is an **implementation failure** (stage `HALT`, no claim). *H-checks* are pre-registered hypotheses: a failure with all T-checks green is a **negative result**. Every polynomial-path result is cross-checked against the semantic group-law oracle; disagreement is always an implementation failure.

**Toolchain.** Stable Rust; crates: `std`, `blake3`, `rand_chacha`, `rand_core`, `serde_json`. All arithmetic `u128`; `p < 2^20` so `F_{p^2}` and `Z/p^2` products fit.

**Seed manifest.** Master `M = 7a1d0e4c9b2f6e8853a0c1d2e3f40596b7c8d9eaf0012345678a9bcd0ef1a2b3` (32 bytes). Child key `= blake3::derive_key(ctx, M)`, `ctx = "ecdlp-panel-v1/<panel>/<stage>/<instance>/<purpose>"`; stream `= ChaCha20Rng::from_seed(child)`. Every stream records bytes consumed. Fixed contexts: `common/instance-search/<I>`, `common/targets/<I>/planted`, `common/targets/<I>/random`, `A/dsum/<I>/sample`, `C/ribbon/<I>/alphabeta`, `C/tangent/<I>/v`, `C/lift/<I>/delta`.

**Resource cap.** 1 machine, ≤4 cores, ≤6 CPU-h total, ≤2 GiB RSS, ≤20 min wall/stage; overflow → `TIMEOUT` (not a negative result).

**Replay certificate** `replay.json`: protocol version, `M`, KDF name, context list with bytes consumed, `rustc -V`, blake3 of `Cargo.lock`, git commit, instance tuples, per-stage `(inputs_hash, outputs_hash, counts, status)`, resource usage, Lean commit + obligation statuses. Re-run with same `M` must reproduce every `outputs_hash` byte-exactly; timings are excluded from determinism.

## 1. Shared primitives and instances

**Field.** `F_p`: χ(u)=u^{(p−1)/2}; √u=u^{(p+1)/4} (p≡3 mod 4); Tonelli–Shanks for `F_{p^2}=F_p[s]/(s²+1)` (p≡3 mod 4 ⇒ d=−1 is a non-residue). Frobenius π(c+ds)=c−ds.

**Curve.** E: y²=f(x)=x³+ax+b. Affine law: λ=(y₂−y₁)/(x₂−x₁) or (3x₁²+a)/(2y₁); x₃=λ²−x₁−x₂; y₃=λ(x₁−x₃)−y₁. Twist E^d: d·y²=f(x) (same x-line). #E=p+1+Σ_xχ(f(x)); #E^d=2p+2−#E.

**Summation polynomials** (identical for E and E^d in the d·y² model):
S₂=x₁−x₂; S₃=A X²−2B X+C with A=(x₁−x₂)², B=(x₁+x₂)(x₁x₂+a)+2b, C=(x₁x₂−a)²−4b(x₁+x₂); identity B²−AC=4f(x₁)f(x₂).
S₄(x₁..x₄)=Res_X(S₃(x₁,x₂,X),S₃(x₃,x₄,X)) via Res(aX²+bX+c, a′X²+b′X+c′)=(ac′−a′c)²−(ab′−a′b)(bc′−b′c).
S₅=Res_X(S₃(x₁,x₂,X),S₄(x₃,x₄,x₅,X)): obtain the quartic's X-coefficients by evaluating at 5 points + Lagrange interpolation, then 6×6 Sylvester determinant mod p. Degree of S_k: 2^{k−2} per variable, total (k−1)2^{k−2}; measured by restriction to a random line and interpolation (D+2 points).

**Semantic oracle.** `is_rel(P₁..P_k)`: ∃ signs ε with Σε_iP_i=O (2^{k−1} sums).

**Instances** (search in increasing prime p≡3 mod 4, (a,b)∈F_p*² from `common/instance-search/<I>`, ≤2¹² draws per p, reject 4a³+27b²=0):
- **I1s / I1m**: n=#E prime and n′=#E^{−1} prime (coprime odd twin pair). p∈[257,1021] / [2¹⁶,2¹⁷).
- **I2s / I2m**: f has exactly one root x₀ (E[2](F_p)=E^d[2](F_p)=⟨T⟩, T=(x₀,0) shared), n=2q, n′=2q′ with q,q′ prime. Same p ranges.
Generator G: any non-O point (I1); G=2P₀ of order q (I2).

**Factor box.** V=[0,B), B=32 (s) / 64 (m); V_E={x∈V: χ(f(x))=1}, V_T={f(x)=0}, V_{E^d}={χ=−1}; F_E={(x,±√f(x)): x∈V_E}. Decomposition weight m=3 (S₄) primary, m=4 (S₅) stretch.

**Targets** (identical for all panels): `planted` (K=64: Σ of m stream-chosen F_E points, records witness), `random` (K=64 s / 1024 m: R=kG, k from stream), `arbitrary` (CLI `--target x:y`, on-curve T-check; log k recovered by BSGS *only* for post-hoc verification, never fed to solvers). Random-matched controls: for every planted target, one random target with the same χ-class of x_R and same residue of k mod 2.

**Cost.** Global counters of F_p multiplications and inversions, plus wall time.

## 2. Panel A — shared-x quadratic-twist splitting

**A0 Fiber table** (shared with B0). For each x∈F_p store f(x), χ(f(x)), the square root on E or E^d. T-checks: ∀x, #{y: y²=f(x)}+#{y: d y²=f(x)}=2; Σ_x gives n+n′=2p+2; n,n′ match the instance predicate.

**A1 Direct-sum / anti-Frobenius** (I*s exhaustive; I*m sampled). Exhaustive count #E(F_{p²})=p²+1+Σ_{x∈F_{p²}}χ₂(f(x)), χ₂(z)=z^{(p²−1)/2}; T-check: =n·n′. Embed ψ(x,y′)=(x,s·y′) for (x,y′)∈E^d(F_p); T-checks: ψ(E^d) ⊂ E(F_{p²}); π acts as +1 on E(F_p), −1 on ψ(E^d(F_p)). Sample 256 points P̃∈E(F_{p²}) (random x, Tonelli–Shanks). I1: u=(nn′+1)/2, P⁺=u(P̃+πP̃), P⁻=u(P̃−πP̃); T-checks: πP⁺=P⁺, πP⁻=−P⁻, P⁺+P⁻=P̃, (nn′)P̃=O; E(F_p)∩ψE^d(F_p)={O}. I2: 2 is not invertible mod nn′; T-checks: (P̃+πP̃)+(P̃−πP̃)=2P̃, E(F_p)∩ψE^d(F_p)={O,T}, ψ(T)=T.

**A2 Relation enumeration and classification** (shared table with B1). For each target R and each sorted tuple x∈V^m (unfiltered box), evaluate S_{m+1}(x,x_R); also homogeneous S_m over V^m (twist relations without target). For each zero: lift x_i to P̃_i∈E(F_{p²}) (y∈F_p if χ=1, y∈sF_p if χ=−1, y=0 if x∈V_T); find signs (T-check: `is_rel` must succeed); record χ-pattern (#QR,#NR,#T), flags `degenerate` (x_i=x_j or f(x_i)=0), class ∈{pure-E, pure-E^d, mixed}. For mixed: compute Σ_{QR}ε_iP_i and Σ_{NR}ε_iP̃_i; T-check (L2): both lie in E(F_p)[2]; hence in I1 every mixed zero is a pair of sub-relations with sum O (`mixed-decomposable`), in I2 either that or both sums equal T (`mixed-T`). Apply π to each K-point: T-check: π(P̃) is again a K-point over the same x (anti-Frobenius action); for `mixed-T` the two K-points differ ⇒ Panel C predicts Jacobian-singular (cross-check in C1).

**A3 Accounting.** Baseline-A: filtered enumeration over V_E^m only. Shared: V^m. Report sets Rel_E(filtered), Rel_E(shared), Rel_{E^d}(shared), costs (tuples, mults, wall), relations per 10⁶ mults for (i) E alone, (ii) E and E^d together. Heuristic expectations recorded as informational: |Rel_E|≈C(|V_E|+m−1,m)/n per target; shared cost ≈2^m× filtered.

**H-checks.** [pcc:unverified]
- H_A3 ("shared-x helps solving E alone"): SUPPORT iff Rel_E(shared) contains a non-degenerate relation absent from Rel_E(filtered), verified by `is_rel`, on any instance. KILL iff set equality on all instances. Pre-registered expectation: KILL (same polynomial, same points).
- H_A3′ ("shared-x helps when solving both curves"): SUPPORT iff (|Rel_E|+|Rel_{E^d}|)/cost_shared ≥ 1.1·|Rel_E|/cost_filtered on ≥3 of 4 instances. Expectation: KILL under enumeration accounting (2× relations for 2^m× work). Per-polynomial-system accounting (ratio exactly 2 by partition) is reported as informational; the toy cannot measure Gröbner cost.
- Mixed-yield: SUPPORT for "mixed relations are a usable third source" iff #mixed non-degenerate zeros with both sub-sums ≠ O,T is >0 — impossible by L2; any such zero passing `is_rel` is an implementation failure.

**Negative vs failure.** Negative result: H_A3/H_A3′ killed with all T-checks green. Implementation failure: any T-check fails, planted targets not recovered, or `is_rel` disagrees with S_{m+1}=0.

## 3. Panel B — presentation variation in summation systems

All stages consume A0/A2 artifacts on identical (instance, V, targets).

**B1 Raw (R0).** Variables x₁..x_m; equations: S_{m+1}(x,x_R)=0 (degree 2^{m−1}/variable) plus membership x_i∈V_E (degree |V_E| each; realised by enumeration of sorted tuples over V_E^m — exactly A2's filtered run). Record: #tuples, #zeros, #non-degenerate multisets (natural yield), measured total degree, planted recovery (T-check: 64/64), decomposable fraction for `random` vs `planted` vs `arbitrary`.

**B2 Permutation-symmetrized (R1).** Build S_{m+1} symbolically (sparse `BTreeMap<exponent-vector,F_p>` polynomial engine; resultant formula above), then rewrite in e₁..e_m (elementary symmetric in x₁..x_m, x_R fixed) by leading-term reduction. Check for m=2: S₃=(e₁²−4e₂)x_R²−2[e₁(e₂+a)+2b]x_R+(e₂−a)²−4be₁ (L4). Record: #monomials, degree per e_i, total degree, variable count m, equations 1 (+ membership, now "the polynomial T^m−e₁T^{m−1}+…±e_m splits over V_E", not polynomial in e). Natural yield in e-space (I*s only): enumerate e∈F_p^m, count zeros of Σ̃; classify split (all roots in V_E), split-outside-V, non-split (roots in extensions). T-check: #split zeros = #multisets from B1.
- H_B1: SUPPORT iff per-variable degree in e strictly below 2^{m−1} for all e_i and total degree below B1's, with zero count identity holding. Expected: SUPPORT on degree, but no change in yield (yield is a set identity).

**B3 Rational-2-torsion-compatible (R2), I2 only.** With T=(x₀,0): A=3x₀, B=3x₀²+a; u=x−x₀; E≅y²=u³+Au²+Bu. 2-isogeny φ(u,y)=(y²/u², y(B−u²)/u²) onto Y²=X³−2AX²+(A²−4B)X; short form via X′=X−2A/3: a′=−A²/3−4B, b′=(2A³−72AB)/27. Factor base image V′={x(φ(P)):P∈F_E}, x(φ(P))=x+2x₀+(3x₀²+a)/(x−x₀). T-checks: φ homomorphism on 256 random pairs, φ(T)=O, #E′=#E by exhaustive count, φ(P)∈E′. Equation: S_{m+1}^{E′}(x′,x′(φ(R)))=0. Each zero gives ΣP_i∈{R,R+T} (L5); resolve by group law. Record candidates/target, resolved relations/target, |V′| versus |V_E| (collisions when P and P+T both in F_E), degrees (unchanged), cost.
- H_B2: SUPPORT iff cost-to-reach-full-rank (B5-style on I2m in the order-q quotient, relations doubled by multiplication-by-2) ≤ 0.9× R0. Expected: candidate yield ratio ≈2 (report CI), net cost ratio ≈1 ⇒ KILL.

**B4 Target-native / eliminated (R3).** Precompute D={x(ΣP_i): multisets of m points of F_E} as a sorted table (size ≤ C(|F_E|+m−1,m)) and, for I*s, the univariate P_D(X)=∏_{d∈D}(X−d) (the x_R-elimination ideal generator, degree |D|). Per target: one lookup / one evaluation. Record precompute cost, per-target cost, crossover target count versus R0, and decomposability of the *actual arbitrary Q* versus randomized R=Q+kG (same table).
- H_B3: arbitrary targets are decomposable at a rate distinguishable from random-matched controls. KILL iff two-sided binomial test p>0.05 on all instances (expected KILL).

**B-unavailable (I1).** [pcc:unverified] T-check (L6): n prime >3 ⇒ no F_p-point of order 2 or 3 ⇒ Montgomery, twisted Edwards, Hessian models and R2 are `N/A`; the 2-torsion field is F_{p³} (f irreducible, verified by root scan). Report R2 for I1 as `N/A` with proof reference; no fallback is scored.

**B5 Full cost (I1m, R0/R1/R3).** Toy index calculus: for targets R_j=a_jG+b_jQ (a_j,b_j from stream), collect relations until the relation matrix over Z/n has rank |F_E|+1 (dense Gaussian elimination mod n); solve k; T-check kG=Q against BSGS. Report targets consumed, relations, rank trajectory, total mults, wall. Baseline: BSGS/Pollard-rho wall for the same Q.
- Negative result: all H_B killed with T-checks green. Implementation failure: planted miss, φ non-homomorphic, rank never reaching full with ≥3|F_E| relations (suggests wrong relation matrix), or `kG≠Q`.

## 4. Panel C — first-order ribbon/pullback membership

**Construction.** Dual numbers F_p[ε]/(ε²): (a+bε)(c+dε)=ac+(ad+bc)ε, (a+bε)^{−1}=a^{−1}−a^{−2}bε. Jets: S(x+εe_i)=S(x)+ε∂_iS(x) gives exact partials with the *same* resultant code (automatic differentiation); also ∂_aS, ∂_bS by dualizing a,b. Ribbon: E_ε: y²=x³+(a+εα)x+(b+εβ). Z=V(S_{m+1}); K={(P_i)∈E^{m+1}: ΣP_i=O}≅E^m, x-projection K→Z generically 2:1 (global sign).

**No-go (L7).** For any F_p-algebra A with augmentation A→F_p split by F_p→A (all Artinian local F_p-algebras, in particular F_p[ε]), Z(A)≠∅ ⇔ Z(F_p)≠∅ and the fibre of Z(A)→Z(F_p) over z is the tangent space. Hence first-order data can never create or destroy membership; its only content is tangent dimension at F_p-zeros.

**Proposition C-2 (to test; L8/L9 underpin m=2).** For an F̄_p-zero z with K-point (ε_iP_i): ∇S(z)=0 ⇔ there is a second K-point over z not equal to ±(ε_iP_i) ⇔ ∃ proper nonempty I⊂[m+1] with Σ_{i∈I}ε_iP_i∈E[2] and neither I nor I^c consisting only of 2-torsion points (“residual-2-torsion partial sum”). Consequences: trivial sub-relations (P,−P,…) are singular; a single 2-torsion P_i is singular for S₃ but smooth for S_{k≥4}; Panel A's `mixed-T` zeros are singular.

**C0 Arithmetic T-checks.** Ring axioms and inverses for F_p[ε] and Z/p² on 10⁴ stream samples; dual evaluation reproduces finite differences: ∂_iS(x)=(S(x+h e_i)−S(x))/h exactly for polynomial S when computed via two evaluations and the exact derivative polynomial for S₃ (symbolic engine).

**C1 Rank classification** (inputs: A2/B1 zero tables). For every zero z: compute ∇S_{m+1}(z) by jets; `singular` iff all m+1 partials vanish. Independently compute the subset criterion over all proper I (≤30 subsets). H_C2: agreement 100% on every instance and target class. Disagreement protocol: re-evaluate ∇ by symbolic derivative (m=2,3) and by finite differences; if codes agree and still contradict the criterion ⇒ genuine negative result for C-2 as stated (mathematical, not an ECDLP advance). Report rank statistics by class (pure/mixed-T/degenerate/planted/random/arbitrary).

**C2 Ribbon obstruction.** Draw (α,β) from `C/ribbon`. For each zero z compute o(z)=α∂_aS(z)+β∂_bS(z). Smooth z: lift δ_i=−o(z)/∂_iS(z) on one nonvanishing coordinate; T-check S_ε(z+εδ)=0 in F_p[ε] (L8). Singular z: a lift exists iff o(z)=0 (L8). Prediction (K is smooth over the (a,b)-moduli, so every K-point lifts and its image lifts z): o(z)=0 for **all** zeros, including `mixed-T` and degenerate. Explicit K-lift for cross-check: y_ε=y+ε(αx+β)/(2y) for y≠0; for T=(x₀,0): x_ε=x₀−ε(αx₀+β)/f′(x₀); mixed points lifted over F_{p²}[ε]. If o(z)≠0 while the explicit K-lift satisfies S_ε=0 ⇒ implementation failure; if the K-lift fails too ⇒ report as negative result against the smoothness argument (unexpected; escalate).

**C3 Tangent principality / pullback.** For each relation ΣP_i=O (F_p-points), draw tangent vectors from `C/tangent`: y_i≠0: δx random, δy=(3x_i²+a)δx/(2y_i); y_i=0: δx=0, δy random. Invariant differential ω(v)=δx/(2y) (y≠0), ω(v)=δy/(3x²+a) (y=0). Compute ΣP̃_i with the affine law over F_p[ε] (denominators have nonzero reduction for non-degenerate relations; degenerate ones use the doubling branch). T-check: ΣP̃_i=O_ε ⇔ Σω(v_i)=0 (divisor Σ(P̃_i)−k(Õ) principal over F_p[ε] ⇔ principal over F_p and the linear condition). I2 pullback: Σφ(P̃_i)=O_ε ⇔ ΣP_i∈{O,T} ∧ Σω(v_i)=0, and ω′(dφ v)=c·ω(v) with c constant over all samples (φ separable ⇒ étale kernel). Record `mixed-T` behaviour explicitly.

**C4 Scope of the no-go (Z/p², no section).** For each zero z with canonical lift z̃∈[0,p)^{m+1} and trivial lift of (a,b): smooth z: Hensel δ=−(S(z̃)/p)/∂_iS(z) mod p; T-check S(z̃+pδ)≡0 mod p². Singular z: since ∇S≡0 mod p, S(z̃+pδ) mod p² is lift-independent; prediction from K-smoothness over Z: S(z̃)≡0 mod p² for all 8 stream lifts. T-check; a persistent failure after symbolic re-check is escalated like C2.

**H_C (usefulness).** [pcc:unverified] "Some first-order construction yields membership information for an arbitrary target not computable from F_p-point data." KILL iff L7 is proved in Lean, C1 agreement is 100%, C2 gives o≡0, C4 congruences hold. SUPPORT would require a jet statistic at non-zeros predicting decomposability of random-matched targets (binomial test p<0.01 on two instances); L7 shows none can exist, so this is a sanity hook, not an expectation.

**Negative vs failure.** [pcc:unverified] Negative result: H_C killed; C-2 confirmed as a classifier equivalent to the exponential subset check (no speedup). Implementation failure: any L8-type lift of a smooth point fails, dual/Z-p² ring checks fail, or ∇ codes disagree.

## 5. Pairing and run order

| Shared public input | A stage | B stage | C stage |
|---|---|---|---|
| fiber table (I, p, a, b, d) | A0 | B0 | — |
| zero table over V^m, targets | A2 (unfiltered) | B1 (filtered subset) | C1, C2, C4 |
| I2 isogeny data (x₀, a′, b′) | A2 `mixed-T` | B3 | C3 pullback |
| F_{p²} embedding | A1 | — | C2 mixed lifts |

Order: instance search → A0/B0 → A1 → A2/B1 (one pass, two consumers) → C0–C4 → B2 → B3 → B4 → A3 → B5 → certificates. Each stage writes `stage.json` with status ∈ {PASS, NEGATIVE, SUPPORT, HALT, BLOCKED, TIMEOUT}.

## 6. Lean 4 proof obligations (Mathlib; no `sorry` for release except where marked)

- **L1** (A0 fiber law): odd prime p, non-square d: ∀x, |{y: y²=f x}|+|{y: d·y²=f x}|=2 (`ZMod p`, `legendreSym`).
- **L2** (A2 splitting): abelian G, automorphism σ with σ²=1, g⁺∈ker(σ−1), g⁻∈ker(σ+1), g⁺+g⁻=0 ⇒ 2g⁺=0=2g⁻; odd |G| ⇒ g⁺=g⁻=0.
- **L3** (S₃ roots; may ship partial): for affine P₁,P₂ on `WeierstrassCurve.Affine` with x₁≠x₂, S₃(x₁,x₂,X)=(x₁−x₂)²(X−x(P₁+P₂))(X−x(P₁−P₂)) via `linear_combination` with y_i²=f(x_i).
- **L4** (B2): symmetrized S₃ identity (`ring`).
- **L5** (B3): group hom f: Σf(g_i)=0 ↔ Σg_i∈ker f.
- **L6** (B-unavailable): |E(F_p)| prime >3 ⇒ no element of order 2 or 3 (Lagrange/`orderOf_dvd_card`).
- **L7** (C no-go): rings k→A→k composing to id, polynomials F_j∈MvPolynomial: (∃x∈kⁿ, ∀j F_j x=0) ↔ (∃a∈Aⁿ, ∀j (map F_j) a=0).
- **L8** (C2/C4 at first order): in `DualNumber k`, F(x+εδ)=F(x)+εΣ(pderiv_i F)(x)δ_i; if some ∂_iF(x)≠0 then ∀G ∃δ, (F+εG)(x+εδ)=0; if ∇F(x)=0 then (F+εG)(x+εδ)=0 ↔ G(x)=0.
- **L9** (C-2 for m=2): B²−AC=4f(x₁)f(x₂) (`ring`), hence S₃ has a double root in X iff f(x₁)f(x₂)=0.

Each obligation's status [pcc:unverified] (`PROVED`/`SORRY`/`NOT-ATTEMPTED`) is recorded in `replay.json`; a panel's verdict is downgraded to `UNVERIFIED` if its T-checks rely on an unproved obligation (L1, L2, L5–L9 required; L3 optional).
