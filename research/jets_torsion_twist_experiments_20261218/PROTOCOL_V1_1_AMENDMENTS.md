# Adjudication of the review and v1.1 amendment set

Scope: static check of the review's mathematical claims against the protocol, plus items both documents miss. I cannot see `jets_torsion_twist.rs`, so every Rust-specific statement in the review (line numbers, `SplitMix64`, `quadratic_twist` model, `add_jets` returning `None`) is carried as an implementer action item, not endorsed or rejected.

## 0. Bottom line

- Agree with the review's verdict: do not freeze v1 as written.
- **Reject F1** (the review's "most serious error"). The recursive resultants are Semaev's polynomials and are semantically exact at *every* tuple, including degenerate ones; the review's own example is a semantic relation. The T-check "S=0 ⇔ `is_rel`" must stay a T-check.
- **Accept F2 as a diagnosis, but both the draft's consequence and the review's proposed refinement are wrong.** The correct singularity criterion has a second clause (≥2 two-torsion coordinates); derivation and hand checks below.
- Accept F3, F4, F5, F6 (c = −1 verified `[pcc:unverified]`).
- Accept §§2–9 with the amendments below, plus five defects neither document flags: (i) C2's prediction `o(z)=0` is false at smooth zeros; (ii) B5's rank target must be |V_E|+1, not |F_E|+1; (iii) B3's factor-base image must be expressed in the short-form coordinate X′; (iv) H_B2's pre-registered expectation ("net cost ratio ≈ 1 ⇒ KILL") is wrong — a 2× density gain is predicted and must be pre-registered as a known subgroup-confinement effect; (v) the "k mod 2" matching rule is not a group invariant in I1 and uses an unknown scalar in I2.

## 1. Adjudication of F1–F6

### F1 — REJECT (keep "S=0 ⇔ `is_rel`" as a T-check)

Claim: with the protocol's definitions, S_{m+1}(z)=0 ⇔ `is_rel`(z) for every z ∈ F_p^{m+1} (indeed every z ∈ F̄_p^{m+1}), including repeated coordinates and 2-torsion coordinates.

1. The displayed 2×2 formula and the 6×6 Sylvester determinant are the resultants of **binary forms** of formal degrees (2,2) and (2,4). For binary forms F, G, neither identically zero, Res(F,G)=0 iff F and G share a zero in P¹(F̄_p); a vanishing leading coefficient is the zero (1:0)=∞, not a defect.
2. S₃(x₁,x₂;X:Z)=AX²−2BXZ+CZ² has zero set exactly {x(P₁+P₂), x(P₁−P₂)} ⊂ P¹ with x(O)=∞: for x₁≠x₂ this is L3; for x₁=x₂, A=0, B=2f(x₁), so the affine root is ((x₁²−a)²−8bx₁)/(4f(x₁)) = x(2P₁) and the other root is ∞ = x(P₁−P₁); for x₁=x₂=x₀ with f(x₀)=0, A=B=0 and C=(3x₀²+a)²=f′(x₀)²≠0, a double root at ∞ = x(T±T). The form is never zero.
3. Inductively, S_k(x₁..x_{k−1};X:Z) is a nonzero binary form of degree 2^{k−2} with zero set {x(Σ_{i<k} ε_iP_i)} ⊂ P¹, ∞ occurring iff the signed sum is O. Check for S₄: its leading X-coefficient is Res_Y(S₃(x₃,x₄,Y),(Y−x₅)²) = S₃(x₃,x₄,x₅)² (direct expansion: (ax₅²−c)²+(2x₅a+b)(bx₅²+2x₅c) = (ax₅²+bx₅+c)²), which vanishes iff some ±P₃±P₄±P₅ = O — exactly when a root sits at ∞. Hence Res_X vanishes iff two signed partial sums have equal x in P¹, i.e. iff some signed total sum is O.
4. This is Semaev's Theorem 1, stated for all x_i ∈ F̄ without distinctness. The review's example (x₁,x₁,x₃,x₃) satisfies P₁−P₁+P₃−P₃=O; `is_rel` returns true with ε=(+,−,+,−). "Generically these tuples do not admit four points summing to zero" is false.

Consequences: there is no `resultant_artifact` class; disagreement between S=0 and `is_rel` remains an implementation failure. Keep the existing `degenerate` flag (repeated x or x∈V_T), exclude degenerate zeros from *yields*, include them in all correctness checks. **Add** T-check A2.0: for micro-instances p∈{7,11,19,23}, several (a,b), compare S_k(z)=0 with `is_rel` over *all* z∈F_p^k for k=3,4,5 (≤23⁵≈6.4·10⁶ tuples). This validates the resultant code on every degenerate pattern, which is the legitimate concern behind F1.

### F2 — ACCEPT the diagnosis; REPLACE the criterion (draft and review both wrong)

The review is right that "a single 2-torsion P_i is singular for S₃" is false (its computation checks: at (0,x₂,−1/x₂) on y²=x³−x, ∂₁S₃ = 4(x₂²−1)/x₂ ≠ 0). But the review's replacement — singular ⇔ a sign flip produces a K-point different from ±(original), excluding flips on 2-torsion coordinates — is also false. Counterexample: on any curve, S₄ = (u²c′−v²c)² − (u²b′−v²b)(bc′−b′c) with u=x₁−x₂, v=x₃−x₄ lies in the ideal (u,v)², so ∇S₄=0 along the entire locus {x₁=x₂, x₃=x₄}, including (x₀,x₀,x,x) whose only K-point mod ± is (T,T,P,−P). Second counterexample: y²=x³−x at (x(T₁),x(T₂),x(T₃)) = (0,1,−1): S₃ = 0 and ∂₁S₃ = −2−2[0](−1)+2 = 0, ∂₂S₃ = 2−2 = 0, ∂_XS₃ = −2+2 = 0, yet there is no second K-point.

**Corrected Proposition C-2′** (over F̄_p, m ≥ 2). Let z ∈ V(S_{m+1}) with K-point k₀=(P_i)_{i≤m+1}, J = {i : P_i ∈ E[2]}, r = number of K-points over z modulo global sign. Then
 ∇S(z)=0 ⇔ r ≥ 2 or |J| ≥ 2.
Equivalently: ∃ proper nonempty I with Σ_{i∈I}ε_iP_i ∈ E[2], I ⊄ J, I^c ⊄ J (second K-point); **or** at least two coordinates are 2-torsion.

Sketch. ψ: E^{m+1}→A^{m+1} is the x-map (quotient by coordinatewise negation). ψ*S = unit·∏_{ε mod ±} s_ε with s_ε a reduced local equation of K_ε={Σε_iP_i=O} (reduced because the X-roots are simple generically). Branches of Z at z are the images of the K_ε through k₀; two coincide iff ε, ε′ differ only on J (local stabilizer of k₀). So Z has exactly r analytic branches at z, and r ≥ 2 ⇒ singular. If r=1, Z is the image of the smooth germ (K,k₀) under (t_i)↦(t_i for i∉J, t_i²·unit for i∈J), t_i the local parameter (x−x_i, or y at 2-torsion). K is the graph t_{i₀}=g(t′) with every ∂g/∂t_i ≠ 0 (T_kK = {Σω_i=0}, ω_i = unit·dt_i). If |J| ≤ 1, take i₀ ∈ J (or any i₀): Z is the graph x_{i₀}−z_{i₀} = unit·g(x′)², smooth. If |J| ≥ 2 and m+1 ≥ 3, pull back any linear form Σc_i(x_i−z_i)+Q(…): linear terms force c_i=0 for i∉J; the order-2 cross term t_{i₁}t_k (i₁∈J∖i₀, k≠i₀,i₁) has coefficient 2c_{i₀}α_{i₁}α_k and no other source, so c_{i₀}=0; then the pure squares t_i² (i∈J∖i₀) force the remaining c_i=0. Hence no function vanishing on Z has a nonzero linear part.

Consequences for the panel (coordinates in F_p; the only 2-torsion with x∈F_p is T in I2):
- m=2: r=1 always (any flip yielding a relation forces a single 2-torsion coordinate), and |J|≥2 would force all three coordinates 2-torsion ⇒ **no singular S₃-zeros occur in any instance**. Over F̄_p, Sing V(S₃) ∩ A³ is exactly the six permutations of (x(T₁),x(T₂),x(T₃)). L9 is the discriminant identity: it gives ∂_XS₃=0 ⇔ f(x₁)f(x₂)=0, one partial, not singularity. Delete "L8/L9 underpin m=2".
- m ≥ 3: singular iff some proper sub-sum (R counted as a coordinate) lies in {O,T} with neither side consisting only of T's, or ≥ 2 coordinates equal x₀. In particular: trivial sub-relations singular; all **target** mixed zeros singular (rational side contains R ∉ E[2], twist side has no 2-torsion); **homogeneous** mixed-T zeros whose rational side is exactly {T} are smooth (Frobenius returns the global negative) — refine the draft's "mixed-T ⇒ singular"; single-x₀ zeros smooth.
- Add micro-instance T-check C1.0: on p=7, y²=x³−x (full rational 2-torsion), exhaustive ∇S₃ scan must find exactly the six all-2-torsion points; exhaustive ∇S₄ scan must agree with C-2′.

### F3 — ACCEPT

Replace the independent point lifts by a relation-preserving K-lift: lift P₁..P_m to E_ε with δx=0 (y_ε = y+ε(αx+β)/(2y); at T, x_ε = x₀−ε(αx₀+β)/f′(x₀)), set P̃_{m+1} := −Σ_{i≤m}P̃_i with the **complete** group law on E_ε over F_p[ε] (F_{p²}[ε] for mixed zeros), check it reduces to P_{m+1}, take δ_{m+1} = ε-part of x(P̃_{m+1}), then T-check S_ε(z+εδ)=0. This is theorem-backed: S vanishes identically on the universal K over Z[a,b,1/Δ] (Semaev + reducedness), so it vanishes on every F_p[ε]-point of K.

### F4 — ACCEPT

Delete the forward-difference assertion. C0 compares dual-number partials with (i) symbolic partials of S₃, S₄ (sparse engine), (ii) for S₅, the exact derivative of the degree-8 univariate restriction along each coordinate line obtained from 9 evaluations and interpolation.

### F5 — ACCEPT

Prose: existence equivalence for every split augmented F_p-algebra; "fibre = tangent space" only for F_p[ε]/ε². Lean L7 unchanged.

### F6 — ACCEPT; c = −1 confirmed

X = y²/u² = u + A + B/u, dX = (1−B/u²)du, Y = y(B−u²)/u² ⇒ φ*(dX/Y) = −du/y; the shift X′=X−2A/3 does not change dX. So ω′(dφ v) = −ω(v) everywhere, including at T (étale kernel). Implementation: use complete projective addition formulas (Renes–Costello–Batina 2016; char p>3) over F_p[ε], F_{p²}[ε]; they are polynomial identities on the universal curve and are valid over these local rings since some output coordinate reduces to a nonzero value. Never treat `None` as a theorem failure; never "repair" vertical cases with the affine chart. φ at T is handled by the pullback identity, not by 0/0.

## 2. Adjudication of review §§2–9

| Item | Decision | Note |
|---|---|---|
| §2.1 d=−1 explicit | accept | already implicit in "E^{−1}" and s²=−1; state it |
| §2.2 Rust twist model | action item | conversion (X,Y)=(dx,d²y) is correct |
| §2.3 I2 projections | accept | record sum = 2P̃, both (anti)fixed checks |
| §2.4 include R on rational side | accept | without R the L2 check is false; put T on the rational side too |
| §2.5 planted = O, sign conventions | accept | |
| §3 H_B1 per-variable | accept | deg_{e₁}=deg_{e₂}=2 at m=2; split hypotheses; add weighted degree |
| §3 e-space enumeration | accept | 1021³·targets infeasible; see B2 below |
| §4.1 no doubling in quotient | accept | use the idempotent (q+1) |
| §4.2–3 cost charging, witnesses | accept | |
| §4.4–5 H_A3′ | accept (narrow) | restrict to homogeneous relation production, see below |
| §5 target definitions, H_B3 | accept with changes | parity rule replaced (below); TOST |
| §6 rank cap, row convention, m=4 feasibility | accept | plus the |V_E| fix below |
| §7 C2/C4 | accept with one correction | `o(z)=0` only at singular zeros (below) |
| §8 RNG/replay | accept | context list below |
| §9 Rust gaps | action items | unverifiable here |

## 3. Additional defects (not in the review)

1. **C2 prediction.** `o(z)=α∂_aS+β∂_bS` is predicted zero only at **singular** zeros (there L8 makes `o(z)=0` necessary, and the K-lift shows a lift exists). At smooth zeros `o(z)` is generically nonzero (e.g. S₃: ∂_bS₃ = −4(X+x₁+x₂) ≠ 0 at generic zeros); only the lift T-check applies. The obstruction *class* in F_p/(∇S·F_p^{m+1}) vanishes everywhere, which is the correct invariant statement.
2. **B5 unknowns.** F_E contains ±P with log(−P) = −log(P); unknowns are ℓ_x for x ∈ V_E (canonical root) plus k; rank target |V_E|+1. As written, |F_E|+1 is unreachable.
3. **B3 coordinates.** S^{E′} uses (a′,b′), so V′ and x′(φ(R)) must be X′ = X − 2A/3 = x + 2x₀ + (3x₀²+a)/(x−x₀) − 2x₀ = x + (3x₀²+a)/(x−x₀); the draft's displayed V′ uses X.
4. **H_B2 expectation.** R2 is index calculus in E/⟨T⟩ realised on E′: F′=φ(F_E) ⊂ φ(E(F_p)) = the order-q subgroup of E′(F_p) and φ(R) lies there, so m-fold sums hit the target with density 1/q, versus 1/(2q) on E (parity constraint). Predicted: zeros/target ratio ≈ 2(|V′|/|V_E|)^m, cost/target ratio ≈ (|V′|/|V_E|)^m, unknowns |V′|+1 vs |V_E|+1, cost-to-full-rank ratio ρ_pred ≈ ½·(|V′|+1)/(|V_E|+1). The ≤0.9 gate would fire for a known constant-factor reason (R0 spends half its relations on the trivially solvable Z/2 component). Pre-register ρ_pred; H_B2 becomes "gain beyond ρ_pred".
5. **Control matching.** In I1 (n odd) every element is a double and "k mod 2" depends on the representative; drop it. In I2 planted sums ΣP_i may lie in ⟨G⟩+T; match the coset via qR = O (no logs needed) and draw controls as kG or kG+T accordingly. Define the log of any target as log of its projection (q+1)R.
6. **Yield heuristic.** Per target, zeros ≈ 2^m·C(|V_E|+m−1,m)/n (2^{m−1} sign classes, each hitting ±R with probability 2/n); the draft omits 2^m. Informational only.
7. **Non-degenerate mixed zeros** (informational structure to pre-register): in I1 they require ≥3 points on the twist side, so none at m=3 with target; first appear at m=4 as (R,P | P̃,P̃,P̃). In I2 mixed-T appears at m=3 as (R,P | P̃,P̃) with P+R=T, P̃+P̃′=T.

## 4. v1.1 amendments (replacement text by stage)

**§0 Two check classes.** Add: "S_{m+1}(z)=0 ⇔ `is_rel`(z) is Semaev's theorem (status `CITED`, computationally checked by A2.0). Disagreement is an implementation failure. Zeros are reported as `zero`, `degenerate` (repeated x or x∈V_T), `non-degenerate`; yields count non-degenerate zeros, correctness checks count all."

**§1 Targets/controls.** `random`: k uniform in [1,n−1] (I1) / [1,q−1] (I2) by rejection; I2 coset-stratified: R=kG or R=kG+T. `planted`: resample if Σ=O; store ordered witness and sorted x-tuple. `arbitrary`: frozen set of K_arb = K_random coordinate-first points from `common/targets/<I>/arbitrary-x` (x by rejection until χ(f(x))=1, sign bit from stream), stratified by coset in I2; CLI targets are case studies with no rate claim. Matched control for each planted target: same coset (I2), same degeneracy stratum (x_R∈V or f(x_R)=0). Target log for I2 defined via (q+1)R.

**A1.** Add contexts `A/fp2sample/<I>`; I2: T-checks π(P̃+πP̃)=P̃+πP̃, π(P̃−πP̃)=−(P̃−πP̃), sum = 2P̃; no halving scalar.

**A2.** Rational side := {R} ∪ {ε_iP_i : χ(f(x_i))∈{0,1}}, twist side := NR lifts. T-check (L2): both sub-sums ∈ E(F_p)[2]. Add A2.0 micro-instance exhaustive check (§1 above). π-action check unchanged; prediction for C1: target mixed zeros singular; homogeneous mixed-T with rational side {T} smooth.

**A3 / H_A3′.** Narrow to homogeneous relation production: shared run S_{m+1} over V^{m+1}; baselines S_{m+1} over V_E^{m+1} and V_{E^d}^{m+1}; SUPPORT iff (non-degenerate pure-E + pure-E^d zeros)/cost_shared ≥ 1.1·(sum of baseline zeros)/(sum of baseline costs) on ≥3/4 instances. Expectation KILL (partition identity; shared cost ≈ 2^{m−1}× summed baselines). "Ratio exactly 2 by partition" stated for homogeneous systems only. Mixed zeros contribute no relation not already present in lower-weight pure runs (L2).

**B1.** Unchanged except yields = non-degenerate zeros; planted recovery 64/64 remains a T-check.

**B2.** Symbolic rewrite as before. T-check: #zeros of Σ̃ on e(V_E-multisets) = #zeros of B1 (all, and non-degenerate). Non-split classification: sampled 10⁶ e-tuples from `B/esample/<I>`, informational, no exhaustive F_p^m. H_B1_total (SUPPORT expected), H_B1_variable (no expectation; false at m=2), weighted degree wt(e_i)=i reported. Degrees from symbolic coefficients; line restriction only as a cross-check.

**B3.** Coordinates X′ as in §3.3. Candidates resolved by group law; in the order-q quotient every candidate is a relation (Σ(q+1)P_i = (q+1)R). Charge isogeny setup, image-base construction/collisions, target conversion, resolution. Control arm R0⁺: R0 on E with both targets x_R and x_{R+T} (expected efficiency = R0). H_B2: pre-register ρ_pred = ½(|V′|+1)/(|V_E|+1); SUPPORT iff measured ratio ≤ 0.9·ρ_pred; the raw ratio vs 0.9 is reported as "subgroup-confinement gain (known, constant factor)".

**B4.** Table stores one witness per x. H_B3: on I*m, decomposition rate of `arbitrary-x` vs `random` (both K=1024, coset-stratified in I2); equivalence test (TOST, absolute margin 0.05, α=0.05 each side); I*s informational; CLI targets case studies.

**B5.** Unknowns (ℓ_x)_{x∈V_E}, k; row Σ_i c_iℓ_{x_i} − b_jk = a_j (mod n). Status at relation cap 3(|V_E|+1) without full rank: `INCONCLUSIVE`, not HALT. Cold cost includes everything; report M, S, I, A separately plus a defined combined metric (e.g. M+S+20·I).

**m=4 feasibility.** Precompute per instance the C(|V|+1,2) binary quadratics S₃(x_i,x_j;X), per target the C(|V|+1,2) quartics S₄(x_k,x_l,x_R;X); per 4-tuple run a Euclidean common-root test on the (2,4) pair (≈25 mults; degree-drop cases handled projectively), full S₅/jets only at zeros. Stretch targets: 64 planted + 64 controls + 128 random per instance. Overflow → `TIMEOUT`.

**C0.** As in F4.

**C1.** Criterion C-2′ (r ≥ 2 or |J| ≥ 2). H_C2′: 100% agreement. Add C1.0 micro-instance check. Report by class including `trivial`, `mixed-T target`, `mixed-T homogeneous`, `multi-x₀`.

**C2.** Smooth z: lift δ=−o(z)/∂_iS(z), T-check S_ε(z+εδ)=0 (L8). Singular z: prediction `o(z)=0` (theorem-backed via the K-lift). All z: K-lift as in F3, T-check S_ε=0 and agreement of the two lifts modulo ker ∇S. Any failure after symbolic recheck ⇒ implementation failure (the smoothness argument is a theorem given Semaev and good reduction).

**C3.** Complete projective law over F_p[ε]; vertical/infinity cases included; T-check ΣP̃_i=O_ε ⇔ Σω(v_i)=0 on all sampled relations (degenerate ones included). I2: Σφ(P̃_i)=O_ε ⇔ ΣP_i∈{O,T} ∧ Σω(v_i)=0; ω′(dφ v) = −ω(v) with c=−1 fixed in advance.

**C4.** Canonical representatives z̃∈[0,p)^{m+1}, a,b lifted trivially; 8 stream coordinate lifts δ from `C/lift/<I>/delta`; smooth z: Hensel; singular z: all 8 values of S(z̃+pδ) mod p² equal (lift-independence T-check) and zero (prediction, theorem-backed as in C2).

**§0/§8 contexts added:** `A/fp2sample/<I>`, `B/isohom/<I>/pairs`, `B/esample/<I>`, `B/randomize/<I>/k`, `B/ic/<I>/ab`, `C/dual/<I>/samples`, `C/zp2/<I>/samples`, `common/targets/<I>/arbitrary-x`, `common/controls/<I>`. Sampling algorithms (byte order, width, rejection, resampling, orderings) frozen in an appendix; rejected draws counted as consumed; all serialised containers deterministically ordered.

## 5. Lean obligations v1.1

- L1, L2, L4, L5, L6, L7 (statement unchanged; prose fixed), L8: as before, required.
- L3: optionally extend to the projective statement (roots in P¹ with x(O)=∞).
- L9: relabelled "discriminant identity ⇒ ∂_XS₃=0 ⇔ f(x₁)f(x₂)=0"; no longer cited for singularity.
- New L10 (CITED): Semaev Thm 1 and binary-form resultant vanishing ⇔ common root in P¹; computational evidence A2.0.
- New L11 (optional, NOT-ATTEMPTED): Sing V(S₃)∩A³ = all-2-torsion points; computational evidence C1.0.
- New L12 (CITED): Σ of first-order lifts is O_ε ⇔ Σω(v_i)=0 (invariance of ω); φ*ω′=−ω.
- New status `CITED` permitted for literature theorems with a pre-registered computational check; panels relying only on `CITED`+checked obligations are not downgraded to `UNVERIFIED`.

## 6. Freeze checklist v1.1

- [ ] F1 rejected: no artifact class; A2.0 micro-instance exhaustive equivalence check added.
- [ ] C-2′ (r ≥ 2 or |J| ≥ 2) replaces C-2; draft consequence and review refinement removed; C1.0 added.
- [ ] C2 uses the relation-preserving K-lift; `o(z)=0` predicted only at singular zeros.
- [ ] C0 finite differences removed; exact interpolation derivative for S₅.
- [ ] L7 prose restricted; L9 relabelled; L10–L12 added.
- [ ] Complete projective formulas over F_p[ε], F_{p²}[ε]; c=−1 pre-registered.
- [ ] d=−1 explicit; twist-model conversions explicit; R and T on the rational side in A2.
- [ ] B3 uses X′; quotient logs via (q+1); R0⁺ control arm; H_B2 gated on ρ_pred.
- [ ] B5 unknowns |V_E|+1; INCONCLUSIVE at rank cap; cost metrics separated.
- [ ] H_B1 split; e-space enumeration replaced by multiset identity + sampled diagnostic.
- [ ] H_A3′ narrowed to homogeneous production with summed baselines.
- [ ] Controls by coset (I2) and degeneracy stratum; no k-parity; `arbitrary-x` set and TOST for H_B3.
- [ ] m=4 pipeline precomputes coefficient tables; stretch target counts reduced.
- [ ] All new contexts and sampling rules frozen; replay fields extended.
