# math_leads index v2 — new kept leads (2026-12-07 06:04 UTC)

The 58 new keeps from the wave-4 (End(E) = O_K seeded), Bruin (descent/
Prym/bitangent) and SAT-SMT-Koblitz delphi rounds, ranked by judge score,
each with its development row: exact experiment, measurable gates, kill
threshold and proof requirements. Proposals only [pcc:unverified].

Total index state: 269 collected leads, 263 judged, 117 keeps under the rule
(v1: 59; v1 minus 10 experiment kills plus these 58), 10 killed by batches 1-2.

---

## Kani gluing: E × E_a → Jac(C) genus-2 group representation

*id:* `w4-isogeny-volcano-3` · *angle:* `w4-isogeny-volcano` · *from:* mythos-5-1 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) Choose a of norm d and the companion isogeny so that an (N₁,N₂) isogeny diamond with N₁+N₂ = N exists; Kani's theorem produces an F_p-rational genus-2 curve C with Jac(C) (N,N)-isogenous to E × E_a. E(F_p) embeds as an order-n subgroup; a reduced divisor is P₁+P₂ with P_i ∈ C, so the m=2 decomposition is a quadratic (Mumford u-polynomial), not a Semaev resultant. Replaces: the group representation.

(b) Exponent-level price: random classes of Jac(C)(F_p) (size ≈ p²) decompose over {x < B} with probability (B/p)², giving p²/B per relation and p^{4/3} total — above Ω(p^{2/3}) and above ρ. It is alive only if the order-n subgroup E ↪ Jac(C) is *not* equidistributed over Mumford coordinates, i.e. if the decomposition rate on the subgroup exceeds (B/p)² by a factor ≥ p^{1/2}.

(c) Sage, one day: construct one gluing with small N (e.g. N = 3 + 2·something realizable via the four rational 3-isogenies), verify Jac(C) ~ E × E_a by point counts, map 10⁵ points (R,0) into Jac(C), measure the fraction whose Mumford u has both roots in F_p with x < 2²⁰. Gate: measured rate ≥ 10·(B/p)² at B = 2²⁰ (expected 2.4e-7 baseline).

(d) Kill if the subgroup decomposition rate is within 2× of (B/p)²; that confirms the p^{4/3} price and closes gluing permanently.

**Experiment.** Sage: pick a of norm N₂ with N₁+N₂=N small (N=4: a 1-isogeny and a 3-isogeny pair, or N=7), build the Kani (N,N)-gluing, verify #Jac(C)(F_p)=n·#E_a(F_p) by point counting, embed 10^7 points (R,0) via the gluing map, count Mumford u with both roots in F_p and < 2^24.

**Measurable gates.**
- point count matches n·#E_a exactly
- at B=2^24, baseline (B/p)²≈6.2e-5 gives ≈620 expected hits per 10^7; survive only if hits ≥ 6200 (≥10× baseline)
- excess persists at B=2^22 with ≥10× over expected ≈39 hits, i.e. ≥390

**Kill.** hit count within 2× of 10^7·(B/p)² at both B=2^24 and 2^22 (≤1240 and ≤78 respectively): confirms p^{4/3} per-relation price, above Ω(p^{2/3}) and ρ; gluing closed.

**What a proof will require.** Theorem: image of E in Jac(C) is a genus-1 curve Γ; #{D∈Γ(F_p): u_D splits with roots<B} = n·(B/p)²+O(deg·p^{1/2}·(log p)²). Obligations: (i) Γ is a curve, not a surface component (Kani); (ii) box-counting on Γ via the u-map and Bombieri character sums. Hardest: uniform degree bound of the u-coordinate map on Γ.

**Proof status.** provable-with-effort

---

## Serre–Tate offset as a low-degree algebraic prefilter (crazy, replaces: membership probe)

*id:* `w4-baker-elliptic-logs-4` · *angle:* `w4-baker-elliptic-logs` · *from:* mythos-5-2 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) Write x(P̃_tor) = x(P) + p·g(P) on the naive lift, g: E(F_p) → F_p the second digit of the torsion lift (computed in 100 µs by lead 2). Formally g = −ψ_N(x)/(p·ψ_N'(x)) mod p for ψ_N over Z of degree ≈N²/2 ≈ 2^62, so g is an algebraic function of astronomical degree a priori; the question is whether the CM structure (Ẽ is a Serre–Tate deformation of the naive lift by q_0, lead 3) collapses g to a low-degree rational function of x, or to an O_K-equivariant function, in which case a decomposition x(R) = x(ΣP_i) could be prefiltered mod p² with the exact relation S_{m+1}(x̃₁,…,x̃_m, x̃_R) ≡ 0 mod p² (exact on torsion lifts, lead 2).

(b) If g has degree d in x: prefilter cost per candidate ≈ d multiplications ≈ d ns; a mod-p² check on candidate m-sums rejects a fraction 1−1/p of false mod-p roots of S_{m+1} with no extra probe. Yield exponent unchanged; constant factor on the membership stage only if d < 10³.

(c) Experiment (hours): compute g on 1536 base points plus 4096 random points; (i) interpolate degree-d polynomials/rational functions of degree ≤ 1500 in x on the base, test on held-out points; (ii) test O_K-equivariance g([𝔩]P) vs g(P) using the lifted isogeny of lead 3; (iii) Weil-type test: Σ_P ψ(g(P)) for additive characters ψ, which for a degree-d algebraic function is O(d√p). Gate: held-out prediction error rate < 10^{−3} for some d < 1500, or character sums exceeding 4√p·1500 for a majority of ψ.

(d) Kill: held-out error ≈ 1−1/p for all d (expected: g is a generic function), and character sums at √(#points) scale. Prior: ≥90% kill.

## Why only four

The angle's analytic content provably collapses in both directions: complex elliptic logarithms of torsion lifts encode the discrete logarithm exactly, with the address torsor equal to the full ray-class fibre (lead 1), and p-adic elliptic logarithms vanish identically on the canonical torsion lifts that exist on every lift (lead 2). Transcendence measures (Baker, David, Bertrand–Massey, Anderson) apply only to non-torsion points of lifts over number fields, which is the xedni territory already closed, and any such form either vanishes with the relation or is a lattice vector 2^{−16}·|ω| away — no "approximation with controlled error" regime exists at any B. Leads 3–4 are the only non-circular residue: a cheap canonical lift that upgrades every Z/p^k representation to its CM-equivariant form, and one falsifiable structure test on the single canonical p-adic digit the lifts leave behind. I decline to pad with sigma-function, quasi-period or elliptic-unit variants, which all pass through the same address torsor and die with lead 1.

**Experiment.** Compute g(P) = (x̃(P̃)−x_int)/p mod p on the naive lift for 1536 base and 4096 random points (100 µs each). Subtract the Fermat quotient q(x) = (x_int^p−x_int)/p mod p, which Hensel on ψ_n shows enters g with coefficient exactly 1. Fit g−q by rational functions of degree d ≤ 700 on the base; score exact prediction on held-out points.

**Measurable gates.**
- held-out exact-prediction rate of g−q ≥ 10^{-3} for some rational degree d ≤ 700 (random baseline 1/p ≈ 5·10^{-10})
- control: a set of 1000 genuine mod-p roots of S_{m+1} (random signed sums Σ±P_i=±R of base points) must show mod-p² rejection rate ≥ 1%; otherwise the prefilter filters nothing
- O_K-equivariance: g_{E'}(φ(P)) − g_E(P) minus the Serre–Tate offset term takes ≤ 10 distinct values on 1536 points
- character-sum test dropped: 2^31 evaluations at 100 µs is 60 h, and a subsample of M points cannot separate O(d√p) from √M

**Kill.** Desk-level: on genuine point coordinates every mod-p root of S_{m+1} is a true signed decomposition, and torsion lifting is a homomorphism, so S_{m+1}(x̃)≡0 mod p² is implied by the mod-p root; measured rejection rate 0 on the 1000-root control kills the prefilter regardless of g. Secondary: held-out rate < 10^{-3} for all d ≤ 700 (expected, ≥90%).

**What a proof will require.** Positive claim needs: g−q is a rational function of degree ≤ d on E(F_p). Tools: Hensel gives g = q + A(x), A = −(ψ_n(ω(x))/p)/ψ_n'(x) with ω Teichmüller; Buium's order-1 δ-character on the canonical lift plus the Serre–Tate offset q_0 express A as a p-adic series in x, not a polynomial; a degree bound ≪ p is the hard, implausible obligation. Negative (redundancy, Fermat-quotient term) is provable now.

**Proof status.** heuristic-plus-experiment-only

---

## Ribet level-raising at p: E(F_p) ≅ Z/n as the p-new congruence

*id:* `w4-eisenstein-congruences-3` · *angle:* `w4-eisenstein-congruences` · *from:* mythos-5-2 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) New structural reading: n = p+1−t means a_p ≡ +(1+p) (mod n), which is exactly Ribet's level-raising condition at the prime p for the irreducible ρ̄_{E,n}. Hence there exists a newform g of level Np, p-new with U_p g = +g, g ≡ f_E (mod n); by Jacquet–Langlands its avatar is a mod-n eigenvector v_f of the Brandt module of the definite algebra B_{p,∞} with Γ₀(N)-structure, i.e. a Z/n-valued function on supersingular points (E_ss, C_N)/F_{p²}. Equivalently, the Z/n of E(F_p) is dual to a Z/n-eigenline in the character group X/(T_p²−(1+p)²)X of the torus of J₀(Np) at p. Replaces: the group representation (E(F_p) ↔ a supersingular Hecke eigenline at p itself, not at an auxiliary q as in the Deuring-shadow lead).
(b) Exponent-level: the Brandt module has dimension (p−1)/12·ψ(N) ≈ 1.8·10⁸·4.1·10⁵ ≈ 7·10¹³; even the Γ₀(1)-part alone is 1.8·10⁸ = Θ(p), already above the Ω(p^{2/3}) floor. No sub-p object appears unless v_f has a closed form.
(c) Small analogue (D=−43, p=4703, with its rank-0 model of conductor N_s): `BrandtModule(4703, N_s)` in Sage (dim ≈ 392·ψ(N_s), N_s ≤ 50 feasible in hours); compute v_f mod n_s with eigenvalues a_ℓ(E_s), ℓ ≤ 20. Measure: (i) multiplicity of the eigenline (gate: exactly 1, confirming the theorem's "one new form"); (ii) whether v_f's entries are determined by the component-group data (E_ss ↦ Φ_p-class) — gate: v_f ∈ span of ≤ 3 structured vectors (Eisenstein vector, Frobenius-trace vector, ℓ-neighbour-count vector) mod n_s.
(d) Kill: (ii) fails (v_f has no structured expression), or v_f is structured but every structured vector has Θ(p) support. Either way the price stays Θ(p); the lead survives only as the clean statement "E(F_p) ≅ Z/n ⟺ level raising at p", which is a theorem, not an algorithm.

**Experiment.** Sage: E_s with CM by D=-43, p=4703, conductor N_s<=50; BrandtModule(4703,N_s); compute mod-n_s kernel of (T_l - a_l(E_s)) for l<=20 (l coprime to 4703 N_s); record dimension; least-squares mod n_s against Eisenstein, Frobenius-trace, and l-neighbour-count vectors; record support sizes and wall-clock.

**Measurable gates.**
- eigenline multiplicity exactly 1 mod n_s (dimension of common kernel = 1)
- v_f lies in span of <=3 structured vectors mod n_s (residual 0)
- some spanning vector has support <= p^(2/3) ~ 282 of 392*psi(N_s) rows
- Brandt computation < 4 h; eigen-solve < 10 min

**Kill.** common kernel dimension != 1, or residual nonzero for every structured triple, or all spanning vectors have support >= 0.5*dim (Theta(p)); any of these closes the lead at Theta(p) cost.

**What a proof will require.** Theorem: for E/Q with rho_bar_{E,n} irreducible, E(F_p) cyclic of order n iff a p-new newform g of level Np with U_p g = g and g = f_E mod n exists. Obligations: level-raising condition (Ribet 1990, needs n odd, n not dividing Np, irreducibility); JL transfer to Brandt module; U_p sign from a_p = 1+p. Hardest: exact multiplicity one mod n.

**Proof status.** provable-now

---

## Heegner-reduction exact relations (trace + Euler-system rows)

*id:* `w4-eisenstein-congruences-4` · *angle:* `w4-eisenstein-congruences` · *from:* mythos-5-2 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) p = ππ̄ with π ∈ O_K principal, so p splits completely in H = K(j(E)); Heegner points y_σ ∈ E(H), σ ∈ Cl(O_K) (11596 of them, if N satisfies the Heegner hypothesis for K), reduce at the prime P ↔ j(E) mod p to points ȳ_σ ∈ E(F_p) on the curves E_𝔞 of the Cl(O_K)-orbit. Rank 0 and trivial torsion give Tr_{H/K} y = 0, hence Σ_σ ȳ_σ = O exactly in E(F_p); Kolyvagin norm relations Tr_{H_ℓ/H} y_ℓ = a_ℓ·y give further exact rows. Replaces: the relation walk (relations come from global arithmetic, no probing).
(b) Rows: 1 (trace) + #{χ : L'(E/K,χ,1)=0} (Gross–Zagier–Zhang), unknowns 11596; each conductor-ℓ Euler-system row adds ℓ+1 unknowns per 1 row. Relation/unknown ratio ≤ 1/(ℓ+1): never closes. Evaluation of φ mod p at the F_p-moduli point (E_𝔞, C_N): no algebraic model of X₀(188784) (genus ≈ 34561); archimedean route needs each y_σ as an element of a degree-23192 field with height ≈ 10³–10⁴ digits: ≈ 10¹²–10¹³ multiplications, multi-day, for one row.
(c) First test the Heegner hypothesis: compute (D_K mod 8), (D_K/3), (D_K/19), (D_K/23); gate: all primes of N split or appropriately ramified in K. Then on a small analogue with h(O_K) ∈ [3,10] and conductor ≤ 100: Sage `heegner_points`, compute y_σ ∈ E(H), reduce mod P, verify Σ ȳ_σ = O and one norm relation in E(F_p); measure precision (digits) needed vs h·|D|^{1/2}.
(d) Kill: Heegner hypothesis fails for N=188784 (likely, since 19, 23 must split in K), or the extrapolated precision at h=11596 exceeds 10⁴ digits, or — independently — the counting bound in (b): rows/unknowns ≤ 1/(ℓ+1). This lead dies by accounting even if φ were free.

## Why only four

The remaining "mechanisms" collapse into these: Mazur's Eisenstein theory and congruence primes are closed by lead 1's unconditional divisibility bounds (24·∏(q²−1) < n, gcd(n,(p−1)(p+1))=1); mod-n q-expansion congruences with any non-f form are either CM (lead 2) or level-raised (lead 3, the only one guaranteed to exist, and it exists exactly at level Np, i.e. at cost Θ(p)); local analysis gives only that E[n] splits as Z/n ⊕ μ_n over Q_p — a restatement of E(F_p) ≅ Z/n. The honest conclusion of this angle is structural: at a 31-bit prime n that is neither Eisenstein nor a congruence prime, the mod-n Hecke algebra localized at f_E is Z/n, and the only mod-n modular shadow of E(F_p) lives at the prime p itself, above the p^{2/3} floor.

**Experiment.** Compute D_K; Kronecker symbols (D_K/2),(D_K/3),(D_K/19),(D_K/23) and ord_q(N) for q|188784; decide Heegner hypothesis for N=188784. Then a CM analogue: h(O_K) in [3,10], conductor <=100, rank 0: Sage heegner_points, compute y_sigma in E(H), reduce at P over p, check Sum y_sigma = O and one conductor-l norm relation; log digits needed.

**Measurable gates.**
- every q | 188784 splits in K or ramifies with ord_q(N)=1
- Sum of reduced Heegner points = O in E(F_p) on analogue, 1/1 norm relation holds
- precision digits <= 2*h*|D_K|^(1/2) at h<=10, extrapolating to < 10^4 digits at h=11596
- rows/unknowns ratio after one Euler-system layer > 1/(l+1) (any closure)

**Kill.** Heegner hypothesis fails for 188784 (one nonsplit q with ord_q(N)>=2, or 19/23 inert), or extrapolated precision > 10^4 digits, or rows/unknowns <= 1/(l+1) after all affordable layers; any one kills.

**What a proof will require.** Statement: under Heegner hypothesis, reductions of Heegner points at P|p satisfy Tr_{H/K} y = 0 and Tr_{H_l/H} y_l = a_l y in E(F_p). Obligations: Gross-Zagier (rank 0 forces trace torsion, torsion trivial); Kolyvagin norm relations; good reduction of X_0(N) at p. Hardest: the counting bound rows <= 1+#{chi: L'(E,chi,1)=0}, needing Zhang/nonvanishing results.

**Proof status.** provable-with-effort

---

## Regulator at the canonical-lift torsion: D_E as a DLP oracle (cost theorem)

*id:* `w4-motivic-chow-5` · *angle:* `w4-motivic-chow` · *from:* mythos-5-2 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) E(F_p) ≅ Ẽ[π−1] on the canonical lift over H (degree 11596). Bloch's theorem: for torsion points the elliptic dilogarithm D_E(xG̃) is an explicit Eisenstein–Kronecker series in x, so P ↦ D_E(P̃) ∈ R is a numerical DLP oracle. Hence computing the regulator pairing at a lifted point costs at least identifying P̃ among the n torsion points of Ẽ over H(Ẽ[π−1]), i.e. ≥ n·[H:Q] polynomial-root operations. Replaces: the descent (as an oracle).

(b) Rows: construct (π−1)-division polynomial over H: degree (n−1)/2 ≈ 2^30 with coefficients in a degree-11596 field (≥ 10¹⁴ words, infeasible); root isolation ≥ n·11596 ≈ 2.5·10¹³ ops; evaluation of D_E at a known complex point ≈ 10⁴ ns (irrelevant). Versus rho: √n ≈ 4.6·10⁴ point ops ≈ 14 ms.

(c) Experiment on the D = −43, p = 4703 model (h = 1, Ẽ/Q): compute D_E at the (π−1)-torsion via complex lattice, verify the Fourier formula gives x from D_E(xG̃) to 10⁻¹² precision; then time the reduction-identification step (root finding of the (π−1)-division polynomial over Q(Ẽ[π−1])) for #E ∈ {50,…,4703}. Measurement: runtime exponent in #E. Gate: exponent < 0.5.

(d) Kill: exponent ≥ 0.5 (identification costs at least rho), which Galois theory predicts (the torsion field has degree n−1).

**Experiment.** Exponent-level cost theorem (the lead is a lower bound, not a speedup). On the h = 1 model D = -43, E: y^2 = x^3 - 3*a*x + 2*b with j = -960^3, p = 4703 (split, pi = (1 + sqrt(-43)... chosen so #E(F_p) is prime): (1) in PARI/GP at 200 digits, compute the period lattice L of E/Q, the (pi-1)-torsion points z = (u + v*tau)/(pi-1)-type coset representatives via the CM action of O_K on L, evaluate D_E(z) = Im(sum_{k} Bloch-Wigner Eisenstein-Kronecker series) by the Zagier q-series to 1e-14, and verify that the map x -> D_E(x*G~) is injective on Z/#E and inverts to x by table lookup to 1e-12; (2) for a sequence of primes p' in [50, 4703] with #E(F_{p'}) = n' prime, construct the (pi-1)-division polynomial psi over Q(sqrt(-43)) (degree (n'-1)/2), and time polroots/nfroots of psi over the torsion field Q(sqrt(-43))(E[pi-1]) built by nfinit or, when degree > 60, over the complex embedding with factorization into Galois orbits. Log: n', degree of torsion field (expected n'-1 over K), wall ms for root isolation, wall ms for D_E evaluation. Fit log(ms) vs log(n') by least squares over >= 8 values of n'. Budget: the degree-(n'-1) number field for n' ~ 4703 is already days in PARI; cap the exact-field run at n' <= 400 and use complex-root isolation beyond; total under one day.

**Measurable gates.**
- fitted runtime exponent of the identification step in n' is < 0.5 with 95% confidence interval excluding 0.5
- D_E(x*G~) recovers x to 1e-12 for every x in Z/#E (so the oracle statement (a) is literally true)
- extrapolated identification cost at n = 2147487637 is < 170 ms, i.e. < 46340 point operations

**Kill.** fitted exponent >= 0.5 (expected: >= 1, since the root-isolation step touches all n'-1 conjugates), or the extrapolated cost at n exceeds 170 ms; the division polynomial for the real curve has 2^30 coefficients in a degree-11596 field (>= 1e14 words), so the kill is already implied by the row count in (b).

**What a proof will require.** Statement: Let E~/H be the canonical lift of E/F_p, pi the Frobenius element of O_K, and Phi: E(F_p) -> E~[pi-1] the reduction inverse. Any algorithm that, given P in E(F_p), outputs an approximation of D_E(Phi(P)) to precision 1/n (enough to read off log_G P) must perform at least n*[H:Q] = n*11596 field operations in the generic model, and the torsion field H(E~[pi-1]) has degree exactly (n-1)/2 or n-1 over H. Obligations: (i) Bloch's theorem that D_E on torsion is the Eisenstein-Kronecker series and injective on a generator orbit (known, Bloch/Zagier); (ii) Galois theory: Gal(H(E~[pi-1])/H) = (O_K/(pi-1))^*/(units) = F_n^*/{+-1}, via CM theory (Shimura reciprocity) - provable now; (iii) the hard obligation: a lower bound stating that recovering Phi(P) requires distinguishing P among the n-1 conjugates, which in a generic-group model reduces to the Shoup bound sqrt(n), and in a concrete model requires an argument that reduction mod the prime above p is the only link between E(F_p) and the torsion field, so the identification is at least the cost of one root of a degree-(n-1) polynomial. Tools: Shoup's generic lower bound; Deuring lifting; degree bounds on division polynomials. Hardest: turning 'identification' into a formal cost lower bound outside the generic model; this is why the lead is a cost theorem, not an algorithm.

**Proof status.** provable-with-effort

---

## Frobenius-order descent on E[𝔫²] (the first additive layer of the 𝔫-tower)

*id:* `w4-iwasawa-towers-1` · *angle:* `w4-iwasawa-towers` · *from:* mythos-5-1 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) Gal(K(𝔫²)/K(𝔫)) ≅ (1+𝔫)/(1+𝔫²) ≅ Z/n additively, and π = 1+ν acts on Ẽ[𝔫²] ≅ O_K/𝔫² as that generator: π^k ≡ 1+kν mod 𝔫². Hence for R ∈ E[𝔫²] with (π−1)R = P: π^k(R) − R = [k]P. The DLP Q = [a]P becomes a Frobenius-order problem: find a with R^{(p^a)} = R + Q. Replaces the descent.

(b) R is defined over F_{p^n} (order of 1+ν mod 𝔫² is n). Rows: field element 31n bits ≈ 8.3 GB; one multiplication ≥ n log n ≈ 6.7·10¹⁰ word-ops ≈ 30 s; one Frobenius ≈ 31 squarings ≈ 15 min; the a-th power via Frobenius-of-degree-a needs the subfield tower, still ≥ 1 field op. Exponent-level: any single operation exceeds the 170 ms baseline by ≥ 10².

(c) Small analogue D = −43, p = 4703, n' = #E(F_p) (prime, ≤ 60): build F_{p^{n'}}, find R ∈ E[𝔫'²] by solving (π−1)R = P, verify R^{(p^k)} − R = [k]P for all k, time one Frobenius. Gate: identity exact and cost per Frobenius ≤ 35 ns·√n after extrapolation.

(d) Kill: no F_{p^n} representation with element size o(n) and Frobenius cost o(√n); the identity holding changes nothing. Expected dead on (b).

**Experiment.** Exponent-level claim (replaces the descent by Frobenius-order search), expected dead on operand size. Small analogue D = -43, choose p' in [50, 4703] with #E(F_{p'}) = n' prime and n' <= 60: build F_{p'^{n'}} via an irreducible polynomial (PARI ffgen or NTL), find R in E[𝔫'^2] by solving (pi - 1)R = P over the extension (factor the kernel polynomial of pi - 1 composed with the known x-coordinate of P, degree n', over F_{p'^{n'}}), and verify R^{(p'^k)} - R = [k]P for all k in [0, n'). Time: one Frobenius of an element of F_{p'^{n'}} (log_2 p' squarings), one field multiplication, and element size in words; repeat for n' in {7, 11, 13, 23, 29, 41, 53} to fit cost vs n'. Extrapolate to n = 2147487637 with the standard M(n log p) ~ n log n word-ops model. Budget: largest field has 53*13 bits per element; whole run under one hour; honest scaling check at F_{p^{n}} for the real curve is impossible (8.3 GB per element).

**Measurable gates.**
- identity R^{(p'^k)} - R = [k]P holds exactly for all k and all tested n' (zero failures)
- extrapolated cost of one Frobenius in F_{p^n} at n = 2147487637 is <= 35 ns * sqrt(n) = 1.62 ms, i.e. a representation with element size o(n) bits and Frobenius cost o(sqrt(n)) is exhibited
- the search for a (Frobenius of degree a) costs in total <= 170 ms, e.g. via a baby-step giant-step on Frobenius powers with <= 46340 Frobenius applications

**Kill.** no representation of E[𝔫^2] (equivalently of the degree-n extension F_p(R)/F_p) with element size o(n) bits and Frobenius cost o(sqrt(n)); concretely, measured Frobenius cost in the analogue scaling as >= n'^{0.9} word-ops, extrapolating to >= 15 min per Frobenius at n (10^5 x baseline). The identity holding is not a pass.

**What a proof will require.** Statement A (provable now): with pi = 1 + nu in O_K, nu in 𝔫 \ 𝔫^2, for R in E~[𝔫^2] with (pi - 1)R = P one has pi^k R - R = [k]P, because pi^k = 1 + k*nu mod 𝔫^2 and nu*R = P; and [F_p(R):F_p] = n exactly, since the order of pi in (O_K/𝔫^2)^* acting on E[𝔫^2]/E[𝔫] is n. Tools: structure of (1+𝔫)/(1+𝔫^2) = O_K/𝔫 = F_n, CM action on torsion. Statement B (the cost obligation): in any representation of the group E[𝔫^2] in which Frobenius pi is computable in time T and addition of a fixed P in E[𝔫] in time T', the DLP in E[𝔫] = E(F_p) is solvable in O(sqrt(n)*(T + T')) by baby-step giant-step on k; conversely, a representation with T + T' = o(sqrt(n)) would beat the generic lower bound, so in the generic-group model for E[𝔫^2] (which contains E(F_p) as a subgroup) T + T' >= sqrt(n)/polylog. Obligations: (i) embed Shoup's model into the extended group; (ii) show that the 'index representation' k -> R + kP (which makes Frobenius a unit increment) makes addition of Q = [a]P exactly the DLP - trivial; (iii) rule out algebraic representations: F_p(R) has degree n, so any F_p-algebraic coordinate system for R has >= n coefficients (dimension count). Hardest: (i), formalizing that no non-generic representation of F_{p^n} with o(n) storage supports a faithful group law on E[𝔫^2]; this is a cost-model statement, not a theorem of number theory.

**Proof status.** provable-now

---

## Coleman/Coates–Wiles logarithmic derivative on reduced elliptic units

*id:* `w4-iwasawa-towers-2` · *angle:* `w4-iwasawa-towers` · *from:* mythos-5-1 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) Robert's invariant Θ_𝔞(z) is a rational function of degree 12(N𝔞−1) on Ẽ whose values at 𝔫-torsion are units u with Col(u^{σ})(T) = Col(u)([ψ(σ)]T); δ_1 := (λ′(T)^{-1}d/dT) log Col(u)|_{T=0} satisfies δ_1(u^{σ_a}) = a·δ_1(u). So a = δ_1(Θ_𝔞(Q))/δ_1(Θ_𝔞(P)) in Z_n. Replaces the relation walk by one evaluation.

(b) Rows: K(𝔫)_𝔫/Q_n is the Lubin–Tate extension of degree n−1; a unit is n−1 Z_n-coordinates ≈ 16 GB at precision n²; Coleman's construction needs the full norm-coherent sequence (n^m-level values). Circularity: given only the number Θ_𝔞(Q), Col(u^{σ_a}) is obtainable only as Col(u)∘[a], i.e. after a is known.

(c) D = −43 (h = 1, H = K): compute Θ_𝔞 at 𝔫-torsion of the CM curve over K, embed in K_𝔫, compute δ_1 numerically to 𝔫-adic precision 2, verify a-scaling for all a. Measurement: cost of δ_1 from the single number Θ_𝔞(Q) without the tower. Gate: that cost < √n field ops.

(d) Kill: δ_1 requires ≥ n−1 coordinates or the tower (both expected); scaling identity is not a pass.

**Experiment.** Exponent-level claim (replaces the relation walk by one evaluation), expected dead on circularity. D = -43, h = 1, K = H = Q(sqrt(-43)), choose a split prime p' with #E(F_{p'}) = n' prime in [50, 200], 𝔫 = (pi - 1). In PARI/GP: (1) compute Robert's Theta_𝔞 (𝔞 of norm 2 or 3, degree 12(N𝔞 - 1)) as a rational function on E via the Siegel function / Klein forms, evaluate at the 𝔫-torsion points over K(E[𝔫]) (degree n' - 1 over K, built by nfinit of the division field for n' <= 60, or numerically via complex uniformization at 300 digits for larger n'); (2) embed in the completion K_𝔫 = Q_{n'} (𝔫 is of degree 1 over Q), compute the Lubin-Tate formal group of E at 𝔫, the Coleman power series Col(u) to 𝔫-adic precision 2 by solving the norm-coherence for levels 𝔫 and 𝔫^2 (needs the 𝔫^2-torsion field of degree n'(n'-1)), and delta_1(u) = lambda'(0)^{-1} d/dT log Col(u)|_{T=0} mod n'^2; (3) verify delta_1(u^{sigma_a}) = a*delta_1(u) mod n' for all a. Log: number of 𝔫-adic coordinates required to specify Col(u) at precision 2, wall time for Col from the two-level tower, and - the decisive measurement - whether delta_1(Theta_𝔞(Q)) can be computed from the single value Theta_𝔞(Q) in K_𝔫 (one number) without the norm-coherent sequence; count field operations. Budget: n' <= 60 exact, under one day in PARI.

**Measurable gates.**
- scaling identity delta_1(u^{sigma_a}) = a*delta_1(u) verified for all a in F_{n'}^*
- delta_1(Theta_𝔞(Q)) computed from Theta_𝔞(Q) alone in < sqrt(n') field operations (extrapolating to < 46340 at n), without constructing u at level 𝔫^2
- memory for the object from which delta_1 is read is O(polylog n) words, not n - 1 Z_n-coordinates

**Kill.** delta_1 requires either the full norm-coherent sequence (level-𝔫^2 values, degree n'(n'-1) field) or >= n' - 1 Z_{n'}-coordinates of the unit (measured: coordinate count grows linearly in n'), or the computation of Col(u^{sigma_a}) is only available as Col(u) composed with [a], i.e. after a is known (the circularity); the scaling identity holding is not a pass.

**What a proof will require.** Statement (negative, cost-shaped): Let u = Theta_𝔞(P) be an elliptic unit in K(𝔫) with Col(u) its Coleman power series; delta_1 is a Z_n-linear functional on the Z_n-module of norm-coherent units, and its value on the single element u^{sigma_a} cannot be computed from the field element Theta_𝔞(Q) = u^{sigma_a} in K_𝔫 with fewer than the cost of recovering the Z_n[Gal]-coordinates of u^{sigma_a}, which is a DLP-equivalent problem (recovering a from u^{sigma_a} in the cyclic Gal-module generated by u). Obligations: (i) Coates-Wiles homomorphism and the scaling law delta_1(u^{sigma_a}) = a delta_1(u) - known theorem (Coates-Wiles, de Shalit Ch. I.3), provable now; (ii) existence/uniqueness of Col(u) requires the norm-coherent family (Coleman's theorem) - known; (iii) the hard obligation: show that any procedure computing delta_1 from a single level-𝔫 value must implicitly compute the Galois coordinate, i.e. a reduction from the DLP in F_n^* ~ Gal(K(𝔫)/K) acting on u to delta_1-evaluation; this is a statement about the information content of a single unit value versus the Z_n[[Gal]]-module structure, with no standard tool, and it is where the lead actually dies. Also note the mismatch: Gal(K(𝔫)/K) = F_n^*/{+-1} is multiplicative of order (n-1)/2, while the DLP lives in the additive Z/n; delta_1 scales by the multiplicative a, so even a free delta_1 gives the discrete log in F_n^* of the Galois element, which is yet another DLP (in a group of order (n-1)/2, no smoothness guaranteed).

**Proof status.** heuristic-plus-experiment-only

---

## Reduced Robert units as a group representation into F_p^* (where logs are free)

*id:* `w4-iwasawa-towers-5` · *angle:* `w4-iwasawa-towers` · *from:* mythos-5-1 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) Θ_𝔞 reduces mod 𝔭 to an F_p^*-valued rational function of degree 12(N𝔞−1) on E; p−1 = 2·3²·7·11·31·151·331 so log_{F_p^*} Θ_𝔞(P) costs ≈ 2 µs. Distribution relations ∏_{Q∈E[𝔮]}Θ(P+Q) = c·Θ′(φ_𝔮 P) reduce to kernel-polynomial identities across the isogeny class. Question: is a ↦ log Θ_𝔞([a]P_0) ∈ Z/(p−1) affine or low-complexity in a? Replaces the group representation.

(b) Rows: Θ_𝔞 evaluation 12N𝔞 field ops ≈ 0.4 µs (N𝔞 ≤ 8); F_p^* log 2 µs. Weil: correlation between log Θ and any character of Z/n is ≤ 12N𝔞·√p/n ≈ N𝔞·2^{-12}; any structured use needs correlation ≫ B/n ≈ 7·10^{-7}, i.e. N𝔞 ≳ 2^{-12}... so the bound permits structure only trivially; the test decides.

(c) Real curve: 10⁶ random a, compute s(a) = log Θ_𝔞([a]P_0) for N𝔞 ∈ {2,3,4}; measure (i) additivity median |s(a)+s(b)−s(a+b)| vs (p−1)/4, (ii) max Fourier coefficient of s over Z/n against 3.3·√(10⁶) (3σ). Gate: either statistic exceeds its random value by 3σ.

(d) Kill: both at random level (expected; same fate as the Hensel cocycle).

**Experiment.** Exponent-level claim if s(a) = log_{F_p^*} Theta_𝔞([a]P_0) had low complexity in a (it would make the group representation free); expected kill at random level. Real curve: implement Theta_𝔞 mod p as the rational function of degree 12(N𝔞 - 1) on E for N𝔞 in {2, 3, 4} (via the Siegel-function reduction: Theta_𝔞(P) = Delta(E)^{N𝔞} / Delta(E_𝔞) * prod over Q in ker(phi_𝔞) \ {O} of (x(P) - x(Q))^{-6}, with ker(phi_𝔞) = 𝔞-torsion over F_p or F_{p^2}, constants dropped since they shift log by a fixed amount); compute s(a) = log_{F_p^*}(Theta_𝔞([a]P_0)) in Z/(p-1) by Pohlig-Hellman (p - 1 = 2*3^2*7*11*31*151*331, ~2 us) for 10^6 uniform a in Z/n. Statistics: (i) additivity: median over 10^6 random pairs of |s(a) + s(b) - s(a+b)| mod (p-1) measured as circular distance, compared with (p-1)/4 (uniform expectation); (ii) Fourier: compute hat{s}(k) = sum_a e(k*a/n) e(s(a)/(p-1)) ... more precisely the maximal |sum_{a in sample} chi(s(a)) psi(a)| over all additive characters psi of Z/n and the 7 prime-power characters chi of F_p^* via a non-uniform FFT on the sample (n is too large for a dense FFT; use 2^20-bin binning of a and FFT of size 2^20, which detects any character of frequency < 2^19 and any structure of 'low complexity'); compare max coefficient with the 3-sigma random level 3.3*sqrt(10^6) = 3300. Log: ns per Theta evaluation, ns per F_p^*-log, the two statistics, and the same statistics for a control s_rand(a) = log of a random point's x-coordinate. Budget: 10^6 x (0.4 us + 2 us) ~ 3 s compute, FFT seconds; harness under half a day.

**Measurable gates.**
- median circular additivity defect < 0.9 * (p-1)/4 (i.e. at least 10% below uniform; 3-sigma on 10^6 samples is ~0.2%)
- max Fourier coefficient of chi(s(a)) psi(a) over the tested chi, psi exceeds 3300 (3 sigma)
- the control statistic s_rand sits at the random level in both tests (so any deviation is attributable to Theta)

**Kill.** both statistics within 3 sigma of their random values for all N𝔞 in {2, 3, 4} and all 7 characters chi of F_p^* (expected); then s(a) carries no usable affine or low-frequency structure in a, matching the Weil bound 12 N𝔞 sqrt(p)/n ~ N𝔞 * 2^{-12} on correlation with any character.

**What a proof will require.** Statement: for Theta_𝔞 reduced mod p, viewed as f in F_p(E) of degree d = 12(N𝔞 - 1), and for any nontrivial multiplicative character chi of F_p^* and any additive character psi of Z/n = E(F_p), |sum_{a in Z/n} chi(f([a]P_0)) psi(a)| <= 2 d sqrt(p) + O(1); hence the correlation of s(a) with any character of Z/n is at most 2 d sqrt(p)/n ~ 2.5e-5 * N𝔞/2 ... far below the B/n = 7.15e-7 needed? - no: 2 d sqrt(p)/n ~ 24 * 46341 / 2.1e9 ~ 5e-4, which is ABOVE B/n, so the bound does not by itself exclude structure, and the experiment is genuinely needed. Obligations: (i) the hybrid character sum over E(F_p) with multiplicative character of a rational function and additive character of the group index: this is a Kohel-Shparlinski / Perel'muter type bound on sums of chi(f(P)) psi(log P), which needs psi to be expressed as a character on the curve - but psi(log P) is NOT an algebraic function of P, so the standard Weil/Bombieri bound applies only to sum chi(f(P)) (giving d sqrt(p)) and not to the twisted sum; the honest bound is through Lang-Weil on the fiber product with the n-isogeny/Kummer covering, giving a constant depending on n in the worst case. (ii) Distribution relations prod_{Q in E[𝔮]} Theta(P+Q) = c Theta'(phi_𝔮 P) as kernel-polynomial identities - provable now from Robert's distribution relation reduced mod p. (iii) Any structured use would need s(a) to be a low-degree polynomial in a mod (p-1), which contradicts (via (i) restricted to the 2-part and 3^2-part characters) unless the correlation survives the experiment. Hardest: (i), the twisted sum; no clean theorem exists, which is why the test, not a theorem, decides; if the test is random-level the lead dies on the same evidence as the Hensel cocycle.

**Proof status.** heuristic-plus-experiment-only

---

## Heegner Euler-system norm relations as free linear relations in E(F_p)

*id:* `w4-iwasawa-towers-6` · *angle:* `w4-iwasawa-towers` · *from:* mythos-5-1 (wave4) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) E/Q (conductor 2⁴·3³·19·23, p of good reduction) has Heegner points y_c ∈ E(K[c]) over ring class fields with Tr_{K[ℓ]/K[1]} y_ℓ = a_ℓ(E)·y_1 (ℓ inert, ℓ ∤ N). Since (π) is principal, p splits completely in H and reductions y_1 mod 𝔭_i give 11596 points of E(F_p); for ℓ ≠ 3 the reductions of y_ℓ lie in E(F_{p^{ℓ+1}}) and the relation reads Tr_{F_{p^{ℓ+1}}/F_p}(R_ℓ) = a_ℓ·(y_1 mod 𝔭): free linear relations among logs of computable points. Replaces the relation walk.

(b) Requires Heegner hypothesis: (D_K/2), (D_K/19), (D_K/23) = 1 (only (D_K/3) = 1 is measured). Rows: one y_ℓ mod 𝔓 costs one modular-parametrization evaluation mod p of X_0(188784) (genus ≈ 2·10⁴, modular degree ≥ 10⁶): C_φ ≥ 10⁶ ops ≈ 30 ms. All points in the relation are new unknowns; closing requires Tr R_ℓ ∈ F, density B/n = 7·10^{-7}: expected (n/B)·C_φ ≈ 4·10⁴ s.

(c) PARI: kronecker(D_K, q) for q ∈ {2,19,23}; if all 1, compute a_ℓ for inert ℓ < 50 and, on D = −43 with a rank-0 curve of small conductor, verify the trace relation mod 𝔭 numerically. Gate: Heegner hypothesis holds and C_φ ≤ 100 ns.

(d) Kill: any Kronecker symbol ≠ 1, or C_φ > 100 ns (certain), or Tr R_ℓ never hits F in 10⁴ trials.

Only six genuinely distinct mechanisms exist in this angle; leads 3–4 are rigorous no-go certificates rather than attacks, and 1, 2, 6 are priced to die at exponent level.

**Experiment.** PARI: kronecker(D_K,q) for q∈{2,19,23}; if all +1, ellap for inert ℓ<50. On a toy (D=−43, rank-0 small-conductor E, p split) reduce Heegner points via modular parametrization and test Tr(R_ℓ)=a_ℓ·y_1 mod 𝔭. Time one evaluation of the degree-≥10⁶ parametrization mod p to measure C_φ.

**Measurable gates.**
- (D_K/2)=(D_K/19)=(D_K/23)=+1 in PARI
- toy trace relation holds exactly for 3 inert ℓ
- C_φ ≤ 100 ns per y_ℓ mod 𝔓 (prediction: ≥10⁶ ops ≈ 30 ms)
- Tr R_ℓ lands in F at rate ≥ 10·B/n over 10⁴ trials

**Kill.** Any Kronecker symbol ≠ +1, or measured C_φ > 100 ns (near-certain given modular degree ≥10⁶), or zero factor-base hits of Tr R_ℓ in 10⁴ trials.

**What a proof will require.** Theorem: for ℓ inert, ℓ∤N, Tr_{F_{p^{ℓ+1}}/F_p}(y_ℓ mod 𝔓)=a_ℓ·(y_1 mod 𝔭) in E(F_p). Obligations: Heegner hypothesis (Kronecker symbols), Euler-system norm relation (Gross/Kolyvagin, provable-now), reduction commutes with trace (standard). Hardest and unproven: relations involve factor-base logs; all y mod 𝔭_i are fresh unknowns, utility rests only on density B/n.

**Proof status.** heuristic-plus-experiment-only

---

## Norm-kernel relations on D ⊂ P⁴ (Compositio 2008, the genus-5 cover)

*id:* `br-bruin-hyperelliptic-m51-3` · *angle:* `br-bruin-hyperelliptic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) Bruin's unramified double cover D: {Q₁=u², Q₃=v², Q₂=uv} has Jac(D) ~ Jac(C) × Prym, Prym = ker(Nm_{D/C})⁰. Mechanism: generate relations as principal divisors of linear forms on D ⊂ P⁴ (hyperplane sections, degree 8), project by (1−σ) onto the Prym; replaces the relation walk by a *geometric* sieve: every hyperplane section is automatically a relation, no group operations.

(b) Points: #D(F_p) ≈ p. Hyperplane sections cost ≈ one degree-8 factorisation over F_p ≈ 3 µs; probability of full F_p-splitting ≈1/8! ≈2.5·10⁻⁵, so ≈120 µs per relation; relations needed ≈ p ≈2³¹ → 2.6·10⁵ s ≈3 core-days, then sparse linear algebra on a 2³¹-row matrix — infeasible without large primes. Diem's genus-5 bound p^{2−2/5} = p^{1.6} governs; exponent loss.

(c) Construct D for the F of Lead 1 (needs C: Q₁Q₃=Q₂² with the chosen M_i); count #D(F_p), verify #D = #C + (trace term of F). Measure factorisation throughput and the fully-split fraction over 10⁷ sections. Gate: measured rate within 2× of 1/8!.

(d) Kill if ≥p relations are required (no way to restrict to Prym-relevant sections): confirmed if the Prym projection does not reduce the needed relation count below 2³⁰.

**Experiment.** From Lead 1's M_i build C: Q₁Q₃=Q₂² and D ⊂ P⁴; count #D(F_p) by fibre enumeration over C(F_p) (≈2 h C code); sample 10⁷ random hyperplanes, factor the degree-8 section polynomial, log throughput and fully-split count; compute rank of (1−σ)-projected relation matrix on a 10⁴-point subsample.

**Measurable gates.**
- #D(F_p) = #C(F_p) + #F(F_p) − p − 1 exactly
- fully-split fraction within 2× of 1/8! = 2.48×10⁻⁵: 125–500 hits in 10⁷
- degree-8 factorisation ≤ 6 µs, i.e. ≤ 240 µs per relation
- rank of projected 10⁴-sample matrix < 0.5 × sampled points (else no compression)

**Kill.** Projected relation matrix rank ≈ number of sampled points (within 5%), confirming factor base ≥ 2^30 classes after (1−σ); required relations > 2^28 at ≥120 µs each (> 10⁴× the 9 ms rho) plus infeasible 2^30-row linear algebra.

**What a proof will require.** Theorem: hyperplane sections of D ⊂ P⁴ are principal, their (1−σ)-projections span Prym = Jac(F), yet the degree-1 factor base has ≥ #D(F_p)/2 − O(1) independent classes, so ≥ p/2 relations are needed; smoothness rate 1/8! via Chebotarev with S_8 monodromy. Tools: Bruin's Nm-kernel description, Weil/Chebotarev, Diem's genus-5 p^{1.6} bound. Hardest: excluding every sub-linear-system restricting to a smaller Prym factor base.

**Proof status.** provable-with-effort

---

## Bruin–Doerksen (4,4)-gluing E×E as group representation

*id:* `br-bruin-elliptic-m52-3` · *angle:* `br-bruin-elliptic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

**(a)** Bruin–Doerksen (2011) give explicit genus-2 C with Jac(C) (4,4)-isogenous to E₁×E₂, glued along an anti-isometry ψ:E₁[4]→E₂[4] (Kani). With E₁=E₂=E and ψ = a∈O_K of norm N(a)≡3 mod 4 (anti-symplectic, Frobenius-commuting since O_K is the full endomorphism ring — this is where the measured maximality enters), C is defined over F_p and E(F_p) embeds in Jac(C)(F_p) of order n². Replaces: the group representation (Mumford coordinates, arity-2 reduced divisors).
**(b)** Decomposition density: a random class in the embedded E-subgroup is a 2-sum of factor-base points with probability ≈B²/(2pn) ≈ 2^{−41} at B=1536, versus ≈1/6 for 3-sums on E; restoring density needs B≈p, i.e. exponent 1 vs the Ω(p^{2/3}) floor. Group op on Jac(C): ≈ 4× an E addition. Exponent-level loss.
**(c)** Enumerate a∈O_K with N(a)≤100, N(a)≡3 mod 4 (minutes); build C by the Bruin–Doerksen formulas (Magma/Sage, < 1 h); verify #Jac(C)(F_p)=n² by point counting; measure the 2-sum density on 10⁶ random classes of the E-subgroup against B²/(2pn). Gate: density anomaly ≥ 2¹⁰ (would signal structure in φ_*(B)).
**(d)** Kill: no admissible a, or density within 10× of B²/(2pn). Expected: kill; retained as the priced reference point for all genus-2 cover transports.

**Experiment.** Compute t=p+1-n, K=Q(sqrt(t^2-4p)); enumerate a in O_K with N(a)<=100, N(a)=3 mod 4 (minutes). Build C via Bruin-Doerksen from psi=a|E[4] (Sage/Magma, <1 h); verify #Jac(C)(F_p)=n^2 and the E-embedding on 10^3 points. Compute all B(B-1)/2 ~ 1.18e6 pairwise sums of phi_*(B) in Mumford coordinates; test 10^6 random embedded-E elements against the table; time Jac ops.

**Measurable gates.**
- admissible a exists and C is defined over F_p
- #Jac(C)(F_p) = n^2 and 1000/1000 embedded points verified
- distinct 2-sums of phi_*(B) = 1.18e6 (same as on E)
- hits on 10^6 random embedded elements ~ 10^6*B^2/(2n) ~ 550 +/- 23; anomaly gate >= 1100 hits (2x)
- Jac op <= 4x measured E add

**Kill.** No admissible a (no N(a)=3 mod 4 in O_K), or hits within 550 +/- 70 (3 sigma) with Jac op >= 2x E add: representation is an injective homomorphism, density identical to E, cost higher. Classes outside the image have density B^2/(2pn) ~ 2^-41.

**What a proof will require.** Theorem: for a in O_K with N(a)=-1 mod 4, the (4,4)-glued Jac(C) is defined over F_p and contains E(F_p) via an injective homomorphism, so k-sum density over phi_*(B) equals that on E. Obligations: Frobenius-equivariance of psi (uses End=O_K); Kani non-degeneracy (psi not induced by an isogeny); injectivity. Tools: Kani 1997, Bruin-Doerksen formulas. Hardest: non-degeneracy; the density statement is trivial.

**Proof status.** provable-now

---

## SMT finite-field theory with multiplicative-subgroup factor base (replaces the factor base and the probe engine)

*id:* `sq-sat-smt-m51-4` · *angle:* `sq-sat-smt-m51` · *from:* mythos-5-1 (sat) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) p−1 = 2·3²·7·11·31·151·331, so H = ⟨g^{(p−1)/3171}⟩ has order 3171 = 3·7·151 and ≈1585 of its elements are curve x-values ≈ B. Factor base = {x ∈ H} is the variety x^{3171} = 1: an algebraic, not combinatorial, object. cvc5's `ff` theory (Gröbner + split lemmas) decides {S₄(x₁,x₂,x₃,c)=0, xᵢ^{3171}=1} at word level with 3 variables instead of 93 bits.

(b) Degree-3171 generators with a degree-8 summation polynomial; Gröbner cost is governed by the Bézout bound 3171³·8 ≈ 2.5·10¹¹ in the worst case; the realistic hope is that the subgroup ideal stays "small" after saturation. Per-probe budget at p: the charged pipeline (111 ms total) implies ≲1 μs/probe, so this is exponent-level only.

(c) Run cvc5 `--ff` on 100 random c at 16, 20, 24, 31 bits with subgroup order ≈ p^{1/3}; measure median wall time and fit exponent. Gate: exponent < 0.716 and 31-bit median < 10 s.

(d) Kill if 31-bit instances time out at 60 s or the fitted exponent ≥ 0.716. Independently test whether H-based factor bases change decomposition probability from B³/(6p) (sanity: must not drop).

**Experiment.** Exponent-level. Step 1 (sanity, 20 min): for p=2^31-1 take H of order 3171 and the ~1585 points with x in H; probe 10^4 random c=x(R) by enumerating (x1,x2) in H^2 restricted to curve x-values and root-finding S4 in x3 (or S3 twice); log yield per probe and compare to B^3/(6p)=0.31. Step 2 (main): for bit sizes 16,20,24,31 pick primes p_b with a divisor N_b of p_b-1 nearest p_b^(1/3) (31-bit: N=3171), a curve with prime-order subgroup, compute S4 for that curve by resultant of S3's, and emit 100 instances per size {S4(x1,x2,x3,c)=0, x_i^N=1} in cvc5 ff (SMT-LIB2 ff sort), random c with ~30% SAT. Run cvc5 --ff with 60 s timeout; log wall time, sat/unsat, number of split lemmas, max Groebner degree (via --ff-trace if available). Control: same ideal in msolve/Magma F4 grevlex, same timeout. Budget: 4 sizes x 100 x 2 tools x <=60 s <= 13 core-h, 8 cores, ~2 h; plus step 1.

**Measurable gates.**
- Step-1 yield on H-base within [0.25,0.37] per probe over 10^4 probes (not below 0.8 x 0.31)
- Fitted exponent of log2(median cvc5 time) vs log2 p over the four sizes < 0.716 with R^2 > 0.9
- 31-bit median cvc5 wall time < 10 s with >= 90% of instances finishing under 60 s
- Max Groebner degree reached at 31 bits < 100 and not growing proportionally to N across sizes

**Kill.** More than 50% of 31-bit instances time out at 60 s, or fitted exponent >= 0.716, or msolve/Magma F4 is >100x faster than cvc5 ff on every size (the SMT layer then adds nothing over lead 5), or step-1 yield < 0.25.

**What a proof will require.** Theorem to prove: for primes p with a subgroup H <= F_p^* of order N ~ p^(1/3), the zero-dimensional ideal I_c = (S4(x1,x2,x3,c), x_i^N - 1) in F_p[x1,x2,x3] admits a Groebner basis (or a Nullstellensatz certificate when V(I_c) is empty) computable in time p^delta with delta < 2/3, uniformly in c. Obligations: (1) correctness: V(I_c) in H^3 equals ordered 3-decompositions of x-coordinate c (Semaev, provable now); (2) a bound d(N) = N^o(1) on the maximal degree occurring in an F4/F5 run on I_c, i.e. the degree of regularity of a system of one dense degree-4 (per variable) generator plus three binomials x_i^N - 1; (3) a bound on the Nullstellensatz certificate degree for the (typical) infeasible c, 1 = A S4 + sum B_i (x_i^N - 1); (4) that cvc5's split-lemma count is polynomial in d(N). Tools: Macaulay/Bardet-Faugere-Salvy regularity analysis does not apply (generators far from semi-regular); Kollar's effective Nullstellensatz gives degree ~4N^2, useless; character-sum/Fourier analysis on H^3 is the only structural handle. Hardest: (2)/(3); polynomial-calculus lower bounds for subgroup-counting systems over cyclic groups suggest degree Theta(N), which would make the method cost N^3 ~ p, i.e. brute force.

**Proof status.** heuristic-plus-experiment-only

---

## μ_M factor base from the 331-smooth multiplicative group

*id:* `sq-koblitz-families-m52-5` · *angle:* `sq-koblitz-families-m52` · *from:* mythos-5-1 (sat) · *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) p − 1 = 2·3²·7·11·31·151·331, so F_p^* is fully smooth and x ↦ log_g x costs µs. Take M = 2·3²·7·11·31 = 42966 and F_μ = {P : x(P)^M = 1}, |F_μ| ≈ 21.5k, replacing the factor base by a multiplicative subgroup. A 2-decomposition is a point of the (2,2)-curve S₃(u,v,x(R)) = 0 in G_m² lying on the torsion subgroup μ_M × μ_M (Beukers–Smyth/Lang-type structure in char 0; the finite-field analogue is what gets measured).

(b) Probe ≈ 16 squarings ≈ 200 ns. P(2-decomp) ≈ |F_μ|²/2n ≈ 0.11. Naive row scan: 42966 × (quadratic in v + M-power test ≈ 600 ns) ≈ 26 ms per R ≈ 0.24 s per relation ≈ 5000 s total; a ≥ 10^4× sublinear zero-finder on the torus is required.

(c) For 300 random R enumerate all solutions (i, j) ∈ (Z/M)², record N(R) and test, for each d | M, uniformity of (i+j mod d) and (i−j mod d) by χ²; also test whether solutions come in cosets of a subgroup of μ_M². Gate: some d with χ² p-value < 10^{-6}, or N(R) deviating from Poisson(|F_μ|²/2n) by > 5σ (structure enabling a d-fold search reduction).

(d) Kill if (i, j) is uniform and N(R) Poisson across all d — then the torsion-coset structure does not survive reduction mod p.

**Experiment.** Constant-factor lead specific to this p (p - 1 smooth is a Mersenne accident, not a family property). C program with the baseline 31-bit field arithmetic: fix a generator g of F_p^*, h = g^((p-1)/M) with M = 42966, M' = (p-1)/M = 49981 = 151*331; tabulate mu_M = {h^i} in a hash map h^i -> i (O(1) index lookup). Build F_mu = {i in Z/M : h^(3i) - 3 h^i + 21 is a square}, record |F_mu| (expect ~ M/2 = 21483). For T = 2*10^4 random R = [r]P (r logged): for each i in Z/M, substitute u = h^i into S_3(u, v, x(R)) = (u - v)^2 x_R^2 - 2((u + v)(uv - 3) + 42) x_R + (uv + 3)^2 - 84(u + v) and solve the quadratic in v (sqrt via v^((p+1)/4), p = 3 mod 4), look up each root in the mu_M hash, check it lies in F_mu, and confirm the point relation P_i +- P_j = +-R on E; store all solutions (i, j), N(R), and wall ns per R (target ~25-40 ms per R, ~15 min total). Analysis: (a) N(R) histogram vs Poisson(lambda) with lambda = |F_mu|^2 / (2n) ~ 0.107, chi-square on the bins {0, 1, 2, >=3} and z-test on the mean; (b) for each of the 48 divisors d | M, chi-square of (i + j mod d), (i - j mod d), and of the joint (i mod d, j mod d) against uniform, Bonferroni over 144 tests; (c) for each R with N(R) >= 2, record the subgroup of (Z/M)^2 generated by the differences of solutions, and compare the rate of proper subgroups of index >= 7 against a Monte-Carlo baseline of random pairs; (d) also implement the only algebraic alternative to the scan, Res_v(S_3(X, v, x_R), v^M - 1) via a product tree then gcd with X^M - 1 (Õ(M)), and time it per R. Repeat the whole run with an independent batch of 10^4 R to check any flagged d. Budget: under 2 hours of compute.

**Measurable gates.**
- Some d | M, d >= 7, with chi-square p-value < 10^-6 (Bonferroni over 144 tests) on the first 2*10^4 R batch that reproduces with p < 10^-3 on the independent 10^4 batch
- N(R) deviates from Poisson(|F_mu|^2 / 2n) by more than 5 sigma in the mean or in the frequency of N(R) >= 2
- Rate of multi-solution R whose solution set lies in a coset of a proper subgroup of (Z/M)^2 of index >= 7 exceeds the Monte-Carlo chance rate by >= 5 sigma
- If any structural gate passes: a prototype scan restricted to the detected d-fold coset structure must cut the measured ms per R by a factor >= d/2 with yield loss < 10%, and the projected full relation-stage wall-clock (B_eff = |F_mu| unknowns, yield 0.107 per R) must fall below 10 x the 170.113 ms baseline, i.e. the reduction must exceed ~10^3 relative to the 5000 s naive projection

**Kill.** All 144 chi-square tests give p > 10^-3 after Bonferroni on 2*10^4 R, N(R) bins consistent with Poisson (chi-square p > 0.01), the subgroup-coset rate is within 2 sigma of chance, and the resultant/gcd finder is no faster than 0.5 x the scan: the torsion-coset structure does not survive reduction mod p and the relation stage stays >= 10^3 x the baseline, killing the lead.

**What a proof will require.** Theorem needed for support: there exist d | M with d >= 7 and a map Phi(c) computable in O(M/d) field operations such that for all c in F_p the set Z_c = {(i, j) in (Z/M)^2 : S_3(h^i, h^j, c) = 0, both abscissae in F_mu} lies in a union of O(1) cosets of a subgroup of index d determined by Phi(c). Obligations: (1) the curve C_c : S_3(u, v, c) = 0 is the image of E under P -> (x(P), x(R - P)), hence geometrically irreducible of genus 1 and not a translate of a subtorus of G_m^2 — provable now (Semaev's construction plus the injectivity of P -> (x(P), x(R-P)) off 2-torsion); (2) char-0 analogue: torsion points of mu_inf^2 on a genus-1 curve not a torsion coset are finite, at most O(deg^2) (Beukers–Smyth 2002, Lang's conjecture for G_m^2) — known, but it bounds counts in characteristic 0 and says nothing about structure mod p; (3) the mod p statement is an equidistribution question for the pair (ind x(P), ind x(R - P)) modulo small d restricted to the sparse subgroup mu_M of size ~ p^0.496: expressing the mu_M indicator through the M'^2 multiplicative characters trivial on mu_M and applying Weil to each sum along C_c gives error ~ 4 sqrt(p) per character versus a main term ~ 0.9, i.e. nothing; Bourgain–Glibichuk–Konyagin sum-product bounds for subgroups of size p^delta give only p^-epsilon savings, far from Poisson-scale precision. Hardest obligation: any nontrivial bound (in either direction) on character sums over mu_M along the genus-1 curve C_c; no existing tool carries it at this subgroup size, so neither the structure claim nor its negation is currently provable, and the lead can only be settled by the experiment. The negative outcome is the expected one since mu_M^2 is a random-like set of density M^2 / p^2 ~ 4e-10 relative to the ~p points of C_c.

**Proof status.** heuristic-plus-experiment-only

---

## Torsor yield function Y(a) and its Cl-Fourier flatness test

*id:* `w4-isogeny-volcano-1` · *angle:* `w4-isogeny-volcano` · *from:* mythos-5-1 (wave4) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) For a ∈ Cl(O_K) let E_a = E/E[a] with its interval base F_a = {x < B} on the Weierstrass model obtained from the Vélu path. The measured slope α = 0.716 is a property of (model, interval), not of E(F_p) ≅ Z/n, so Y(a) := Pr[random R ∈ E_a decomposes over F_a] is a function on the 11596-element torsor. If Y is non-constant, transporting (P,Q) once along a path to argmax_a Y(a) replaces the factor base at zero recurring charge. Replaces: the factor base (by curve selection).

(b) One-time: path of ≤ 40 horizontal ℓ-isogenies, each Φ_ℓ root (ℓ² log p ≈ 10³ F_p ops for ℓ ≤ 7) + Vélu transport of P, Q (≈ 25 M each per step). Total < 10⁵ F_p ops ≈ 1 ms. Recurring gain factor g = max_a Y / Y(E) on the 111 ms relation stage; everything else unchanged.

(c) Sage/C: generate 256 crater curves by a random walk on split ℓ ∈ {3,5,7,11,13}; per curve build the m=2 pair-sum x-table (1.18e6 entries, ~0.1 s in C) and probe 2e6 random points (expected ≈ 1100 hits each, σ ≈ 3%). Record Y(a) with its class index ind(a) ∈ Z/11596 (via Sage `class_group` DL). Gate: max_a Y / median ≥ 1.25 at ≥ 5σ, and the DFT of Y over Z/11596 shows a non-noise peak (so the maximizer is predictable rather than lucky).

(d) Kill if the 256 values are χ²-consistent with a single Poisson mean (equidistribution of x-intervals is torsor-invariant) — then curve selection is dead and all crater curves are relation-equivalent.

**Experiment.** C/Sage: walk 256 crater curves via split ℓ∈{3,5,7,11,13}, recording class index ind(a) (Sage class_group DL); fix the Vélu-output short-Weierstrass model; per curve build the m=2 pair-sum x-table for {x<1536}, probe 2e6 uniform random points, log hits, ind(a), and the model's u-class (x scaling), since Y depends on model not isomorphism class.

**Measurable gates.**
- max_a Y / median Y ≥ 1.25 with (max−median)/σ ≥ 5, σ≈3% from ~1100 hits
- a contiguous ℓ=3 segment of ≥128 consecutive torsor indices shows lag-1 autocorrelation of Y ≥ 0.3 (p<0.001); sparse DFT on 256 of 11596 indices is not a valid test
- the maximizer reproduces (ratio ≥1.20) on an independent 2e6-point rerun and under a second random model of the same curve

**Kill.** χ² over 256 curves consistent with one Poisson mean at p>0.05 (i.e. spread ≤ noise), or maximizer fails rerun/model-change reproduction: all crater curves are relation-equivalent, factor-base selection dead.

**What a proof will require.** Theorem: for any model, #{(P1,P2): x(Pi)<B, P1+P2=R} = B²/(2p)+O(B·p^{1/4}·log p) uniformly in R, model, torsor element. Obligations: express pair-count as complete character sum on the Semaev m=2 fibre curve; Weil/Bombieri bound carries it. Hardest: uniformity in the model's short-interval structure (Burgess-range B≈p^{0.34}) — proves the kill, not the gain.

**Proof status.** provable-with-effort

---

## Torsion-address exactness and the total-splitting torsor (closure theorem, replaces: descent)

*id:* `w4-baker-elliptic-logs-1` · *angle:* `w4-baker-elliptic-logs` · *from:* mythos-5-2 (wave4) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) For the canonical lift Ẽ/W(F_p) (End = O_K, which is what the new maximal-order fact buys), Ẽ[π−1] ≅ E(F_p) ≅ O_K/(π−1) as O_K-modules, and the complex elliptic logarithm of a lifted point is u_P = α_P·ω/(π−1) with α_P ∈ O_K/(π−1) its "address". Hence a linear form Σk_i u_i with k_i ∈ Z lies in Λ iff the relation ΣkᵢPᵢ = O holds: there is no approximation and no transcendence error; Baker/David bounds are vacuous because every form is either 0 or a lattice vector at distance ≥ |ω|/|π−1| ≈ |ω|·2^{−15.5}. The only content is the address map P ↦ α_P, i.e. the choice of the prime 𝔓 of the ray class field L = K(Ẽ[π−1]) through which "reduction" is taken; the fibre of the reduction map over P is a torsor under the decomposition group of p in L.

(b) Address computation = DLP by the torsor statement; the stage rows are: ray class field degree [L:K] = h(n−1)/4·c ≈ 10^4·2^29 (already measured); primes above p in L: (n−1)/4·h (if p splits completely); cost of distinguishing them from P alone: exactly the DLP. Exponent-level: no gain unless p has nontrivial inertia/decomposition in L.

(c) Experiment (seconds, PARI): in the existing `bnrinit` for conductor (π−1), compute `bnrisprincipal(bnr, 𝔭)` for 𝔭 = (π) ⊂ O_K. Gate for survival: the class is nontrivial (then Frobenius constrains the fibre to a proper sub-torsor and the DLP would factor through a smaller group). Also run at the small analogue D = −43, p = 4703 to confirm the torsor count equals (N−1)/2.

(d) Kill: class of (π) is trivial. Prediction: killed by theorem — π ≡ 1 mod (π−1) trivially, so p splits completely in L and the fibre is the full Cl_{(π−1)}-torsor. This closes every "complex elliptic log of a lifted factor-base point" sub-route.

**Experiment.** PARI: bnrinit(K, (π−1)) with K=Q(√D_K); bnrisprincipal(bnr, idealprimedec(π)) and for (π̄); report both classes. Repeat for D=−43, p=4703 and compare the number of primes above p in L against (N−1)/2 via the ray class group order and the computed decomposition group.

**Measurable gates.**
- class of (π) in Cl_{(π−1)} nontrivial (survival requires this)
- decomposition group of p in L has order ≥ 2, so fibre is a proper sub-torsor of index ≥ 2
- small analogue: prime count above p equals (N−1)/2 as predicted, validating the torsor bookkeeping

**Kill.** bnrisprincipal returns the trivial class for (π): p splits completely in L, the fibre over P is the full Cl_{(π−1)}-torsor, the address map is exactly the DLP; closes all lifted-elliptic-log routes.

**What a proof will require.** Theorem: for E/F_p with End=O_K and Frobenius π, L=K(Ẽ[π−1]) is the ray class field mod (π−1) (modulo units), and Frob_(π) acts trivially on Ẽ[π−1]. Obligations: main theorem of CM (Shimura reciprocity) carries the ray-class identification; π≡1 mod (π−1) is trivial; units ±1 handled by the (N−1)/2 count. Nothing hard: the kill is a theorem.

**Proof status.** provable-now

---

## Zero-cycle Chow relations on E×E: the norm-pushforward obstruction

*id:* `w4-motivic-chow-3` · *angle:* `w4-motivic-chow` · *from:* mythos-5-2 (wave4) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) By Kato–Saito, CH₀(E×E)⁰ ≅ E(F_p)² and all rational equivalences are divisors of functions f on curves C ⊂ E×E. For C → E finite of degree a under pr₁, pr₁∗(div f) = div(N_{C/E} f): every zero-cycle relation on E×E is a principal-divisor relation on E of degree a·deg f. The surface therefore never yields a relation that a single function on E could not; it only multiplies the smoothness penalty, since a point of C must land in F×F with probability (B/p)² = 1.1·10⁻³·(B/p)... versus B/p. Replaces: relation walk / descent.

(b) Curve of class (1,a): #C(F_p) ≈ p, expected F×F points ≈ p·(B/p)² ≈ 1.1·10⁻³ per curve; enumerating C(F_p) costs ≈ p·300 ns ≈ 640 ms per curve → ≈ 10³ s per relation, vs 20 µs per 0.28 relations in the line walk (≈ 10⁷× worse).

(c) Experiment: for 200 random curves of classes (1,1),(1,2),(2,2) given as graphs of ratios of functions in L(3O)×L(3O), enumerate points, count F×F hits, and verify numerically pr₁∗(div f) = div(N f) by comparing the two sums in E(F_p). Gate: hit rate per curve > 1 (would contradict the (B/p)² model and the norm identity).

(d) Kill: hit rate ≤ 10⁻² per curve and identity verified in 200/200 cases.

**Experiment.** For 200 random curves C in E x E of classes (1,1),(1,2),(2,2), given as graphs/correspondences from ratios in L(3O) x L(3O): enumerate C(F_p) (~p points, ~640 ms each), count points with both coordinates in F (B=1536), and verify pr_1*(div f) = div(N_{C/E} f) by comparing sums in E(F_p).

**Measurable gates.**
- F x F hit rate per curve > 1 (model predicts ~1.1e-3)
- norm identity pr_1*(div f) = div(N f) verified in E(F_p) for all 200 curves
- cost per relation < 170.113 ms charged (model predicts ~10^3 s)

**Kill.** mean hit rate <= 1e-2 per curve over 200 curves and identity verified 200/200: surface relations are exactly degree-(a*deg f) principal-divisor relations on E at >= 10^6x the line-walk cost.

**What a proof will require.** Theorem: every rational equivalence in CH_0(E x E)^0 ~ E(F_p)^2 pushes forward under pr_1 to div(N_{C/E} f) on E; hence zero-cycle relations give no relation on E(F_p) beyond principal divisors of degree a*deg f. Obligations: Kato-Saito isomorphism; projection formula for proper pushforward of principal divisors (Fulton 1.4). Hardest: none substantive; both standard.

**Proof status.** provable-now

---

## The torsor-of-pairs extension class in H²(Cl, F_n^*) ≅ Z/4

*id:* `w4-hecke-torsor-3` · *angle:* `w4-hecke-torsor` · *from:* mythos-5-1 (wave4) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) Pairs (E_𝔞, P) form a torsor under Cl_𝔫, an extension 1 → F_n^*/±1 → Cl_𝔫 → Cl → 1. Because gcd(h, n−1) = 4, its class lives in F_n^*/(F_n^*)^4 ≅ Z/4 and equals the quartic residue class of λ(α) for g^h = (α), g a generator of Cl. Splitting ⇔ a canonical section, i.e., a system of isogenies {φ_𝔞} with φ_𝔞φ_𝔟 = φ_𝔞𝔟 on points with no scalar correction. Replaces the group representation for any multi-curve bookkeeping (lead 4): untwisted Z/n ⊗ Z[Cl] versus a twisted group ring.
(b) One PARI computation (quadclassunit + bnfisprincipal) ≈ 1 s; λ(α)^{(n−1)/4} ∈ {±1, ±i}.
(c) Compute the quartic symbol; cross-check against the measured |Cl_(π−1)| = h(n−1)/4 by verifying the exact sequence orders. Gate: symbol = 1 (split).
(d) Non-split ⇒ every multi-curve base carries a nontrivial cocycle; combined with lead 1 this kills "simultaneous factor bases across the orbit" as anything but independent bookkeeping.

**Experiment.** Bookkeeping-level claim (neither constant-factor nor exponent-level in cost; it decides whether a multi-curve relation module is an untwisted or twisted Z/n[Cl]-module). PARI/GP: K = Q(sqrt(D)) with D the CM discriminant of E (trace t = p + 1 - n, D = t^2 - 4p), quadclassunit(D) to get Cl with h = 11596 and a generator g (verify order h); bnfisprincipal(bnf, g^h) to get alpha with (alpha) = g^h; fix the prime 𝔫 = (pi - 1) of norm n and compute the quartic residue symbol lambda(alpha)^{(n-1)/4} in F_n^* via ideallog/nfeltpowmodpr. Cross-check: bnrinit(bnf, 𝔫) and verify |Cl_𝔫| = h*(n-1)/4 and that the image of F_n^*/{+-1} has index exactly 4 in the kernel direction predicted. Log: alpha (compact representation), the symbol value in {1, -1, i, -i}, |Cl_𝔫|, and the timing of one 'isogeny transport' phi_a(P) across the orbit (Velu for norm-2 and norm-3 ideals, ~5-20 point ops) versus one point add (35 ns). Budget: PARI ~1 s for the symbol, ~minutes for bnrinit at modulus of norm 2^31; under one hour.

**Measurable gates.**
- quartic symbol = 1 (extension class trivial, canonical section exists)
- |Cl_𝔫| = h*(n-1)/4 exactly as predicted by the exact sequence
- if split: a transport phi_a(P) implemented via Velu costs <= 2x one point add, so that a second curve's factor base can be reused at no more than 2x the per-relation cost

**Kill.** symbol != 1 (non-split: every multi-curve base carries the nontrivial cocycle and relations across curves need scalar corrections that are themselves unknown logs), OR symbol = 1 but phi_a transport costs > 2x a point add - in which case even the split case is independent bookkeeping and the relation yield per ns is unchanged; in either case this does not alter alpha = 0.716.

**What a proof will require.** Statement: the extension 1 -> (O_K/𝔫)^*/{+-1} -> Cl_𝔫 -> Cl -> 1 has class in H^2(Cl, F_n^*/{+-1}) whose component in H^2(Z/h, F_n^*/{+-1}) = (F_n^*/{+-1})/(F_n^*)^h = Z/4 (since gcd(h, (n-1)/2) = 4 after checking parity) equals the class of the quartic residue symbol of lambda(alpha), where g^h = (alpha) and lambda is reduction mod 𝔫; and the extension splits iff a Cl-equivariant system of normalized isogenies phi_a on E[𝔫] exists. Obligations: (i) identification of Cl_𝔫 with the ray class group mod 𝔫 and of the torsor of pairs (E_a, P) with it (CM main theorem / Shimura reciprocity) - standard; (ii) computation of H^2 of a finite abelian group with the cyclic-generator reduction (Cl need not be cyclic: h = 11596 = 2^2*13*223, so one must handle the 2-part via the full Kunneth/Lyndon-Hochschild-Serre decomposition, which the lead glosses over) - provable with effort; (iii) the equivalence 'split iff canonical section of isogenies' via the definition of Cl_𝔫 as pairs modulo isomorphism - straightforward. Hardest: (ii), checking that the class is detected by the single quartic symbol when Cl is not cyclic; if Cl has 2-rank >= 2 the obstruction group is larger than Z/4 and the one-symbol test is incomplete.

**Proof status.** provable-with-effort

---

## Prym 2-descent on ramified genus-3 double covers

*id:* `br-bruin-elliptic-m51-4` · *angle:* `br-bruin-elliptic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 4 (novelty 3, crazy 0, same_old 0, solid 1)

(a) Bruin (2008, Prym varieties in genus 3) runs descent on the Prym of a double cover and pulls information back to the base. Adapted: take a quartic model y² = F(x) of E and C: Y² = F(X²) (genus 3), with C → E and Prym P = Jac(y² = xF(x)) of dimension 2, where P[2] need not be ≅ E[2] as a π-module. Then Jac(C)(F_p)/2 ≅ Jac(C)[2](F_p) can be nonzero, and δ_C: C(F_p) → L*/L*²F_p*, L = F_p[X]/(F(X²)), is the first non-vanishing Bruin invariant in this program. Proposal: a structured factor base on E by lifted class {δ_C(P̃), δ_C(σP̃)}.

(b) Per point: 1 square root (≈1 µs) for the lift, ≤8 Legendre symbols ≈ 800 ns. The invariant factors through Jac(C)(F_p)/2 → P(F_p)/2, which kills E(F_p) (n odd), so it is a non-homomorphic hash on E of ≤ 2·rk₂ P(F_p) bits; no exponent-level claim.

(c) Experiment: choose F with P(F_p) of 2-rank ≥ 1 (search ≤ 100 quartic models, point counts via Sage genus-2 SEA ≈ 1 s each); verify δ_C is nonconstant on C(F_p) (10⁴ points); then test additivity failure: fraction of random triples P₁+P₂=P₃ in E(F_p) where the class-sets are consistent with any homomorphism. Gate: 2-rank ≥ 1 and consistency fraction indistinguishable from 1 (within 3σ at 10⁵ triples) — i.e. the hash is secretly additive.

(d) Kill: hash nonadditive at ≥ 5σ. Then it is random bucketing of E and, by the standard argument, cannot change the expected number of S_{m+1} solves.

**Experiment.** In Sage: build quartic model y^2=F(x) of E (translate by rational T); note xF(x) factors (1,1,3) so Jac(y^2=xF(x))[2](F_p) has rank 2 automatically. Implement delta_C on C: Y^2=F(X^2) via Legendre symbols of norms of X-theta_j. Lift 10^4 points of E(F_p) with square x, record classes; test 10^5 triples P1+P2=P3 for homomorphic consistency.

**Measurable gates.**
- 2-rank of P(F_p) >= 1 (forced to 2 by the (1,1,3) pattern; verify by point count)
- delta_C takes >= 2 values on 10^4 lifted points
- consistency fraction of triples within 3 sigma of 1 at 10^5 triples
- note: gates 2 and 3 together are impossible: any homomorphism from the odd-order E(F_p) to a 2-group is zero

**Kill.** nonadditivity at >= 5 sigma (consistency fraction <= 0.5 expected); or delta_C constant on lifts. Either outcome kills: a nonconstant hash on E(F_p) with 2-group values cannot be additive, hence is random bucketing of E.

**What a proof will require.** Theorem: Jac(C)~E x P, delta_C factors through Jac(C)(F_p)/2 -> P(F_p)/2 (Z/2)^2, and any additive function E(F_p)->(Z/2)^2 vanishes since n odd. Obligations: Prym decomposition for Y^2=F(X^2) (classical), fake-Selmer factorization (Bruin-Stoll), (1,3) root pattern of every quartic model (from 2E(F_p)=E(F_p)). Hardest: proving the nonadditive hash is uncorrelated with decomposability, deferred to lead 5.

**Proof status.** provable-now

---

## Determinantal Prym model and the genus-5 cover D

*id:* `br-bruin-hyperelliptic-m52-3` · *angle:* `br-bruin-hyperelliptic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) Bruin (Compositio 2008, §2–4): given genus-2 F: y² = −det(M₁+2xM₂+x²M₃), there is a plane quartic C: Q₁Q₃=Q₂², an unramified double cover D⊂P⁴ (intersection of three quadrics), and Prym(D/C) ≅ Jac(F). Transfer: E →φ* Jac(F) ≅ ker⁰(Nm: Jac(D)→Jac(C)); elements become anti-invariant divisor classes on D. Replaces the group representation by sparse-degree-0 divisors on D.

(b) Inverting the trigonal construction over F_p: find symmetric 3×3 M_i with −det = f_F: 18 unknowns, quadratic equations, Gröbner in seconds. Arithmetic on Jac(D) (genus 5, non-hyperelliptic, Khuri-Makdisi): ≈ 10⁵ ns per op. Diem's index calculus on genus-5 curves: O(p^{2−2/(g−1)}) = p^{1.5} ≈ 10^{14} ops. Catastrophic.

(c) Build M_i for the F of Lead 1; count #C(F_p), #D(F_p), #F(F_p) by enumeration (≈ 2^31·small, minutes). Gate: a_D = a_C + a_F (trace additivity, L_D = L_C·L_F), proving the Prym identification over F_p.

(d) Kill: gate holds but the Prym has no F_p-rational feature beyond Jac(F) — then D is strictly worse than F; kill on cost unless anti-invariant divisors admit a reduction of complexity < 700 ns, which Khuri-Makdisi bounds forbid.

**Experiment.** Solve the 18-unknown quadratic system for symmetric 3×3 M₁,M₂,M₃ over F_p with −det(M₁+2xM₂+x²M₃) = f_F (Gröbner); build C: Q₁Q₃ = Q₂² and D ⊂ P⁴; enumerate #C(F_p), #D(F_p), #F(F_p); verify a_D = a_C + a_F; time one Khuri-Makdisi addition on Jac(D).

**Measurable gates.**
- Gröbner solve < 60 s, ≥ 1 F_p-rational (M₁,M₂,M₃)
- a_D = a_C + a_F exactly, equivalently L_D = L_C·L_F
- Jac(D) group operation measured ≤ 7000 ns (10× the 700 ns Jac(F) cost) — predicted to fail at ≈ 10^5 ns
- anti-invariant divisor decomposition rate over the degree-1 factor base ≥ (B/p)² per trial

**Kill.** Measured Jac(D) operation > 7000 ns, or anti-invariant divisor reduction cost ≥ 10× Cantor on F: then D is strictly dominated by F and the lead dies on cost regardless of the Prym identification holding.

**What a proof will require.** Theorem: for rational M_i, Prym(D/C) ≅ Jac(F) over F_p and E embeds via φ^* into the anti-invariant part of Jac(D). Obligations: Bruin's trigonal construction descends to F_p (Galois-equivariance of the determinantal model), L-polynomial factorization (point counts). Lower bound on genus-5 divisor arithmetic is heuristic (Khuri-Makdisi asymptotics). Hardest: cost lower bound, not the isomorphism.

**Proof status.** provable-now

---

## The 2-cover model D_γ ⊂ P[2,3,1²⁸] as factor-base carrier

*id:* `br-bruin-quartic-m52-4` · *angle:* `br-bruin-quartic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) Bruin–Lewis's twists D_γ: θ_i = γ_i w_i², a (Z/2)⁶-torsor over C of degree 64, genus 129, with 28 weight-1 coordinates. Crazy variant: put the FB on D_γ(F_p) (each coset of C(F_p) lifts to exactly one twist) and use hyperplanes in the w_i, hoping the many coordinates give a huge linear system with small residual. Replacement: factor base and relation walk.

(b) div(w_i) = ½π*(ℓ_i·C) has degree ½·64·4 = 128; hyperplanes pass through ≤ 27 generic points; residual ≥ 101, probability (B/p)¹⁰¹. Exponent-level dead regardless of constants; each test also needs 28 square roots ≈ 6 µs.

(c) Two hours, symbolic: verify deg w_i = 128 by computing π*(2P_i+2Q_i) on the toy curve's cover and the F_p-point count #D_γ(F_p) over all 64 twists (sum = 64·#C(F_p)). Gate: residual ≤ 1.

(d) Kill if residual ≥ 2; it is 101.

**Experiment.** Two-hour symbolic check on the toy curve: build the 2-cover D_γ for one twist, compute div(w_i)=½π*(ℓ_i·C) for three bitangents ℓ_i and verify deg=128; count F_p'-points on all 64 twists via Bruin–Lewis sign classes and verify the sum equals 64·#C(F_p'); compute residual degree of a hyperplane in the w_i through 27 generic points.

**Measurable gates.**
- deg w_i = 128 for every i checked
- sum over 64 twists of #D_γ(F_p') = 64·#C(F_p') exactly
- hyperplane residual degree <= 1 (prediction 101)
- per-test cost <= 450 ns (prediction ~6 µs from 28 square roots)

**Kill.** residual degree >= 2 on the symbolic computation (predicted 101); no further runtime experiment is warranted once this is confirmed.

**What a proof will require.** Theorem: a weight-1 hyperplane section of D_γ ⊂ P[2,3,1^28] has degree 128, passes through at most 27 prescribed generic points, so residual degree >= 101 and FB-success probability <= (B/p)^101. Obligations: degree of π (64) and of ℓ_i·C (4), ½π* well-defined (bitangent divisor is 2(P+Q)), linear independence of the 28 w_i. Hardest: the independence bound, already in Bruin–Lewis.

**Proof status.** provable-now

---

## Walk-free AllSAT relation harvesting (replaces relation walk + membership probe)

*id:* `sq-sat-smt-m51-1` · *angle:* `sq-sat-smt-m51` · *from:* mythos-5-1 (sat) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) Fix a *predicate* factor base F = {x : x ≡ 0 mod 2^20, x on E} (≈2^11·½ ≈ 1024 x-values; use 2^19 for ≈2048 ≈ B). Membership is then 20 forced literals, not a table. Ask CDCL for models of P₁+…+P₅ = O with the 11 free high bits of each xᵢ as decision variables: every model is a relation among factor-base logs with no random walk and no probe. Expected 5-sum relations ≈ B⁵/(120n) ≈ 3·10⁴ ≫ B, so enough exist.

(b) Variables/clauses: curve membership y²=x³−3x+21 (3 mults) ×5 + four affine additions via slope-check λ(x₂−x₁)=y₂−y₁ (3 mults each, no inversion) = 27 mults. Mersenne mult (lead 3) ≈ 13k clauses/4k vars → ≈350k clauses, 110k vars, 55 decision bits, solution density 2^{-40}. Target: 1536 models. To beat the pipeline at p: <72 μs/model — unreachable by CDCL; the real quantity is the exponent β in models/sec ∝ 2^{−β·log₂p}.

(c) Build curves at 12,16,20,24 bits with B scaled as p^{1/3}; run CaDiCaL/Kissat AllSAT with blocking clauses 30 min each; measure models/sec and fit β. Gate: β < 0.716 (relation slope) with r² > 0.9 across four points.

(d) Kill if β ≥ 0.716 or if the 24-bit instance yields zero models in 30 min.

**Experiment.** Generate prime-order curves at 12,16,20,24 bits with B ≈ p^(1/3) and predicate FB x≡0 mod 2^k; encode 5-point sum y^2 membership plus four slope-check additions as CNF (~27 Mersenne multiplications); run Kissat/CaDiCaL AllSAT with blocking clauses 30 min each; log models/sec, verify each model as a Z/n relation; fit log2(models/sec) vs log2 p.

**Measurable gates.**
- fitted β < 0.716 with r^2 > 0.9 over four sizes
- 24-bit instance yields >= 10 verified models in 30 min
- extrapolated cost per model at p=2^31−1 < 72 µs (charged wall-clock below 170.113 ms baseline)
- all enumerated models verify as independent relations mod n (rank check)

**Kill.** β >= 0.716 on the four-point fit, or zero models at 24 bits in 30 min, or extrapolated per-model time at 31 bits > 72 µs by more than 10x.

**What a proof will require.** Theorem-shaped claim: CDCL model enumeration for this CNF family costs 2^(−β log2 p) models/sec with β<2/3. Obligations: an upper bound on clause-learning/resolution refutation size for modular-multiplication circuits, which is open; a lower bound (kill direction) via known resolution lower bounds for multiplication. Hardest: any nontrivial upper bound; only heuristics and fits exist.

**Proof status.** heuristic-plus-experiment-only

---

## Ising/QUBO scaling law for the x-only ladder over Mersenne primes

*id:* `sq-constraint-solver-paradigms-m51-3` · *angle:* `sq-constraint-solver-paradigms-m51` · *from:* mythos-5-1 (sat) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) Encode "x(aP) = x(R)" with the Montgomery ladder, 31 steps × ~10 mulmods; a mulmod mod 2³¹−1 is a 31×31 AND array plus a cyclic (rotational) adder tree — the Mersenne structure makes the carry chain a circulant, which is the only reason this is not the generic multiplier QUBO. Quadratize ANDs with one auxiliary spin each. Replaces: the group representation and the walk (no factor base).

(b) ≈3.7k spins and 15k couplers per mulmod ⇒ ≈1.1M spins, 5M couplers at 31 bits. SA at 10 ns/spin-update, 10⁴ sweeps/restart ⇒ 0.1 s/restart; to beat 170 ms the per-restart success probability at 31 bits must exceed ≈0.5. No annealer hardware holds 10⁶ spins; this is purely a classical SA/parallel-tempering question.

(c) Build the same QUBO for Mersenne primes 2^k−1, k ∈ {5,7,13,17,19}, with a curve of near-prime order each; run PT with 48 replicas, 50 instances per k, measure time-to-solution TTS(k) at 99%. Fit log₂TTS = β·k + c. Gate: β < 0.5 (i.e. below the 2^{k/2} rho exponent) with R² > 0.9 across five points.

(d) Kill if β ≥ 0.5 or if TTS(19) > 1 s (extrapolated TTS(31) then exceeds 10³ s). Expected outcome: β ≈ 1–1.5; this lead's value is the measured exponent, which closes the annealing class permanently.

**Experiment.** Exponent-level. Write one generator that emits the x-only Montgomery ladder QUBO over F_{2^k-1} (31-row rotation partial products, circulant carry-save tree with end-around carry, one auxiliary spin per AND, penalty weight 1 per gate, constraint x(aP)=x(R) with a as k free spins) for k in {5,7,13,17,19} (all Mersenne primes), curve chosen per k with prime or near-prime order; verify by setting all spins from a known a that energy is 0 and that random single-spin flips raise energy by >= 1 (gap check). Run own-code parallel tempering, 48 replicas, geometric temperature ladder, 50 instances per k with random known a, stop at energy 0 or 10^4 PT sweeps; log spins, couplers, sweeps-to-solution, wall time, and the residual energy distribution at failure. TTS(k) at 99% = wall per restart x ln(0.01)/ln(1-p_success). Budget: at k=19 (~270k spins) a PT sweep costs ~130 ms, so 10^4 sweeps = 22 min per instance; 50 instances on 8 cores ~ 2.5 h; smaller k negligible.

**Measurable gates.**
- Fit log2 TTS(k) = beta k + c on k in {7,13,17,19} gives beta < 0.5 with R^2 > 0.9
- Per-restart success probability at k=19 >= 0.05 within 10^4 sweeps
- TTS(19) <= 1 s
- Extrapolated per-restart success at k=31 >= 0.5 (required to beat 170 ms at 0.1 s/restart)

**Kill.** beta >= 0.5, or TTS(19) > 1 s (extrapolated TTS(31) > 10^3 s), or fewer than 10 of 50 instances at k=17 reach energy 0 in 10^4 sweeps. Expected: beta in [1,1.5]; this measurement closes the annealing class for the x-only ladder.

**What a proof will require.** Theorem to prove: the penalty Hamiltonian H_k has unique ground state encoding a, spectral gap >= 1, and parallel tempering/simulated annealing with poly(k) replicas and schedule finds it in expected 2^(beta k) sweeps with beta < 1/2. Obligations: (1) encoding correctness and gap (provable now, direct check of each gadget); (2) upper bound on the mixing/hitting time of the Markov chain, which requires bounding free-energy barriers between the ground state and the ~2^k local minima induced by wrong scalar prefixes; (3) spin count ~k^3 so that polynomial prefactors do not dominate. Tools: conductance/bottleneck bounds give only lower bounds on mixing time (the kill direction); no technique gives subexponential upper bounds for SA on multiplier-type Hamiltonians, and the circulant structure only changes the coupler graph, not the frustration landscape. Hardest: (2); the plausible provable result is the negative one, exponential mixing via a bottleneck argument.

**Proof status.** heuristic-plus-experiment-only

---

## Mersenne end-around-carry ladder: exponent of CDCL on interval DLP

*id:* `sq-sat-smt-m52-1` · *angle:* `sq-sat-smt-m52` · *from:* mythos-5-2 (sat) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) Mod p = 2^31−1, x·2^j is a 31-bit rotation, so a field product is 31 rotated partial products summed by a carry-save tree with one end-around-carry fold; no modular-reduction circuit. Encode the x-only Montgomery ladder for k ∈ [0,2^t) and ask the solver for k given x(kP). Replaces the group representation (bit-level) and, for interval sub-problems, the relation walk. E[2](F_p) trivial means no bit of k is readable from torsion, so every ladder bit must be decided by search.

(b) Per field mult: 961 ANDs, ~930 full adders ≈ 13.5k clauses, 3k vars; ladder step 9 mults ≈ 120k clauses. t=16: ~1.9M clauses, 0.5M vars; t=31: 3.8M clauses. BSGS on the interval: 2^(t/2)·~0.5 µs → 0.13 ms at t=16. Constant-factor gap ≥10^5; only the exponent c in T(t)≈2^{ct} matters.

(c) Generate instances t=10,12,…,22 (random k, known), CaDiCaL/Kissat, 5 seeds each, 1 h cap; fit c by least squares on log2 T. Gate: c < 0.45 on t ≥ 14 with R² > 0.9.

(d) Kill if c ≥ 0.5 (no better than BSGS) or any t ≤ 20 instance exceeds the cap.

**Experiment.** Exponent-level. Generator: x-only Montgomery ladder over F_{2^31-1} with the end-around-carry multiplier (961 ANDs, carry-save tree, one fold) in Tseitin CNF, scalar k restricted to t bits (ladder of t steps, high bits fixed 0), inputs x(P) and x(kP) as constants, output assertion of equality; verify each instance by plugging the known k into unit propagation. Instances: t in {10,12,14,16,18,20,22}, 5 random k each, solvers CaDiCaL and Kissat default configs, 1 h cap per run, log wall time, conflicts, propagations, decisions, and the learned-clause count. Fit log2 T(t) = c t + d by least squares on t >= 14 per solver. Budget: 7 x 5 x 2 = 70 runs, worst case 70 core-h, 8 cores, <= 9 h.

**Measurable gates.**
- Fitted c < 0.45 on t >= 14 with R^2 > 0.9 for at least one solver
- All t <= 20 instances solved within 1 h
- Conflict count grows slower than 2^(0.5 t) (not just wall time, to exclude propagation-cost artefacts)

**Kill.** c >= 0.5 (no better than BSGS on the interval) or any t <= 20 instance exceeds the 1 h cap. Expected: c in [0.9, 1.1], i.e. CDCL searches the scalar essentially bit by bit.

**What a proof will require.** Theorem to prove: the CNF family Phi_t (t-step ladder, t free scalar bits) has CDCL (resolution) refutations of the k != k* instances of size 2^(c t) poly(t) with c < 1/2, found by a fixed branching/restart policy. Obligations: (1) encoding correctness and that the unique satisfying assignment exists (provable now); (2) a resolution upper bound, which would need to expose a square-root-style structure inside the circuit encoding since no generic reasoning on the ladder gives one; (3) conversely the natural provable result is a lower bound: resolution size 2^(Omega(t)) for formulas encoding iterated F_p multiplication, via width lower bounds in the style of Ben-Sasson-Wigderson applied to the multiplier subcircuits. Tools: Ben-Sasson-Wigderson width-size tradeoff, known hardness of multiplier/factoring CNFs for resolution (empirical only, no clean theorem). Hardest: (2); any such upper bound would be a new interval-DLP algorithm, and nothing in CDCL theory suggests it.

**Proof status.** heuristic-plus-experiment-only

---

## Multiplicative-subgroup factor base and polynomial-calculus degree

*id:* `sq-sat-smt-m52-6` · *angle:* `sq-sat-smt-m52` · *from:* mythos-5-2 (sat) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) p−1 = 2·3²·7·11·31·151·331; take B = H = {x : x^1386 = 1}, |H| = 1386 ≈ 1536. Membership becomes the single binomial x^1386−1, so the decomposition ideal (S_4, x_i^1386−1) has a sparse membership generator instead of ∏(x−b) with 1536 dense terms. The question is the Nullstellensatz/polynomial-calculus degree of this system: a degree bound d ≪ 1386 would give a Gröbner probe polynomial in d; x ↦ g^i turns S_4 into an exponential system over Z/1386 with a Fourier structure the dense factor base lacks. Replaces the factor base and the membership probe (one exponentiation, ~1 µs).

(b) Yield: 1386³/6/p ≈ 0.21 per probe (vs 0.28). F4 on 3 variables, degree-bounded by 1386 per variable: worst case 1386³ ≈ 2.7·10^9 monomials — brute force. Only a measured degree collapse makes it live.

(c) In Magma/Singular (or msolve), compute a Gröbner basis of (S_4(x_1,x_2,x_3,c), x_i^1386−1) for 20 random c ∈ F_p; record max degree reached and time. Gate: time < 1 s per c and reached degree < 100.

(d) Kill if median F4 time > 20 µs·1000 (i.e. 20 ms, 1000× over budget with no degree collapse) or if reached degree scales with |H| across |H| ∈ {462, 693, 1386}.

**Omitted candidates (not new or not priced):** cube-and-conquer on top scalar bits is interval splitting, strictly worse than BSGS's square root; word-level SMT (Bitwuzla/Z3) differs from lead 1 only in preprocessing and inherits its exponent; MaxSAT for elimination is moot since the mod-n linear algebra on ~1600 columns costs milliseconds and is not the charged stage.

**Experiment.** Exponent-level. Compute S4 for y^2 = x^3 - 3x + 21 over F_{2^31-1} (resultant of S3(x1,x2,t) and S3(t,x3,c) in t). For |H| in {462, 693, 1386} (all divide p-1) and 20 random c each, compute the grevlex Groebner basis of (S4(x1,x2,x3,c), x1^N-1, x2^N-1, x3^N-1) in Magma F4 (and msolve as cross-check), timeout 10 min; log wall time, the sequence of step degrees, largest Macaulay matrix dimensions, and the final basis (expect dimension of the quotient ~ 4N^3/p, i.e. a handful of points or empty). Also run the trivial baseline for the same c: enumerate (x1,x2) in H^2 and root-find the quartic S4 in x3 (~N^2 x 2 us = 4 s at N=1386), and the existing 60 us resultant probe, to anchor the budget. Budget: 60 Groebner runs x <= 10 min = 10 h worst case, 1-2 cores.

**Measurable gates.**
- Max step degree reached at N=1386 < 100
- Max step degree at N=462, 693, 1386 grows slower than linearly in N (ratio of degrees < 0.5 x ratio of N)
- Median F4 time at N=1386 < 1 s per c
- Quotient dimension matches enumeration count exactly for all 20 c (correctness)

**Kill.** Median F4 time at N=1386 > 20 ms (1000x over a 20 us budget with no degree collapse), or max step degree scales linearly with |H| across {462,693,1386}, or any run exceeds 10 min. Expected: step degree reaches ~N (the solver must effectively reduce modulo x_i^N - 1, a 1386^3-dimensional quotient), killing the lead.

**What a proof will require.** Theorem to prove: for N | p-1 with N ~ p^(1/3), the polynomial-calculus (and hence F4 step) degree of I_c = (S4(x1,x2,x3,c), x_i^N - 1) is at most d(N) = N^o(1) for all c, and the Groebner basis is computable in d(N)^O(1) field operations. Obligations: (1) correctness of V(I_c) as ordered decompositions over H (provable now); (2) Nullstellensatz degree bound for infeasible c: 1 = A S4 + sum B_i (x_i^N - 1) with deg A = N^o(1); (3) Hilbert-series analysis of the quotient F_p[x]/(x_i^N - 1) (a group algebra of (Z/N)^3, semisimple since gcd(N,p)=1) under one dense relation, i.e. understanding the Fourier transform of S4 restricted to H^3 and showing it is supported on few characters; (4) translation of degree to F4 matrix size. Tools: Fourier analysis on (Z/N)^3, effective Nullstellensatz (Kollar, too weak), polynomial-calculus degree lower bounds for mod-counting over cyclic groups (Buss-Grigoriev-Impagliazzo-Pitassi) which point to degree Omega(N). Hardest: (2)/(3); the character support of a random-looking quartic restricted to H^3 is generically full, which forces degree ~N.

**Proof status.** heuristic-plus-experiment-only

---

## Ising/QUBO of the 31-bit problem with scaling exponent measured

*id:* `sq-constraint-solver-paradigms-m52-4` · *angle:* `sq-constraint-solver-paradigms-m52` · *from:* mythos-5-2 (sat) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) Encode a=Σa_i2^i, aG=T as a penalty Hamiltonian: 31 conditional additions in affine coordinates with inversions replaced by multiplicative witnesses (z·d=1), each F_p multiplication a ~31×31 Boolean multiplier with Mersenne reduction. Ground state ⇔ solution.

(b) Per field mult ≈ 2k ancilla spins; ≈60 mults per curve add; ≈3.7M spins, ≈10⁷ couplers. SA sweep ≈ 3.7M × 10 ns ≈ 40 ms. Break-even with rho (170 ms) requires ≤ 4 sweeps; break-even with brute force (2³¹ × 40 ns ≈ 86 s) requires ≤ 2100 sweeps. Replaces: group representation and the entire relation pipeline.

(c) Build the QUBO for p ∈ {2⁷−1, 2¹³−1, 2¹⁷−1} on toy curves, run SA (dwave-neal / own code), fit log₂(sweeps-to-solution) vs bits over 20 instances each. Gate: slope ≤ 0.3 bits per bit.

(d) Kill if slope ≥ 0.5 (rho-rate) or if p=2¹⁷−1 is unsolved in 10⁴ sweeps.

**Experiment.** Exponent-level; strictly larger than lead sq-constraint-solver-paradigms-m51-3's instance at the same bit size (affine adds with inversion witnesses z d = 1 instead of x-only ladder), so share the generator and run after it. Build the penalty QUBO for p in {2^7-1, 2^13-1, 2^17-1} on toy curves of prime order: 'bits' conditional affine additions, each field multiplication as a 2^... rotation-based Mersenne multiplier with one ancilla spin per AND, inversion as a witness multiplication with product constrained to 1, scalar bits as free spins; verify energy 0 at the known scalar and gap >= 1 under single flips. Run SA (own code, also dwave-neal for cross-check) with 20 instances per size, geometric schedule, restarts until solved or 10^4 sweeps per restart with 50 restarts max; log spins, couplers, sweeps-to-solution at 99%, wall per sweep. Fit log2(sweeps-to-solution) vs bits. Budget: at 17 bits ~600k spins, 6 ms/sweep, 10^4 sweeps = 60 s/restart, 20 instances x <= 50 restarts worst case 17 h on 1 core, ~2.5 h on 8 cores.

**Measurable gates.**
- Slope of log2(sweeps-to-solution) vs bits <= 0.3 over the three sizes
- 2^13-1 solved in <= 10^3 sweeps on >= 90% of instances
- 2^17-1 solved within 10^4 sweeps on >= 50% of instances
- Extrapolated sweeps at 31 bits <= 2100 (brute-force break-even at 40 ms/sweep)

**Kill.** Slope >= 0.5 (rho rate), or 2^17-1 unsolved in 10^4 sweeps on more than 50% of instances, or lead m51-3 (the smaller x-only encoding) already measured beta >= 0.5, which implies this larger instance is killed without running.

**What a proof will require.** Theorem to prove: the penalty Hamiltonian for the affine scalar-multiplication circuit has unique ground state encoding the scalar, gap >= 1, and simulated annealing with a polynomial-length schedule reaches it in expected 2^(beta k) sweeps with beta < 1/2 (and <= 2100 sweeps at k = 31 for the constant-factor claim). Obligations: (1) gadget correctness and gap (provable now); (2) an upper bound on hitting time of the ground state, requiring control of free-energy barriers between ~2^k scalar-prefix basins, each a near-satisfying assignment of the lower ladder stages; (3) spin count ~k^3 is affordable at k = 31 (3.7M spins, 40 ms/sweep). Tools: only conductance/bottleneck lower bounds (negative direction) are available; no positive mixing-time tool exists for frustrated multiplier Hamiltonians. Hardest: (2); the provable content is the kill.

**Proof status.** heuristic-plus-experiment-only

---

## Mersenne end-around-carry CNF with a rotation-closed factor base

*id:* `sq-koblitz-families-m52-1` · *angle:* `sq-koblitz-families-m52` · *from:* mythos-5-1 (sat) · *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) p = 2^31−1 makes F_p-reduction a single end-around-carry adder, so x·y mod p costs ~960 AND + ~2k XOR in Tseitin form, with no separate modular-reduction circuit. The 31 isomorphic curves E_k: y² = x³ − 3·4^k x + 21·8^k (x ↦ 2^k x, 2 ∈ (F_p^*)², ord(2)=31) define a rotation-closed factor base F_rot = {P : some cyclic rotation of x(P) is < 2^11}, |F_rot| ≈ 2^15, so a 2-decomposition R = P₁+P₂ exists with probability ≈ |F_rot|²/2n ≈ 1/4. This replaces the membership probe and the relation search by one CNF instance per R.

(b) Per instance: 1 affine addition (4 mults, inverse as w·(x₂−x₁)=1) + 2 curve checks (4 mults) ≈ 8k AND ≈ 80k clauses, 124 free bits, smallness as OR of 31 "20-zero-run" literals (31 aux vars, 620 binary clauses). Relations needed 2^15, instances 2^17; matching 111 ms needs ~1 µs/instance, unreachable at 31 bits. The test is therefore exponent-level.

(c) Build the instance for Mersenne primes k ∈ {13,17,19,31}, window chosen so P(SAT) ≈ 1/4 each; 200 instances per k; CryptoMiniSat with and without Gauss-Jordan XOR. Measure median solve time T(k); fit T ∝ 2^{βk}. Gate: β < 1/3 (relation stage then ≤ p^{1/3}·p^β ≤ p^{2/3}) and T(31) ≤ 10 ms.

(d) Kill if β ≥ 0.5 on all four points, or T(31) > 1 s, or XOR-Gauss gives < 1.5×.

**Experiment.** Exponent-level. Note on accounting: with the window chosen so P(SAT) = 1/4, |F_rot| ~ 2^(k/2) and ~4 x 2^(k/2) instances are needed, so the relation stage costs ~p^(1/2) T(k); beating the p^(2/3) floor needs T(k) = O(2^(k/6)), beating rho needs T(k) = O(1); the gates below use beta < 1/6, not 1/3. Generator: for Mersenne k in {13,17,19,31}, curve y^2 = x^3 - 3x + 21 over F_{2^k-1} (or nearest curve with prime-order subgroup at small k), instance: unknown P1 = (x1,y1), P2 = (x2,y2) with 4k free bits, one affine addition (4 mults, inverse as w (x2-x1) = 1, end-around-carry Tseitin multipliers), equality to the given R, two curve-membership checks, smallness as OR over the k rotations of x_i of a (k - w)-zero-run literal with w set so P(SAT) ~ 1/4. Verify by plugging a planted (P1,P2) for half the instances; the other half random R. 100 instances per k; CryptoMiniSat with and without Gauss-Jordan XOR handling; cap 30 s for k <= 19, 300 s at k = 31; log median T(k), SAT fraction, conflicts. Fit T ~ 2^(beta k) on the solved sizes. Budget: <= 22 core-h, ~3 h on 8 cores.

**Measurable gates.**
- Empirical SAT fraction in [0.2, 0.3] at every k (window calibration)
- Fitted beta < 1/6 with R^2 > 0.9 over at least three sizes
- T(31) median <= 10 ms
- XOR-Gauss mode >= 1.5x faster than plain CDCL at k >= 17

**Kill.** beta >= 0.5 on all four points, or T(31) median > 1 s (or > 50% of 31-bit instances timing out at 300 s), or XOR-Gauss gives < 1.5x. Expected: beta in [0.8, 1.0]; also note that even beta = 1/6 only matches the summation floor, not the 170 ms rho baseline.

**What a proof will require.** Theorem to prove: for Mersenne p = 2^k - 1 and F_rot the rotation-closed set of ~2^(k/2) points, (a) a random R decomposes as P1 + P2 with P1, P2 in F_rot with probability >= 1/4 - o(1), and (b) the CNF deciding this has CDCL (resolution) proofs of size 2^(beta k) with beta < 1/6, plus (c) the 2^(k/2)-column sparse linear algebra and the final descent of the target cost at most p^(1/2). Obligations: (a) is a character-sum/equidistribution statement about sums of rotation-structured x-coordinates (provable with effort via Weil-type bounds on the 31 isomorphic curves); (c) is standard sparse linear algebra (provable now); (b) requires a resolution upper bound for a circuit-encoded point addition with a disjunctive smallness constraint. Tools: Weil/Bombieri bounds for (a), Wiedemann for (c), nothing for (b). Hardest: (b); the smallness condition as an OR of 31 zero-run literals is exactly the kind of disjunction that resolution handles by case split, giving a factor 31 but no exponent gain, and the multiplier core is empirically resolution-hard.

**Proof status.** heuristic-plus-experiment-only

---

## Theta lift of Cl(O_K)-characters: exact horizontal-isogeny densities (replaces the empirical relation-walk density)

*id:* `w4-theta-correspondence-2` · *angle:* `w4-theta-correspondence` · *from:* mythos-5-1 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) For χ ∈ Ĉl(O_K) (11596 characters, cyclic), θ_χ(τ)=Σ_𝔞 χ(𝔞)q^{N𝔞} is the theta lift under the dual pair (U(1)_K, SL_2), a weight-1 form of level |D_K| with coefficient r_χ(m). Siegel–Weil for this pair is the identity Σ_χ r_χ(m)χ̄(c) = #{𝔞 ⊂ O_K : N𝔞=m, [𝔞]=c}, and the χ-average is the Eisenstein coefficient Σ_{d|m}(D_K/d). So the number of degree-m horizontal isogenies E→E_c for every class c is exact, not sampled: it is the FFT over Z/11596 of the vector (r_χ(m))_χ.

(b) Stage rows: reduced forms of disc D_K: 11596 forms, < 1 s; r_χ(m) for m ≤ 10⁶ via the 78498 primes' splitting: 10⁶·log ≈ 2·10⁷ ops; FFT over Z/11596 per m: 1.2·10⁵ ops. Total < 1 min. Output: exact density ρ_c(M)= #{N𝔞≤M,[𝔞]=c}/M → 1/h · L(1,χ_D) with error term; this fixes the expected yield of any ideal-relation source at exponent level: alpha = 1/2 exactly unless the base is class-localized.

(c) Compute, for M = 10⁵, the variance over c of ρ_c(M)·h and compare to the Eisenstein prediction; gate: max_c |hρ_c(M) − L(1,χ_D)| / L(1,χ_D) ≤ 0.05, and the class of π⁻¹·(any smooth 𝔞) hits the principal class with frequency 1/h ± 2%.

(d) Kill if equidistribution holds to 5%: then no class is over-represented and the relation module cannot beat alpha = 1/2 by class localization. (Expected: holds — this is a certificate, so "kill" means it kills localization hopes.)

**Experiment.** Enumerate all O_K-ideals of norm ≤ M=10^8 (|D_K|=952669163, κ≈1.18, so ≈10^4 ideals per class) by multiplying split/ramified prime ideals; compute each class by form composition/reduction over the 11596 reduced forms; bin counts by class for the full set and for the 1536-smooth subset.

**Measurable gates.**
- max_c |N_c − μ|/μ ≤ 0.03, μ = κM/h ≈ 10^4 (3σ Poisson ≈ 3%)
- chi-square over 11596 classes within 2σ of uniform
- smooth subset: max_c relative deviation ≤ 0.05
- total runtime ≤ 10 min

**Kill.** Equidistribution within 5% on both full and smooth subsets kills class localization: yield is κ/h per class, α stays 1/2. Note the stated M=10^5 gives ~10 ideals/class (30% Poisson noise), and (π) is principal in O_K, so the π^{-1}-frequency test is vacuous.

**What a proof will require.** Theorem: #{N𝔞≤M,[𝔞]=c} = κM/h + O(M^{1/2}|D|^{1/4}) uniformly in c, κ=2πh/(w√|D|). Obligations: lattice-point count in each reduced form's ellipse (Gauss/Landau, care for large a_c) and L(1,χ_D) via class number formula. Siegel–Weil adds nothing. Hardest: uniform error; the α=1/2 conclusion is model-dependent, not a theorem.

**Proof status.** provable-now

---

## Siegel–Weil mass certificate for the quaternionic sieve at 773

*id:* `w4-theta-correspondence-3` · *angle:* `w4-theta-correspondence` · *from:* mythos-5-1 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Take B = B_{773,∞}, maximal order O_B, ternary lattice O_B⁰ (trace zero). The weight-3/2 theta series of the genus averages (Siegel–Weil) to the Cohen–Eisenstein series: Σ_{classes} θ_{L_i}/|Aut| = E_{3/2}, coefficients ∝ Hurwitz H(773·m). The m-th coefficient counts optimal embeddings of orders of discriminant −773m into O_B; at m=1232431 it counts the Cl(O_K)-torsor of supersingular images. Consequently the row-sum of any Brandt/theta kernel at norm m is forced: Σ_j B_m(i,j)=σ_1(m) for (m,773)=1; the number of weight-≤m relations per class is Eisenstein, independent of the class.

(b) Brandt matrices at 773: class number ≈ 65; B_m for m ≤ 10⁴ via Pizer: ≈ 65²·10⁴·d(m) ≈ 10⁹ ops ≈ minutes. Exponent-level conclusion: a theta-sieve relation at cost m yields ≈ σ_1(m)/65 candidates; smoothness over the sieve still follows the Dickman ρ, so alpha = 1/2 unless localized below the genus.

(c) Compute B_m (m ≤ 2000) in Sage (BrandtModule(773)); measure the empirical row-mass vs σ_1(m) and the rank growth r(m) of the relation matrix of the alive Brandt lead; gate: r(m) ≥ 1.5 × (Eisenstein-predicted rank from mass) at m = 2000.

(d) Kill if ratio ≤ 1.1: the quaternionic sieve is genus-generic and Siegel–Weil pins it to alpha = 1/2; this also retires the alive Brandt-module lead.

**Experiment.** Sage BrandtModule(773,1), h=65 (=772/12+2/3). Compute B_ℓ for primes ℓ≤2000, all B_m (m≤2000) by Hecke recursion. Verify weighted row sums equal σ_1(m); measure per-entry deviation of B_m(i,j) from the Eisenstein value σ_1(m)·w_j^{-1}/mass against the Deligne bound σ_0(m)√m; track rank of class-relation matrix in m.

**Measurable gates.**
- weighted row sums = σ_1(m) exactly for all m ≤ 2000 with (m,773)=1
- max_{i,j} |B_m(i,j) − Eisenstein value| ≤ 2σ_0(m)√m for all m ≤ 2000
- class-relation rank saturates at 65 by m ≤ 50
- runtime ≤ 30 min

**Kill.** All entries inside the Deligne envelope (expected and provable): per-class relation count σ_1(m)/65 ± 2σ_0(m)√m, ratio to Eisenstein ≤ 1.1 at m=2000. Then the sieve is genus-generic; retire this lead and the alive Brandt lead.

**What a proof will require.** Theorem: Σ_j B_m(i,j)=σ_1(m) (Eichler) and the cuspidal part of B_m is bounded by σ_0(m)√m (Eichler trace formula plus Deligne for weight-2 level-773 forms). Both are established; no new obligation. Hardest: none — and nothing here maps supersingular classes to scalars on E(F_p), so DLP relevance is absent regardless.

**Proof status.** provable-now

---

## Vertical descent: floor curves (End = Z[π]) as leaves with a canonical x₀

*id:* `w4-isogeny-volcano-4` · *angle:* `w4-isogeny-volcano` · *from:* mythos-5-1 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Conductor 3 and (D_K/3) = 1 give every crater curve 2 horizontal and 2 descending 3-edges; the 23192 floor curves are leaves with a unique rational up-edge, kernel polynomial x − x₀(b), x₀ ∈ F_p. Moreover π ≡ −1 mod 3O_K here (ψ₃ splits completely; 9 | p+1+t), so the quadratic twist of every curve in the class has full rational 3-torsion while E itself has none. Proposal: the leaf map b ↦ x₀(b) is a Cl(Z[π])-torsor-indexed subset of F_p of density ≈ 10⁻⁵; use the Vélu down-map (double pole at x₀) as a *non-interval* factor base {P : x(φ_down P) < B} whose membership is the 25 M Vélu step. Replaces: the membership probe (pole-localized chart).

(b) Membership 25 M vs 1 M for an interval; base size B unchanged; yield unchanged unless the pole-chart has α > 0.716. Net gain only if α_down − 0.716 compensates a 25× probe cost: needs α_down ≥ 0.716 + log(25)/log(p) ≈ 0.87.

(c) C harness: for E and its two floor leaves, measure m=2 pair-table hit rate under the pole chart at B ∈ {768,1536,3072} and fit the slope α_down. Gate: α_down ≥ 0.87.

(d) Kill if α_down ≤ 0.80 (the Weil-degree obstruction already predicts ≈ 0.72 for a degree-3 prefilter; this tests the pole, which that bound does not see).

**Experiment.** C harness: compute the two descending 3-isogenies φ_down of E (kernel x−x₀), define base F_pole={P: x(φ_down P)<B}; build m=2 pair-sum tables at B∈{768,1536,3072}, probe 2e6 random points per B, fit log(hits) vs log(B) to get α_down; charge the 25 M probe in wall-clock.

**Measurable gates.**
- α_down ≥ 0.87 from the 3-point fit with standard error ≤ 0.02
- pair-table hit count at B=1536 ≥ 1.4× the interval-base count (same n, same probe budget)
- charged relation-stage wall-clock < 111 ms after the 25× membership cost

**Kill.** α_down ≤ 0.80 (fit error ≤0.02), or hit count at B=1536 within 10% of the interval base: the pole adds nothing beyond a degree-3 chart, and the 25× membership cost cannot be compensated.

**What a proof will require.** Theorem: for any degree-d rational chart f, #{(P1,P2): f(x(Pi))<B, P1+P2=R} = (dB)²/(2p)·c_f+O(d²·B·p^{1/4}) uniformly in R. Obligations: fibre-product curve genus O(d²); Weil/Bombieri bound; the pole at x₀ is a removable degeneracy of the chart. Hardest: showing the pole contributes O(1) points, not a bias. Proves α_down=α, i.e. the kill.

**Proof status.** provable-with-effort

---

## Canonical lift mod p^k through the cyclic class-group isogeny cycle (constructive tool, replaces: group representation for all Z/p^k leads)

*id:* `w4-baker-elliptic-logs-3` · *angle:* `w4-baker-elliptic-logs` · *from:* mythos-5-2 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Cl(O_K) cyclic of order 11596 = 4·13·223 means a single split prime 𝔩 of small norm ℓ with class of full order generates; the ℓ-isogeny cycle through E over F_p has length 11596 and is the Gal(H/K)-orbit of Ẽ. Simultaneous Newton lifting of the whole cycle against Φ_ℓ(X,Y) (degree ℓ+1, not p+1) converges p-adically to the canonical lifts j̃_i ∈ Z_p of all 11596 curves (Couveignes–Henocq style), avoiding the Hilbert class polynomial (height ~10^5 digits).

(b) Cycle over F_p: 11596 root-findings of Φ_ℓ(j_i, Y) of degree ℓ+1 ≈ 6 (ℓ = 5 if (D/5) = 1): ≈11596 × 5 µs ≈ 60 ms. Newton step at precision p^{2^s}: 11596 × (ℓ+1)² multiplications ≈ 11596 × 36 × 0.1 µs ≈ 40 ms per step; 3 steps to p^8: <1 s. Lifting O_K-endomorphisms (the 𝔩-isogeny and its dual) to Z/p^k: Vélu over Z/p^k, ≈ℓ² ops per curve. Everything constant-factor.

(c) Experiment (one day, Sage): find ℓ with class order 11596 (test order via the volcano cycle length), lift to p², verify Serre–Tate consistency: j̃ ≠ j mod p² (naive lift is not canonical) and that the lifted ℓ-isogeny commutes with [N]-torsion lifting on 1536 points. Gate: Newton converges quadratically (residual |Φ_ℓ(j̃_i, j̃_{i+1})|_p ≤ p^{−2^s} at step s) and the Serre–Tate parameter q_0 = 1 + p·t of the naive lift has t ≠ 0.

(d) Kill: no generator ℓ < 100 (class order deficient for all small split primes), or convergence failure, or t = 0 (naive lift already canonical, making lead 4 vacuous).

**Experiment.** Sage: t²−4p = 9·952669163, so Z[π] has conductor 3; take split ℓ≠3 (5 is inert), walk the two F_p-roots of Φ_ℓ(j,Y) until the cycle closes, keep the first ℓ with cycle length exactly 11596. Then multivariate Newton on Φ_ℓ(X_i,X_{i+1})=0, i∈Z/11596, from (j_i) mod p to mod p^8, solving the cyclic-bidiagonal Jacobian each step.

**Measurable gates.**
- some split ℓ ≤ 100, ℓ ≠ 3, with ℓ-cycle length exactly 11596 (not a proper divisor); cycle walk ≤ 2 s
- Jacobian certificate: ∏∂_XΦ_ℓ − ∏∂_YΦ_ℓ around the cycle is a unit mod p
- residual valuation v_p(Φ_ℓ(j̃_i,j̃_{i+1})) ≥ 2^s for all i at step s=1,2,3; wall-clock to p^8 ≤ 60 s (one-time precomputation, zero charge on the 170.113 ms pipeline)
- j̃_E ≢ j(y²=x³−3x+21) mod p², i.e. Serre–Tate t ≠ 0 (expected, probability 1−1/p)
- Vélu over Z/p²: lifted ℓ-isogeny sends torsion lifts of 1536 base points to torsion lifts of images (implementation check only; automatic for any lift)

**Kill.** No ℓ ≤ 100 with cycle length 11596 (each split ℓ passes with probability φ(11596)/11596 ≈ 0.46, so essentially impossible), or Jacobian determinant ≡ 0 mod p, or residual valuation fails to double at any step, or t = 0 (vacates all downstream Serre–Tate leads).

**What a proof will require.** Theorem: the cyclic system Φ_ℓ(X_i,X_{i+1})=0 has a unique Z_p-solution reducing to (j_i), equal to the 11596 canonical lifts. Obligations: existence via Deuring lifting plus functoriality of horizontal isogenies under canonical lift (Serre–Tate); uniqueness via multivariate Hensel with Jacobian unit mod p (Couveignes–Henocq condition). Hardest: the Jacobian condition in general; here certified by one determinant computation.

**Proof status.** provable-now

---

## CM-congruence transfer: ρ̄_{E,n} ≅ Ind_K^Q ψ̄

*id:* `w4-eisenstein-congruences-2` · *angle:* `w4-eisenstein-congruences` · *from:* mythos-5-2 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) If f_E ≡ g (mod n) for a newform g with CM by the field K = Q(√D_K) of End(E), then E[n] ≅ Ind ψ̄ for a Hecke character ψ̄ mod n of K, and E(F_p) = E[n]^{Frob_p=1} becomes the ψ̄(π)=1 eigenline: logs in E(F_p) would be discrete logs of ψ̄-values in (O_K/𝔫)^×-type groups, i.e. a Z/n-quotient of a ray class group of K. Replaces: the group representation (E(F_p) → Hecke-character values).
(b) Constant-factor: the transfer, if it existed, is a ray-class-group DLP of the same size n, but its *existence* is testable in microseconds: a CM form has a_ℓ(g)=0 for ℓ inert in K, and |a_ℓ(E)| ≤ 2√ℓ < n, so congruence forces a_ℓ(E)=0 exactly for every inert ℓ.
(c) List primes ℓ ≤ 200, ℓ ∤ N, with (D_K/ℓ) = −1; compute a_ℓ(E) (PARI `ellap`). Gate: a_ℓ(E)=0 for all inert ℓ ≤ 200. Secondary gate (already measured): the ray class groups Cl_{(π−1)}(O) and Cl(Z+n²O) have no Z/n quotient, so even a passing primary gate has no target group.
(d) Kill: one inert ℓ with a_ℓ ≠ 0. Expected kill time < 1 s; this closes every "congruence to a CM form" variant at n permanently.

**Experiment.** Desk, then 1 s: factor t²−4p = 9·952669163 (digit sums: 9 | t²−4p, 3 ∤ cofactor); check 952669163 is odd, coprime to 3,19,23 and < n, so D_K has a prime q ∉ {2,3,19,23,n}. Then PARI ellap(E,ℓ) for all inert ℓ ≤ 200 (kronecker(D_K,ℓ) = −1); record the first ℓ with a_ℓ ≠ 0.

**Measurable gates.**
- a_ℓ(E) = 0 for every inert ℓ ≤ 200 (≈45 primes); one nonzero value fails the primary gate
- desk gate, already failing: Ind_K^Q ψ̄ restricted to inertia at a prime ramified in K contains 1⊕ε, hence is ramified, while ρ̄_{E,n} is unramified at q | D_K with q ∤ nN
- secondary: the measured ray class groups Cl_{(π−1)}(O), Cl(Z+n²O) have no Z/n quotient, so no target group exists even on a pass
- runtime ≤ 1 s

**Kill.** Any inert ℓ ≤ 200 with a_ℓ(E) ≠ 0 (|a_ℓ| ≤ 2√ℓ < n forces an exact zero under congruence); expected at the first or second inert prime. The ramification argument kills independently and unconditionally; no measurement revives the lead.

**What a proof will require.** Theorem: ρ̄_{E,n} ≇ Ind_K^Q ψ̄ for K = End(E_{F_p})⊗Q. Obligations: a prime q | D_K with q ∤ 2·3·19·23·n (arithmetic above, done); Ind of any character of G_K is ramified at q (Mackey restriction to inertia); E has good reduction at q and q ≠ n, so ρ̄_{E,n} is unramified at q (Néron–Ogg–Shafarevich). Nothing hard; a_ℓ test is redundant confirmation.

**Proof status.** provable-now

---

## Twist-exponent theorem for motivic Z/n content (unifies Bloch, K₂, Brauer, Abel–Jacobi targets)

*id:* `w4-motivic-chow-1` · *angle:* `w4-motivic-chow` · *from:* mythos-5-2 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Every étale/motivic invariant of E^m over F_p that could carry a Z/n (K₂(E)/n, Br(E×E)[n], CH^j(E^{2j−1})_hom → H¹(F_p, H^{2j−1}(Ē^{2j−1}, Z_ℓ(j))), B₂(E)[n]) is a Frobenius-coinvariant group on a Künneth piece with eigenvalue π^aπ̄^b/p^j. Since O_K/n = F_n×F_n with π ↦ (1,p), the piece has Z/n iff p^e ≡ 1 mod n for some e = a−j or b−j, i.e. iff k := ord_n(p) divides some e ≤ j−1. So the minimal motivic transfer target of E(F_p) not equal to E(F_p) itself is codimension-(k+1) cycles on E^{2k+1}, and it is the Frey–Rück/Tate target in disguise. Replaces: group representation (would give a new transfer target).

(b) Rows: compute k = ord_n(p): one factorization of n−1 = 4·536871909 plus ≤ 40 modular exponentiations, < 1 ms. If k ≤ 6: transfer to F_{p^k}^* of ≤ 186 bits, index calculus there ≪ 2^31 ops; realizing the cycle-level map costs O(k) tame-symbol evaluations ≈ k·300 ns per point. If k > 12: F_{p^k} exceeds 372 bits, any transfer costs ≥ L_{p^k}(1/3) ≫ √n·300 ns ≈ 14 ms.

(c) Experiment: factor n−1 (PARI), compute k exactly; confirm on the D = −43, p = 4703 model that Br(E×E)[ℓ] and K₂(E)/ℓ vanish iff ord_ℓ(p) > 2 by computing H¹(F_p, H²(Ē×Ē, μ_ℓ)) coinvariants from π explicitly (minutes). Gate: k ≤ 12.

(d) Kill: k > 12 (expected for a random prime-order n; this single number closes leads 2, 4 and 5's "extra torsion" branches simultaneously).

**Experiment.** PARI: factor n-1 = 4*536871909, compute k = ord_n(p) by modular exponentiation over divisors (< 1 ms). On D=-43, p=4703 model: for each prime l <= 50, compute Frobenius coinvariants of H^2(E x E, mu_l) via pi acting on O_K/l tensor Kunneth pieces; compare with ord_l(p) <= 2 prediction.

**Measurable gates.**
- k = ord_n(p) <= 12 (transfer field <= 372 bits)
- analogue: coinvariant nonzero iff ord_l(p) in {1,2}, 0 mismatches over all l <= 50
- if k <= 6: tame-symbol transfer per point <= k*300 ns, total < 170.113 ms charged

**Kill.** k > 12; then any transfer field has >= 372 bits and L_{p^k}(1/3) exceeds sqrt(n)*300 ns ~ 14 ms by orders of magnitude; the lead and the extra-torsion branches die on this single number.

**What a proof will require.** Theorem: for E/F_p ordinary with End = O_K, Frobenius-coinvariant Z/n in any Kunneth piece of H^*(E^m) occurs iff p^e = 1 mod n for some e <= j-1, i.e. k | e. Obligations: Kunneth decomposition, eigenvalues pi^a pibar^b (Weil), O_K/n = F_n x F_n splitting. Hardest: identifying K_2(E)/n, Br[n], CH^j_hom with these coinvariants (Hochschild-Serre, Tate, Kato-Saito).

**Proof status.** provable-with-effort

---

## Somekawa symbol {P,Q}_{E,E} and the Mackey-norm certificate

*id:* `w4-motivic-chow-4` · *angle:* `w4-motivic-chow` · *from:* mythos-5-2 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) The Somekawa K-group K(F_p; E, E) equals the Albanese kernel T(E×E) = 0 (finite base field), so every bilinear symbol {P, Q} is a sum Σ_x ord_x(f)·N_{k(x)/F_p}{g₁(x), g₂(x)} over closed points x of an auxiliary curve C with g₁,g₂: C → E. A triviality certificate is a decomposition of the pair (P,Q) through points of degree d with norm (trace) maps — the trace of a degree-d point is a relation of length d in E(F_{p^d}) projected to E(F_p). Replaces: descent (decomposer).

(b) A degree-d point on C contributes d conjugate points whose trace lies in E(F_p); smoothness requires the trace to be F-supported, probability B/p per trace but d field-extension operations each ≈ d²·5 ns; expected cost per relation ≈ (p/B)·d³·5 ns ≈ 7·10⁶·d³ ns — for d = 2 already 5.6·10⁷ ns vs 7·10⁴ ns for the line walk.

(c) Experiment: on E/F_{p²}, take 10⁵ random points R, compute Tr(R) = R + R^φ (≈ 2 µs each), test F-membership of the trace by the existing probe; measure hit rate. Gate: hit rate > 10·(B/p) = 7·10⁻⁶ (trace images concentrating on F).

(d) Kill: hit rate within 2× of B/p (trace is equidistributed; the symbol certificate is a strictly more expensive relation walk).

**Experiment.** Exponent-level claim (would replace the decomposer). Build E over F_{p^2} = F_p[t]/(t^2 + 1) (p = 3 mod 4), sample 10^7 uniform points R in E(F_{p^2}) by random x and square-root test, compute Tr(R) = R + R^phi with phi = conjugation (one Frobenius at ~0 cost, one affine add in F_{p^2} ~ 300 ns), and feed x(Tr(R)) to the existing F-membership probe (hash of x over the B = 1536 base). Log: number of trials, number of F-hits, ns per trace, ns per probe, and the empirical distribution of x(Tr(R)) mod 2^12 (chi-square vs uniform, 4096 bins). Also log the hit count for the comparison stream of 10^7 uniform points of E(F_p) drawn directly. Budget: ~10^7 x (2 us + 0.1 us) = 21 s of compute, half a day with harness; 10^5 trials (as in the lead) is too few, since the null expectation is 10^5 x B/p = 0.07 hits.

**Measurable gates.**
- F-hits >= 70 in 10^7 traces (10x B/p = 7.15e-6; null expectation is 7.15 hits, Poisson 3-sigma upper is ~16)
- chi-square of x(Tr(R)) mod 4096 above the 99.9% quantile of chi^2_{4095} (~4300), i.e. visible non-uniformity
- amortized ns per candidate relation <= 7e4 ns (the line walk's cost per relation)

**Kill.** F-hits <= 16 in 10^7 traces (within 2x of B/p at 3 sigma) OR chi-square of x(Tr(R)) mod 4096 within 2 sigma of 4095; then the trace image is equidistributed and the degree-2 symbol certificate costs (p/B)*d^3*5 ns = 5.6e7 ns per relation, 800x the line walk.

**What a proof will require.** Statement to prove (it proves the kill, not the lead): Tr: E(F_{p^d}) -> E(F_p), R -> sum of Galois conjugates, is a surjective group homomorphism with all fibers of size #E(F_{p^d})/n, hence Tr of a uniform point of E(F_{p^d}) is exactly uniform on E(F_p), and the hit rate is exactly B/n = 7.15e-7 for every d. Obligations: (i) Tr is a homomorphism commuting with Frobenius (trivial); (ii) surjectivity: Tr restricted to E(F_p) is multiplication by d, which is bijective because gcd(d, n) = 1 for every d < n (n prime, n > 2^31); (iii) fiber count by Lagrange. Tools: elementary group theory; Hasse for #E(F_{p^d}). Second statement: any decomposition of the Somekawa symbol {P,Q} through degree-d points contributes to the F_p-relation module only through Tr, so the certificate's relation yield is bounded by that of uniform sampling; obligation: the Milnor-type presentation of K(F_p; E, E) (Somekawa/Raskind-Spiess) with trace from degree-d points, carried by the projection formula for Mackey functors. Hardest: nothing hard; the result is a provable kill. If the experiment somehow shows concentration, the error must be in uniform sampling of E(F_{p^2}), not in the theorem.

**Proof status.** provable-now

---

## Norm-coherent ideal walk in Cl_{𝔫^m}: the Artin map is downstream of the log

*id:* `w4-iwasawa-towers-3` · *angle:* `w4-iwasawa-towers` · *from:* mythos-5-1 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) The transfer E[𝔫] → tower is P = [a]P_0 ↦ σ_a ∈ Gal(K(𝔫)/K) ≅ (O_K/𝔫)^*/±1 ≅ F_n^*/±1; the control statement: Gal(K(𝔫^∞)/K(𝔫)) ≅ 1+𝔫O_𝔫 ≅ Z_n with Ẽ[𝔫^∞] ≅ O_𝔫 the rank-one Λ-module, char ideal (γ − (1+ν)). A norm-coherent sequence (𝔞_m) encodes ψ(𝔞) = λ_𝔞 mod 𝔫^m ∈ F_n^* — multiplicative data; the additive F_n appears only at layer 2 (lead 1). Computing σ_a from P is the DLP itself.

(b) Ideal composition for |D| ≈ 9.5·10⁸ (31-bit forms): NUCOMP ≥ 300 ns, PARI qfbcomp ≈ 1.5 µs; batched affine point add on M31 ≈ 35 ns. Ideal ops are 10–40× dearer, and act on 11596 curves, not on Z/n.

(c) PARI: bnrinit(K, 𝔫²) → confirm order h·n(n−1)/2 with Z/n-part exactly (1+𝔫)/(1+𝔫²); time 10⁶ qfbcomp+qfbred vs 10⁶ point adds. Gate: a Z/n-valued homomorphism E(F_p) → Cl_{𝔫^m} computable in < 35 ns·√n, or ideal op ≤ point op.

(d) Kill: both gates fail (expected); then every ideal-tower mechanism is formally subordinate to lead 1.

**Experiment.** Exponent-level claim (ideal walk in Cl_{𝔫^m} replacing the point walk), expected dead on both gates. PARI/GP: K = Q(sqrt(D)) for the real curve (D = t^2 - 4p, h = 11596), 𝔫 = (pi - 1) of norm n = 2147487637; bnrinit(bnf, 𝔫^2, 1) and read bnr.cyc; confirm |Cl_{𝔫^2}| = h*n*(n-1)/2 and that the n-part is exactly one Z/n factor (the (1+𝔫)/(1+𝔫^2) layer). Timing: 10^6 qfbcomp + qfbred on reduced forms of discriminant D (31-bit coefficients) in PARI, and separately a C NUCOMP implementation if available, versus 10^6 batched affine point adds on M31 in the existing harness. Also attempt to write down any Z/n-valued homomorphism E(F_p) -> Cl_{𝔫^2} and measure its cost per evaluation. Log: group structure, ns per ideal op (median), ns per point op, and the cost of the homomorphism attempt. Budget: bnrinit at modulus of norm 2^62 may take minutes to an hour; timing loops are seconds; under half a day.

**Measurable gates.**
- a Z/n-valued homomorphism E(F_p) -> Cl_{𝔫^m} evaluable in < 35 ns * sqrt(n) = 1.62 ms per point without a prior log
- ideal composition + reduction <= 35 ns (equal to one batched point add)
- bnr.cyc shows the predicted structure h*n*(n-1)/2 with exactly one factor divisible by n

**Kill.** both cost gates fail: ideal op >= 300 ns (NUCOMP) and >= 10x a point add, and every candidate homomorphism to the Z/n-layer requires the log (expected by the proof below); then every ideal-tower mechanism is formally subordinate to the Frobenius-order lead and inherits its kill.

**What a proof will require.** Statement (provable now): every group homomorphism E(F_p) -> Z/n is of the form P -> c*log_G(P) for a fixed c in Z/n (Hom(Z/n, Z/n) = Z/n), so any nontrivial Z/n-valued homomorphism out of E(F_p) - in particular the composite E(F_p) -> Cl_{𝔫^2} -> (1+𝔫)/(1+𝔫^2) - is a DLP oracle, and computing it costs at least the generic sqrt(n) in Shoup's model; moreover the Artin-map transfer P = [a]P_0 -> sigma_a lands in the multiplicative F_n^*/{+-1}, which gives a in F_n only after a second DLP in a group of order (n-1)/2. Obligations: (i) Hom computation - trivial; (ii) Shoup's bound for E(F_p) - known; (iii) structure of Gal(K(𝔫^infty)/K(𝔫)) = 1 + 𝔫 O_𝔫 = Z_n and of E~[𝔫^infty] as rank-one Lambda-module with characteristic ideal (gamma - (1+nu)) - standard CM Iwasawa theory (de Shalit), provable with effort but irrelevant to cost. Hardest: nothing; the lead is a provable kill. The only honest residue is the measurement of ideal-op versus point-op cost, which is a constant-factor fact (10-40x) and cannot flip the exponent.

**Proof status.** provable-now

---

## Embedding-number coverage law with Vélu pricing (reduced-form minima)

*id:* `w4-optimal-embeddings-2` · *angle:* `w4-optimal-embeddings` · *from:* mythos-5-1 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) For squarefree N the number of F_p-rational cyclic N-isogenies from E equals the local optimal-embedding count ∏_{ℓ|N}(1+(D_K/ℓ)) = r_{D}(N), the number of ideals of norm N; the class reached by an ideal of norm N is [𝔞] iff Q_𝔞 represents N. Hence the fraction of the 11596-torsor reachable by one isogeny of degree ≤ M equals #{reduced forms (a,b,c) of disc D_K with a ≤ M}/h, and the per-class multiplicity at degree m is r_{[𝔞]}(m) = (1/h)Σ_χ χ̄(𝔞)a_χ(m), a_χ the weight-1 theta eigenvalues. This is the exact coverage law for any torsor view source; it replaces the relation walk's step distribution with a computed one.

(b) Per view (point evaluation, kernel precomputed per curve): Vélu ≈ 3a mults ≈ 15a ns; budget 72 µs/relation ⇒ a ≤ ~4000. √élu Õ(√a) only wins at a ≳ 10⁴ (≈ 0.3–0.5 ms), outside budget. Expected reach: Σ_{a≤M} ρ(a) ≈ c·M with c ∈ [0.5,2], i.e. 2000–8000 of 11596 classes at M = 4000.

(c) Enumerate all reduced forms of D_K = −952669163 (a ≤ √(|D|/3) ≈ 17822, solve b² ≡ D mod 4a): < 1 minute. Histogram a. Gate: reach(4000) ≥ 0.40 and the empirical c within 20% of Σ_{a≤M}ρ(a)/M (the law is exact, so this tests the enumeration, not the law). Then time one Vélu evaluation at a = 1000, 2000, 4000 in C: gate ≤ 15a ns.

(d) Kill: reach(4000) < 0.15, or Vélu point-evaluation > 30a ns; then full-torsor views are unaffordable and the Cl-equivariant and multi-view leads must restrict to the reachable subset.

**Experiment.** PARI/C: enumerate all reduced forms (a,b,c) of D_K=−952669163 (a≤17822, solve b²≡D mod 4a); verify count=11596; histogram a; compute reach(M)=#{a≤M}/11596 for M=1000,2000,4000. Then time Vélu point evaluation with precomputed kernel at a=1000,2000,4000 in C on E.

**Measurable gates.**
- reduced-form count exactly 11596
- reach(4000) ≥ 0.40 and reach(M)/M within 20% of Σ_{a≤M}ρ(a)/M
- Vélu point evaluation ≤ 15a ns at a=1000,2000,4000 (≤ 60 µs at 4000)
- per-view cost ≤ 72 µs

**Kill.** reach(4000) < 0.15, or Vélu point evaluation > 30a ns (>120 µs at a=4000); then full-torsor views are unaffordable and later leads restrict to the reachable subset.

**What a proof will require.** Theorem: for End(E)=O_K, gcd(N,p)=1, F_p-rational cyclic N-isogenies from E biject with invertible O_K-ideals of norm N, target class [𝔞]; minimal degree reaching [𝔞] equals a of its reduced form. Tools: Deuring/Waterhouse, Kohel (horizontal steps), Gauss reduction. Hardest obligation: non-squarefree N (count ideals, not ∏(1+χ)). Vélu cost is empirical only.

**Proof status.** provable-now

---

## Cyclic-generator single-kernel traversal of the torsor

*id:* `w4-optimal-embeddings-3` · *angle:* `w4-optimal-embeddings` · *from:* mythos-5-1 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Cl(O_K) ≅ Z/11596 is cyclic, so one split prime ℓ whose prime 𝔩 has order 11596 traverses the entire torsor as an 11596-cycle E → E^{𝔩} → E^{𝔩²} → … with the *same* kernel degree ℓ at every step; Eichler's count (1+(D/ℓ)) = 2 says exactly two horizontal steps exist, and the composite over a full cycle is the endomorphism α with (α) = 𝔩^{11596}, acting on E(F_p) by the scalar α mod 𝔫 ≡ (u+v) if α = u+vπ. This replaces random-prime stepping by a deterministic cycle with constant step cost, and supplies a free scalar certificate.

(b) Per step: kernel polynomial degree (ℓ−1)/2, Vélu evaluation ≈ 15ℓ ns; ℓ ≤ 50 ⇒ ≤ 0.75 µs per point-view; full traversal of a point ≈ 11596 × 0.75 µs ≈ 9 ms; kernel precomputation per curve ≈ ℓ·log p mults ≈ 5 µs × 11596 ≈ 60 ms one-time.

(c) PARI: among split ℓ < 200 find the smallest with qfb order exactly 11596 (success probability per split ℓ ≈ φ(11596)/11596 ≈ 0.46). Sage: run the 11596-step chain on E, confirm return to E (j-invariant and F_p-isomorphism), compute α by bnfisprincipal (≈ 11596·log₂ℓ/2 ≈ 2·10⁴ bits), check φ^{11596}(P) = (α mod n)·P for 5 random P. Gate: generator ℓ ≤ 50; measured step ≤ 1 µs; scalar certificate exact.

(d) Kill: no generator below 200, or the cycle fails to close with the predicted scalar (would indicate an undetected non-maximal End or a wrong class group).

**Experiment.** PARI: quadclassunit(D_K); for split ℓ<200 compute order of qfbprimeform(D_K,ℓ); take smallest with order 11596. Sage: orient 𝔩 by Frobenius eigenvalue on kernel, run 11596 Vélu steps, confirm F_p-isomorphic return to E, compute α via bnfisprincipal(𝔩^11596), check φ^11596(P)=((u+v) mod n)·P for 5 random P.

**Measurable gates.**
- generator ℓ ≤ 50 found
- chain closes at step 11596 exactly (same j, F_p-isomorphic), not earlier
- scalar certificate exact up to sign on 5/5 points
- measured step ≤ 1 µs; full traversal ≤ 12 ms; kernel precomputation ≤ 100 ms one-time

**Kill.** No generator below ℓ=200 (probability ≈0.54^20), or chain fails to close at step 11596, or closes with scalar ≠ ±(u+v) mod n — indicates non-maximal End or wrong class number.

**What a proof will require.** Theorem: for split ℓ with [𝔩] of order h=11596, the consistently-oriented 𝔩-isogeny chain returns to E after h steps and composes to [α], (α)=𝔩^h, acting on E(F_p) as (u+v) mod n (π≡1 there), up to ±1. Tools: Deuring/Waterhouse free transitive action, Kohel orientation via Frobenius eigenvalue mod ℓ, j≠0,1728 twist argument. Hardest: consistent orientation per step. Certificate relates P to itself; no dlog relation.

**Proof status.** provable-now

---

## Dead-mode spectrum of the Hecke circulant T_ℓ

*id:* `w4-optimal-embeddings-4` · *angle:* `w4-optimal-embeddings` · *from:* mythos-5-1 (wave4) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) On the cyclic torsor, T_ℓ = [𝔩] + [𝔩̄] is a circulant with eigenvalues a_χ(ℓ) = χ(𝔩) + χ(𝔩)⁻¹ = 2cos(2πkθ_ℓ/11596), θ_ℓ the discrete log of [𝔩] in Cl. The eigenvalue vanishes iff χ(𝔩)² = −1, possible because 4 | 11596: exactly the characters with k·θ_ℓ ≡ ±2899 (mod 11596). Any Hecke-FFT or equivariant elimination keyed on T_ℓ is singular on precisely these modes; the fix is a second prime ℓ' with θ_{ℓ'}/θ_ℓ not ≡ ±1 (mod 4) on those modes. This is an exact rank certificate for the elimination stage, replacing a Gaussian-elimination rank test (cost ~B³) by a 11596-term spectral test.

(b) Cost: computing θ_ℓ for ~20 split primes by qfb discrete log in Z/11596 (BSGS, ~10⁴ ops), then 11596 cosines per prime: < 1 ms total. Elimination saving: equivariant blocks of size B/11596 — only meaningful if B is raised to ≥ 11596 views, i.e. the factor base becomes torsor-indexed (B_eff = 1536 × views).

(c) Compute θ_ℓ for the 20 smallest split primes; list the dead-mode sets Z_ℓ = {k : a_χ_k(ℓ) = 0} (predicted size: 2 if θ_ℓ odd... exact count = #{k: kθ_ℓ ≡ ±2899}, i.e. 2·gcd(θ_ℓ,11596) or 0). Gate: ∩_{ℓ∈S} Z_ℓ = ∅ for some 2-element S; and a direct check that the circulant of T_ℓ built from the actual Vélu walk (Lead 3 infrastructure) has numerical rank 11596 − |Z_ℓ| over Q.

(d) Kill: measured rank deficiency differs from |Z_ℓ| (walk is not the predicted circulant ⇒ torsor model wrong), or no 2-prime set clears the dead modes below ℓ = 200.

**Why four, not six.** Lead 1's lemma is the structural reason: on E(F_p) itself every Eichler/Atkin–Lehner element collapses to a scalar, and every construction functorial in P (point-dependent quotients, Hom-basis two-component charts, elliptic-unit cocycles) collapses with it—I priced each and killed it before writing. The surviving quaternionic content is torsor-level: coverage (2), traversal (3), spectrum (4), plus the one extension-field escape (1). The level-n Eichler shadow at q ≡ −1 (mod n) is real but is the alive ray-class-field transfer under another name, so I do not list it.

**Experiment.** PARI: fix generator g of Cl(O_K); for the 20 smallest split ℓ compute θ_ℓ=log_g[𝔩] (BSGS in Z/11596), parity of θ_ℓ, and Z_ℓ={k: kθ_ℓ≡±2899 mod 11596}. Using Lead 3's enumerated torsor, verify each curve's two ℓ-neighbours sit at positions ±θ_ℓ; compute rank of T_ℓ mod a 61-bit prime (FLINT nmod_mat).

**Measurable gates.**
- |Z_ℓ| = 2·gcd(θ_ℓ,11596) if θ_ℓ odd, 0 if even, for all 20 primes
- some ℓ<200 has θ_ℓ even (Z_ℓ=∅ alone) or a 2-set with empty intersection
- measured rank of T_ℓ = 11596 − |Z_ℓ|
- spectral test < 1 ms; block elimination gain ≥ (B_eff/11596)² only realized if B_eff ≥ 11596

**Kill.** Measured rank deficiency ≠ |Z_ℓ| or any neighbour not at ±θ_ℓ (Cayley/torsor model wrong), or no dead-mode-free set below ℓ=200; also dead if B_eff stays 1536, since no equivariant block structure exists to exploit.

**What a proof will require.** Theorem: on C[X], X a torsor for cyclic Cl of order h, T_ℓ=[𝔩]+[𝔩̄] has eigenvalues 2cos(2πkθ_ℓ/h); kernel dimension 2·gcd(θ_ℓ,h) if θ_ℓ odd and 4|h, else 0. Tools: regular representation, character orthogonality; Deuring correspondence identifies the F_p ℓ-isogeny graph with the Cayley graph (all vertices maximal order, only horizontal steps). Hardest: none substantive — elementary.

**Proof status.** provable-now

---

## Determinantal Prym with forced splitting (Compositio 2008 + Frey–Kani)

*id:* `br-bruin-hyperelliptic-m51-1` · *angle:* `br-bruin-hyperelliptic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Bruin writes Prym(D/C) = Jac(F), F: y² = −det(M₁+2xM₂+x²M₃). Choose the pencil so the Prym is non-simple: Jac(F) ≅ (E×E′)/Γ with Γ the graph of an anti-isometry E[2]→E′[2] (both have Frobenius of order 3 on 2-torsion, so a rational Γ exists even though E[2](F_p)=0). Transfer ψ: E→Jac(F), P↦[(P,0)]; replaces the group representation. ψ is injective on E[n] since gcd(n,2)=1, and ψ(E)·Θ_F = 2.

(b) F_p mul ≈2 ns, E op ≈150 ns, genus-2 Jac op ≈350 ns, rho on E ≈5.8·10⁴ ops ≈9 ms. In Jac(F)(F_p) (~2⁶²): degree-1 factor base p/2 ≈2³⁰, relations: 1 Legendre test per divisor (no summation polynomial), smooth prob 1/2; GTTD double-large-prime Õ(p^{4/3}) ≈2^{41.3} ops ≈7.5 core-days. Exponent loss 10⁸ versus rho; also above the p^{2/3}≈2^{20.7} summation floor.

(c) Build F from (E,E′) via the Howe–Leprévost–Poonen gluing formulas (E′ chosen with x³-cubic having the same splitting field); compute L_F(T) by baby-step/Cantor. Gate: L_F = L_E·L_E′ and ψ(nP)=0 for 100 random P. Sage, <2 h.

(d) Kill if (as predicted) the only factor-base divisors on ψ(E) are the 2 points of ψ(E)∩F: then no relation involves E-data below the p^{4/3} cost.

**Experiment.** Sage: pick E' with cubic sharing the splitting field of x³−3x+21; glue (E,E') via Howe–Leprévost–Poonen to genus-2 F over F_p; compute L_F(T) by Cantor BSGS; implement ψ in Mumford coordinates; iterate all 2³¹ points P of E(F_p), count ψ(P) with deg u ≤ 1 (≈1 µs each, ≈40 min).

**Measurable gates.**
- L_F(T) = L_E(T)·L_E'(T) exactly, #Jac(F)(F_p) ≈ 2^62
- ψ(nP) = 0 for 100 random P; ψ(P)≠0 for P≠0
- ψ op ≤ 500 ns (vs 150 ns E op)
- count of degree-1 divisors on ψ(E) ≥ B = 1536 required to proceed

**Kill.** Count of P with deg u(ψ(P)) ≤ 1 is ≤ 4 (prediction: exactly 2 = ψ(E)·Θ_F); then E-data enters relations only through 2 factor-base elements and cost is GTTD Õ(p^{4/3}) ≈ 2^{41.3} ops ≈ 7.5 core-days, 10⁸× the 9 ms rho.

**What a proof will require.** Theorem: Jac(F) ≅ (E×E')/Γ with Γ rational anti-isometry (Frey–Kani, Frobenius order 3 on E[2]); ψ(E)·Θ_F = 2 in NS, so #(ψ(E)∩AJ(F)) = 2. Tools: HLP gluing identities, Néron–Severi intersection theory, Frey–Kani. Hardest: turning the intersection count into an index-calculus lower bound requires a formal relation-model (GTTD framework).

**Proof status.** provable-now

---

## Prym-pushforward of Diem lines on the involution quartic C: y⁴ = f(x,z)

*id:* `br-bruin-quartic-m51-1` · *angle:* `br-bruin-quartic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Put E in quartic model v² = f(x,z) (Bruin–Lewis's "quartic with rational bitangent" setting arises as follows): C: y⁴ = f(x,z) is a smooth plane quartic with σ: y↦−y, C/σ = E, Jac(C) ~ E × Prym. For any line L, K_C = π*K_E + R with deg R = 4, so π_*(L·C) ≡ c, a fixed degree-4 class: every line gives a free 4-point relation P₁+P₂+P₃+P₄ = c on E with no summation polynomial. Lines through two factor-base lifts leave a residual quadratic in the line parameter.

(b) Per line: deflate quartic by two known roots, one sqrt (p ≡ 3 mod 4: exponent (p+1)/4, ≈47 Mersenne mults) + 2 FB lookups ≈ 0.4 μs. Relation probability per line (B/p)² = 5.1×10⁻¹³ vs Semaev-2 B²/2p = 5.5×10⁻⁴; ratio 2/p ≈ 10⁻⁹. Cost per relation 0.4 μs / 5.1×10⁻¹³ ≈ 7.8×10⁵ s vs 0.111 s charged. Full pair sweep: B² = 2.36×10⁶ lines ≈ 1 s, expected relations B⁴/p² = 1.2×10⁻⁶. Exponent level: B⁴/p² ≥ B forces B ≥ p^{2/3} ≈ 1.7×10⁶, trials B² ≈ 2.8×10¹² (≈13 core-days) — sits exactly on the Ω(p^{2/3}) floor, never below it. Riemann–Roch: for e ≥ 2, h⁰(C, eK) = 4e−2, so every complete linear system on a genus-3 curve has residual ≥ g−1 = 2; lines are optimal, and no syzygetic/Steiner-structured family (conics r=3, cubics r=3, …) is denser.

(c) Scaled test at p' = 8191, random E', B' = 1536 lifted to C': sweep all unordered FB pairs (1.18×10⁶ lines), count 4-in-FB lines; prediction (B'²/2)(B'/p')² ≈ 4.1×10⁴. Gate: observed/predicted = c with 0.8 ≤ c ≤ 1.2, and every relation verified against known logs.

(d) Kill: c < 10 (i.e. no hidden σ/bitangent enhancement of an order of magnitude). Prediction: c ≈ 1; dead at both constant and exponent level.

**Experiment.** C code at p'=8191: random E' in quartic model v²=f(x,z), C': y⁴=f, all logs on E' by table; lift B'=1536 FB points to C'; for all 1.18×10⁶ unordered FB pairs form the line, deflate quartic by two known roots, solve residual quadratic, FB lookup; count 4-in-FB lines; verify each relation π_*(L·C)=c against logs. Under 1 h.

**Measurable gates.**
- observed/predicted = c with 0.8 ≤ c ≤ 1.2 (predicted 4.1×10⁴ lines)
- 100% of found relations verify against known logs with the fixed class c
- per-line cost ≤ 0.4 µs at p = 2³¹−1 (one (p+1)/4 sqrt ≈ 47 Mersenne mults)
- 10⁴ bitangent/syzygetic-structured lines show no rate above (B/p)² by > 2×

**Kill.** c < 10: relation probability (B/p)² ≈ 5.1×10⁻¹³ confirmed, cost per relation ≈ 7.8×10⁵ s vs 0.111 s charged (10⁹× ratio 2/p), and B ≥ p^{2/3} ≈ 1.7×10⁶ forced — dead at constant and exponent level, exactly on the Ω(p^{2/3}) floor.

**What a proof will require.** Theorem: K_C = R (deg 4, Riemann–Hurwitz for π: C→E), so π_*(L·C) ≡ c fixed in Pic⁴(E); #{lines through an FB pair with both residual points in FB} = (B²/2)(B/p)²(1+O(p^{−1/2})) by Weil equidistribution on the residual-quadratic pencil; h⁰(eK) = 4e−2 gives residual ≥ 2 for every complete linear system. Hardest: extending to all curve families to prove the p^{2/3} floor — heuristic beyond lines.

**Proof status.** provable-now

---

## Fake-Selmer bucketing on a bielliptic 2-cover (Bruin–Stoll 2009)

*id:* `br-bruin-elliptic-m52-1` · *angle:* `br-bruin-elliptic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

**(a)** The fake 2-Selmer map of Bruin–Stoll sends a point of C: y²=f(x) to x−θ ∈ L\*/(L\*²k\*), L=k[x]/(f); over F_p it is a locally constant map C(F_p)→F_2^{m−1}, m = number of irreducible factors of f. Take C: y²=x⁶−3x²+21 with φ:(x,y)↦(x²,y) a degree-2 map C→E (Jac(C) ~ E×E′ with E′: v²=u(u³−3u+21)·… the twisted complement). Replaces: the membership probe, as a pre-filter. Structural caveat stated once for all leads: any descent invariant is a homomorphism on Jac(C)(F_p)/ℓ, and pushing forward along φ lands in E(F_p)/ℓ = 0 for every ℓ≠n (n prime, 2∤n, 3∤n); so every Bruin label restricted to E(F_p) is constant, and only *non-homomorphic* information (labels on lifts c∈φ⁻¹(P)) can survive.
**(b)** Label: one norm to a cubic factor + one Jacobi symbol, ≈150 ns; m≤2 so ≤1 bit per lift; a lift costs one square root (≈1.2 µs). To matter it must correlate with "R decomposes over B", which costs the pipeline ≈12 µs per candidate (111 ms / (1536·6)).
**(c)** Factor x⁶−3x²+21 over F_p (seconds). Sample 10⁴ random R∈E(F_p) with lifts; record label and the pipeline's decomposition verdict; compute mutual information. Gate: MI ≥ 0.05 bit (≥3 % fewer S₄ solves).
**(d)** Kill: m=1 (label constant), or MI < 0.01 bit at 10⁴ samples. Expected: kill.

**Experiment.** Factor x^6-3x^2+21 over F_p (Sage, seconds) to get m. If m >= 2: sample 10^4 random R in E(F_p) having F_p-rational lifts (x^2=x_R, y=y_R, one sqrt each), compute fake-Selmer label (norm to cubic factor, Jacobi symbol), run the pipeline's B-decomposition, tabulate 2x2 contingency, mutual information with bootstrap sigma.

**Measurable gates.**
- m >= 2 so label is non-constant
- MI >= 0.05 bit at >= 3 sigma (bootstrap, 10^4 samples)
- projected S_4-call reduction >= 3% (>= 3.3 ms of the 111 ms descent share)
- lift + label cost <= 1.5 us per candidate

**Kill.** m = 1 (constant label), or MI < 0.01 bit at 10^4 samples (finite-sample noise floor ~ 1/(2*10^4*ln 2) ~ 7e-5 bit; use 3-sigma bootstrap).

**What a proof will require.** Statement 1: label composed with phi is constant on E(F_p): homomorphism to Jac(C)(F_p)/2 plus E(F_p)/2 = 0 (Lang, n odd) - provable now. Statement 2 (the real kill): Jacobi symbol of lift coordinates is asymptotically independent of B-smoothness of R; needs equidistribution of B-smooth points in quadratic-character cosets, which no current tool gives beyond heuristics. Hardest: Statement 2.

**Proof status.** heuristic-plus-experiment-only

---

## Bielliptic quartic over E and the residual-degree theorem

*id:* `br-bruin-quartic-m52-1` · *angle:* `br-bruin-quartic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Import the Bruin–Lewis bitangent model (Two-cover descent on plane quartics with rational bitangents, 2020) and Bruin's bielliptic genus-3 Prym setup (Compositio 2008): C: z⁴ + z²Q₂(x,y) + Q₄(x,y) = 0, σ: z↦−z, C/σ = E: w² + wQ₂ + Q₄ = 0 with Q₂² − 4Q₄ a quartic model of our E (Q₂ is a free 3-parameter choice). Lines in P² give P+Q+R+S ∼ K_C; π_* projects J(C) → E, killing the (1,2)-polarized Prym. Proposed replacement: the relation walk (lines through FB pairs on C instead of on the cubic).

(b) Lemma: a nonspecial linear system on a genus-g curve has residual degree g; the canonical system of a quartic has residual 2; the cubic model of E has residual 1. So any quartic-derived family has success probability (B/p)² = 5.1·10⁻¹³ per test versus B/p = 7.2·10⁻⁷. Rows: residual quadratic on the line ≈100 ns; Legendre ≈100 ns; sqrt (p≡3 mod 4) ≈200 ns; two lookups ≈40 ns; total ≈450 ns/pair × 1.18·10⁶ pairs ≈ 0.53 s per pass for B⁴/p² ≈ 1.2·10⁻⁶ expected relations (cubic pass: 111 ms, ≈1.7 relations).

(c) Toy p' = 2²⁰−3, B = 1536, same j-invariant class. Build C from a random Q₂, compute its F_{p'}-rational bitangents (degree-28 resultant in (m,b)), run full pair passes on both models. Measurement: relations per pass, quartic/cubic. Gate: ratio ≥ 1. Prediction: ratio ≈ B/p' = 1.5·10⁻³ and relation rows pushed to E are 4-term rows of weighted-degree-2 forms on E ⊂ P(1,1,2).

(d) Kill if ratio < 0.1 on the toy prime; the lemma says it is < 2·10⁻³.

**Experiment.** Toy p'=2^20-3, B=1536: pick random Q2, build C: z^4+z^2Q2+Q4=0 with Q2^2-4Q4 a quartic model of E; compute F_p'-bitangents via degree-28 resultant; run full FB-pair line passes on quartic C and on the cubic E; count relations per pass and ns per pair for both.

**Measurable gates.**
- quartic/cubic relations-per-pass ratio >= 1 (prediction 1.5e-3)
- quartic pair cost <= 450 ns, cubic <= 100 ns
- pushed rows are 4-term forms on E in P(1,1,2) and reduce to nonzero Z/n rows
- charged wall-clock per relation <= 170.113 ms/1.7 = 100 ms

**Kill.** ratio < 0.1 on the toy prime after >= 10 full passes (expected 1.5e-3); or zero quartic relations after 10^4 x pass budget where cubic yields >= 10.

**What a proof will require.** Theorem: for a line section of a nonsingular plane quartic through two FB points the residual divisor has degree 2, so P(residual in FB) <= (B/p)^2 + O(B/p^2). Obligations: canonical system is g^2_4 (Riemann–Roch, Plucker), equidistribution of residual points over F_p (Chebotarev/Weil for the residual conic). Hardest: uniform Weil error term, routine.

**Proof status.** provable-now

---

## Factor-base-free scalar-chain CNF: exponent test on the Mersenne ladder

*id:* `sq-koblitz-families-m52-3` · *angle:* `sq-koblitz-families-m52` · *from:* mythos-5-1 (sat) · *judge:* 3 (novelty 1, crazy 1, same_old 0, solid 1)

(a) Encode [x]P = Q directly: 31 doublings + 31 conditional additions with x as 31 free bits, Mersenne reduction free. This replaces the group representation, the factor base and the walk entirely; the only question is the solver's exponent c in T ∝ 2^{ck}.

(b) ~62 ops × 4 mults ≈ 250 mults ≈ 250k AND ≈ 2.5·10^6 clauses, 31 unknown bits. Generic 2^{k/2} ≈ 46k steps ≈ 5 ms at k = 31; the CNF beats it only if c < 1/2 and the polynomial prefactor stays under ~10^3 s.

(c) Instances at k = 13, 17, 19 (and 23-bit non-Mersenne control p = 2^23−15 to isolate the Mersenne effect), 50 random (P, x) each; measure median T(k); fit c. Gate: c < 0.5 on the three Mersenne points and the control is ≥ 3× slower (Mersenne structure is actually used).

(d) Kill if c ≥ 0.5, or if the control is not slower (then the "Mersenne" gain is illusory).

**Experiment.** Exponent-level. Generator: CNF for [x]P = Q with x as k free bits via k doublings and k conditional affine additions (inverse as witness w d = 1), Tseitin end-around-carry multipliers for Mersenne p, and a matched control generator with a generic Barrett-style reduction circuit for non-Mersenne primes. Sizes: Mersenne k in {13,17,19}; controls: a random 17-bit and a random 19-bit non-Mersenne prime with a prime-order curve (matched bit size isolates the reduction-circuit effect better than the 23-bit control in the lead), plus the lead's p = 2^23-15 if time allows. 30 instances per size with random (P, x), x planted and verified by unit propagation; CaDiCaL and Kissat; cap 2 min at 13 bits, 20 min at 17/19 bits; log median T(k), conflicts, propagations, clause counts. Fit c in T ~ 2^(c k) on the three Mersenne points. Budget: <= 41 core-h worst case, ~5 h on 8 cores.

**Measurable gates.**
- Fitted c < 0.5 on the Mersenne points with R^2 > 0.9
- Matched-bit non-Mersenne control median >= 3x slower at 17 and 19 bits (the Mersenne circuit is actually exploited)
- All 19-bit Mersenne instances solved within 20 min
- Conflict counts grow slower than 2^(0.5 k)

**Kill.** c >= 0.5, or the matched-bit control is not >= 3x slower (the Mersenne gain is illusory), or any 19-bit Mersenne instance exceeds 20 min. Expected: c in [0.9, 1.1] and control within 2x, i.e. the reduction circuit is not the bottleneck; CDCL enumerates scalar bits.

**What a proof will require.** Theorem to prove: the CNF family Psi_k encoding [x]P = Q over F_{2^k-1} with k free scalar bits has CDCL refutations of size 2^(c k) poly(k) with c < 1/2 under a fixed policy, with polynomial prefactor small enough that c k + log2(prefactor) < log2(5 ms / propagation cost) at k = 31. Obligations: (1) encoding correctness and uniqueness of the satisfying scalar mod n (provable now); (2) a resolution upper bound that would have to exploit the end-around-carry structure to shortcut the k-level circuit, with no known mechanism; (3) the honest provable direction is a width-based lower bound 2^(Omega(k)) for iterated-multiplication CNFs via Ben-Sasson-Wigderson, where the Mersenne circuit changes constants only since the AND array is the same 961 gates. Tools: Ben-Sasson-Wigderson, Shoup's generic lower bound (does not apply to bit-level encodings but indicates no algebraic shortcut exists for a prime-order group). Hardest: (2); a positive result would be a new sub-square-root DLP algorithm for Mersenne primes.

**Proof status.** heuristic-plus-experiment-only

---

## Smooth-norm closed isogeny cycles as GLV-type endomorphisms

*id:* `sq-koblitz-families-m52-4` · *angle:* `sq-koblitz-families-m52` · *from:* mythos-5-1 (sat) · *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) t = −3989, disc(Z[π]) = −8574022467 = 9·D_K with D_K = −952669163 (conductor 3, 3 split, consistent with h(Z[π]) = 2h(O_K)). Every α ∈ O_K acts on E(F_p) ≅ Z/n by a scalar λ(α) ∈ F_n (reduction mod 𝔫 = (n, π−1)). Elements of smooth norm factor as ∏𝔩_i and can be evaluated as closed walks on the crater by Elkies kernel polynomials, cost Σℓ_i² rather than N(α); if some α is cheaper than [λ(α)]P, the factor base is replaced by ⟨α⟩-orbits (unknowns ÷ |⟨α⟩| as with the negation map).

(b) Shortest non-integer α: |α|² ≥ |D_K|/4 ≈ 2.4·10^8. 50-smooth ⇒ ≥ 5 primes × ~ℓ²·10 ns ≈ 125 µs per α(P) versus ≈ 3 µs for a 31-bit scalar multiplication: predicted ratio ≈ 40 against.

(c) Enumerate α ∈ O_K with |α|² < 4·10^9 (≈ 10^5 lattice points), keep 100-smooth norms, compute λ(α) and the Elkies-cycle cost; verify α(P) = [λ(α)]P on 10 points. Gate: some α with measured evaluation cost < 2× scalar multiplication.

(d) Kill if the best ratio exceeds 10 (as predicted), closing GLV-import on this curve at the constant-factor level.

**Experiment.** Constant-factor lead. Step 0 (Sage/Pari, minutes): confirm D_K = -952669163 is fundamental, h(O_K), and locate E on its 3-volcano (count F_p-rational roots of Phi_3(X, j(E))) to decide End(E) = O_K or Z[pi]; if End(E) = Z[pi], every walk must first ascend by the rational 3-isogeny to the surface and descend at the end (log this extra cost). Step 1 (minutes): enumerate alpha = a + b*omega, omega = (1+sqrt(D_K))/2, b != 0, |alpha|^2 = N(alpha) < 4e9 (~1e5 lattice points); trial-divide N(alpha) to 100; keep 100-smooth; for each, factor (alpha) into prime ideals l_i | ell_i (all ell_i must split in O_K), compute lambda(alpha) = a + b*(1 + s)/2 mod n with s = (2 - t)/3 mod n (so lambda(pi) = 1), and ord_n(lambda(alpha)). Step 2 (hours, C or Pari with the same 31-bit field arithmetic as the baseline): for the 50 candidates with smallest sum of ell_i, build the closed walk once: at each ell_i choose the Phi_ell root whose kernel is the Frobenius eigenspace with eigenvalue lambda_i matching l_i (not its conjugate), compute the Vélu kernel polynomial, compose, verify j(codomain) = j(E) and fix the isomorphism (twist sign) so that the composite commutes with pi; precompute all kernel polynomials. Then time per-point evaluation only (Vélu sums over (ell_i - 1)/2 kernel abscissae, sum_i O(ell_i) field ops), 10^5 points, and separately the all-inclusive cost (including the once-per-curve Elkies root-finding, charged per point at amortization factors 1, 10^3, 10^6). Verify alpha(P) = [lambda(alpha)]P on 10 random P, allowing a global sign from the unit group {+-1}. Measure on the same machine the 31-bit scalar multiplication [k]P with random 31-bit k (expect ~3 us) and log ratio r(alpha) = cost(alpha(P))/cost([k]P). Step 3 (hours): because a factor base closed under <alpha> needs lambda(alpha) of small multiplicative order k, enumerate the coset lattices zeta_k + nn for each k | n-1 with 3 <= k <= 64 (nn = (n, pi - 1), covolume n*sqrt|D_K|/2, so |alpha|^2 ~ 1e13-1e14), sieve 1e7 shortest coset vectors for 100-smooth norms, log the best (k, N(alpha), sum ell_i) found. Log: table alpha, N(alpha), prime list, lambda, ord_n(lambda), per-point ns (Vélu-only and all-inclusive), scalar-mult ns, ratio, verification result. Total budget < 8 h single machine.

**Measurable gates.**
- At least one verified non-integer alpha (b != 0, alpha(P) = [lambda]P on all 10 test points) with Vélu-only per-point cost < 2 x scalar multiplication (i.e. < ~6000 ns against a measured ~3000 ns baseline) and all-inclusive cost at amortization 10^3 < 10 x scalar multiplication
- Measured per-point cost scales as c * sum(ell_i) with c <= 40 ns per unit of ell (confirming O(ell) Vélu evaluation, not the O(ell^2) model of (b)) over at least 20 distinct alpha
- Step 3 finds at least one alpha in a coset zeta_k + nn with 3 <= k <= 64 and 100-smooth norm with sum ell_i <= 300 (so an <alpha>-closed factor base of orbit size k is even constructible); its per-point cost must also satisfy the first gate
- A B = 1536 toy run using orbit representatives (orbits of size k, membership by hash of the k*B x-coordinates) reduces unknowns to B/k and leaves the relation-stage wall-clock within 1.3 x of the current 2-decomposition scan at the same yield

**Kill.** Best measured Vélu-only ratio r(alpha) > 10 over all enumerated alpha with |alpha|^2 < 4e9, or (independently) no 100-smooth alpha in any coset zeta_k + nn with k <= 64 and sum ell_i <= 1000 among 1e7 shortest vectors; either closes GLV-import on this curve at the constant-factor level. Also kill if the orbit factor base raises the measured per-relation wall-clock by more than the k-fold reduction in unknowns (net gain < 1.2 x).

**What a proof will require.** Theorem to state: Let E/F_p be ordinary with End(E) = O containing O_K of discriminant D_K, and let alpha in O be a principal element with (alpha) = prod l_i, l_i | ell_i split primes. Then the composite of the horizontal ell_i-isogenies whose kernels are the Frobenius eigenspaces with eigenvalues congruent to the eigenvalue of l_i, followed by the unique isomorphism to E commuting with pi, equals alpha up to a unit, acts on E(F_p)[n] as [lambda(alpha)] with lambda(alpha) = alpha mod (n, pi - 1), and after a one-time precomputation of kernel polynomials is evaluable in at most c * sum (ell_i) field operations. Obligations: (1) ideal-to-isogeny correspondence for horizontal isogenies of ordinary curves (Deuring lifting / Waterhouse, Kohel's thesis) — provable now; (2) kernel of l_i identified by the Frobenius eigenvalue on E[ell_i] (Elkies; Schoof 1995 survey) — provable now; (3) lambda(alpha) formula via reduction of O_K modulo the degree-1 prime nn above n — immediate; (4) Vélu cost bound O(ell) per step after precomputation — provable now; (5) if End(E) = Z[pi], the correction by the 3-isogeny to the surface (volcano theory, Kohel/Fouquet–Morain) — provable now; (6) HARDEST and algorithmic, not addressed by the lead: show that a factor base F closed under <alpha> (orbits of size k = ord_n(lambda(alpha))) admits a decomposition step no slower than the interval factor base {x <= B}; interval structure is what lets summation-polynomial roots be tested cheaply and no Vélu-image of an interval is an interval, so for m >= 3 the orbit factor base forces membership testing on B^(m-1) candidates. No existing tool carries (6); for m = 2 it reduces to a scan and gives at best the k-fold saving of the negation map, which does not change the Omega(p^(2/3)) floor. The endomorphism identity (1)-(5) is provable now; the claimed speedup rests on (6).

**Proof status.** heuristic-plus-experiment-only

---

## Seesaw pair-sum count over the class group (replaces the pair table in the Cl-equivariant model)

*id:* `w4-theta-correspondence-4` · *angle:* `w4-theta-correspondence` · *from:* mythos-5-1 (wave4) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) In the Cl(O_K)-equivariant relation module, "points" are classes 𝔞·[E] and sums are ideal products; the pair count #{(𝔞,𝔟)∈S², [𝔞𝔟]=c} is the c-coefficient of the convolution of the class-indexed vector v_S=(#{𝔞∈S,[𝔞]=c})_c with itself. The seesaw for (U(1)_K,SL_2)×(U(1)_K,SL_2) identifies this with the Petersson pairing ⟨θ_{S,χ}²,·⟩ and gives its mass |S|²/h + O(|S|^{1/2}h^{1/2}) by Rankin–Selberg; computationally it is one 11596-point cyclic FFT, not a |S|²/2 table.

(b) |S| ≈ 10⁵ smooth ideals: table 5·10⁹ entries (40 GB) vs FFT 11596·log ≈ 1.6·10⁵ ops ≈ 0.1 ms, then witness recovery by restricting S to the two classes c_1, c_1⁻¹c: O(|S|/h)≈9 candidates each. Constant factor ≈ 10⁵ in favor — but only inside the class-group model.

(c) Build S (norms ≤ 10⁶), v_S, FFT; verify the pair count against brute force for 100 random c (gate: exact equality, and the empirical spread of counts over c ≤ 3 standard deviations of |S|²/h).

(d) Kill if the alive Cl-equivariant module produces no map from non-principal classes to scalars on E(F_p) (relations among classes yield only principal ideals, i.e. O-smooth scalars already alive). This lead is dead on arrival for the DLP unless that module survives; it survives only as its pair-count engine.

**Experiment.** Build S = 1536-smooth O_K-ideals of norm ≤ 10^6 with classes via form composition; form v_S ∈ Z^{11596}; compute v_S*v_S by cyclic FFT (h=4·13·223, Bluestein); brute-force #{(𝔞,𝔟)∈S²:[𝔞𝔟]=c} for 100 random c; compare and measure spread over all c.

**Measurable gates.**
- exact equality on all 100 sampled classes
- max_c |count_c − |S|²/h| ≤ 3·√(|S|²/h)
- FFT plus binning ≤ 1 s

**Kill.** Structural, independent of measurement: O_K → End(E) → End(E(F_p)) ≅ Z/n (π↦1) sends only principal ideals to scalars; a pair relation [𝔞𝔟]=c relates E to E_c, never P to Q. Dead for DLP unless a non-principal class acts as a scalar on E(F_p), impossible since End(E)=O_K.

**What a proof will require.** Statement: v_S*v_S(c) equals the pair count — a tautology of convolution on the cyclic group. The |S|²/h+O(·) estimate follows from Lead 1 equidistribution; Rankin–Selberg is unnecessary. The negative DLP result is a one-line consequence of End(E)=O_K acting on E(F_p) through the ring map π↦1. No hard obligation.

**Proof status.** provable-now

---

## Relation-lattice theta series vs. Siegel–Weil genus mass (replaces the sizing of the descent/elimination stage)

*id:* `w4-theta-correspondence-5` · *angle:* `w4-theta-correspondence` · *from:* mythos-5-1 (wave4) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) The found relations span Λ ⊂ Z^{B+2} (B base columns, two scalar columns), a sublattice of Λ_ℓ = {v : v·(ℓ,1,·)≡0 mod n} with det n. Its theta series Θ_Λ(q)=Σ_{v∈Λ}q^{|v|²} is dominated by the sparse rows (|v|² ≈ a²+b²+2). Siegel–Weil for the genus of det-n lattices of rank 1538 gives the expected count of vectors of norm ≤ T: ≈ V_{1538}(√T)/n, which is < 10⁻³⁰⁰ for T = 10³. The deviation Θ_Λ(T) − mass(T) is thus an exact measure of how far the relation source is from genus-generic; it predicts the number of rows needed for rank B+1 and whether the 0.716 slope is a lattice-structural constant.

(b) Computing Θ_Λ(T) for T ≤ 50 from the row set: O(rows²) ≈ 10⁷ ops; mass: closed form. Enumerating further short vectors (sums of two rows) O(rows²·B)≈10¹⁰, minutes.

(c) From the current relation matrix, compute the counts c_T = #{v: |v|²=T} for T ≤ 50 at 50%, 75%, 100% of rank; fit log c_T vs T; gate: the fitted growth exponent predicts the observed rank-completion row count within 10%.

(d) Kill if the prediction misses by > 25% (then lattice statistics do not govern elimination cost and the 0.716 slope is source-specific, not structural).

## Why not six

The sixth candidate — the Mumford theta group of O(nO), in which the F_p-rational line Z/n ⊂ E[n] is maximal isotropic and translation by P ∈ E(F_p) is diagonal in the adapted theta basis with eigenvalues e_n(P,·) — collapses to the Weil pairing over F_{p^k}, k = ord_n(p). Its only executable gate is a one-line Sage check: kill unless k ≤ 24. Since k | n−1 = 2²·3·178957303 and is almost certainly ≥ 1.8·10⁸, this is the pairing transfer in theta clothing and I do not count it as new mathematics.

**Experiment.** From the current relation matrix (rows in Z^{1538}, two scalar columns), compute c_T = #{v: |v|²=T}, T ≤ 50, over rows and over differences of row pairs sharing a column, at 50/75/100% of rank; fit log c_T vs T; predict rows needed for rank B+1; compare with a column-coverage sparse-random-matrix prediction as baseline.

**Measurable gates.**
- theta-fit predicts observed rank-completion row count within 10%
- theta-fit error below column-coverage baseline on 3 independent reruns
- sanity: generic Siegel mass gives ~10^{-207} vectors of norm ≤ 50 (the lead's 10^{-300} at T=10^3 is wrong; at T=10^3 the mass is ~10^{+792})

**Kill.** Prediction misses by > 25%, or the column-coverage model predicts within 5% of the theta model: then Θ_Λ is only a reparametrized row-weight histogram, elimination cost is combinatorial, and the 0.716 slope is source-specific.

**What a proof will require.** Theorem-shape: for rows i.i.d. with weight distribution w, rows to full rank over F_n is f(w)·(B+2)(1+o(1)). Tools: random sparse matrix rank (Cooper; Frieze–Pegden; Calkin thresholds), 2-core arguments. Siegel–Weil contributes nothing since Λ is non-generic by construction. Hardest: sieve-correlated non-i.i.d. rows and the two dense scalar columns.

**Proof status.** heuristic-plus-experiment-only

---

## Mod-n Hecke-algebra rank certificate (Eisenstein + congruence-prime gate)

*id:* `w4-eisenstein-congruences-1` · *angle:* `w4-eisenstein-congruences` · *from:* mythos-5-2 (wave4) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) The angle has content only if n is a congruence prime for f_E at level N = 2⁴·3³·19·23 (ψ(N) = 414720, dim S₂ ≈ 34560) or lies in the support of an Eisenstein ideal. Mazur/Ribet: Eisenstein congruence primes at level N divide 24·∏_{q|N}(q²−1), and at the level-raised level Np (lead 3) they divide (p−1)(p+1)·(same); congruence primes divide the modular degree deg φ. Replaces: nothing yet — it decides whether T⊗Z/n localized at m_f is Z/n (rank 1, no mod-n structure) or larger.
(b) Desk: 24·∏(q²−1) = 24·3·8·360·528 ≈ 1.1·10⁸ < n; gcd(n,p−1)=1 (measured); gcd(n,p+1)=gcd(n,t)=gcd(2147487637,3989)=1 (3989 prime, 3989·538352 = n−1509). So Eisenstein support at n is empty at both levels, unconditionally. Remaining: n | deg φ. Modular degree via sympow at N=1.9·10⁵: minutes–hour. Full modular symbols at this level (414720 Manin symbols, 3.4·10⁴-dim) is feasible to build (~1 h) but a Wiedemann rank of T_ℓ−a_ℓ over F_n costs ~10¹³ ops: not one day.
(c) Compute deg φ_E (Sage `modular_degree`, sympow) and factor it. Gate: n | deg φ. If it fails, T_{m_f} ⊗ Z/n ≅ Z/n and the "mod-n Hecke algebra as a small structured object" is literally the point counts a_ℓ mod n — zero information beyond #E(F_ℓ).
(d) Kill: n ∤ deg φ (expected with probability ≈ 1−1/n). Then leads 2–4 are the only mod-n content left.

**Experiment.** Sage: E = EllipticCurve([−3,21]); confirm conductor 188784 = 2^4·3^3·19·23 and minimal model; run E.modular_degree(algorithm='sympow') (a_p to ~10^7, expect ≤ 1 h); factor the result and test n | deg φ. Replace the ad hoc Eisenstein bound by Mazur: E is non-CM (j = −20736/1311) and n > 163, so ρ̄_{E,n} is irreducible at every level.

**Measurable gates.**
- sympow returns deg φ with its rounding check passing (reported error < 0.1); expected size 10^6–10^8 ≈ N^{7/6}
- immediate decision if deg φ < n = 2147487637: then n ∤ deg φ trivially
- pass requires n | deg φ (a priori probability ≈ 1/n); Agashe–Ribet–Stein applies since n ∤ 2N, so n ∤ m_E ⇔ n ∤ r_E, covering oldforms too
- Eisenstein part: Mazur's isogeny theorem, no computation; record gcd(n,p±1)=1 as already measured

**Kill.** n ∤ deg φ, or deg φ < n (one integer test). Expected kill; then T_{m_f}⊗Z/n ≅ Z/n and the mod-n Hecke data is exactly a_ℓ mod n = (ℓ+1−#E(F_ℓ)) mod n, zero structure beyond point counts.

**What a proof will require.** Theorem: T_{m_f}⊗Z/n ≅ Z/n at level 188784. Obligations: (i) ρ̄_{E,n} irreducible — Mazur isogeny theorem, done; (ii) no eigenform (new or old) congruent to f_E mod n — Ribet/Agashe–Ribet–Stein with n ∤ 2N reduces to n ∤ m_E; (iii) certified m_E — sympow's L(Sym²,2) value is floating-point; rigorous certification needs modular symbols in dimension 34560, the hardest step and not one day.

**Proof status.** provable-with-effort

---

## Five-term (finite-dilogarithm) relations on x-coordinates via the tame symbol

*id:* `w4-motivic-chow-6` · *angle:* `w4-motivic-chow` · *from:* mythos-5-2 (wave4) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) Kontsevich's £₁ and Elbaz-Vincent–Gangl's £₂ satisfy five-term-type relations in B(F_p), whose K-theoretic content is K₃^{ind}(F_p) = Z/(p²−1); the only bridge from E to this world is the tame symbol {f,g} ↦ ⊕ k(P)^*, i.e. Weil reciprocity Π f(Q_j)^{n_j} = ±Π g(P_i)^{m_i} in F_p^* (a 331-smooth group with trivial DLP). This can at most serve as a membership probe: for f a line through P₁,P₂ ∈ F with unknown third zero R and g a function with F-supported divisor, g(R) is determined by F-values of f and g without computing R. Replaces: membership probe.

(b) gcd(n, p²−1) = 1 (p−1 = 2·3²·7·11·31·151·331, p+1 = 2^31) ⇒ no Z/n in B(F_p): no relation source. Probe: computing g(R) via reciprocity costs deg(f)·deg(g) ≈ 9 field evaluations ≈ 50 ns, but R itself costs one EC addition ≈ 300 ns and then one table lookup; the reciprocity value g(R) alone is one F_p element, giving at best a 1-bit-per-evaluation filter with false-positive rate ≈ 1/p·|F|... no better than hashing x(R) directly.

(c) Experiment: implement the reciprocity probe for g ∈ {x − x(Q) : Q ∈ F} and lines through F-pairs; measure ns per probe and false-positive rate over 10⁶ pairs against the existing probe. Gate: ≥ 3× faster per decided pair at equal false-positive rate.

(d) Kill: speedup < 3×, or any observed dependence of the probe cost on deg g (then it is the direct evaluation rewritten).

Honest summary: leads 1–4 are structurally priced kills (one integer, k = ord_n(p), decides all of them); 5 is a cost theorem; 6 is at best constant-factor. The motivic angle, for prime n with large embedding degree, collapses onto Abel's theorem on curves — which is the existing walk.

**Experiment.** Constant-factor claim (membership probe only; gcd(n, p^2-1) = 1 removes any relation source). Implement in the existing M31 harness: for 10^6 F-pairs (P1, P2) with P1 != P2 in F, let f = line through P1, P2 (third zero R unknown), g = x - x(Q) for Q ranging over F; Weil reciprocity gives g(R) = +- f(Q) f(-Q)/(f(P1-contributions)) up to the F-supported corrections, so g(R) is 3 evaluations of f at the two points +-Q and one division. Compare (a) the reciprocity probe: compute g(R) for the B values of Q and test g(R) = 0 (R in F) and (b) the existing probe: compute R by one affine add (~35 ns batched / ~300 ns unbatched) and one hash lookup. Log: ns per decided pair for each probe (median over 10^6), false-positive and false-negative counts against ground truth (R computed explicitly), and the cost of the reciprocity probe for deg g in {1, 2, 3} (g = products of x - x(Q)). Budget: 10^6 pairs x B = 1.5e9 field evaluations ~ 1 minute; whole experiment under one hour.

**Measurable gates.**
- reciprocity probe <= 1/3 of existing probe's ns per decided pair (existing: ~35 ns add + ~10 ns lookup batched) at equal false-positive rate <= 1e-6
- false-negative rate exactly 0 (reciprocity is an identity)
- probe cost independent of deg g (within 10%) for deg g in {1, 2, 3}

**Kill.** speedup < 3x per decided pair, or probe cost grows linearly with deg g (slope >= 0.5 of direct-evaluation cost), or the per-Q loop means the probe costs B x (direct probe) - which is the structural expectation: testing membership via g(R) = 0 for each Q in F costs B evaluations versus one hash lookup after computing R.

**What a proof will require.** Statement: for f, g in F_p(E) with disjoint F-supported divisors except the single unknown point R, Weil reciprocity determines g(R) in F_p by deg(f)*deg(g) evaluations at F-points, and any membership decision based on g(R) for a single g has false-positive probability >= (B-1)/p relative to deciding x(R) in F directly; moreover the information in {g(R)} over all g in a family G equals that of x(R) only when |G| >= log_2(p)/log_2(1 + 1/ ... ) i.e. G must separate F, so the probe costs at least as much as one evaluation per element of a separating family. Obligations: (i) Weil reciprocity on E (known); (ii) counting argument that one F_p-valued datum g(R) with g of degree d distinguishes at most d preimages, so deciding R in F needs either R itself or >= log_d(p) such data; (iii) the K_3^ind(F_p) = Z/(p^2-1) structure contributes nothing because gcd(n, p^2-1) = 1 (p-1 = 2*3^2*7*11*31*151*331, p+1 = 2^31), provable by the known computation of K_3^ind of finite fields (Quillen) plus the prime factorization. Tools: Weil reciprocity, Quillen's K-theory of finite fields, elementary counting. Hardest: none; the lead is at most a rewriting of direct evaluation, and the proof formalizes that.

**Proof status.** provable-now

---

## x−T fake-Selmer classes after base change to F_{p³}

*id:* `br-bruin-elliptic-m51-1` · *angle:* `br-bruin-elliptic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) Bruin–Stoll (Math. Comp. 2009, §3) define δ: E(k) → L*/L*²k*, L = k[T]/(f), δ(Q) = x(Q) − T, whose image is the fake Selmer set and which factors through E(k)/2E(k). Over k = F_{p³} the cubic f splits, L = k³, δ(Q) = (x(Q)−θᵢ mod □)ᵢ, and E(k)/2E(k) ≅ E[2] ≅ (Z/2)². Proposed replacement: the membership probe for a Frobenius-structured factor base {Q ∈ E(F_{p³}) : x(Q) ∈ V'} with relations R = Tr(Q) = Q+πQ+π²Q ∈ E(F_p), δ(Q) being a 2-bit pre-filter.

(b) Per point: 3 norms F_{p³}→F_p (≈12 F_p mults, ≈60 ns) + 3 Legendre symbols (≈100 ns each) ≈ 400 ns; negligible against 111 ms/relation. Exponent-level: none claimed.

(c) Theorem to falsify: π acts on E[2] with minimal polynomial π²+π+1 (3-cycle, no fixed vector), and δ is π-equivariant, so Σᵢ δ(πⁱQ) = (1+π+π²)δ(Q) = 0 identically, and δ|E(F_p) = 0 since n odd forces E(F_p) = 2E(F_p). Experiment: implement δ, sample 10⁴ random Q ∈ E(F_{p³}), tabulate Σᵢδ(πⁱQ). Gate: at least one nonzero sum, or δ nonzero on one E(F_p) point.

(d) Kill: zero violations. Then every 2-descent invariant on any E ⊗ F_{p^k} is trace-blind and this lead carries exactly 0 bits.

**Experiment.** Sage/C: build F_{p^3}, split f=x^3-3x+21 (irreducible over F_p since E[2](F_p)=0), implement delta(Q)=(Legendre(N(x(Q)-theta_i)))_i. Sample 10^4 random Q in E(F_{p^3}); tabulate delta(Q)+delta(piQ)+delta(pi^2Q) and delta on 10^4 points of E(F_p). Runtime under one minute.

**Measurable gates.**
- at least 1 of 10^4 Frobenius-orbit sums nonzero
- delta nonzero on at least 1 of 10^4 E(F_p) points
- sanity: delta is a homomorphism on 10^3 random pairs (0 failures) and its image has exactly 4 values (E(F_{p^3})/2 = (Z/2)^2)

**Kill.** 0 violations in both tables (expected: the theorem predicts exactly 0); any violation would instead indicate an implementation bug, to be rechecked against the homomorphism sanity gate.

**What a proof will require.** Theorem: delta is pi-equivariant and kills E(F_p), so sum_i delta(pi^i Q)=delta(Tr Q)=0. Obligations: (i) delta is a well-defined homomorphism (Bruin-Stoll Prop 3.x); (ii) Galois equivariance of x-T (formal); (iii) n odd implies E(F_p)=2E(F_p) subset 2E(F_{p^3}). All elementary; nothing hard.

**Proof status.** provable-now

---

## Generalized explicit descent through all finite étale covers; the Lang torsor

*id:* `br-bruin-elliptic-m51-3` · *angle:* `br-bruin-elliptic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) Bruin–Poonen–Stoll (2016) replace abelian covers by arbitrary finite étale Galois covers D → E with group G, with δ: E(k) → H¹(k, G) (twisted conjugacy classes). Over F_p the geometrically connected such covers are isogenies φ: D → E (kernel G = E[ℓ]-subgroups or E[π−a]), with H¹(F_p, G) = G/(π−1)G; the non-geometrically-connected ones are Z/k-constant covers. Proposal: "descent coordinates" δ(P) as the group representation.

(b) Per cover: one isogeny evaluation (Vélu, O(ℓ) mults) plus a kernel-coset lookup; ≤ 1 µs for ℓ ≤ 50. Exponent-level: none.

(c) Theorem: for ℓ ≠ n, π−1 is invertible on G (else E would have a rational ℓ-torsion point), so H¹ = 0; for a ≡ p mod n, G = ker(π̂−1) with π acting by p, again H¹ = 0; the only surviving case is the Lang torsor π−1 with G = E(F_p), where δ is literally the identity E(F_p) → E(F_p). Experiment: for every horizontal ℓ-isogeny with ℓ ≤ 50 split in K (from the Cl(O_K) action already in hand) compute the Frobenius eigenvalues λ on E[ℓ] and |G/(λ−1)G|. Gate: some ℓ ≠ n with λ ≡ 1 (mod ℓ).

(d) Kill: all H¹ trivial. BPS descent on E/F_p is then exactly "the identity or nothing"; no reparametrization of the group arises.

**Experiment.** Compute t=p+1-n=-3989. For each prime l<=50 split in K, solve x^2-tx+p mod l for Frobenius eigenvalues lambda on E[l]; for each horizontal l-isogeny kernel G (eigenline), compute |G/(lambda-1)G| = l if lambda=1 mod l else 1. Also list gcd(n,l). Trivial runtime.

**Measurable gates.**
- some l<=50, l != n, with an eigenvalue lambda = 1 mod l (equivalently l | n)
- for that l, a nonzero H^1 class delta(P) that varies with P over 10^3 points
- the resulting map E(F_p)->G/(pi-1)G is not constant

**Kill.** gcd(n, prod_{l<=50} l)=1, i.e. no eigenvalue 1 for any l<=50; since n is prime and >50 this is already certain, so H^1(F_p,G)=0 for every geometrically connected cover except the Lang torsor (delta = identity).

**What a proof will require.** Theorem: for a finite etale geometrically connected G-cover of E/F_p, H^1(F_p,G)=G/(pi-1)G, nonzero only if E[l](F_p) != 0 i.e. l | n; constant covers give constant delta. Obligations: Lang's theorem (H^1 of connected groups vanishes), classification of etale covers of E as isogenies times constant covers, n prime. All standard; hardest is bookkeeping for non-connected covers.

**Proof status.** provable-now

---

## Mordell–Weil-sieve organizer: multi-view intersection versus decomposability

*id:* `br-bruin-elliptic-m51-5` · *angle:* `br-bruin-elliptic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) Bruin–Stoll (LMS JCM 2010; and the 2008 "experiment" paper) intersect, over many views v, the preimages in a coset lattice of the images C(F_v) → Jac(F_v)/B_v, stopping when the intersection empties, and order views by information per cost. Finite-field adaptation: views = the Prym-class hashes of lead 4 from several covers C_v; the "lattice" is the set of R ∈ E(F_p) whose class-vector is compatible with some V-decomposition.

(b) k views cost ≈ 2 µs each per candidate R; 111 ms/relation is the budget, so a view is worth it iff it rejects undecomposable R with probability ≥ 2·10⁻⁵ per view beyond chance. Constant-factor at best.

(c) Experiment: on the existing benchmark log of decomposability outcomes (decomposable/not, for ≥ 10⁵ tested R), compute the class-vector for 3 covers and the empirical mutual information I(class; decomposable). Gate: I ≥ 10⁻³ bits per view with bootstrap CI excluding 0.

(d) Kill: I < 10⁻³ bits. Then no Bruin sieve on covers organizes the relation walk, consistent with leads 1–4: every descent invariant of this program factors through a quotient of Jac(cover)(F_p) in which E(F_p) is 0.

I stop at five: the structural reason is a single theorem — n odd prime and E[2](F_p)=0 force every Bruin descent map (2-cover, generalized, Prym) to vanish on E(F_p) and to be trace- and sum-blind on all extensions and covers — so a sixth "new" mechanism would be a relabeling of lead 4's hash. Lead 5's gate is the one measurement that could overturn this.

**Experiment.** Take the benchmark log of >= 10^5 tested R with decomposable/not labels (base rate q). For 3 quartic models (3 translation points T_v) compute the 4-bit Prym class-vector of R (plus a non-lift symbol when x(R) non-square). Estimate Miller-Madow-corrected I(class_v; D) per view and jointly, with 10^3-sample bootstrap and 10^3 label permutations.

**Measurable gates.**
- per view: I_v >= max(10^-3 bits, 0.05*H(D)) where H(D)=h(q) bounds I from above; permutation-null p < 0.01; bootstrap 99% CI excludes 0
- conditional rejection: some class with P(D|class) <= 0.5 q covering >= 2*10^-5 of candidates, enough to pay 2 us/view against 111 ms/relation
- joint 3-view I not smaller than sum of per-view I minus 10^-4 bits (no redundancy)

**Kill.** I_v < 10^-3 bits (or < 0.05*H(D) when h(q) < 0.02 bits) with permutation p >= 0.01 for all 3 views; then no Prym-class sieve organizes the relation walk at the 2*10^-5 rejection level.

**What a proof will require.** Theorem: for R decomposable over V, the Legendre vector of X(R-tilde)-theta_j is equidistributed, so I(class;D) = O(deg/sqrt(p)) ~ 10^-9 bits. Obligations: express decomposability as points on a summation-polynomial curve, apply Weil/Bombieri character-sum bounds along it, control genus growth. Hardest: the character-sum bound with genus exponential in the decomposition arity; positive claim (I nonnegligible) is purely heuristic.

**Proof status.** heuristic-plus-experiment-only

---

## Generalized explicit descent via finite étale covers (Bruin–Poonen–Stoll, FMS 2016)

*id:* `br-bruin-hyperelliptic-m51-5` · *angle:* `br-bruin-hyperelliptic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) BPS compute Selmer sets using torsors under a finite group scheme G attached to an étale cover of a genus-3 curve. Over F_p the torsor set is H¹(F_p,G) = G/Frobenius-conjugacy; applied to Bruin's C ⊂ P² with G = Jac(C)[2] or a non-abelian cover, it classifies rational points of C by which G-twist they lift to. Mechanism: partition the degree-1 factor base of Jac(F) (or C) by twist class, giving a structured factor base replacing the flat one.

(b) Class computation per point: one square-class/Frobenius test ≈1 µs. Number of classes = |H¹(F_p,G)| ≤ |G| ≤ 2⁶. Balanced partition into 64 blocks gives at best a 64× constant on sieving/linear algebra — on top of the 2^{41} base.

(c) For the C of Lead 3, compute H¹(F_p,Jac(C)[2]) = Jac(C)[2]/(Frob−1) by the characteristic polynomial, and tabulate the class distribution over 10⁵ points of C(F_p). Gate: non-uniform distribution (deviation >3σ from uniform).

(d) Kill if the distribution is uniform, or if |H¹| ≤ 4 (likely, given Frobenius order 3 on E[2] propagating to Jac(C)[2]).

**Experiment.** Sage: compute Frobenius on Jac(C)[2] (2-torsion over F_{p^k} or from L_C), H¹(F_p,Jac(C)[2]) = Jac(C)[2]/(Frob−1); implement the square-class/twist test (≈1 µs); tabulate class of 10⁵ random points of C(F_p); chi-square against uniform. Under 10 min.

**Measurable gates.**
- |H¹(F_p, Jac(C)[2])| ≥ 8
- some class count deviates > 3·sqrt(10⁵/|H¹|) from 10⁵/|H¹| (e.g. > 120 for 64 classes)
- structured factor base gives measured ≥ 2× sieve speedup on a 10⁴-point relation test
- even full success ≤ 64× constant on 2^{41} base: must show path to exponent gain

**Kill.** |H¹| ≤ 4, or all class counts within 3σ of uniform (deviation ≤ 3·sqrt(10⁵/|H¹|)); either kills, since the cap is a 64× constant on a base 10⁸× above rho.

**What a proof will require.** Theorem: for an étale G-cover, C(F_p) partitions by ξ ∈ H¹(F_p,G) = G/Frob-conjugacy with class sizes #C_ξ(F_p)-weighted, each = p/|H¹| + O(g·√p) by Weil on twists; hence no exponential imbalance exists. Tools: BPS torsor dictionary, Lang's theorem, Weil bound. Hardest: nothing deep — the negative statement is immediate; a positive exponent gain would contradict it.

**Proof status.** provable-now

---

## Syzygetic tetrads and Steiner complexes as a rigid relation stock

*id:* `br-bruin-quartic-m51-5` · *angle:* `br-bruin-quartic-m51` · *from:* mythos-5-1 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) For a syzygetic tetrad l₁l₂l₃l₄ ≡ Q² (mod F): 2ΣT_i ~ div(Q)|_C = 2K_C, where T_i is the tangency divisor of l_i. Pushing to E and using 2 ∈ (Z/n)*: π_*(T₁+T₂+T₃+T₄) = 2c exactly, a relation among ≤ 8 images of the 56 tangency points; Steiner complexes (63, six pairs each) give π_*(T_i + T_i') = c. Non-rational bitangents contribute Frobenius-orbit traces Tr_{F_{p^k}/F_p}(T) ∈ E(F_p).

(b) One-time cost: 28 bitangents over F_{p^k} (k ≤ 12) and 56 pushforwards + traces, < 1 min. Yield bounded by the number of distinct points: ≤ 56 rows, ≤ 2(1+2m) over F_p plus ≤ 28 orbit traces; against B = 1536 that is ≤ 3.6% of required rank, independent of B. No scaling with the factor base: this is a seed set, not a relation source.

(c) Compute all 315 tetrad relations and 63·6 Steiner pair relations on E, verify with known logs, compute the rank R of the stock inside Z/n^{56}. Gate: R ≥ 0.05·B = 77.

(d) Kill: R ≤ 56 (certain by construction) ⇒ < 4% of B. Dead as relation source; survives only as a correctness oracle for lead 1's pushforward constant c.

## Why not six

The remaining Bruin-quartic mechanisms — the degree-2 del Pezzo picture (C as Geiser branch curve, E = preimage of a line, 56 exceptional curves meeting E in one point each, E₇-lattice relations restricted to E) and Aronhold-coordinate factor bases on D_γ ⊂ P[2,3,1²⁸] — collapse into leads 5 and 3 respectively: the first produces the same ≤ 56-point stock, the second is a Legendre-vector hash and is annihilated by the gcd(n, 2(p−1)) = 1 argument. A sixth heading would restate a kill already priced. The single reusable structural result of this angle: on a prime-order E over F_p, every Galois-cohomological invariant in Bruin's quartic program is a homomorphism from Z/n to a group of exponent dividing 2(p−1), hence zero, and every complete linear system on a genus-3 cover has residual ≥ 2, so no bitangent/syzygy-structured curve family is denser than lines, which are themselves 10⁹× sparser per trial than x(P_i)+x(P_j).

**Experiment.** Over F_{p^k}, k≤12, compute the 28 bitangents of the Bruin quartic C, their 56 tangency points, pushforwards to E and Frobenius traces; enumerate all 315 syzygetic tetrads and 63·6 Steiner pairs; check each relation 2Σπ_*T_i = 2c, π_*(T_i+T_i') = c against known logs; compute rank R of the stock in (Z/n)^56.

**Measurable gates.**
- all 315 tetrad and 378 Steiner relations verify exactly (0 failures)
- R ≥ 77 = 0.05·B (cannot hold: R ≤ 56 by construction)
- one-time cost < 60 s wall-clock
- constant c recovered identically from every Steiner pair (one value, 378 agreements)

**Kill.** R ≤ 56 rows, i.e. < 3.7% of B = 1536, with zero scaling in B; measured at the first rank computation. Lead dies as relation source; retained only as a 378-fold consistency oracle for the pushforward constant c.

**What a proof will require.** Theorem: for the 56 tangency points, every syzygetic/Steiner relation pushes to a Z/n-linear relation of rank ≤ 56, and any Galois-cohomological invariant Z/n → group of exponent | 2(p−1) vanishes. Tools: Hesse/Steiner theory of bitangents (classical), pushforward of divisors (functoriality), gcd(n,2(p−1)) = 1. Hardest: none; all classical.

**Proof status.** provable-now

---

## Bruin–Doerksen (4,4)-split self-gluing Jac(F) ~ E×E

*id:* `br-bruin-hyperelliptic-m52-2` · *angle:* `br-bruin-hyperelliptic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) Bruin–Doerksen classify genus-2 F with degree-4 elliptic subcovers φ₁,φ₂: F→E₁,E₂ (the (4,4)-split locus, explicit in their Theorem 1.1/§4). Take E₁=E₂=E (or E and its Frobenius-twist-free isogenous partner): Jac(F)(F_p) ≅ E(F_p)² when the gluing isogeny has degree coprime to n. Replaces the relation walk: one Jac(F) walk carries two independent E-logarithms (the two projections), i.e. relation amplification ×2.

(b) Index calculus unchanged from Lead 1 (p^1), amplified by 2: ≈ 2.5·10^4 s per log. Pollard rho on Jac(F): √(n²) = n ≈ 2·10^9 steps — worse than rho on E by √n.

(c) Solve the Bruin–Doerksen parametrization over F_p for j(E) (univariate degree ≤ 8 polynomial roots, ms); confirm #Jac(F)(F_p)=n² via L-polynomial; compute φ₁_*φ₁* and φ₂_*φ₂* and verify both equal [4]. Gate: an F_p-rational (4,4)-split F with Jac(F)≅E² exists (root count > 0).

(d) Kill: no F_p-rational root, or the two projections are dependent (φ₂ = ψ∘φ₁ for an endomorphism ψ), making the amplification void.

**Experiment.** Instantiate the Bruin–Doerksen (4,4)-split parametrization at j(E) over F_p; solve the degree-≤8 univariate polynomial for F_p-roots; for each root build F, compute L_F by point counting over F_p and F_{p^2}; construct φ₁, φ₂, verify φ_i_*φ_i^* = [4]; test independence of pullbacks E→Jac(F); time one reduced-divisor step plus two pushforwards.

**Measurable gates.**
- F_p-root count ≥ 1
- L_F(T) = (T² − aT + p)² with a = p + 1 − n, so #Jac(F)(F_p) = n²
- φ_i_*φ_i^* = [4] on 10^4 random points, 0 failures
- φ₂ ≠ ψ∘φ₁ for all ψ ∈ O_K (pullback images intersect trivially in Jac(F)[n])
- two relations per Jac(F) decomposition at ≤ 0.5·170.113 ms charged, i.e. ≥ 2× relation rate

**Kill.** No F_p-rational root of the parametrizing polynomial, or φ₁^*E ∩ φ₂^*E ≠ 0 in Jac(F)[n] (dependent projections), or charged wall-clock per E-relation ≥ 170.113 ms after amplification (i.e. genus-2 decomposition probability (B/p)² erases the ×2).

**What a proof will require.** Theorem: there exists F/F_p genus 2 with degree-4 maps φ₁, φ₂ to E inducing Jac(F) ≅ E×E as F_p-abelian varieties with ker(φ₁^*+φ₂^*) of order coprime to n. Obligations: F_p-rationality of a parametrizing root (explicit check, no Hilbert irreducibility available), gluing isogeny degree 2^k coprime to odd n, independence via End(E) = O_K rank-2 argument. Hardest: rationality of the root.

**Proof status.** provable-with-effort

---

## Bruin–Flynn towers of 2-covers as relation multipliers

*id:* `br-bruin-hyperelliptic-m52-4` · *angle:* `br-bruin-hyperelliptic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) Bruin–Flynn (Trans. AMS 2005) build towers F_k → … → F of hyperelliptic 2-covers whose Jacobians decompose into Pryms carrying (Z/2)^k symmetry; Jac(F_k) ⊃ E^{m_k} with m_k growing. Replaces the relation walk: one reduced divisor on F_k pushes forward along m_k distinct maps to E, giving m_k relations per reduction.

(b) Genus g_k ≈ 2^k·g; Cantor reduction cost ≈ g_k² mul ≈ (2^k)²·700 ns; decomposition probability over the E-factor base ≈ (B/p)^{g_k}. Yield per ns ∝ m_k·(B/p)^{g_k}/4^k·700 — decreasing double-exponentially in k.

(c) Build F₁ (genus 3 or 5, explicit in Bruin–Flynn §3) over F_p; measure Cantor time and m₁; count hits among 10⁶ reduced divisors with all support x ≤ 1536. Gate: hits ≥ 1 (requires (B/p)^{g₁}·10⁶ ≥ 1, i.e. impossible for g₁ ≥ 2 — gate is the computation).

(d) Kill: 0 hits in 10⁶ (predicted), establishing the (B/p)^g decay empirically.

**Experiment.** Construct F₁ (genus 3, Bruin–Flynn §3 first 2-cover) over F_p with the m₁ maps to E; measure Cantor reduction time on Jac(F₁); sample 10^6 uniformly random reduced divisors and count those whose support has all x-coordinates ≤ 1536; push any hits along the m₁ maps.

**Measurable gates.**
- Cantor step on F₁ ≤ 6300 ns (9× the 700 ns genus-2 cost)
- m₁ ≥ 2 distinct independent maps to E, verified on 10^3 divisors
- hits ≥ 1 in 10^6 trials (predicted expectation ≈ (1536/2^31)³·10^6 ≈ 4·10^−13)
- charged time per E-relation ≤ 170.113 ms

**Kill.** 0 hits in 10^6 trials: Poisson 99% bound gives rate < 4.6·10^−6 per divisor, so ≥ 2·10^5 reductions per relation, ≥ 1.4 s per relation at 7000 ns, i.e. > 8× the baseline even before dividing by m₁ ≤ 4.

**What a proof will require.** Theorem: for a curve of genus g over F_p and factor base of size B, the fraction of reduced divisors with all support in the base is ≤ (B/p)^g·(1+O(g²/p)), while m_k ≤ 2^k, so yield per operation decays as 2^k(B/p)^{2^k g}/4^k. Tools: Weil bounds, counting effective divisors, Bruin–Flynn decomposition. Hardest: none; the decay is elementary.

**Proof status.** provable-now

---

## (ℓ,ℓ)-isogeny descent on Jac(F) as a membership probe

*id:* `br-bruin-hyperelliptic-m52-5` · *angle:* `br-bruin-hyperelliptic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) Bruin–Flynn–Testa (Acta Arith. 2014) give the explicit (3,3)-descent map Jac(F)(K)/φ Jac(F)(K) → algebra classes; Bruin–Poonen–Stoll (FMS 2016) generalize to any isogeny via étale algebras. Over F_p, E(F_p)/ℓE(F_p) = 0 for every ℓ ≠ n (n prime, ℓ ∤ n), so any descent map on Jac(F) ~ E×E′ factors through E′(F_p)/ℓ. Proposed replacement: membership probe "is X ∈ φ*E(F_p)?" via vanishing of the ℓ-descent image.

(b) Descent map evaluation: O(ℓ²) field ops ≈ 10³ ns for ℓ=3. The only ℓ seeing E is ℓ = n: étale algebra dimension n²−1 ≈ 4.6·10^{18}, and the Kummer map is the DLP itself.

(c) Choose E′ with 3 | #E′(F_p); implement the Bruin–Flynn–Testa (3,3) map on Jac(F); evaluate on 10³ points φ*(P) and 10³ points of the E′-component. Gate: image trivial on all φ*(P) and non-trivial on E′ (confirms the factorization claim as a measured fact).

(d) Kill: the gate confirms blindness to E — the probe can only separate components, which costs the same as projecting by [#E′]. Killed by H^1(F_p, E[ℓ]) = 0.

**Experiment.** Search E' over F_p with 3 | #E'(F_p) (seconds); build F with Jac(F)~E x E' by (3,3)-gluing; implement Bruin-Flynn-Testa (3,3) descent map in Sage; evaluate on 10^3 pushforwards phi_*(P), P in E(F_p), and 10^3 E'-component points; log image class and ns per evaluation.

**Measurable gates.**
- image trivial on 1000/1000 phi_*(P)
- image nontrivial on >= 500/1000 E'-component points
- evaluation cost <= 2000 ns (O(l^2) field ops, l=3)
- success only if >= 1 nontrivial image on phi_*(P) (would contradict E(F_p)/3 = 0)

**Kill.** 0 nontrivial descent images on 10^3 points phi_*(P) while E' points are nontrivial: probe separates components only, at cost >= projection by [#E'] (~1.5 us). Threshold: 0/1000 hits.

**What a proof will require.** Theorem: for l not dividing n and any isogeny phi on Jac(F)~E x E', the descent map vanishes on the image of E(F_p). Obligations: E(F_p)=Z/n gives E(F_p)/l=0; Lang's theorem H^1(F_p,E)=0; functoriality of the Kummer map under isogeny. Tools: Lang, Kummer sequence. Hardest: none; the only l seeing E is l=n, algebra dimension n^2-1.

**Proof status.** provable-now

---

## Weil-reciprocity sieve from quadratic characters of covers (Bruin–Stoll MW sieve, 2010)

*id:* `br-bruin-elliptic-m52-2` · *angle:* `br-bruin-elliptic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

**(a)** The Mordell–Weil sieve intersects images of C(F_q)→Jac(F_q)/N across local conditions. Finite-field analogue: for a bielliptic cover with branch divisor (A)+(A′)−2(O), the sign χ_u(P) = (u(P)|p) of the degree-2 function u says whether P lifts; k such covers give a 2^k-cell partition. A relation P₁+P₂+P₃=R would be sieved if Π_i χ_u(P_i) were determined by χ_u(R). Weil reciprocity gives Π u(P_i)/u(R) = f(A)f(A′)/f(O)²·(const), f the relation function — a square (hence a constraint) iff A=A′ is 2-torsion, which is not F_p-rational here. Replaces: the descent step, by a 1-bit early abort.
**(b)** k Jacobi symbols ≈ 150k ns per candidate vs 12 µs; a valid 1-bit sieve would halve S₄ calls (≈55 ms saving).
**(c)** Take u = x−c for 8 random c; on 2000 pipeline-verified relations compute s = χ(u(R))·Π χ(u(P_i)) and the bias |E[s]|. Gate: bias ≥ 0.2 for some u (would contradict the reciprocity computation above and be worth understanding).
**(d)** Kill: all biases < 3σ ≈ 0.07. Expected: kill by proof; the experiment is the check on the proof.

**Experiment.** Log 2000 pipeline-verified relations P1+P2+P3=R. For 8 random c in F_p compute s_c = (x_R-c | p) * prod_i (x_{P_i}-c | p); report mean bias and sigma = 1/sqrt(2000) ~ 0.022. On 100 relations compute the relation function f and check prod u(P_i)/u(R) = f(A)f(A')/f(O)^2 * (leading-coefficient constant) numerically.

**Measurable gates.**
- |E[s_c]| >= 0.2 for some c (>= 9 sigma)
- Weil reciprocity identity verified numerically on 100/100 relations
- Jacobi-symbol cost <= 150 ns each, 8 symbols <= 1.2 us per candidate
- a surviving bias must reproduce on an independent 2000-relation sample

**Kill.** max over 8 values of c of |E[s_c]| < 0.07 (3 sigma at 2000 samples) with the Weil identity confirmed 100/100: sign is governed by f(A)f(A'), not by R.

**What a proof will require.** Theorem: for u=x-c with A,A' not 2-torsion, E over relations of s_c is O(p^{-1/2}). Obligations: Weil reciprocity reduces s_c to chi(f(A)f(A'))*chi(const); g(P1,P2)=f(A)f(A') is a non-square function on E^2 (E[2](F_p)=0 since n odd kills the A=A' case); Deligne/Weil bound for multiplicative character sums on surfaces. Hardest: non-squareness of g.

**Proof status.** provable-with-effort

---

## Automorphism-forced residual pairs (Steiner complex of an involution)

*id:* `br-bruin-quartic-m52-2` · *angle:* `br-bruin-quartic-m52` · *from:* mythos-5-2 (bruin) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) Bruin–Lewis use the Steiner complex attached to an involution: bitangents pair up under σ, and σ-stable lines (the pencil through the isolated fixed point O_σ) cut C in two σ-orbits {P,σP},{R,σR}. If FB is σ-closed, the residual pair is in FB with probability B/p rather than (B/p)² — the only way to force residual ≤ 1 on a quartic. Replacement: relation walk restricted to a stable pencil.

(b) Pencil size ≈ p; expected forced relations p·(B/p)² = B²/p ≈ 1.1·10⁻³ per full pencil (≈ p·450 ns ≈ 16 min). Worse: push-forward. If τ is any involution of a Galois cover C→E normalizing the cover group, τ_E(x) = T − x with T ∈ E[2](F_p) = 0, so π(P)+π(τP)+π(R)+π(τR) = 2T = 0 identically. Automorphisms of order 3,4,6 need j ∈ {0,1728}; ours is generic. Theorem-level: every automorphism-forced family pushes to the zero relation.

(c) Construct C with Aut ⊇ ⟨σ,τ⟩ ≅ (Z/2)², C/σ = E (impose τ: x↦−x on Q₂,Q₄). Sample 10⁵ τ-stable lines, push forward, build the Z/n relation matrix on π(FB). Measurement: rank. Gate: rank ≥ 1.

(d) Kill if rank = 0 (predicted by the theorem; the experiment only guards against an implementation error in the push-forward).

**Experiment.** Construct C over the toy prime with Aut ⊇ <σ,τ>≅(Z/2)^2, τ: x↦−x imposed on Q2,Q4, C/σ=E. Enumerate 10^5 τ-stable lines through O_τ, compute the four intersection points, push forward via π to E, assemble the Z/n relation matrix over π(FB); compute rank mod n.

**Measurable gates.**
- rank >= 1 over Z/n on >= 10^5 pushed rows
- >= 1 row with nonzero coefficient outside the identically-zero pattern π(P)+π(τP)=0
- cost per stable line <= 450 ns

**Kill.** rank = 0 on 10^5 rows (predicted by the theorem); any nonzero row triggers an implementation audit, not revival, until the push-forward is verified against independent point addition.

**What a proof will require.** Theorem: for any involution τ of C normalizing the cover group of π: C→E, τ descends to τ_E(x)=T−x with T∈E[2](F_p)=0 since n is odd, hence π(P)+π(τP)=0 for every P and every τ-stable line pushes to the zero relation. Obligations: descent of τ (Galois theory of function fields), E[2](F_p)=0 (n odd). Hardest: none; the j∉{0,1728} check excludes higher-order automorphisms.

**Proof status.** provable-now

---

## Coverage relaxation for factor-base selection

*id:* `sq-constraint-solver-paradigms-m51-4` · *angle:* `sq-constraint-solver-paradigms-m51` · *from:* mythos-5-1 (sat) · *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1)

(a) The 0-1 decomposition problem has no useful LP/SDP relaxation (the group constraint is affine-free over R; the relaxed polytope is the whole simplex — provable, 2 lines). The only real-valued object is the coverage functional c(F) = |3F|/n. Maximizing c over |F|=B is a cubic 0-1 program with a natural Shor/SDP relaxation; Freiman–Ruzsa says additively structured F has small |3F|, so random F should be near-maximal. Replaces: the factor base.

(b) c(random) = 1−e^{−0.281} = 0.245. Any F with c ≥ 0.27 cuts probes by ~10%; the SDP itself (n variables) is infeasible, so only sampled candidates are priced: 0.6 s per candidate base at 10⁴ probes × 60 µs.

(c) Estimate c for 20 random bases and 20 structured bases (x-interval, union of Cl(O_K)-orbits, points with small Z[π]-conductor residue, Hamming-ball x-coordinates in the [31,21] code). Gate: max structured c ≥ 1.1 × mean random c.

(d) Kill if no structured base exceeds random by 10%, confirming random F is coverage-optimal to within the Chernoff noise (σ/μ ≈ 1% at these counts).

**Experiment.** Constant-factor (ceiling 0.281/0.245 = 1.147x on probe count, since c(F) <= C(B,3)/n). Compute c(F) exactly rather than by sampling: for each base F of B=1536 points, enumerate all C(1536,3) = 6.0e8 sums P1+P2+P3 (affine, incremental: fix P1+P2 then add each P3) and set a bit in a 2^31-bit (256 MB) bitmap indexed by discrete log mod n unavailable, so index by canonical hash of the point (x, sign y) into a 2^32-slot bitmap and count distinct hits; ~60-120 s per base. Bases: 20 random (uniform random points), 20 structured: x in an interval, union of orbits under the ring Z[pi] endomorphism of smallest conductor-residue, Hamming balls of x in the [31,21] code, and 2 deliberately additively structured controls (an arithmetic progression kP, k=1..1536, and a 2-dimensional progression) which Freiman-Ruzsa predicts to have c far below 0.245. Log |3F|, c(F), and for the walk-level check run 10^4 random R decompositions against the best structured base and the best random base to confirm the yield matches c(F). Budget: 42 bases x 2 min = ~1.5 h on 1 core.

**Measurable gates.**
- Random bases: c in 0.245 +/- 0.003 for all 20 (validates Poisson model 1 - exp(-B^3/(6n)))
- Arithmetic-progression control: c <= 0.15 (validates that the functional sees additive structure)
- Max structured c >= 1.1 x mean random c, i.e. >= 0.270
- Yield per probe over 10^4 decompositions on that base >= 0.27 and its membership test costs <= 1 us

**Kill.** No structured base reaches c >= 0.270 (10% over random); with exact enumeration the noise is zero, so a maximum structured c <= 0.26 kills the lead outright. Also kill if the only bases above 0.27 lack a sub-microsecond membership test.

**What a proof will require.** Theorem to prove: for F a uniformly random B-subset of the cyclic group E(F_p) of prime order n, |3F|/n = 1 - exp(-B^3/(6n)) + O(n^(-1/2) log n) with high probability, and for every B-subset |3F| <= C(B,3) + B(B-1) + B, so c(F) <= 0.281 and the achievable gain over random is at most 1.147x. Obligations: (1) second-moment/Janson bound for the random case (provable now, standard); (2) the trivial counting upper bound (provable now); (3) existence of B_3-type (3-Sidon) sets of size ~(6n)^(1/3) in Z/n for prime n with an algebraic membership test: Bose-Chowla gives B_3 sets only when n = q^3 - 1, and no explicit construction is known for prime n at this density. Tools: Janson inequality, Freiman-Ruzsa (shows structured bases lose), Bose-Chowla/Ruzsa constructions for the positive direction. Hardest: (3), and even if solved it yields at most a 15% probe-count reduction on a stage worth 111 ms, i.e. <= 17 ms.

**Proof status.** provable-now
