# Category-Theoretic Mechanisms for Prime-Field ECDLP — Bounded Report (Revision 2)

**Plan.** Three idea cards (relation-harvesting coend tool; charged-oracle lower bound; norm-functional reduction for structured bases), each with construction, boundary, hypotheses, charged costs, Rust experiment, Lean plan. Then SOTA map, ranked table, sources, verification queries. Everything unexecuted is [pcc:unverified]. No new PCC claim is made.

**Knowledge cutoff.** Self-reported ≈ mid-2025. Assessment date 2026-12-17 ⇒ ~18 months of literature unverified; I invent nothing post-cutoff.

**Baselines used throughout.** Prime-order subgroup ⟨P⟩ of order r ≈ p. Same-target rho with negation map: ≈0.89√r point additions (≈10 F_p mults each), O(1) memory, no setup. Best prime-field IC baseline: PKM/APS Gröbner decomposition over algebraic factor bases, which exceeds rho at every tested size (no asymptotic win recorded).

**Categorical content, stated once, non-decoratively.** The Semaev correspondence C₃ = {S₃(x₁,x₂,x₃)=0} ⊂ (P¹)³ is a span on the Kummer line K = E/±1. Composition of spans is computed by resultant (a coend); associativity of this composition is a *computational license* to reorder eliminations. Restriction to an algebraic factor base V(h) turns "product over the fibre" into the field/algebra **norm** N_{A/F_p}, and transitivity of norms (N_{A/F_p}=N_{B/F_p}∘N_{A/B}) is a second reordering license. Generic lower bounds are functorial in a cost specification (Grothendieck construction of adversaries over oracle/cost objects). Each card uses exactly one of these as the engine.

---

## CT-1 — Pushforward sumset polynomials H_k^F as coends: sign-free global relation harvesting and the sumset-collision audit

**Stage:** relation search + summation/elimination (also decomposition-probability audit).

**Object.** For a factor base F = {P₁,…,P_N} ⊂ E(F_p) and k ≥ 1, the *k-th pushforward sumset polynomial*
H_k^F(X) := ∏_{I} ∏_{ε∈{±1}^{k-1}} (X − x(P_{i₁} + ε₂P_{i₂} + … + ε_kP_{i_k})) over k-subsets I, deg H_k ≈ 2^{k−1}C(N,k).
Categorically H_k = (x)_* of the k-fold coend of C₃ restricted to F^k; concretely it is the resultant tower Res_Z(H_{k−1}(Z), S₃(Z, x_j, X)) aggregated over j, or simply the product tree over enumerated sums. New computable invariants: the **squarefree defect** D_k := gcd(H_k, H_k′) and the **mixed defect** gcd(H_k, H_l^{(Q)}).

**Why relations fall out.** A repeated root X₀ of H_k means two distinct signed k-sums share an x-coordinate ⇒ ±(sum₁) = ±(sum₂) ⇒ a 2k-term relation among F. Hence one squarefree computation harvests *all* 2k-term relations among F simultaneously, x-only, with no sign bookkeeping during collection.

**Construction (k=2; general k analogous).**
```
Input: E/F_p, F (N points with y), target Q, NTT-friendly p.
Setup:
  1. Enumerate 2-sums R_{ij}^± = P_i ± P_j (i<j); store x(R) -> (i,j,±) in table T (N^2 entries).
  2. H_2(X) := product tree over all (X - x(R))          // Õ(N^2)
  3. D := gcd(H_2, H_2')                                   // Õ(N^2); roots = collisions
  4. For each root X0 of D: look up T[X0] -> pairs {(i,j,s),(k,l,t)}; emit relation
     ±P_i ± P_j ∓ P_k ∓ P_l = O, resolve the 8 sign patterns by ≤4 point additions; verify.
  5. Sparse linear algebra over Z/r on the relation matrix (weight 4) -> logs of F mod r.
Online (target Q enters only via x_Q):
  6. H_2^{(Q)}(X) := Res_Z(H_2(Z), S_3(x_Q, Z, X)), computed by fast multipoint evaluation of H_2
     at the 2·deg(H_2) roots of S_3(x_Q, z, ·) in F_{p^2}                      // Õ(N^2)
  7. G := gcd(H_2, H_2^{(Q)}); any root gives Q = ±R ± R'; resolve signs; k := Σ logs.
  8. Check [k]P == Q else [−k]P == Q; else discard (failed trial, charged).
```
S₃ for y² = x³ + ax + b: S₃(x₁,x₂,x₃) = (x₁−x₂)²x₃² − 2((x₁+x₂)(x₁x₂+a)+2b)x₃ + (x₁x₂−a)² − 4b(x₁+x₂).

**Prior-art boundary.** Naive Semaev solves S_{m+1} per target under small-root constraints; Schroeppel–Shamir/Wagner k-list methods use hash tables and need no algebra. CT-1 replaces both by one global squarefree computation, works for *any* F (interval, μ_N, APS tower, random), and yields exact collision statistics. It advances the atlas records "decomposition-probability audits" (exact sumset-collision counts, not decomposition-probability models) and "naive Semaev" (global harvest vs per-target solve). It is not a hash-table 4-list method only in representation; asymptotically it is the same birthday barrier, and I say so. [pcc:unverified]

**Hypotheses.** H_A (anomaly): for structured F (μ_N: x^N = 1 with N | p−1; APS tower; interval [0,B]), the number of harvested 2k-relations deviates from the random-matched expectation N^{2k}/(c_k r) by a factor ≥ 2 reproducibly. H_0 (null): structured F match random F within sampling error (c₂ ∈ [3,8] to be measured). Expectation: H_0 holds [pcc:unverified]. What changes my mind: inflation z ≥ 4 across ≥20 seeds and 3 primes (inflation would mean structured sumsets collide more often ⇒ fewer trials per relation ⇒ a real IC lead); deflation would show sumset expansion, worsening IC.

**Charged cost (k general).** Setup: enumerate sums 2^{k−1}C(N,k) point additions; product tree + gcd Õ(2^{k−1}N^k/k!) field ops; memory ≈ N^k/k! field elements + table. Relations harvested ≈ N^{2k}/(c_k r). Needing N relations ⇒ N ≈ (c_k r)^{1/(2k−1)} ⇒ setup Õ(r^{k/(2k−1)}); linear algebra Õ(N²) (dominated for k ≥ 2). Online per target Õ(N^k) with success probability ≈ N^{2k}/r ≫ 1 (one trial). End-to-end Õ(r^{k/(2k−1)}): k=2: r^{2/3}; k=3: r^{3/5}; k=4: r^{4/7}; → r^{1/2} from above, memory r^{k/(2k−1)}. **Never beats rho; classification: heuristic/bounded tool + rigorous audit.** Versus the matched hash-table control: identical exponent; constant factor to be measured. [pcc:unverified]

**Experiment (Rust-first).** Frozen inputs: p ∈ {998244353, 2013265921} (NTT-friendly), curves y² = x³ − 3x + b with b the smallest ≥1 giving prime #E (counted by BSGS on #E, exact); N ∈ {2¹⁰, 2¹², 2¹⁴}; factor bases: (a) interval x ∈ [0,N′), (b) μ_N′ with N′ | p−1, (c) random (ChaCha20 seeds 0x5EED0001..0x5EED0014), (d) adversarial: F chosen as a 2-sumset-closed-ish set (F = A ∪ (A+A) for small A) as a positive control that *must* inflate. Controls: hash-table 4-list harvester on the same F. Support gate: harvested relation count agrees with hash-table control exactly (bijection check) on all seeds. Kill: polynomial route >10× slower than hash-table at N=2¹⁴ ⇒ keep hash-table for audits; H_A dead if |z| < 3 on all structured bases. Cap: 1 CPU-day, 64 GB. Artifacts: relation lists, root→pair tables, per-seed counts, c₂ estimates, timings, commit hash.

**Lean 4 plan.** Define `semaevS3 (a b : F) : MvPolynomial (Fin 3) F`; prove `semaev_vanish`: for affine points on `WeierstrassCurve.Affine` with P₁+P₂+P₃=0, S₃(x₁,x₂,x₃)=0 (explicit polynomial identity from Mathlib's addition formulas, cases x₁=x₂ etc.). Define `H k F` as `Finset.prod` over signed tuples; prove `repeated_root_iff_collision` (`Polynomial.rootMultiplicity` ≥ 2 ⇔ two distinct tuples with equal x) and `collision_gives_relation` (equal x ⇒ equal up to sign ⇒ signed 2k-term relation). Hardest missing lemma: the converse of `semaev_vanish` (S₃=0 ⇒ ∃ signs with ±P₁±P₂±P₃=0, needing the Kummer-line fibre argument and x-coordinate characterization of ±). Heuristic count N^{2k}/(c_k r) is an explicit hypothesis, not formalized. [pcc:unverified]

---

## CT-2 — Charged Decomposition-Oracle generic model (CDO): a per-decomposition cost gate, functorial in the oracle cost

**Stage:** rigorous lower bound / compositional certificate.

**Object.** A family of Shoup–Maurer generic models indexed by a cost specification. Group: labels σ:Z/r→S random injection. Adversary gets σ(1), σ(x) (x = log Q), oracles: ADD/NEG (cost 1 each); SAMPLE_F(i) returning the label of an unknown-log point s_i ∈ F (uniform in Z/r, independent of x; models hash-to-structured-set) at cost c_s; DEC(target label, m) returning **one** uniformly random m-multiset of previously sampled labels summing to the target, or ⊥, at cost c(N,m) where N = number of sampled labels. The Grothendieck construction over the preorder of cost tuples (c_s, c) makes "lower bound" a monotone functor; composition rule below is its functoriality.

**Theorem (to prove; [pcc:unverified] until proven).** Let the adversary make t ADD/NEG, N SAMPLE, q DEC calls and output x′. Then
Pr[x′ = x] ≤ (t + N + mq)²/r + Σ_{calls} min(1, N_j^m/(m!·r))·[rank condition],
and in expectation, success with constant probability requires q ≥ (N′ + 1)·max(1, m! r/N^m) where N′ is the number of distinct sampled labels occurring in returned decompositions (x is undetermined over Z/r until the linear system in unknowns (s₁..s_N, x) has x in its row space, which needs ≥ N′+1 independent equations; each DEC success yields ≤ 1 equation; ADD/NEG yield equations only among known combinations). Since returned decompositions are uniform, N′ ≥ min(N, mq_succ)·(1−o(1)).

**Corollary (gate).** Total charged cost ≥ min( ≈0.89√r , min_N [ N c_s + (N/m)·max(1, m! r/N^m)·c(N,m) + LA(N) ] ). Hence any IC with arity-m decompositions over a base of size N = r^{1/m} beats rho only if [pcc:unverified]
c(N, m) < N^{m−1}/((m−1)!·√r) = N^{m/2−1}/(m−1)!.
m=3: c < √N/2; m=4: c < N/6; m=6: c < N²/120. **Composition rule:** if DEC is implemented via a sub-oracle (e.g., polynomial-system solve with proven cost c_solve(deg, vars)), substitute c ≥ c_solve; bounds compose because the indexing is a functor on cost preorders.

**Construction/pseudocode (proof skeleton).** Simulator keeps for each label a linear form L = u + v·x over Z/r plus one fresh symbol per SAMPLE. DEC answers ⊥ unless some m-multiset's forms *formally* sum to the target's form; on formal equality it returns a uniformly random such multiset. Failure events: (i) two distinct forms agree at (x, s) — probability ≤ 1/r per pair; (ii) a DEC query where some non-formal multiset sums to the target at (x,s): ≤ N_j^m/(m!·r) per query (union bound over multisets). The output check [x′]σ(1) = σ(x) is the challenger's verification; Q enters only through its label.

**Prior-art boundary.** Shoup 1997 / Maurer 2005 (no oracles), Yun 2015 (multiple DLP), FKL 2018 (algebraic group model). None charge an unknown-log structured sampler plus a per-decomposition oracle, and none state the per-decomposition gate. Advances atlas "generic-oracle bounds": the new content is the *rank/N′ lemma* (information must be paid per factor-base element) and the composition rule; without the rank lemma the naive bound q ≥ r/N^m is far too weak (a "free, all-decompositions" oracle gives r^{1/(m+1)}).

**Hypotheses.** H (theorem holds with the stated constants). Null: an adversary within the model beats the bound (e.g., by adaptively choosing per-call sub-bases, or by mixing known-log labels into the base so that one decomposition pins x). What changes my mind: a counterexample strategy in the simulator; in particular the "known-log pollution" strategy is anticipated and handled by charging known-log labels as ADD outputs (they cannot be structured), but if the model needs a separate restriction, the theorem statement changes. [pcc:unverified]

**Charged cost model.** This is a lower bound, not an algorithm: cost = proof effort. Its use is as an audit gate: any proposal must exhibit c(N,m), c_s, LA(N) and pass the inequality. Classification: **rigorous lower bound (model-relative)**.

**Experiment / proof obligation.** (1) Write the proof (target: 6 pages). (2) Rust model-checker: implement the CDO model on Z/r, r ∈ {2²⁰+7-ish primes}, oracle enumerating decompositions exactly (brute force), three adversaries: standard IC, adaptive sub-base adversary, BSGS-with-DEC adversary, plus a random-strategy null; 50 trials each, seeds 0xC0DE0001..0xC0DE0032; record q, t, N′, success. Support gate: all strategies satisfy the inequality with slack ≥ 1 (log scale). Kill: any adversary violating it ⇒ theorem false as stated (bug or real), archive the trace. Cap: 1 CPU-hour. Artifacts: traces, inequality ledger, proof draft.

**Lean 4 plan.** Model as a state monad over a finite probability space (`PMF` from Mathlib); define the simulator and the real game; prove `view_indistinguishable_unless_bad` (a Schwartz–Zippel-type bound for linear forms over `ZMod r`), `bad_prob_le` (union bound: `PMF`/`Finset.sum` manipulations), and `rank_lemma` (if x is determined by the system then ≥ N′+1 independent equations: `LinearMap.range`/`Module.rank` over `ZMod r`). Hardest missing lemma: the adaptive union bound for DEC (the candidate multiset count depends on adversary choices made after earlier oracle answers) — needs a martingale-free "bad-event is determined by the transcript" argument. No known Mathlib formalization of Shoup's bound as of cutoff [unverified]. [pcc:unverified]

---

## CT-3 — Norm-functional reduction for algebraic factor bases: sumset membership = vanishing of N_{F_p[μ_N^k]/F_p}(S_{k+1}), Lucas peeling, and elimination-order optimization

**Stage:** summation/elimination + point decomposition for PKM/APS-type bases; also an algebraic-complexity lower-bound target.

**Object.** Let F = {P : x(P)^N = 1} (N | p−1; APS towers analogous with h in place of x^N−1). For target x_Q define the **norm functional**
𝒩_k(x_Q) := N_{A_k/F_p}( S_{k+1}(ζ₁,…,ζ_k, x_Q) ), A_k := F_p[ζ₁..ζ_k]/(ζᵢ^N − 1) ≅ F_p[μ_N^k].
Fact: 𝒩_k(x_Q) = ∏_{ζ∈μ_N^k} S_{k+1}(ζ, x_Q) = 0 ⇔ ±Q is a signed k-sum of F-points (modulo the degenerate Semaev cases, which are finitely many and checked separately). So **k-sumset membership is the vanishing of the norm of a 3^k-sparse element of an abelian group algebra**, and the PKM system {S_{k+1}=0, ζᵢ^N=1} is replaced by evaluating one functional. New computable identities:
(a) **Lucas peel.** For any ring R and quadratic f = aζ² + bζ + c ∈ R[ζ]: Res_ζ(ζ^N − 1, f) = c^N − 𝒮_N + a^N where 𝒮_N = a^N(ρ₁^N+ρ₂^N) is computed by the homogeneous Lucas chain 𝒮_{2n} = 𝒮_n² − 2(ac)^n, 𝒮_{2n+1} = 𝒮_n𝒮_{n+1} + b(ac)^n (sign conventions fixed in code), i.e. O(log N) multiplications in R. Applied with R = F_p[μ_N^{k−1}] this eliminates one μ_N-dimension in O(log N) ring ops instead of N.
(b) **Reordering licenses.** Coend associativity (S_{k+1} as any resultant tree of S₃'s) and norm transitivity let us choose the elimination tree; every tree has an explicit cost functional (ring dimension × degree growth).

**Construction (k=2 and k=4).**
```
k=2 membership test, cost Õ(N):
  R := F_p[ζ']/(ζ'^N − 1); view S_3(ζ, ζ', x_Q) = a(ζ')ζ² + b(ζ')ζ + c(ζ')   (a,b,c ∈ R quadratic)
  G(ζ') := c^N − 𝒮_N + a^N  via Lucas chain in R              // O(log N) R-mults, each Õ(N)
  𝒩_2(x_Q) := Res_{ζ'}(ζ'^N − 1, G(ζ'))                           // half-gcd, Õ(N)
k=4 via balanced tree, cost Õ(N^2) after Õ(N^2) setup:
  H_2(Y) := ∏_{ζ∈μ_N} G(ζ, Y)  (explicit, degree ≈ 2N^2, product tree)
  𝒩_4(x_Q) := ∏_{(ζ3,ζ4)∈μ_N^2} Res_Y(H_2(Y), S_3(ζ3,ζ4,Y))       // multipoint eval of H_2 at 2N^2 points
Decomposition (after a zero): gcd(H_2, H_2^{(Q)}) as in CT-1 step 6–8; final check [k]P = ±Q.
```
Q enters only through x_Q in the argument of the norm.

**Prior-art boundary.** PKM 2016 and APS 2018 pose the same membership question as a Gröbner-basis problem and report no gain; FGHR 2014 reduce degrees by symmetry (extension/binary fields). CT-3 advances the atlas record "PKM/APS" by (i) replacing solving with norm *evaluation*, (ii) the explicit O(log N) Lucas peel of one dimension (classical resultant-with-binomial trick, applied here for the first time to Semaev restrictions, to my knowledge [unverified]), and (iii) turning "which elimination order" into a finite optimization with a computable cost exponent. It is distinguishable from CT-1 (arbitrary bases, harvest) by being an *evaluation-without-expansion* question on structured bases.

**Hypotheses.** H_0 (barrier): for every elimination tree, the exponent of evaluating 𝒩_k over F_p[μ_N^k] is ≥ ⌈k/2⌉ (generic meet-in-the-middle), so no gain over hashing. H_1: some tree combined with Lucas peels achieves exponent < k/2 − 1 for some k (the CT-2 gate: m=k, c < N^{k/2−1}/(k−1)!). Expectation: H_0 [pcc:unverified]. What changes my mind: an explicit tree with exponent ≤ k/2 − 1 − ε passing numerical validation, which would make prime-field IC over μ_N bases beat rho — so the stake is high and the prior is low.

**Charged cost.** Setup: H_{⌊k/2⌋} explicit, Õ(N^{⌊k/2⌋}) time and memory. Online membership Õ(N^{⌈k/2⌉}); decomposition (gcd + table) same. Relation collection: N relations × (k!·r/N^k) trials ⇒ with N = r^{1/k}: Õ(k!·N^{1+⌈k/2⌉}) = Õ(r^{(1+⌈k/2⌉)/k}): k=4: r^{3/4}; k=6: r^{2/3}; k=8: r^{5/8} — **worse than rho under H_0**, consistent with the CT-2 gate. Classification: asymptotic-if-H_1, otherwise a rigorous obstruction target. Memory r^{⌊k/2⌋/k} ≈ √r.

**Experiment (Rust-first).** (1) Validate the Lucas-peel identity: p = 998244353, N ∈ {2⁸..2¹⁴} with N | p−1, random x_Q (seeds 0x1DEA0001..0x1DEA0010), compare 𝒩₂(x_Q) with the brute-force product over μ_N² and with a hash-table 2-sumset test on actual points; gate: exact agreement, 100%. (2) Tree enumeration: for k ≤ 6 enumerate all resultant trees and both elimination orders per node, compute the exponent under the cost model (ring dimension × max degree, Lucas peel allowed only for quadratic-in-ζ nodes); output the minimum. Kill: min exponent = ⌈k/2⌉ for all k ≤ 6 ⇒ H_1 dead for these k; retain H_0 as the formal obstruction target. (3) Adversarial null: random 9-coefficient biquadratics replacing S₃ (no curve structure) — if any tree beats ⌈k/2⌉ there too, the gain is not curve-specific. Cap: 2 CPU-hours. Artifacts: identity checks, tree/exponent table, code hash. [pcc:unverified]

**Lean 4 plan.** Prove `resultant_binomial_eq_norm`: Res(ζ^N − c, f) = lc(f)^N·∏_{f(ρ)=0}(ρ^N − c) (needs resultant theory; Mathlib's resultant support is limited/recent — verify); `lucas_chain_correct` over an arbitrary commutative ring (pure recurrence algebra, straightforward); `norm_trans` from Mathlib (`Algebra.norm_norm` for towers); `membership_iff_norm_zero` from CT-1's `semaev_vanish` and its converse. Hardest missing lemma: the Semaev converse with degenerate cases, shared with CT-1; second hardest: resultant ↔ product-over-roots in a splitting algebra that is not a field (F_p[μ_N^{k−1}] is étale but not a domain), requiring `Algebra.norm` over products of fields. [pcc:unverified]

---

## State-of-the-art map (category: math.CT applied to prime-field ECDLP)

- **Adjunction Res_{F_{p^k}/F_p} ⊣ base change (Weil descent / GHS).** Over F_p the restriction functor is the identity (F_p is initial among char-p fields); going *up* embeds the DLP in E(F_{p^k}) of size p^k where Gaudry/Diem IC costs Õ(p^{k−1}) ≥ p ≫ √p. Rejected as a card; it is the categorical statement of why descent fails for prime fields (atlas: isogeny/higher-genus).
- **Isogeny category (volcanoes).** All morphisms are isomorphisms on the r-torsion; transport changes only constants of the factor base (atlas-covered).
- **Torsion-lift functor E(F_p) → Ẽ(Z/p²)_tors (étale torsion lifts uniquely; computable via [1−n·n⁻¹ mod p^k]).** Gives a homomorphic second p-adic coordinate; the lifted Semaev condition mod p² adds only a *linear* condition on lift choices and no algebraic constraint on E(F_p) itself; collapses to the anomalous case. Rejected (atlas: Xedni/p-adic).
- **Coend/resultant structure of summation polynomials** (Semaev 2004; FGHR 2014 symmetries): the engine of CT-1/CT-3.
- **Group-algebra norms for algebraic bases** (PKM 2016, APS 2018 as Gröbner problems): CT-3 reformulation.
- **Generic models** (Shoup 1997, Maurer 2005, Yun 2015, FKL 2018): CT-2 extends with charged oracles.
- **Generic k-list bounds** (Schroeppel–Shamir 1981; Wagner 2002 needs linear structure, absent here): the barrier CT-1/CT-3 reproduce.

## Ranked table (expected information gained per unit cost)

| Rank | ID | Stage | Class | Expected outcome | Cost | Info/cost |
|---|---|---|---|---|---|---|
| 1 | CT-1 | relation search / audit | heuristic tool + rigorous identities | H_0 (no anomaly); exact c_k constants; reusable harvester | 1 CPU-day | High (cheap, decisive, reusable) |
| 2 | CT-2 | lower bound | rigorous, model-relative | theorem + per-decomposition gate c(N,m) < N^{m/2−1}/(m−1)! | ~1 week proof + 1 CPU-h | High (audits all future IC proposals) |
| 3 | CT-3 | summation/elimination | asymptotic-if-H_1 else obstruction target | H_0 likely; Lucas peel verified; tree exponents = ⌈k/2⌉ | 2 CPU-h + analysis | Medium (low prior of win, high stake) |

End-to-end: none of the three claims a sub-√r algorithm; CT-1 and CT-3 are bounded above by rho under their null hypotheses; CT-2 explains quantitatively why.

## Sources checked (stable where known)

- I. Semaev, "Summation polynomials and the discrete logarithm problem on elliptic curves," IACR ePrint 2004/031. [pcc:unverified]
- P. Gaudry, "Index calculus for abelian varieties of small dimension and the elliptic curve discrete logarithm problem," J. Symbolic Comput. 44 (2009) 1690–1702.
- C. Diem, "On the discrete logarithm problem in elliptic curves," Compositio Math. 147 (2011) 75–104.
- J.-C. Faugère, P. Gaudry, L. Huot, G. Renault, "Using symmetries in the index calculus for elliptic curves discrete logarithm," J. Cryptology 27 (2014) 595–635.
- C. Petit, M. Kosters, A. Messeng, "Algebraic approaches for the elliptic curve discrete logarithm problem over prime fields," PKC 2016, LNCS 9615 (ePrint number unverified).
- A. Amadori, F. Pintore, M. Sala, "On the discrete logarithm problem for prime-field elliptic curves," Finite Fields Appl. 51 (2018) 168–182.
- S. Galbraith, P. Gaudry, "Recent progress on the elliptic curve discrete logarithm problem," Des. Codes Cryptogr. 78 (2016) 51–72.
- V. Shoup, "Lower bounds for discrete logarithms and related problems," EUROCRYPT 1997, LNCS 1233.
- U. Maurer, "Abstract models of computation in cryptography," IMA Cryptography and Coding 2005, LNCS 3796.
- A. Yun, "Generic hardness of the multiple discrete logarithm problem," EUROCRYPT 2015.
- G. Fuchsbauer, E. Kiltz, J. Loss, "The algebraic group model and its applications," CRYPTO 2018.
- R. Schroeppel, A. Shamir, SIAM J. Comput. 10 (1981) 456–464; D. Wagner, "A generalized birthday problem," CRYPTO 2002.
- D. J. Bernstein, T. Lange, "Computing small discrete logarithms faster," INDOCRYPT 2012.
- J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed. (fast multipoint evaluation, resultants, half-gcd).
- Mathlib: `WeierstrassCurve.Affine` (group law), `Algebra.norm`, `Algebra.norm_norm`, `PMF` (status of `Polynomial.resultant` unverified).

## Post-cutoff verification queries (to run before any escalation)

1. "sumset polynomial squarefree collision elliptic curve relation harvesting prime field 2025 2026"
2. "generic group model decomposition oracle lower bound index calculus elliptic curve 2025"
3. "Petit Kosters Messeng follow-up prime field ECDLP algebraic factor base 2025 2026"
4. "Semaev summation polynomial multiplicative subgroup factor base resultant Lucas sequence norm"
5. "Amadori Pintore Sala tower factor base ECDLP extension 2025"
6. "Lean 4 Mathlib resultant polynomial 2025; Mathlib Semaev polynomial; formalization generic group model lower bound Lean Coq Isabelle"
7. "elimination order resultant tree summation polynomial complexity ECDLP 2025"
8. "ECDLP prime field index calculus record 2025 2026 (any sub-√p claim)"
