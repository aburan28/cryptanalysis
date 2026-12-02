# IMPLEMENTATION MANIFEST — the genus-4 (2,2,2,2)-isogeny walk (DLP weak transfer)

Consolidated 2026-11-29. Every formula below is DERIVED and VALIDATED numerically over ℂ in this
project, with passing checks and failing controls; the validating script is named. Conventions and
reproducibility warnings at the end. Open items (no validated formula yet) are marked **OPEN**.

## 0. The object

Given a hyperelliptic genus-4 curve H/F_q (y² = f(x), deg f = 9 or 10) and a DLP in Jac(H)(F_q),
walk the (2,2,2,2)-isogeny graph of A = Jac(H) through non-Jacobian ppavs until the Schottky–Igusa
form vanishes, reconstruct the curve C' (non-hyperelliptic, plane quintic), transfer the DLP and run
Diem's index calculus at exponent 2 − 2/(5−2) = 4/3 (vs 3/2 direct). Heuristic walk length ≈ 3q
(the density is (1/2)q^{−1} proved on average; concentration empirically at Poisson level).

## 1. State

The level-4 null point Q[c] ∈ P^{255}, c ∈ (Z/4)^4 (projectively 136 coordinates), plus the
Frobenius/descent bookkeeping (field of definition, Galois action) — **OPEN** (Frobenius part).

## 2. START (from the curve)  [validated: impl_m3/guardia_check*.py, rs_g4.sage]

For each 5+5 partition S (4 finite branch points + ∞ vs the other 5) of the 10 branch points:
   |θ[w_S]⁴| = c·|V(S)·V(S^c)|,  V = Vandermonde (over the finite points of each side),
an exact rational function of the branch points; 126 nonzero constants + 10 identically zero.
   θ[w_S]⁴ = ±c·V(S)V(S^c): 126 SIGNS, constrained by the quartic Riemann relations (Sec. 5).
Then the lifted 256 level-(2,2) constants: V[α, β₀+2k] = (−1)^{α·k}V[α,β₀] (deterministic),
odd characteristics vanish; Q = Σ_α V[α, b] (quartering (D2)). **OPEN**: the sign SOLVER.

## 3. STEP — standard kernel  [validated: impl_m3/quartering2.py, isogeny_diag2.py, impl_m5/*]

Domain → codomain (= period halving analytically). From the domain level-4 null Q:
1. V = quartering inverse (D1): V[α,b] = (1/16)Σ_β (−1)^{α·β}Q[b+2β]  (b lifted ∈ (Z/4)^4).
2. a_ε = V[ε, 0] (the 16 first-kind = level-2 null point).
3. (DUP) V′[α,β′]² = Σ_ε (−1)^{β′·(α⊕ε)} a_ε a_{α⊕ε}   (block form (1/16)H of autocorrelations).
4. (M) V′[α,0]·V′[α,β′] = Σ_ε V[α⊕ε,β′]V[ε,β′]  — fixes all within-block signs intrinsically.
5. 16 anchor signs (the codomain level-2 null point signs) — the ONLY sign problem per step;
   constrained by the Riemann relations; 10 of 15 free after constraints (Dartois Rem. 18). **OPEN**: solver.
6. Q′ = Σ_α V′[α,b] (quartering (D2) at the codomain).
Cost: linear algebra + 16 square roots; coefficients ±1/16; no kernel points, no det factors, no ζ₈.
Validated end-to-end Q → Q′ to 4.5e-15 (impl_m5/t2_compose.py), and downstream Igusa-J matches.

## 4. STEP — arbitrary kernel (2294 others)  [validated: impl_m4/*]

Structure change making the kernel standard (Sp₈(Z) action, BFS word ≤ 10 from 14 generators;
all 2295 Lagrangians reached), then Sec. 3, then the inverse structure change on the codomain.
Transformation rules (κ ∈ μ₈): S: m ↦ (b;a), κ = e^{−2πi a·b}; T_B: m ↦ (a; b+Ba+diag(B)/2),
κ = e^{−πi aBa − 2πi a·diag(B)/2}·(reduction sign); D_L: θ[a;b](0|LτLᵀ) = θ[Lᵀa; L⁻¹b](0|τ).
**OPEN over F_q**: μ₈-rationality of the 15 relative multipliers.

## 5. JACOBIAN TEST  [validated: impl_m3/schottky_acid.py, j_from_level4.py, riemann_check.py]

From Q: the 136 even constants via (D1); Igusa J = π₁²+π₂²+π₃²−2(π₁π₂+π₁π₃+π₂π₃), πᵢ = products
over the CKS azygetic cosets (impl_m3/schottky_*.py has the 24 characteristics). J = 0 iff the
ppav is in the closure of the Jacobian locus: smooth-curve Jacobians AND decomposables qualify
(decomposables split the DLP — even better; detect them by the vanishing pattern, e.g. 55/136 for
E⁴). Negative controls must be INDECOMPOSABLE non-Jacobians (dim-4 Pryms via Schottky–Jung, or a
cubic-threefold intermediate Jacobian) — products are NOT controls. **OPEN**: constructing the
Prym control over F_q.
The Riemann relations (validated, 8.9e-16): (Σ_{t∈{0,2}⁴} χ(t)Q[i+t]Q[j+t])(Σ_t χ(t)Q[k+t]Q[l+t])
= (same with i′=m−i, …), i+j+k+l = 2m in (Z/4)⁴ — these are the sign constraints of Secs. 2/3.

## 6. TARGET — reconstruction  [**OPEN**: port of Hanselman–Pieper–Schiavone (Magma→Sage)]

Ten steps (tritangents via Fay, Schottky–Jung square roots, Aronhold–Weber, linear algebra,
Cayley cubic); needs the 136 constants with correct signs + descent data. Lehavi's method has an
error (HPS §1.3). Estimated 3–5 days of expert porting.

## 7. Conventions and reproducibility

- θ[a;b](z|τ) = Σ_n exp(πi(n+a)ᵀτ(n+a) + 2πi(n+a)ᵀ(z+b)); second characteristic LIFTED (mod 4 at
  level 4); bit i = coordinate i (LSB). WARNING: itertools.product tuples are MSB-first — mixing
  orderings silently permutes characteristics (found and fixed in impl_m5).
- Sample period matrices SYMMETRICALLY: A = r.uniform(...); X = (A+A.T)/2 + 1j·diag(pos). (A
  non-symmetric-sampling bug corrupted three earlier experiments; all were redone — see
  RESEARCH_NOTE 21(c).)
- Vanishing pattern of a hyperelliptic genus-4 Jacobian: exactly 10 of the 136 even constants.
- Analytic models: standard kernel = period halving τ ↦ τ/2 (Riemann form ×2); K₁ = ⟨b_i/2⟩ kernel
  has codomain period −τ⁻¹/2; general kernel = structure change (NOT γ·(τ/2) naively).

## 8. STATUS UPDATE (finite field, F_19) - what now exists and runs

CORE (impl_fq/core/, 33/33 tests, C cross-checks to 1e-15): field.py, theta_maps.py, step.py,
schottky.py, riemann.py (CORRECT characters), thomae.py, structure.py. Scalar-agnostic: runs over
the pure-Python F_{q^2}, over Sage GF(q^k), and over C.

START (impl_fq/transport_start.py, walk_fq5.sage): by transport from C. Ratios
theta_m/theta_{m0} = zeta_m (W_S/W_{S0})^{1/4}, zeta_m in mu_8 (all 126); over F_p fix 4th roots
rho_p of the primes (and -1 = zeta8) and take prod rho_p^{e}. Certified over F_{19^2}: 426
relation instances, 0 violations; J = 0; Mumford-Poor 10 vanishing. (Experiment-enabler; the
production start is the F_q-native dictionary structure - open.)

STEP, standard kernel (impl_fq/walk_fq5.sage): (DUP) -> anchor squares D_al; anchors b_al =
sqrt(D_al) in GF(19^{2^k}) (tower built on demand: 19^4, 19^8, ...); W[k4,al] = liftsign *
M[al,bpr]/b_al; Q' = E.W over the 2^16 sign patterns; filter by ~30 mixed nontrivial-character
instances of the codomain's own relations -> exactly 2048 = 2^11 patterns (the quadratic-form coset
= level-4 structure group); take any; V' = M/b on the even support. Certified: steps 1 and 2 pass
142/142 and 144/144 instances, J != 0.

CORRECTIONS since Secs. 2-5 above: the Riemann character sign is (-1)^{sum (t_k/2) chi_k}; the
z=0 quartic relations ARE a complete certificate (they detect every single wrong phase); the
anchors per step are determined up to the harmless structure-group coset; no point-level machinery
is needed for signs. The 16 "free" anchor signs of Sec. 3 are NOT free - they are pinned up to the
2^11 coset by the codomain's relations.

## 9. What is NOT yet done (the honest list)
(i) ARBITRARY KERNELS at level 4: DONE (impl_m6: structure changes S/T_B/D_L on the lifted (2,2) arrays,
    validated vs the direct series to 1e-15 and vs explicit lattice quotients to 1e-15; anchor cosets of 2^10).
    The word->kernel order was corrected (30(h)): use lagrangian_words_rev.pkl (reversed words).
(ii) F_q-RATIONAL START STRUCTURE + Frobenius bookkeeping: with the transported structure the field
    of the state grows by a quadratic extension at (almost) every step. A dictionary-structure start
    with its Galois action would keep the walk in a fixed field. (The dictionary period matrix by
    direct integration is parked: the nested dumbbell b-cycles are not symplectic.)
(iii) Reconstruction port (Hanselman-Pieper-Schiavone): WORKING for non-hyperelliptic targets (hps/). The port
    reconstructs a generic genus-4 curve from its theta constants end-to-end on the modular example: rank(N)=9 with
    gap 3.3e-118 (120 digits) and 1.2e-297 (300 digits), smooth quadric rank 4, genuine cubic, 20/20 tritangent
    planes tangent. The correspondence was derived from the Aronhold system (matches Magma exactly); block (6)
    resolved numerically (published alpha67 formula measurably wrong, 7 degrees); a real ComputeCurve bug fixed.
    Remaining: the rational reconstruction/L-polynomial check needs the Siegel-reduced frame (LLL on Im tau; next
    step). The HYPERELLIPTIC case uses inverse Thomae (impl_fq/reconstruct.py) to 1e-11 on two curves. The Schottky
    test over C must use the scale-invariant ratio |J|/max|pi|^2 (see RESEARCH_NOTE 30(q)).
(iv) Hitting-time experiment: the certified walk over F_19/F_31/F_59 reaches hyperelliptic Jacobians at
    steps 2 and 4 (genuine, prime-independent). The CORRECTED FULL CENSUS (4 curves x 2295 kernels, 2-3 primes,
    22 950 pairs) finds ZERO genuine Jacobian quotients. The Schottky zeros split: (i) nz = 136 states with no
    vanishing constants are accidental zeros of a nonzero value (over C the J ratios are 0.3-1.5; rate ~0.6-0.8/p);
    (ii) states with a vanishing constant in each of the three CKS cosets (nz = 126 "hyperelliptic-pattern" states,
    the walk's hits, the triple hit) have J = 0 TRIVIALLY (all three coset products vanish) - they are theta-null
    ppavs, not Jacobians. Genuine Jacobians have their zeros in a single coset ([2,0,0]). See RESEARCH_NOTE 30(q)-(t).
(v) Production start over F_q without the complex detour (Dartois Alg. 4 / 8-torsion).

## 10. CORRECTIONS AND VERIFIED STATE (2026-11-30 evening) - supersedes the census claims of Sec. 8

1. RACE. `full_count.sage` (3 primes) and `full_count2/3.sage` wrote and loaded SHARED temp files while running
   concurrently: all primes of a curve ran one computation and "curve 3" ran curve 2's data. Fixed: per-curve,
   per-prime temp names + assertions on loaded branch points and prime (`full_countR*.sage`). Old files in
   `impl_fq/racy_old/`. The q-independence reported in Sec. 8 was an artefact of this race.
2. WORD -> KERNEL. Each structure-change rule is psi_g = gamma_g^T ("new index -> old index"); the step for
   [g1..gn] therefore quotients by gamma_w^T(a;0) = psi_{g1} o ... o psi_{gn}(K_std): the fold in REVERSE letter
   order. The BFS recorded the forward fold, so the 2295 dict words quotient by only 538 distinct kernels.
   Verified independently over C by explicit lattice quotients (`impl_fq/verify_kernel.py`, 8 decisive words,
   1e-15 vs 0.1-0.4 for the wrong candidate) and by a basis-change test. Fix: `build_rev_words.py` ->
   `lagrangian_words_rev.pkl` (reversed words, recomposed (P,E)); the step with these quotients by the tracked
   Lagrangian. Consistency: 12/12 words agree between old word w and the revised word for its true kernel.
3. DICTIONARY. `kernel_types2.py`: linear characteristic -> 2-torsion dictionary z_c = e_{S(c)} + e_{K0}; all
   2295 Lagrangians isotropic (4 curves); N_S = N_1 o S under tau -> -tau^-1; kernel types 945 + 1350 only.
4. CENSUS RESULT (reversed words, race-free, first ~100 kernels per run; full runs in progress): Schottky hits
   are PRIME-DEPENDENT (same kernel: clean valid coset with J = 0 at q = 31, J != 0 at q = 59) => accidental zeros
   of a nonzero Schottky value (rate ~1/p). No genuine non-hyperelliptic Jacobian quotient found. The Sec. 8
   "10 / 24 q-independent Jacobian neighbours" and the one-step-transfer claim are WITHDRAWN.
5. STILL VALID: certified starts (11 (curve, prime, basis) combinations, 0 violations); certified steps; the
   2-adic tower observation; the random walk over F_19 reaching hyperelliptic-pattern Jacobian states from
   non-Jacobian states (being re-checked at q = 31, 59 for prime-independence: `walk_rand3_p*.sage`,
   `census_state_p.sage`).
