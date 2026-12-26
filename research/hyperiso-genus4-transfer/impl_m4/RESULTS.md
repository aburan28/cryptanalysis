# impl_m4/RESULTS.md — Theta STRUCTURE-CHANGE formulas for (2,2,2,2)-isogeny walks on genus-4 ppavs

Session 2026-11-29. Code: `common.py`, `t1_tables.py`, `t2_bfs.py`, `t3_g1.py`, `t3_k1.py` (logs `*.log`).
Everything below is backed by a passing numerical check over C (random **symmetric** period matrices,
sampled `A=r.uniform(...); X=(A+A.T)/2; tau=X+1j*diag(pos)` — impl_m3 convention) AND by a failing
control. This closes the last formula layer identified in RESEARCH_NOTE.md Sec. 21(f).

## 0. Conventions (pinned by the validated impl_m3 machinery; reused unchanged)

* Lattice in C-R form `A = C^4/(ΩZ^4 + Z^4)`, a-cycles `a_i = Ωe_i`, b-cycles `b_i = e_i`, period `Ω`.
  Level-2 null point at period τ: `null(τ)_ε = θ[ε/2; 0](0|τ)`, ε ∈ (Z/2)^4 (bit i = coordinate i).
  Validated standard Hadamard step (21(d)): kernel `K0 = ⟨a_i/2⟩ = ⟨Ωe_i/2⟩`, codomain period `Ω/2`,
  `(H a)_χ² = (H b²)_χ`, `H_{χ,ε} = (−1)^{χ·ε}`, `H² = 16·I`.
* A 2-torsion point `x = Ω(m/2) + n/2` has coordinates `(m;n) ∈ F_2^8` (m = Ω-part, n = Z-part).
  Kernels = Lagrangians of `F_2^8` for `ω((m;n),(m';n')) = m·n' + n·m'` (Weil pairing). 2295 of them.
* Characteristics `m = (a;b)`, half-integral; canonical reps entries in {0,1/2}.
  `θ[a;b+β] = e^{2πi a·β}θ[a;b]` (β integral), `θ[a+α;b] = θ[a;b]` — so `θ` on the canonical class
  carries the reduction sign `exp(2πi a_can·β)`; this is what makes κ an 8th root depending on m.
* **Structure change** = new symplectic basis `[a';b'] = M[a;b]`, `M = [[A,B],[C,D]] ∈ Sp_8(Z)`:
  new period `M·Ω = (AΩ+B)(CΩ+D)^{-1}` (classical Siegel action); the kernel that becomes standard
  (new `⟨a'_i/2⟩`) is `M·L0`, `L0 = {(m;0)}`. Over C the structure change on theta constants IS the
  classical modular transformation (T1 below). Base point for κ-pinning:
  `TAU0 = X0 + i·diag(2.1,2.4,2.7,3.0)` (generic — at diagonal periods many even constants vanish,
  since the genus-1 factor θ₁(2i) = 0); sqrt branch = principal at TAU0.

## 1. T1 — classical transformation of the null point (t1_tables.py, t1_tables.log)

For γ ∈ Sp_8(Z), all 136 even m, genus 4:

  **θ[m](0 | γ·τ) = κ(γ, m) · det(Cτ+D)^{1/2} · θ[γ·m](0 | τ)**

(The prompt's form `θ[γ.m](0|γ.τ) = κ e^{πiφ} det^{1/2} θ[m](0|τ)` is the same after relabelling
m ↔ γ·m; we report the total unit multiplier as one 8th root κ(γ,m) — the split into "κ" and
"e^{πiφ}" is convention-dependent.) Empirical determination: matching on two τ's through the
**branch-free, τ-independent** quantity `r²/det(Cτ+D)` (= κ²), then κ pinned at TAU0; verified on
fresh τ branch-free (`r(τ)² = κ²·det`, dev ≤ 4e-13) and at κ-level (`r(τ)/κ` is one common value =
the continued sqrt branch, dev ≤ 2e-13); `κ^8 = 1` to ≤ 1e-13. The exact rules (closed forms derived
independently, then verified against the empirical tables, dev ≤ 1e-13):

* **S = [[0,I],[−I,0]]** (γ·τ = −τ^{−1}):  **γ·m = canon(b; −a)** (on canonical classes (a;b)↦(b;a)),
  **κ(S,(a;b)) = C_S · e^{−2πi a·b}** with reduction sign absorbed (it is e^{−4πiab} = 1 on even m).
  In g=4 (branch principal at TAU0): **C_S = 1**, so κ(S,m) = e^{−2πi a·b} = (−1)^{(4a·b mod 4)/2}
  ∈ {±1}; value census 82·(+1)/54·(−1) matches the closed form exactly (81+1 vs 54).
  **All 16 first-kind κ(S,(δ/2;0)) = 1.** (Genus-1 anchor: C_S(1) = e^{πi/4}, t3_g1.py.)
* **T_B = [[I,B],[0,I]]**, B integral symmetric (γ·τ = τ+B):
  **γ·m = canon(a; b + B a + diag(B)/2)**  (the diag(B)/2 correction is essential),
  **κ(T_B,(a;b)) = exp(−πi a^T B a − 2πi a^T diag(B)/2) · ε_red**,
  ε_red = exp(2πi a·β), β = b + Ba + diag(B)/2 − b'_canon ∈ Z^4.
  Verified for B = diag(1,0,0,0), E₁₂+E₂₁, a mixed B, and a Γ(2,4) B; raw ratio (det = 1) exactly
  τ-independent, dev ≤ 6e-14.
* **D_L = diag(L, L^{−t})**, L ∈ GL_4(Z) (γ·τ = LτL^t): exact identity
  **θ[a;b](0|LτL^t) = θ[L^t a; L^{−1}b](0|τ)**, i.e. γ·m = canon(L^t a; L^{−1}b), κ = ε_red
  (raw ratio = ε_red exactly, dev ≤ 1e-13, incl. det L = −1 where det(L^{−t})^{1/2} = ±i is a
  pure branch convention).
* S, T_B (B elementary), D_L (L elementary) generate Sp_8(Z); remaps compose contravariantly
  ((g₂g₁)·m = g₁·(g₂·m)) — verified on BFS words below with **0/16 mismatches**, and the composed
  multipliers agree with direct matching with **defect exactly +1** on all tested words (defect is a
  μ₂ branch cocycle in general and must be tracked; it was trivial on all tested words).

**Controls (all FAIL as required):** κ(S,·)→i·κ fails (dev 2.0); deleting the (−1)^{2a·b} pattern
fails κ-level check (dev 2.0); T_B remap without diag(B)/2 fails (remap mismatch); wrong branches of
det fail (t3 controls below). Matching residuals ≤ 3e-12; all remaps are bijections of the 136 even
characteristics (parity is preserved — odd constants vanish at both ends).

## 2. T2 — Dartois Thm 12: transcription, reconciliation, and the 2295 structure changes (t2_bfs.py)

**Theorem 12 (Dartois arXiv:2407.15492v2), exact statement.** Let Θ_{L²} be a symmetric theta
structure on G(L²) (level δ=(2,…,2) ⇒ K(L²)=A[4]), Θ_L the induced compatible structure on G(L)
(K(L)=A[2]), ψ ∈ Aut⁰_{k*}(H(2δ)) with matrix `M = [[A,C],[B,D]]` in the ζ-canonical symplectic
basis of Z(2δ) = (Z/4)^{2g}, ζ a primitive 2d_g-th = **8th** root of unity; Θ'_L := Θ_L ∘ ψ'.
Then there is i₀ ∈ Z₁(δ) and λ ∈ k* with, for all i ∈ Z₁(δ) = (Z/2)^g:
`θ'_i = λ Σ_{j∈Z₁(δ)} ζ^{⟨i|j⟩ − ⟨Ai+Cj+2i₀ | Bi+Dj⟩} θ^L_{Ai+Cj+i₀}`, with i₀ any index such that
`Σ_j ζ^{−⟨Cj+2i₀|Dj⟩} θ_{i₀+Cj} ≠ 0`. (Sp(Z(4))-membership of M: Lemma 11 — A^tB, C^tD symmetric,
A^tD − B^tC ≡ I mod 4.) §4.1: to make a desired kernel standard one computes M ∈ Sp_{2g}(Z/4)
mapping a symplectic basis B of A[4] to one whose T'-part spans the kernel-lift, then applies Thm 12.
Remark 18: for `M = [[I_g,0],[β,I_g]]` (β symmetric mod 4, fixing K₂) the formula collapses to the
diagonal action `θ'_i = ζ^{−⟨i|βi⟩}θ_i` (ζ² = −1); these are the g(g+1)/2 free sign choices of the
codomain null point.

**Reconciliation with T1 (numerically exact).** Dartois' M = [[A,C],[B,D]] = [[I,0],[β,I]] is the
Siegel element T_β. For β in the Γ(2,4) part (β even, diag β ≡ 0 mod 4) the T1 closed form reduces
to exactly Remark 18's diagonal action on the level-2 null point:
`θ[δ/2;0](0|τ+β) = ζ_8^{−⟨δ|βδ⟩} θ[δ/2;0](0|τ)` for all 16 δ — verified to **1.1e-15** for
β = 2(E₁₂+E₂₁), β = 4E₁₁, β = 2(E₁₃+E₃₁)+4E₂₂ (⟨δ|βδ⟩ ∈ Z/8). For general M (C ≢ 0 mod 2) Thm 12
mixes the 16 coordinates by coset sums with ζ₈ phases, while the classical T1 formula permutes the
256 half-integral constants singly; these are the same structure change read in the algebraic
symmetric level-2 basis (Θ[0;b/2](·,τ/2)-coordinates, 2-torsion values via Dartois Eq. (4)) vs the
analytic first-kind constants used by the validated walk convention. The bridge between the two
coordinate systems is the quartering identity (D1) of 21(c) (linear in the level-4 null point) —
both layers are now numerically validated on their own.

**The finite list of structure changes (generating set).** Enumerating the 2295 Lagrangians of
F₂⁸ (RREF enumeration; count = ∏(2^i+1) = 2295 confirmed), BFS from L0 under the mod-2 action of
**14 generators** {S, T_{E_ii} (i=1..4), T_{E_ij+E_ji} (i<j, 6), D_shear01, D_swap01, D_swap12}
reaches **all 2295**, max word length 10 (histogram 0:1, 1:1, 2:10, 3:56, 4:182, 5:426, 6:642,
7:630, 8:318, 9:28, 10:1). Every kernel K_L therefore has an explicit structure change γ_L = word in
generators whose T1 rules are validated (Sec. 1) — this *is* the finite list realizing all kernels
(computed, not conjectured: `gam[L]` in t2_bfs.py). Sanity: K1 = n-part ↦ word = ['S'].

**General-kernel end-to-end over C (3 random Lagrangians, word lengths 5–7).** For each: matching
residual ≤ 4e-14, T1 for the composed γ at κ-level ≤ 5e-15 (ratios a''_δ/(κ_δ θ[γ·m_δ](0|Ω)) all
equal to the single sqrt-det branch), the composed closed-form remaps match the empirical remaps
**16/16**, composed multipliers defect **+1**, and the Hadamard step at the transformed period
γ·Ω holds: `(H a'')_χ² = (H b''²)_χ` with b'' = null(γ·Ω/2), dev ≤ 7e-16. So:
**domain null point → (structure change γ_L) → (standard Hadamard) → codomain null point of A/K_L**
is validated for arbitrary maximal isotropic kernels.

## 3. T3 — end-to-end for the second kernel K1 = ⟨b_i/2⟩ = ⟨e_i/2⟩ (t3_k1.py, t3_g1.py)

K1's quotient has naive period `Xi = −Ω^{−1}/2` with symplectic basis {e_i/2, −Ωe_i} (21(f)); the
naive structure is the standard one at Xi (transport by the linear iso W = −Ω^{−1}).

**Pipeline:** S-structure change (Ω → −Ω^{−1}) makes K1 standard; T1 gives the new null point
`a'_δ = κ_δ det(−Ω)^{1/2} c_δ` with `c_δ := θ[0; δ/2](0|Ω)` (second-kind constants) and
κ_δ = κ(S,(δ/2;0)) = **1** (g=4); then the validated Hadamard at −Ω^{−1}.

**Result — the composite formula, fully in original domain coordinates, branch-free:**

  **(H b'²)_χ = det(−Ω) · (H c)_χ²  and  b'_ε² = (det(−Ω)/16) Σ_χ (−1)^{χ·ε} (H c)_χ²,
  b'_ε = θ[ε/2;0](0 | Xi), Xi = −Ω^{−1}/2.**

* Genus-1 anchor (t3_g1.py): same statement with κ² = i (C_S(1) = e^{πi/4}); composite dev ≤ 4e-16,
  control (no structure change) fails at 0.8.
* Genus 4 (t3_k1.py): 30 random seeds (6 + 24 extra) — leg 1 (T1/S, κ-level) ≤ 8e-16, leg 2 (Hadamard at −Ω^{−1})
  ≤ 5e-16, **composite ≤ 8.3e-16**, inverse-Hadamard b'² ≤ 1.6e-15, convergence check (N vs N+4)
  3e-16. **Sign table: b'_ε = +sqrt(pred_ε) with the principal square root, ALL ε, stable across all
  30 τ's** — over C the codomain null point is the principal branch; no sign ambiguity appears in
  this region of H₄.
* **The compatible codomain structure EQUALS the naive one** (period Xi, standard characteristics):
  the Sp₈(F₂)-action anticipated in the task statement is the **identity**. What 21(f) was missing
  was the *domain* structure change: its "plain Hadamard fails" control is reproduced (dev ≈ 1.0)
  and is repaired exactly by the S-change.
* **Controls (all FAIL as required):** κ → (−1)^{wt δ} (dev 1.0); κ → i (the g=1 constant, dev 2.0);
  det → −det (2.0); det → det² (37); codomain at Ω/2 or no structure change (≈1.0). Sanity: in g=4
  det(−Ω) = det(Ω) ((−1)⁴), so that substitution passes (3.8e-16), as it must.

## 4. T4 — pseudocode: finite-field walk step for an ARBITRARY kernel

Input: level-4 null point `Q[b] = Θ[0;b/4](0|Ω/4)` (b ∈ (Z/4)^4 lifted; projective, with twist
bookkeeping) of the domain A; kernel K = ⟨x₁..x₄⟩ maximal isotropic in A[2], given by level-2 theta
coordinates. Output: codomain level-2 null point (and see the flagged step for level 4).

```
1. LAGRANGIAN: from the theta coordinates of x_i (2-torsion dictionary: analytically Eq. (4) of
   Dartois; in practice differential additions) determine L_K ⊂ F_2^8 (m;n-coords of the level-2
   structure). [dictionary not validated over F_q -- analytic side validated]
2. STRUCTURE CHANGE: gamma = BFS word over {S, T_Eii, T_Eij+Eji, D_shear, D_swap} with
   gamma.L0 = L_K   [VALIDATED: coverage 2295/2295, words <= 10, t2_bfs.py].
3. DOMAIN 256 CONSTANTS: for all even m = (α/2; b/2):
   theta[m](0|Omega) = (1/16) sum_beta (-1)^{alpha.beta} Q[(b+2*beta) lifts]   -- identity (D1)
   [VALIDATED to 5e-14, impl_m3/quartering2.py].  Need the entries m = gamma.m_delta.
4. NEW DOMAIN NULL POINT (T1, VALIDATED over C to 1e-13):
   a'_delta = kappa(gamma, m_delta) * theta[gamma.m_delta](0|Omega)     (projectively!)
   kappa(gamma, .) = product of the generator kappa's along the word (closed forms of Sec. 1,
   composed with the mu_2 branch defect -- defect = +1 on all tested words).  Work projectively:
   the analytic det(C Omega + D)^{1/2} factor is absorbed into the projective scalar; only the
   15 relative multipliers kappa_delta/kappa_0 in mu_8 must live in k (else a quadratic twist).
   [NOT validated over F_q]
5. HADAMARD STEP (VALIDATED over C to 1e-15, incl. K1 and 3 random kernels):
   b'_eps^2 = (1/16) sum_chi (-1)^{chi.eps} (H a')_chi^2 .
6. SQUARE ROOTS: 16 square roots of b'^2.  Signs: over C the sign table is tau-independent (all +1
   in the tested region); over F_q this is THE OPEN PIECE (Dartois Rem 18: only g(g+1)/2 = 10 of 15
   signs free, no explicit dimension-4 formulas; use Dartois Alg 2-4 with 8-torsion points above
   the kernel, or sign identities). [NOT validated]
7. OUTPUT: codomain level-2 null point b' = null(gamma.Omega/2) in the compatible structure, which
   is the transported naive quotient structure (symplectic basis (a'_i/2, b'_i)); for K1 this is
   literally null(-Omega^{-1}/2) in standard coordinates. [VALIDATED]
8. LEVEL-4 STATE (to continue the walk and run the Jacobian test): the codomain level-4 null point
   Q' is NOT determined by b' alone; needs the kernel points' level-4 theta coordinates via
   Cosset-Robert Alg 4.3 (l = 2 at level 4: Dartois' Sp_8(Z/4)/zeta_8 machinery, Thm 12 with
   level-4 structure changes). [EXTRACTED, NOT VALIDATED -- main remaining formula piece]
```

## 5. Status

VALIDATED over C (this session): T1 structure-change formulas (remaps + 8th-root multipliers,
closed forms, generator set, composition); coverage of all 2295 kernels by explicit words;
K1 end-to-end composite (H b'²)_χ = det(−Ω)(H c)_χ² with b' = principal square roots at
Xi = −Ω^{−1}/2; general-kernel end-to-end (3 random Lagrangians); Thm-12/Rem-18 Γ(2,4) instance
ζ_8^{−⟨i|βi⟩} to 1e-15. OPEN: finite-field sign resolution (step 6); level-4 codomain null point
(step 8); the 2-torsion theta-coordinate dictionary over F_q (step 1); relative-κ rationality/twist
bookkeeping (step 4).
