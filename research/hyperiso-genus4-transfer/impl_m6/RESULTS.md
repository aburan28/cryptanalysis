# impl_m6/RESULTS.md — Point-level machinery at level 4 (g = 4): supporting material, ARBITRARY KERNELS, and Frobenius bookkeeping

Session 2026-11-29/30 (subagent). Code (pure python3 + numpy): `theta_pt.py` (series + relations core),
`structure.py` (structure changes on lifted arrays), `p1p2_points.py` (log `p1p2.log`), `p4_structure.py`
(`p4.log`), `p5_real.py` (`p5.log`), `p5_f19.py` (`p5f19.log`). Every claim below has a passing numerical
check and a failing control; deviations are relative to the largest coordinate.

Conventions (impl_m5/impl_fq): Θ[a;b](z|τ) = Σ_n exp(πi(n+a)ᵀτ(n+a) + 2πi(n+a)ᵀ(z+b)); bit i / base-4 digit i =
coordinate i; θ_b = Θ[0;b/4](z,τ/4); V[al,b] = Θ[al/2;b/2](0|τ) with LIFTED b ∈ (Z/4)⁴ (V[al,b₀+2k] = (−1)^{al·k}V[al,b₀]);
(D2) Q = Σ_al V[al,·], (D1) V = signed Hadamard of Q; Riemann relations with t ∈ {0,2}⁴, χ(t) = (−1)^{⟨t/2,χ⟩}.
Premise correction acknowledged and reproduced: a row flip of V leaves the χ = 0 relations invariant (1.8e-15)
and violates the χ ≠ 0 relations (1.0). P3 was dropped accordingly.

## 1. P1/P2 — point coordinates (supporting material, p1p2.log)

* 2-torsion translation t = τδ/2 + δ′/2: **θ_b(z+t) = exp(−πiδᵀτδ − 4πiδᵀz − πiδᵀb)·θ_{b+2δ′}(z)**: 1.2e-14 on 6 random (z,δ,δ′), all 256 b.
  Controls: drop (−1)^{b·δ} 2.0; wrong δ′ (shift +e₀) 0.79; drop exp(−4πiδᵀz) 7.0.
  The task's form θ_b(z+t) = phase·Θ[δ/2; b/4+δ′/2](z,τ/4) is a typo (ratio spread over b: 2.1); with first char 0 it is exact (3e-13).
* Kernel points e_i = τe_i/2: **θ_b(e_i) = exp(−πiτ_ii)(−1)^{b_i} Q[b]**: 4.3e-15; control 1.6. The task's
  Θ[e_i/2;b/4](0|τ/4) is level-8 data (ratio not constant: 2.6e2). All 4-torsion τ-shifts are μ₄-monomial images of Q (1.4e-14; control 1.6).
* 8-torsion lifts τm/8 are NOT monomial images of Q (sorted-magnitude deviation 1.0–7.3 vs 2e-15 for the 4-torsion control): level-8 data.
* (C-R eq.(3) with arguments): 80 random instances (random χ) 4.4e-13; control Z(2) ↪ {0,1}⁴: 1.0. **(eq.(4) differential addition)**: 71 instances 3.7e-12;
  controls +i′ instead of −i′: 1.0; MSB/LSB-swapped point indices: 1.0. Convergence N=9 vs 12: 1.2e-16.

## 2. P4′ — arbitrary kernels: a CLOSED level-4 procedure on the lifted (2,2) constants

**Rules** (derived from the series; all multipliers are powers of ζ₈; the integer index vector b_full is reduced mod 4 WITHOUT a sign —
the lift sign belongs to index shifts by 2k, and b_full = b₀ + 4k is a second-characteristic shift 2k):

  S (τ ↦ −τ⁻¹):  V_S[al′,b′] = C_S · ζ₈^{2(al′·b′)} · (−1)^{al′·bpr′} V[bpr′, al′],  bpr′ = b′ mod 2 (bit code), al′ read as base-4 code of its bits,
                 C_S = det(−iτ′)^{−1/2} (global scalar); the (−1) factor is vacuous (−1 only on odd, vanishing, old characteristics).
  T_B (τ ↦ τ+B): V_{TB}[al′,b′] = ζ₈^{−al′ᵀBal′} · i^{−al′·diag B} · V[al′, (b′ + B al′ + diag B) mod 4].
  D_L (τ ↦ LτLᵀ): V_{DL}[al′,b′] = V[(Lᵀal′) mod 2, (L⁻¹b′) mod 4]  (exact; det-branch is a global scalar).
  Words [g₁,…,g_n] (γ = g_n…g₁) are applied left to right to the running 16×256 array.

* Generators vs direct series at γ·τ (all 4096 lifted entries, up to the global scalar): S 4.0e-15, T_00 1.7e-16, T_01 1.4e-17, Dswap01 1.7e-16,
  Dshear01 7.2e-16, T_33 7.5e-17, Dswap23 1.1e-16. Controls: S without the ζ₈ phase 1.07; T_00 with a spurious lift sign 0.44.
* **The pitfall (Sec. 27.6 resolved):** applying S to the LEVEL-4 functions (period τ/4) gives Θ[b/4;0](0|−4τ⁻¹) — quarter-integral first
  characteristics on a 16-fold torus — not proportional to Q_S (dev 0.96). S must be applied at period τ, i.e. to the lifted (2,2)
  constants, where (a;b) ↦ (b;−a) is closed and the lift rule handles b ∈ (Z/4)⁴; then Q_γ = Σ_al V_γ[al,·] is the genuine level-4 null
  point at (γ·τ)/4 (3.3e-15). The family of lifted (2,2) arrays is closed under all of Sp₈(Z).
* **Random kernels K = γ⟨K₀⟩** (6 random words of length 2–5 over the 23 generators), full pipeline V → V_γ → (DUP)/(M) → V′_γ vs direct series:

  | kernel (word) | V_γ | Q_γ | V′_γ at (γ·τ)/2 | Q′_γ at (γ·τ)/8 |
  |---|---|---|---|---|
  | T_12 Dswap02 Dshear23 T_33 T_03 | 1.8e-15 | 3.2e-15 | 2.6e-15 | 3.0e-15 |
  | Dswap02 Dshear01 Dshear03 T_13 | 3.6e-15 | 3.8e-15 | 4.1e-15 | 2.6e-15 |
  | T_22 Dswap12 Dswap03 Dshear03 T_11 | 1.7e-15 | 2.5e-15 | 3.0e-15 | 3.1e-15 |
  | T_00 Dswap23 | 1.5e-15 | 2.2e-15 | 2.3e-15 | 3.5e-15 |
  | S T_01 Dswap01 T_03 | 6.7e-15 | 1.7e-14 | 1.7e-14 | 1.6e-15 |
  | T_11 Dswap13 T_11 | 1.3e-15 | 2.1e-15 | 2.4e-15 | 3.1e-15 |

  (target ≤ 1e-10; anchors with the true signs from the series).
* **Anchors for arbitrary kernels:** brute force over the 2¹⁶ sign patterns against 40 random non-degenerate instances of the z = 0 relations
  (all χ): exactly 2048 zero-violation patterns = s_true ⊙ {sign functions of algebraic degree ≤ 2} (2¹¹ incl. global sign; = Dartois Rem 18's
  2¹⁰ free T_β/2-torsion changes), the truth inside (violation ≤ 4e-24), minimum violation outside 2.3–4.3 — for 3 random kernels.
* **Finite-field pseudocode (F ∋ ζ₈, e.g. F = GF(q²), q ≡ 3 mod 4):**
  ```
  INPUT: base 16x16 array V16 (lift-consistent), kernel word [g1..gn]
  V ← lift(V16)                                  # 16x256, lift rule
  for g in word:                                 # structure change, all coefficients in Z[ζ8]
     S   : V[al',b'] ← ζ8^{2(al'.b')} (-1)^{al'.(b' mod 2)} V[b' mod 2, al']
     T_B : V[al',b'] ← ζ8^{-al'ᵀ B al'} i^{-al'.diag B} V[al', (b'+B al'+diag B) mod 4]
     D_L : V[al',b'] ← V[(Lᵀ al') mod 2, (L⁻¹ b') mod 4]
  Qγ ← Σ_al V[al,:]                              # level-4 null point of the γ-structure (same field)
  a ← V[:,0]; D[al] ← Σ_ε a_ε a_{al⊕ε}; M[al,β] ← Σ_ε V[al⊕ε,β]V[ε,β]     # (DUP),(M)
  anchors: coset of 2¹¹ sign patterns from the relations (Sec. 2); see Sec. 3 for the square roots/field
  V' ← lift(M[al,β]/b_al on the even support)    # codomain lifted (2,2) constants = new state
  ```
  Cost: 23 generators × 4096 entries per word letter (index permutation + ζ₈ multiplications); no det factors (global scalars).

## 3. P5′ — Frobenius / Galois bookkeeping

**What F-rationality means.** A symmetric level-4 structure is an isomorphism G(L⁴) → H(4) = Z(4)^g ⋊ μ₄^g; it is F-rational iff it commutes
with Frobenius (trivial on Z(4)^g, ζ ↦ ζ^q on μ₄ — needs μ₄ ⊂ F, i.e. q ≡ 1 mod 4 or F = GF(q²)). Projectively: **[Q] ∈ P²⁵⁵(F)** iff the Frobenius
action on the dictionary (an element of Aut⁰(H(4)): a symplectic word in Sp₈(Z) plus a Heisenberg translation) fixes the null point.
Over-C model (F_q-rational ↔ real): for a real ppav (ρ: z ↦ z̄, Re τ = D/2, D ∈ Sym₄(Z)), **conj(V) = V_{T_{−D}} exactly** (1.7e-15 on all 4096 lifted
entries, 3 random D; control T_{+D}: 0.23) — the Frobenius action IS an explicit structure word; the null point is real iff T_{−D} fixes it (D = 0 suffices).

**Theorem (field of a step).** Let [Q] ∈ P²⁵⁵(F), F ∋ μ₄, be a genuine level-4 null point, K its standard kernel, D[al] = Σ_εa_εa_{al⊕ε} ∈ F.
The codomain's level-4 structure induced by the isogeny is defined over the field of the 8-torsion lifts T″_l = τe_l/8 (level-8 data of the domain, NOT
determined by Q — Sec. 1), and its first-kind constants b_al (b_al² = D[al], the anchors) all lie in λ·F′¹⁶ for that field F′. Hence:
(i) the D[al] lie in ONE square class of F′×; (ii) the codomain is projectively F-rational iff the D[al] lie in one square class of F× — then
β_al := √(D[al]/D[0]) ∈ F and V′ = M/β ∈ F is the codomain state up to a scalar (no extension); (iii) otherwise the square classes of the D[al]
measure the non-rational part of the lifts (k classes → the codomain lives over the extension by their square roots). The 2¹¹ anchor coset shares
the anchors' field, so sign choice never changes the classes. (Proof: F-rational structure ⇒ its Heisenberg eigenbasis is F-rational up to one scalar
(Schur), so its first-kind constants are λ·F¹⁶ and (DUP) gives (i); conversely the standard structure at τ/2 is the induced one, whence (ii).)
Over-C shadow (p5.log, τ pure imaginary): standard kernel and all S/D_L-kernels (Re γ·τ = 0): V, V′, Q′ real, all D[al] > 0 — one class;
T_00⁴ (Re ∈ 2Z): V_γ real, codomain structure not real, D real with sign (−1)^{al₀}: two classes over R, one over R(i) (μ₄ twists are harmless over GF(q²));
T_00 (Re ∉ 2Z): the codomain has NO real standard structure (no word of length ≤ 3 over the 23 generators makes Re γ′·((τ+E₀₀)/2) vanish; lattice Λ_B/(Λ_R⊕Λ_I) ≅ Z/2); T_01 similar (non-real D) —
the real image of "the 8-torsion lifts are not F-rational".

**Diagnostic on the actual F_19 start (p5f19.log, impl_fq/start_F19.pkl, its own field class):** the 16 D[al] split into 8 squares and 8 non-squares of
GF(19²): TWO classes. So the induced codomain structure is not projectively GF(19²)-rational but is rational over GF(19⁴) — exactly the first tower step
of walk_fq5. The field growth (GF(19⁴) → GF(19⁸) → …) is therefore intrinsic to level-4 (2,…) chains (each codomain structure needs 8-torsion lifts),
not a sign or bookkeeping artefact; the start is not impugned by this. σ(V) (Frobenius over F_19) is not a structure word of length ≤ 2 and not ∝ V:
the start structure is GF(19²)-rational but not F_19-rational.

**Recipe.** (a) Work over F ⊇ GF(q²) (μ₈ ⊂ F). (b) Each step: compute the 16 D[al] ∈ F and their square classes (16 exponentiations). One class ⇒
take β_al = ε_al√(D[al]/D[0]) with ε in the 2¹¹ coset (relations) — the walk stays in F. k > 1 classes ⇒ the codomain is rational over
F(√c₁,…) only; the extension is unavoidable for that kernel. (c) A fixed field for the whole walk requires kernels whose 8-torsion lifts are
F-rational (sufficient: full F-rational 8-torsion on every codomain; generic kernels fail this). (d) Structure changes for arbitrary kernels (Sec. 2)
never leave F (multipliers in μ₈ ⊂ F).

## 4. Status

VALIDATED over C: all formulas of Secs. 1–2 (≤ 2e-14), the anchor coset for arbitrary kernels, the conjugation/structure-change identity, the real
shadow of Sec. 3. VALIDATED over GF(19²) on the real start: the square-class diagnostic. NOT obtained: a finite-field check of the closed procedure
of Sec. 2 (over-C only); the explicit Frobenius word of the F_19 start; a kernel family with F-rational 8-torsion lifts; the sufficiency of the
quartic relations for genuineness over F_q (the single-class test is only a necessary condition when the lifts are F-rational).
