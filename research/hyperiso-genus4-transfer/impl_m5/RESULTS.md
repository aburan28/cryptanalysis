# impl_m5/RESULTS.md — The LEVEL-4 codomain step of the genus-4 (2,2,2,2)-isogeny walk

Session 2026-11-29 (subagent). Code: `theta_core.py`, `t1_search.py` (log `t1_search.log`),
`t2_compose.py` (log `t2_compose.log`), `dbg3.py` (log `dbg3.log`).
This closes the last formula layer listed in RESEARCH_NOTE.md Sec. 21(e)/23 and impl_m4
RESULTS.md step 8 ("level-4 codomain null point — EXTRACTED, NOT VALIDATED").

**Headline.** For the standard kernel (period halving τ → τ/2), the codomain level-4 null
point Q′ = Θ[0;c/4](0|τ/8) is computed from the domain level-4 null point
Q = Θ[0;c/4](0|τ/4) by a closed, division-free composite with coefficients ±1/16 —
**no det(τ) factors, no 8th roots of unity, no kernel points** (Cosset–Robert Alg 4.3
is not needed for this step) — plus exactly **16 square roots** (the level-2 sign problem
and nothing more). Validated over C end-to-end to **4.5e-15** on 6 fresh random
symmetric τ + 1 robustness τ, genus-1 anchor exact to 3.4e-16, with failing controls.

## 0. Conventions (identical to impl_m3/impl_m4)

θ[a;b](z|τ) = Σ_{n∈Z⁴} exp(πi(n+a)ᵀτ(n+a) + 2πi(n+a)ᵀ(z+b)); first char a = α/2,
second char b LIFTED (not reduced); θ[a;b+k] = e^{2πi a·k}θ[a;b] (k ∈ Z⁴), θ[a+k;b] = θ[a;b].
Indices: bit i / base-4 digit i = coordinate i (LSB = coordinate 0). **Caution (bug
found and fixed here): `itertools.product` tuples are MSB-first — mixing the two
orderings silently permutes characteristics; only the palindromic blocks {0,6,9,15}
then still match.**

- a_ε = Θ[ε/2;0](0|τ) — 16 first-kind (level-2 null point).
- V[α,β] = Θ[α/2;β/2](0|τ), α,β ∈ (Z/2)⁴ — 256 half-integral constants (level-(2,2));
  lifted (Z/4)⁴ values: V[α,β₀+2k] = (−1)^{α·k}V[α,β₀].
- Q[c] = Θ[0;c/4](0|τ/4) — domain level-4 null; Q′[c] = Θ[0;c/4](0|τ/8) — codomain.
- Codomain level-(2,2) constants V′[α,β] = Θ[α/2;β/2](0|τ/2); odd (α·β odd) vanish.

## 1. The two relations (T1; both derived from the series, then validated)

**(DUP) Duplication/Landen relation** (θ-duplication at σ = τ/2, x = 0):
for all α, β′ ∈ (Z/2)⁴,
**V′[α,β′]² = Σ_{ε∈(Z/2)⁴} (−1)^{β′·(α⊕ε)} · a_ε · a_{α⊕ε}**   (exact, coefficient 1).
Block form (the "big Hadamard"): W′[β′]² = (1/16)·H(u^{(β′)}) with u^{(β′)}_χ =
(Ha)_χ·(Ha)_{χ⊕β′} (H the ±1 Hadamard; spot-checked to 2.7e-15, all blocks). β′=0
reduces to the validated level-2 relation (2) of Sec. 21(d) (b² = (1/16)H(Ha)²); the
vanishing of the 120 odd codomain constants is automatic (pair ε ↔ α⊕ε cancels iff β′·α odd).

*(M) Same-α addition relation* (Riemann addition at σ = τ/2, x = 0, same first char):
**V′[α,0] · V′[α,β′] = M[α,β′] := Σ_ε V[α⊕ε,β′] · V[ε,β′]**   (bilinear in the DOMAIN
level-(2,2) constants, hence quadratic in Q; sign-free; the lift phase (−1)^{ε·β′} is
vacuous on the support). At β′=0 it reduces to (DUP).

*Derivation (3 lines, genus g).* From the series, substituting n = p+q, n′ = p−q and
splitting by the joint parity ε of 2p, 2q:
θ[A;B](x|σ)² = Σ_ε θ[A+ε/2; 2B](2x|2σ)·θ[ε/2;0](0|2σ), and generally
θ[a;b](x|σ)θ[a;b′](x|σ) = Σ_ε θ[a+ε/2; b+b′](2x|2σ)·θ[ε/2; b−b′](0|2σ).
Set σ = τ/2 (so 2σ = τ), x = 0, and reduce integral second characteristics by the lift
rule. (Products with *different* first characteristics involve quarter-integral first
chars — level-8 data — and are NOT usable; only the same-α family closes at level 4.)

**Sign structure (the key finding).** The 136 nonzero V′ split into 16 blocks (fixed α,
support β′ ⊥ α). Within a block, all signs are INTRINSIC: V′[α,β′] = M[α,β′]/b_α with the
block anchor b_α := V′[α,0]. Only the **16 anchor signs** (the signs of the codomain
level-2 null point b) remain — i.e. the level-4 step adds NO sign problem beyond the
level-2 one (Dartois Rem. 18: 10 of 15 free after Riemann constraints).

## 2. Validation (T1/T2, all with failing controls; numbers from the logs)

τ sampled symmetrically (A = r.uniform(±0.35); X = (A+Aᵀ)/2; τ = X + i·diag(U(2.0,3.2))).

* (DUP) all 256 entries, 3 τ, NO free scalar: max rel dev **2.4e-15**. Genus-1 anchor:
  the four classical Landen identities reproduced exactly (θ₃(τ/2)²=θ₃²+θ₂²,
  θ₂(τ/2)²=2θ₃θ₂, θ₄(τ/2)²=θ₃²−θ₂², θ₁=0).
* (DUP) controls (fail): mission's naive per-block Hadamard (codomain block² ∝
  T(domain block β′)): min over all 16×15 pairings 0.03–0.05 (fails; genus-1 analytic
  reason: θ₄(τ/2)² = θ₃²−θ₂² is a cross-product (Ha)₀(Ha)₁, not a square); drop β′-twist
  0.88–0.96; mispair 0.78–0.88; second-kind domain block (K1-style) 10–12.
* Unbiased scan (24 τ, per target fit of V′² = Σ c_ε a_ε a_{ε⊕s} over all 16 shifts s):
  **10/10 targets** the unique winning shift is s = α, residual ~1e-15, all other
  shifts 0.07–0.8; fitted coefficients match the closed form (−1)^{β′·(α⊕ε)} to 1e-10.
* (M) vs direct products V′_dir[α,0]·V′_dir[α,β′]: **2.2e-15**; internal consistency
  M² = D[α]·DUP[α,β′] (no codomain data): 2.3e-15; control mispair: 0.88.
* Full composition Q → V (D1) → a, D, M → 16 anchors → V′ → Q′ (D2) vs direct Θ at τ/8:
  **≤ 4.5e-15 on 6 fresh τ** (D1 leg 6.3e-16; anchors 2.8e-15; all 256 V′ 5.3e-15; D2
  leg isolated 3.3e-15); robustness τ (Im diag 1.5–2.7, larger cutoffs): 2.2e-15;
  direct-Q′ cutoff convergence 5.8e-16. Genus-1 anchor: 1.9e-16/3.4e-16.
* Controls (fail): wrong lifts in D2 (drop (−1)^{α·k}): 1.00; wrong domain block in M:
  0.38; flipped anchor sign s₃: 0.12; mispaired duplication: 0.63. (Phase-free M passes,
  as it must — the phase is vacuous; documented.)
* Signs over C: the 16 anchor signs are principal-branch stable in the sampled region
  (all +1, 0/16 flips on the 6 fresh-τ paths), but flips DO occur: along τ₀ → τ₀+3·(all
  ones) (a T-transform) 1/16 anchors flips; path-transported anchors then match the
  direct b to 8.8e-16 while principal-only errs at 0.435. Synthetic cut-crossing test of
  the flip detector passes. (V′ is a global holomorphic square root of DUP, so the
  continuous transport is exact and path-independent in result.)
* Downstream: Igusa J evaluated from the composed Q′ equals the direct evaluation
  (|J|/scale² = 7.668e-08 both) — the composed level-4 state feeds the validated
  Jacobian test unchanged.

**Negative result (v1).** A fixed 136-entry principal-sqrt sign table for V′ is NOT
τ-stable (composition dev 1.6e-1–6.6e-2 on fresh τ): the principal-branch signs of the
NON-anchor entries flip between τ (branch-cut crossings). The (M) relation removes
exactly those 120 signs. This corrects the expectation, patterned on impl_m4's K1 case
(all +1, 30 τ), that the whole table would be principal-stable.

## 3. Pseudocode — finite-field level-4 step (standard kernel)

```
INPUT:  domain level-4 null point Q[c], c in (Z/4)^4 (projective, 256 coords), twist data.
OUTPUT: codomain level-4 null point Q'[c] (projective).

1. V[al,bpr]  <- (1/16) sum_be (-1)^{al.be} Q[bpr + 2*be mod 4]        # (D1), LINEAR,
   for all al, bpr in (Z/2)^4 (256 values)                            #   sign-free [VALIDATED]
2. a_al <- V[al,0];  D[al] <- sum_eps a_eps a_{al^eps}                 # (DUP) column 0
3. M[al,bpr] <- sum_eps V[al^eps,bpr] V[eps,bpr]                       # (M), bilinear in V,
                                                                       #   quadratic in Q [VALIDATED]
4. b_al <- s_al * sqrt(D[al])      # 16 SQUARE ROOTS = the level-2 sign problem
   (s_al: over C path-transported branch; over F_q the standard resolution:
    10 of 15 free signs via Riemann/Glass quartic relations or 8-torsion, Dartois Alg 2-4)
5. V'[al,bpr] <- M[al,bpr]/b_al  for bpr perp al; 0 otherwise          # 120 signs intrinsic
6. Q'[j] <- sum_al (-1)^{al.k} V'[al,bpr],  (bpr,k) = (j mod 2, j div 2)  # (D2) with lifts
```
Cost: 4·2^{3g} ≈ 16k field operations + 16 square roots (cf. Dartois Table 1: the level-2
step alone is I + 59M + 1024S + 256a). No divisions, no det factors, no ζ₈ — the only
nonlinearity is step 4. Non-standard kernels: compose with the validated impl_m4
structure change on Q first (change of level-4 structure = T1 rules on the level-4 null
point — still to be ported to level 4; the impl_m4 words act on τ, over F_q one needs
their action on Q, flagged OPEN), then apply the above.

## 4. Status and attribution

* VALIDATED over C (this session): (DUP), (M), the 16-anchor sign structure, the full
  composition Q → Q′ (standard kernel), genus-1 anchor, flip-aware sign transport,
  downstream J.
* The relations are the x=0 cases of the classical Riemann addition/duplication theorem
  for theta constants (genus-1 form = the Landen identities; cf. Igusa, Mumford Tata I)
  — to our knowledge not previously written down as an isogeny-step formula for the
  level-(2,2)/level-4 constants; the level-2 Hadamard relation of 21(d) is the β′=0
  special case. [N]
* Consequence for the walk (closes impl_m4 RESULTS step 8): the level-4 step needs NO
  kernel points and NO C-R Prop 4.1 — T3 of the task was moot. C-R Alg 4.3 remains
  relevant for evaluating the isogeny ON POINTS, not for the null-point step.
* OPEN (unchanged + new): F_q sign resolution (now exactly the level-2 problem, 10 free
  signs); the level-4 action of the structure-change words on Q (for the other 2294
  kernels); level-4 Thomae start; HPS reconstruction; Frobenius bookkeeping.
