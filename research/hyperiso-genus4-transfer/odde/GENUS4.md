# GENUS4.md — what generalizes from the genus-2 (3,3)-step, and the path to genus 4

Follow-up to `STATUS.md` (toy ℓ = 3 step in the Cosset–Robert theta model, genus 2,
validated over ℂ at level n = 2 and n = 4, plus a native F_p start).

## 1. The step formula is genus-g — nothing in Alg. 4.3 is special to g = 2

Cosset–Robert Prop. 4.1 / eq. (6), verbatim for any g and any ℓ prime to n:

```
theta^B_k(0) * theta^B_0(0)^{r-1}  =  sum_{ (t_1..t_r) in K^r, (t_1..t_r)F = 0 }
                                        theta^A_{j_1}(t_1) ... theta^A_{j_r}(t_r)
j = (k, 0, ..., 0) F^{-1} in (Z/n)^g,      F in M_r(Z) with F^t F = ell I_r.
```
Cost: the sum has ℓ^{rg/2} terms; each term is a product of r theta values, and there
are n^g outputs. For (ℓ, g) = (3, 4): r = 4 (3 is not a sum of two squares, so the
quaternion matrix is needed, r = 4), ℓ^{rg/2} = 3^8 = **6561 terms**, n^g = 4^4 = **256
coordinates**, so ≈ 1.7·10^6 field multiplications per step — negligible.

What I validated in genus 2 that carries over **verbatim**:

* **The scale bookkeeping (the trap).** Koizumi's differential addition is *quartic* in
  the input lifts, so with `theta(z_t) = lam^{E_t} v_t` the recursion is
  `E_{x+y} = 2E_x + 2E_y - E_{x-y}`, hence `E_{2p} = 4E_p` and
  `lam^{ell E_p} = theta_{-b}(z_p)/theta_b(2 z_p)` (this is where `alpha_i = lam_i^ell`
  comes from). Using the natural *linear* recursion silently produces monomials whose
  exponents are not multiples of ℓ and a wrong answer. C-R Lemma 4.2 (every monomial in
  (6) lies in C[lam^ell]) is the check: `bad_expo == 0`. This is genus-independent.
* **The 2-torsion embedding.** The characters in the Riemann relations and in the
  differential addition are indexed by the 2-torsion `{0, n/2}^g` of `(Z/n)^g`, **not**
  `{0,1}^g`. At n = 4 the `{0,1}` choice fails (182208/247808 violations in genus 2);
  `{0,2}` passes (216064 instances, 7.6e-15). The project's `impl_fq/core/riemann.py`
  already uses `{0,2}^4` — confirmed independently.
* **The rank of the differential-addition system.** The linear system for θ(x+y) has
  rows indexed by (i, j, χ) only; one must enumerate *all* of them (n^{2g}·2^g), else the
  system is rank-deficient and any particular solution is wrong. Over ℂ use least
  squares; over F_p exact elimination.
* **The codomain certificate.** Full level-n Riemann relations on the output; over ℂ
  this also matches the analytic quotient θ(0, ℓτ) to 5e-15 (n=2) / 5e-14 (n=4), and two
  composed steps give the 9-isogeny to 6e-15 / 6e-13.

## 2. Kernel data is the only real work — and for genus 4 there is a shortcut

The step needs the level-n theta coordinates of the lifts of a basis `e_1..e_g` of K
and of the pairwise sums `e_i+e_j` (for g = 4: 1 + 4 + 6 = 11 points). Three routes:

**(a) Level-4ℓ structure (recommended).** C-R §3/§4.1 (and Robert's HDR §4.6) note that
the *downward* direction is easy: from a theta null point of level **ℓn** one reads off
the level-n theta coordinates of the ℓ-torsion points. For the genus-4 walk with n = 4,
ℓ = 3 this means: carry a **level-12** null point (12^4 = 20736 constants) as part of
the walk state; the 3-torsion theta coordinates at levels 4 and 12 come out by the
change-of-level linear maps. This is exactly the "level-4ℓ structure" of
`ODD_ELL_AND_HPS.md` §1, option (a). Cost: a 20736-vector instead of 256, and the
level-12 Riemann relations as a certificate. No division polynomials, no Mumford
arithmetic, no field growth (ℓ = 3 is prime to 12).
*How to get the level-12 start*: the project's start is transported from ℂ
(`impl_fq/transport_start.py`); the same transport works for level 12 (theta constants
of level 12 are again 4th/12th roots of rationals — Thomae-type), or one takes a
level-12 null point over ℂ, recognises the algebraic ratios and reduces. For a toy this
is the cheapest route.

**(b) Genus-4 division polynomials / Mumford arithmetic.** Standard but heavy: Cantor
arithmetic in genus 4 plus ℓ-division polynomials to produce the 3-torsion divisors,
then a Mumford→theta map. **There is no genus-4 analogue of C-R Appendix A** (that
appendix is genus-2-specific: it uses Van Wamelen's genus-2 formulae and the 6 branch
points). For genus 4 one would need the general "theta coordinates of a divisor"
machinery (Kummer 3-fold coordinates are not a complete intersection, so this is a
research-level step). Not recommended as the first move.

**(c) The genus-2 route I built here, as a template.** For genus 2 I implemented the
whole chain except the last map, and pinned down exactly what is missing:
* genus-2 Thomae **determined and validated** (see `STATUS.md` §"native F_p start"):
  `Theta_e(0)^4 = A · prod_{i<j in S}(e_i-e_j) · prod_{i<j in S^c}(e_i-e_j)` for the
  partition `{S,S^c}` attached to the even characteristic `e`. This gives the level-2
  null point over F_p with **square roots only** (no 4th roots), and I validated it
  against ℂ: all 10 ratios `Theta_e^4/Theta_00^4` match (7/72, 7/40, 1/45, ...) and the
  resulting Q passes 1024/1024 Riemann relations over F_{109^2}.
* What is still missing is only **Mumford → theta for the kernel points**. Two
  shortcuts are now *ruled out numerically* (so they need not be retried):
  - the naive Kummer linearity `theta_b(D)^2 = M·(1, x1+x2, x1x2, w)`: the 15 two-torsion
    images are not coplanar (rank 4 of 15×4, both with and without squaring);
  - the level-2 Heisenberg action is **not monomial** for the τ-half translations
    (`a/2` translations are permutations, but `τb/2` translations are dense matrices
    depending on τ; only at level 4 does the project's monomial description hold).
  The remaining recipe is C-R **Appendix A.2 + A.3** (now extracted as images
  `refs/a2-19.png`, `refs/a2-20.png`): with the `f_A` constants from A.2 and
  `u(a_1) = (a_2-a_1)^2 Theta_0^2Theta_2^2Theta_8^2Theta_10(z)^2 / (Theta_4^2Theta_6^2Theta_12^2Theta_14(z)^2)`
  (and the analogue for a_2), each `u(a_k)` becomes **one linear equation in the ten
  products p_{bc} = theta_b(z) theta_c(z)** (because every `Theta_X(z)^2` is quadratic
  in the theta values, hence linear in p). Five roots give five equations; the
  rank-one (Plücker) conditions on p close the system. This is a bounded, purely
  algebraic construction that works over F_p — the natural next task for the toy.

## 3. Concrete implementation plan for genus 4 (using what exists)

| piece | status | where |
|---|---|---|
| field arithmetic F_q, F_{q^2} | done | `impl_fq/field.py` |
| level-4 theta null point, Q[k4] (256 values) | done (transport start) | `impl_fq/transport_start.py`, `impl_fq/core/theta_maps.py` |
| level-4 Riemann relations (chars over `{0,2}^4`) | done, 33/33 tests | `impl_fq/core/riemann.py` |
| Jacobian test (quartering + Igusa J = 0) | done | `impl_fq/core/schottky.py` |
| **(2,2,2,2)-step** (existing walk) | done, certified | `impl_fq/core/step.py`, `impl_fq/walk_fq5.sage` |
| **(3,3,3,3)-step**: eq. (6) with r = 4, ℓ = 3, 6561 terms | **DONE and validated over C** | `odde/odd_step4.py`, `odde/validate_g4.py` |
| λ^ℓ bookkeeping (quadratic recursion, `bad_expo` check) | **DONE** (`bad_expo = 0`) | `odde/odd_step4.py` |
| kernel theta coordinates | **the gap** | route (a): level-12 state + change of level; route (c) for the toy |
| codomain certificate | done | `impl_fq/core/riemann.py` + `schottky.py` |
| zeta/Weil check | needs the curve | inverse Thomae (hyperelliptic) exists: `impl_fq/reconstruct3.py`; HPS for non-hyperelliptic |

Order of work: (i) port the step (it is genus-generic; validate against a complex
level-4 computation exactly as done here for g = 2 — the same test pattern applies:
`theta(0, 3τ)` from the series at 3τ); (ii) then attack the kernel data. Step (i) is
low-risk and already de-risked by the genus-2 work; (ii) is where the design decision
(level-12 state vs. Mumford arithmetic) must be taken.

## 4. Why this matters for the walk (recap of the design point)

A chain of n (2,…,2)-steps needs the 2^{n+2}-torsion, hence GF(19^{2^k}) growth
(`RESEARCH_NOTE.md` §29(b)). An ℓ-step with ℓ odd is polynomial, needs only the
ℓ-torsion, and — with the level-4ℓ state — stays in a fixed field. Mixing a few
(2,…,2)-steps (to use the rational 2-torsion of a hyperelliptic start) with ℓ-steps is
therefore the only known way to keep the walk in one field. The genus-2 toy shows the
formula layer is sound; the genus-4 work is (i) a mechanical port plus (ii) the kernel
data decision above.

---

## 5. OUTCOME (same session): the genus-4 step is implemented and validated over C

Files: `odd_step4.py` (module, ~230 lines), `validate_g4.py`, `validate_g4.log`.

`odd_step4.cr_isogeny_g4(null, lifts, F)` implements C-R Alg. 4.3 for g = 4, ℓ = 3,
n = 4, r = 4: 6561 = 3^8 kernel tuples, 256 outputs, 10 λ's (4 generators + 6
pairwise sums), the sum over (t_1..t_4) with (t_1..t_4)F = 0, j = (k,0,0,0)F^{-1},
and the λ^ℓ correction α_p^{E/3} with α_p = λ_p^3 recovered from
θ(2z_p) = θ(-z_p) = θ_{-b}(z_p).  The other 71 kernel points are generated by
chained differential additions (BFS over (Z/3)^4) with the quartic exponent
recursion E_{x+y} = 2E_x + 2E_y - E_{x-y}.  A `full_kernel=` path bypasses the
differential additions (formula-only test).  Level-4 theta series are computed with
the m = r + 4n split (converges at N = 2-3) plus a 4-dimensional DFT over (Z/4)^4.

Validated on the project's genus-4 period matrix (`impl_m3/g4_data.json`, the curve
with branch points -13,...,20):

| check | result |
|---|---|
| domain level-4 Riemann relations (sampled) | 57 tested, 0 bad, **1.4e-12** |
| step from the 10 generators only (chained additions) vs θ(0,3τ) | **7.3e-10** |
| overall constant | **6561.000000 = 3^{rg/2} exactly** |
| monomial exponents divisible by 3 (`bad_expo`, all 6561 terms) | **0** |
| α_i = λ_i^3 (10 generators, exact lifts) | 1.0 |
| formula-only path (all 81 kernel values from the θ series) | **1.1e-14** |
| codomain level-4 Riemann relations (formula-only output) | 15 tested, **0 bad, 1.0e-11** |
| two composed steps vs θ(0,9τ) (formula-only) | **3.2e-14** |
| two composed steps (chained differential additions) | 6.9e-03 (chain noise) |
| different decomposition matrix F (F^t) | **4.6e-15** |

The gap between 1.1e-14 (formula) and 7.3e-10 (chain) is purely numerical: 80
chained 256-dimensional least-squares solves, each accurate to 4.5e-13 per step.
The *structural* checks are exact: the constant is 6561 (not merely proportional),
the exponents are all divisible by ℓ, and the recovered α's are consistent.

Timing (pure Python/numpy): 40-50 s per step, dominated by the 80 differential
additions (~0.5 s each, 512x256 least squares); the 6561-term sum itself is ~0.2 s
(vectorised over the 256 outputs).  The step is therefore cheap; the cost is in
building the kernel points, exactly as C-R say.

## 6. The level-4ℓ = 12 route: implemented, and CORRECTED assessment

**CORRECTION to the earlier version of this section.**  The claim that "the walk can
simply run at level 12" is wrong: C-R Prop. 4.1/eq. (6) requires gcd(ℓ, n) = 1
(the matrix F must be invertible modulo n), and gcd(3, 12) = 3.  So the (3,3,3,3)-step
**cannot** be run at level 12.  The level-12 structure can only be a *source of kernel
data* for the level-4 step.

What was implemented and validated (new files `level12.py`, `fp_exact.py`):

1. **Level-12 theta series for g = 4** (20736 values) with the m = r + 12j split and a
   factorised (per-coordinate) length-12 DFT: 1.3 s over C, N = 2-3 suffices.
2. **The level-12 translation action**, derived and validated:
   for t = (α + τβ)/n (α, β ∈ Z^g),
   `θ_c(z+t) = exp(-(πi/n)β^Tτβ - 2πiβ^T(z+c/n) - 2πi(β·α)/n)·θ_{c+α}(z)`,
   i.e. diagonal (monomial) in the τ direction and an index shift in the α direction.
   Validated over C against the direct series: **4.5e-16** (α direction) and
   **2.6e-12** (τ direction, series-truncation limited).  Hence the level-12 theta
   coordinates of the 3-torsion points are
   `θ^{(12)}_c(t) = ζ_3^{-(b·c)}·Q12[c + 4a]·(global scalar)` for t = (a+τb)/3:
   a monomial map from the level-12 null point, cheap and field-independent.
3. **Exact F_p arithmetic** (`fp_exact.py`): vectorised numpy int64 Gauss-Jordan.
   Timings over F_109, genus 4, level 4: 256x256 solve **0.029 s**, one differential
   addition **0.068 s**, **80 differential additions 5.5 s**, change-of-level sum
   (6561 terms x 256 outputs) **0.04 s** -> **full (3,3,3,3)-step over F_p ~ 6 s**
   (vs 45 s over C).  The level-12-shaped sum (6561 x 20736) takes **1.33 s**.

Why this does *not* close the F_p kernel-data problem (three concrete obstructions):

* **(a) Bundle mismatch.**  Level-4 theta functions are sections of L^4, level-12 ones
  of L^12; a level-4 function times a fixed L^8-section lies in the level-12 space, so
  extracting θ^{(4)} from level-12 data needs a division by an L^8 section at the
  kernel point.  The "trace over the 3-torsion" picture is therefore not a linear
  down-change; the exact formula was not derived.
* **(b) Field of definition.**  Measured: the level-12 theta ratios of an elliptic
  curve at the CM point τ = i have minimal-polynomial degree > 16 by PSLQ (they live
  in the ray class field of conductor 12, degree ~24 over Q).  A "small prime" F_p
  instance of a level-12 structure therefore needs F_{p^d} with d ~ 12 (or a splitting
  prime), i.e. ~d^2 = 144x the arithmetic of the prime-field case.
* **(c) The walk only needs a small field.**  The walk requires the kernel to be
  rational over F_p; the kernel's level-4 theta coordinates then live in the (small)
  field of the level-4 structure composed with the kernel field.  A level-12 structure
  forces the *whole* 12-torsion in, which is exactly what the walk avoids.

Consequence for the project: the level-12 route is a valid theoretical device and its
translation action is now validated, but over F_p the kernel data should come from the
curve (genus-4 division polynomials / Mumford arithmetic) in the kernel's own field.
