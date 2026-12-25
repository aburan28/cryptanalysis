# Preregistered Protocol: Binary First-Fall-Degree Assumptions Audit (`LEAD-ICE-first-fall-degree-assumptions`)

**Experiment ID:** `EXP-BIN-FFD-AUDIT-001`  
**Lead Resolved:** `LEAD-ICE-first-fall-degree-assumptions` (`KR-IC-139da0`, `KR-IC-889857`, `GOAL-SEMBIN-fcb7a2`, `GOAL-SEMBIN-5078bc`)  
**Sources Audited:** Semaev (2015) Assumption 1 ($d_{F_4} \le 4$), Nagao (2015/984) Lemma 4 & Proposition 5, Kosters–Yeo (arXiv:1503.08001) Sec. 4 (Corollary 4.11 & Remark 4.12), Hodges–Petit–Schlather (2014) / Huang–Kosters–Yeo (CRYPTO 2015) first-fall / $V_{F,D}$ filtration, and Kousidis–Wiemers (arXiv:1906.05594) first-fall bounds and $\omega = 9/4$ operational barrier.  
**Target Scope:** Public synthetic ordinary binary curves $E / \mathbb{F}_{2^n}$ ($n \in \{4, 5, 6, 7, 8, 9, 11\}$), public prime-field controls $E(\mathbb{F}_p)$ ($p \in \{17, 31, 61, 127\}$), and published standard parameter sizes (`ECC2K-130` / $n=131$, `K-163`, `B-233`, `B-283`, `secp256k1`). No non-public keys or production targets.  
**Claim Hygiene:** Every empirical count, ratio, exponent, or finding in this study is tagged `[pcc:unverified]`; zero `PCC-*` ledger IDs are minted.

---

## 1. Research Question & Exact Mathematical Definitions

Subexponential binary-field ECDLP index-calculus claims rest on two consecutive bridges `[pcc:unverified]`:
1. A **first-fall bridge** asserting that Weil-descended Semaev summation-polynomial systems uniformly suffer a nontrivial first fall at low degree (e.g. $d_{\mathrm{ff}} = 2$ for $S_3$ via the Artin–Schreier trace morphism, or $d_F \le d'_F$ via Nagao Lemma 4, or coset-shift invariance via Nagao Proposition 5).
2. A **solving-degree bridge** (Semaev Assumption 1, $d_{F_4} \le 4$; or strong first-fall assumption $d_{F_4} = d_{\mathrm{true\_ff}}$) asserting that a low first fall degree bounds the maximal step degree $d_{F_4}$ reached by F4 / Groebner-basis computation.

Let $R = \mathbb{F}_2[x_1, \dots, x_N]$, let $S_{\mathrm{fe}} = \{x_i^2 + x_i : 1 \le i \le N\}$ be the Boolean field equations, let $B = R / (S_{\mathrm{fe}})$ be the squarefree Boolean quotient ring (monomials indexed by bitmasks $m \in \{0, \dots, 2^N - 1\}$ with degree $\deg(m) = \mathrm{popcount}(m)$), and let $B_{\mathrm{hom}} = \mathbb{F}_2[x_1, \dots, x_N]/(x_i^2)$ be its associated graded square-zero algebra. For a system $F = \{f_1, \dots, f_M\} \subset R$ with Boolean reduction $\bar{F} \subset B$, we separate **four distinct degree invariants**:

1. **`d_fake_ff` (Fake / leading-form first fall degree):**
   - In the **Boolean quotient leading-form sense** (Panel 1a & 1c): the least degree $D \ge 2$ at which the top-degree homogeneous parts $\{f_i^{\mathrm{top}}\} \subset B_{\mathrm{hom}}$ admit a nontrivial homogeneous syzygy $\sum_i g_i f_i^{\mathrm{top}} = 0$ in $B_{\mathrm{hom}}$ with $\deg(g_i) + \deg(f_i) = D$ that lies outside the trivial Koszul + square-zero syzygy space $\mathrm{Triv}_D$, **ignoring** whether the actual lower-degree residual $\sum_i g_i f_i \in B_{< D}$ vanishes or already lies in the lower-degree closed filtration $V_{F, D-1}$.
   - In **Nagao 2015/984 Definition 6** (Panel 1b, equality reading of condition (1)): $d'_F(F)$ is the least $D \ge 1$ admitting multipliers $g_i \in B$ with $\max_i \deg(\overline{g_i f_i}) = D$ (products reduced modulo $S_{\mathrm{fe}}$ *before* measuring degree), $\deg(\sum_i \overline{g_i f_i}) < D$, and $\sum_i \overline{g_i f_i} \notin V^{\mathrm{bool}}_{F, <D}$.
2. **`d_true_ff` (True first fall degree — Hodges–Petit–Schlather / Kosters–Yeo Sec. 4 / HKY filtration $V_{F,D}$):**
   - Let $V_{F, D} \subseteq B_{\le D}$ be the least $\mathbb{F}_2$-subspace containing $\{\bar{f} \in \bar{F} : \deg(\bar{f}) \le D\}$ and closed under multiplication by any variable $x_j$ whenever $\deg(h) < D$ (equivalently, closed under all monomial products $m \cdot h$ with $\deg(m) + \deg(h) \le D$). We compute $V_{F, D}$ by **two independent algorithms** (high-degree-first filtered echelon closure and numeric-pivot projection-kernel closure) and assert exact subspace equality on every instance.
   - Define the low-degree intersection $L_D = V_{F, D} \cap B_{< D}$ and the count of genuinely new nonzero low-degree ideal classes born at degree $D$:
     $$\Delta_{\mathrm{fall}}(D) = \dim_{\mathbb{F}_2}(V_{F, D} \cap B_{< D}) - \dim_{\mathbb{F}_2}(V_{F, D-1}).$$
   - Then `d_true_ff` is the **least degree $D \ge 2$** such that $\Delta_{\mathrm{fall}}(D) > 0$. By exact rank-nullity on the top-degree projection $\pi_D : V_{F, D} \to B_D$, $\dim L_D = \dim V_{F, D} - \mathrm{rank}(\pi_D(V_{F, D}))$, and $\Delta_{\mathrm{fall}}(D) > 0$ holds if and only if there exists a degree-$D$ leading-form syzygy whose residual survives modulo *both* trivial Koszul/field-equation syzygies *and* $V_{F, D-1}$.
   - In Panel 1b (Nagao Lemma 4 over $R$), we additionally compute exact Nagao Definition 5 true first fall degree $d_F$ in the unreduced polynomial ring $R = \mathbb{F}_2[x_1,\dots,x_N]$ under **both** true-side placements of $S_{\mathrm{fe}}$ ($S_{\mathrm{fe}}$ outside the true system, and $S_{\mathrm{fe}}$ inside the true system).
3. **`d_reg` (Degree of regularity in $B_{\mathrm{hom}}$):**
   - The least degree $D \ge 1$ such that the homogeneous Macaulay matrix $M_D^{\mathrm{hom}}(\{f_i^{\mathrm{top}}\})$ in $B_{\mathrm{hom}} = \mathbb{F}_2[x_1,\dots,x_N]/(x_i^2)$ achieves full column rank $\binom{N}{D}$ (equivalently, the Hilbert function $\mathrm{HF}_{B_{\mathrm{hom}}/(F^{\mathrm{top}})}(D) = 0$). Where the homogeneous ideal is positive-dimensional in $B_{\mathrm{hom}}$, we record $d_{\mathrm{reg}} = N + 1$ (or exact saturation degree $d_{\mathrm{sat}}$ separately).
4. **`d_F4` (Exact F4 solving degree via `msolve 0.11.0`):**
   - The exact maximum step degree reached across all F4 elimination rounds of `msolve -g 2 -v 2` in `boolean` ring mode (DRL monomial order) executed on the identical Boolean polynomial system (or the maximum initial generator degree when F4 terminates in zero S-pair rounds).

---

## 2. Experimental Panels

### Panel 1 — Exact Four-Degree Separation, Finite Counterexample, Nagao Refutations & Gap Ladder

- **Panel 1(a) — Exact `n = n' = 4, x_R = 1` Finite Counterexample & Parity Replay (`KR-IC-139da0`):**
  - Re-derive from scratch over $\mathbb{F}_{16} = \mathbb{F}_2[X]/(X^4+X+1)$ on $E: y^2 + xy = x^3 + x^2 + 1$ with basis $[9, 3, 2, 12]$ and target $x_R = 1$ (matching frozen SHA-256 `89ab8e668c510572bbf9307f105b2eaf46858ad900f0b6b4a2fce8803e0ba6eb`).
  - Certify: (i) archived set-OR multiplication bug vs parity-corrected XOR multiplication on equation 0 multiplied by $u_0$ (extra cancelling masks `1, 17, 129`; `64/256` truth-table disagreements vs `0/256` for XOR); (ii) direct-row ranks `(1, 11, 53)` with top projections `(1, 10, 41)` and `new_falls = (0, 0, 1)`; (iii) full closed Boolean-quotient filtration ranks `(1, 11, 79)` with top projections `(1, 10, 56)`, `low_dim = (0, 1, 23)`, `new_falls = (0, 0, 12)` (`0` new classes at degree 2, `12` at degree 3); (iv) rank-raising closure failure witness $W$ (18 terms, degree 2) with $u_0 W$ raising direct degree-3 rank `53 -> 54`; (v) four-degree separation `(d_fake_ff, d_true_ff, d_reg, d_F4)` via `msolve 0.11.0`; (vi) seeded 80-draw Semaev $S_3$ parity audit comparing buggy set-OR vs corrected XOR vs closed Boolean filtration.
- **Panel 1(b) — Nagao Lemma 4 & Proposition 5 Refutations over $\mathbb{F}_2$ (`KR-IC-889857`, `KN-FIND-936151`):**
  - **(i) Nagao Lemma 4 ($d_F \le d'_F$ false in both true-side placements):** Verify Witness A ($N = 2$: $f_1 = x_1^2 x_2$, $f_2 = x_1 x_2 + x_1$) and Witness B ($N = 3$ multilinear: $f_1 = x_1 x_2 + x_3$, $f_2 = x_1 x_3 + x_2$) both satisfy `d'_F = 2 < d_F = 3` under *both* $S_{\mathrm{fe}}$ outside and $S_{\mathrm{fe}}$ inside the true system; verify fake-side inertness of $S_{\mathrm{fe}}$; run a 400-pair random multilinear $N = 3$ sweep (`seed = 20260916`) measuring violation rate and verifying 100% soundness recovery via `U-4` unreduced-degree bookkeeping ($\max_i \deg_{\mathrm{unred}}(g_i f_i) \le d'_F$).
  - **(ii) Invertible linear-recombination non-invariance of `d_true_ff`:** Certify explicit $\mathrm{GL}_M(\mathbb{F}_2)$-equivalent generator pairs $(F, A F)$ with identical ideal $\langle F \rangle = \langle A F \rangle$ where `d_true_ff(F) = 2 < 3 = d_true_ff(A F)`.
  - **(iii) Nagao Proposition 5 coset-shift non-invariance ($V \to V + c$):** Sweep all/sampled affine coset shifts $V + c$ on synthetic binary Semaev $S_3$ systems ($n \in \{4, 5, 6, 7, 8\}$), certifying explicit systems where shifting $V \to V + c$ strictly changes `d_true_ff` and/or `d_F4` (checked via `msolve 0.11.0`) `[pcc:unverified]`.
- **Panel 1(c) — Exact `d_true_ff` vs `d_F4` Gap Ladder (`n in {4, 5, 6, 7, 8, 9, 11}`, `m in {2, 3}`) + Prime-Field Controls:**
  - Across **128 synthetic ordinary binary curve instances** split across Stream A (64 instances) and held-out Stream A' (64 instances), spanning $n \in \{4, 5, 6, 7, 8, 9, 11\}$ and $m \in \{2, 3\}$ (direct Weil-descended $S_3$ for $m = 2$, quadratic symmetrized $S_4(\sigma_1, \sigma_2, \sigma_3; x_R)$ for $m = 3$), compute exact `(d_fake_ff, d_true_ff, d_reg, d_F4)` with 100% `msolve 0.11.0` cross-check and 100% dual-closure-method equality check.
  - Run **prime-field controls** $E(\mathbb{F}_p)$ for $p \in \{17, 31, 61, 127\}$ (verifying $S_3$ over $\mathbb{F}_p$ has extension degree $1$, no Frobenius squaring linearization $(a+b)^2 \neq a^2 + b^2$, and no Boolean quotient $x^2 = x$).

### Panel 2 — Scoped First-Fall Cost & $\omega = 9/4$ Operational Barrier Audit

- Evaluate the contested FFD complexity model at $c(\omega) = 2\omega / 3$ across $\omega \in \{2.0, 2.25\,(9/4), 2.371552, 2.807355, 3.0\}$ on `ECC2K-130` ($n=131$), `K-163`/`B-163` ($n=163$), `B-233` ($n=233$), `B-283` ($n=283$), and prime-field control `secp256k1` ($256$-bit $\mathbb{F}_p$):
  1. Asymptotic $L_{2^n}(2/3, 2\omega/3)$ (both base-$e$ and base-$2$ formulations) and the `KN-LIT-58d42d` reference row ($2^{68.96}$ at $n=131$ for $\omega = 9/4$ vs Koblitz rho $2^{60.8}$ and generic $2^{65.5}$; turning points $n = 227$ at $\omega = 9/4$ vs $n = 357$ at published $\omega$).
  2. Concrete discrete binomial optimization $\min_{m \ge 2} \max(2n/m,\; n/m + \log_2(m!) + \omega \log_2 \binom{n + D(m)}{D(m)})$ under both optimistic $D(m) = m$ and Kousidis–Wiemers $D(m) = m^2 - m + 1$, plus coherent dense memory $\log_2 \binom{n+D}{D}^2$.
  3. Sensitivity to solving-degree slack ($D \to D + 1$, matching Panel 1c's observed $d_{F_4} > d_{\mathrm{true\_ff}}$ gap).
  4. Explicit prime-field non-transfer audit (`transfers_to_prime_field_fp: false` for `secp256k1`).

### Panel 3 — Core Lean 4 Formalization (`lean/FirstFallDegreeAudit.lean`)

- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only: `propext`, `Classical.choice`, `Quot.sound`; zero `native_decide`).
- Formalize `35+` constructive/algebraic theorems covering:
  1. Boolean quotient polynomial algebra $\mathbb{F}_2[x_1,\dots,x_N]/(x_i^2 - x_i)$ and characteristic-2 Frobenius linearity.
  2. Formal definitions and strict separations of `d_fake_ff`, `d_true_ff`, `d_reg`, and `d_F4`.
  3. Kernel-checked finite counterexample witnessing `0` new degree-2 classes (refuting the uniform degree-2 trace-fall bridge) and kernel-checked Nagao Lemma 4 (`d'_F = 2 < 3 = d_F`), linear-recombination non-invariance, and coset-shift non-invariance witnesses.
  4. **Scoped First-Fall Theorem:** Exact hypotheses (nontrivial leading-form syzygy outside Koszul + FieldEq, U-4 unreduced-degree preservation, and strict nonzero residual projection modulo $V_{F, D-1}$ via separating linear functional) under which a degree-$D$ fall provably produces a new ideal element at degree $< D$ — together with formal proofs that Semaev trace morphisms do NOT uniformly satisfy the residual-projection hypothesis and that `d_true_ff` does NOT upper-bound `d_F4`.
  5. Exact rational/integer inequalities for the $\omega = 9/4$ operational barrier ($2 \cdot (9/4)/3 = 3/2$, $68.96 > 60.8$, $227 > 163 > 131$).

---

## 3. Implementation & Runtime Constraints

- Native Rust crate `native/` MUST be zero-dependency (`#![forbid(unsafe_code)]`), deterministic from `SEEDS.json`, with strict bounded loop caps on every closure and elimination routine.
- Total `benchrec` wall-clock runtime MUST be `< 45 s` (target `< 25 s`).
- All artifacts validated with `cargo test --release`, `cargo clippy --all-targets -- -D warnings`, `lake build`, `expspec validate`, `tools/benchrec.py`, `/home/adamburan/work/otto/bin/otto audit --reverify`, `otto lint-prose`, and `tools/prepush_research_gate.py --base origin/main`.
