# Protocol: Wave 73D (`BIN-PRIME-KOBLITZ-SETUP-PHASE-VS-RHO-20261225`)

**Spec ID:** `EXP-BPKS-001`  
**Audited Lead:** `LEAD-ICB-koblitz-setup-phase-cost` (`knowledge/leads/ecdlp/ic-binary/LEAD-ICB-koblitz-setup-phase-cost.yaml`, `oracle_class: engineering`)  
**Frozen Seed Manifest:** `SEEDS.json` (immutable after Commit 1)  
**Toolchain:** Zero-dep Rust (`rustc 1.98.0`, `#![forbid(unsafe_code)]`, 0 clippy warnings) + Zero-dep core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only) + Otto audit (`otto audit --reverify`)

---

## 1. Scientific Objective & Lead Alignment

`LEAD-ICB-koblitz-setup-phase-cost` observes that in the one-target binary Koblitz index-calculus (IC) pipeline (Table A, `docs/ic/BASELINES.md`), the target-independent reusable **setup phase** (factor-base construction, pair/partial harvesting, and sparse `mod r` linear algebra) accounts for **98.5%–99.7%** of total one-target cold cost `S`, while single-target individual-log descent accounts for at most **1.4%** (and beats matched Pollard rho online). Constant-factor levers (per-size `K` retune, orbit fast path, structured linear algebra) attack setup, but cannot alter the asymptotic exponent.

This study executes a completely self-contained, zero-dependency, end-to-end verified audit resolving every sub-question of `LEAD-ICB-koblitz-setup-phase-cost` and contrasting binary Koblitz curves directly against prime-field `E(F_p)` (`n = 1`):

1. **Panel 1 (Positive Control — Koblitz Frobenius-Orbit Compression & Setup Engineering Speedup):**
   - Curves: Six exact almost-prime binary Koblitz curves $E_a(\mathbb{F}_{2^n}): y^2 + x y = x^3 + a x^2 + 1$ across prime degrees $n \in \{13, 17, 19, 23\}$ covering both $a = 0$ ($\mu = -1$, $h = 4$) and $a = 1$ ($\mu = +1$, $h = 2$): `K13_a0` ($r=2003$), `K17_a1` ($r=65587$), `K19_a0` ($r=130873$), `K19_a1` ($r=262543$), `K23_a0` ($r=2095853$), and `K23_a1` ($r=4196903$).
   - Verify `100.0%` exact Frobenius endomorphism law $\tau(x, y) = (x^2, y^2)$, characteristic polynomial $\tau^2 - \mu \tau + 2 = 0$, exact eigenvalue $\lambda_\tau \bmod r$ ($\tau(P) = [\lambda_\tau]P$ and $\lambda_\tau^n \equiv 1 \pmod r$), and exact `2n`-orbit factor-base compression $|\mathcal{B}| / |\mathcal{B}_{\text{orb}}| = 2n \in \{26, 34, 38, 38, 46, 46\}$.
   - Compare **`naive_koblitz_setup`** (unquotiented factor base $\mathcal{B}$ of size $|\mathcal{B}| = 2n K_{\text{orb}}$ with no Frobenius compression + dense Gaussian elimination $\bmod r$) directly against **`engineered_koblitz_setup`** (`2n`-orbit-reduced factor base $\mathcal{B}_{\text{orb}}$ of size $K_{\text{orb}}$ + `1LP` orbit-merged cycle harvesting + `2`-core leaf-peeling + exact sparse Wiedemann + Berlekamp-Massey $\bmod r$ + individual-log descent) on exact counted group/field operations and wall time, verifying `100.0%` `[k_rec]G == Q`.

2. **Panel 2 (Head-to-Head One-Target Koblitz Setup+Descent vs Matched `2n`-Frobenius Pollard Rho & Multi-Target Amortization):**
   - Record every IC phase separately with ZERO uncharged phases:
     - `setup_harvest_ops` (factor-base construction + `1LP` orbit-merged cycle harvesting),
     - `setup_la_ops` (`2`-core leaf-peeling + sparse Wiedemann $\bmod r$ matvecs & Berlekamp-Massey),
     - `setup_total_ops = setup_harvest_ops + setup_la_ops` (with explicit GAE accounting),
     - `descent_ops` (single-target individual-log descent across 8 deterministic targets per curve = 48 targets total, `100%` verified `[k_rec]G == Q`).
   - Run a **factor-base `K`-retune sweep** across multipliers $\{0.5, 1.0, 1.5, 2.0\} \times K_{\text{orb}}$ on every Koblitz curve to directly test whether any `K` retune can push one-target cold cost below matched rho.
   - Benchmark head-to-head against matched **`2n`-Frobenius-quotiented `W = 16` Pollard rho** (`O(1)` RAM, stateless Wiener–Zuccherato negation-2-cycle escape, exploiting the exact same `2n` symmetry $\langle \tau, -1 \rangle$) on the exact same 48 targets (`48/48` verified `[k_rec]G == Q`).
   - Fit OLS log-log scaling exponents ($\alpha_{\text{setup}}$, $\alpha_{\text{desc}}$, $\alpha_\rho$) vs $\log N_{\text{orb}}$ where $N_{\text{orb}} = (r-1)/(2n)$, and compute calibrated **multi-target amortization break-even** $L^* = \text{Cost}_{\text{setup}} / \text{Cost}_\rho$ for `ECC2K-130`, `K-163`, and `K-233` (both from exact analytical model and calibrated empirical fit).

3. **Panel 3 (Prime-Field `E(F_p)` (`n = 1`) Comparison — Zero Frobenius Orbit Compression):**
   - Curves: Eight ordinary prime-order $E(\mathbb{F}_p)$ curves spanning `13..23b` (`FP13_1`, `FP13_2`, `FP17_1`, `FP17_2`, `FP19_1`, `FP19_2`, `FP23_1`, `FP23_2`), 8 cold targets per curve = `64/64` verified cold solves.
   - Certify `100.0%` Frobenius triviality ($x^p \equiv x \pmod p$, $y^p \equiv y \pmod p$, Frobenius orbit size `1`, symmetry order `|Aut| = 2`, factor-base compression `2.00x` vs `26x..46x` on binary Koblitz).
   - Run the identical engineered IC pipeline (negation-only `2`-orbit compression + `1LP` merging + `2`-core leaf-peeling + exact sparse Wiedemann $\bmod r$ + individual-log descent) head-to-head against matched negation-only `W = 16` Pollard rho (`O(1)` RAM) on all 64 targets (`64/64` verified `[k_rec]G == Q`), comparing setup cost, scaling exponents, and multi-target break-even $L^*$ against binary Koblitz curves of matched prime order $r$.

---

## 2. Exact Accounting Rules (Zero Uncharged Phases)

- **Group-Addition Equivalents (GAE):** Every elliptic-curve group addition/doubling counts as `1` group op (`gae`). Modular $\mathbb{F}_r$ arithmetic operations in linear algebra (sparse Wiedemann matvec multiply-adds and dense Gaussian elimination pivot multiply-adds) are counted both as raw `mod_r_ops` and converted conservatively to GAE at `10 mod_r_ops = 1 gae` (and sensitivity-checked at `w = 0`, `w = 0.1`, `w = 1.0`, matching `docs/ic/BASELINES.md` §5a convention!).
- **Strict Cold Accounting:** `cold_ops = setup_harvest_ops + setup_la_gae + descent_ops`. No factor-base construction, relation harvesting, or linear-algebra phase is omitted.
- **Verification Gate:** Every single recovered scalar $k_{\text{rec}}$ across all arms (`naive_koblitz_setup`, `engineered_koblitz_ic`, `k_retune_sweep`, `koblitz_rho_2n`, `fp_engineered_ic`, `fp_rho_neg`) MUST pass exact elliptic-curve recomputation $[k_{\text{rec}}]G == Q$ (`100.0%`, `0` failures).

---

## 3. Lean 4 Formalization Scope

`lean/KoblitzSetupPhaseVsRho.lean` (zero-dep core Lean 4 `v4.34.1`, `>= 65` constructive proved theorems, `0 sorry`, standard axioms only, `lake build < 15 s`) formalizes:
1. Koblitz Frobenius characteristic identity $\tau^2 - \mu \tau + 2 = 0$, $\mathbb{Z}[\tau]$ norm multiplicativity and positive-definiteness, and exact Lucas group orders for all 6 study curves,
2. Exact `2n`-orbit factor-base compression $|\mathcal{B}_{\text{orb}}| \cdot (2n) = |\mathcal{B}|$, exact `2n | (r - 1)` divisibility, and exact `mod r` log transport $\log(\pm \tau^j(P)) \equiv \pm \lambda_\tau^j \log(P) \pmod r$ plus `1LP` orbit-merge elimination soundness,
3. `2`-core leaf-peeling and sparse Wiedemann minimal-polynomial inversion soundness,
4. Exact one-target setup dominance (`Setup >= c * N_orb^{alpha}` with `alpha > 1/2` strictly exceeds `O(sqrt(N_orb))` for all large `N_orb`, plus the AM-GM no-`K`-retune escape barrier for all `K >= 1`),
5. Exact multi-target amortization threshold $L^* = \text{Setup} / \text{Rho}$ and divergence $L^* \to \infty$ as $N_{\text{orb}} \to \infty$,
6. Prime-field $n = 1$ Frobenius triviality (`Frob(x) = x mod p`, `|Aut| = 2`, zero Frobenius compression, `n`-fold orbit inflation).

---

## 4. Invalidation & Runtime Gates

- Any failed `[k_rec]G == Q` verification in any arm invalidates the study (`falsifier_triggered = true`).
- Any Frobenius law or `2n`-orbit compression mismatch invalidates the study.
- Any `sorry` or non-standard axiom in `lean/KoblitzSetupPhaseVsRho.lean` invalidates the study.
- Clean-tree `benchrec` wall time must remain strictly `< 20 s`.
- All empirical figures in prose must carry `[pcc:unverified]`, with zero new `PCC-*` IDs minted.
