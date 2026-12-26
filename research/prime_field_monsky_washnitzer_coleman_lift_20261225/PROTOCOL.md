# Wave 74C Protocol: Monsky–Washnitzer `p`-Adic Cohomology (`H^1_{MW}`), Kedlaya `2 x 2` Frobenius Matrix, & `p`-Adic Coleman-Integral Torsion-Annihilation Audit (`PRIME-MONSKY-WASHNITZER-FROBENIUS-COLEMAN-LIFT-20261225`)

- **Study ID:** `PRIME-MONSKY-WASHNITZER-FROBENIUS-COLEMAN-LIFT-20261225` (`EXP-PMWC-001`)
- **Branch:** `research/prime-monsky-washnitzer-coleman-lift-20261225`
- **Owner:** `antigravity-wave74c`
- **Created:** `2026-12-26`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Objective

Monsky–Washnitzer `p`-adic de Rham cohomology `H^1_{MW}(E)` — computed explicitly via Kedlaya's `2 x 2` Frobenius matrix `M_F in M_2(Z/p^k Z)` on the differential basis `{omega_0 = dx/(2y), omega_1 = x dx/(2y)}` — recovers the exact Frobenius trace `t_E = Tr(M_F)` and unit-root eigenvalue `alpha_unit mod p^k` in polynomial time, while the `p`-adic Coleman integral `L(P) = int_O^P omega_0 mod p^2` solves the discrete logarithm problem on anomalous (`#E(F_p) = p`) curves in `O(1)` field operations.

This study builds a live, zero-dependency Rust (`#![forbid(unsafe_code)]`) Kedlaya `2 x 2` Monsky–Washnitzer Frobenius matrix and `p`-adic Coleman-integral engine alongside a zero-dependency core Lean 4 (`v4.34.1`) formalization to prove both formally and empirically the **Coleman-Integral Torsion-Annihilation & Lift-Perturbation-Only Theorem**:
- When `gcd(N, p) = 1` (every ordinary prime-order `E(F_p)`), the short exact sequence `0 -> E_1(Z/p^k Z) -> tilde{E}(Z/p^k Z) -> E(F_p) -> 0` splits uniquely via the canonical `N`-torsion Teichmüller lift `tau: E(F_p) -> tilde{E}(Z/p^k Z)[N]`, so every lift decomposes uniquely as `tilde{P} = tau(P) + e_P` (`e_P in E_1(Z/p^k Z)`).
- Every additive `p`-adic Coleman integral `L: tilde{E}(Z/p^k Z) -> Z/p^k Z` annihilates the `N`-torsion component identically (`L(tau(P)) == 0 mod p^k`), yielding `L(tilde{P}) == L(e_P) mod p^k` — strictly measuring user-injected lift noise `e_P` with `0.000` mutual information about `k = dlog_G(P)`.

We address four core questions:
1. **Q1 (Positive Controls — Kedlaya `M_F mod p^3` & Anomalous Coleman `O(1)` Solver):** Does our zero-dep Kedlaya `2 x 2` Monsky–Washnitzer engine recover `20/20` exact traces `Tr(M_F) == t_E mod p^3`, `20/20` determinants `det(M_F) == p mod p^3`, and `20/20` unit-root eigenvalues `alpha_unit^2 - t_E * alpha_unit + p == 0 mod p^3` on `p in [11, 251]`, while our live anomalous Coleman-integral solver verifies `100.0%` additivity and `120/120` exact `O(1)` DLP recoveries on `12` anomalous `10..20b` curves?
2. **Q2 (Torsion Annihilation & Perturbation-Only Decomposition):** On `16` ordinary prime-order `10..18b` curves lifted to `tilde{E}(Z/p^3 Z)`, does `tau(P)` verify `100.0%` `[N]tau(P) == O mod p^3`, `100.0%` homomorphism, and `100.0%` Coleman annihilation `L(tau(P)) == 0 mod p^3`, while `3` arbitrary lift recipes (`min_x`, `centered_x`, `unit_root_aligned`) verify `100.0%` `L(tilde{P}) == L(e_P) mod p^3` across `24,576` points with `0.000` mutual information (`AUC in [0.49, 0.51]`, `max |Z| < 2.0`) across `6` statistical channels?
3. **Q3 (Ordinary-vs-Anomalous Dichotomy & Cold `W = 16` Pollard Rho Baseline):** Across `16` ordinary prime-order `12..20b` curves (`64` cold targets), does `W = 16` Pollard rho verify `64/64` exact `[k_rec]G == Q` with `O(1)` RAM and `alpha_rho ~ 0.50`, establishing the structural separation between polynomial-time cohomology (`#E(F_p)`), `O(1)` anomalous Coleman collapse (`N = p`), and `Omega(sqrt(N))` ordinary ECDLP (`gcd(N, p) = 1`)?
4. **Q4 (Constructive Core Lean 4 Certification):** Can the `2 x 2` Cayley–Hamilton / Frobenius characteristic equation, exact Coleman-integral torsion-annihilation theorem, perturbation-only decomposition theorem, unique Teichmüller splitting theorem, and ordinary-vs-anomalous dichotomy be proved constructively in zero-dep core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`, `0` custom axioms, `lake build < 15 s`)?

## 2. Experimental Design (3 Empirical Panels + Lean 4 Formalization)

All curve selections, point lifts, and ECDLP targets are deterministically generated from immutable `SEEDS.json` (`splitmix64-v1`). All `Z/p^k Z` curve arithmetic uses exact Renes–Costello–Batina (RCB) complete projective formulas (`#![forbid(unsafe_code)]`, zero external crates).

### Panel 1 — Positive Controls: Kedlaya `2 x 2` Monsky–Washnitzer Frobenius Matrix & Anomalous Coleman `O(1)` DLP Solver
- **Control 1A (`20` prime-order curves `p in [11, 251]`, precision `p^3`, working precision `p^8`):**
  - For each prime `p` in `SEEDS.json["panel1a_primes"]`, deterministically select an ordinary prime-order short Weierstrass curve `E/F_p: y^2 = x^3 + A x + B` (`gcd(N, p) = 1`, `N` prime).
  - Compute the exact Frobenius action `sigma(omega_i)` (`i in {0, 1}`) via truncated binomial expansion of `(1 + (f(x^p) - f(x)^p)/y^{2p})^{-1/2}` (`5` terms, `m = 0..4`), exact Bezout pole reduction (`d(B(x) y^{-(2s-1)})`), and exact horizontal Griffiths–Dwork degree reduction (`d(x^r y)`), tracking every division by `p` over `Z/p^8 Z` and reducing the final `2 x 2` matrix `M_F` modulo `p^3`.
  - Verify `Tr(M_F) == t_E mod p^3` against brute-force `#E(F_p)`, `det(M_F) == p mod p^3`, and Hensel-lifted unit-root eigenvalue `alpha_unit^2 - t_E * alpha_unit + p == 0 mod p^3` (`alpha_unit == t_E mod p`).
- **Control 1B (`12` anomalous `#E(F_p) = p` curves `10..20b`, `120` ECDLP targets):**
  - Generate `12` verified anomalous curves (`#E(F_p) = p`, CM discriminants `D in {-11, -19, -43, -67, -163}` with `4p = 1 + |D| v^2`), lift non-canonically to `tilde{E}(Z/p^2 Z)` (`[p]tilde{G} != O mod p^2`).
  - Compute the exact `p`-adic Coleman integral `L(P) = log_{hat{E}}(t([p]tilde{P})) mod p^2` (`t = -X/Y`).
  - Verify `1,200/1,200` (`12 x 100`) exact additivity `L(P + Q) == L(P) + L(Q) mod p^2` and `120/120` (`12 x 10`) exact `O(1)` DLP recovery `k_rec = (L(Q)/p) * (L(G)/p)^{-1} mod p` with `[k_rec]G == Q`.

### Panel 2 — Exact Coleman-Integral Torsion Annihilation & Perturbation-Only Decomposition (`16` Ordinary Prime-Order Curves `10..18b`)
- Across `16` ordinary prime-order `E(F_p)` curves (`10..18b`, `gcd(N, p) = 1`) lifted to `tilde{E}(Z/p^3 Z)`:
  1. **Canonical `N`-torsion Teichmüller lift `tau(P) = [p^2 * (p^{-2} mod N)] tilde{P} mod p^3`:**
     - Across `200` random pairs per curve (`3,200` pairs total), verify `100.0%` exact `[N]tau(P) == O mod p^3`, `100.0%` exact homomorphism `tau(P + Q) == tau(P) + tau(Q) mod p^3`, and `100.0%` lift-independence across distinct initial lifts.
     - Compute the exact `p`-adic Coleman integral `L(tilde{P}) = N^{-1} * log_{hat{E}}(t([N]tilde{P})) mod p^3` on `512` points per curve (`8,192` points total) at `tau(P)`, verifying `8,192/8,192` (`100.0%`) exact torsion annihilation `L(tau(P)) == 0 mod p^3`.
  2. **Perturbation-Only Decomposition Audit (`3` Arbitrary Lift Recipes x `512` points/curve = `24,576` lifted points):**
     - Recipes: `min_x` (canonical minimal `x in [0, p-1]` with Hensel-lifted `y`), `centered_x` (balanced `x in [-(p-1)/2, (p-1)/2]` mod `p^3`), and `unit_root_aligned` (`x` perturbed using exact `p`-adic digits of the Hensel unit root `alpha_unit mod p^3`).
     - For every lifted point `tilde{P}`, form `e_P = tilde{P} - tau(P) in E_1(Z/p^3 Z)` and verify `24,576/24,576` (`100.0%`) exact equality `L(tilde{P}) == L(e_P) mod p^3`.
     - Audit `6` statistical channels between `L_1(tilde{P}) = (L(tilde{P})/p) mod p` and secret scalar `k = dlog_G(P)`: `LSB(k)`, `MSB(k)`, `k < N/2`, `corr(L, k)`, `AUC`, and `MI` (`8x8` bins, Miller–Madow bias-corrected + raw).

### Panel 3 — Ordinary-vs-Anomalous Cohomological Dichotomy & Cold `W = 16` Pollard Rho Baseline (`12..20b`, `64` Solves)
- Across `16` ordinary prime-order `12..20b` curves (`4` cold targets per curve = `64` solves), run deterministic cold `W = 16` Pollard rho (Floyd cycle-finding with fixed `16`-entry walk table, `O(1)` RAM), verify `64/64` exact `[k_rec]G == Q`, record exact group steps, wall time, RAM bytes, and OLS `log2(steps)` vs `log2(N)` scaling exponent `alpha_rho`.

## 3. Invalidation & Quality Gates
- Any Panel 1A trace/determinant/unit-root mismatch or Panel 1B additivity/DLP failure invalidates the run.
- Any Panel 2 torsion-annihilation, homomorphism, or `L(tilde{P}) == L(e_P)` mismatch invalidates the run.
- Any unverified Panel 3 Pollard rho solve invalidates the run.
- Any `sorry`, custom axiom, or `native_decide` in `lean/MonskyWashnitzerColemanLift.lean` invalidates the formalization.
- Final measurements must run on a clean git tree (`commit_dirty: false`) via `tools/benchrec.py` (`wall_s < 20 s`), pass `/home/adamburan/work/otto/bin/otto audit --reverify`, `otto lint-prose REPORT.md`, and `tools/prepush_research_gate.py --base origin/main`.
