# Report: Frey–Lange Trace-Zero Subvarieties $T_n(E)$, Galois Descent, and Base-Change Extension Index Calculus vs Cold Prime-Order $E(\mathbb{F}_p)$ ECDLP (`PRIME-GALOIS-DESCENT-ARTIN-SCHREIER-TRACE-ZERO-VARIETY-20261225`)

- **Study ID:** `PRIME-GALOIS-DESCENT-ARTIN-SCHREIER-TRACE-ZERO-VARIETY-20261225`
- **Expspec ID:** `EXP-PTZV-001`
- **Branch:** `research/prime-trace-zero-subvariety-galois-20261225`
- **Verdict:** **`CLOSED_OBSTRUCTION`** (`falsifier_triggered: false` `[pcc:unverified]`)
- **Benchrec Record:** `benchmarks/records/20261226T1211Z-prime-trace-zero-subvariety-galois.json` (`commit_dirty: false`, `wall_s = 0.423 s`, Commit 2 `c551d9af0d` `[pcc:unverified]`)
- **Raw Data:** `benchmarks/20261225-prime-trace-zero-subvariety-galois/results.json` (`sha256: 81492b6330528e3b0c13697d2962178852ca2040ffbc6bed80745751fa07a2a8` `[pcc:unverified]`)
- **Lean 4 Formalization:** `research/prime_field_trace_zero_subvariety_galois_20261225/lean/TraceZeroSubvarietyGaloisWall.lean` (`143` public constructive theorems, `0 sorry`, axioms `[propext, Quot.sound]` only, `sha256: 45f458eea77b47c42f4744a5805c0fd3d1b93607e3e3866c54565f3bdcba5357`, `10.935 s` build `[pcc:unverified]`)
- **Visuals:** `REPORT.svg` and `REPORT.pdf` (vector figures generated directly from `results.json`).

## 1. Executive Summary

Frey–Lange trace-zero subvarieties $T_n(E) = \ker(\operatorname{Tr}_{\mathbb{F}_{p^n}/\mathbb{F}_p} : E(\mathbb{F}_{p^n}) \to E(\mathbb{F}_p))$ (`n = 3, 5`) genuinely deliver exact orthogonal direct-sum splitting $E(\mathbb{F}_{p^n}) = E(\mathbb{F}_p) \oplus T_n(E)$, $O(1)$ Frobenius symmetry ($\approx \sqrt{6} \approx 2.45\times$ Pollard $\rho$ speedup on $T_3(E)$ `[pcc:unverified]`), exact Semaev–Frey–Lange compression $S_3(x, x^p, x^{p^2}) = e_2^2 - 4 e_1 e_3 - 2 a e_2 - 4 b e_1 + a^2 = 0$, and strictly sub-$\rho$ $O(p^{4/3})$ index calculus relative to $|E(\mathbb{F}_{p^3})|^{1/2} = O(p^{3/2})$ (`OLS = 0.3186` vs `0.4877`, up to `9.02x` faster `[pcc:unverified]`).

However, **none of this structure transfers to a cold coordinate-only prime-order $E(\mathbb{F}_p)$ ECDLP** (`[pcc:unverified]`). Across `28` cold prime-order curves (`12b..18b`, `28,000` cold targets), we verify and formally certify in Lean 4 a **triple structural obstruction**:

1. **$n = 1$ Triviality & Base-Change Annihilation (3A):** Over $\mathbb{F}_p$ (`n = 1`), $\operatorname{Tr}_1 = \operatorname{id}$, so $T_1(E) = \{\mathcal{O}\}$ (`0` non-trivial points). Lifting any cold target $(G, Q = [k]G) \in E(\mathbb{F}_p)$ into $E(\mathbb{F}_{p^3})$ and applying the trace-zero projection $\phi_{T_3}(P) = [3]P - \operatorname{Tr}_3(P)$ annihilates **`28,000 / 28,000` (`100.0%`)** targets identically to $\mathcal{O}$ (`[pcc:unverified]`).
2. **Exact $k = 3$ Embedding-Degree Equivalence & Coprime Orthogonality Wall (3B):** From the exact polynomial identity
   $$\#T_3(E) + N(2p + t + 2) = 3(p^2 + p + 1), \qquad \#T_3(E) = p^2 + (t - 1)p + (t^2 + t + 1),$$
   for every prime $N = \#E(\mathbb{F}_p) > 3$, we have $N \mid \#T_3(E) \iff N \mid (p^2 + p + 1) \iff \operatorname{ord}_N(p) = 3$ (MNT $k = 3$ pairing-friendly curves, verified positively on `p = 47, N = 61, #T_3 = 1708, gcd = 61` `[pcc:unverified]`). On `28 / 28` cold prime-order curves ($k \ne 3$), $\gcd(N, \#T_3(E)) = 1$, forcing $\operatorname{Hom}(T_3(E), E(\mathbb{F}_p)) = \{0\}$; masking targets as $Q' = Q + R$ ($R \in T_3(E)$) yields exact algebraic invariance $\phi_{T_3}(Q') = \phi_{T_3}(R)$ on `28,000 / 28,000` targets with pooled ROC AUC `0.5021` (`LSB`) / `0.4945` (`MSB`) and Miller–Madow bias-corrected $\widehat{\text{MI}}_{\text{bc}} = 0.000239$ bits (`[pcc:unverified]`).
3. **Universal Base-Change Gaudry–Diem Super-$\rho$ Penalty (3C):** Base-changing an $E(\mathbb{F}_p)$ target of size $N \sim p$ into $E(\mathbb{F}_{p^n})$ ($n \ge 2$) and running Gaudry–Diem $O(p^{2 - 2/n})$ costs strictly more than prime-field Pollard $\rho$ $O(N^{1/2})$ for **every** $n \ge 2$ (`2 - 2/n >= 1 > 1/2`), losing **`28 / 28`** cold curves (`544.6x` to `24,434.7x` worse across `12b..18b`, OLS slope `1.3342` vs `0.5226` `[pcc:unverified]`) and incurring **`+213.33` bits** ($n = 3$) and **`+281.60` bits** ($n = 5$) penalty at `256b` (`secp256k1` / `P-256`) (`[pcc:unverified]`).

## 2. Measured Results Across Panels 1–5

All numerical entries below are direct summaries of `benchmarks/20261225-prime-trace-zero-subvariety-galois/results.json` (`[pcc:unverified]`):

| Panel | Arm / Metric | Measured Result (`[pcc:unverified]`) | Preregistered Expectation | Status |
|---|---|---|---|---|
| **1 (Positive Control A)** | Cubic `E(F_{p^3})` Weil–Hasse `#T_3` & congruence | `16 / 16` (`100.0%`) curves (`p` in `5b..11b`, `#T_3` `9b..22b`, `#E(F_{p^3})` `13b..33b`) | `100.0%` exact | PASS |
| **1 (Positive Control A)** | Orthogonal split, $\pi^2+\pi+1=0$, $S_3$ compression | `1,600 / 1,600` (`100.0%`) points; `320 / 320` (`100.0%`) cubic $S_3$-line recoveries | `100.0%` exact | PASS |
| **1 (Positive Control A)** | Explicit MNT $k = 3$ curve (`p=47, N=61, t=-13`) | `#T_3 = 1,708 = 28 * 61`, `gcd(N, #T_3) = 61 == N` | `gcd == N` | PASS |
| **1 (Positive Control A)** | `T_3(E)` $\langle -1, \pi \rangle$ 6-fold Frobenius $\rho$ vs bare $T_3$ $\rho$ | `96 / 96` (`100.0%`) verified; pooled speedup **`2.3901x`** (geom `2.2119x`, theory $\sqrt{6}=2.4495\times$) `[pcc:unverified]` | `[1.90x, 2.90x]` | PASS |
| **1 (Positive Control A)** | `E(F_{p^3})` live $O(p^{4/3})$ IC + Wiedemann vs bare $\rho$ | `20 / 20` verified each; IC EC slope **`0.3186 [0.2745, 0.3626]`** vs bare $\rho$ **`0.4877 [0.4102, 0.5651]`** (up to `9.02x` faster) `[pcc:unverified]` | IC `< 0.445` vs $\rho \approx 0.50$ | PASS |
| **2 (Positive Control B)** | Quintic `T_5(E)` cardinality & 5-term annihilation | `8 / 8` curves, `400 / 400` (`100.0%`) points $\sum_{j=0}^4 \pi^j(P)=O$, `8 / 8` $E(\mathbb{F}_p)\cap T_5=\{O\}$ `[pcc:unverified]` | `100.0%` exact | PASS |
| **3A (Cold Obstruction)** | $n=1$ triviality & $\phi_{T_3}$ base-change annihilation | `28 / 28` $T_1(E)=\{O\}$; **`28,000 / 28,000` (`100.0%`)** cold targets annihilated to $\mathcal{O}$ `[pcc:unverified]` | `100.0%` annihilated | PASS |
| **3B (Cold Obstruction)** | Coprime orthogonality & masked $Q' = Q + R$ leakage | `28 / 28` $\gcd(N, \#T_3)=1$; `28,000 / 28,000` $\phi_{T_3}(Q')=\phi_{T_3}(R)$; AUC `0.5021` (`LSB`) / `0.4945` (`MSB`); $\widehat{\text{MI}}_{\text{bc}}=0.000239\text{ b}$ `[pcc:unverified]` | AUC $\in [0.485, 0.515]$, $|\text{MI}_{\text{bc}}|<0.005\text{ b}$ | PASS |
| **3C (Cold Obstruction)** | Base-change Gaudry–Diem $O(p^{2-2/n})$ penalty | Strictly super-$\rho$ on `28 / 28` curves; `256b` penalty **`+213.33` b** ($n=3$), **`+281.60` b** ($n=5$) `[pcc:unverified]` | Super-$\rho$ $\forall n \ge 2$ | PASS |
| **4 (5-Arm Live E2E)** | `cold_ec_pollard_rho_w16_neg` vs `t3_proj` & `basechange_ic` | Cold $\rho$: **`112 / 112`** verified, OLS **`0.5226 [0.4518, 0.5934]`**, $O(1)$ RAM; `t3_proj`: **`0 / 28`**; `basechange_ic`: **`28 / 28` losses** (`544.6x..24,434.7x` slower, OLS `1.3342`) `[pcc:unverified]` | Cold $\rho$ wins `28 / 28` | PASS |
| **5 (Core Lean 4)** | `TraceZeroSubvarietyGaloisWall.lean` (`v4.34.1`) | **`143` public constructive theorems**, `0 sorry`, axioms `[propext, Quot.sound]` only, `10.935 s` build | `>= 120` theorems, `< 15 s` | PASS |

### 2.1 Transparency Note on Panel 1 `E(F_{p^3})` Sub-$\rho$ Index Calculus
In Panel 1, our live Rust `solve_efp3_trace_zero_ic` exploits the exact orthogonal splitting $E(\mathbb{F}_{p^3}) = E(\mathbb{F}_p) \oplus T_3(E)$ together with a $\langle -1, \pi \rangle$-quotient factor base $\mathcal{F} \subset T_3(E)$ of size $B = \Theta(r^{1/3}) = \Theta(p^{2/3})$, $\mathcal{F} \pm \mathcal{F}$ matching ($O(p^{4/3})$ EC ops), and scalar Wiedemann / Berlekamp–Massey sparse linear algebra ($O(B^2) = O(p^{4/3})$ field ops) to recover and verify `20 / 20` full discrete logarithms in $E(\mathbb{F}_{p^3})$ with measured EC-ops OLS slope `0.3186 [0.2745, 0.3626]` (strictly below `0.445` and bare $E(\mathbb{F}_{p^3})$ Pollard $\rho$'s `0.4877 [0.4102, 0.5651]`, because finite-size $B$ starts at minimum `6` on `5b` curves while asymptotic scaling approaches $4/9 = 0.4444$ `[pcc:unverified]`). On generic $E / \mathbb{F}_{p^3}$ without $\mathbb{F}_p$-definition, Gaudry–Diem $S_4$ Weil-restriction double-large-prime index calculus shares the exact same $O(p^{4/3}) = O(|E(\mathbb{F}_{p^3})|^{4/9})$ asymptotic scaling; both are strictly super-$\rho$ ($O(p^{4/3}) \gg O(p^{1/2})$) for any cold prime-field $E(\mathbb{F}_p)$ target (`[pcc:unverified]`).

### 2.2 Selected Panel 1C & Panel 4 Measurements
- **Panel 1C (`E(F_{p^3})` Sub-$\rho$ IC vs Bare $\rho$, `[pcc:unverified]`):** At `5b` (`p = 19, |M| = 1,751, 10.77b`), IC takes `53.5` EC ops vs `67.5` bare $\rho$ (`1.26x`); at `7b` (`p = 103, |M| = 273,407, 18.06b`), IC takes `198.5` EC ops vs `982.5` bare $\rho$ (`4.95x`); at `9b` (`p = 409, |M| = 17,103,169, 24.03b`), IC takes `1,045.5` EC ops vs `9,433.5` bare $\rho$ (`9.02x`).
- **Panel 4 (Cold `E(F_p)` `W = 16` Negation-Map $\rho$ vs Base-Change $n = 3$ IC, `[pcc:unverified]`):** At `12b`, cold $\rho$ averages `~90` ops vs `~61,000` ops for $p^{4/3}$ (`544.6x..676.9x` worse); at `18b`, cold $\rho$ averages `~730` ops vs `~1.4e7` ops for $p^{4/3}$ (`19,646x..24,435x` worse).

## 3. Core Lean 4 Formalization (`143` Public Constructive Theorems)

`research/prime_field_trace_zero_subvariety_galois_20261225/lean/TraceZeroSubvarietyGaloisWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies in `10.935 s`, zero `sorry`, zero `native_decide`, and zero `Classical.choice` — every one of the `143` public theorems depends exclusively on `[propext, Quot.sound]` (`[pcc:unverified]`):

- **Sections 1–3 (`57` theorems):** Abstract `AbGroup` and `FrobGroup` algebra, $n = 1$ trivial kernel (`t1_kernel_trivial`), $n = 3$ and $n = 5$ trace-zero projections (`trace3_of_phi3_zero`, `trace5_of_phi5_zero`), exact cold-target annihilation (`phi3_annihilates_cold_fp`, `phi5_annihilates_cold_fp`), exact masked invariance (`phi3_masked_invariance`, `phi5_masked_invariance`), Frobenius quadratic annihilation (`t3_frobenius_quadratic_relation`), trivial intersections under $3$- and $5$-torsion-freeness, and 6-fold $\langle -1, \pi \rangle$ orbit involution.
- **Section 4 (`22` theorems):** Exact Weil–Hasse factorizations (`efp3_order_factorization`, `efp5_order_factorization`), exact polynomial congruences `t3_order_congruence_identity` (`#T_3(E) + N(2p + t + 2) = 3(p^2 + p + 1)`) and `t5_order_congruence_identity` (`#T_5(E) + N * Q_5 = 5 * Phi_5(p)`), exact divisibility equivalences (`n_dvd_t3_iff_n_dvd_three_phi3`, `k3_not_k1_of_not_dvd_three`, `k5_not_k1_of_not_dvd_five`), and positivity (`t3_order_pos_of_p_ge_two`).
- **Section 5 (`18` theorems):** Exact Semaev–Frey–Lange symmetric compression identity `s3_eq_symmetric_compression`, all 6 $S_3$ permutations, and uniqueness of `e3` from `(e1, e2)` (`s3_compression_e3_unique`).
- **Section 6 (`15` theorems):** Constructive Euclidean Bézout proof (`coprime_nat_bezout_diff`), vanishing homomorphism theorems (`hom_t3_to_efp_zero`, `hom_efp_to_t3_zero`), direct-sum projection independence, and CRT uniqueness (`crt_unique_mod_prod`).
- **Section 7 (`24` theorems):** Exact universal super-$\rho$ inequality `gaudry_diem_super_rho_on_efp` ($4n - 4 > n$ for all $n \ge 2$), monotonicity (`gaudry_diem_monotone_worse`), exact sub-$\rho$ theorem on $E(\mathbb{F}_{p^n})$ for $n \ge 3$ via $(n-2)^2 > 0$ (`gaudry_diem_sub_rho_on_efpn_n_ge_3`), exact $T_n(E)$ threshold at $n \ge 5$ via $(n-1)(n-4) > 0$ (`gaudry_diem_sub_rho_on_tn_n_ge_5`), and exact `256b` `secp256k1` bit penalties (`+213` bits at $n = 3$, `+281` bits at $n = 5$, and `+42` bits RAM-over-rho-time).

## 4. Verification & Reproducibility Ledger

- **Rust Zero-Dep Crate:** `cargo clippy --all-targets -- -D warnings` = `0` warnings; `timeout 15 cargo test --release` = `6/6` passed in `0.00 s`; `#![forbid(unsafe_code)]`; empty `[dependencies]` (`[pcc:unverified]`).
- **Clean-Tree Benchrec:** `benchmarks/records/20261226T1211Z-prime-trace-zero-subvariety-galois.json` (`commit_dirty: false`, `wall_s = 0.423 s` `[pcc:unverified]`).
- **Otto Certificate Ledger:** `research/prime_field_trace_zero_subvariety_galois_20261225/otto_lab/ledger.jsonl` verified via `otto verify` and `otto audit --reverify` (exit `0`) and `otto lint-prose REPORT.md` (exit `0`) (`[pcc:unverified]`).
