# Wave 81A Report: Elliptic-Curve AG Goppa Codes $C_L(B, m \cdot O)$, Exact Abel–Jacobi Relation Equivalence, Decoding-Radius Wall, & Prange/Stern ISD vs Cold Pollard Rho on Prime-Order $E(\mathbb{F}_p)$

- **Study ID:** `EXP-PEAG-001` (`PRIME-ELLIPTIC-AG-CODE-DECODING-RADIUS-ISD-VS-SEMAEV-20261225`, Wave 81A)
- **Verdict:** **`CLOSED_OBSTRUCTED`** (`falsifier_triggered: false`, `transfers_to_prime_field_fp: false`) `[pcc:unverified]`
- **Branch:** `research/prime-elliptic-ag-code-decoding-isd-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T0842Z-prime-elliptic-ag-code-decoding-isd.json` (`commit_dirty: false`, `wall_s = 0.479 s`) `[pcc:unverified]`
- **Formal Verification:** `lean/EllipticAgCodeDecodingIsd.lean` — `118` public constructive proved theorems (`121` total with internal lemmas), `0` sorry, standard axioms `[propext, Classical.choice, Quot.sound]` only, `lake build = 3.75 s` `[pcc:unverified]`
- **Visuals:** [REPORT.svg](REPORT.svg), [REPORT.pdf](REPORT.pdf)

---

## Executive Summary

We audited whether casting $w$-split ECDLP index-calculus relations $P_1 + \dots + P_w = Q$ on prime-order elliptic curves $E(\mathbb{F}_p)$ as minimum-weight codewords of elliptic Algebraic-Geometry (`AG`) Goppa evaluation codes $C_L(B \cup \{-Q\}, (w + 1) \cdot O)$ — and dually as weight-$(w + 1)$ zero-syndrome codewords of $C_L(B \cup \{-Q\}, (w + 1) \cdot O)^\perp$ — unlocks polynomial-time Berlekamp–Welch / Skorobogatov–Vlăduţ decoding or Prange/Stern Information-Set Decoding (`ISD`) speedups below $O(\sqrt{p})$ Pollard rho `[pcc:unverified]`.

Across three empirical panels and `118` kernel-checked Lean 4 theorems, the answer is a decisive **NO (`CLOSED_OBSTRUCTED`)** `[pcc:unverified]`:

1. **Panel 1 (Positive Control A — Exact Elliptic AG Code Construction & Polynomial-Time Berlekamp–Welch Decoding):** Across `8` prime-order curves (`12..18b`), our zero-dependency Rust engine verifies `32 / 32` (`100.0%`) exact orthogonality $H G^T = 0 \pmod p$, `32 / 32` (`100.0%`) exhaustive near-MDS minimum distance $d \in \{n - k, n - k + 1\}$ (`8` hitting exact $d = n - k$ with explicit zero-sum $k$-subsets; `24` hitting exact MDS $d = n - k + 1$ with every $k \times k$ minor full rank), and `1,000 / 1,000` (`100.0%`) exact error-locator Berlekamp–Welch / Skorobogatov–Vlăduţ recovery for random Hamming errors $1 \le t \le \lfloor (n - k - 1)/2 \rfloor$ in `31 ms` total with polynomial OLS `ops30` scaling exponent `2.7494 [2.6152, 2.8836]` ($R^2 = 0.9997$) across $n \in \{16, 24, 32, 48\}$ `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — Exact Abel–Jacobi Equivalence for $w \in \{2, 3\}$):** Across `28` prime-order curves (`12..18b`, factor base $n = 24$), we verify `100.0%` exact bijective equivalence for **both** $w = 2$ (`5,600 / 5,600` checked pairs: `2,800` relations + `2,800` non-relations -> exact weight $n - 2 = 22$ codewords in $C_L(B \cup \{-Q\}, 3 \cdot O)$ and weight-$3$ zero-syndrome vectors $G_3 e^T = 0$ in $C^\perp$) and $w = 3$ (`5,600 / 5,600` checked triples: `2,800` relations + `2,800` non-relations -> exact weight $n - 3 = 21$ codewords in $C_L(B \cup \{-Q\}, 4 \cdot O)$ and weight-$4$ zero-syndrome vectors $G_4 e^T = 0$ in $C^\perp$) `[pcc:unverified]`.
3. **Panel 3 (Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit — Decoding-Radius Wall & Live Prange/Stern ISD vs Cold Pollard Rho, `28` curves `12..18b`):**
   - **Decoding-Radius Wall:** On `252 / 252` (`100.0%`) `(curve, w, n)` instances ($w \in \{2, 3, 4\}$, $n \in \{16, 32, 64\}$), required dual codeword weight $w + 1$ exceeds both unique-decoding radius $t_{\text{uniq}}$ ($\max t_{\text{uniq}}/(w + 1) = 0.4000$) and Johnson list-decoding radius $t_J$ ($\max t_J/(w + 1) = 0.5434$), and punctured target weight $w$ strictly exceeds both $t_{\text{uniq}}^{(B)}$ and $t_J^{(B)}$ ($\max t_J^{(B)}/w = 0.7889$) `[pcc:unverified]`. Running the live Berlekamp–Welch bounded-distance decoder returns `0 / 84` nonzero codewords at $r = 0$ and `0 / 84` target relations at $r = e_{-Q}$, contrasting starkly with `560 / 560` (`100.0%`) exact recovery on matched noisy codewords (`ag_bw_bounded_decoder_control`, mean `5,173.6` `ops30`) `[pcc:unverified]`.
   - **Live Verified End-to-End ECDLP Solves (`140 / 140` = `100.0%` verified `[k_rec]G == Q`):** Cold $W = 16$ Montgomery-batched negation Pollard rho (`pollard_rho_neg_w16`, OLS `ops30` slope `0.5528 [0.2882, 0.8175]`, `3,118` `ops30` and `0.20 ms` at `18b`, A/A `1.15x`) beats **every** AG-code / index-calculus solver on **`28 / 28` (`100.0%`)** curves `[pcc:unverified]`. At `18b`, `ag_prange_isd_ic` (`slope = 0.9010 [0.8371, 0.9648]`, `R^2 = 0.9700`) costs `8.32M` `ops30` (`2,666.7x` rho), `ag_stern_isd_ic` (`slope = 0.8531 [0.7901, 0.9161]`, `R^2 = 0.9675`) costs `2.53M` `ops30` (`811.0x` rho), and `direct_s3_m2_ic` (`slope = 0.8612 [0.8146, 0.9078]`, `R^2 = 0.9823`) costs `1.15M` `ops30` (`369.8x` rho) — all sitting strictly above the exact $\Omega(p^{2/3})$ AM-GM floor (`slope = 0.6585`, `R^2 = 0.9997`) `[pcc:unverified]`.

---

## Panel 1: Exact Elliptic AG Code Construction & Polynomial-Time Berlekamp–Welch Decoding

Across `8` prime-order curves (`2` per rung at `12, 14, 16, 18b`), explicit `[n, k]` evaluation codes $C_L(B, k \cdot O)$ built from the canonical Riemann–Roch basis $\{1, x, y, x^2, xy, \dots\}$ verify exact algebra and polynomial-time decoding inside $t_{\text{uniq}} = \lfloor (n - k - 1)/2 \rfloor$ `[pcc:unverified]`:

| Verification Check | Scope | Verified / Checked | Rate | Detail `[pcc:unverified]` |
|---|---|---:|---:|---|
| Parity orthogonality `H * G^T == 0 mod p` | `8` curves $\times$ `[16,4],[20,6],[24,8],[32,10]` | `32 / 32` | `100.0%` | Exact full rank `k`, dual dim `n - k` |
| Exhaustive near-MDS distance $d \in \{n-k, n-k+1\}$ | `8` curves $\times$ `[10,3],[12,3],[12,4],[14,3]` | `32 / 32` | `100.0%` | `8` exact $d = n-k$ (zero-sum); `24` MDS $d = n-k+1$ |
| Berlekamp–Welch / SV decoding ($1 \le t \le t_{\text{uniq}}$) | `8` curves $\times$ `[18,6],[21,6],[26,8],[31,10]` | `1,000 / 1,000` | `100.0%` | Mean `9,749.7` `ops30`, `31 ms` total |

### Polynomial-Time $O(n^3)$ Scaling of Berlekamp–Welch Elliptic-AG Decoding (`16b` curve, $k = n/4$)

| Block Length $n$ | Dim $k$ | Max Errors $t_{\max}$ | Verified / Trials | Mean `ops30` / Decode `[pcc:unverified]` |
|---:|---:|---:|---:|---:|
| `16` | `4` | `5` | `16 / 16` | `2,898.1` |
| `24` | `6` | `8` | `16 / 16` | `8,553.1` |
| `32` | `8` | `11` | `16 / 16` | `18,782.5` |
| `48` | `12` | `17` | `16 / 16` | `59,484.8` |

OLS log-log slope of `ops30` vs $n$ is `2.7494` (`95% CI [2.6152, 2.8836]`, `R^2 = 0.999743`), confirming authentic $O(n^3)$ polynomial-time algebraic decoding whenever a noisy codeword $r = c + e$ with $\operatorname{wt}(e) \le t_{\text{uniq}}$ is supplied `[pcc:unverified]`.

---

## Panel 2: Exact Abel–Jacobi Equivalence for $w = 2$ and $w = 3$ (`28` Curves, `12..18b`)

Across `28` prime-order curves (`4` per rung at `12..18b`, factor base $|B| = n = 24$, extended code length $n_{\text{ext}} = |B \cup \{-Q\}| = 25$), every single $w$-split relation and non-relation matches **both** the primal minimum-weight codeword condition in $C_L(B \cup \{-Q\}, (w + 1) \cdot O)$ and the dual zero-syndrome condition $G_{w+1} e^T = 0 \pmod p$ in $C_L(B \cup \{-Q\}, (w + 1) \cdot O)^\perp$ `[pcc:unverified]`:

| Arity $w$ | Code $C_L(B \cup \{-Q\}, (w+1)O)$ | Positive / Negative Tests | Primal Min-Weight (`n - w`) Match | Dual Weight-`(w+1)` Zero-Syndrome Match | Exact Bijection Rate `[pcc:unverified]` |
|---:|---|---:|---:|---:|---:|
| `w = 2` | `[25, 3, 22]` (weight `n - 2 = 22`) | `2,800` pos / `2,800` neg | `5,600 / 5,600` | `5,600 / 5,600` | `100.0%` |
| `w = 3` | `[25, 4, 21]` (weight `n - 3 = 21`) | `2,800` pos / `2,800` neg | `5,600 / 5,600` | `5,600 / 5,600` | `100.0%` |

---

## Panel 3: Decoding-Radius Wall & Live Prange/Stern ISD vs Cold Pollard Rho (`28` Curves, `12..18b`)

### 3A. Quantitative Decoding-Radius Wall Audit

Across all `252` `(curve, w, n)` instances (`28` curves, $w \in \{2, 3, 4\}$, $n \in \{16, 32, 64\}$) `[pcc:unverified]`:
- **Unpunctured dual codeword ($d^\perp = w + 1$):** `252 / 252` (`100.0%`) satisfy $w + 1 > t_{\text{uniq}} = \lfloor w/2 \rfloor$ ($\max t_{\text{uniq}}/(w + 1) = 0.4000$) AND `252 / 252` (`100.0%`) satisfy $w + 1 > t_J = n_{\text{ext}} - \sqrt{n_{\text{ext}}(n_{\text{ext}} - d^\perp)}$ ($\max t_J/(w + 1) = 0.5434$) `[pcc:unverified]`.
- **Punctured target syndrome ($s = -G_{w+1} e_{-Q}$ on $B$, required error weight $w$):** `252 / 252` (`100.0%`) satisfy $w > t_{\text{uniq}}^{(B)}$ AND `252 / 252` (`100.0%`) satisfy $w > t_J^{(B)}$ ($\max t_J^{(B)}/w = 0.7889$, matching our Lean theorem $w^2 < n(w - 1)$) `[pcc:unverified]`.
- **Live bounded-distance blindness:** Running Berlekamp–Welch at $r = 0$ returns **`0 / 84`** nonzero codewords (always returning the trivial zero codeword at distance `0`), and target-unit decoding at $r = e_{-Q}$ returns **`0 / 84`** relations (decoding back to `0` at distance `1 <= t_uniq`, never to the relation at distance $w > t_{\text{uniq}}$), whereas matched per-curve noisy-codeword decoding (`ag_bw_bounded_decoder_control`) succeeds on **`560 / 560` (`100.0%`)** `[pcc:unverified]`.

### 3B. Live Verified End-to-End ECDLP Benchmarks (`140 / 140` Verified `[k_rec]G == Q`) `[pcc:unverified]`

Every solver arm uses exact `[k_rec]G == Q` verification and charges every $\mathbb{F}_p$ and $\mathbb{F}_N$ sparse Wiedemann field op into canonical `ops30 = muls + sqrs + 30 * invs` `[pcc:unverified]`:

| Rung | Mean $|B|$ | Cold Rho `W=16` (`ops30`, A/A) | `direct_s3_m2_ic` (`ops30`, vs Rho) | `ag_stern_isd_ic` (`ops30`, vs Rho) | `ag_prange_isd_ic` (`ops30`, vs Rho) | Prange Trials `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `15.5` | `277` (`1.53x`) | `26,222` (`94.7x`) | `70,477` (`254.4x`) | `204,786` (`739.3x`) | `2,950` |
| `13b` | `19.0` | `630` (`0.49x`) | `57,289` (`90.9x`) | `105,506` (`167.5x`) | `246,374` (`391.1x`) | `3,550` |
| `14b` | `24.0` | `400` (`1.38x`) | `77,753` (`194.4x`) | `171,943` (`429.9x`) | `516,023` (`1,290.1x`) | `7,447` |
| `15b` | `30.0` | `1,106` (`1.00x`) | `190,355` (`172.2x`) | `397,027` (`359.1x`) | `1,276,333` (`1,154.3x`) | `18,467` |
| `16b` | `38.0` | `1,015` (`1.52x`) | `318,865` (`314.2x`) | `778,295` (`766.8x`) | `2,365,912` (`2,330.9x`) | `34,235` |
| `17b` | `47.0` | `1,915` (`0.91x`) | `544,191` (`284.2x`) | `1,199,862` (`626.6x`) | `4,173,618` (`2,179.7x`) | `60,431` |
| `18b` | `62.5` | `3,118` (`1.15x`) | `1,153,097` (`369.8x`) | `2,528,833` (`811.0x`) | `8,315,588` (`2,666.7x`) | `120,453` |

### OLS Log-Log `ops30` Scaling Slopes (`28` Cold Prime-Order Curves, `12..18b`)

| Solver Arm | Verified | Wins vs Rho | OLS Slope $\alpha$ | 95% CI | $R^2$ | `18b` Wall Time `[pcc:unverified]` |
|---|---:|---:|---:|---|---:|---:|
| `pollard_rho_neg_w16` | `28 / 28` | baseline | `0.5528` | `[0.2882, 0.8175]` | `0.4150` | `0.20 ms` (`4.4 KB` RAM) |
| `pollard_rho_neg_w16_aa` | `28 / 28` | A/A control | `0.6527` | `[0.4546, 0.8507]` | `0.6385` | — |
| `amgm_two_thirds_floor` (`|B|^2 + N/|B|`) | analytic | — | `0.6585` | `[0.6542, 0.6628]` | `0.9997` | — |
| `direct_s3_m2_ic` | `28 / 28` | `0 / 28` | `0.8612` | `[0.8146, 0.9078]` | `0.9823` | `3.34 ms` |
| `ag_stern_isd_ic` | `28 / 28` | `0 / 28` | `0.8531` | `[0.7901, 0.9161]` | `0.9675` | `11.08 ms` |
| `ag_prange_isd_ic` | `28 / 28` | `0 / 28` | `0.9010` | `[0.8371, 0.9648]` | `0.9700` | `28.46 ms` |
| `ag_bw_bounded_decoder_control` | `560 / 560` | noisy control | `2.7494` (in $n$) | `[2.6152, 2.8836]` | `0.9997` | `0.03 ms` / decode |

Cold $W = 16$ Pollard rho defeats `ag_prange_isd_ic`, `ag_stern_isd_ic`, and `direct_s3_m2_ic` on **`28 / 28` (`100.0%`)** curves, with the `ops30` gap widening monotonically from `739x` (`12b`) to `2,666.7x` (`18b`) for Prange ISD and from `254x` (`12b`) to `811.0x` (`18b`) for Stern ISD `[pcc:unverified]`.

---

## Formal Lean 4 Certification (`lean/EllipticAgCodeDecodingIsd.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) compiles cleanly in `3.75 s` with **`118` public constructive proved theorems** (`121` total), **`0` sorry**, and standard axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`:
- **Singleton & Elliptic AG Near-MDS Bounds:** `singleton_bound_from_vanishing`, `singleton_bound_counting` (`k + d <= n + 1`), `basis_count_eq_rrDim` ($\dim L(k \cdot O) = k$), `canonicalPoleOrder_ne_one` (Weierstrass gap at $1$), `ag_codeword_weight_ge` ($d \ge n - k$), `elliptic_ag_near_mds` ($d = n - k \lor d = n - k + 1$), and `elliptic_ag_near_mds_dual` ($d^\perp \in \{w + 1, w + 2\}$) `[pcc:unverified]`.
- **Exact Abel–Jacobi Equivalence:** `AbGrp.abel_jacobi_w2_iff`, `AbGrp.abel_jacobi_w3_iff`, `AbGrp.abel_jacobi_general_w_iff`, `primal_relation_hits_near_mds_floor` (exact weight `n - w`), and dual orthogonality preservation `[pcc:unverified]`.
- **Unique-Decoding Radius, Berlekamp–Welch Soundness, & `r = 0` Triviality:** `unique_decoding_uniqueness` (ball disjointness from `hammingDist_triangle`), `bw_discrepancy_zero_forcing`, `r_zero_unique_bounded_decode_is_zero` (zero is the ONLY codeword within `t_uniq` of `r = 0`), `dual_relation_weight_gt_tUniq_lo/hi`, `punctured_target_weight_gt_tUniq_lo/hi`, and `target_unit_vec_decodes_to_zero` `[pcc:unverified]`.
- **Johnson List-Decoding Wall & Prange/Stern ISD $\Omega(p^{2/3}) \gg \sqrt{p}$ Lower Bounds:** `johnson_radius_strictly_lt_d`, `punctured_target_exceeds_johnson` ($w^2 < n(w - 1) \implies t_J^{(B)} < w$, certified explicitly for $w = 2, 3, 4$), `prange_isd_total_cost_cube_floor` ($4 C^3 \ge 27 p^2$, exact AM-GM $|B|^2 + p/|B| \ge 3(p/2)^{2/3}$), `stern_isd_work_lb` ($W_{\text{stern}} |B| \ge 4 p$), `prange_isd_strictly_above_pollard_rho`, `stern_isd_strictly_above_pollard_rho`, and `master_ag_code_decoding_isd_obstruction` `[pcc:unverified]`.

---

## Provenance & Reproducibility

- **Preregistration Commit (Commit 1):** `f09fe9d70c` (`expspec validate EXP-PEAG-001.yaml` OK)
- **Implementation + Lean 4 Commit (Commit 2):** `ee0fbc61d3` (`cargo clippy --all-targets -- -D warnings` 0 warnings, `cargo test --release` 5/5 in `0.01 s`, `lake build` in `3.75 s`)
- **Clean-Tree Benchrec:** `benchmarks/records/20261226T0842Z-prime-elliptic-ag-code-decoding-isd.json` (`commit_dirty: false`, `wall_s: 0.479`) `[pcc:unverified]`
- **Otto Audit:** `otto_lab/ledger.jsonl` (`otto audit --reverify` exit `0`, `status: accept`, `score: 1000`; `otto lint-prose REPORT.md` exit `0`) `[pcc:unverified]`
