# Wave 94C Report: Prime-Field Weil/Tate Self-Pairing Degeneracy, Verheul Distortion-Map Non-Existence, and Ordinary `k = 2` Impossibility Wall

**Study ID:** `PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225`
**Experiment Spec:** `EXP-PWPD-001` (`EXP-PWPD-001.yaml`, validated with `0` errors)
**Verdict:** `CLOSED_OBSTRUCTED_VERHEUL_DISTORTION_AND_EXPONENTIAL_K_WALL` `[pcc:unverified]`
**Clean-Tree Benchrec:** `benchmarks/records/20261226T1302Z-prime-verheul-distortion-weil-degen.json` (`commit_dirty: false`, `wall_s: 2.607 s`, `exit: 0`) `[pcc:unverified]`
**Visual Summary:** [REPORT.svg](REPORT.svg) | [REPORT.pdf](REPORT.pdf)

---

## 1. Executive Summary

This study verifies empirically and constructively in zero-dependency core Lean 4 (`v4.34.1`) why pairing-based discrete-logarithm transfer succeeds on supersingular `k = 2` curves via distortion maps yet faces a double algebraic wall on cold ordinary prime-order curves `E(F_p)` `[pcc:unverified]`:

1. **Panel 1 (Supersingular `k = 2` Positive Control A — Live Type-1 Distortion MOV Collapse):** Across `16` supersingular curves `y^2 = x^3 + x` over `F_p` (`p = 4N - 1 ≡ 3 mod 4`, `12b..20b`, `1,600` points), exact shifted Miller Weil and reduced Tate pairings confirm `1,600/1,600` (`100.0%`) alternation (`e_N(P, P) = e_N(G, [k]G) = 1`), `1,600/1,600` Frobenius anti-commutation `pi(psi(P)) = -psi(P)`, `16/16` order-`N` non-degenerate `e_N(G, psi(G)) != 1` and `t_N(G, psi(G)) != 1`, and `1,600/1,600` exact bilinearity `[pcc:unverified]`. Live `T_2(F_p)` `Z[i]` index calculus via Cayley parameterization and 2D Lagrange–Gauss reduction solves `64/64` (`100.0%`) verified ECDLP instances at strictly sub-$\rho$ OLS scaling **`0.3095 [0.2647, 0.3548]`** (trials) and **`0.2904 [0.2493, 0.3308]`** (total work) `<< 0.50`, beating matched `W = 16` Pollard $\rho$ by **`1.74x`** at `20b` `[pcc:unverified]`.
2. **Panel 2 (Ordinary `k = 3` Type-3 Control B + Live Verheul Collapse):** Across `12` genuine ordinary `k = 3` curves (`6` prime-order MNT `p = 12l^2 - 1` + `6` `j = 0` ordinary `k = 3` curves with nontrivial GLV `phi(x, y) = (beta*x, y)`), exact `F_{p^3}` Miller Weil pairings confirm `12/12` (`100.0%`) Type-3 non-degenerate order-`N` pairings `e_N(G_1, G_2) != 1` and `1,200/1,200` exact bilinearity, while simultaneously confirming `1,200/1,200` (`100.0%`) Verheul commutation `pi(phi(G_1)) = phi(G_1)` and self-pairing collapse `e_N(G_1, phi(G_1)) = 1` — including **`600/600` on `j = 0` curves carrying nontrivial GLV endomorphisms** `[pcc:unverified]`.
3. **Panel 3 (Cold Ordinary Double Wall — `28` Curves `12b..18b`, `28,000` Cold Points):**
   - **3A (Ordinary `k = 2` Impossibility & Exponential `k = ord_N(p)`):** `28/28` have `t != 0`, **`0/28` have `k = 2`**, **`0/28` have `k = 3`**, and exact `k = ord_N(p)` grows at OLS slope **`1.2487 [0.7826, 1.8020]`** with median `k / N = 0.2917` `[pcc:unverified]`.
   - **3B (Verheul Collapse & Miller Intermediate Leakage):** Across `28,000` cold points (`10` `j = 0`, `10` `j = 1728`, `8` generic), `28,000/28,000` satisfy Frobenius commutation `pi(phi(P)) = phi(pi(P))`, `28,000/28,000` satisfy `e_N(G, [k]G) = 1` and `e_N(G, phi(G)) = 1`, and unreduced Miller intermediate ratios exhibit zero scalar leakage (**`AUC_lsb = 0.5025`**, **`AUC_hi = 0.5020`**, **`MI_bc = 0.000000` bits**) `[pcc:unverified]`.
   - **3C (Exact Non-Existence of `F_{p^2}` Distortion Maps):** Across `116` checked `F_{p^2}` Weierstrass automorphisms on `28` cold ordinary curves, **`0/28` admit a distortion map** (contrasting `16/16` supersingular `k = 2` curves), and **`28/28` satisfy `v_N(#E(F_{p^2})) = 1`** (`E(F_{p^2})[N] = E(F_p)[N]`) `[pcc:unverified]`. Notably, the exact same algebraic formula `psi(x, y) = (-x, sqrt(-1)*y)` acts as a `100%` distortion map on supersingular `p ≡ 3 (mod 4)` (`sqrt(-1) ∉ F_p`) and collapses `100%` to `e_N = 1` on ordinary `j = 1728` `p ≡ 1 (mod 4)` (`sqrt(-1) ∈ F_p`) `[pcc:unverified]`.
4. **Panel 4 (End-to-End Live Benchmarks & `secp256k1`):** Cold `W = 16` negation Pollard $\rho$ solves **`112/112`** (`100.0%`) targets across all `28` cold curves in `O(1)` RAM at OLS slope **`0.4985 [0.4090, 0.5902]`** (`mean S = 1.5306`), whereas `cold_ec_weil_self_pairing_probe` solves **`0/28`** and `cold_ec_distortion_search_probe` solves **`0/28`** `[pcc:unverified]`. Live 256-bit `secp256k1` checks verify `t != 0`, `p ≡ 1 (mod 3)`, `p^k != 1 (mod N)` for all `1 <= k <= 1000`, and exact `[lambda]G = (beta*Gx, Gy) ∈ G_1` `[pcc:unverified]`.
5. **Panel 5 (Zero-Dep Core Lean 4 Formalization):** [VerheulDistortionWeilDegenEcWall.lean](lean/VerheulDistortionWeilDegenEcWall.lean) compiles in `2.64 s` under `leanprover/lean4:v4.34.1` with **`208` public constructive theorems**, **`0` `sorry`**, zero external dependencies, and standard axioms **`[propext, Quot.sound]`** only `[pcc:unverified]`.

---

## 2. Panel 1: Supersingular `k = 2` Distortion-Map Weil/Tate & Sub-Rho MOV Control A

On `E: y^2 = x^3 + x` over `F_p` with `p = 4N - 1 ≡ 3 (mod 4)`, `i^p = -i` in `F_{p^2} = F_p[i]/(i^2 + 1)`. For `P = (x, y) ∈ E(F_p)[N]`, the map `psi(x, y) = (-x, i*y)` satisfies `pi(psi(P)) = (-x, -i*y) = -psi(P) != psi(pi(P))`, escaping the `pi = 1` eigenspace `G_1` into the orthogonal `pi = -1` eigenspace `G_2`.

| Metric (Panel 1, `16` curves `12b..20b`) | Verified / Observed `[pcc:unverified]` | Target / Theoretical |
|---|---:|---:|
| Weil alternation `e_N(P, P) = e_N(G, [k]G) = 1` | `1,600 / 1,600` (`100.0%`) `[pcc:unverified]` | `100.0%` |
| Frobenius anti-commutation `pi(psi(P)) = -psi(P)` | `1,600 / 1,600` (`100.0%`) `[pcc:unverified]` | `100.0%` |
| Non-degenerate order-`N` `e_N(G, psi(G))` & `t_N(G, psi(G))` | `16 / 16` & `16 / 16` `[pcc:unverified]` | `16 / 16` |
| Bilinearity `e_N(G, psi([k]G)) = e_N(G, psi(G))^k` | `1,600 / 1,600` (`100.0%`) `[pcc:unverified]` | `100.0%` |
| Live `T_2(F_p)` `Z[i]` IC verified solves | `64 / 64` (`100.0%`) `[pcc:unverified]` | `64 / 64` |
| `T_2(F_p)` IC trials OLS slope (95% bootstrap CI) | `0.3095 [0.2647, 0.3548]` (`R^2 = 0.780`) `[pcc:unverified]` | `< 0.35 << 0.50` |
| `T_2(F_p)` IC total work OLS slope (95% CI) | `0.2904 [0.2493, 0.3308]` (`R^2 = 0.816`) `[pcc:unverified]` | `< 0.35 << 0.50` |
| Matched `W = 16` Pollard $\rho$ verified solves & OLS | `64 / 64`, `0.4206 [0.3277, 0.5106]` `[pcc:unverified]` | `~0.50` |
| `20b` speedup (`rho_steps / ic_trials`) | `1.7425x` (`1,123.5` vs `644.8`) `[pcc:unverified]` | `> 1.0x` |

---

## 3. Panel 2: Ordinary `k = 3` Type-3 Pairing Control B & Verheul Collapse

For ordinary curves with prime subgroup order `N > 2*sqrt(p)`, embedding degree `k = 2` is algebraically impossible (`N | (p + 1)` and `N | (p + 1 - t)` forces `N | t`, hence `t = 0`). Ordinary pairing-friendly curves first appear at `k = 3` (`N | (p^2 + p + 1)`). We evaluate `6` prime-order MNT `k = 3` curves (`p = 12l^2 - 1`) and `6` `j = 0` ordinary `k = 3` curves carrying the nontrivial GLV endomorphism `phi(x, y) = (beta*x, y)` over `F_{p^3}`.

| Family | Curves | `Type-3` `e_N(G_1, G_2)` order `N` `[pcc:unverified]` | `Type-3` bilinearity `[pcc:unverified]` | Verheul `pi(phi(G_1)) = phi(G_1)` `[pcc:unverified]` | Verheul `e_N(G_1, phi(G_1)) = 1` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| Prime-order MNT `k = 3` (`p = 47..971`) | `6` | `6 / 6` (`100.0%`) | `600 / 600` | `600 / 600` | `600 / 600` (`100.0%`) |
| Ordinary `j = 0` GLV `k = 3` (`p = 6067..55987`) | `6` | `6 / 6` (`100.0%`) | `600 / 600` | `600 / 600` | `600 / 600` (`100.0%`) |
| **Combined Panel 2** | **`12`** | **`12 / 12` (`100.0%`)** | **`1,200 / 1,200`** | **`1,200 / 1,200`** | **`1,200 / 1,200` (`100.0%`)** |

Even when an ordinary curve simultaneously possesses small embedding degree `k = 3` AND a nontrivial algebraic endomorphism `phi ∉ Z`, `End(E)` commutes with Frobenius `pi`, trapping `phi(G_1)` inside `G_1 = <G_1>` and collapsing `e_N(G_1, phi(G_1)) = 1` identically `[pcc:unverified]`.

---

## 4. Panel 3: Cold Prime-Order Ordinary `E(F_p)` Double Pairing Obstruction

Across `28` cold ordinary curves (`10` `j = 0`, `10` `j = 1728` minimal `h = 2`, `8` generic; `12b..18b`) and `28,000` cold targets (`1,000` points per curve):

| Sub-Panel & Metric | Observed Result `[pcc:unverified]` | Interpretation |
|---|---:|---|
| **3A:** Ordinary trace `t != 0` | `28 / 28` (`100.0%`) `[pcc:unverified]` | All cold curves strictly ordinary |
| **3A:** Curves with `k = 2` (`gcd(N, p+1) > 1`) | `0 / 28` (`0.0%`) `[pcc:unverified]` | Matches Lean Hasse impossibility (`p >= 17`) |
| **3A:** Curves with `k = 3` (`gcd(N, p^2+p+1) > 1`) | `0 / 28` (`0.0%`) `[pcc:unverified]` | No cold `k = 3` curve |
| **3A:** `log2(k)` vs `log2(N)` OLS slope | `1.2487 [0.7826, 1.8020]` `[pcc:unverified]` | Exponential embedding degree `k = Theta(N)` |
| **3A:** Median `k / N` (min `k / N`) | `0.2917` (`0.000714`) `[pcc:unverified]` | Generic large multiplicative order |
| **3B:** Frobenius commutation `pi(phi(P)) = phi(pi(P))` | `28,000 / 28,000` (`100.0%`) `[pcc:unverified]` | Exact Verheul commutation across all 3 families |
| **3B:** Eigenvalue `phi(P) = [lambda]P` | `28,000 / 28,000` (`100.0%`) `[pcc:unverified]` | `phi` preserves cyclic subgroup `G_1` |
| **3B:** Weil self-pairing `e_N(G, [k]G) = 1` | `28,000 / 28,000` (`100.0%`) `[pcc:unverified]` | Complete alternation degeneracy |
| **3B:** Endomorphism pairing `e_N(G, phi(G)) = 1` | `28,000 / 28,000` (`100.0%`) `[pcc:unverified]` | Zero self-pairing escape even on GLV curves |
| **3B:** Unreduced Miller `AUC` (`LSB(k)`, `k > N/2`) | `0.502508`, `0.501966` `[pcc:unverified]` | Indistinguishable from `0.50` chance |
| **3B:** Unreduced Miller `MI_bc` (`16 x 16` bins) | `0.000000` bits `[pcc:unverified]` | Zero scalar mutual information |
| **3C:** `F_{p^2}` automorphisms checked / distortions found | `116` checked, **`0 / 28`** curves `[pcc:unverified]` | Contrasts `16 / 16` supersingular `k = 2` |
| **3C:** `v_N(#E(F_{p^2})) = 1` (`E(F_{p^2})[N] = E(F_p)[N]`) | `28 / 28` (`100.0%`) `[pcc:unverified]` | No second independent `N`-torsion point in `E(F_{p^2})` |

---

## 5. Panel 4: End-to-End Live Benchmarks & `secp256k1` Verification

| Solver / Probe Arm | Verified / Solved `[pcc:unverified]` | Scaling / Metric `[pcc:unverified]` | Memory |
|---|---:|---:|---|
| `supersingular_k2_distortion_weil_subrho` | `64 / 64` (`16/16` curves) | OLS `0.3095` (trials) / `0.2904` (total), `1.74x` at `20b` | `O(|FB|^2)` |
| `ordinary_k3_type3_weil_pairing_verify` | `12 / 12` Type-3 & `12 / 12` Verheul | `1,200/1,200` `e_N(G_1,G_2)!=1` vs `1,200/1,200` `e_N(G_1,phi(G_1))=1` | `O(1)` |
| `cold_ec_pollard_rho_w16_neg` | `112 / 112` (`28` curves $\times$ `4`) | OLS `0.4985 [0.4090, 0.5902]`, `mean S = 1.5306` | `O(1)` |
| `cold_ec_weil_self_pairing_probe` | `0 / 28` (`0.0%`) | `100.0%` degenerate `e_N = 1` | `O(1)` |
| `cold_ec_distortion_search_probe` | `0 / 28` (`0.0%`) | `0 / 28` `F_{p^2}` distortion maps (`28 / 28` rank-1) | `O(1)` |

**Live 256-bit `secp256k1` verification (`8/8` checks true `[pcc:unverified]`):** `G` lies on `y^2 = x^3 + 7`, trace `t = p + 1 - N != 0` (ordinary), `p ≡ 1 (mod 3)`, `p^k != 1 (mod N)` for all `1 <= k <= 1000`, `beta^2 + beta + 1 ≡ 0 (mod p)`, `lambda^2 + lambda + 1 ≡ 0 (mod N)`, and exact `[lambda]G = (beta*Gx, Gy)` confirms `phi` preserves `G_1 = E(F_p)[N]` so `e_N(G, phi(G)) = 1` identically `[pcc:unverified]`.

---

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

[VerheulDistortionWeilDegenEcWall.lean](lean/VerheulDistortionWeilDegenEcWall.lean) compiles in `2.64 s` under `leanprover/lean4:v4.34.1` with **`208` public constructive theorems**, `0` `sorry`, `0` custom axioms (`[propext, Quot.sound]` only), and `0` `native_decide` `[pcc:unverified]`:
- **Bilinear Alternation:** `pairing_self_smul_right` (`e(P, [k]P) = 1`), `pairing_endo_eigen_collapse`, `pairing_nondeg_escapes_cyclic`, `pairing_skew_product_one`.
- **Verheul Eigenspace Commutation:** `verheul_preserves_frob_fixed`, `verheul_endo_is_scalar_on_G1`, `verheul_self_pairing_collapse` (`e(G, phi(G)) = 1`), `verheul_distortion_requires_noncommutation`, plus coordinate models `ss_distortion_anticommutes_frob` vs `ord_j1728_endo_commutes_frob` and `ord_j0_glv_commutes_frob`.
- **Ordinary `k = 2` Impossibility & `F_{p^2}` Rank-1 Wall:** `ordinary_prime_order_no_k2_ge_17` (all `p >= 17`), `ordinary_fp2_torsion_rank_one_ge_37` (all `p >= 37`), `ordinary_k3_trace_criterion`, `mnt_k3_pos_divides`, `mnt_k3_neg_divides`.
- **Generic Wall & `secp256k1` Certification:** `generic_sqrt_wall_strict`, `aut_ceiling_does_not_beat_sqrt`, `secp256k1_no_small_embedding_k1_to_k6`, `secp256k1_glv_beta_poly`, `secp256k1_glv_lambda_poly`, `secp256k1_glv6_sqrt_wall_2_126`, and master theorem `verheul_distortion_weil_degen_ec_master_wall`.

---

## 7. Reproducibility & Verification Commands

- Rust tests (`0` clippy warnings, `0.40 s`): `timeout 15 cargo test --release --manifest-path research/prime_field_verheul_distortion_weil_degen_20261225/native/Cargo.toml`
- Lean 4 build (`208` theorems, `0` `sorry`, `2.64 s`): `cd research/prime_field_verheul_distortion_weil_degen_20261225/lean && lake build`
- Benchrec record (`commit_dirty: false`, `2.607 s`): `benchmarks/records/20261226T1302Z-prime-verheul-distortion-weil-degen.json`
- Otto certificate audit: `otto_lab/check_wave94c.py` + `otto_lab/ledger.jsonl` (`otto audit --reverify` exit `0`)
