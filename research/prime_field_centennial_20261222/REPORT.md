# `PRIME-FIELD-CENTENNIAL-20261222` — Centennial Synthesis Report

Updates PR `#3361` (`PRIME-FIELD-SYNTHESIS-20261222`, `#3135–#3360`, `226` PRs `[pcc:unverified]`) with Waves 23B–28A (`#3362–#3374`, `13` PRs `[pcc:unverified]`), closing the combined `#3135–#3374` (`240` PRs `[pcc:unverified]`) prime-field ECDLP research milestone.

Every empirical count, ratio, exponent, theorem total, and finding below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Total Verified Accounting (`gh` + Repo/PR Bodies) `[pcc:unverified]`

| Metric | Value | Source |
|---|---:|---|
| `gh pr list --state all --limit 100` span | `#3275–#3374` (`100` PRs, all `OPEN` `[pcc:unverified]`) | Live `gh` |
| `research/*` branches in latest `100` PRs | `54` (`46` non-`research/` `[pcc:unverified]`) | Live `gh` |
| Combined campaign span (`#3135–#3374`) | `240` PRs (`226` in `#3361` + `1` `#3361` + `13` in `#3362–#3374` `[pcc:unverified]`) | `#3361` + `gh` |
| Detail audit window (`#3350–#3374`) | `25` PRs (`22` `research/*`, `3` `optimize/ecc2k130-*` `#3353,#3365,#3373` `[pcc:unverified]`) | Live `gh` |
| Otto-audited `research/*` PRs in `#3350–#3374` | `22 / 22` (`accept` / `chain intact` / exit `0` `[pcc:unverified]`) | PR bodies |
| Readable Lean 4 theorems in `#3350–#3374` bodies | `184` theorems across `18` PR bodies `[pcc:unverified]` | PR bodies |
| Centennial Lean 4 synthesis theorems (`lean/CentennialBounds.lean`) | `12` theorems, `0` `sorry`, axioms `[propext, Quot.sound]` `[pcc:unverified]` | `lake build` |
| Verified sub-rho prime-order ECDLP algorithms | **`0`** `[pcc:unverified]` | Campaign-wide |

Non-`research/` PRs in `#3350–#3374` are `#3353`, `#3365`, and `#3373` (ECC2K-130 IC engineering optimizations `[pcc:unverified]`). The `18` PR bodies in `#3350–#3374` stating explicit Lean 4 theorem counts are `#3351` (`6`), `#3354` (`9`), `#3355` (`11`), `#3356` (`9`), `#3357` (`7`), `#3359` (`12`), `#3360` (`8`), `#3361` (`9`), `#3363` (`8`), `#3364` (`21`), `#3366` (`8`), `#3367` (`23`), `#3368` (`10`), `#3369` (`7`), `#3370` (`10`), `#3371` (`7`), `#3372` (`12`), and `#3374` (`7`) `[pcc:unverified]`.

## 2. Three Key Empirical Arcs of Waves 19–28 (`#3350–#3374`)

### Arc 1 — Automorphism-Rho & 256-Bit Reality Check

- **`j = 0` GLV-6 + `best_of_k` stacking (`#3358`, `#3362`, `#3364`):** `#3358` showed `best_of_2_shared_pm` stacks multiplicatively onto `j=0` GLV-6 (`0.9175x` steps `[0.8796, 0.9572]`, `0.9942x` wall, `8,000/8,000` verified `[pcc:unverified]`). `#3362` tested cheap uncanonicalized `x`-scoring (`REFUTED_WALL`, `4,800/4,800` verified, `1.0075x` steps `[pcc:unverified]`), showing canonical-orbit scoring `mix_x(cx_+-)` is required. `#3364` fused the 1-mul identity `omega^2 x = -(x + omega x) mod p` with canonical scoring (`0.9149x` `[0.8723, 0.9588]` steps, `-13.5%` `ops30` vs `full`, `1.0284x` end-to-end wall `[pcc:unverified]`).
- **`j = 1728` `mu_4` 0-mul companion (`#3367`):** `aut4_only / rho_plain_no_aut` achieves `0.5566x` steps, `0.6121x` `ops30`, and `0.9390x` wall at `22–24` bits (`4,800/4,800` verified `[pcc:unverified]`); 0-mul canonical abscissa `best_of_2` reaches `0.8777x` steps / `1.0200x` wall and `best_of_3` reaches `0.7709x` steps / `1.0566x` wall `[pcc:unverified]`.
- **Real 256-bit `secp256k1` pricing (`#3368`):** `REFUTED_256BIT_WALL` `[pcc:unverified]`. Standalone `t_mul = 8.71 ns`, `t_sqr = 8.37 ns`, `t_inv = 3920.00 ns` (`450.09 mul-eq`) `[pcc:unverified]`. At `W = 16`, `glv6_bestof2_fused_1mul` reaches `0.9875x` `[0.9416, 1.0350]` expected cost, but as batch width amortizes the inversion it reverses to `1.0889x` (`W=64`), `1.3097x` (`W=256`), and `1.2637x` (`W=1024`) `[pcc:unverified]`.

### Arc 2 — Pure Prime-Field `m = 5` IC Engineering & Unmasking

| PR | Engineering Change | Cold Wall vs `cyclefree_pollard_rho` | Key Unmasking Result |
|---|---|---:|---|
| `#3357` | `(m, \|B\|, p)` arity-width grid (`12..20`b) | `5.8x` at `20`b `[pcc:unverified]` | Flagged `m=5` finite-size `< 0.50` slope (`0.438` `[pcc:unverified]`) |
| `#3360` | Extend wide `m=4,5,6` to `24`b | `17.9x` at `24`b `[pcc:unverified]` | `3`-sum table build turns back up to `3/5 = 0.600` (`36.1%` of `ops30` `[pcc:unverified]`) |
| `#3369` | Radix two-pass + Montgomery batch build | `11.46x` at `24`b `[pcc:unverified]` | `3.31x` faster `tb_ns`; `4.1x` smaller table (`573,928` B); search is `91.3%` `[pcc:unverified]` |
| `#3371` | Fused OA/batch + `1LP`/`2`-core miss cache | `3.85x` at `24`b (`5.43x` at `26`b) `[pcc:unverified]` | `3.78x` `search_ns` win at `24`b; unexpected miss-cache hit rate `[pcc:unverified]` |
| `#3374` | Audit `16K`/`64K`/`256K` miss cache `20..28`b | `3.46x` (`24`b) / `4.38x` (`26`b) / `6.11x` (`28`b) `[pcc:unverified]` | `16K` `miss%` collapses `49.8% -> 17.0%` at `28`b; `256K` uses `12.84 MB` vs `524 KiB` `bsgs` (`2.66x` slower `[pcc:unverified]`) |

### Arc 3 — Obstruction Completeness & Negative Results

- **`#3350` (Pairing recost):** Tate transfer + `Z[x]/(x^k - c)` IC fails vs rho on `k in {3,4,6}` (`204.38x`, `348.05x`, `788.79x` LB `[pcc:unverified]`); `MNT4-298` remains `84.20` bits under `c=(48/9)^(1/3)` `[pcc:unverified]`.
- **`#3351` (Advice TMD & grumpy giants):** `3,000/3,000` verified; `grumpy_store_all` `c=1.165..1.333`, `advice_table_bl` (`K=16`) amortized `c=0.851..1.609` `[pcc:unverified]`.
- **`#3352` (Low-degree query LB):** Not falsified (`0/4` ordinary primes); exact Weierstrass saturation `d_RR = r` across `p in {101, 257, 509, 1009}` `[pcc:unverified]`.
- **`#3354` (Smith quartic):** `45/45` Kani-Rosen & `15/15` Galois descent identities exact; cold `q=19` `2.34x–2.40x` vs rho (`40/40` verified `[pcc:unverified]`).
- **`#3355` / `#3359` (Ciani `1LP`/`2LP`, `q=31..251`):** `q=83` trails rho by `41.970x` `FPM` (`#3355` `[pcc:unverified]`); `q=251` trails `n=20` rho by `156.370x` `FPM` / `172.71x` wall with `0` balanced `2`-LP cycles closed out of `2,690` signed gain edges (`#3359` `[pcc:unverified]`).
- **`#3356` (`GF(p^5)` cover floor):** `0/100` non-subfield ordinary curves reducible (`g(C) >= 5` floor `[pcc:unverified]`).
- **`#3363` (Structured FB `2`-core):** `H0_NOT_REJECTED` (`576/576` verified); `fb_scalar_ap` collapses yield to `0.0301x–0.0391x` vs `fb_random` at `20`b `[pcc:unverified]`.
- **`#3366` (Hybrid DP+IC):** `negative-for-this-protocol` (`1,280/1,280` verified); completing-the-square / lookup overhead beats none of the `pure_rho` gates `[pcc:unverified]`.
- **`#3370` (`ell=2,3` isogeny-walk rho):** Null retained; `rho_velu_transport_only` `1.0030x` steps / `1.0003x` wall; `rho_iso_dual_walk` `1.3882x` steps / `1.6884x` wall `[pcc:unverified]`.
- **`#3372` (`S_3` quadratic root vs MITM join):** Not falsified (`96/96` verified at `16..20`b `[pcc:unverified]`).

## 3. Formal Verification & Otto Audit Summary

- **Rust (`native/`, `#![forbid(unsafe_code)]`, 0 deps):** `cargo test --release` `4/4` pass, `cargo clippy --all-targets -- -D warnings` clean, `centennial_check` prints `CENTENNIAL_CHECK: OK` `[pcc:unverified]`.
- **Lean 4 (`lean/CentennialBounds.lean`, `leanprover/lean4:v4.34.1`, 0 deps):** `lake build` clean, `12` theorems (`8` axiom-free, `4` using only `[propext, Quot.sound]`, `0` `sorry`): strict exponent chain `1/2 < 3/5 < 2/3 < 1`, parametric `w_threshold_loss` + concrete `secp256k1` `W=16`/`W=256` reversal, `completing_the_square`, `hybrid_penalty_strict`, and `sum_sq_ge_four_prod` `[pcc:unverified]`.
- **Otto (`otto_lab/`):** `V0-evaluator` verdict `accept` (`score = 22`), `3` entries, head `sha256:d6e1312616c043a46b2516abd0d1812e6feda677f337f06b7be4b73acee6cd88`, `audit --reverify` exit `0` (`chain intact, every decision re-derived`) `[pcc:unverified]`.
