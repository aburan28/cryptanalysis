# Half-GCD Farey Rational Factor Bases and No-Wrap Integer Semaev `S_3` (`FAREY-NOWRAP-INTEGER-SEMAEV-20261221`)

## Executive summary

We executed the preregistered study `FAREY-NOWRAP-INTEGER-SEMAEV-20261221` across eight small-coefficient prime-order elliptic curves (`y^2 = x^3 + b` and `y^2 = x^3 +- 3x + b`) over `p in {100003, 262147, 1048583, 4194319}` (`17..22` bits) `[pcc:unverified]`. All four preregistered predictions (**P1-P4**) held on the first measured run, all `128 / 128` blind discrete-log recoveries (`[x_secret]G = Q`) and controls passed, and **neither half of the sub-rho falsifier fired** (`kappa < 2.0` on `4 / 4` primes; Farey integer collection strictly dominated by unfiltered MITM and plain Pollard rho on `4 / 4` primes) `[pcc:unverified]`.

- **Exact no-wrap integer identity & twist collapse (P1 confirmed):** Inside the analytical strict no-wrap box `C(A, B) H^4 M^2 < p` with `C(A, B) = (|A| + 3)^2 + 12 |B|`, `132 / 132` (`100%`) decomposing triples across `78` swept sub-boxes satisfied `F_Z(u_1, v_1, u_2, v_2, u_R, v_R) == 0` identically over `Z` (`k = 0`, `0` wrap-around exceptions in exact `i128` arithmetic), `132 / 132` satisfied the integer quarter-discriminant square law `4 v_1 v_R W(u_1, v_1) W(u_R, v_R) = s^2`, and `132 / 132` (`100%`) were recovered by the single-square-test `k = 0` integer solver `[pcc:unverified]`.
- **Zero Archimedean smoothness amplification on `E(F_p)` (P2 confirmed):** Unlike integer NFS (where small integers are smoother than random residues), small Farey rational height `max(|u_R|, v_R) <= M` of `x(R) == u_R / v_R (mod p)` confers **no smoothness amplification** in `V_H + V_H` `[pcc:unverified]`. Exact curve-wide population `kappa_exact` sat in `[0.9730, 1.0557]` at `M_low` and `[0.9754, 1.0162]` at `M_mid` (`4`-prime grand mean `0.9989`), and Half-GCD walk-sampled `kappa_walk` sat in `[0.9323, 1.0375]` (all inside `[0.80, 1.25]`) `[pcc:unverified]`.
- **Two-regime trap — strict no-wrap starvation vs bounded-wrap explosion (P3 & P4 confirmed):** Walk Half-GCD survival matched `Phi_2(M_mid) / p` within `<= 1.29%` relative error across all curves `[pcc:unverified]`. In the balanced strict no-wrap box `(H_nw, M_nw)`, the entire curve `E(F_p)` contains only `0..2` non-doubling decomposing abscissas (`< N_FB = 3..17` on `8 / 8` curves, starving linear algebra of rank while forcing analytical expected cost `8.41e7..2.25e10` ops/relation `>> sqrt(p)`) `[pcc:unverified]`. Enlarging `(H, M_low)` to reach blind DLP recovery breaks `k = 0` homogeneity, requiring `219.9x..5,330.9x` more charged operations per independent relation than unfiltered `O(N_FB)`-memory MITM (`2.03x..4.65x` worse even under an idealized `k = 0` zero-wrap solver oracle) and `21,846x..1,757,591x` more total DLP operations than plain Pollard rho `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record `[pcc:unverified]`. This closes the Half-GCD Farey no-wrap / bounded-wrap integer Semaev `S_3` mechanism on small-coefficient prime-field curves as an obstruction (`dead_end` recorded and audited in `otto_lab`) `[pcc:unverified]`.

![Farey smoothness ratio kappa and charged operation scaling across p = 100003..4194319](REPORT.svg)

## Per-prime smoothness (`kappa`) and charged-operation comparison

| `p` (`(H, M_low, M_mid)`) | `kappa_exact` (`M_low / M_mid`) | `kappa_walk` (prim / A/A) | Half-GCD err | Farey `F_Z=kp` ops/rel | Farey `k=0` oracle ops/rel | MITM-scan ops/rel | MITM-table ops/rel | Pollard rho full DLP ops |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `100003` (`7, 55, 110`) | `1.0376 / 0.9948` | `1.0375 / 0.9939` | `1.29%` | `3,606,789` | `33,369` | `16,404` | `1,212` | `5,283` |
| `262147` (`8, 75, 150`) | `0.9898 / 1.0162` | `0.9586 / 1.0423` | `1.02%` | `22,429,008` | `218,171` | `46,921` | `3,521` | `13,921` |
| `1048583` (`11, 120, 250`) | `0.9730 / 0.9754` | `1.0035 / 0.9527` | `1.14%` | `53,246,933` | `280,839` | `67,731` | `2,805` | `41,822` |
| `4194319` (`15, 190, 420`) | `1.0557 / 1.0090` | `0.9323 / 0.9801` | `0.86%` | `888,461,028` | `686,011` | `166,663` | `4,751` | `48,710` |

All entries are curve-panel means from `results-summary.json` (`100%` blind DLP verification across all `8` curves and primary/A/A seeds) `[pcc:unverified]`.

## Strict no-wrap box (`C(A, B) H^4 M^2 < p`) census and starvation detail

| `p` | Curve `(A, B)` (`n`) | `C(A,B)` | Strict triples (`wrap exc / recall`) | Balanced `(H_nw, M_nw)` (`N_FB`) | Curve Farey-`M_nw` (`non-doub decomp`) | `200k`-step walk (`surv / rels`) | Analytical expected ops/rel |
|---:|---|---:|---|---:|---|---:|---:|
| `100003` | `(0, 2)` (`99667`) | `33` | `4` (`0 / 4`) | `(3, 6)` (`6`) | `26` (`0`) | `105 / 1` | `8.41e7` |
| `100003` | `(3, 13)` (`100519`) | `192` | `4` (`0 / 4`) | `(2, 5)` (`3`) | `21` (`0`) | `87 / 5` | `4.07e8` |
| `262147` | `(0, 2)` (`262657`) | `33` | `7` (`0 / 7`) | `(4, 5)` (`12`) | `15` (`0`) | `23 / 1` | `1.84e8` |
| `262147` | `(3, -15)` (`261329`) | `216` | `1` (`0 / 1`) | `(3, 3)` (`6`) | `6` (`0`) | `9 / 0` | `1.86e9` |
| `1048583` | `(3, 6)` (`1047667`) | `108` | `13` (`0 / 13`) | `(4, 6)` (`13`) | `24` (`1`) | `8 / 1` | `2.25e9` |
| `1048583` | `(-3, -3)` (`1046867`) | `72` | `22` (`0 / 22`) | `(4, 7)` (`12`) | `33` (`1`) | `8 / 0` | `1.76e9` |
| `4194319` | `(-3, -6)` (`4193171`) | `108` | `43` (`0 / 43`) | `(5, 7)` (`17`) | `29` (`2`) | `4 / 1` | `1.51e10` |
| `4194319` | `(3, 22)` (`4194599`) | `300` | `38` (`0 / 38`) | `(4, 7)` (`14`) | `39` (`2`) | `5 / 0` | `2.25e10` |

Why strict no-wrap starves: `F_Z = alpha u_2^2 + beta u_2 v_2 + gamma v_2^2 = 0` over `Z` forces `(beta / 2)^2 - alpha * gamma = 4 v_1 v_R W(u_1, v_1) W(u_R, v_R)` to be a square in `Z`, confining every strict no-wrap triple to global `Q`-rational points on a single quadratic twist `d Y^2 = X^3 + A X + B` (`0..2` non-doubling targets on the entire curve) `[pcc:unverified]`.

## Lean 4 formalization (`lean/FareyNoWrap.lean`) and Otto lab (`otto_lab/`)

1. **Core Lean 4 (`lean/FareyNoWrap.lean`, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms `propext, Classical.choice, Quot.sound` only):**
   - `int_eq_zero_of_dvd_of_iabs_lt` & `farey_unique_of_two_mul_sq_lt`: exact integer no-wrap (`|z| < p` and `p | z` implies `z = 0`) and Wang-Guy-Davenport Farey rational uniqueness (`2 M^2 < p`).
   - `semaev3_clear_denom`, `semaev3_zero_iff_fZ_zero`, `fZ_eq_biquad`, `fZ_quarter_discriminant`: denominator clearing `v_1^2 v_2^2 v_3^2 S_3(u_1/v_1, u_2/v_2, u_3/v_3) = F_Z` over any `CommRing` with invertible denominators and the homogenized Weierstrass quarter-discriminant identity.
   - `iabs_fZ_le_boxConst` & `strict_nowrap_fZ_eq_zero`: explicit integer box bound `|F_Z| <= ((|A| + 3)^2 + 12 |B|) H^4 M^2` and master strict no-wrap theorem `F_Z = 0` over `Int`.
2. **Otto harness (`otto_lab/`, `161` ledger entries, `otto audit` & `otto audit --reverify` PASS):**
   - `H1` (`4d96df21aff2`, smoothness boost `kappa >= 2.0`): **refuted** (`effect = -7.97%`, `kappa_hat = 0.9203`, A/A `+11.26%` pass) `[pcc:unverified]`.
   - `H2b` (`a4636e4c0ae6`, child of `H2` `2258563a3d72`, charged ops/rel reduction vs unfiltered MITM): **refuted** (`4.226e9` vs `1.281e6` summed ops/rel, `3,298x` worse, A/A `+1.21%` pass), plus accepted `V1-lean` claim `d23fab01a117` and distilled `dead_end` fact `7ae51bb5ac68` `[pcc:unverified]`.

## Controls and claim limits

- **Unit & A/A controls:** `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (`0` warnings), and `cargo test --release` (`4 / 4` tests: exhaustive Half-GCD bijection over `100%` of `F_10007` and `F_100003`, algebraic `F_Z`/discriminant/box checks, `100%` bounded-wrap recall, and 4-arm blind DLP agreement) pass `[pcc:unverified]`.
- **Limits:** Empirical measurements cover `17..22`-bit primes (`p <= 4194319`) and arity-3 Semaev `S_3` (`V_H + V_H`). No `PCC-*` identifier is minted `[pcc:unverified]`.
