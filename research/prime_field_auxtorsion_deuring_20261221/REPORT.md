# Auxiliary-Curve Cyclic Torsion Ladder & Deuring Isogeny-Cycle Smoothness (`AUXTORSION-AND-DEURING-20261221`)

## Executive summary

This study executes frozen pre-registered protocol `AUXTORSION-AND-DEURING-20261221` on branch `research/prime-auxtorsion-deuring-20261221` to evaluate and close the final two `open_unexamined` prime-field index-calculus (`ic-prime`) leads in the `206`-lead `G42` atlas: **`LEAD-ICP-auxiliary-curve-torsion-base`** (`IDEA-20261109-61a2cf`) and **`LEAD-ICP-deuring-isogeny-factor-base`** (`G32-002`) `[pcc:unverified]`. Across all `36` Part A quotient-ring batch cells, `37` `msolve 0.11.0` F4 systems, `8` Part B ordinary Deuring curve cells, `144` blind coordinate-only discrete-log solves, `8` core Lean 4 theorems, and `2` independently judged Otto hypotheses, **the pre-registered falsifier did not fire** (`falsifier_fired = false`, verdict `refuted_both_leads_closed`) `[pcc:unverified]`.

- **Part A (`LEAD-ICP-auxiliary-curve-torsion-base` / `IDEA-20261109-61a2cf`) — Exact root filter without `B | p - 1`, zero yield or F4 gain, `9.76x-12.06x` filter overhead:**
  - Running the projective Montgomery `x`-only `[B]`-ladder directly in `R = F_p[X] / (h(X))` (`h(X) = S_{m+1}(x_1, ..., x_{m-1}, x_R; X)`, `deg_X h = 2^{m-1} in {4, 8}` for `m in {3, 4}`) without expanding `Z_B(X)` achieves **`100%` exact root-set bijection** (`0` mismatches across `10,368` polynomials, `0` Montgomery-vs-Weierstrass division-polynomial ladder mismatches, `1,152 / 1,152` planted recoveries, and `0` false torsion hits on `wrong_aux_curve` `E_{bad}` across `9,216` trials), confirming **P1** `[pcc:unverified]`.
  - On the primary non-Kummer `p_no` panel (`p_no in {72937, 656377, 4084177}`, where `B` divides neither `p_no - 1` nor `p_no + 1` for any `B in {17, 33, 65}`), relation yield matches an on-curve-matched uniform random symmetric `x`-set of identical size `|V_x| in {8, 16, 32}` (`92` torsion hits vs `87` and `104` random replicate hits, ratio `0.9634`, excess `-3.66%` inside `[-15%, +15%]`), confirming **P2** `[pcc:unverified]`.
  - Per `h(X)` batch filter on matched `B | p_mu - 1` primes (`p_mu in {72931, 656371, 4084081}`), the `E_{aux}` `[B]`-ladder (`4M + 4S = 8` ring muls per bit of `B`) charges **`9.76x`** (`m = 3`) and **`12.06x`** (`m = 4`) more `F_p` multiplications than `\mu_B` `X^B - 1` binary squaring (`768..1184` vs `78..122` `F_p` muls at `m = 3`; `2550..4278` vs `191..375` `F_p` muls at `m = 4`), while Graeffe root-squaring costs `31..49` (`m = 3`) and `83..133` (`m = 4`) `F_p` muls for all-root testing only `[pcc:unverified]`.
  - In `msolve 0.11.0` (`-g 2 -v 2 -t 1`) across `|V_x| in {8, 16, 32}`, the split auxiliary-torsion kernel polynomial `Z_B^{ker}(x_i) = 0` produces **cell-for-cell identical** solving degree `D_wall` and `max_cols` to flat split `L_V(x_i) = 0` on both `S_3` (`D_wall = 11, 19, 35`; `max_cols = 45, 93, 189`; slope `1.035195` vs `1.035195`, **`0.00%` difference**) and `S_4` (`D_wall = 17, 25, 41`; `max_cols = 576, 1951, 8802`; slope `1.966845` vs `1.966845`, **`0.00%` difference**), as well as under QRS folding on `S_3` (`D_wall = 6, 6, 6`; `max_cols = 141, 371, 935`; slope `1.364636` vs `1.364636`), while the unfactored `[17]`-ladder tower blows up to `6,539` columns (`145.31x` wider than flat `L_V`), confirming **P3** `[pcc:unverified]`.
  - The blind coordinate-only index-calculus solver (`p_no = 72937, r = 73291, B = 33, |F_{tors}| = 9`) recovers `16 / 16` blind targets `Q = [d]G` at `220,313,420` `F_p` multiplications vs `123,866` for matched negation-map Pollard rho (`1,778.64x` slower), confirming the Part A half of **P5** `[pcc:unverified]`.
- **Part B (`LEAD-ICP-deuring-isogeny-factor-base` / `G32-002`) — Frobenius fixed-point scalar collapse & zero excess coverage:**
  - Non-closed paths `phi : E -> E'` (`[frak_a] != 1` in `Cl(O)`) map into distinct codomain curves lacking a shared group law (`102` principal cycles out of `11,256` non-backtracking walks of length `<= 7`, closure rate `0.91%`), whereas every closed principal endomorphism `(alpha) = (a + b pi)` in `O = End_{F_p}(E) = Z[pi]` collapses under `pi(P) = P` on `E(F_p)[r]` to scalar multiplication `[a + b mod r]` `[pcc:unverified]`.
  - On strict prime-order curves (`h = 1`, `#E(F_p) = r > 3`), `l = 2` (`Delta == 5 mod 8`) and `l = 3` (distinct nonzero eigenvalues `{1, 2}` mod `3` force `3 | #E(F_p)`) are algebraically obstructed from splitting (`0` splits observed across all `h = 1` cells), leaving `{5, 7, 11}` split on `h = 1` and all `{3, 5, 7, 11}` split on cofactor-`3` (`h = 3`) curves `[pcc:unverified]`.
  - Across `1,778` smooth principal endomorphisms extracted via exact `i128` 2D Lagrange-Gauss lattice reduction across `14..20` bits, `100%` satisfy `[a]G + [b]pi(G) == [a + b mod r]G` (`0` curve-action mismatches) and `(a + b)(a + b(t - 1)) == N(alpha) (mod r)` (`0` norm mismatches); `3`-step subset coverage matches uniform random scalar subsets (`mean ratio = 0.9828`, range `[0.9539, 0.9964]`, max excess `-0.36%`), and blind Deuring cycle walks solve `128 / 128` targets at `4.79x-40.12x` (`mean 16.79x`) the group operations of matched Pollard rho, confirming **P4** and **P5** `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing benchmark record `20261222T0409Z-prime-auxtorsion-deuring` `[pcc:unverified]`. Both `LEAD-ICP-auxiliary-curve-torsion-base` and `LEAD-ICP-deuring-isogeny-factor-base` are closed as negative for sub-rho prime-field ECDLP `[pcc:unverified]`.

![Quotient-ring torsion ladder costs, msolve F4 Macaulay widths, and Deuring ideal-cycle coverage](REPORT.svg)

## Part A: Quotient-ring `[B]`-ladder batch filter and relation yield (`IDEA-20261109-61a2cf`)

| Tier (`p_no` / `p_mu`) | `B` (`|V_x|`) | `m` (`deg h`) | Bijection / bad-aux errs | `p_no` hits (`tors` / `r0` / `r1`) | `E_aux` ladder `fmul` | `\mu_B` `X^B-1` `fmul` | Ladder / `\mu_B` |
|---|---:|---:|---|---:|---:|---:|---:|
| Tier 1 (`72937` / `72931`) | `17` (`8`) | `3` (`4`) | `0 / 0` | `10 / 5 / 8` | `768.00` | `78.00` | `9.85x` |
| Tier 1 (`72937` / `72931`) | `17` (`8`) | `4` (`8`) | `0 / 0` | `8 / 6 / 6` | `2549.93` | `191.00` | `13.35x` |
| Tier 1 (`72937` / `72931`) | `33` (`16`) | `3` (`4`) | `0 / 0` | `14 / 7 / 11` | `975.97` | `100.00` | `9.76x` |
| Tier 1 (`72937` / `72931`) | `33` (`16`) | `4` (`8`) | `0 / 0` | `13 / 20 / 17` | `3413.96` | `283.00` | `12.06x` |
| Tier 1 (`72937` / `72931`) | `65` (`32`) | `3` (`4`) | `0 / 0` | `24 / 20 / 26` | `1184.00` | `122.00` | `9.70x` |
| Tier 1 (`72937` / `72931`) | `65` (`32`) | `4` (`8`) | `0 / 0` | `18 / 24 / 30` | `4277.96` | `374.98` | `11.41x` |
| Tier 2 (`656377` / `656371`) | `17..65` | `3, 4` | `0 / 0` | `4 / 5 / 6` | `768..4278` | `78..375` | `9.71x-13.35x` |
| Tier 3 (`4084177` / `4084081`) | `17..65` | `3, 4` | `0 / 0` | `1 / 0 / 0` | `768..4278` | `78..375` | `9.70x-13.35x` |

All `36` cells (`9,216` random + `1,152` planted trials) recorded `0` root mismatches and `0` `wrong_aux_curve` false hits `[pcc:unverified]`.

### Matched-`|V_x|` `msolve 0.11.0` F4 wall (`p_no = 72937`, `-g 2 -v 2 -t 1`)

| System | Presentation | `|V_x| = 8` (`D_wall` / `cols`) | `|V_x| = 16` (`D_wall` / `cols`) | `|V_x| = 32` (`D_wall` / `cols`) | OLS `log(cols)` slope | Slope delta |
|---|---|---|---|---|---:|---:|
| `S_3` (`2` vars, planted) | `torsion_Z_B_split` | `11 / 45` | `19 / 93` | `35 / 189` | `1.035195` | `0.00%` |
| `S_3` (`2` vars, planted) | `flat_L_V_split` | `11 / 45` | `19 / 93` | `35 / 189` | `1.035195` | baseline |
| `S_3` (`2` vars, planted) | `torsion_Z_B_qrs` | `6 / 141` | `6 / 371` | `6 / 935` | `1.364636` | `0.00%` |
| `S_3` (`2` vars, planted) | `flat_L_V_qrs` | `6 / 141` | `6 / 371` | `6 / 935` | `1.364636` | QRS ref |
| `S_3` (`2` vars, planted) | `unfactored_17_ladder` | `8 / 6,539` | — | — | — | `145.31x` wider |
| `S_4` (`3` vars, planted) | `torsion_Z_B_split` | `17 / 576` | `25 / 1,951` | `41 / 8,802` | `1.966845` | `0.00%` |
| `S_4` (`3` vars, planted) | `flat_L_V_split` | `17 / 576` | `25 / 1,951` | `41 / 8,802` | `1.966845` | baseline |

Random refutation targets likewise agree cell-for-cell (`S_4` random `max_cols = 502, 1951, 7879` for both `torsion_Z_B_split` and `flat_L_V_split`) `[pcc:unverified]`.

## Part B: Deuring small-prime isogeny cycles on ordinary `E / F_p` (`G32-002`)

| Tier (`h`) | `p` (`r`) | `t` (`Delta`) | Split `l` | Walks (`<=7`) / cycles | Action checks / errs | `3`-step cov (`Deuring` / `rand` mean) | Ratio | Blind DLP / rho ops |
|---|---:|---|---:|---:|---|---:|---:|---:|
| `14b` (`h=1`) | `8221` (`8117`) | `105` (`-21859`) | `5,7,11` | `574 / 22` | `230 / 0` | `3121 / 3163.5` | `0.9866` | `7.33x` |
| `16b` (`h=1`) | `32771` (`32707`) | `65` (`-126859`) | `5,7,11` | `574 / 6` | `72 / 0` | `3715 / 3793.5` | `0.9793` | `18.51x` |
| `18b` (`h=1`) | `131101` (`131507`) | `-405` (`-360379`) | `5,7,11` | `574 / 0` | `36 / 0` | `3923 / 3974.0` | `0.9872` | `28.74x` |
| `20b` (`h=1`) | `524341` (`525467`) | `-1125` (`-831739`) | `5,7,11` | `574 / 2` | `22 / 0` | `3726 / 3906.0` | `0.9539` | `40.12x` |
| `14b` (`h=3`) | `8231` (`2719`) | `75` (`-27299`) | `3,5,7,11` | `2240 / 30` | `552 / 0` | `2092 / 2099.5` | `0.9964` | `4.81x` |
| `16b` (`h=3`) | `32933` (`11071`) | `-279` (`-53891`) | `3,5,7,11` | `2240 / 24` | `428 / 0` | `3352 / 3395.5` | `0.9872` | `4.79x` |
| `18b` (`h=3`) | `131111` (`43499`) | `615` (`-146219`) | `3,5,7,11` | `2240 / 12` | `246 / 0` | `3807 / 3860.5` | `0.9861` | `10.08x` |
| `20b` (`h=3`) | `524387` (`174347`) | `1347` (`-283139`) | `3,5,7,11` | `2240 / 6` | `192 / 0` | `3931 / 3987.5` | `0.9858` | `19.93x` |

All `128 / 128` blind Deuring targets (`16` per cell) recovered the planted scalar `d` and required `4.79x-40.12x` more group-operation equivalents than matched negation-map Pollard rho `[pcc:unverified]`.

## Lean 4 formalization & Otto lab verification

- **Core Lean 4 (`lean/AuxTorsionDeuring.lean`):** Zero external dependencies (`leanprover/lean4:v4.34.1`, `lake build` exit `0`, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`:
  - `quotient_gcd_root_iff` & `executable_quotient_gcd_root_iff`: proves both abstract Bezout equivalence and constructive soundness/completeness of fuel-bounded Euclidean `polyModF` + `polyGcdF` over any `FieldOps F` (`r` is a root of `gcd(Z_B mod h, h)` iff `h(r) = 0` and `Z_B(r) = 0`).
  - `deuring_ringHom_collapse`, `deuring_int_poly_mod_collapse`, `frobenius_char_poly_mod_order`, `deuring_quadratic_eigenvalue_norm_mod`: proves that `rho(pi) = 1` collapses every polynomial endomorphism `P(pi)` to `P(1)`, forces `r | (p + 1 - t)`, and forces `r | (N(a + b pi) - (a + b)(a + b(t - 1)))`.
  - `prime_order_mod2_nonsplit` & `prime_order_mod3_nonsplit`: proves that `l in {2, 3}` cannot split into distinct nonzero Frobenius eigenvalues mod `l` unless `l | (p + 1 - t)`.
- **Otto Lab (`otto_lab/`, `83` ledger entries):** `64 / 64` completed runs across `8` frozen seeds; Hypothesis A (`59712e70ebf4`, Part A torsion yield) judged `refuted` (`-127,273 ppm`); Hypothesis B (`1c1048a3026c`, Part B Deuring coverage) judged `refuted` (`-36,109 ppm`); `V0-certificate` (`2dd66b47c1c3`, isolated `lake build` + `8`-theorem axiom audit) and `V1-lean` (`7ce963512235`) both `accepted`; distilled `dead_end` facts `a34cf0a0b3ac` and `cb9d88d90af4` (`observed`); `otto audit --reverify` exits `0` `[pcc:unverified]`.

## Claim limits

All measurements are restricted to public synthetic `14..22`-bit ordinary prime-field curves (`|V_x| <= 32`, `m in {3, 4}`, `l in {2, 3, 5, 7, 11}`) `[pcc:unverified]`. No extrapolation is made to deployed cryptographic curve sizes, and zero `PCC-*` claims are minted.
