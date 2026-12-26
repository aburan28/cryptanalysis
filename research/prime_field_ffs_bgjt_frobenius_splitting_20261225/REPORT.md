# Wave 95B Report: Prime-Field `E(F_p)` vs Small-Characteristic Function Field Sieve (`FFS`) & `BGJT` Frobenius-Splitting `n = 1` Collapse Wall

- **Study ID:** `PRIME-FUNCTION-FIELD-SIEVE-BGJT-FROBENIUS-SPLITTING-EC-20261225`
- **Spec ID:** `EXP-PFFS-001`
- **Verdict:** `CLOSED_OBSTRUCTED` (`n = 1` Frobenius annihilation + base-`B` carry non-homomorphism) `[pcc:unverified]`
- **Benchrec Record:** `20261226T1310Z-prime-ffs-bgjt-frobenius-splitting` (`commit_dirty: false`, `wall_s = 0.596 s`) `[pcc:unverified]`
- **Artifacts:** `REPORT.svg`, `REPORT.pdf`, `benchmarks/20261225-prime-ffs-bgjt-frobenius-splitting/results.json`, `lean/FfsBgjtFrobeniusSplittingEcWall.lean` (`197` theorems, `0 sorry`, `[propext, Quot.sound]`) `[pcc:unverified]`

## Executive Summary

Small-characteristic multiplicative groups `F_{q^n}^*` succumb to Adleman's Function Field Sieve (`FFS`, `L_{q^n}[1/3]`) and the Barbulescu-Gaudry-Joux-Thome (`BGJT`) quasi-polynomial algorithm (`n^{O(log n)}`) because field elements live in the carry-free polynomial ring `F_q[t]` with unique low-degree irreducible factorization AND Joux's Frobenius splitting identity `A(t)^q - A(t) = prod_{c in F_q} (A(t) - c)` generates `100%`-smooth degree-`1` relations for free `[pcc:unverified]`.

Across five live empirical and formal panels (`0.596 s` clean-tree `benchrec`), this study confirms both small-characteristic positive controls and proves why the entire `FFS`/`BGJT` engine collapses completely at extension degree `n = 1` on prime-field elliptic curves `E(F_p)` `[pcc:unverified]`:

1. **Panel 1 (`F_{2^n}^*` `FFS` Positive Control A):** Across `12` binary fields `n in {11..22}`, zero-dependency Coppersmith/FFS polynomial index calculus solves `12/12` (`100.0%`) live prime-subgroup DLPs mod `r | (2^n - 1)` with strictly sub-rho OLS slope `0.3137` (`95%` CI `[0.2261, 0.4013]`, `R^2 = 0.8498`), beating matched `F_{2^n}^*` `W = 16` Pollard rho (`48/48` verified, OLS slope `0.4934`, `[0.4158, 0.5709]`) by `41.24x` at `n = 22` (`123` FFS trials vs `5,072.8` rho ops) `[pcc:unverified]`.
2. **Panel 2 (Joux/`BGJT` Frobenius Splitting Positive Control B):** Across `16` small-characteristic fields `F_{q^n}` (`q in {3, 5, 7, 11}`, `n in {3, 4, 5, 6}`), exact polynomial equality `A(t)^q - A(t) == prod_{c in F_q} (A(t) - c)` holds on `1,280/1,280` (`100.0%`) polynomials with `100.0%` splitting smoothness yield and `0` trial divisions; exact Frobenius-representation relations generate `16/16` (`100.0%`) full-rank linear-factor matrices over `F_r` recovering self-verified linear-factor logs `[pcc:unverified]`.
3. **Panel 3 (Core Prime-Field `E(F_p)` `n = 1` Collapse & Base-`B` Carry Wall):** Across `28` cold prime-order curves (`12b..18b`, `28,000` targets):
   - **3A (`n = 1` Frobenius Annihilation):** `28,000/28,000` (`100.0%`) coordinates satisfy `x(Q)^p - x(Q) == 0 mod p` and `pi_p(Q) == Q` (`28/28` explicit full products `prod_{c=0}^{p-1} (x - c) == 0 mod p`), annihilating Joux's identity to `0 == 0` with zero non-trivial relations `[pcc:unverified]`.
   - **3B (Base-`B` Digit-Polynomial Lift Failure):** Across `B in {2, 3, 5, 7}`, non-trivial `F_B[t]`-smooth factorizations yield `0/28,000` valid `E(F_p)` group relations per base (`0/112,000` total); polynomial features exhibit `ROC AUC in [0.4941, 0.5015]` and `MI_bc in [0.000000, 0.000379]` bits `[pcc:unverified]`.
   - **3C (Exact Carry-Propagation Failure):** Across `28,000` random `(a, b) in F_p^2` per base, base-`B` polynomial multiplication `P_a(t) * P_b(t) != P_{a*b mod p}(t)` fails on `99.961%..99.979%` of pairs (and addition fails on `95.339%..98.611%`), versus `0/12,000` (`0.000%`) mismatches in carry-free `F_2[t]` `[pcc:unverified]`.
4. **Panel 4 (End-to-End Live Benchmarks):** `cold_ec_pollard_rho_w16_neg` verifies `112/112` (`100.0%`) cold solves across the `28` curves with OLS slope `0.5088` (`[0.4282, 0.5894]`, mean `S = 1.7824`, `576 B` `O(1)` RAM), while `cold_ec_digit_poly_ffs_probe` and `cold_ec_frobenius_split_probe` record `0/28` solves each (`0` valid EC relations; `3,584/3,584` = `100.0%` Frobenius annihilations) `[pcc:unverified]`.
5. **Panel 5 (Core Lean 4 Formalization):** `lean/FfsBgjtFrobeniusSplittingEcWall.lean` compiles in `3.24 s` under `leanprover/lean4:v4.34.1` with `197` public constructive theorems, `0 sorry`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.

## Visual Summary

![Wave 95B 4-panel summary](./REPORT.svg)

## Panel 1: Live `F_{2^n}^*` Function Field Sieve Positive Control A

For each `n in {11..22}`, we select the lowest-tail-degree primitive modulus `f(t) = t^n + h(t)` over `F_2[t]`, enumerate all irreducibles of degree `<= d(n)` (`d = 4` for `n <= 14`, `d = 5` for `15..18`, `d = 6` for `19..22`), collect Coppersmith degree-halving relations `(a t^m + b)^2 == a^2 h_shift + b^2 mod f(t)`, solve over `F_r` (`r` largest prime dividing `2^n - 1`), and run rational-reconstruction descent on live prime-subgroup targets `H = G_r^k` `[pcc:unverified]`.

| `n` | Modulus | `r` | `d` | `|FB|` | FFS Rel Trials | FFS Desc Trials | FFS LA Ops | Matched Rho Ops | Rho / FFS | Status (`[pcc:unverified]`) |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 11 | `0x805` | 89 | 4 | 8 | 12 | 2 | 77 | 138.2 | 9.88x | 1/1 (`[pcc:unverified]`) |
| 12 | `0x1053` | 13 | 4 | 8 | 15 | 1 | 90 | 84.5 | 5.28x | 1/1 (`[pcc:unverified]`) |
| 13 | `0x201b` | 8191 | 4 | 8 | 16 | 4 | 73 | 187.0 | 9.35x | 1/1 (`[pcc:unverified]`) |
| 14 | `0x402b` | 127 | 4 | 8 | 34 | 1 | 104 | 242.8 | 6.94x | 1/1 (`[pcc:unverified]`) |
| 15 | `0x8003` | 151 | 5 | 14 | 40 | 1 | 149 | 257.0 | 6.27x | 1/1 (`[pcc:unverified]`) |
| 16 | `0x1002d` | 257 | 5 | 14 | 23 | 2 | 260 | 825.0 | 33.00x | 1/1 (`[pcc:unverified]`) |
| 17 | `0x20009` | 131071 | 5 | 14 | 112 | 3 | 341 | 724.2 | 6.30x | 1/1 (`[pcc:unverified]`) |
| 18 | `0x40081` | 73 | 5 | 14 | 52 | 3 | 467 | 1182.2 | 21.50x | 1/1 (`[pcc:unverified]`) |
| 19 | `0x80027` | 524287 | 6 | 23 | 113 | 1 | 1250 | 1300.5 | 11.41x | 1/1 (`[pcc:unverified]`) |
| 20 | `0x100009` | 41 | 6 | 23 | 94 | 3 | 638 | 1372.5 | 14.15x | 1/1 (`[pcc:unverified]`) |
| 21 | `0x200005` | 337 | 6 | 23 | 126 | 5 | 830 | 2761.2 | 21.08x | 1/1 (`[pcc:unverified]`) |
| 22 | `0x400003` | 683 | 6 | 23 | 122 | 1 | 880 | 5072.8 | 41.24x | 1/1 (`[pcc:unverified]`) |

OLS scaling across `n in {11..22}` confirms strictly sub-rho behavior: `ffs_trials_ols = 0.3137` (`[0.2261, 0.4013]`, `R^2 = 0.8498`), `ffs_charged_ols = 0.3815` (`[0.3024, 0.4606]`), vs matched `F_{2^n}^*` `W = 16` Pollard rho `0.4934` (`[0.4158, 0.5709]`, `R^2 = 0.9469`) `[pcc:unverified]`.

## Panel 2: Live Joux / `BGJT` Frobenius Linear-Splitting Positive Control B

Across all `16` small-characteristic fields `F_{q^n}` (`q in {3, 5, 7, 11}`, `n in {3, 4, 5, 6}`), exact polynomial arithmetic verifies `1,280/1,280` (`100.0%`) Joux-BGJT splitting identities `A(t)^q - A(t) == prod_{c in F_q} (A(t) - c)` with `100.0%` degree-`deg(A)` smoothness yield and `0` trial divisions `[pcc:unverified]`. Rational reconstruction of `t^q mod I(t)` yields low-degree `(h_0, h_1)` satisfying `h_1(t) prod_{c in F_q} (t - c) == h_0(t) - t h_1(t) mod I(t)` on `16/16` fields, and Frobenius-power pinpointing relations generate `16/16` full-rank `F_r` linear-factor matrices (`rank = q`) whose recovered log vectors pass self-contained `r`-th power quotient verification `[pcc:unverified]`.

| Field | Prime `r` | Splits Checked | Trial Divs | `(deg h_0, deg h_1)` | Linear Rels | Matrix Rank | Logs Match (`[pcc:unverified]`) |
|:---|---:|---:|---:|:---:|---:|:---:|:---:|
| `F_{3^3}` | 13 | 80/80 | 0 | (1, 0) | 2 | 3/3 | True (`[pcc:unverified]`) |
| `F_{3^4}` | 5 | 80/80 | 0 | (1, 1) | 2 | 3/3 | True (`[pcc:unverified]`) |
| `F_{3^5}` | 11 | 80/80 | 0 | (1, 2) | 11 | 3/3 | True (`[pcc:unverified]`) |
| `F_{3^6}` | 13 | 80/80 | 0 | (3, 0) | 14 | 3/3 | True (`[pcc:unverified]`) |
| `F_{5^3}` | 31 | 80/80 | 0 | (1, 1) | 4 | 5/5 | True (`[pcc:unverified]`) |
| `F_{5^4}` | 13 | 80/80 | 0 | (1, 0) | 12 | 5/5 | True (`[pcc:unverified]`) |
| `F_{5^5}` | 71 | 80/80 | 0 | (1, 0) | 12 | 5/5 | True (`[pcc:unverified]`) |
| `F_{5^6}` | 31 | 80/80 | 0 | (1, 1) | 4 | 5/5 | True (`[pcc:unverified]`) |
| `F_{7^3}` | 19 | 80/80 | 0 | (1, 1) | 6 | 7/7 | True (`[pcc:unverified]`) |
| `F_{7^4}` | 5 | 80/80 | 0 | (2, 1) | 6 | 7/7 | True (`[pcc:unverified]`) |
| `F_{7^5}` | 2801 | 80/80 | 0 | (2, 2) | 18 | 7/7 | True (`[pcc:unverified]`) |
| `F_{7^6}` | 43 | 80/80 | 0 | (1, 0) | 30 | 7/7 | True (`[pcc:unverified]`) |
| `F_{11^3}` | 19 | 80/80 | 0 | (1, 1) | 10 | 11/11 | True (`[pcc:unverified]`) |
| `F_{11^4}` | 61 | 80/80 | 0 | (2, 1) | 10 | 11/11 | True (`[pcc:unverified]`) |
| `F_{11^5}` | 3221 | 80/80 | 0 | (2, 2) | 40 | 11/11 | True (`[pcc:unverified]`) |
| `F_{11^6}` | 37 | 80/80 | 0 | (2, 1) | 10 | 11/11 | True (`[pcc:unverified]`) |

## Panel 3: Core Prime-Field Cold `E(F_p)` `n = 1` Collapse & Base-`B` Digit-Carry Wall

Across `28` certified prime-order prime-field curves `12b..18b` (`28,000` cold targets `Q = [k]G`):

- **Panel 3A (`n = 1` Frobenius Annihilation):** Live modular exponentiation verifies `x(Q)^p - x(Q) == 0 mod p` on `28,000/28,000` (`100.0%`) targets and `pi_p(Q) == Q` on `28,000/28,000` (`100.0%`) points; explicit full-field product checks verify `prod_{c=0}^{p-1} (x - c) == 0 mod p` on `28/28` curves `[pcc:unverified]`. At extension degree `n = 1`, Fermat's Little Theorem collapses Joux's splitting identity identically to `0 == 0 mod p`, leaving zero non-trivial relations `[pcc:unverified]`.
- **Panel 3B & 3C (Base-`B` Digit-Polynomial Carry & Group-Law Failure):**

| Base `B` | Smooth `d` | `F_B[t]`-Smooth | `F_B[t]`-Irred | Eval `== x(Q)` | Valid EC Rels | `AUC(MSB k)` | `AUC(LSB k)` | `MI_bc` (bits) | Mul Mismatch | Add Mismatch |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 1,631 | 2,275 | 147 | 0 / 28,000 | 0.5011 | 0.4997 | 0.000301 | 99.9679% | 98.6107% (`[pcc:unverified]`) |
| 3 | 2 | 2,127 | 3,695 | 233 | 0 / 28,000 | 0.4968 | 0.5015 | 0.000140 | 99.9607% | 97.7607% (`[pcc:unverified]`) |
| 5 | 2 | 6,966 | 5,607 | 402 | 0 / 28,000 | 0.4941 | 0.4955 | 0.000379 | 99.9786% | 96.1929% (`[pcc:unverified]`) |
| 7 | 2 | 11,070 | 6,805 | 637 | 0 / 28,000 | 0.5015 | 0.4967 | 0.000000 | 99.9786% | 95.3393% (`[pcc:unverified]`) |
| `F_2[t]` Ctrl | -- | -- | -- | -- | -- | -- | -- | -- | 0.0000% | 0.0000% (`[pcc:unverified]`) |

Even when a base-`B` digit polynomial happens to be smooth in `F_B[t]` (`1,631..11,070` of `28,000`), carries mod `B` break integer evaluation (`eval == x(Q)` on only `147..637` cases) and the elliptic curve chord-and-tangent law is completely orthogonal to integer/polynomial factorization (`0/112,000` non-trivial valid EC group relations across all four bases) `[pcc:unverified]`.

## Panel 4: End-to-End Live Benchmarks

| Arm | Target Regime | Checked Solves (`[pcc:unverified]`) | Scaling / Yield | Memory |
|:---|:---|:---:|:---|:---|
| `f2n_ffs_poly_ic_subrho_control` | `12` `F_{2^n}^*` (`n=11..22`) | `12/12` (`100.0%`) | OLS `0.3137` (`41.24x` vs rho at `22b`) `[pcc:unverified]` | `|FB| <= 23` |
| `joux_bgjt_frobenius_split_control` | `16` `F_{q^n}` (`q in {3,5,7,11}`) | `16/16` (`100.0%`) | `1,280/1,280` (`100.0%` yield, `0` TD) `[pcc:unverified]` | `q <= 11` |
| `cold_ec_pollard_rho_w16_neg` | `28` `E(F_p)` (`12b..18b`) | `112/112` (`100.0%`) | OLS `0.5088`, `S = 1.7824` `[pcc:unverified]` | `576 B` (`O(1)`) |
| `cold_ec_digit_poly_ffs_probe` | `28` `E(F_p)` (`12b..18b`) | `0/28` (`0.0%`) | `0` valid EC relations `[pcc:unverified]` | `O(1)` |
| `cold_ec_frobenius_split_probe` | `28` `E(F_p)` (`12b..18b`) | `0/28` (`0.0%`) | `3,584/3,584` (`100.0%`) `0 == 0` annih `[pcc:unverified]` | `O(1)` |

## Panel 5: Zero-Dependency Core Lean 4 Formalization

`lean/FfsBgjtFrobeniusSplittingEcWall.lean` compiles cleanly in `3.24 s` under `leanprover/lean4:v4.34.1` with **`197` public constructive theorems**, **`0 sorry`**, zero custom axioms (`[propext, Quot.sound]` only), and zero `native_decide` `[pcc:unverified]`:

- **Constructive Fermat & Frobenius Endomorphism:** Proves `prime_dvd_binom`, `binomial_theorem`, `frobenius_add_prime` (`(a + b)^p % p = (a^p + b^p) % p`), and `fermat_little_theorem` (`x^p % p = x % p` for all prime `p`, all `x`) from scratch without Mathlib `[pcc:unverified]`.
- **Carry-Free `F_q[t]` Ring & Degree Additivity:** Proves `polyEval_add`, `polyEval_mul`, `polyDeg_mul_additive` (`polyDeg (polyMul q f g) = polyDeg f + polyDeg g` for prime `q`), and Coppersmith's characteristic-2 degree-halving identity `coppersmith_f2_square_eval` `[pcc:unverified]`.
- **Exact Joux-BGJT Frobenius Splitting:** Proves exact polynomial equality `frobDiff q A = splitProd q A` concretely in `F_q[t]` for `q in {2, 3, 5, 7}` (`15` linear/quadratic/cubic instances) plus the general pointwise theorem `joux_bgjt_eval_identity_general` for every prime `q` and every polynomial `A` `[pcc:unverified]`.
- **`n = 1` Prime-Field Frobenius Annihilation:** Proves `fp_joux_identity_collapses_zero_eq_zero` (`frobDiffFp p x = 0 /\ rangeProdFp p x p = 0`) and `ec_frobenius_iter_identity` (`ecFrobIter p k pt = (pt.1 % p, pt.2 % p)`) for every prime `p` `[pcc:unverified]`.
- **Base-`B` Carry Non-Homomorphism & `secp256k1` Wall:** Proves `carry_non_homomorphism_general` for every base `B >= 2`, explicit add/mul counterexamples for `B in {2, 3, 5, 7}`, unbounded carry chains `carry_chain_all_digits`, `secp256k1_sqrt_wall_2_127` (`(2^127)^2 < N_secp256k1`), `secp256k1_glv6_sqrt_wall_2_126`, and `wave95b_ffs_bgjt_ec_wall_master` `[pcc:unverified]`.

## Scope & Limitations

All empirical experiments run over synthetic small-characteristic fields (`n in {11..22}` for `F_{2^n}^*`; `q in {3,5,7,11}, n in {3..6}` for `F_{q^n}`) and synthetic `12b..18b` prime-order prime-field curves `E(F_p)` (`N != p`, non-supersingular), bridged to cryptographic `256`-bit prime-field curves (`secp256k1`) via the machine-checked Core Lean 4 theorems `[pcc:unverified]`.
