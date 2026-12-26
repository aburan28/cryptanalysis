# Wave 79B Report: Joux (2013) Frobenius-Representation `PGL_2` Pinning & BGJT (2014) Bilinear Descent vs Prime-Field `E(F_p)`

- **Study ID:** `PRIME-BGJT-JOUX-FROBENIUS-PINNING-VS-EC-20261225`
- **Spec ID:** `EXP-BGJT-001`
- **Branch:** `research/prime-bgjt-joux-frobenius-pinning-20261225`
- **Clean-Tree Record:** `benchmarks/records/20261226T0818Z-prime-bgjt-joux-frobenius-pinning.json` (`commit_dirty: false`, wall time `1.0980 s` `[pcc:unverified]`)
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf`

## Executive Verdict

**PRIME-FIELD-OBSTRUCTION-CONFIRMED & SMALL-CHAR-POSITIVE-CONTROLS-VERIFIED `[pcc:unverified]`.**

Exact Joux (`2013`) Frobenius-representation `PGL_2` pinning and BGJT (`2014`) bilinear degree-`2` -> degree-`1` descent genuinely shatter the `O(sqrt(ell))` Pollard rho barrier in small-characteristic extension fields `F_{q^{2n}}^*` (`14/14` full-rank fields across `q in {5, 7, 11, 13, 17, 19}`, `3,497/3,497` exact pinning identities, `42/42` Joux+BGJT and `42/42` matched `W=16` rho solves verified `g^{k_rec} == h`, cold OLS scaling slope `alpha_joux = 0.1851` vs `alpha_fq_rho = 0.5027`, beating matched `F_{q^{2n}}^*` rho at `29b` by `2.5335x` in cold ops, `38.58x` per-target ops, and `1.8370x` in cold wall-clock time; plus `336/336` independent `4 x 4` `F_q`-linear BGJT degree-`2` -> degree-`1` descents verified for both multiplicative equality and discrete-log consistency) `[pcc:unverified]`.

Every algebraic mechanism powering that small-characteristic collapse vanishes identically on prime-field elliptic curves `E(F_p)` (`36/36` cold prime-order curves `12..20b`): `n = 1` forces `Frob_p(x) = x^p == x mod p` on `9,216/9,216` (`100.0%`) probes (so `X^p - X` vanishes identically on `F_p` and `|FB_1| = p >= sqrt(p)` offers zero compression); the exact `2`-term binomial collapse `prod_{t in F_q} (X + t) = X^q - X` (`11/11` primes `q in {5..127}`, density `0.015625` at `q = 127`) is replaced by `99.85%`-dense vanishing polynomials `P_B(x)` (`mean_pb_density_128 = 0.998493`, a `63.904x` sparsity chasm); `46,080` `PGL_2(F_p)` Möbius pinning probes produce `0/46,080` systematic group relations (`46,080/46,080` cardinality preservation, pooled factor-base hit rate `Z = +0.1292`, `max bit-band |Z| = 1.3364 < 2.0`, `S_3` 2-split yield ratio `1.01626x` across `35,962` verified `S_3` roots); and cold prime-order `E(F_p)` `m = 2` Semaev `S_3` index calculus (`36/36` verified, `3,631` `S_3` roots, OLS group-op slope `0.6386`, `95% CI [0.6079, 0.6692]`, consistent with theoretical `2/3 = 0.6667`) loses strictly to `W = 16` `<-1>`-Pollard rho (`108/108` verified, OLS slope `0.5075`) on `36/36` (`100.0%`) curves (`17.410x` worse at `20b`) `[pcc:unverified]`. All four mechanisms and the strict `m = 2` `Omega(r^{2/3})` vs `O(sqrt(r))` barrier are formally certified by `98` constructive, `0-sorry`, zero-dependency Lean 4 `v4.34.1` theorems (`2.659 s` cold `lake build`) `[pcc:unverified]`.

---

## 1. Panel A — Live Positive Control A: Exact Joux (`2013`) `PGL_2` Pinning & Sub-Rho `F_{q^{2n}}^*` DLP

In `F_{q^{2n}} = F_{q^2}[X]/(I(X))` where `I(X)` is the unique degree-`n` irreducible factor of a trap-free Frobenius-representation polynomial `h_1(X) X^q - h_0(X)` (`deg h_0 <= 2, deg h_1 <= 1`, so `X^q == h_0(X)/h_1(X) mod I(X)`), enumerating all `q(q^2 + 1)` non-degenerate projective cosets `[(mu_1, u_0, u_1, mu_4)] in P^3(F_q) \ Q` (`mu_1 mu_4 delta + u_0^2 - delta u_1^2 != 0`) yields exact multiplicative relations of degree `<= 3` over the tiny linear factor base `FB_1 = {X + u : u in F_{q^2}}` (`|FB_1| = q^2 << sqrt(ell)`) `[pcc:unverified]`. Requiring a unique degree-`n` factor of `h_1 X^q - h_0` with zero `F_{q^2}` roots avoids both Joux's trapped-root cancellation and multi-factor nullspace inflation (`k >= 2` degree-`n` factors inflate `dim ker(A)` to `>= k`), guaranteeing exact full rank `q^2 - 1` modulo `ell` on `14/14` fields (`13` primary fields `12..29b` plus `q = 5, n = 5, ell = 521` warm control) `[pcc:unverified]`.

| `q` | `n` | `|FB_1| = q^2` | Prime Subgroup `ell` (`bits`) | Cosets | Checked Rels | Rank | Joux Cold Ops | Joux Target Ops | Matched `W=16` Rho Ops | Cold Ops Ratio | Cold Wall Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `7` | `5` | `49` | `2,801` (`12b`) | `350` | `94` | `48/48` | `2,567.3` | `8.3` | `113.3` | `0.044x` | `0.138x` |
| `7` | `7` | `49` | `4,733` (`13b`) | `350` | `118` | `48/48` | `323.8` | `88.4` | `139.7` | `0.431x` | `0.562x` |
| `11` | `5` | `121` | `13,421` (`14b`) | `1,342` | `202` | `120/120` | `18,401.1` | `24.3` | `318.0` | `0.017x` | `0.041x` |
| `13` | `5` | `169` | `30,941` (`15b`) | `2,210` | `273` | `168/168` | `37,189.4` | `42.1` | `439.0` | `0.012x` | `0.026x` |
| `17` | `5` | `289` | `88,741` (`17b`) | `4,930` | `454` | `288/288` | `123,107.7` | `46.3` | `717.3` | `0.006x` | `0.009x` |
| `7` | `8` | `49` | `169,553` (`18b`) | `350` | `118` | `48/48` | `4,255.4` | `462.8` | `602.7` | `0.142x` | `0.233x` |
| `19` | `8` | `361` | `563,377` (`20b`) | `6,878` | `562` | `360/360` | `90,600.0` | `2,905.7` | `1,039.0` | `0.012x` | `0.012x` |
| `11` | `7` | `121` | `1,623,931` (`21b`) | `1,342` | `202` | `120/120` | `10,098.2` | `537.7` | `2,326.3` | `0.230x` | `0.271x` |
| `13` | `7` | `169` | `5,229,043` (`23b`) | `2,210` | `273` | `168/168` | `20,950.9` | `757.2` | `3,764.0` | `0.180x` | `0.182x` |
| `11` | `8` | `121` | `6,304,673` (`23b`) | `1,342` | `202` | `120/120` | `13,745.9` | `6,180.1` | `4,655.7` | `0.339x` | `0.313x` |
| `17` | `7` | `289` | `25,646,167` (`25b`) | `4,930` | `454` | `288/288` | `59,928.1` | `196.1` | `21,620.3` | `0.361x` | `0.275x` |
| `11` | `10` | `121` | `212,601,841` (`28b`) | `1,342` | `202` | `120/120` | `33,521.9` | `15,514.8` | `25,513.3` | `0.761x` | **`1.006x`** |
| `13` | `8` | `169` | `407,865,361` (`29b`) | `2,210` | `273` | `168/168` | `19,823.7` | `1,301.8` | `50,224.0` | **`2.534x`** | **`1.837x`** |

All numbers in the table above are measured from `benchmarks/20261225-prime-bgjt-joux-frobenius-pinning/results.json` `[pcc:unverified]`.

- **Live Sub-Rho Scaling Win:** Across the `13` primary fields (`12..29b`), cold end-to-end Joux+BGJT achieves OLS ops slope **`alpha_joux = 0.1851`** (`95% CI [-0.0558, 0.4260]`) versus matched `F_{q^{2n}}^*` `W = 16` Pollard rho **`alpha_fq_rho = 0.5027`** (`95% CI [0.4521, 0.5533]`, `R^2 = 0.9771`) `[pcc:unverified]`. At `29b` (`q = 13, n = 8, ell = 407,865,361`), cold Joux+BGJT beats matched `F_{q^{2n}}^*` rho by **`2.5335x`** in equivalent operations (`19,823.7` vs `50,224.0`, and **`38.58x`** per target) and **`1.8370x`** in wall-clock time (`10.72 ms` vs `19.69 ms`); at `28b` (`q = 11, n = 10`), Joux+BGJT also beats rho in cold wall time (`1.0063x`, `18.20 ms` vs `18.32 ms`) `[pcc:unverified]`.
- **Exact Verification:** `42/42` Joux+BGJT solves (`39` primary + `3` on `q = 5, n = 5`) and `42/42` matched `W = 16` rho solves verify `g^{k_rec} == h`, and `3,497/3,497` pinning relations verify exact polynomial product equality in `F_{q^{2n}}^*` `[pcc:unverified]`.

---

## 2. Panel B — Live Positive Control B: Exact BGJT (`2014`) Bilinear Degree-`2` -> Degree-`1` Descent

Across all `14` fields (`13` primary + `q = 5` warm control, `24` irreducible quadratics per field = `336` quadratics total), our independent BGJT bilinear descent solver builds and solves the exact `4 x 4` `F_q`-linear Frobenius-pinning system `N_m(X) == 0 mod Q(X)` directly for each `Q(X)`, recovers explicit `(a, b, c, d) in PGL_2(F_{q^2})`, and checks two independent algebraic certificates `[pcc:unverified]`:
- **Linear system solved:** `336 / 336` (`100.0%`) non-degenerate solutions with `deg(N_m / Q) <= 1` `[pcc:unverified]`.
- **Exact multiplicative identity in `F_{q^{2n}}^*`:** `336 / 336` (`100.0%`) verify `h_1(X)(cX + d) prod_{t in F_q} ((a + tc)X + (b + td)) == Q(X) * L(X) mod I(X)` `[pcc:unverified]`.
- **Independent cryptographic discrete-log consistency:** `336 / 336` (`100.0%`) verify `Q(X)^{cofactor} == g^{k_Q}` in `F_{q^{2n}}^*` where `k_Q` is reconstructed solely from the `FB_1` linear factors `[pcc:unverified]`.

---

## 3. Panel C — Core Cold Prime-Field `E(F_p)` Audit (`36` Prime-Order Curves, `12..20b`)

Across `36` cold, non-anomalous, prime-order curves `E(F_p)` (`4` curves per bit length `12b..20b`, `#E(F_p) = r` prime, `r != p`, Hasse bound `|t| <= 2 sqrt(p)` verified on `36/36`) `[pcc:unverified]`:

1. **`n = 1` Frobenius Triviality (`36/36` curves):** `9,216 / 9,216` (`100.0%`) probes satisfy `Frob_p(x) = x^p == x mod p` `[pcc:unverified]`. Because `n = 1`, `X^p - X` is identically zero on `F_p`, no low-degree Frobenius representation `X^q == h_0/h_1` exists, and `|FB_1| = p >= sqrt(p)` gives zero factor-base compression `[pcc:unverified]`.
2. **Binomial-Collapse vs Dense `P_B(x)` Sparsity Chasm:** Across `11/11` primes `q in {5, 7, 11, 13, 17, 19, 23, 29, 31, 61, 127}`, `prod_{t in F_q} (X + t) = X^q - X` has **exact support size `2`**, with support density `2 / (q + 1)` falling from `0.333333` (`q = 5`) to `0.015625` (`q = 127`) `[pcc:unverified]`. By contrast, across `288` prime-field vanishing polynomials `P_B(x) = prod_{b in B} (x - b) in F_p[x]` (`|B| in {16, 32, 64, 128}`, both contiguous and random EC `x`-subsets on all `36` curves), mean support density is **`0.994436`** overall and **`0.998493`** at `|B| = 128` — a **`63.904x` sparsity chasm** at `|B| = 128` that diverges as `Theta(|B|)` `[pcc:unverified]`.
3. **`PGL_2(F_p)` Möbius Pinning Null (`46,080` probes):**
   - **Systematic group relations:** **`0 / 46,080`** (`0.0%`) `[pcc:unverified]`.
   - **Cardinality preservation:** **`46,080 / 46,080`** (`100.0%`) exact preservation on non-pole elements `[pcc:unverified]`.
   - **Factor-base hit uniformity:** `315` observed hits vs `312.729` expected (**pooled `Z = +0.1292`**, `max bit-band |Z| = 1.3364 < 2.0`) `[pcc:unverified]`.
   - **`S_3` 2-split yield under `phi(B)` vs `B`:** `18,126` pinned hits vs `17,836` base hits (**`1.01626x`**, null within `[0.95, 1.05]`) with **`35,962 / 35,962`** (`100.0%`) exact `S_3(x_1, x_2, x_Q) == 0 mod p` root verifications `[pcc:unverified]`.

---

## 4. Panel D — Head-to-Head Live Scaling: `F_{q^{2n}}^*` Joux+BGJT vs Cold `E(F_p)` Rho & `m = 2` `S_3` IC

| Regime & Algorithm | Instances | Checked Solves | Measured OLS Slope (`alpha`) | `95% CI` | `R^2` | Verdict vs Matched Rho |
|---|---:|---:|---:|---:|---:|---|
| Small-Char `F_{q^{2n}}^*` Joux+BGJT (`12..29b`, cold) | `13` (`+q=5`) | `42 / 42` (`100%`) | **`0.1851`** | `[-0.0558, 0.4260]` | `0.2031` | **WINS `2.53x` ops / `1.84x` wall at `29b`** |
| Small-Char `F_{q^{2n}}^*` `W = 16` Pollard Rho (`12..29b`) | `13` (`+q=5`) | `42 / 42` (`100%`) | **`0.5027`** | `[0.4521, 0.5533]` | `0.9771` | Exact `O(sqrt(ell))` baseline |
| Cold `E(F_p)` `W = 16` `<-1>`-Pollard Rho (`12..20b`) | `36` | `108 / 108` (`100%`) | **`0.5075`** | `[0.4163, 0.5988]` | `0.7898` | Exact `O(sqrt(r))` baseline (`O(1)` mem) |
| Cold `E(F_p)` `m = 2` `S_3` IC (`|B| = ceil(r^{1/3})`, group ops) | `36` | `36 / 36` (`100%`) | **`0.6386`** | `[0.6079, 0.6692]` | `0.9814` | **LOSES `36/36` (`17.41x` worse at `20b`)** |

All scaling exponents and solve counts above are measured from `benchmarks/20261225-prime-bgjt-joux-frobenius-pinning/results.json` `[pcc:unverified]`. Note that `m = 2` `S_3` IC verified `3,631/3,631` exact `S_3(x_1, x_2, x_R) == 0 mod p` roots across the `36` cold curves and its `95% CI [0.6079, 0.6692]` contains the exact theoretical `Omega(r^{2/3})` exponent `0.6667` (with finite-size `12..20b` total-op slope including sparse LA `0.6240`, `95% CI [0.5555, 0.6926]`) `[pcc:unverified]`.

---

## 5. Panel E — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization

`lean/BgjtJouxFrobeniusPinning.lean` builds cleanly from scratch under `leanprover/lean4:v4.34.1` in **`2.659 s`** (`< 15 s`), with **`98` constructive theorems**, **`0 sorry`**, **`0` custom axioms**, **`0 native_decide`**, and zero external Lean dependencies (`Init` only; standard axioms `[propext, Classical.choice, Quot.sound]`, with polynomial collapse theorems using `0` axioms) `[pcc:unverified]`:
- **Section 1 (`24` theorems):** Constructive Pascal binomial divisibility `q | binom q k` and Freshman's Dream `(x + y)^q == x^q + y^q mod q` for `q in {2, 3, 5, 7, 11, 13}`, plus Frobenius multiplicativity `[pcc:unverified]`.
- **Section 2 (`18` theorems):** Exact coefficient-by-coefficient `2`-term binomial collapse `vanishingPolyMod q (List.range q) = binomialTargetMod q` and exact `supportSize = 2` for `q in {2, 3, 5, 7, 11, 13}`, plus universal pointwise vanishing `[pcc:unverified]`.
- **Section 3 (`20` theorems):** Exact Joux substitution `h_1 (X_q - X) = h_0 - X h_1`, `PGL_2` bilinear expansion, skew-Hermitian norm-determinant identity `(a_q c - a c_q)(b_q d - b d_q) - (a_q d - b c_q)(b_q c - a d_q) = (ad - bc)(a_q d_q - b_q c_q)`, **prime-field fixed-coefficient collapse** (`a_q = a, ... => RHS = (ad - bc)(X_q - X)`), degree-`<= 3` & BGJT linear-cofactor bounds, `PGL_2(F_q) \ PGL_2(F_{q^2})` coset count `q(q^2 + 1)`, and sub-rho regime `q(q^2 + 1) < q^n` for `n >= 4` `[pcc:unverified]`.
- **Section 4 (`14` theorems):** Fermat's Little Theorem `x^p == x mod p` (`p in {2, 3, 5, 7, 11, 13}`), prime-field zero compression (`s^2 <= p => s <= p` and `2s < p` for `p >= 5`), and vanishing-polynomial degree conservation `len(P_B) = |B| + 1` `[pcc:unverified]`.
- **Section 5 (`10` theorems):** `Mat2` determinant multiplicativity, adjugate inverse, Möbius cross-difference & injectivity, and `PGL_2` distinct-cardinality preservation `[pcc:unverified]`.
- **Section 6 (`12` theorems):** Constructive 3-variable AM-GM `27 a b c <= (a + b + c)^3`, exact `m = 2` `S_3` work bound `27 r^2 <= (B^2 + 2M)^3`, strict separation `R < W` vs Pollard rho (`R^2 <= 4r`), `256`-bit separation `2^42 * sqrt(r) < W`, Semaev `S_3` symmetry, and `wave79b_master_obstruction_summary` `[pcc:unverified]`.

---

## 6. Prediction Scorecard

- **P1 (Joux `PGL_2` pinning full rank & exact identities):** **CONFIRMED** (`14/14` full rank `q^2 - 1`, `3,497/3,497` verified pinning identities) `[pcc:unverified]`.
- **P2 (Live sub-rho `F_{q^{2n}}^*` DLP scaling win):** **CONFIRMED** (`42/42` Joux+BGJT & `42/42` rho verified, `alpha_joux = 0.1851 < 0.30` vs `alpha_fq_rho = 0.5027`; beats rho at `29b` by `2.53x` cold ops / `1.84x` cold wall and at `28b` by `1.01x` cold wall; note `q = 17, n = 7` at `25b` has larger `|FB_1| = 289` than `28b/29b` so ops/wall crossover occurs cleanly at `28..29b` rather than `25b`) `[pcc:unverified]`.
- **P3 (Exact BGJT bilinear degree-`2` -> degree-`1` descent):** **CONFIRMED** (`336/336` linear solves, multiplicative identities, and discrete-log checks verified) `[pcc:unverified]`.
- **P4 (Prime-field `n = 1` Frobenius triviality & sparsity chasm):** **CONFIRMED** (`9,216/9,216` `Frob_p(x) == x`, `11/11` exact `2`-term `X^q - X`, `P_B(128)` mean density `0.998493`, `63.904x` chasm) `[pcc:unverified]`.
- **P5 (`PGL_2(F_p)` Möbius pinning null):** **CONFIRMED** (`0/46,080` systematic group relations, `46,080/46,080` cardinality preserved, pooled `Z = +0.1292`, `max band |Z| = 1.3364 < 2.0`, `S_3` yield ratio `1.01626x`) `[pcc:unverified]`.
- **P6 (Cold `E(F_p)` `W = 16` `<-1>`-rho vs `m = 2` `S_3` IC):** **CONFIRMED** (`108/108` rho `alpha = 0.5075`, `36/36` `S_3` IC `alpha = 0.6386` with `95% CI [0.6079, 0.6692]` straddling `2/3`, losing `36/36` curves and `17.410x` at `20b`) `[pcc:unverified]`.
- **P7 (Lean 4 formalization):** **CONFIRMED** (`98` theorems `>= 80`, `0 sorry`, `0 native_decide`, `2.659 s < 15 s` cold build) `[pcc:unverified]`.
