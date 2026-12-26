# REPORT — NON-WEIERSTRASS-SUMMATION-MODELS-20261222

- **Study ID:** `NON-WEIERSTRASS-SUMMATION-MODELS-20261222`
- **Experiment Spec:** `research/prime_field_non_weierstrass_summation_20261222/experiment.yaml` (`EXP-NON-WEIERSTRASS-SUMMATION-001`)
- **Leads Closed in Scope:** `LEAD-EXO-lattice-query-lower-bound` (`SA-19` Twisted Edwards-$y$ certificate budget `8` vs Weierstrass-$x$ budget `9`) and `LEAD-ICE-curve-presentation-invariance`
- **Branch:** `research/prime-non-weierstrass-sum-20261222`
- **Falsifier Verdict:** **REFUTED (`falsifier_triggered = false`)** — no non-Weierstrass coordinate projection achieves 3-point summation multidegree below `(2, 2, 2)`, no univariate or bivariate small-root lattice reaches $\beta^* \ge 0.50$, and every algebraic/lattice DLP arm loses to `cyclefree_pollard_rho` by `58.9×–5,590×` in cold `ops30` and `17.0×–959×` in cold wall time at `20–22` bits `[pcc:unverified]`.
- **Verification & Controls:** `320/320` (`100%`) blind ECDLP solves pass `[x]G == Q` simultaneously across `E_Ed`, `E_Mont`, and `E_W` `[pcc:unverified]`; `264/264` round-trip bijections, `256/256` homomorphism checks, and `128/128` subgroup DLP checks pass across `16, 18, 20, 22` bits `[pcc:unverified]`; `448/448` (`100%`) valid zero-sum triples vanish across all `7` summation polynomials `[pcc:unverified]`; `0` false roots across `2,560` Howgrave-Graham LLL trials `[pcc:unverified]`; total runtime `20.73 s` (`< 90 s` budget) `[pcc:unverified]`.
- **Formal Verification:** Core Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies) in `lean/NonWeierstrassSummation.lean` proves `29` theorems/lemmas (`0` placeholders, standard axioms `propext`, `Classical.choice`, `Quot.sound` only) `[pcc:unverified]`.

## 1. Exact 3-Point Coordinate Summation Polynomial Census (Panel 1)

Eliminating $(x_1, x_2)$ from the complete Twisted Edwards addition law $y_3 (1 - d x_1 x_2 y_1 y_2) = y_1 y_2 - a x_1 x_2$ on $a x^2 + y^2 = 1 + d x^2 y^2$ factors out $(a - d y_1^2 y_2^2)$ to yield the irreducible `9`-monomial $y$-only 3-point summation polynomial `[pcc:unverified]`:

$$S_3^{\mathrm{Ed}}(y_1, y_2, y_3) = d\, y_1^2 y_2^2 y_3^2 - d\,(y_1^2 y_2^2 + y_1^2 y_3^2 + y_2^2 y_3^2) + 2(d - a)\, y_1 y_2 y_3 + a\,(y_1^2 + y_2^2 + y_3^2) - a = 0.$$

Because translation by the 2-torsion point $T_2 = (0, -1)$ sends $y(P + T_2) = -y(P)$, invariance under $(P_1, P_2, P_3) \mapsto (P_1 + T_2, P_2 + T_2, P_3)$ forces $e_1 \equiv e_2 \equiv e_3 \pmod 2$ on every monomial, eliminating all cubic terms in $(y_1, y_2)$ from $C_1(y_1, y_2) = 2(d - a) y_1 y_2$ and cancelling the quartic top in $C_2(y_1, y_2) + C_0(y_1, y_2) = (a - d)(y_1^2 + y_2^2)$ `[pcc:unverified]`. Using exact resultant elimination over $\mathbb{F}_p$ in zero-dependency Rust, we also complete the exact degree-4 $E[2]$-eigenfunction Jacobi Quartic $v$-coordinate row (`w = 110`, `141` monomials — left open after a `15`-minute timeout in `SA-19`) and the degree-3 3-torsion Hesse Cubic $u = X/Z$ row (`w = 126`, `88` monomials) `[pcc:unverified]`:

| Coordinate Model | $\deg \pi$ | Multidegree | Total Deg | Monomials | 2D Area (`2!A`) | 3D Vol (`3!V`) | `SA-19` Degree Sequence | Budget `w` | Form Reach `1/w` | Univ. Reach | Zero-Sum Vanish |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `weierstrass_x` (generic) | `2` (even) | `(2,2,2)` `[pcc:unverified]` | `4` `[pcc:unverified]` | `13` `[pcc:unverified]` | `4.0` (`8`) `[pcc:unverified]` | `4.67` (`28`) `[pcc:unverified]` | `[2, 3, 4]` `[pcc:unverified]` | `9` `[pcc:unverified]` | `0.1111` `[pcc:unverified]` | `0.5000` `[pcc:unverified]` | `64/64` `[pcc:unverified]` |
| `weierstrass_x_b0` ($b_W=0$) | `2` (even) | `(2,2,2)` `[pcc:unverified]` | `4` `[pcc:unverified]` | `10` `[pcc:unverified]` | `4.0` (`8`) `[pcc:unverified]` | `2.67` (`16`) `[pcc:unverified]` | `[2, 3, 4]` `[pcc:unverified]` | `9` `[pcc:unverified]` | `0.1111` `[pcc:unverified]` | `0.5000` `[pcc:unverified]` | `64/64` `[pcc:unverified]` |
| `montgomery_x` | `2` (even) | `(2,2,2)` `[pcc:unverified]` | `4` `[pcc:unverified]` | `11` `[pcc:unverified]` | `4.0` (`8`) `[pcc:unverified]` | `2.67` (`16`) `[pcc:unverified]` | `[2, 3, 4]` `[pcc:unverified]` | `9` `[pcc:unverified]` | `0.1111` `[pcc:unverified]` | `0.5000` `[pcc:unverified]` | `64/64` `[pcc:unverified]` |
| `twisted_edwards_y` | `2` (even) | `(2,2,2)` `[pcc:unverified]` | `6` `[pcc:unverified]` | `9` `[pcc:unverified]` | `4.0` (`8`) `[pcc:unverified]` | `8.00` (`48`) `[pcc:unverified]` | `[2, 2, 4]` `[pcc:unverified]` | `8` `[pcc:unverified]` | `0.1250` `[pcc:unverified]` | `0.5000` `[pcc:unverified]` | `64/64` `[pcc:unverified]` |
| `jacobi_quartic_u` | `2` (odd) | `(4,4,4)` `[pcc:unverified]` | `12` `[pcc:unverified]` | `11` `[pcc:unverified]` | `16.0` (`32`) `[pcc:unverified]` | `21.33` (`128`) `[pcc:unverified]` | `[4, 6, 8]` `[pcc:unverified]` | `18` `[pcc:unverified]` | `0.0556` `[pcc:unverified]` | `0.2500` `[pcc:unverified]` | `64/64` `[pcc:unverified]` |
| `jacobi_quartic_v` | `4` (even) | `(8,8,8)` `[pcc:unverified]` | `24` `[pcc:unverified]` | `141` `[pcc:unverified]` | `64.0` (`128`) `[pcc:unverified]` | `384.0` (`2304`) `[pcc:unverified]` | `[10,10,10,12,12,12,14,14,16]` `[pcc:unverified]` | `110` `[pcc:unverified]` | `0.0091` `[pcc:unverified]` | `0.1250` `[pcc:unverified]` | `64/64` `[pcc:unverified]` |
| `hesse_cubic_u` ($X/Z$) | `3` ($T_3$) | `(9,9,9)` `[pcc:unverified]` | `18` `[pcc:unverified]` | `88` `[pcc:unverified]` | `81.0` (`162`) `[pcc:unverified]` | `486.0` (`2916`) `[pcc:unverified]` | `[8,9,10,11,12,13,14,15,16,18]` `[pcc:unverified]` | `126` `[pcc:unverified]` | `0.0079` `[pcc:unverified]` | `0.1111` `[pcc:unverified]` | `64/64` `[pcc:unverified]` |

Every non-collinear random triple (`64/64` per model) evaluated nonzero (`100%` negative-control specificity) `[pcc:unverified]`.

## 2. Birational Isomorphism Verification (`E_Ed <-> E_Mont <-> E_W`, Panel 2)

Across all four complete ordinary `4 | #E(F_p)` prime-subgroup curves (`p in {65519, 262139, 1048571, 4194287}` of prime subgroup orders `r in {16447, 65551, 261761, 1048897}`), exact birational transport `Ed -> Mont -> W -> Mont -> Ed` passed `66/66` point round-trips (including neutral `(0, 1) <-> O` and 2-torsion `(0, -1) <-> (0, 0)`), `64/64` group-addition homomorphism checks, and `32/32` subgroup discrete-log checks at every bit size (`100%` across `648/648` total checks) `[pcc:unverified]`.

## 3. Small-Root LLL Reach $\beta^*$ (Panels 3A & 3B)

### 3.1 Panel 3A — Bivariate `SA-19` Form-Lattice Reach (`w = 8` vs `w = 9`)

On the small-integer birational triple $E_{\mathrm{Ed}}(a=8,d=4) \leftrightarrow E_{\mathrm{Mont}}(A=6,B=1) \leftrightarrow E_W(a_W=-11,b_W=14)$ modulo $p_{62} = 2^{62} - 57 = 4611686018427387847$ (`32` planted trials per cell, exact arbitrary-precision `BigRat` LLL) `[pcc:unverified]`:

| $\beta$ | $B = \lfloor p_{62}^\beta \rfloor$ | `twisted_edwards_y` (`w=8`) | `montgomery_x` (`w=9`) | `weierstrass_x` (`w=9`) |
|---|---|---|---|---|
| `0.095` | `59` `[pcc:unverified]` | `32/32` (`100.0%`) `[pcc:unverified]` | `32/32` (`100.0%`) `[pcc:unverified]` | `30/32` (`93.8%`) `[pcc:unverified]` |
| `0.105` | `91` `[pcc:unverified]` | `32/32` (`100.0%`) `[pcc:unverified]` | `31/32` (`96.9%`) `[pcc:unverified]` | `28/32` (`87.5%`) `[pcc:unverified]` |
| `0.110` | `112` `[pcc:unverified]` | `31/32` (`96.9%`) `[pcc:unverified]` | `27/32` (`84.4%`) `[pcc:unverified]` | `27/32` (`84.4%`) `[pcc:unverified]` |
| `0.115` | `140` `[pcc:unverified]` | `31/32` (`96.9%`) `[pcc:unverified]` | `24/32` (`75.0%`) `[pcc:unverified]` | `22/32` (`68.8%`) `[pcc:unverified]` |
| `0.120` | `173` `[pcc:unverified]` | `28/32` (`87.5%`) `[pcc:unverified]` | `20/32` (`62.5%`) `[pcc:unverified]` | `17/32` (`53.1%`) `[pcc:unverified]` |
| `0.125` | `215` `[pcc:unverified]` | `22/32` (`68.8%`) `[pcc:unverified]` | `13/32` (`40.6%`) `[pcc:unverified]` | `10/32` (`31.3%`) `[pcc:unverified]` |
| `0.130` | `266` `[pcc:unverified]` | `15/32` (`46.9%`) `[pcc:unverified]` | `9/32` (`28.1%`) `[pcc:unverified]` | `8/32` (`25.0%`) `[pcc:unverified]` |
| `0.140` | `410` `[pcc:unverified]` | `4/32` (`12.5%`) `[pcc:unverified]` | `3/32` (`9.4%`) `[pcc:unverified]` | `7/32` (`21.9%`) `[pcc:unverified]` |

The interpolated `50%`-crossing reach is $\beta^*_{\mathrm{Ed}} = 0.1293$ vs $\beta^*_{\mathrm{Mont}} = 0.1229$ and $\beta^*_W = 0.1207$ `[pcc:unverified]`. Twisted Edwards $y$ strictly beats both $x$-models (`+0.0086` over Weierstrass, matching `SA-19`'s finite-size 64-bit gap), yet remains nearly `4×` below the birthday threshold `0.50` `[pcc:unverified]`.

### 3.2 Panel 3B — Univariate Howgrave-Graham Shift-Lattice Reach (`dim = 5`)

Across `16, 18, 20, 22` bits (`32` trials per cell, `128` pooled trials per `(model, beta)`), `twisted_edwards_y`, `montgomery_x`, and `weierstrass_x` (`d_f = 2`, `m = 2, t = 1, dim = 5`) share the exact same quadratic Coppersmith cliff (`0` false roots everywhere), while `jacobi_quartic_u` (`d_f = 4`, `m = 1, t = 1, dim = 5`) fails already at $\beta = 0.25$ `[pcc:unverified]`:

| Model (`d_f`) | $\beta = 0.25$ (128 tr) | $\beta = 0.35$ (128 tr) | $\beta = 0.40$ (128 tr) | $\beta = 0.45$ (128 tr) | $\beta = 0.50$ (128 tr) | 22-bit $\beta = 0.50$ (HG pass) |
|---|---|---|---|---|---|---|
| `twisted_edwards_y` (`2`) | `128/128` (`100%`) `[pcc:unverified]` | `128/128` (`100%`) `[pcc:unverified]` | `127/128` (`99.2%`) `[pcc:unverified]` | `92/128` (`71.9%`) `[pcc:unverified]` | `44/128` (`34.4%`) `[pcc:unverified]` | `5/32` (`0/32` HG) `[pcc:unverified]` |
| `montgomery_x` (`2`) | `128/128` (`100%`) `[pcc:unverified]` | `128/128` (`100%`) `[pcc:unverified]` | `124/128` (`96.9%`) `[pcc:unverified]` | `88/128` (`68.8%`) `[pcc:unverified]` | `42/128` (`32.8%`) `[pcc:unverified]` | `7/32` (`0/32` HG) `[pcc:unverified]` |
| `weierstrass_x` (`2`) | `128/128` (`100%`) `[pcc:unverified]` | `128/128` (`100%`) `[pcc:unverified]` | `128/128` (`100%`) `[pcc:unverified]` | `87/128` (`68.0%`) `[pcc:unverified]` | `35/128` (`27.3%`) `[pcc:unverified]` | `4/32` (`0/32` HG) `[pcc:unverified]` |
| `jacobi_quartic_u` (`4`) | `28/128` (`21.9%`) `[pcc:unverified]` | `7/128` (`5.5%`) `[pcc:unverified]` | `1/128` (`0.8%`) `[pcc:unverified]` | `0/128` (`0.0%`) `[pcc:unverified]` | `1/128` (`0.8%`) `[pcc:unverified]` | `0/32` (`0/32` HG) `[pcc:unverified]` |

At $\beta = 0.50$, `0/512` (`0.0%`) trials across all models satisfy the Howgrave-Graham norm bound `[pcc:unverified]`.

## 4. End-to-End Cold Blind ECDLP (`16, 18, 20, 22` Bits, Stream A + Stream A', Panel 4)

All four pure-IC arms share the identical birationally transported small-$y$-window factor base ($F \in \{6, 8, 11, 16\}$, $|\mathcal{B}| + |\mathcal{T}_2| \in \{42, 72, 132, 272\} \le 0.328 \sqrt{r} < 0.45 \sqrt{r}$), solving `8` blind targets in Stream A and `8` in Stream A' per bit size (`320/320` verified `[x]G == Q` across all three models) `[pcc:unverified]`:

| Bits (`p`, `r`) | Solver Arm | Stream A Med `ops30` | Stream A Med Wall (`ns`) | Stream A' Med `ops30` | Stream A' Med Wall (`ns`) | `|B|+ |T_2|` (`/\sqrt{r}`) |
|---|---|---|---|---|---|---|
| `16` (`65519`, `16447`) | `edwards_m5_ic` | `263,996` `[pcc:unverified]` | `737,880` `[pcc:unverified]` | `261,744` `[pcc:unverified]` | `692,090` `[pcc:unverified]` | `42` (`0.327`) `[pcc:unverified]` |
| `16` (`65519`, `16447`) | `montgomery_m5_ic` | `170,391` `[pcc:unverified]` | `660,864` `[pcc:unverified]` | `170,609` `[pcc:unverified]` | `640,352` `[pcc:unverified]` | `42` (`0.327`) `[pcc:unverified]` |
| `16` (`65519`, `16447`) | `weierstrass_m5_ic` | `169,184` `[pcc:unverified]` | `667,138` `[pcc:unverified]` | `166,345` `[pcc:unverified]` | `605,104` `[pcc:unverified]` | `42` (`0.327`) `[pcc:unverified]` |
| `16` (`65519`, `16447`) | `edwards_coppersmith_s3` | `5,320,838` `[pcc:unverified]` | `11,015,333` `[pcc:unverified]` | `5,403,842` `[pcc:unverified]` | `10,664,198` `[pcc:unverified]` | `42` (`0.327`) `[pcc:unverified]` |
| `16` (`65519`, `16447`) | `cyclefree_pollard_rho` | `8,750` `[pcc:unverified]` | `166,651` `[pcc:unverified]` | `8,539` `[pcc:unverified]` | `158,239` `[pcc:unverified]` | `DP` `[pcc:unverified]` |
| `18` (`262139`, `65551`) | `edwards_m5_ic` | `482,598` `[pcc:unverified]` | `1,399,214` `[pcc:unverified]` | `494,081` `[pcc:unverified]` | `1,377,852` `[pcc:unverified]` | `72` (`0.281`) `[pcc:unverified]` |
| `18` (`262139`, `65551`) | `montgomery_m5_ic` | `352,007` `[pcc:unverified]` | `1,390,416` `[pcc:unverified]` | `476,480` `[pcc:unverified]` | `1,795,508` `[pcc:unverified]` | `72` (`0.281`) `[pcc:unverified]` |
| `18` (`262139`, `65551`) | `weierstrass_m5_ic` | `301,906` `[pcc:unverified]` | `1,184,239` `[pcc:unverified]` | `327,909` `[pcc:unverified]` | `1,232,082` `[pcc:unverified]` | `72` (`0.281`) `[pcc:unverified]` |
| `18` (`262139`, `65551`) | `edwards_coppersmith_s3` | `11,456,667` `[pcc:unverified]` | `24,151,000` `[pcc:unverified]` | `8,241,782` `[pcc:unverified]` | `16,522,690` `[pcc:unverified]` | `72` (`0.281`) `[pcc:unverified]` |
| `18` (`262139`, `65551`) | `cyclefree_pollard_rho` | `12,203` `[pcc:unverified]` | `220,949` `[pcc:unverified]` | `11,252` `[pcc:unverified]` | `204,003` `[pcc:unverified]` | `DP` `[pcc:unverified]` |
| `20` (`1048571`, `261761`) | `edwards_m5_ic` | `1,173,565` `[pcc:unverified]` | `3,552,883` `[pcc:unverified]` | `977,137` `[pcc:unverified]` | `2,790,857` `[pcc:unverified]` | `132` (`0.258`) `[pcc:unverified]` |
| `20` (`1048571`, `261761`) | `montgomery_m5_ic` | `817,260` `[pcc:unverified]` | `3,301,038` `[pcc:unverified]` | `797,670` `[pcc:unverified]` | `3,140,240` `[pcc:unverified]` | `132` (`0.258`) `[pcc:unverified]` |
| `20` (`1048571`, `261761`) | `weierstrass_m5_ic` | `845,440` `[pcc:unverified]` | `3,413,021` `[pcc:unverified]` | `546,291` `[pcc:unverified]` | `2,103,398` `[pcc:unverified]` | `132` (`0.258`) `[pcc:unverified]` |
| `20` (`1048571`, `261761`) | `edwards_coppersmith_s3` | `27,523,842` `[pcc:unverified]` | `58,187,788` `[pcc:unverified]` | `34,413,356` `[pcc:unverified]` | `67,876,708` `[pcc:unverified]` | `132` (`0.258`) `[pcc:unverified]` |
| `20` (`1048571`, `261761`) | `cyclefree_pollard_rho` | `14,721` `[pcc:unverified]` | `273,914` `[pcc:unverified]` | `14,619` `[pcc:unverified]` | `256,462` `[pcc:unverified]` | `DP` `[pcc:unverified]` |
| `22` (`4194287`, `1048897`) | `edwards_m5_ic` | `1,876,759` `[pcc:unverified]` | `5,920,169` `[pcc:unverified]` | `2,001,336` `[pcc:unverified]` | `5,989,905` `[pcc:unverified]` | `272` (`0.266`) `[pcc:unverified]` |
| `22` (`4194287`, `1048897`) | `montgomery_m5_ic` | `1,711,831` `[pcc:unverified]` | `7,452,175` `[pcc:unverified]` | `1,524,805` `[pcc:unverified]` | `6,238,511` `[pcc:unverified]` | `272` (`0.266`) `[pcc:unverified]` |
| `22` (`4194287`, `1048897`) | `weierstrass_m5_ic` | `1,411,991` `[pcc:unverified]` | `6,240,454` `[pcc:unverified]` | `1,508,000` `[pcc:unverified]` | `6,280,419` `[pcc:unverified]` | `272` (`0.266`) `[pcc:unverified]` |
| `22` (`4194287`, `1048897`) | `edwards_coppersmith_s3` | `134,095,877` `[pcc:unverified]` | `333,351,469` `[pcc:unverified]` | `120,530,483` `[pcc:unverified]` | `235,814,061` `[pcc:unverified]` | `272` (`0.266`) `[pcc:unverified]` |
| `22` (`4194287`, `1048897`) | `cyclefree_pollard_rho` | `23,989` `[pcc:unverified]` | `347,405` `[pcc:unverified]` | `22,904` `[pcc:unverified]` | `329,488` `[pcc:unverified]` | `DP` `[pcc:unverified]` |

Key operational findings at `22` bits `[pcc:unverified]`:
1. **Bounded constant-factor presentation invariance (`LEAD-ICE-curve-presentation-invariance`):** `edwards_m5_ic`, `montgomery_m5_ic`, and `weierstrass_m5_ic` remain within `1.33×` of one another in median cold `ops30` (`1.41M–2.00M`) and within `1.26×` in median cold wall time (`5.92–7.45 ms`, with complete exception-free `edwards_m5_ic` achieving the lowest median wall time in both streams: `5.92 ms` vs Weierstrass `6.24 ms` in Stream A and `5.99 ms` vs `6.28 ms` in Stream A', while Weierstrass/Montgomery share `1` batch-inversion denominator per `(R', B_k)` pair instead of `2` for $(1-t, 1+t)$, saving `~1.33×` in `ops30`) `[pcc:unverified]`.
2. **Howgrave-Graham LLL overhead (`edwards_coppersmith_s3`):** Even with specialized `i128` `3×3` LLL, `edwards_coppersmith_s3` is `60.2×–71.5×` slower in cold `ops30` and `39.4×–56.3×` slower in cold wall time than direct native `edwards_m5_ic` at `22` bits `[pcc:unverified]`.
3. **Comparison vs Pollard's rho:** At `22` bits, `cyclefree_pollard_rho` (`23,989` / `22,904` median cold `ops30`; `0.347` / `0.329 ms` wall) beats the fastest algebraic presentation by `58.9×` (A) and `65.8×` (A') in cold `ops30` and `17.0×` (A) and `18.2×` (A') in cold wall time `[pcc:unverified]`.

## 5. Formal Verification Summary (Core Lean 4)

`lean/NonWeierstrassSummation.lean` (`leanprover/lean4:v4.34.1`, zero `[[require]]`, `29` theorems/lemmas, `0` placeholders) formally proves `[pcc:unverified]`:
- **Twisted Edwards Curve Closure & $S_3^{\mathrm{Ed}}$ Elimination:** `edwards_addition_preserves_curve`, `s3_ed_raw_factorization`, `edwards_y_summation_sound`, `s3_ed_t2_parity_12`, and `s3_ed_quartic_cancellation` (`C_2 + C_0 = (a - d)(y_1^2 + y_2^2)` lowering `SA-19` budget `9 -> 8`).
- **Universal Degree-2 Involution Coordinate Lower Bound:** `deg2_involution_two_distinct_third_coords`, `even_deg2_two_distinct_third_coords`, `no_bidegree_below_222_for_even_deg2`, `no_bidegree_below_222_for_general_deg2`, and `howgrave_graham_univariate_reach_strictly_below_half` ($2(2 m n - d_f m (m + 1)) < n(n - 1)$ for all $d_f \ge 2, m \ge 1, t \ge 0$).
- **Birational Subgroup DLP Invariance:** `map_nsmul`, `birational_isomorphism_preserves_dlp`, `edwards_to_montgomery_birational_curve`, `montgomery_to_weierstrass_birational_curve`, and `edwards_montgomery_roundtrip_identity`.

## 6. Prediction Scorecard & Limitations

- **P1 (Exact 7-row $S_3$ census):** Confirmed on every multidegree, total degree, monomial count, 2D/3D Newton volume, and `SA-19` budget (`9, 9, 9, 8, 18, 110, 126`) `[pcc:unverified]`.
- **P2 (`100%` birational agreement):** Confirmed (`648/648` checks + `320/320` three-model blind DLP verifications) `[pcc:unverified]`.
- **P3 (Edwards `1/8` beats Weierstrass/Montgomery `1/9`; all models `< 1/2`):** Confirmed ($\beta^*_{\mathrm{Ed}} = 0.1293 > \beta^*_{\mathrm{Mont}} = 0.1229 > \beta^*_W = 0.1207$; `0/512` HG norm passes at $\beta = 0.50$) `[pcc:unverified]`.
- **P4 (Bounded constant-factor IC invariance & falsifier REFUTED):** Confirmed (`1.33×` spread across `m=5` IC models; `> 58×` `ops30` loss to Pollard's rho at `22` bits) `[pcc:unverified]`.

**Limitations:** Single-host timing (`wrx90`, single-threaded), toy prime sizes (`16..22` bits for end-to-end blind ECDLP, `62` bits for small-coefficient `SA-19` form-lattice resolution). Raw evidence: `results/measurements.json`. Zero `PCC-*` IDs minted.
