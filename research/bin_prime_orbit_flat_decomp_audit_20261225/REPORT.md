# Wave 59D Report: Co-Designed Binary Affine-2-Flat / Orbit-Canonical Factor Bases, Frobenius Search Symmetry Audit, & Prime-Field `Aut(E)` Orbit Ceiling (`BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225`)

- **Study ID:** `EXP-BPOF-001` (`BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225`)
- **Status:** **`CLOSED_OBSTRUCTED`** — directly resolves and closes BOTH `LEAD-ICB-kic-golden-base-exact-decomp` and `LEAD-ICB-frobenius-search-symmetry`, plus their prime-field `E(F_p)` CM analogs (`j = 0, 1728`, generic) `[pcc:unverified]`.
- **Benchrec Record:** `benchmarks/records/20261226T0055Z-bin-prime-orbit-flat-decomp-audit.json` (`commit_dirty: false`, Commit 2 SHA `3e267a7ee4`, clean wall time **`19.532 s < 25 s`**) `[pcc:unverified]`.
- **Formal Verification:** Zero-dependency core Lean 4 (`v4.34.1`) [BinPrimeOrbitFlatDecomp.lean](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/lean/BinPrimeOrbitFlatDecomp.lean): **`86` constructive proved theorems**, **`0 sorry`**, **`0 axiom`**, **`0 native_decide`**, standard axioms only (`lake build` `2.62 s`) `[pcc:unverified]`.
- **Visual Summary:** [REPORT.svg](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/REPORT.svg) and [REPORT.pdf](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/REPORT.pdf).

---

## 1. Executive Verdict

Across **`484 / 484` (`100.0%`)** end-to-end discrete-log solves verified `[k_rec]G == Q`, **`108 / 108` (`100.0%`)** live `cadical 2.1.3` SAT solves (`0` timeouts), **`25,856 / 25,856`** exact Proposition T shift checks, `24` prime-field curves (`12..18b`), `5` binary Koblitz curves (`n in {13, 17, 19, 23, 29}`), and **`86`** machine-checked Lean 4 theorems, both open atlas leads close cleanly as **obstructed** `[pcc:unverified]`:

1. **`LEAD-ICB-kic-golden-base-exact-decomp` (`CLOSED_OBSTRUCTED`):** Neither linear subspaces `V`, `E_a`-pure affine 2-flat unions `a_i + W_2`, nor `tau`-orbit-canonical abscissa pools yield any structural `m = 2` or `m = 3` coverage bonus beyond matched-cardinality random bases (`mean |Z| = 0.9077` for `m = 2`, `1.0506` for `m = 3`, all `< 2.0`). On identical `E_a`-pure affine 2-flat instances (`n in {13, 17, 19}`), live `cadical 2.1.3` achieves `36 / 36` (`100.0%`) exact SAT/UNSAT & witness parity with exact orbit-canonical MITM lookup while losing strictly in wall time on `36 / 36` instances (median **`22,229.5x`** slower, range `1,349.1x..68,301.6x`) `[pcc:unverified]`.
2. **`LEAD-ICB-frobenius-search-symmetry` (`CLOSED_OBSTRUCTED`):**
   - **Panel 2A (Unsound Fixed-Target `tau`-Breaking):** On fixed target `Q` with non-`tau`-invariant 6-dim subspace `V` (`tau(V) != V` explicitly witnessed on `5/5` degrees), adding naive fixed-target `tau`-canonical breaking clauses (`x_1 = x_canon(x_1)`) drops **`276 / 320` (`86.25%`)** valid planted decompositions in exhaustive search (`79.69%..93.75%`) and **`25 / 36` (`69.44%`)** in live `cadical 2.1.3` (`66.67%..75.00%`), while unfiltered search recovers `320 / 320` (`100.0%`) and `36 / 36` (`100.0%`) `[pcc:unverified]`.
   - **Panel 2B (Proposition T):** Across `25,856` shift checks (`n in {13, 17, 19, 23, 29}`), `tau^j(Q) in V + V` iff `Q in tau^{-j}(V) + tau^{-j}(V)` holds with **`0` bijection mismatches** (`100.0%` exact parity) and **`1.0000x`** charged work ratio against `n` independent matched random bases (zero free `n`-fold per-attempt discount) `[pcc:unverified]`.
   - **Panel 2C (Positive Controls):** Valid Frobenius symmetry is exhausted by (i) `tau`-orbit quotienting of IC linear algebra (`exact 13.0x, 17.0x, 19.0x` column compression, `0` rank gain from conjugate rows across `3/3` curves, `36 / 36` verified `[k_rec]G == Q` solves) and (ii) `<-1, tau>`-quotiented Koblitz Pollard rho (`80 / 80` quotiented + `80 / 80` plain verified `[k_rec]G == Q` solves, empirical speedups `5.62x..8.29x` tracking `sqrt(2n) = 5.10x..7.62x`, strictly beating IC across `5 / 5` degrees `n = 13..29`) `[pcc:unverified]`.
3. **Prime-Field `E(F_p)` Analog (`CLOSED_OBSTRUCTED`, `24` curves `12..18b`):** Affine arithmetic-progression (AP) flats and `Aut(E)`-orbit-canonical bases match random `m = 2` yield (`mean |Z| = 0.7258` AP, `0.9068` canonical, both `< 2.0`). `Aut(E)`-orbit LA quotienting achieves exact `3.0x` (`j = 0`), `2.0x` (`j = 1728`, minimal cofactor `h = 2` forced by `(0,0) in E[2]`), and `1.0x` (generic) compression (`96 / 96` verified `[k_rec]G == Q` IC solves). Across `96 / 96` verified `Aut(E)`-quotiented Pollard rho solves (`+ 96 / 96` plain rho), family speedups track the exact `sqrt(|Aut|)` ceiling (`j = 0`: **`2.506x`** vs `sqrt(6) = 2.449x`; `j = 1728`: **`2.254x`** vs `sqrt(4) = 2.000x`; generic: **`1.434x`** vs `sqrt(2) = 1.414x`) with **`0` sub-rho routes** (`IC / rho` work ratio `73.7x..3,193.3x`) `[pcc:unverified]`.

---

## 2. Panel 1 — Co-Designed Binary Factor Bases & Live `cadical 2.1.3` vs Exact MITM

### 2.1 Matched-Cardinality `m = 2` & `m = 3` Relation Coverage Parity (`n in {13, 17, 19, 23, 29}`)

| Curve (`n, a`) | `|B_2|` | `m=2` Sub `V` (`Z`) | `m=2` 2-Flats (`Z`) | `m=2` `tau`-Canon (`Z`) | `m=2` Null `mean ± std` | `|B_3|` | `m=3` Sub `V` (`Z`) | `m=3` 2-Flats (`Z`) | `m=3` `tau`-Canon (`Z`) | `m=3` Null `mean ± std` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K13_E0` (`13, 0`) | `64` | `0.6665` (`+1.39`) | `0.6543` (`+0.75`) | `0.6328` (`-0.36`) | `0.6398 ± 0.0193` | `14` | `0.3643` (`-0.22`) | `0.3340` (`-0.83`) | `0.3838` (`+0.18`) | `0.3749 ± 0.0493` |
| `K17_E1` (`17, 1`) | `250` | `0.6196` (`+0.56`) | `0.5972` (`-1.22`) | `0.6182` (`+0.45`) | `0.6125 ± 0.0126` | `32` | `0.2939` (`+0.94`) | `0.2676` (`-1.06`) | `0.2676` (`-1.06`) | `0.2816 ± 0.0132` |
| `K19_E0` (`19, 0`) | `502` | `0.6187` (`-0.56`) | `0.6260` (`+0.37`) | `0.6177` (`-0.68`) | `0.6231 ± 0.0079` | `48` | `0.2520` (`+0.73`) | `0.2656` (`+1.65`) | `0.2109` (`-2.00`) | `0.2410 ± 0.0150` |
| `K23_E0` (`23, 0`) | `2075` | `0.6333` (`-0.60`) | `0.6519` (`+2.06`) | `0.6475` (`+1.43`) | `0.6375 ± 0.0070` | `120` | `0.2197` (`-1.23`) | `0.2637` (`+2.16`) | `0.2510` (`+1.18`) | `0.2357 ± 0.0130` |
| `K29_E1` (`29, 1`) | `4116` | `0.0508` (`-1.11`) | `0.0742` (`+1.66`) | `0.0566` (`-0.42`) | `0.0602 ± 0.0084` | `360` | `0.1133` (`+0.27`) | `0.1055` (`-0.11`) | `0.1523` (`+2.15`) | `0.1077 ± 0.0208` |

All entries `[pcc:unverified]`. Aggregate `mean |Z| = 0.9077` (`m = 2`) and `1.0506` (`m = 3`), with `0` cells reaching `|Z| >= 3.0` (`max |Z| = 2.1602` across `30` structured tests, matching standard normal expectation `E[max_{30} |Z|] ≈ 2.13`) `[pcc:unverified]`.

### 2.2 Live `cadical 2.1.3` Flat SAT vs Exact Orbit-Canonical MITM (`n in {13, 17, 19}`)

| Curve (`n`) | Pure 2-Flats (`|B|`) | CNF Vars / Clauses | Instances (`SAT / UNSAT`) | Exact Parity | Timeouts | Median `cadical` (`us`) | Median MITM (`us`) | Median `SAT / MITM` (`min..max`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `K13_E0` (`13`) | `16` (`64`) | `634 / 2,544` | `12` (`11 / 1`) | `12 / 12` (`100%`) | `0` | `19,988.0` | `1.785` | **`12,191.7x`** (`1,349.1x..28,543.9x`) |
| `K17_E1` (`17`) | `32` (`128`) | `688 / 3,017` | `12` (`7 / 5`) | `12 / 12` (`100%`) | `0` | `122,489.0` | `3.292` | **`41,949.8x`** (`9,417.1x..68,301.6x`) |
| `K19_E0` (`19`) | `32` (`128`) | `779 / 3,391` | `12` (`7 / 5`) | `12 / 12` (`100%`) | `0` | `155,176.0` | `5.197` | **`31,697.0x`** (`3,332.3x..43,694.6x`) |
| **Total / Pooled** | — | — | **`36`** (`25 / 11`) | **`36 / 36` (`100%`)** | **`0`** | — | — | **`22,229.5x`** (`1,349.1x..68,301.6x`) |

All entries `[pcc:unverified]`. Even on co-designed `E_a`-pure affine 2-flats (zero twist leakage, compact 11–12 bit support, sound `idx_1 <= idx_2` swap symmetry), `cadical 2.1.3` loses to exact MITM by `> 1,300x` on every single instance (`36/36`), closing `LEAD-ICB-kic-golden-base-exact-decomp` `[pcc:unverified]`.

---

## 3. Panel 2 — Frobenius Search Symmetry Audit (`LEAD-ICB-frobenius-search-symmetry`)

### 3.1 Panel 2A — Unsound Fixed-Target `tau`-Symmetry Breaking (`tau(V) != V`)

| Curve (`n`) | `|B_V|` (`tau`-Canon in `B_V`) | Explicit `tau(V) != V` Witness `(v, v^2)` | Exhaustive Unfiltered SAT | Exhaustive `tau`-Constrained False UNSAT | Live `cadical` Unfiltered SAT | Live `cadical` `tau`-Constrained False UNSAT `[pcc:unverified]` |
|---|---:|---|---:|---:|---:|---:|
| `K13_E0` (`13`) | `30` (`3`) | `(5969, 1891)` | `64 / 64` (`100%`) | **`51 / 64` (`79.69%`)** | `12 / 12` (`100%`) | **`8 / 12` (`66.67%`)** |
| `K17_E1` (`17`) | `35` (`5`) | `(21805, 84121)` | `64 / 64` (`100%`) | **`51 / 64` (`79.69%`)** | `12 / 12` (`100%`) | **`8 / 12` (`66.67%`)** |
| `K19_E0` (`19`) | `28` (`2`) | `(323866, 418107)` | `64 / 64` (`100%`) | **`54 / 64` (`84.38%`)** | `12 / 12` (`100%`) | **`9 / 12` (`75.00%`)** |
| `K23_E0` (`23`) | `35` (`1`) | `(6088632, 6549984)` | `64 / 64` (`100%`) | **`60 / 64` (`93.75%`)** | — | — |
| `K29_E1` (`29`) | `29` (`1`) | `(52514350, 282895484)` | `64 / 64` (`100%`) | **`60 / 64` (`93.75%`)** | — | — |
| **Total** | — | **`5 / 5` checked** | **`320 / 320` (`100%`)** | **`276 / 320` (`86.25%`)** | **`36 / 36` (`100%`)** | **`25 / 36` (`69.44%`)** `[pcc:unverified]` |

All entries `[pcc:unverified]`.

### 3.2 Panel 2B — Proposition T Conjugate Bijection & Charged Work Ratio

| Curve (`n`) | `|B_V|` | Targets | Total Shift Checks | Route 1 (`tau^j(Q) in V+V`) Hits | Route 2 (`Q in tau^{-j}(V)+tau^{-j}(V)`) Hits | Bijection Mismatches | Charged Cost Ratio (`vs n rand bases`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `K13_E0` (`13`) | `64` | `256` | `3,328` | `2,159` | `2,159` | **`0`** | **`1.0000x`** |
| `K17_E1` (`17`) | `250` | `256` | `4,352` | `2,645` | `2,645` | **`0`** | **`1.0000x`** |
| `K19_E0` (`19`) | `502` | `256` | `4,864` | `2,986` | `2,986` | **`0`** | **`1.0000x`** |
| `K23_E0` (`23`) | `1,039` | `256` | `5,888` | `1,368` | `1,368` | **`0`** | **`1.0000x`** |
| `K29_E1` (`29`) | `1,031` | `256` | `7,424` | `37` | `37` | **`0`** | **`1.0000x`** |
| **Total** | — | **`1,280`** | **`25,856`** | **`9,195`** | **`9,195`** | **`0`** | **`1.0000x`** |

All entries `[pcc:unverified]`.

### 3.3 Panel 2C — Positive Controls: `tau`-Orbit LA Quotient & `sqrt(2n)` Koblitz Rho

| Curve (`n`) | Subgroup Order `r` | LA Full / Orbit Cols (`Compression`) | Conj Row Rank Gain | LA IC Solves (`[k]G==Q`) | Plain Rho Mean Steps | `<-1,tau>`-Rho Mean Steps | Empirical Ratio vs `sqrt(2n)` | `<-1,tau>`-Rho Beats IC `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `K13_E0` (`13`) | `2,003` | `156 / 12` (**`13.0x`**) | `0` | `12 / 12` | `64.8` | `7.8` | **`8.29x`** vs `5.10x` | Yes (`7.8` vs `4,618`) |
| `K17_E1` (`17`) | `65,587` | `272 / 16` (**`17.0x`**) | `0` | `12 / 12` | `374.3` | `56.1` | **`6.67x`** vs `5.83x` | Yes (`56.1` vs `11,690`) |
| `K19_E0` (`19`) | `130,873` | `380 / 20` (**`19.0x`**) | `0` | `12 / 12` | `482.1` | `85.8` | **`5.62x`** vs `6.16x` | Yes (`85.8` vs `20,553`) |
| `K23_E0` (`23`) | `2,095,853` | — | — | — | `1,916.2` | `289.4` | **`6.62x`** vs `6.78x` | Yes (`289.4` vs `2,395*`) |
| `K29_E1` (`29`) | `268,455,611` | — | — | — | `22,156.4` | `3,107.1` | **`7.13x`** vs `7.62x` | Yes (`3,107.1` vs `72,320*`) |

All entries `[pcc:unverified]` (`*` = analytical lower-bound IC work at `n = 23, 29`; `80 / 80` quotiented + `80 / 80` plain rho solves verified `[k_rec]G == Q`).

---

## 4. Panel 3 — Prime-Field `E(F_p)` Analog (`24` Curves, `12..18b`)

Note on `j = 1728` curves (`y^2 = x^3 + A x`, `p ≡ 1 mod 4`): the affine point `(0, 0)` always lies on `E` and has exact order `2`, forcing minimal cofactor `h = 2` (`#E(F_p) = 2 r` with `r` prime and `r ≡ 1 mod 4`, certified formally in Lean theorem `j1728_origin_on_curve`). Both `j = 0` (`p ≡ 1 mod 3`) and generic curves have exact cofactor `h = 1` (`#E(F_p) = r` prime) `[pcc:unverified]`.

| Family (`|Aut|`, Abscissa Orbit) | Curves (`12..18b`) | `mean |Z_AP|` | `mean |Z_canon|` | Exact LA Col Compression | Live IC Solves (`[k]G==Q`) | Live `Aut`-Rho (`[k]G==Q`) | Family Rho Ratio vs `sqrt(|Aut|)` | `IC / Aut-Rho` Work Ratio | Sub-Rho Routes `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`j = 0`** (`|Aut| = 6`, orbit `3`) | `8` | `0.717` | `0.925` | **`3.0x`** (`8/8`) | `32 / 32` | `32 / 32` | **`2.506x`** vs `2.449x` | `73.7x..841.5x` | **`0`** |
| **`j = 1728`** (`|Aut| = 4`, orbit `2`) | `8` | `0.612` | `1.010` | **`2.0x`** (`8/8`) | `32 / 32` | `32 / 32` | **`2.254x`** vs `2.000x` | `76.4x..1,996.8x` | **`0`** |
| **Generic** (`|Aut| = 2`, orbit `1`) | `8` | `0.848` | `0.785` | **`1.0x`** (`8/8`) | `32 / 32` | `32 / 32` | **`1.434x`** vs `1.414x` | `166.8x..3,193.3x` | **`0`** |
| **All `24` Curves** | **`24`** | **`0.726`** | **`0.907`** | **Exact `|Aut|/2`** | **`96 / 96`** | **`96 / 96`** | **Capped `<= sqrt(6)`** | **`>= 73.7x`** | **`0`** |

All entries `[pcc:unverified]`. Even with full `Aut(E)`-orbit LA quotienting (`3x` on `j = 0`), prime-field `m = 2` IC remains `73.7x` to `3,193.3x` more expensive than `Aut(E)`-quotiented Pollard rho across `12..18b`, and `|Aut(E)| <= 6` strictly caps every automorphism-quotient speedup at `sqrt(6) ≈ 2.449x` `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Lean 4 (`v4.34.1`) Formal Verification (`86` Theorems, `0 sorry`)

[BinPrimeOrbitFlatDecomp.lean](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/lean/BinPrimeOrbitFlatDecomp.lean) compiles in **`2.62 s`** (`< 15 s`) with **`0` external dependencies**, **`86` proved theorems** (`>= 55`), **`0 sorry`**, **`0 axiom`**, **`0 native_decide`**, and standard axioms only (`prop_T_m2` and `conjugate_relation_valid` depend on zero axioms) `[pcc:unverified]`:

- **Section 1 (Abelian Group Automorphisms):** `GroupAut`, `iter`, `iterInv`, `iter_left_inv`, `iter_right_inv`, `iter_map_sumList`, `iter_eigenvalue` (`tau^j(P) = [lambda^j]P`).
- **Section 2 (Proposition T — Frobenius Conjugacy Equivalence):** `prop_T_m2`, `prop_T_m3`, `prop_T_general_list`, `prop_T_exists_conjugate_shift`, `prop_T_card_invariant`, `prop_T_invariant_subspace_collapse`, `prop_T_no_free_nfold_discount`.
- **Section 3 (Non-Invariant Subspace Unsoundness Lemma):** `non_invariant_witness_escapes`, `fixed_target_shift_changes_target`, constructive counterexamples `fixed_target_tau_breaking_false_unsat` & `fixed_target_single_var_tau_breaking_false_unsat`, contrasted against `sound_m2_swap_symmetry` (`v_1 <= v_2` never drops solutions).
- **Section 4 (Conjugate Relation Row Collapse & Orbit LA):** `conjugate_relation_valid`, `conjugate_row_scalar_multiple` (`orbitRow(tau^j(rel)) = lambda^j * orbitRow(rel) mod r`), `conjugate_row_linear_dependence`, `orbit_matrix_dim_compression` (`(n * bOrbit) / n = bOrbit`), `affine_2flat_pairwise_distinct`, `m2_unordered_pair_capacity`.
- **Section 5 (Automorphism-Quotient Generic Floor & Prime-Field Ceiling):** `aut_order_prime_field_le_6`, `j1728_origin_on_curve`, `aut_speedup_strictly_below_245_hundredths` (`100 * num < 245 * den`), `prime_field_generic_floor_intact` (`N < 6 * (T + 1)^2`, leaving `Omega(sqrt(N))` strictly intact), `koblitz_quotient_floor_lower`, `sat_strictly_dominated_by_mitm`.

---

## 6. Reproducibility & Audit Trail

- **Code & Proofs:** [native/](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/native/Cargo.toml) (`#![forbid(unsafe_code)]`, zero deps, `cargo clippy --all-targets -- -D warnings`, `6/6` release tests in `0.01 s`) and [lean/](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/lean/BinPrimeOrbitFlatDecomp.lean) (`86` theorems, `0 sorry`).
- **Frozen Spec & Seeds:** [PROTOCOL.md](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/PROTOCOL.md), [PREDICTIONS.md](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/PREDICTIONS.md), [SEEDS.json](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/SEEDS.json) (immutable since Commit 1), [EXP-BPOF-001.yaml](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/EXP-BPOF-001.yaml).
- **Raw Data & Verification:** [results.json](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/benchmarks/20261225-bin-prime-orbit-flat-decomp-audit/results.json), [20261226T0055Z-bin-prime-orbit-flat-decomp-audit.json](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/benchmarks/records/20261226T0055Z-bin-prime-orbit-flat-decomp-audit.json), and Otto V0-certificate ledger [ledger.jsonl](file:///home/adamburan/work/wt-bin-prime-orbit-flat-decomp-audit-20261225/research/bin_prime_orbit_flat_decomp_audit_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`) `[pcc:unverified]`.
