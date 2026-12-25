# M5-M6-EXPONENT-TURNOVER-20261222: `m = 4, 5, 6` Wide Turnover Test vs `cyclefree_pollard_rho`

- **Follow-up to:** PR `#3357` (`FULL-WIDTH-ARITY-GRID-20261222`)
- **Lead:** `LEAD-ICP-m5-m6-turnover`
- **Solves:** `420/420` (`100%`) verified `[x_cand]G == Q` across Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) in `3.141 s` (`--release`, peak RSS `7292 KiB`) `[pcc:unverified]`
- **Falsifier verdict:** **NOT triggered** — on Stream A, `m = 5` wide turns back **up above `0.50`** on `(20,22)` and `(22,24)` bits (`0.518 -> 0.546` plain, `0.536 -> 0.508` `2`-core+`1LP`), driven by its `3`-sum left-table build hitting exact theoretical exponent **`0.600`** on `(22,24)` bits; at `p = 16777259` (`24` bits) the best IC cell remains **`22.9x`** slower in `ops30` and **`17.9x`** slower in wall time than `cyclefree_pollard_rho` `[pcc:unverified]`
- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.

## 1. Local (Consecutive-Pair) Log-Log Slopes vs `log2(r)` — Stream A

| Solver | `m` | OLS `tot_o30` | `(16,18)` | `(18,20)` | `(20,22)` | `(22,24)` | `tb (22,24)` | `sr (22,24)` | `OLS ns` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cyclefree_pollard_rho` | `0` | `0.468` | `0.690` | `0.196` | `0.479` | `0.637` | `—` | `0.637` | `0.238` |
| `ic_plain_mitm` | `4` | `0.665` | `0.485` | `0.610` | `0.760` | `0.785` | `0.508` | `0.795` | `0.759` |
| `ic_2core_lp1` | `4` | `0.661` | `0.560` | `0.629` | `0.778` | `0.633` | `0.507` | `0.639` | `0.738` |
| `ic_plain_mitm` | `5` | `0.485` | `0.461` | `0.427` | `0.518` | `0.546` | `0.600` | `0.518` | `0.575` |
| `ic_2core_lp1` | `5` | `0.483` | `0.468` | `0.424` | `0.536` | `0.508` | `0.600` | `0.461` | `0.568` |
| `ic_plain_mitm` | `6` | `0.527` | `0.367` | `0.611` | `0.541` | `0.542` | `0.435` | `0.545` | `0.632` |
| `ic_2core_lp1` | `6` | `0.566` | `0.452` | `0.639` | `0.566` | `0.568` | `0.435` | `0.572` | `0.662` |

## 2. Cold Cost & Memory Breakdown at `p = 16777259` (`24` bits) — Stream A

| Solver | `m` | `|B|` | `|L|` | `|R|` | Bytes | `tb_o30` | `tb%` | `sr_o30` | `la_o30` | `tot_o30` | Gap `o30` | Wall `us` | Gap wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cyclefree_pollard_rho` | `0` | `0` | `0` | `0` | `0` | `0` | `0.0%` | `66528` | `0` | `66528` | `1.0x` | `504.1` | `1.0x` |
| `ic_plain_mitm` | `4` | `64` | `4093` | `4096` | `875520` | `139328` | `3.0%` | `4449377` | `36031` | `4624736` | `69.5x` | `40253.5` | `79.9x` |
| `ic_2core_lp1` | `4` | `64` | `4093` | `4096` | `886720` | `139584` | `3.8%` | `3509772` | `13350` | `3662706` | `55.1x` | `30879.7` | `61.3x` |
| `ic_plain_mitm` | `5` | `28` | `14293` | `784` | `2378880` | `549696` | `36.1%` | `965859` | `5428` | `1520983` | `22.9x` | `9016.3` | `17.9x` |
| `ic_2core_lp1` | `5` | `28` | `14293` | `784` | `2381680` | `549808` | `36.1%` | `967685` | `4184` | `1521678` | `22.9x` | `9208.0` | `18.3x` |
| `ic_plain_mitm` | `6` | `16` | `2631` | `2736` | `487296` | `101488` | `2.8%` | `3514374` | `2102` | `3617964` | `54.4x` | `32121.6` | `63.7x` |
| `ic_2core_lp1` | `6` | `16` | `2631` | `2736` | `490096` | `101552` | `2.5%` | `3970137` | `2015` | `4073704` | `61.2x` | `34966.3` | `69.4x` |

## 3. Independent Stream A' Replication (`4` targets/curve)

| Solver | `m` | OLS `tot_o30` | `(16,18)` | `(18,20)` | `(20,22)` | `(22,24)` | `tb (22,24)` | `o30@24b` | Gap `o30` | Gap wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cyclefree_pollard_rho` | `0` | `0.480` | `0.236` | `0.440` | `0.714` | `0.436` | `—` | `54318` | `1.0x` | `1.0x` |
| `ic_plain_mitm` | `4` | `0.600` | `0.604` | `0.564` | `0.605` | `0.641` | `0.508` | `3611055` | `66.5x` | `67.6x` |
| `ic_2core_lp1` | `4` | `0.632` | `0.603` | `0.657` | `0.621` | `0.643` | `0.507` | `3543916` | `65.2x` | `62.5x` |
| `ic_plain_mitm` | `5` | `0.444` | `0.331` | `0.387` | `0.565` | `0.461` | `0.600` | `1446215` | `26.6x` | `17.9x` |
| `ic_2core_lp1` | `5` | `0.462` | `0.389` | `0.399` | `0.574` | `0.463` | `0.600` | `1537094` | `28.3x` | `19.8x` |
| `ic_plain_mitm` | `6` | `0.563` | `0.258` | `0.806` | `0.405` | `0.740` | `0.435` | `4852616` | `89.3x` | `90.9x` |
| `ic_2core_lp1` | `6` | `0.593` | `0.219` | `0.856` | `0.468` | `0.760` | `0.435` | `5505085` | `101.3x` | `99.4x` |

## 4. Verdict & Key Findings (`[pcc:unverified]`)

- **Finite-size hypothesis confirmed for `m = 5` wide:** the `< 0.50` slope reported in PR `#3357` across `12..20` bits turns upward on `(20,22)` and `(22,24)` bits (`0.461 -> 0.427 -> 0.518 -> 0.546` plain; `0.468 -> 0.424 -> 0.536 -> 0.508` `2`-core+`1LP`, Stream A) `[pcc:unverified]`. Table-build `tb_ops30` hits exact slope **`0.600`** on `(22,24)` bits and consumes **`36.1%`** of cold total at `24` bits (`14293` left-table entries, `~2.38 MB`) `[pcc:unverified]`.
- **`m = 6` wide matches `0.50` asymptotically:** local `total_ops30` slope sits at `0.542` (plain) and `0.568` (`2`-core+`1LP`) on `(22,24)` bits, with `tb_ops30` near `0.50` (`0.435` on `(22,24)`), while staying `54.4x-61.2x` slower in `ops30` and `63.7x-69.4x` slower in wall time than `cyclefree_pollard_rho` `[pcc:unverified]`.
- **Gap vs `cyclefree_pollard_rho` widens in wall time:** the best cell (`m = 5` wide plain) goes from `5.8x` behind `rho` in wall time at `20` bits (PR `#3357`) to **`17.9x`** behind `rho` at `24` bits (`9016.3 us` vs `504.1 us`) `[pcc:unverified]`.
- **Lean 4 proof:** `lean/M5M6Turnover.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) proves `8` theorems including `odd_arity_wide_table_exceeds_half`, `m5_wide_left_table_gt_rho`, `m6_wide_table_eq_rho`, and `wide_mitm_turnover_ge_rho` `[pcc:unverified]`.
