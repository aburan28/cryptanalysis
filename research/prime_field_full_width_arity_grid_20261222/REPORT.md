# FULL-WIDTH-ARITY-GRID-20261222: Prime-Field Index-Calculus `(m, |B|, p)` Arity-Width Grid

- **Lead:** `LEAD-ICP-full-width-arity-grid`
- **Status:** Measured, Lean-verified, Otto-audited (`otto_lab/`: `outcome: supported`, `94.11%` decrease in `mean_ops30` at `m=2, wide, p=1048583`, control `0.00%`, `audit --reverify` exit `0`, head `sha256:0cd49e9d06bf87959a97fb82e550abdd0779248cb999b9a065fa8016d00246a9`), exploratory (`[pcc:unverified]`, zero `PCC-*` IDs minted)
- **Solves:** `1180/1180` (`100%`) verified `[x_cand]G == Q` across Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) in `11.828 s` (`--release`) `[pcc:unverified]`
- **Falsifier verdict:** **NOT triggered** — `ic_plain_mitm (m=5, wide)` reaches `total_ops30` slope `0.438` (`< 0.45`) due to small-`|B|` (`5..16`) 3-sum table amortization at `12..16` bits, yet remains `25.7x` slower than `cyclefree_pollard_rho` in `ops30` (`331522` vs `12917`) and `5.8x` slower in wall time (`1529.4 us` vs `262.9 us`) at `p = 1048583` `[pcc:unverified]`

## 1. Stream A OLS Log-Log Scaling Slopes vs `log2(r)`

Baseline `cyclefree_pollard_rho` (`W=16`): `total_ops30` slope **`0.454`** (`R^2=0.986`), `total_ops10` slope **`0.457`**, `total_wall_ns` slope **`0.176`**, `p=1048583` mean **`12917`** `ops30` / **`262.9 us`** `[pcc:unverified]`.

| Solver | `m` | Width | `rel_o30` | `la_o30` | `tot_o30` | `tot_o10` | `rel_ns` | `la_ns` | `tot_ns` | `o30@20b` | Gap vs rho |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ic_plain_mitm` | `2` | `narrow` | `0.933` | `0.363` | `0.933` | `0.946` | `1.009` | `0.575` | `1.011` | `84591017` | `6549.0x` |
| `ic_plain_mitm` | `2` | `balanced` | `0.901` | `0.469` | `0.900` | `0.935` | `0.993` | `0.562` | `1.005` | `43445219` | `3363.5x` |
| `ic_plain_mitm` | `2` | `wide` | `0.831` | `0.668` | `0.827` | `0.891` | `0.948` | `0.717` | `0.971` | `28315736` | `2192.2x` |
| `ic_plain_mitm` | `3` | `narrow` | `0.710` | `0.290` | `0.709` | `0.715` | `0.771` | `0.414` | `0.770` | `9140600` | `707.7x` |
| `ic_plain_mitm` | `3` | `balanced` | `0.575` | `0.377` | `0.574` | `0.587` | `0.640` | `0.419` | `0.642` | `2331520` | `180.5x` |
| `ic_plain_mitm` | `3` | `wide` | `0.537` | `0.626` | `0.541` | `0.562` | `0.569` | `0.606` | `0.576` | `1085448` | `84.0x` |
| `ic_plain_mitm` | `4` | `narrow` | `0.599` | `0.207` | `0.599` | `0.633` | `0.687` | `0.329` | `0.699` | `4475593` | `346.5x` |
| `ic_plain_mitm` | `4` | `balanced` | `0.544` | `0.267` | `0.543` | `0.602` | `0.640` | `0.342` | `0.663` | `1655289` | `128.2x` |
| `ic_plain_mitm` | `4` | `wide` | `0.516` | `0.394` | `0.515` | `0.583` | `0.630` | `0.432` | `0.652` | `630373` | `48.8x` |
| `ic_plain_mitm` | `5` | `narrow` | `0.765` | `0.139` | `0.764` | `0.780` | `0.834` | `0.227` | `0.837` | `4588654` | `355.3x` |
| `ic_plain_mitm` | `5` | `balanced` | `0.532` | `0.213` | `0.532` | `0.566` | `0.626` | `0.311` | `0.639` | `1026006` | `79.4x` |
| `ic_plain_mitm` | `5` | `wide` | `0.439` | `0.300` | `0.438` | `0.476` | `0.534` | `0.344` | `0.547` | `331522` | `25.7x` |
| `ic_2core_lp1` | `2` | `narrow` | `0.802` | `0.146` | `0.802` | `0.816` | `0.866` | `0.347` | `0.868` | `10383972` | `803.9x` |
| `ic_2core_lp1` | `2` | `balanced` | `0.823` | `0.259` | `0.823` | `0.860` | `0.890` | `0.356` | `0.902` | `5474398` | `423.8x` |
| `ic_2core_lp1` | `2` | `wide` | `0.710` | `0.402` | `0.707` | `0.772` | `0.723` | `0.486` | `0.752` | `1668696` | `129.2x` |
| `ic_2core_lp1` | `3` | `narrow` | `0.688` | `0.244` | `0.688` | `0.694` | `0.746` | `0.361` | `0.744` | `5772262` | `446.9x` |
| `ic_2core_lp1` | `3` | `balanced` | `0.571` | `0.311` | `0.571` | `0.585` | `0.626` | `0.318` | `0.627` | `1730979` | `134.0x` |
| `ic_2core_lp1` | `3` | `wide` | `0.539` | `0.450` | `0.537` | `0.548` | `0.525` | `0.429` | `0.527` | `684046` | `53.0x` |
| `ic_2core_lp1` | `4` | `narrow` | `0.674` | `0.208` | `0.673` | `0.710` | `0.760` | `0.334` | `0.770` | `2990103` | `231.5x` |
| `ic_2core_lp1` | `4` | `balanced` | `0.626` | `0.256` | `0.625` | `0.686` | `0.724` | `0.312` | `0.743` | `1528048` | `118.3x` |
| `ic_2core_lp1` | `4` | `wide` | `0.561` | `0.345` | `0.559` | `0.627` | `0.657` | `0.357` | `0.675` | `614012` | `47.5x` |
| `ic_2core_lp1` | `5` | `narrow` | `0.803` | `0.146` | `0.802` | `0.820` | `0.869` | `0.251` | `0.871` | `4561474` | `353.1x` |
| `ic_2core_lp1` | `5` | `balanced` | `0.560` | `0.229` | `0.559` | `0.596` | `0.649` | `0.330` | `0.661` | `1044394` | `80.9x` |
| `ic_2core_lp1` | `5` | `wide` | `0.454` | `0.304` | `0.453` | `0.494` | `0.535` | `0.318` | `0.548` | `343510` | `26.6x` |

## 2. Optimal Arity `m*(p)` vs `cyclefree_pollard_rho` (`Stream A`)

| Curve | `bits(r)` | `m*` | Width | Best Solver | Best `ops30` | Rho `ops30` | `ops30` Gap | Wall `us` | Rho `us` | Wall Gap |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|
| `p4093` | `12` | `4` | `wide` | `ic_2core_lp1` | `26859` | `989` | `27.2x` | `102.0` | `96.1` | `1.1x` |
| `p16381` | `14` | `5` | `wide` | `ic_plain_mitm` | `51537` | `2163` | `23.8x` | `154.0` | `131.8` | `1.2x` |
| `p65537` | `16` | `4` | `wide` | `ic_2core_lp1` | `101230` | `2933` | `34.5x` | `549.8` | `162.1` | `3.4x` |
| `p262147` | `18` | `5` | `wide` | `ic_2core_lp1` | `229786` | `6960` | `33.0x` | `970.5` | `202.8` | `4.8x` |
| `p1048583` | `21` | `5` | `wide` | `ic_plain_mitm` | `331522` | `12917` | `25.7x` | `1529.4` | `262.9` | `5.8x` |

## 3. Independent Stream A' Replication (`balanced`, `4` targets/curve)

Stream A' `cyclefree_pollard_rho`: `total_ops30` slope **`0.463`** (`R^2=0.969`) `[pcc:unverified]`.

| Solver | `m` | `tot_o30` slope | `R^2` | `o30@20b` | Gap vs rho |
|---|---:|---:|---:|---:|---:|
| `ic_plain_mitm` | `2` | `0.854` | `0.998` | `45042722` | `4244.4x` |
| `ic_plain_mitm` | `3` | `0.625` | `0.995` | `2895319` | `272.8x` |
| `ic_plain_mitm` | `4` | `0.636` | `0.998` | `2035227` | `191.8x` |
| `ic_plain_mitm` | `5` | `0.422` | `0.946` | `806581` | `76.0x` |
| `ic_2core_lp1` | `2` | `0.751` | `0.995` | `4507744` | `424.8x` |
| `ic_2core_lp1` | `3` | `0.610` | `0.978` | `1720477` | `162.1x` |
| `ic_2core_lp1` | `4` | `0.704` | `0.996` | `1921436` | `181.1x` |
| `ic_2core_lp1` | `5` | `0.489` | `0.990` | `837065` | `78.9x` |

## 4. Key Takeaways (`[pcc:unverified]`)

- **Constant-factor `2`-core + `1LP` win scales strongly with `|B|`:** at `m=2`, `ic_2core_lp1` beats `ic_plain_mitm` by `8.15x` (`narrow`), `7.94x` (`balanced`), and `16.97x` (`wide`) in `ops30` at `p=1048583` `[pcc:unverified]`. At `m >= 4` where `|B| <= 32`, the win narrows to `1.0x-1.5x` `[pcc:unverified]`.
- **Arity-width trade-off:** widening `|B|` from `p^{1/(m+2)}` to `p^{1/m}` raises `la_ops30` slope (`0.363 -> 0.668` at `m=2, plain`) but cuts relation search sharply enough to win total cold `ops30` at every tested arity `m in {2,3,4,5}` across `12..20` bits `[pcc:unverified]`.
- **No rho crossover:** even the best grid cell at `20` bits (`m=5, wide`) remains `25.7x` above `cyclefree_pollard_rho` in `ops30` and `5.8x` above in wall time `[pcc:unverified]`.
- **Lean 4 proof:** `lean/FullWidthArityGrid.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) proves `7` theorems covering MITM split exactness, balanced-arity exponent identity, the `1/2` rho barrier, width monotonicity of LA, constant-speedup dominance preservation, and optimal-arity witness `[pcc:unverified]`.
