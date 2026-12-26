# MULTI-TARGET-BATCH-IC-20261222: Pure `m = 5` Batch IC vs Independent & Shared-DP Multi-Target Rho

- **Solves:** `6138/6138` (`100%`) verified `[x_j]G == Q_j` across Stream A and independent Stream A' in `931 ms` (`--release`, peak RSS `3912 KiB`) `[pcc:unverified]`
- **Falsifier verdict:** **NOT TRIGGERED (NULL CONFIRMED)** — `m5_pure_batch_ic` (zero miss-collision cache) **never** beats true shared-DP `rho_multitarget_shared` in total wall-clock `ns` AND `ops30` at `p = 24` bits for any `K in {1, 4, 16, 64, 256}` (best `p = 24` ratios vs `rho_multitarget_shared`: `1.23x` wall / `1.82x` `ops30` at `K = 64` Stream A; `1.22x` wall at `K = 256` / `1.95x` `ops30` at `K = 64` Stream A') `[pcc:unverified]`
- **Secondary finding:** `m5_pure_batch_ic` **decisively beats** `rho_independent_k` (`O(K * sqrt(n))`) at `p = 24` bits once `K >= 64` (`0.29x` wall / `0.53x` `ops30` at `K = 64`, `0.26x` wall / `0.55x` `ops30` at `K = 256` Stream A) `[pcc:unverified]`
- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.

## Stream A (`p = 20, 22, 24` bits, `K in {1, 4, 16, 64, 256}`)

| Bits | `K` | `ic_us` | `ri_us` | `rm_us` | `ic/ri` wall | `ic/rm` wall | `ic_o30` | `ri_o30` | `rm_o30` | `ic/ri` `o30` | `ic/rm` `o30` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `20` | `1` | `719.5` | `266.5` | `282.0` | `2.70x` | `2.55x` | `205533` | `9992` | `47695` | `20.57x` | `4.31x` |
| `20` | `4` | `637.8` | `1045.4` | `404.1` | `0.61x` | `1.58x` | `197562` | `50889` | `50937` | `3.88x` | `3.88x` |
| `20` | `16` | `1094.1` | `4287.6` | `1115.1` | `0.26x` | `0.98x` | `366506` | `243041` | `141217` | `1.51x` | `2.60x` |
| `20` | `64` | `3872.1` | `17360.3` | `3409.5` | `0.22x` | `1.14x` | `1327670` | `978594` | `302899` | `1.36x` | `4.38x` |
| `20` | `256` | `13522.2` | `67731.0` | `13388.8` | `0.20x` | `1.01x` | `4138837` | `3858735` | `847093` | `1.07x` | `4.89x` |
| `22` | `1` | `1163.1` | `390.9` | `235.7` | `2.98x` | `4.94x` | `320031` | `38682` | `17714` | `8.27x` | `18.07x` |
| `22` | `4` | `1551.4` | `1444.7` | `739.8` | `1.07x` | `2.10x` | `449332` | `110995` | `167131` | `4.05x` | `2.69x` |
| `22` | `16` | `2789.9` | `5838.8` | `1769.3` | `0.48x` | `1.58x` | `862884` | `485775` | `366717` | `1.78x` | `2.35x` |
| `22` | `64` | `4765.3` | `23600.1` | `4664.5` | `0.20x` | `1.02x` | `1482015` | `1929295` | `672181` | `0.77x` | `2.20x` |
| `22` | `256` | `18710.8` | `92099.2` | `15772.3` | `0.20x` | `1.19x` | `6086473` | `8034380` | `1770971` | `0.76x` | `3.44x` |
| `24` | `1` | `3507.6` | `531.7` | `322.3` | `6.60x` | `10.88x` | `881327` | `74730` | `47103` | `11.79x` | `18.71x` |
| `24` | `4` | `3256.2` | `2105.2` | `1400.8` | `1.55x` | `2.32x` | `899913` | `331799` | `415967` | `2.71x` | `2.16x` |
| `24` | `16` | `4654.6` | `7451.4` | `2879.9` | `0.62x` | `1.62x` | `1242500` | `1028065` | `526937` | `1.21x` | `2.36x` |
| `24` | `64` | `8483.9` | `29700.8` | `6876.5` | `0.29x` | `1.23x` | `2123495` | `3982375` | `1164706` | `0.53x` | `1.82x` |
| `24` | `256` | `31916.6` | `121043.0` | `22998.3` | `0.26x` | `1.39x` | `8479443` | `15401761` | `3361833` | `0.55x` | `2.52x` |

## Independent Stream A' (`p = 20, 22, 24` bits, `K in {1, 4, 16, 64, 256}`)

| Bits | `K` | `ic_us` | `ri_us` | `rm_us` | `ic/ri` wall | `ic/rm` wall | `ic_o30` | `ri_o30` | `rm_o30` | `ic/ri` `o30` | `ic/rm` `o30` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `20` | `1` | `669.8` | `249.3` | `214.8` | `2.69x` | `3.12x` | `211057` | `5946` | `21169` | `35.50x` | `9.97x` |
| `20` | `4` | `521.1` | `1014.5` | `433.9` | `0.51x` | `1.20x` | `168236` | `29911` | `58009` | `5.62x` | `2.90x` |
| `20` | `16` | `1569.5` | `4208.1` | `1090.3` | `0.37x` | `1.44x` | `515531` | `194785` | `131165` | `2.65x` | `3.93x` |
| `20` | `64` | `3426.2` | `17420.2` | `3370.0` | `0.20x` | `1.02x` | `1168843` | `1014211` | `280933` | `1.15x` | `4.16x` |
| `20` | `256` | `11751.4` | `70442.8` | `12013.2` | `0.17x` | `0.98x` | `4019977` | `4056407` | `661175` | `0.99x` | `6.08x` |
| `22` | `1` | `1632.5` | `312.3` | `262.7` | `5.23x` | `6.21x` | `489218` | `14032` | `35562` | `34.86x` | `13.76x` |
| `22` | `4` | `1305.3` | `1330.0` | `727.5` | `0.98x` | `1.79x` | `405950` | `92208` | `165086` | `4.40x` | `2.46x` |
| `22` | `16` | `2479.3` | `5453.2` | `1521.7` | `0.45x` | `1.63x` | `785456` | `404134` | `278833` | `1.94x` | `2.82x` |
| `22` | `64` | `5515.7` | `23733.0` | `4752.5` | `0.23x` | `1.16x` | `1730177` | `1968449` | `644183` | `0.88x` | `2.69x` |
| `22` | `256` | `17682.7` | `93285.1` | `14968.2` | `0.19x` | `1.18x` | `5652218` | `8006679` | `1387159` | `0.71x` | `4.07x` |
| `24` | `1` | `3821.2` | `466.8` | `636.9` | `8.19x` | `6.00x` | `1026361` | `61544` | `165952` | `16.68x` | `6.18x` |
| `24` | `4` | `3422.9` | `2018.3` | `1312.3` | `1.70x` | `2.61x` | `917749` | `319346` | `364408` | `2.87x` | `2.52x` |
| `24` | `16` | `4124.5` | `7499.7` | `2432.9` | `0.55x` | `1.70x` | `1123701` | `1066282` | `558902` | `1.05x` | `2.01x` |
| `24` | `64` | `8309.0` | `30003.5` | `6557.0` | `0.28x` | `1.27x` | `2354161` | `4191380` | `1207633` | `0.56x` | `1.95x` |
| `24` | `256` | `28559.1` | `119230.3` | `23403.7` | `0.24x` | `1.22x` | `8024214` | `15419212` | `3606037` | `0.52x` | `2.23x` |

## Crossover `K*(p)` Summary (`[pcc:unverified]`)

| Bits | Stream | `K*` wall vs `rho_ind` | `K*` `o30` vs `rho_ind` | Best `ic/rm` wall (`K`) | Best `ic/rm` `o30` (`K`) | Beat `rho_mt` both? |
|---:|---|---:|---:|---:|---:|---|
| `20` | `A` | `4` | `>256` | `0.98x` (`K=16`) | `2.60x` (`K=16`) | `NO` |
| `20` | `Ap` | `4` | `256` | `0.98x` (`K=256`) | `2.90x` (`K=4`) | `NO` |
| `22` | `A` | `16` | `64` | `1.02x` (`K=64`) | `2.20x` (`K=64`) | `NO` |
| `22` | `Ap` | `4` | `64` | `1.16x` (`K=64`) | `2.46x` (`K=4`) | `NO` |
| `24` | `A` | `16` | `64` | `1.23x` (`K=64`) | `1.82x` (`K=64`) | `NO` |
| `24` | `Ap` | `16` | `64` | `1.22x` (`K=256`) | `1.95x` (`K=64`) | `NO` |

## Key Findings (`[pcc:unverified]`)

- **Pure `m = 5` setup vs marginal query cost (`p = 24`, Stream A, `K = 256`):** one-time setup (`tb + fb_solve + la`) is `3399.7 us` (`868299` `ops30`), while all `256` online queries total `28516.9 us` (`7611144` `ops30`), i.e. **`111.4 us` / `29731` `ops30` per target** (`4.55` trials/target) `[pcc:unverified]`.
- **Amortization beats independent rho cleanly:** against `rho_independent_k` (`O(K * sqrt(n))`), pure `m = 5` IC crosses over at **`K* = 16`** (wall) and **`K* = 64`** (`ops30`) at `p = 24` bits in both streams, reaching **`3.8x`–`4.2x` wall speedup** and **`1.8x`–`1.9x` fewer `ops30`** at `K = 256` `[pcc:unverified]`.
- **True shared-DP multi-target rho dominates across the full range:** against `rho_multitarget_shared` (`O(sqrt(K * n))`), the ratio `ic / rm` exhibits the exact U-shaped curve predicted by Lean 4 theorem `ic_beats_sqrt_kn_expand` — falling from `18.71x` (`K = 1`) to a minimum of **`1.82x` `ops30`** (`K = 64`, Stream A), then **turning back up** to **`2.52x`** at `K = 256` as linear `K * t_q` overtakes sublinear `sqrt(K * n)` `[pcc:unverified]`.
- **Lean 4 formalization:** `lean/MultiTargetBatchIC.lean` (`leanprover/lean4:v4.34.1`, `7` theorems, `0` warnings, `0 sorry`, standard axioms only) proves `ic_beats_rho_ind_iff`, `ic_never_beats_rho_ind_of_ge`, `ic_beats_rho_ind_mono`, `ic_beats_sqrt_kn_expand`, `ic_beats_sqrt_kn_upper_bound`, `ic_beats_sqrt_kn_lower_bound`, and `ic_impossible_when_setup_times_query_ge_n` `[pcc:unverified]`.
