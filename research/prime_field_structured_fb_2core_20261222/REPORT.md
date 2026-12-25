# Report: `STRUCTURED-FB-2CORE-20261222`

**Verdict:** `H0_NOT_REJECTED` (null result for structured factor bases; positive control passed) `[pcc:unverified]`  
**Verification:** `576/576` (`100%`) `[x]G == Q` `[pcc:unverified]`  
**Total runtime:** `19.9756 s` (within `< 90 s` budget) `[pcc:unverified]`  
**Lean 4:** `8` proved theorems, `0 sorry`, standard axioms only (`propext`, `Quot.sound`) `[pcc:unverified]`

## 1. Summary

We tested whether three structured factor bases (`fb_scalar_ap`, `fb_x_window`, `fb_doubling_chain`) beat a pseudorandom factor base (`fb_random`) under blind `m=2` + `1LP` `2`-core `col_G`-pivot index calculus on ordinary (`j != 0, 1728`) prime-order curves `E(F_p)` at `p in {16, 18, 20}` bits across two independent deterministic streams (`stream_a`, `stream_a_prime`), compared against a `cyclefree_pollard_rho_w16` baseline and a `control_planted_linear` positive control.

No structured factor base met the frozen falsifier (`>= 1.25x` yield ratio OR `<= 0.80x` cold `total_ops30` ratio vs `fb_random` on both streams at `p = 20` bits):

- **`fb_x_window`** and **`fb_doubling_chain`** are indistinguishable from `fb_random` at `p = 20` bits (`0.8797x–0.9766x` yield ratio; `0.9502x–1.0885x` `ops30` ratio) `[pcc:unverified]`.
- **`fb_scalar_ap`** is **catastrophically worse** on `m=2` relation yield (`0.0391x` on `stream_a`, `0.0301x` on `stream_a_prime` at `p = 20` bits, a `25.6x–33.2x` loss) `[pcc:unverified]`, with yield ratio dropping roughly by half each time `K` doubles (`0.1210x/0.1832x` at `K=32`, `0.0795x/0.0784x` at `K=64`, `0.0391x/0.0301x` at `K=128`) `[pcc:unverified]`. Mechanistically, an arithmetic progression `{s_0 + i*d}*G` collapses distinct pairwise sums `±P_i ± P_j` from `Θ(K^2)` to `Θ(K)` (`|AP + AP| = 2K - 1`).
- **`control_planted_linear`** passed the positive-control gate on both streams at `p = 20` bits (`12.2344x` / `11.8045x` yield ratio; `0.7501x` / `0.7159x` `ops30` ratio) `[pcc:unverified]`, confirming the detector reliably flags genuine yield spikes.
- **`cyclefree_pollard_rho_w16`** remains `11.4636x–16.7896x` cheaper in `ops30` than all unplanted factor-base arms at `p = 20` bits `[pcc:unverified]`.

## 2. Frozen Falsifier Evaluation (`p = 20` bits, `K = 128`)

| Arm | Stream | Yield/probe | Yield ratio vs rand | Collapse trial | Full rels | LP rels | `ops30` | `ops30` vs rand | `ops30` vs rho | Wall ns |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `fb_random` | A | `0.032000` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `336` `[pcc:unverified]` | `14` `[pcc:unverified]` | `42964` `[pcc:unverified]` | `45843` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `11.4636x` `[pcc:unverified]` | `7603202.5` `[pcc:unverified]` |
| `fb_random` | A' | `0.033250` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `309` `[pcc:unverified]` | `15` `[pcc:unverified]` | `39498` `[pcc:unverified]` | `46582` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `15.1683x` `[pcc:unverified]` | `6610422.0` `[pcc:unverified]` |
| `fb_scalar_ap` | A | `0.001250` `[pcc:unverified]` | `0.0391x` `[pcc:unverified]` | `435` `[pcc:unverified]` | `0` `[pcc:unverified]` | `55589` `[pcc:unverified]` | `59808` `[pcc:unverified]` | `1.3046x` `[pcc:unverified]` | `14.9557x` `[pcc:unverified]` | `9814723.0` `[pcc:unverified]` |
| `fb_scalar_ap` | A' | `0.001000` `[pcc:unverified]` | `0.0301x` `[pcc:unverified]` | `374` `[pcc:unverified]` | `0` `[pcc:unverified]` | `47913` `[pcc:unverified]` | `51561` `[pcc:unverified]` | `1.1069x` `[pcc:unverified]` | `16.7896x` `[pcc:unverified]` | `7451728.5` `[pcc:unverified]` |
| `fb_x_window` | A | `0.030250` `[pcc:unverified]` | `0.9453x` `[pcc:unverified]` | `364` `[pcc:unverified]` | `15` `[pcc:unverified]` | `46465` `[pcc:unverified]` | `49898` `[pcc:unverified]` | `1.0885x` `[pcc:unverified]` | `12.4776x` `[pcc:unverified]` | `7532901.0` `[pcc:unverified]` |
| `fb_x_window` | A' | `0.030500` `[pcc:unverified]` | `0.9173x` `[pcc:unverified]` | `334` `[pcc:unverified]` | `13` `[pcc:unverified]` | `42747` `[pcc:unverified]` | `47107` `[pcc:unverified]` | `1.0113x` `[pcc:unverified]` | `15.3393x` `[pcc:unverified]` | `6638915.5` `[pcc:unverified]` |
| `fb_doubling_chain` | A | `0.031250` `[pcc:unverified]` | `0.9766x` `[pcc:unverified]` | `355` `[pcc:unverified]` | `14` `[pcc:unverified]` | `45433` `[pcc:unverified]` | `49384` `[pcc:unverified]` | `1.0772x` `[pcc:unverified]` | `12.3491x` `[pcc:unverified]` | `7403220.5` `[pcc:unverified]` |
| `fb_doubling_chain` | A' | `0.029250` `[pcc:unverified]` | `0.8797x` `[pcc:unverified]` | `332` `[pcc:unverified]` | `14` `[pcc:unverified]` | `42442` `[pcc:unverified]` | `44264` `[pcc:unverified]` | `0.9502x` `[pcc:unverified]` | `14.4135x` `[pcc:unverified]` | `6661820.0` `[pcc:unverified]` |
| `control_planted_linear` | A | `0.391500` `[pcc:unverified]` | `12.2344x` `[pcc:unverified]` | `500` `[pcc:unverified]` | `14` `[pcc:unverified]` | `32180` `[pcc:unverified]` | `34385` `[pcc:unverified]` | `0.7501x` `[pcc:unverified]` | `8.5984x` `[pcc:unverified]` | `5118553.5` `[pcc:unverified]` |
| `control_planted_linear` | A' | `0.392500` `[pcc:unverified]` | `11.8045x` `[pcc:unverified]` | `470` `[pcc:unverified]` | `9` `[pcc:unverified]` | `30324` `[pcc:unverified]` | `33348` `[pcc:unverified]` | `0.7159x` `[pcc:unverified]` | `10.8590x` `[pcc:unverified]` | `5110426.5` `[pcc:unverified]` |
| `cyclefree_pollard_rho_w16` | A | — | — | `973` `[pcc:unverified]` | — | — | `3999` `[pcc:unverified]` | `0.0872x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `316769.0` `[pcc:unverified]` |
| `cyclefree_pollard_rho_w16` | A' | — | — | `644` `[pcc:unverified]` | — | — | `3071` `[pcc:unverified]` | `0.0659x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `231920.5` `[pcc:unverified]` |

## 3. Scaling Summary (`p in {16, 18, 20}` bits)

| Bits (`K`) | `fb_scalar_ap` yield ratio (A / A') | `fb_x_window` yield ratio (A / A') | `fb_doubling_chain` yield ratio (A / A') | `fb_random` `ops30` vs rho (A / A') |
|---|---|---|---|---|
| `16` (`K=32`) | `0.1210x` / `0.1832x` `[pcc:unverified]` | `0.8662x` / `1.0382x` `[pcc:unverified]` | `0.8280x` / `0.9084x` `[pcc:unverified]` | `2.4857x` / `3.5462x` `[pcc:unverified]` |
| `18` (`K=64`) | `0.0795x` / `0.0784x` `[pcc:unverified]` | `1.0530x` / `0.8758x` `[pcc:unverified]` | `0.9470x` / `0.9412x` `[pcc:unverified]` | `5.1103x` / `7.2764x` `[pcc:unverified]` |
| `20` (`K=128`) | `0.0391x` / `0.0301x` `[pcc:unverified]` | `0.9453x` / `0.9173x` `[pcc:unverified]` | `0.9766x` / `0.8797x` `[pcc:unverified]` | `11.4636x` / `15.1683x` `[pcc:unverified]` |

Note: At `16` bits on `stream_a` only, `fb_doubling_chain` showed `0.7369x` `ops30` vs `fb_random`, which did not replicate on `stream_a_prime` (`1.0714x`) or at `18`/`20` bits `[pcc:unverified]`.

## 4. Lean 4 Formal Verification

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lean/StructuredFb.lean`) checks `8` theorems with `0 sorry` and standard axioms only (`propext`, `Quot.sound`) `[pcc:unverified]`:

- `ap_step_identity`, `ap_collapse_to_base`, `ap_difference_identity` (AP linear collapse when step `d` is known)
- `doubling_chain_step`, `doubling_chain_collapse_norm` (doubling-chain collapse from `l(i+1) = 2*l(i) mod r` to `l(0)`)
- `msum_pair_count_eq`, `msum_pair_count_mono`, `msum_sparse_not_full_coverage` (exact `2·K²` signed `m=2` pair-sum counting bound)

## 5. Limits & Interpretation

- Only `16..20`-bit ordinary prime-order curves (`4` curves × `4` targets per stream) were measured; larger curves remain untested.
- Factor-base sizes scale as `K = 32, 64, 128` (`~0.125·sqrt(r)`), where `1LP` birthday collisions dominate the graph closure while `m=2` full relations expose the `fb_scalar_ap` additive-energy collapse.
- `cyclefree_pollard_rho_w16` gap widens monotonically with bit size (`2.49x–3.55x` at `16b` to `11.46x–15.17x` at `20b`) `[pcc:unverified]`.
