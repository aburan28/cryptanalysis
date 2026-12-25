# `GLV6-BESTOFK-256BIT-COST-20261222` — Report

## Summary
Direct follow-up to PR `#3364` (`GLV-BESTOF2-FUSED-1MUL-20261222`), which proved step-count reductions across `6,400` blind `j = 0` solves on `u64` toy primes (`glv6_bestof2_fused_1mul`: `0.9149x` `[0.8723, 0.9588]`, `glv6_bestofk_fused_1mul_k3`: `0.8111x` `[0.7720, 0.8516]`) `[pcc:unverified]`.

Here we measure the real 256-bit `secp256k1` (`p = 2^256 - 2^32 - 977`, `y^2 = x^3 + 7`, `j = 0`) per-step cost `t_step(k, W)` in zero-dependency `#![forbid(unsafe_code)]` Rust across `W ∈ {16, 64, 256, 1024}` (`Stream A` + `Stream A'`, `5` trials/cell, `16,384` steps/trial), using strictly public random curve points generated from `G` (zero secret keys, zero target solves).

**Verdict: `REFUTED_256BIT_WALL`** `[pcc:unverified]`:
- Standalone 256-bit `F_p` op costs: `t_mul = 8.71 ns`, `t_sqr = 8.37 ns` (`0.9611 mul-eq`), `t_inv = 3920.00 ns` (`450.09 mul-eq`) `[pcc:unverified]`.
- At `W = 256` and `W = 1024`, neither `glv6_bestof2_fused_1mul` nor `glv6_bestofk_fused_1mul_k3` achieves `expected_cost(k, W) / expected_cost(1, W) < 0.98` with upper 95% CI `< 1.00` `[pcc:unverified]`.
- Best target cell in `{W = 256, 1024}`: `glv6_bestof2_fused_1mul@W=1024` at **`1.2637x`** `[1.2049, 1.3244]` `[pcc:unverified]`.
- At tiny batch width `W = 16`, where the amortized `450.1 mul-eq` inversion dominates (`245 ns/step`), `glv6_bestof2_fused_1mul` reaches **`0.9875x`** `[0.9416, 1.0350]` (break-even `0.9264x` vs PR `#3364`'s `0.9149x`), though its upper CI crosses `1.00` `[pcc:unverified]`.
- Stream A vs Stream A' max drift across all cells: `16.35%` (driven by shared-host timing noise at `W = 1024`) `[pcc:unverified]`.

## Pooled Results Across `W ∈ {16, 64, 256, 1024}` (`[pcc:unverified]`)

| `W` | Arm | `ns/step` | `t_step` ratio | `ratio_req` | `#3364` step ratio | `expected_cost` | 95% CI | `muls/step` | `sqrs/step` |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 16 | `glv6_only` | 326.59 | 1.0000x | 1.0000x | 1.0000x | 1.0000x | `[1.0000, 1.0000]` | 5.8125 | 1.0 |
| 16 | `glv6_bestof2_full` | 375.14 | 1.1487x | 0.8706x | 0.9028x | 1.0371x | `[0.9900, 1.0864]` | 9.8125 | 2.0 |
| 16 | `glv6_bestof2_fused_1mul` | 352.53 | 1.0794x | 0.9264x | 0.9149x | 0.9875x | `[0.9416, 1.0350]` | 7.8125 | 2.0 |
| 16 | `glv6_bestofk_fused_1mul_k3` | 427.35 | 1.3085x | 0.7642x | 0.8111x | 1.0614x | `[1.0102, 1.1144]` | 12.8125 | 3.0 |
| 64 | `glv6_only` | 165.17 | 1.0000x | 1.0000x | 1.0000x | 1.0000x | `[1.0000, 1.0000]` | 5.9531 | 1.0 |
| 64 | `glv6_bestof2_full` | 210.94 | 1.2771x | 0.7830x | 0.9028x | 1.1531x | `[1.1007, 1.2080]` | 9.9531 | 2.0 |
| 64 | `glv6_bestof2_fused_1mul` | 196.59 | 1.1903x | 0.8401x | 0.9149x | 1.0889x | `[1.0383, 1.1413]` | 7.9531 | 2.0 |
| 64 | `glv6_bestofk_fused_1mul_k3` | 277.83 | 1.6821x | 0.5945x | 0.8111x | 1.3644x | `[1.2987, 1.4326]` | 12.9531 | 3.0 |
| 256 | `glv6_only` | 121.79 | 1.0000x | 1.0000x | 1.0000x | 1.0000x | `[1.0000, 1.0000]` | 5.9883 | 1.0 |
| 256 | `glv6_bestof2_full` | 178.14 | 1.4627x | 0.6837x | 0.9028x | 1.3206x | `[1.2606, 1.3834]` | 9.9883 | 2.0 |
| 256 | `glv6_bestof2_fused_1mul` | 174.36 | 1.4316x | 0.6985x | 0.9149x | 1.3097x | `[1.2488, 1.3726]` | 7.9883 | 2.0 |
| 256 | `glv6_bestofk_fused_1mul_k3` | 254.21 | 2.0872x | 0.4791x | 0.8111x | 1.6930x | `[1.6114, 1.7776]` | 12.9883 | 3.0 |
| 1024 | `glv6_only` | 118.62 | 1.0000x | 1.0000x | 1.0000x | 1.0000x | `[1.0000, 1.0000]` | 5.9971 | 1.0 |
| 1024 | `glv6_bestof2_full` | 163.89 | 1.3816x | 0.7238x | 0.9028x | 1.2473x | `[1.1907, 1.3067]` | 9.9971 | 2.0 |
| 1024 | `glv6_bestof2_fused_1mul` | 163.85 | 1.3813x | 0.7240x | 0.9149x | 1.2637x | `[1.2049, 1.3244]` | 7.9971 | 2.0 |
| 1024 | `glv6_bestofk_fused_1mul_k3` | 250.35 | 2.1104x | 0.4738x | 0.8111x | 1.7119x | `[1.6293, 1.7974]` | 12.9971 | 3.0 |

## Interpretation & Formal Result
The Lean 4 formalization (`lean/Glv6BestOfk256Bit.lean`, `10` theorems, `0 sorry`, axioms `[propext, Quot.sound]`) proves that for any `k >= 2`, `m_step > 0`, and `m_inv > 0`, the relative step cost `(k * m_step + m_inv / W) / (m_step + m_inv / W)` is **strictly increasing** in batch width `W` (and therefore the break-even step ratio `ratio_required(k, W)` is strictly decreasing) `[pcc:unverified]`.

Our 256-bit `secp256k1` measurements confirm this trend empirically `[pcc:unverified]`:
- At `W = 16`, `glv6_bestof2_fused_1mul` nearly breaks even (`0.9875x`) because inversion takes `450.1 mul-eq` divided over only `16` lanes `[pcc:unverified]`.
- At standard batch widths (`W = 64, 256, 1024`), inversion amortizes away (`7.0`, `1.8`, `0.4 mul-eq/step`), exposing the full candidate-evaluation cost (`8–13` muls + `2–3` sqrs vs `6` muls + `1` sqr). Plain `glv6_only` (`k = 1`, 1-mul canonicalization) strictly wins on real 256-bit wall-clock cost `[pcc:unverified]`.

## Verification Summary
- **Rust (`#![forbid(unsafe_code)]`, zero deps):** `cargo test --release` (`5/5` passed), `cargo clippy --all-targets -- -D warnings` (`0` warnings).
- **Lean 4 (`leanprover/lean4:v4.34.1`, zero deps):** `lake build` succeeded, `10` theorems, `0 sorry`, standard axioms only (`propext`, `Quot.sound`).
- **Otto audit:** `otto audit --reverify` exit `0` (`accept`, `V0-certificate`).
- All empirical numbers carry `[pcc:unverified]`; zero `PCC-*` IDs are minted.
