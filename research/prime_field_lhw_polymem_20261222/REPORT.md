# LHW-POLYMEM-COLLISION-20261222: Report

**Experiment ID:** `LHW-POLYMEM-COLLISION-20261222` (`LEAD-RHO-lhw-polymem-collision-walks` / `EXP-LHW-b49bc6`)
**Verdict:** **FALSIFIED** `[pcc:unverified]`
**Curve:** `E(F_p): y^2 = x^3 + x + 234` over `p = 33,554,467` (`25.00` bits), prime order `r = 33,562,153` (`25.00` bits), generator `G = (2, 32122201)` `[pcc:unverified]`
**Evidence status:** All empirical numbers in this report carry `[pcc:unverified]`; zero `PCC-*` IDs minted.

## 1. Executive Summary

We tested whether a constant-memory Floyd collision walk (`lhw_polymem_rho`) over hash-realizable low-weight jump sums (`[a]G` vs `Q - [b]G` with `wt(a) = floor(w/2)` and `wt(b) = ceil(w/2)`) meets the pre-registered efficiency bound `median steps <= 2.5 * sqrt(C(m, w))` while keeping `< 10` dynamic stored curve-point entries across `m in {20, 24}`, `w in {4, 5}` `[pcc:unverified]`.

- **Exact recovery (P1):** `100%` blind recovery across all three arms (`270/270` primary targets plus `30/30` A/A replicate targets on `m20_w5`, `0` mismatches) `[pcc:unverified]`.
- **Pre-registered falsifier (P2):** **FALSIFIED** `[pcc:unverified]`. Although `lhw_polymem_rho` kept exactly `4` dynamic stored entries (`< 10`) in every cell `[pcc:unverified]`, its median step ratio `steps / sqrt(C(m, w))` on the four focal cells was `44.24x` (`m20_w4`), `29.85x` (`m20_w5`), `46.71x` (`m24_w4`), and `68.35x` (`m24_w5`) — all well above `2.5x` `[pcc:unverified]`.
- **Mechanism:** Because `L_0 = {[a]G : wt(a) = w_1}` and `L_1 = {Q - [b]G : wt(b) = w_2}` intersect in only `C(w, w_1)` states while a memoryless Floyd walk hits a birthday collision in `O(sqrt(|L_0| + |L_1|))` steps, almost every collision is a useless same-side collision (`11.0` to `97.5` median same-side collisions per target across the grid) requiring a full salt restart `[pcc:unverified]`.
- **Generic baseline comparison (P3):** `lhw_mitm_reference` beat `cyclefree_pollard_rho` across all `9` cells (`1.05x` to `2.76x * sqrt(C(m, w))` using `28` to `220` dynamic entries) `[pcc:unverified]`. `lhw_polymem_rho` beat generic rho on the smaller cells (`m16_w4` to `m24_w4`), but lost to generic rho in both steps and `F_p` operations at `m20_w6` (`9,013.0` vs `6,586.0` steps; `230,326` vs `80,234` `F_p` ops), `m24_w5` (`14,091.0` vs `7,142.0` steps; `290,502` vs `85,995` `F_p` ops), and `m24_w6` (`17,554.0` vs `6,796.5` steps; `448,369` vs `82,626` `F_p` ops) `[pcc:unverified]`.

## 2. Full Grid Results (`30` targets/cell)

| Cell | `sqrt(C)` | Poly Med | Poly / `sqrt(C)` | Poly Mem (dyn / base) | Poly Same-Side | Poly `F_p` | MITM Med | MITM / `sqrt(C)` | MITM Mem (dyn / base) | MITM `F_p` | Rho Med | Rho Mem (dyn / base) | Rho `F_p` |
| --- | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | :---: | ---: |
| `m16_w4` | `42.7` | `838.0` | `19.64x` | `4 / 16` | `11.0` | `13,262` | `56.0` | `1.31x` | `28 / 16` | `1,294` | `7,477.5` | `1,029 / 16` | `89,362` `[pcc:unverified]` |
| `m16_w5` | `66.1` | `2,669.5` | `40.39x` | `4 / 16` | `28.5` | `54,039` | `130.5` | `1.97x` | `28 / 16` | `3,300` | `6,879.5` | `1,279 / 16` | `83,144` `[pcc:unverified]` |
| `m16_w6` | `89.5` | `4,406.0` | `49.24x` | `4 / 16` | `26.5` | `112,520` | `223.5` | `2.50x` | `56 / 16` | `6,143` | `6,755.0` | `1,037 / 16` | `81,784` `[pcc:unverified]` |
| `m20_w4` | `69.6` | `3,079.5` | `44.24x` | `4 / 20` | `37.0` | `47,831` | `73.0` | `1.05x` | `45 / 20` | `1,549` | `9,338.0` | `1,272 / 16` | `108,818` `[pcc:unverified]` |
| `m20_w5` | `124.5` | `3,716.5` | `29.85x` | `4 / 20` | `31.0` | `77,322` | `263.5` | `2.12x` | `45 / 20` | `6,806` | `7,761.5` | `1,175 / 16` | `92,150` `[pcc:unverified]` |
| `m20_w6` | `196.9` | `9,013.0` | `45.78x` | `4 / 20` | `43.5` | `230,326` | `544.0` | `2.76x` | `120 / 20` | `14,108` | `6,586.0` | `857 / 16` | `80,234` `[pcc:unverified]` |
| `m24_w4` | `103.1` | `4,814.5` | `46.71x` | `4 / 24` | `45.0` | `75,172` | `213.0` | `2.07x` | `66 / 24` | `3,597` | `8,328.5` | `1,207 / 16` | `98,339` `[pcc:unverified]` |
| `m24_w5` | `206.2` | `14,091.0` | `68.35x` | `4 / 24` | `97.5` | `290,502` | `539.5` | `2.62x` | `66 / 24` | `14,597` | `7,142.0` | `781 / 16` | `85,995` `[pcc:unverified]` |
| `m24_w6` | `366.9` | `17,554.0` | `47.85x` | `4 / 24` | `60.5` | `448,369` | `771.5` | `2.10x` | `220 / 24` | `19,724` | `6,796.5` | `1,103 / 16` | `82,626` `[pcc:unverified]` |

`lhw_polymem_rho` step inflation relative to `lhw_mitm_reference` ranged from `14.10x` (`m20_w5`) to `42.18x` (`m20_w4`) `[pcc:unverified]`.

## 3. Formal Verification & Controls

- **Lean 4 (`lean/LhwCollision.lean`, `leanprover/lean4:v4.34.1`):** Zero dependencies, zero `sorry`, standard axioms `[propext, Quot.sound]` only. Proves `split_weight_bound` (`choose m1 w1 * choose m2 w2 <= choose (m1 + m2) (w1 + w2)`), `half_split_weight_bound`, `additive_repr_count_symm`, and `sumRow_eq_pow_two`, plus concrete grid checks `[pcc:unverified]`.
- **Rust (`native/src/main.rs`):** `#![forbid(unsafe_code)]`, zero external crates; `cargo test --release` (`3/3` passed) and `cargo clippy --all-targets -- -D warnings` (clean) `[pcc:unverified]`.
- **A/A control (`m20_w5`, `30` targets, `90` rows):** `0` mismatches across all recorded scalars, step counts, restarts, collision counts, memory entries, and `F_p` operation counters `[pcc:unverified]`.
- **Runtime:** `1,077 ms` total for all `270` primary targets plus `30` A/A replicate targets in release mode `[pcc:unverified]`.

## 4. Visualization

See [REPORT.svg](REPORT.svg) and [REPORT.pdf](REPORT.pdf).
