# PAIRING-RECOST-K36-20261222 — Report

- **Experiment ID:** `PAIRING-RECOST-K36-20261222`
- **Lead:** `LEAD-TRF-pairing-target-field-recost`
- **Branch:** `research/prime-pairing-recost-k36-20261222`
- **Bench record:** `benchmarks/records/20261222T2102Z-pairing-recost-k36-20261222.json`
- **Lean 4 formalization:** [PairingBilinearTransfer.lean](lean/PairingBilinearTransfer.lean) (`0 sorry`, axiom `[propext]`) `[pcc:unverified]`
- **Status note:** Every empirical number and claim below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Executive Summary & Falsifier Verdict
We tested both (A) empirical small embedding-degree (`k in {3, 4, 6}`) Tate-pairing transfer into `mu_r subset F_{p^k}^*` with `Z[x]/(x^k - c)` smooth-element index calculus against `cyclefree_pollard_rho` on `E(F_p)` at subgroup order `r >= 10^4`, and (B) the leading-term exTNFS/STNFS `L_{p^k}[1/3, c]` target-field security margin relative to `sqrt(r)` Pollard rho across seven deployed curves `[pcc:unverified]`.

- **Pre-registered Falsifier F1 (Empirical, `k in {3, 4, 6}` at `r >= 10^4`):** **TRIGGERED.** On every curve (`r = 10069, 10169, 10177`), the Tate-pairing transfer solver fails to beat `cyclefree_pollard_rho`, hitting the `25,000`-trial relation-collection cap at `204.38×`, `348.05×`, and `788.79×` the mean Pollard rho `F_p`-mul-equivalent cost (conservative measured lower bounds because relation collection reached only `3/71`, `4/121`, and `2/366` rows) `[pcc:unverified]`.
- **Pre-registered Falsifier F2 (Analytical, `L_Q[1/3, (48/9)^{1/3}] < 80` bits):** **NOT TRIGGERED.** No audited curve drops below `80` bits under `c = (48/9)^{1/3}` (`MNT4-298` is lowest at `84.20` bits; under the aggressive Kim–Barbulescu `c = (32/9)^{1/3}` sensitivity, `MNT4-298` drops to `73.56` bits) `[pcc:unverified]`.

![Summary Figure](REPORT.svg)

## 2. Part A — Empirical `k in {3, 4, 6}` Tate Transfer Blind DLP (`r >= 10^4`)
All curves satisfy `y^2 = x^3 + ax + b` over `F_p`, exact embedding degree `k = ord_r(p)`, non-degeneracy `e_T(G, S) != 1`, order `e_T(G, S)^r == 1`, and exact bilinearity `e_T([m]G, S) == e_T(G, S)^m` for all `5` frozen multipliers `[pcc:unverified]`. `cyclefree_pollard_rho` (32-branch `r`-adding walk, Brent cycle-free collision detection, zero oracle) recovered `15/15` blind discrete logs (`5/5` per curve) and passed `3/3` identical-seed A/A determinism controls `[pcc:unverified]`.

| Curve | `k` | `p` | `r` | `f(x)` | Bilin. | 2× Tate `F_p` mul-eq | Rho Mean `F_p` mul-eq | A/A | Tate-IC Rels (`25k` trials) | Tate-IC `F_p` mul-eq (LB) | Ratio vs Rho (LB) |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `k3_main_r10069` | 3 | 184146577 | 10069 | `x^3 - 3` | 5/5 | 5,194 | 48,570.8 | pass | 3 / 71 | 9,926,865 | 204.38× `[pcc:unverified]` |
| `k4_main_r10169` | 4 | 129941821 | 10169 | `x^4 - 2` | 5/5 | 9,232 | 47,975.8 | pass | 4 / 121 | 16,698,099 | 348.05× `[pcc:unverified]` |
| `k6_main_r10177` | 6 | 25925593 | 10177 | `x^6 - 10` | 5/5 | 22,218 | 45,578.8 | pass | 2 / 366 | 35,952,039 | 788.79× `[pcc:unverified]` |

- Computing two reduced Tate pairings alone (`Miller loop + final exp`) already consumes `10.7%` (`k=3`), `19.2%` (`k=4`), and `48.7%` (`k=6`) of the entire mean `cyclefree_pollard_rho` budget `[pcc:unverified]`.
- Because relation collection remained incomplete after `25,000` trials (`3/71`, `4/121`, `2/366`), the reported `tate_ic` totals (`9.93M`, `16.70M`, `35.95M` `F_p` mul-eq) are strict measured lower bounds on full blind recovery cost; `F_r` linear algebra cost is zero until full rank is reached `[pcc:unverified]`.
- Note on `inv_cost_muls`: `OpCounter::total_mul_eq` charges each `F_p` mul and sqr as `1` and each `F_p` inversion as `32` `F_p` muls consistently across both solvers `[pcc:unverified]`.

## 3. Part B — Analytical exTNFS/STNFS Target-Field Recost
Leading-term estimate: `log2 L_Q[1/3, c] = (c / ln 2) * (ln Q)^(1/3) * (ln ln Q)^(2/3)` with `Q = p^k`, evaluated at `c_STNFS = (48/9)^(1/3) = 1.747161`, `c_GNFS = (64/9)^(1/3) = 1.922999`, and `c_KB = (32/9)^(1/3) = 1.526286` (no finite-size `o(1)` adjustment) `[pcc:unverified]`.

| Curve | `p` bits | `r` bits | `k` | `log2(Q)` | `sqrt(r)` Rho bits | `L(48/9)` bits | `L(64/9)` bits | `L(32/9)` KB bits | Bottleneck (`48/9`) | `< 80` (`48/9`) | `< 80` (`32/9`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| `BN254` | 254 | 254 | 12 | 3048 | 127.0 | 125.64 | 138.28 | 109.75 | `target_field` | no | no `[pcc:unverified]` |
| `BLS12-381` | 381 | 255 | 12 | 4572 | 127.5 | 148.85 | 163.83 | 130.03 | `pollard_rho` | no | no `[pcc:unverified]` |
| `BLS12-377` | 377 | 253 | 12 | 4524 | 126.5 | 148.20 | 163.11 | 129.46 | `pollard_rho` | no | no `[pcc:unverified]` |
| `BW6-761` | 761 | 377 | 6 | 4566 | 188.5 | 148.77 | 163.74 | 129.96 | `target_field` | no | no `[pcc:unverified]` |
| `MNT4-298` | 298 | 298 | 4 | 1192 | 149.0 | 84.20 | 92.68 | 73.56 | `target_field` | no | **yes** `[pcc:unverified]` |
| `MNT6-298` | 298 | 298 | 6 | 1788 | 149.0 | 100.23 | 110.31 | 87.56 | `target_field` | no | no `[pcc:unverified]` |
| `P-256` | 256 | 256 | `~r-1` | `>10^78` | 128.0 | `>>10^25` | `>>10^25` | `>>10^25` | `pollard_rho` | no | no `[pcc:unverified]` |

## 4. Formal Verification & Limitations
- **Lean 4 (`leanprover/lean4:v4.34.1`):** `PairingBilinearTransfer.lean` proves `pairing_nsmul_eq_npow`, `dlp_instance_transfers`, `recovered_exponent_mod_eq`, and `non_degenerate_injective_on_range` with `0 sorry` and only standard axiom `[propext]` `[pcc:unverified]`.
- **Rust (`1.98.0`):** Zero-dependency `#![forbid(unsafe_code)]` crate passes `cargo test --release` (`4/4`) and `cargo clippy --all-targets -- -D warnings` `[pcc:unverified]`.
- **Limitations:** Part A uses centered lifts without lattice reduction (LLL) or tower-NFS sieving, and Part B reports pure leading-term `L_Q[1/3, c]` without finite-size `o(1)` terms (e.g., Kim–Barbulescu / Barbulescu–Duquesne concrete parameter refinements lower `BN254` below `125.64` bits in practice) `[pcc:unverified]`.
