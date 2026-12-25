# SIG-D6-SYZYGY-CASCADE-20261222 — Report

**Experiment ID:** `SIG-D6-SYZYGY-CASCADE-20261222`
**Leads:** `LEAD-ICE-syzygy-cascade-signatures` + `LEAD-ICE-chained-semaev-dreg-vs-semiregular`
**Branch:** `research/prime-sig-d6-syzygy-20261222`
**Claim Tier:** `toy` ($n \in \{6, 9, 12, 15\}$, $D \in \{2, 3, 4, 5, 6\}$; supports no cryptographic-scale ECDLP security claim).
**Ledger / Tagging:** All empirical claims carry `[pcc:unverified]`. Zero `PCC-*` IDs minted.

## 1. Executive Summary

- **Repaired Boolean-ring trivial-syzygy subtractor (`P1`, `P2`):** Zero soundness violations across all 472 exact $\mathbb{F}_2$ runs (`soundness_violations = 0`) `[pcc:unverified]`. Every Koszul generator $m(f_j e_i + f_i e_j)$ and every Boolean idempotent/Frobenius generator $m(f_j + 1) e_j$ lies strictly in $\ker(\Phi_D)$ `[pcc:unverified]`.
- **Planted-syzygy positive control (`P1`):** Exact unit slope `+1.000000` for both degree-2 planted syzygies (`0, 1, 2, 3` -> excess `0, 1, 2, 3` at $D = 2$) and degree-3 linear-multiplier Koszul syzygies (`0, 1, 2, 3` -> excess `0, 1, 2, 3` at $D = 3$) `[pcc:unverified]`.
- **Formal verification (Lean 4 `v4.34.1`):** Zero-dependency proof in [BooleanSyzygy.lean](file:///home/adamburan/work/wt-sig-d6-syzygy-20261222/research/prime_field_sig_d6_syzygy_20261222/lean/BooleanSyzygy.lean) proves `koszul_syzygy`, `idempotent_syzygy`, `frobenius_add`, `shifted_koszul_syzygy`, and `shifted_idempotent_syzygy` with `0 sorry` and zero non-standard axioms `[pcc:unverified]`.
- **Pre-registered falsifier verdict:** **NOT TRIGGERED (`falsifier_triggered: false`)** `[pcc:unverified]`. At $D = 6$, the mean excess $\Delta N_{\mathrm{syz}}(n, 6) = N_{\mathrm{syz}}^{\mathrm{S3}} - N_{\mathrm{syz}}^{\mathrm{null}}$ is `+0.2` ($n=6$), `-0.6` ($n=9$), `+117.8` ($n=12$), and `+212.2` ($n=15$), which is **not strictly monotonic** across $n$ due to the dip at $n = 9$ where full-rank collapse occurs `[pcc:unverified]`. Moreover, the effective $d_{\mathrm{reg}}$ deficit at $n = 15$ is `0` (`chained_s3` does **not** collapse earlier than `shape_matched_null`) `[pcc:unverified]`.
- **Diagnostic finding on `chained_s3` vs `shape_matched_null`:** Below collapse at $n = 15$ ($D = 2, 3, 4$), `shape_matched_null` yields **exact `0.0`** non-rewritable syzygies (variance `0.0`), while `chained_s3` carries genuine Weil-descended algebraic syzygies (`0.4` at $D=2$, `10.6` at $D=3$, `161.2` at $D=4$) `[pcc:unverified]`. However, these syzygies are **rank-hurting**, leaving `s3_hilbert_mean` **higher** than `null_hilbert_mean` at $D = 4$ (`406.6` vs `246.0`), $D = 5$ (`244.6` vs `1.0`), and $D = 6$ (`1.6` vs `1.0`) `[pcc:unverified]`.
- **A/A target-point variance (`P5`):** At $n = 15, D = 6$, the Otto lab decision reports `chained_s3` summed `n_syz = 27696` vs `baseline = 26635` (`+39,834` ppm, `+3.98%`, decision `supported` on the single-cell $n=15, D=6$ contrast), while the independent A/A replicate summed `n_syz = 25842` (mean difference `aa_diff_nsyz = +745.4` between `aa_a` and `aa_b`, driven by seed `2202` reaching `trivial_rank = 18486` vs `13623..13632`) `[pcc:unverified]`. Thus between-target variance exceeds the primary S3-vs-null gap at $n = 15, D = 6$ `[pcc:unverified]`.

## 2. Exact Census Summary (`n in {6,9,12,15}`, `D in {2..6}`)

All values below are means over 5 paired seeds per arm (`SEEDS.json`), exact $\mathbb{F}_2$ arithmetic, `[pcc:unverified]`.

| $n$ | $D$ | cols | rows | S3 rank | Null rank | S3 `triv_rk` | S3 $N_{\mathrm{syz}}$ | Null $N_{\mathrm{syz}}$ | $\Delta N_{\mathrm{syz}}$ | Null var | S3 $H_D$ | Null $H_D$ | Bool series | Fröberg series |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 2 | 22 | 18 | 11.2 | 12.0 | 2.2 | 1.0 | 0.2 | +0.8 | 0.2 | 10.8 | 10.0 | 2 | 6 |
| 6 | 3 | 42 | 72 | 37.8 | 40.2 | 17.8 | 7.4 | 5.2 | +2.2 | 4.2 | 4.2 | 1.8 | -12 | 4 |
| 6 | 4 | 57 | 172 | 54.2 | 55.8 | 72.2 | 33.6 | 30.6 | +3.0 | 304.8 | 2.8 | 1.2 | -13 | 1 |
| 6 | 5 | 63 | 282 | 60.2 | 61.8 | 192.2 | 20.6 | 12.2 | +8.4 | 300.2 | 2.8 | 1.2 | 24 | 0 |
| 6 | 6 | 64 | 354 | 61.2 | 62.8 | 289.0 | 0.2 | 0.0 | +0.2 | 0.0 | 2.8 | 1.2 | 36 | 0 |
| 9 | 2 | 46 | 27 | 21.0 | 22.4 | 2.8 | 1.4 | 0.0 | +1.4 | 0.0 | 25.0 | 23.6 | 14 | 21 |
| 9 | 3 | 130 | 162 | 113.6 | 117.2 | 36.6 | 4.6 | 1.2 | +3.4 | 0.7 | 16.4 | 12.8 | -14 | 35 |
| 9 | 4 | 256 | 582 | 256.0 | 255.4 | 228.2 | 81.0 | 80.6 | +0.4 | 315.3 | 0.0 | 0.6 | -84 | 35 |
| 9 | 5 | 382 | 1422 | 382.0 | 381.4 | 866.0 | 148.8 | 131.8 | +17.0 | 4818.7 | 0.0 | 0.6 | -28 | 21 |
| 9 | 6 | 466 | 2556 | 466.0 | 465.4 | 2064.8 | 0.0 | 0.6 | -0.6 | 1.8 | 0.0 | 0.6 | 266 | 7 |
| 12 | 2 | 79 | 24 | 18.4 | 18.6 | 0.6 | 0.2 | 0.0 | +0.2 | 0.0 | 60.6 | 60.4 | 44 | 55 |
| 12 | 3 | 299 | 222 | 176.4 | 181.8 | 13.8 | 5.4 | 0.0 | +5.4 | 0.0 | 122.6 | 117.2 | 44 | 165 |
| 12 | 4 | 794 | 1168 | 752.0 | 792.6 | 189.4 | 138.6 | 97.2 | +41.4 | 357.2 | 42.0 | 1.4 | -209 | 330 |
| 12 | 5 | 1586 | 4083 | 1586.0 | 1584.6 | 1448.0 | 851.0 | 838.2 | +12.8 | 18825.2 | 0.0 | 1.4 | -627 | 462 |
| 12 | 6 | 2510 | 10320 | 2510.0 | 2508.6 | 6549.8 | 943.4 | 825.6 | +117.8 | 129955.3 | 0.0 | 1.4 | 176 | 462 |
| 15 | 2 | 121 | 15 | 14.6 | 15.0 | 0.0 | 0.4 | 0.0 | +0.4 | 0.0 | 106.4 | 106.0 | 90 | 105 |
| 15 | 3 | 576 | 240 | 229.4 | 240.0 | 0.0 | 10.6 | 0.0 | +10.6 | 0.0 | 346.6 | 336.0 | 230 | 455 |
| 15 | 4 | 1941 | 1815 | 1534.4 | 1695.0 | 119.4 | 161.2 | 0.0 | +161.2 | 0.0 | 406.6 | 246.0 | -90 | 1365 |
| 15 | 5 | 4944 | 8640 | 4699.4 | 4943.0 | 1902.6 | 2038.0 | 1777.0 | +261.0 | 0.5 | 244.6 | 1.0 | -2022 | 3003 |
| 15 | 6 | 9949 | 29115 | 9947.4 | 9948.0 | 13628.4 | 5539.2 | 5327.0 | +212.2 | 0.5 | 1.6 | 1.0 | -3550 | 5005 |

## 3. Planted-Syzygy Positive Control

| Control | Multiplicity $c$ | Measured $\Delta N_{\mathrm{syz}}$ (mean, 3 seeds) | Fitted Slope | Soundness Violations |
|---|---:|---:|---:|---:|
| `planted_syzygy_d2` ($D=2$) | 0, 1, 2, 3 | 0.0, 1.0, 2.0, 3.0 `[pcc:unverified]` | `+1.000000` `[pcc:unverified]` | 0 `[pcc:unverified]` |
| `planted_syzygy_d3` ($D=3$, linear multipliers) | 0, 1, 2, 3 | 0.0, 1.0, 2.0, 3.0 `[pcc:unverified]` | `+1.000000` `[pcc:unverified]` | 0 `[pcc:unverified]` |

## 4. Verification & Reproducibility

- **Rust engine:** Zero-dependency `#![forbid(unsafe_code)]` crate in [native/src/main.rs](file:///home/adamburan/work/wt-sig-d6-syzygy-20261222/research/prime_field_sig_d6_syzygy_20261222/native/src/main.rs); `cargo test --release` passes `7/7` tests and `cargo clippy --all-targets -- -D warnings` exits `0` `[pcc:unverified]`.
- **Lean 4 proof:** [BooleanSyzygy.lean](file:///home/adamburan/work/wt-sig-d6-syzygy-20261222/research/prime_field_sig_d6_syzygy_20261222/lean/BooleanSyzygy.lean) checked with `leanprover/lean4:v4.34.1`, `0 sorry`, zero axioms `[pcc:unverified]`.
- **Otto audit:** `otto_lab/` contains 17 ledger entries; `otto audit --reverify` exits `0` with chain intact and every decision re-derived (`head sha256:3bcc832530751fb45542a1288827b09213f4079ce1f58dc82d9abe0780e8649f`) `[pcc:unverified]`.
- **Bench record:** `benchmarks/records/20261222T0653Z-sig-d6-syzygy-cascade.json` closed `measured` with `commit_dirty: false` `[pcc:unverified]`.
- **Plots:** [REPORT.svg](file:///home/adamburan/work/wt-sig-d6-syzygy-20261222/research/prime_field_sig_d6_syzygy_20261222/REPORT.svg) and [REPORT.pdf](file:///home/adamburan/work/wt-sig-d6-syzygy-20261222/research/prime_field_sig_d6_syzygy_20261222/REPORT.pdf).
