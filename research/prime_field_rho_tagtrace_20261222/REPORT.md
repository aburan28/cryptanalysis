# Report: RHO-TAGTRACE-VS-BATCHED-20261222

Exploratory empirical report. Every empirical number and claim below is tagged
`[pcc:unverified]`; zero `PCC-*` IDs are minted.

## 1. Falsifier Verdict

**Verdict: `REFUTED`** `[pcc:unverified]`.

Pre-registered falsifier: `tag_trace_r_adding` achieves `< 0.90x` total charged
`F_p` ops (at `inv_w` in `{10, 30}`) or `< 0.90x` wall-clock `ns/solve` vs
`plain_dp_rho` across `>= 2/3` primes at `W >= 16` `[pcc:unverified]`.

Summary at `W >= 16` (primes below `0.90x`):
- `W=16`: ops10 `0/3`, ops30 `0/3`, ns `0/3` `[pcc:unverified]`
- `W=32`: ops10 `0/3`, ops30 `0/3`, ns `0/3` `[pcc:unverified]`
- `W=64`: ops10 `0/3`, ops30 `0/3`, ns `0/3` `[pcc:unverified]`
- `W=256`: ops10 `0/3`, ops30 `0/3`, ns `0/3` `[pcc:unverified]`

## 2. Headline Metrics

- Exact blind recovery: `10800/10800` (`100.0%`) across all `54` cells `[pcc:unverified]`.
- `tag_trace_r_adding / plain_dp_rho` mean `ops30` ratio at `W=1`: `4.800x` `[pcc:unverified]`.
- `tag_trace_r_adding / plain_dp_rho` mean `ops30` ratio at `W=16`: `15.622x` `[pcc:unverified]`.
- `tag_trace_r_adding / plain_dp_rho` mean wall `ns/solve` ratio at `W=16`: `3.092x` `[pcc:unverified]`.
- `best_of_2_shared_pm / plain_dp_rho` mean `ops30` ratio at `W=16`: `0.760x` `[pcc:unverified]`.
- `best_of_2_shared_pm / plain_dp_rho` mean wall `ns/solve` ratio at `W=16`: `0.864x` `[pcc:unverified]`.
- Scaling slope (`log2 steps / log2 n` at `W=16`): `plain_dp_rho` `0.552`, `tag_trace_r_adding` `0.547`, `best_of_2_shared_pm` `0.552` (expected `0.50`) `[pcc:unverified]`.
- A/A replicate control (`p262147`, `W=16`, `n=200`): exact op-count match `True`, wall-clock ratio `1.0068x` `[pcc:unverified]`.

## 3. Mechanism & Formal Proof

Once Montgomery batch inversion reaches `W >= 16`, the per-step inversion cost
`c_inv / W` drops below `1.9` mul-equivalents (at `inv_w=30`) and `0.7`
mul-equivalents (at `inv_w=10`). The lazy-affine tag-tracing walk replaces
per-step inversions with mixed Jacobian additions (`8M + 3S` plus tag lookup,
tag recomputation, and periodic Montgomery batch recovery every `8` steps),
which exceeds Montgomery-batched affine addition (`5M + 1S + (inv_w - 3)/W`).
The zero-dependency Lean 4 proof in `lean/TagTraceCost.lean` (`leanprover/lean4:v4.34.1`,
`0 sorry`, standard axioms only) establishes `[pcc:unverified]` the exact crossover condition
`batch_le_tag_iff` and the concrete inequalities at `W=16` and `W=1`.

## 4. Full 54-Cell Panel

All numbers in the table below are exploratory measurements `[pcc:unverified]`.

| Curve | W | Method | Recovered | Steps/solve | Inv/solve | Ops10/solve | Ops30/solve | ns/step | ns/solve | Ops30 ratio | ns ratio |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p65537` | 1 | `plain_dp_rho` | 200/200 | 376.1 | 376.04 | 4888 | 12409 | 385.1 | 144826 | 1.000x | 1.000x |
| `p65537` | 1 | `tag_trace_r_adding` | 200/200 | 3148.5 | 393.56 | 46350 | 54221 | 108.5 | 341749 | 4.369x | 2.360x |
| `p65537` | 1 | `best_of_2_shared_pm` | 200/200 | 220.3 | 220.31 | 3305 | 7711 | 579.5 | 127675 | 0.621x | 0.882x |
| `p65537` | 8 | `plain_dp_rho` | 200/200 | 381.3 | 48.08 | 2634 | 3596 | 394.7 | 150523 | 1.000x | 1.000x |
| `p65537` | 8 | `tag_trace_r_adding` | 200/200 | 3467.5 | 54.18 | 48393 | 49476 | 105.7 | 366606 | 13.759x | 2.436x |
| `p65537` | 8 | `best_of_2_shared_pm` | 200/200 | 238.5 | 30.22 | 2130 | 2734 | 609.9 | 145481 | 0.760x | 0.967x |
| `p65537` | 16 | `plain_dp_rho` | 200/200 | 432.5 | 27.50 | 2810 | 3360 | 434.2 | 187766 | 1.000x | 1.000x |
| `p65537` | 16 | `tag_trace_r_adding` | 200/200 | 3859.8 | 30.16 | 53646 | 54250 | 108.3 | 418201 | 16.147x | 2.227x |
| `p65537` | 16 | `best_of_2_shared_pm` | 200/200 | 259.8 | 16.66 | 2215 | 2548 | 667.1 | 173292 | 0.758x | 0.923x |
| `p65537` | 32 | `plain_dp_rho` | 200/200 | 496.4 | 16.00 | 3136 | 3456 | 509.1 | 252701 | 1.000x | 1.000x |
| `p65537` | 32 | `tag_trace_r_adding` | 200/200 | 4190.7 | 16.37 | 58126 | 58453 | 118.3 | 495723 | 16.912x | 1.962x |
| `p65537` | 32 | `best_of_2_shared_pm` | 200/200 | 298.0 | 9.79 | 2498 | 2694 | 740.6 | 220684 | 0.779x | 0.873x |
| `p65537` | 64 | `plain_dp_rho` | 200/200 | 590.8 | 9.76 | 3709 | 3904 | 647.4 | 382503 | 1.000x | 1.000x |
| `p65537` | 64 | `tag_trace_r_adding` | 200/200 | 4733.4 | 9.24 | 65546 | 65731 | 137.2 | 649248 | 16.836x | 1.697x |
| `p65537` | 64 | `best_of_2_shared_pm` | 200/200 | 327.9 | 5.61 | 2756 | 2868 | 1032.4 | 338572 | 0.735x | 0.885x |
| `p65537` | 256 | `plain_dp_rho` | 200/200 | 674.4 | 3.17 | 4465 | 4528 | 1416.8 | 955538 | 1.000x | 1.000x |
| `p65537` | 256 | `tag_trace_r_adding` | 200/200 | 6481.9 | 3.17 | 89407 | 89470 | 214.1 | 1388063 | 19.759x | 1.453x |
| `p65537` | 256 | `best_of_2_shared_pm` | 200/200 | 371.0 | 1.96 | 3370 | 3409 | 2704.2 | 1003289 | 0.753x | 1.050x |
| `p262147` | 1 | `plain_dp_rho` | 200/200 | 681.6 | 681.55 | 8860 | 22491 | 305.0 | 207853 | 1.000x | 1.000x |
| `p262147` | 1 | `tag_trace_r_adding` | 200/200 | 6436.6 | 804.57 | 94777 | 110868 | 104.4 | 672073 | 4.929x | 3.233x |
| `p262147` | 1 | `best_of_2_shared_pm` | 200/200 | 484.6 | 484.60 | 7269 | 16961 | 404.3 | 195938 | 0.754x | 0.943x |
| `p262147` | 8 | `plain_dp_rho` | 200/200 | 796.1 | 99.97 | 5487 | 7487 | 264.8 | 210836 | 1.000x | 1.000x |
| `p262147` | 8 | `tag_trace_r_adding` | 200/200 | 7170.2 | 112.03 | 100107 | 102348 | 90.3 | 647326 | 13.670x | 3.070x |
| `p262147` | 8 | `best_of_2_shared_pm` | 200/200 | 494.7 | 62.30 | 4405 | 5651 | 370.8 | 183446 | 0.755x | 0.870x |
| `p262147` | 16 | `plain_dp_rho` | 200/200 | 948.0 | 59.73 | 6129 | 7324 | 262.9 | 249221 | 1.000x | 1.000x |
| `p262147` | 16 | `tag_trace_r_adding` | 200/200 | 7638.4 | 59.67 | 106228 | 107421 | 88.8 | 678114 | 14.668x | 2.721x |
| `p262147` | 16 | `best_of_2_shared_pm` | 200/200 | 573.8 | 36.33 | 4867 | 5594 | 366.7 | 210422 | 0.764x | 0.844x |
| `p262147` | 32 | `plain_dp_rho` | 200/200 | 1086.2 | 34.41 | 6803 | 7491 | 276.4 | 300184 | 1.000x | 1.000x |
| `p262147` | 32 | `tag_trace_r_adding` | 200/200 | 8797.4 | 34.37 | 122109 | 122797 | 91.5 | 804693 | 16.393x | 2.681x |
| `p262147` | 32 | `best_of_2_shared_pm` | 200/200 | 644.6 | 20.61 | 5344 | 5757 | 443.9 | 286161 | 0.768x | 0.953x |
| `p262147` | 64 | `plain_dp_rho` | 200/200 | 1280.0 | 20.51 | 7921 | 8331 | 341.7 | 437446 | 1.000x | 1.000x |
| `p262147` | 64 | `tag_trace_r_adding` | 200/200 | 10606.1 | 20.71 | 147050 | 147464 | 99.9 | 1059927 | 17.701x | 2.423x |
| `p262147` | 64 | `best_of_2_shared_pm` | 200/200 | 801.3 | 13.02 | 6595 | 6855 | 552.4 | 442643 | 0.823x | 1.012x |
| `p262147` | 256 | `plain_dp_rho` | 200/200 | 1663.5 | 7.04 | 10435 | 10576 | 735.8 | 1223951 | 1.000x | 1.000x |
| `p262147` | 256 | `tag_trace_r_adding` | 200/200 | 14755.8 | 7.21 | 204175 | 204319 | 141.0 | 2080255 | 19.320x | 1.700x |
| `p262147` | 256 | `best_of_2_shared_pm` | 200/200 | 981.2 | 4.32 | 8250 | 8336 | 1187.5 | 1165157 | 0.788x | 0.952x |
| `p1048583` | 1 | `plain_dp_rho` | 200/200 | 1565.6 | 1565.56 | 20352 | 51663 | 208.9 | 327106 | 1.000x | 1.000x |
| `p1048583` | 1 | `tag_trace_r_adding` | 200/200 | 15297.7 | 1912.21 | 225376 | 263620 | 89.1 | 1362914 | 5.103x | 4.167x |
| `p1048583` | 1 | `best_of_2_shared_pm` | 200/200 | 1154.6 | 1154.61 | 17319 | 40411 | 239.3 | 276284 | 0.782x | 0.845x |
| `p1048583` | 8 | `plain_dp_rho` | 200/200 | 1772.2 | 221.96 | 12197 | 16636 | 164.8 | 291977 | 1.000x | 1.000x |
| `p1048583` | 8 | `tag_trace_r_adding` | 200/200 | 16270.7 | 254.23 | 227302 | 232386 | 82.7 | 1345903 | 13.969x | 4.610x |
| `p1048583` | 8 | `best_of_2_shared_pm` | 200/200 | 1067.0 | 133.76 | 9481 | 12157 | 218.1 | 232707 | 0.731x | 0.797x |
| `p1048583` | 16 | `plain_dp_rho` | 200/200 | 2001.9 | 125.58 | 12912 | 15424 | 163.3 | 326866 | 1.000x | 1.000x |
| `p1048583` | 16 | `tag_trace_r_adding` | 200/200 | 17593.6 | 137.45 | 244823 | 247572 | 80.4 | 1414301 | 16.051x | 4.327x |
| `p1048583` | 16 | `best_of_2_shared_pm` | 200/200 | 1201.7 | 75.59 | 10166 | 11678 | 224.1 | 269361 | 0.757x | 0.824x |
| `p1048583` | 32 | `plain_dp_rho` | 200/200 | 2336.4 | 73.55 | 14584 | 16055 | 175.0 | 408799 | 1.000x | 1.000x |
| `p1048583` | 32 | `tag_trace_r_adding` | 200/200 | 20326.4 | 79.40 | 282301 | 283889 | 79.7 | 1619789 | 17.682x | 3.962x |
| `p1048583` | 32 | `best_of_2_shared_pm` | 200/200 | 1342.0 | 42.41 | 11078 | 11927 | 256.1 | 343652 | 0.743x | 0.841x |
| `p1048583` | 64 | `plain_dp_rho` | 200/200 | 2841.0 | 44.88 | 17454 | 18352 | 201.4 | 572206 | 1.000x | 1.000x |
| `p1048583` | 64 | `tag_trace_r_adding` | 200/200 | 23265.3 | 45.44 | 322799 | 323707 | 84.5 | 1965050 | 17.639x | 3.434x |
| `p1048583` | 64 | `best_of_2_shared_pm` | 200/200 | 1545.5 | 24.68 | 12637 | 13130 | 329.1 | 508601 | 0.715x | 0.889x |
| `p1048583` | 256 | `plain_dp_rho` | 200/200 | 3845.6 | 15.55 | 23588 | 23899 | 401.3 | 1543208 | 1.000x | 1.000x |
| `p1048583` | 256 | `tag_trace_r_adding` | 200/200 | 31365.1 | 15.31 | 434651 | 434957 | 107.6 | 3375537 | 18.200x | 2.187x |
| `p1048583` | 256 | `best_of_2_shared_pm` | 200/200 | 2145.4 | 8.91 | 17632 | 17811 | 656.1 | 1407647 | 0.745x | 0.912x |
