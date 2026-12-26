# Study pq-diem-20261208 — summary (seeds-in-use)

`[pcc:unverified]` — within-engine A/B, shared cloud container.

## Identity gate E0 (per cell, over base/comb/lp)

| P:seed | E0 | detail |
|---|---|---|
| 2003:1601178811 | PASS | equal |
| 2003:2774610071 | PASS | equal |
| 2003:3432585016 | PASS | equal |
| 8009:1601178811 | PASS | equal |
| 8009:2774610071 | PASS | equal |
| 8009:3432585016 | PASS | equal |
| 20011:1601178811 | PASS | equal |
| 20011:2774610071 | PASS | equal |
| 20011:3432585016 | PASS | equal |
| 40009:1601178811 | PASS | equal |
| 40009:2774610071 | PASS | equal |
| 40009:3432585016 | PASS | equal |
| 80021:1601178811 | n/a | only [] present |
| 80021:1807873187 | n/a | only [] present |
| 80021:2252159653 | n/a | only [] present |
| 80021:2774610071 | n/a | only [] present |
| 80021:3432585016 | n/a | only [] present |
| 80021:3913834117 | n/a | only [] present |

## Per-size medians and distance to rho (H2) / carry-over (H1)

| P | nb | base total | base s_total | comb/base total | lp/base total | base total / rho-model | base s_total / rho-model-s | comb improves | lp improves |
|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| 2003 | 16 | 62177592 | 1.33 | 1.07 | 1 | 49.6 | 74.1 | False | False |
| 8009 | 25 | 731289565 | 6.33 | 1.01 | 1 | 26.7 | 14.7 | False | False |
| 20011 | 29 | 8859827192 | 48.5 | 1 | 1 | 85.9 | 32.3 | False | False |
| 40009 | 30 | 18799360190 | 131 | 1 | 1 | 133 | 57 | False | False |
| 80021 | — | — | — | — | — | — | — | — | — |

## Seeds in use and dropped sizes (PREREG no-instance/no-recovery rule)

| P | seeds with a gated `base` arm |
|--:|---|
| 2003 | 3432585016, 1601178811, 2774610071 |
| 8009 | 3432585016, 1601178811, 2774610071 |
| 20011 | 3432585016, 1601178811, 2774610071 |
| 40009 | 3432585016, 1601178811, 2774610071 |
| 80021 | (none — dropped) |

- **P = 80021 dropped**: every arm of every measured and replacement seed (i=1..3 and i=4..6) reported no verified recovery; reported *not measured*. Refusal(s): refused: index calculus over F_80021 (q of 17 bits), genus 3: the smallest factor base (B = 1) has about 2^16.3 places (cap 2000) and needs about 2^16.9 relation trials; give a smaller field, or --bound with --force `[pcc:unverified]`

## H1 lever carry-over (headline) and H2 distance to rho — verdicts

- **P=2003** (nb 16): comb does not improve base (total ratio 1.07, robust S8/S32 False); lp does not improve base (total ratio 1); distance to rho (base total / rho-model) 49.6× — IC above matched rho. `[pcc:unverified]`
- **P=8009** (nb 25): comb does not improve base (total ratio 1.01, robust S8/S32 False); lp does not improve base (total ratio 1); distance to rho (base total / rho-model) 26.7× — IC above matched rho. `[pcc:unverified]`
- **P=20011** (nb 29): comb does not improve base (total ratio 1, robust S8/S32 False); lp does not improve base (total ratio 1); distance to rho (base total / rho-model) 85.9× — IC above matched rho. `[pcc:unverified]`
- **P=40009** (nb 30): comb does not improve base (total ratio 1, robust S8/S32 False); lp does not improve base (total ratio 1); distance to rho (base total / rho-model) 133× — IC above matched rho. `[pcc:unverified]`

## H4 where the cost is (descriptive; medians over seeds in use)

| P | nb | fb s | fb gops | rel s | rel gops | line smooth rate | LA s | LA mulmods | LA cols | wall s | outside s | e2e s | total |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 2003 | 16 | 9.6e-06 | 0 | 0.172 | 1519 | 0.501 | 0.224 | 7346730 | 1954 | 0.426 | 0.9 | 1.33 | 62177592 |
| 8009 | 25 | 3.92e-05 | 0 | 0.393 | 2418 | 0.501 | 2.38 | 525681262 | 7861 | 2.77 | 3.56 | 6.33 | 731289565 |
| 20011 | 29 | 0.000205 | 0 | 0.856 | 2800 | 0.499 | 38.1 | 8343016254 | 19496 | 39 | 9.42 | 48.5 | 8859827192 |
| 40009 | 30 | 0.000415 | 0 | 1.43 | 2922 | 0.499 | 111 | 17766855162 | 39218 | 113 | 19.4 | 131 | 18799360190 |

## A/A replay — pass 2 vs pass 1 (repeatability, seed 3432585016)

| P | arm | total identical | group_ops identical | mulmods identical | s(p1) | s(p2) | s ratio p2/p1 |
|--:|---|:--|:--|:--|--:|--:|--:|
| 2003 | base | True | True | True | 1.33 | 1.51 | 1.13 |
| 2003 | comb | True | True | True | 1.42 | 1.5 | 1.05 |
| 2003 | lp | True | True | True | 1.41 | 1.42 | 1 |
| 2003 | rhop | True | True | True | 0.0203 | 0.0214 | 1.05 |
| 2003 | rho | True | True | True | 0.107 | 0.107 | 1 |
| 8009 | base | True | True | True | 6.66 | 7.23 | 1.09 |
| 8009 | comb | True | True | True | 6.79 | 7.29 | 1.07 |
| 8009 | lp | True | True | True | 6.53 | 7.05 | 1.08 |
| 8009 | rhop | True | True | True | 0.0203 | 0.0217 | 1.07 |
| 8009 | rho | True | True | True | 6.89 | 7.4 | 1.07 |
| 20011 | base | True | True | True | 48.5 | 43 | 0.886 |
| 20011 | comb | True | True | True | 48.5 | 44.6 | 0.92 |
| 20011 | lp | True | True | True | 44.5 | 43.9 | 0.986 |
| 20011 | rhop | True | True | True | 0.0206 | 0.0229 | 1.11 |
| 20011 | rho | True | True | True | 2.68 | 2.7 | 1.01 |
| 40009 | base | True | True | True | 132 | 124 | 0.941 |
| 40009 | comb | True | True | True | 127 | 133 | 1.05 |
| 40009 | lp | True | True | True | 131 | 126 | 0.962 |
| 40009 | rhop | True | True | True | 0.0223 | 0.0222 | 0.993 |
| 40009 | rho | True | True | True | 228 | 253 | 1.11 |

## H3 scaling (OLS slope on log q, seed bootstrap 95% CI, B=2000)

- base total slope: 1.99  [1.9, 2.01]
- base seconds slope: 1.57  [1.53, 1.59]
- rho model total slope: 1.62  [-0.0655, 2.98]
- the base-IC and rho-model scaling CIs overlap; "grows more slowly" is **not** stated. `[pcc:unverified]`

