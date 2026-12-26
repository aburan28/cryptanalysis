# Study pq-fold-20261209 — summary (seeds-in-use)

`[pcc:unverified]` — within-engine A/B (fold vs --no-fold), one shared cloud container.

## Identity gate E0 (per cell, over fold/nofold; excludes columns_in)

| model:P:seed | E0 | detail |
|---|---|---|
| picard:1009:269372172 | PASS | equal |
| picard:1009:3450205160 | PASS | equal |
| picard:1009:3905605652 | PASS | equal |
| picard:2011:269372172 | PASS | equal |
| picard:2011:3450205160 | PASS | equal |
| picard:2011:3905605652 | PASS | equal |
| picard:4021:269372172 | PASS | equal |
| picard:4021:3450205160 | PASS | equal |
| picard:4021:3905605652 | PASS | equal |
| picard:6007:269372172 | PASS | equal |
| picard:6007:3450205160 | PASS | equal |
| picard:6007:3905605652 | PASS | equal |
| picard:8011:269372172 | PASS | equal |
| picard:8011:3450205160 | PASS | equal |
| picard:8011:3905605652 | PASS | equal |
| quartic-y4:1009:269372172 | PASS | equal |
| quartic-y4:1009:3450205160 | PASS | equal |
| quartic-y4:1009:3905605652 | PASS | equal |

## H1 — ablation: what the existing default-ON fold buys vs --no-fold (medians)

The fold is default-ON in the shipped engine (Amendment 1): this is a mechanism/ablation measurement of what the fold buys, NOT an
improvement over the baseline of record (the default/folded config). `fold reduces` means folded total+seconds below --no-fold. `[pcc:unverified]`

| model:P | m | nb | fold/nofold cols | fold/nofold mulmods | fold/nofold total | seeds lower | fold reduces (ablation)? | robust? |
|---|--:|--:|--:|--:|--:|--:|:--|:--|
| picard:1009 | 3 | 17 | 0.335 | 0.451 | 1 | 0 | False | False |
| picard:2011 | 3 | 27 | 0.333 | 0.316 | 0.962 | 3 | True | True |
| picard:4021 | 3 | 26 | 0.333 | 0.267 | 0.805 | 3 | True | True |
| picard:6007 | 3 | 31 | 0.333 | 0.265 | 0.626 | 1 | False | True |
| picard:8011 | 3 | 19 | 0.333 | 0.234 | 0.43 | 0 | False | True |
| quartic-y4:1009 | 4 | 20 | 0.25 | 0.218 | 1.03 | 0 | False | False |

## H2 — distance to matched rho; FOLDED (default) arm is the headline (distance remaining)

| model:P | nb | fold total/rho | fold s/meas-rho | nofold total/rho (ablation ref) | fold narrows vs nofold? |
|---|--:|--:|--:|--:|:--|
| picard:1009 | 17 | 4.66 | 4.37 | 4.65 | False |
| picard:2011 | 27 | 0.346 | 0.318 | 0.36 | True |
| picard:4021 | 26 | 0.492 | 0.413 | 0.611 | True |
| picard:6007 | 31 | 0.163 | 0.377 | 0.261 | True |
| picard:8011 | 19 | 11.5 | 16.8 | 26.7 | True |
| quartic-y4:1009 | 20 | 1.67 | 1.98 | 1.63 | False |

## H4 — where the cost is, and the LA-vs-relation-collection share test (medians)

Amendment 1: the "LA overtakes relation collection as q grows" hypothesis is tested directly by the two share columns
(LA share = linear_algebra.mulmods/total; rel-collection share = field_ops.index_calculus.mul/total). A crossover shows as
the LA share rising past the rel share along the ladder. `[pcc:unverified]`

| model:P | arm | nb | rel s | LA s | LA mulmods | ic_mul | LA share | rel share | LA cols | LA rows | e2e s | total |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| picard:1009 | nofold | 17 | 0.331 | 0.0268 | 720350 | 40502167 | 0.0175 | 0.983 | 947 | 971 | 0.727 | 41222517 |
| picard:1009 | fold | 17 | 0.346 | 0.015 | 324751 | 41006912 | 0.00786 | 0.992 | 317 | 971 | 0.718 | 41331663 |
| picard:2011 | nofold | 27 | 0.559 | 0.203 | 6579327 | 69004788 | 0.0869 | 0.912 | 2079 | 2103 | 1.39 | 75688520 |
| picard:2011 | fold | 27 | 0.512 | 0.0712 | 2077265 | 70708346 | 0.0285 | 0.971 | 693 | 2103 | 1.15 | 72785611 |
| picard:4021 | nofold | 26 | 0.576 | 0.845 | 39957611 | 87230755 | 0.327 | 0.715 | 3948 | 3972 | 2.45 | 122013511 |
| picard:4021 | fold | 26 | 0.583 | 0.429 | 10670617 | 88306741 | 0.109 | 0.899 | 1316 | 3972 | 1.95 | 98183895 |
| picard:6007 | nofold | 31 | 0.665 | 1.37 | 127897446 | 116443124 | 0.518 | 0.471 | 5836 | 5860 | 3.49 | 246989110 |
| picard:6007 | fold | 31 | 0.686 | 1.36 | 33952088 | 118802603 | 0.219 | 0.768 | 1945 | 5860 | 3.5 | 154736228 |
| picard:8011 | nofold | 19 | 0.503 | 2.08 | 356477262 | 114111593 | 0.758 | 0.242 | 8200 | 8224 | 4.33 | 470588855 |
| picard:8011 | fold | 19 | 0.557 | 3.02 | 83582908 | 118814251 | 0.413 | 0.587 | 2733 | 8224 | 5.51 | 202397159 |
| quartic-y4:1009 | nofold | 20 | 0.723 | 0.0515 | 1427683 | 81195369 | 0.0173 | 0.983 | 1052 | 1076 | 1.4 | 82622104 |
| quartic-y4:1009 | fold | 20 | 0.715 | 0.0144 | 311928 | 84466724 | 0.00368 | 0.996 | 263 | 1076 | 1.38 | 84792180 |

## A/A replay — pass 2 vs pass 1 (repeatability, seed 269372172)

| model:P | arm | total identical | group_ops identical | mulmods identical | s ratio p2/p1 |
|---|---|:--|:--|:--|--:|
| picard:1009 | nofold | True | True | True | 0.992 |
| picard:1009 | fold | True | True | True | 0.993 |
| picard:1009 | rhop | True | True | True | 0.98 |
| picard:1009 | rho | True | True | True | 0.966 |
| picard:2011 | nofold | True | True | True | 1.23 |
| picard:2011 | fold | True | True | True | 0.977 |
| picard:2011 | rhop | True | True | True | 1.06 |
| picard:2011 | rho | True | True | True | 0.962 |
| picard:4021 | nofold | True | True | True | 0.873 |
| picard:4021 | fold | True | True | True | 0.981 |
| picard:4021 | rhop | True | True | True | 1.08 |
| picard:4021 | rho | True | True | True | 0.866 |
| picard:6007 | nofold | True | True | True | 0.967 |
| picard:6007 | fold | True | True | True | 0.974 |
| picard:6007 | rhop | True | True | True | 1.02 |
| picard:6007 | rho | True | True | True | 0.946 |
| picard:8011 | nofold | True | True | True | 1.21 |
| picard:8011 | fold | True | True | True | 1.2 |
| picard:8011 | rhop | True | True | True | 1.41 |
| picard:8011 | rho | True | True | True | 1.08 |
| quartic-y4:1009 | nofold | True | True | True | 0.997 |
| quartic-y4:1009 | fold | True | True | True | 0.974 |
| quartic-y4:1009 | rhop | True | True | True | 0.997 |
| quartic-y4:1009 | rho | True | True | True | 0.964 |

## H3 scaling (picard ladder; OLS slope on log q, seed bootstrap 95% CI)

- nofold total slope: 1.11 [0.902, 1.18]
- fold total slope: 0.737 [0.525, 0.785]
- nofold seconds slope (point): 0.86

