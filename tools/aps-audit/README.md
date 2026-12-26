# Does the APS timing curve have a sharp threshold?

The published averages show accelerating growth. For m=5, a bend near 16 bits adds information beyond a quadratic trend in log time. A smooth transition also fits the evidence. The data cannot establish a sharp transition or identify the cost responsible.

## Evidence and scope

[Amadori, Pintore and Sala, §3.4, Table 2](https://ora.ox.ac.uk/objects/uuid:c99fdb39-f5b1-428d-999c-770b63363e25/files/m81898fbf2fe8a26f51f6c49f09faca6d) provides the 12 rows, verified by direct text comparison with table2.csv. Each APS mean summarizes 100 curves and 10 instances per curve. Each fit uses 12 means. No within-cell variances, trial counts or solver traces were available in this table. Absolute units cancel. PKM's per-system timings were excluded. No additional curve measurements were collected.

This is a retrospective study. Previous inspection motivated the question and candidate knot range. The protocol was written before the new simulations. It is not an independent preregistration. The earlier 66 omissions of two points heavily overlap and cannot be treated as 66 independent replications.

## Tests

For each baseline polynomial in bit size, add max(bit − k, 0) with its own coefficient. Score the largest fractional reduction in residual sum of squares across six knots. Orthogonal projection removes the fitted baseline. Dividing by residual energy removes common scale. Under each specified additive log-error model, simulate the null distribution of the maximum and adjust across all six baseline-by-series tests using Holm's method. See protocol.md. The scenarios are assumed, since the means do not identify their error distribution.

All linear baselines gave adjusted p ≤ 0.0093 under every scenario. For quadratic baselines the adjusted Monte Carlo results were

| m | Selected bit | Normal | Student t4 | Doubling SD | AR(1) |
|---|---:|---:|---:|---:|---:|
| 3 | 18 | .42779 | .45543 | .42775 | .69292 |
| 4 | 17 | .03162 | .03488 | .03252 | .18914 |
| 5 | 16 | .00345 | .00372 | .00363 | .03702 |

Only m=5 passed the quadratic comparison under all four scenarios. The test asks whether a hinge improves a specified quadratic. Many smooth curves can do that too. The selected bit is a grid estimate. The adjustments cannot remove bias from earlier exploration or account for all plausible noise structures.

## One-step prediction

Each fit used only earlier bit sizes to predict the next observation at 19, 20, 21 and 22 bits. Values are 2 raised to mean absolute log2 error. Smaller is better. The two bend models used a linear baseline with either a sharp hinge or a smooth approximation as described in the protocol.

| m | Linear | Quadratic | Sharp | Smooth |
|---|---:|---:|---:|---:|
| 3 | 1.463 | 1.116 | 1.205 | 1.180 |
| 4 | 2.153 | 1.227 | 1.177 | 1.175 |
| 5 | 4.499 | 1.401 | 1.143 | 1.084 |

Four overlapping forecasts cannot establish superiority. Their targets all follow the proposed bend for m=5, so they provide weak information about its precise shape. Do not extrapolate beyond the measured range.

## What would resolve the causal question?

The paper's total time combines setup, the number of attempted systems, and time spent on each. Multiple combinations give the same mean. Seek original per-instance records with curve identifiers, attempt counts, stage times, memory use and software provenance. With independent data, freeze competing models before inspection, separate between-curve from within-curve variation and estimate uncertainty by resampling whole curves. A change confined to the number of attempts would weaken a per-system cost explanation. A rise in per-system time with stable attempt counts would weaken the retries explanation. Distinguishing algebraic from hardware effects would still require independent instrumentation.

## Reproduce

Run `python audit.py` in this directory with NumPy (tested with 2.3.5). The script verifies the input digest, checks projected scores against direct least squares and tests the Holm calculation. It overwrites tests.csv and forecasts.csv. In tests.csv baseline 1 means linear and 2 means quadratic. The number of simulations is 100,000 per scenario, shared between tests. Seeds and model choices are in protocol.md.
