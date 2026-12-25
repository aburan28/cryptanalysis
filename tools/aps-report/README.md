# APS scaling study

Run `cargo test` and `cargo run --release` from this directory with Rust 1.85 or later. No dependencies or network required. Each run replaces the six files in reports/. Prebuilt reports are included.

[Amadori, Pintore and Sala, sections 3.1–3.4](https://ora.ox.ac.uk/objects/uuid:c99fdb39-f5b1-428d-999c-770b63363e25/files/m81898fbf2fe8a26f51f6c49f09faca6d) supply Table 2 in table2.csv and the heuristic models. Change the timing or size columns to study alternative scenarios, keeping the 12 rows, bit values and column order. Use positive timings and positive integer sizes near the ideal size.

## Reading the reports

- growth.svg divides each timing series by its 11-bit value. APS measures whole instances, PKM measures one system. The dashed rho line is theoretical square-root growth. Heights compare growth factors only. The manuscript gives no explicit timing unit.
- model.csv approximates p by 2^bits, the upper edge of each bit range. It shows ideal size p^(1/m) alongside the reported average size s. For balanced partitions the estimated maximum membership polynomial degree is ceil(s/m), assuming distinct coordinates. Variables and equations count the auxiliary variable and extra equation used at m = 4 and 5. The degree column does not estimate solving degree.
- Equation (12) estimates a success probability of (s/m)^m / p per trial in the sparse regime. Its reciprocal estimates APS trials. Section 3.3 estimates p m! / s^(m-1) PKM systems before linear algebra. Using average sizes in these nonlinear formulas is approximate. Counts omit the unknown cost per system.
- synthetic.csv times evaluation of independent toy systems. Each equation evaluates a dense univariate polynomial by Horner's rule and adds the product of adjacent variables in a ring. Inputs are 0.75 and coefficients are deterministic. Values are median nanoseconds per full evaluation over seven batches of 2 to 10,000 evaluations (batch size recorded per row), excluding construction. Machine load and compiler settings affect timings. No root finding, elliptic curve operations or key recovery are implemented.

## Interpretation

At m = 3 from 14 to 22 bits, reported APS time grows about 3,304-fold while square-root work grows 16-fold. The model predicts roughly constant trials at ideal size for fixed m. That leaves cost per trial as a major open question. Aggregate timings cannot isolate it or prove an asymptotic exponent.

## Timing sensitivity

trends.csv fits log2(time) against bit size by ordinary least squares with an intercept, weighting each Table 2 row equally. The factor per bit is 2 raised to the fitted slope. The last two columns give the smallest and largest factors after omitting one row at a time. These ranges measure sensitivity to individual rows. They are not confidence intervals.

For m = 5 the 11–16 bit factor of 1.401 is close to square-root growth (1.414). Omitting one row gives 1.363–1.415, straddling that reference. For 17–22 bits the factor is 3.410 with a range of 3.367–3.451. All three APS series show steeper growth in the later half even when one row is dropped. Table 2 lacks raw trial data to distinguish changing costs per system from changes in retries.

## Larger workloads and retrospective prediction

The synthetic grid covers 30 shapes through 1,024 equations of degree 1,024. Each row has one warmup before timing. The largest case has 1,049,600 floating-point coefficients. This measures evaluation only and has no equivalent curve bit size.

In validation.csv each prediction for bits 17 through 22 uses earlier observations from the same series. Frozen fits bits 11–16 once. Expanding refits all earlier rows. Recent4 refits the four preceding rows. Each fits a line to log2 time with an intercept. For the last two methods the prediction horizon is one bit. Frozen forecasts up to six bits ahead.

| Geometric mean multiplicative error | All 18 | m=3 | m=4 | m=5 |
|---|---:|---:|---:|---:|
| Frozen | 4.543 | 1.765 | 2.819 | 18.841 |
| Expanding | 2.062 | 1.338 | 1.774 | 3.691 |
| Recent4 | 1.268 | 1.139 | 1.219 | 1.470 |

Compute this metric as two raised to the mean absolute log2 error. A perfect fit scores 1. These are retrospective comparisons on a previously examined dataset. No target row enters its own fit. The four-point window was chosen after observing changing slopes and needs independent validation. No timings above 22 bits are inferred.

## Window sensitivity

From the repository root run `make aps-test` and `make aps-report`. Outputs land in `tools/aps-report/reports/`. The command reads embedded Table 2 observations only and requires no curve library or network.

windows.csv compares rolling fits using two through six preceding observations on identical 17–22 bit targets across three APS series. Each row gives the geometric mean and maximum multiplicative error across all 18 predictions. A synthetic exponential control should give 1 for every window. These overlapping samples measure sensitivity on the paper's data and cannot validate extrapolation.
