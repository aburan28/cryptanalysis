# Quadratic displacement of the elliptic addition kernel

**Classification:** exact algebraic identity with toy-only component checks; scoped negative for the specified explicit triple-table locator. No end-to-end ECDLP gain or security claim. The [frozen protocol](PROTOCOL.md), [panel](PANEL.json), [Rust harness](../../suite/examples/prime_m6_displacement.rs), [raw counts](results.jsonl), [independent Sage replay](sage_audit.jsonl), [resource trace](resource.txt), [quantitative graph](scan_floor.svg), [source-linked PDF](REPORT.pdf), [negative ledger](NEGATIVE_RESULTS.md), and [run report](reports/run-20261222T0535Z/RUN.md) pin this result. [pcc:unverified]

## Identity and relation semantics

For `P_i=(x_i,y_i)`, `P_j=(x_j,y_j)` on `y²=x³+ax+b` with distinct abscissae, the chord law gives

`(x_i-x_j)² x(P_i+P_j) = (x_i²+a)x_j + x_i x_j² + (a x_i+2b) - 2y_i y_j`.

Expanding `(y_i-y_j)²-(x_i+x_j)(x_i-x_j)²` and substituting both curve equations proves it. The right side is a sum of four row-column products, so the quadratically displaced off-diagonal kernel has separable rank **at most four**. The diagonal numerator vanishes identically; `x(2P_i)` uses the tangent branch separately. An equal-x opposite pair has infinity as its sum and no finite x-kernel entry. The distinct-x base avoids that branch in the panel; the Rust point-add routine also handles inverse and infinity. This identity does not make the undisplaced `x(P_i+P_j)` matrix low rank: [PR #3260](https://github.com/isogeny-labs/cryptanalysis/pull/3260) found full rank N for its separate plain separable expansion. [pcc:unverified]

Six-summand relations remain full-point sums of six **distinct labels**. A source is a full point, not an x-only class. Different words with the same source are not independent matrix rows; neither support nor word count certifies logarithm rank. There are no orbit, torsion, cancellation or unit-scaled identifications. The base is flat, so N successful rows is a favorable diagnostic, and an actual target solve would need additional certified rank and descent. [pcc:unverified]

## Frozen toy micro-benchmark

FactorDB returned status `P` on 2026-12-22 UTC for p fids [4099](https://factordb.com/index.php?id=4099), [65519](https://factordb.com/index.php?id=65519), [131071](https://factordb.com/index.php?id=131071), [524287](https://factordb.com/index.php?id=524287) and r fids [4073](https://factordb.com/index.php?id=4073), [65831](https://factordb.com/index.php?id=65831), [131009](https://factordb.com/index.php?id=131009), [524497](https://factordb.com/index.php?id=524497). Sage independently checked group orders and every one of 2,660 kernel entries. The bases and exact six-word source support match the separately run [PR #3260](https://github.com/isogeny-labs/cryptanalysis/pull/3260) panel. They are oversized toy bases used to expose the component; no growing-size exponent is fitted. [pcc:unverified]

| r | N | natural source support / r = p_rel | displacement failures | triple keys C(N,3) | optimistic N-row scans N C(N,3)/p_rel | scans / sqrt(r) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 20 | 4,073 / 4,073 | 0 / 400 | 1,140 | 22,800 | 357 |
| 65,831 | 24 | 58,121 / 65,831 | 0 / 576 | 2,024 | 55,020 | 214 |
| 131,009 | 28 | 123,902 / 131,009 | 0 / 784 | 3,276 | 96,990 | 268 |
| 524,497 | 30 | 353,682 / 524,497 | 0 / 900 | 4,060 | 180,625 | 249 |

Each `p_rel` is exact support under a uniform full-group natural source, not a planted witness. The source law is unchanged by the displacement identity. The last two columns are **optimistic architecture diagnostics**, not measured target-solver costs or attack-to-rho ratios: one key/probe per right triple, N successful rows, free hash lookup, no matrix-rank shortfall, and no descent. A pair table was built first and each triple then used exactly one curve addition. Its measured per-trial Fp M/S/A/I counts were 4,552/14,794/6,828/1,138; 32,384/32,384/12,144/2,024; 58,968/55,692/19,656/3,276; and 81,200/77,140/24,360/4,060. The largest rung's base search rejected 31 x candidates and performed 62 Legendre and 31 square-root calls. Direct N² kernel construction, compressed factor formation and reconstruction have separate raw counters; the full six-word support census is diagnostic and not double-charged to the proposed locator. Inversion exponentiation is already included in M/S. Peak process RSS was 28,246,400 bytes. [pcc:unverified]

## Cost decision and limits

The four-factor numerator can be stored in O(N) field elements, and implicit Cauchy-style operations may accelerate a matvec; that is an algebraic component opportunity, not a relation locator. In the **specified explicit 3+3 architecture**, materializing left triple keys already requires `C(N,3)=Theta(N³)` setup and space. Right-side scans for N successful rows cost at least `N C(N,3)/p_rel=Theta(N⁴/p_rel)` probes and, with the measured pair reuse, one group addition per probe. At the fixed six-summand `N=Theta(r^(1/6))`, these are respectively `Theta(r^(1/2))` setup/space and `Theta(r^(2/3)/p_rel)` scans. Even `p_rel=1` fails the `r^(1/3+o(1))` cold target and the `r^(1/3+o(1))` memory budget. Root recovery, failed attempts, matching overhead, linear algebra, target descent and verification add nonnegative cost. This is an exact obstruction for the **explicit table**, not for implicit structured locators or ECDLP generally. [pcc:unverified]

No arbitrary-target logarithm was recovered. Thus there is no attack-performance comparison with same-target Fp-counted automorphism-aware rho, direct quotient-Horner, or best current IC. No security extrapolation follows from these toys. A future implicit locator must avoid enumerating triples, return full-point label tuples, handle all exceptional branches, and clear the cold cost and rank gates before a solver benchmark. The canonical `experiments/ic-candidate-catalog/curves.yaml` and `experiments/volcano-ic/figures/` graph set was checked at upstream/main; this result adds no curve identity or isogeny edge. The shared research-kb CLI and lead-atlas checkout were unavailable in this sparse host layout; prior PRs #3255 and #3260 were read directly. [pcc:unverified]
