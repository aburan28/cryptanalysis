# Degree-elevated Riemann–Roch sampling for six-summand relations

**Classification:** exact genus-one incidence identity, toy-only natural-source component check, and a scoped negative for uniform `L(dO)` sampling with `d>=8` and 1–5 pinned base points. There is no end-to-end ECDLP or security claim. The [frozen protocol](PROTOCOL.md), [counted Python harness](harness.py), [40 raw rows](results.jsonl), [independent Sage replay](sage_audit.jsonl), [graph](yield_gate.svg), [PDF](REPORT.pdf), [negative ledger](NEGATIVE_RESULTS.md), [run report](reports/run-20261222T0625Z/RUN.md), and [benchmark record](../../benchmarks/records/20261222T0625Z-prime-m6-rr-degree-gate.json) pin the result. [pcc:unverified]

## General incidence bound

For an elliptic curve over Fp, genus-one Riemann–Roch gives `dim L(dO)=d`. With `R=-Q` and `k` distinct base pins, the space of `f in L(dO)` vanishing at those `k+1` points has dimension `d-k-1` and projective size `T_(d,k)=1+p+...+p^(d-k-2)`. For one fixed six-distinct base word summing to Q, the further seven-zero constraint has dimension `d-7` and projective size `U_d=1+p+...+p^(d-8)`. These are exact for every `d>=8`; the independent Sage evaluation matrices verified the dimensions at `d=8,9`. See [Milne, *Elliptic Curves*, Riemann–Roch](https://www.jmilne.org/math/Books/EC2.pdf#page=40). [pcc:unverified]

Let `M_eligible` count six-subsets whose full-point sum is an eligible source; `Q=O` and `-Q` in the base are failures under the frozen uniform full-group source law. Each witness has `C(6,k)` pinned subsets. Therefore the union bound is

`p_rel <= M_eligible*C(6,k)*U_d / (r*C(N,k)*T_(d,k))`.

For `d=8` this is **equality**: one function cannot hold two distinct six-subset witnesses for the same Q. If their union with `R` had nine points it would exceed degree eight; if it had eight, the two six-subsets differ by one base point and equal sums force those points to be equal. For `d>=9`, collisions can occur, so the displayed value is only an upper bound. Since `T_(d,k)=p^(6-k) U_d + (1+...+p^(5-k))`, `U_d/T_(d,k)<p^(-(6-k))`. Thus, at `N=Theta(r^(1/6))` and `p=Theta(r)`, `p_rel=O(r^(-6+5k/6))`, and even a one-Fp-operation trial requires `Omega(r^(37/6-5k/6))` work for N optimistic rows. The most favorable member `k=5` is **Omega(r²)**, well above the desired cube-root order and the `r^(1/2)` rho-scale component gate. This is an asymptotic algebraic bound, not a fit to toy data. [pcc:unverified]

For `d=8`, a witness's unique projective function lies in `L(7O)`; its degree-eight leading coefficient drops to zero. The extra pole freedom therefore dilutes the witness by a factor `p+1` at `k=5` relative to the [degree-seven pinned sampler](https://github.com/isogeny-labs/cryptanalysis/pull/3266). For `d>=9`, the union upper bound approaches the same extra factor `1/p` in the success probability. This closes **uniform degree elevation**; it does not rule out an adaptive distribution that concentrates on witness functions. [pcc:unverified]

## Frozen micro-benchmark and controls

The four reused toy curves are ordinary prime-order curves. FactorDB returned status `P` on 2026-12-22 UTC for p fids [4099](https://factordb.com/index.php?id=4099), [65519](https://factordb.com/index.php?id=65519), [131071](https://factordb.com/index.php?id=131071), [524287](https://factordb.com/index.php?id=524287) and r fids [4073](https://factordb.com/index.php?id=4073), [65831](https://factordb.com/index.php?id=65831), [131009](https://factordb.com/index.php?id=131009), [524497](https://factordb.com/index.php?id=524497). Exceptional-chart controls used `F_5` and `F_7`, both FactorDB `P` (fids [5](https://factordb.com/index.php?id=5) and [7](https://factordb.com/index.php?id=7)). The base uses distinct low-third even-y coordinates, and fixed Q is an upper-half coordinate-selected point. Sage independently recounted the full-group sources, W_Q, group orders and all 40 incidence rows; d=8 results are exact and d=9 rows are upper bounds. [pcc:unverified]

| r | N | eligible words | d=8,k=5 exact p_rel | optimistic N/p_rel / sqrt(r) | measured Fp M+S+A / trial | hits / 1,024 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 20 | 38,556 | 8.935e-7 | 3.507e5 | 813 | 0 |
| 65,831 | 24 | 134,546 | 4.403e-9 | 2.124e7 | 967 | 0 |
| 131,009 | 28 | 376,639 | 1.339e-9 | 5.777e7 | 1,049 | 0 |
| 524,497 | 30 | 593,766 | 9.091e-11 | 4.556e8 | 1,105 | 0 |

The [raw ledger](results.jsonl) retains every d=8,9 and k=1..5 cell. Each cell used 1,024 independent deterministic draws from a frozen SHA-256 child stream. The counter charged RREF inversion exponentiation once through M/S, all conditioned-function construction and base evaluations, RNG rejections, zero-vector redraws, factor-base and target Legendre/square-root work, and full-point candidate verification. There were no accepted six-sum hits in 40,960 draws; zero hits alone is not the probability estimate. Peak Python RSS was 21,315,584 bytes on a shared macOS host. Root recovery for arbitrary residual zeros, sparse LA, rank, factor-log recovery, target descent, and final verification are additional nonnegative cold costs. The one-Fp-op lower bound fails before those stages. [pcc:unverified]

Exceptional controls exercised infinity, a valid rational 2-torsion point, opposite-sign equal-x points, and duplicate-label rejection. Base construction asserts distinct abscissae, Q and -Q outside the base, and Q distinct from -Q. Leading-degree drops are counted in every row. Projective singular charts, multimap collisions, and map errors have no role in this uniform sampler; no natural-target performance is inferred from exceptional controls. The [source-linked run report](reports/run-20261222T0625Z/RUN.md) pins versions and hashes. [pcc:unverified]

## Decision and next discriminator

No held-out arbitrary-target logarithm was recovered from cold start, and no matched same-target automorphism-aware rho, direct quotient-Horner or best IC attack comparison was run. This study makes a component negative only. The next discriminating question is whether a coordinate-computable **nonuniform function distribution** can concentrate on witness subspaces without explicitly enumerating six-subsets; its preparation, sampling, recovery and memory must all beat the direct decomposition and rho boundaries. [pcc:unverified]
