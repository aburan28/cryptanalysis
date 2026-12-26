# Run 2026-12-21 21:04 UTC — six-summand wedge incidence

The frozen public panel used ordinary prime-order curves with r `2621, 33547, 63647, 999377`, `N=4,6,7,10`, six disjoint coordinate-scanned lists of N points, and 64 distinct coordinate-only targets per curve. The protocol/seed commit was `a7c9b84130`; the evaluator source commit was `0e70f90d8c`. The first benchmark launcher was invalid before source execution because its output directory did not exist; its closed invalid record is `benchmarks/records/20261221T2104Z-prime-m6-wedge-incidence.json`. The successful retry has its own record.

## Measured and checked

| r | Direct six-tuple relations | Empirical `p_rel` | Wedge feature M | Direct setup M | 64 direct search M | Sampled wedge incidence M |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2,621 | 101 | 3.8528e-4 | 40,392 | 512 | 8,196 | 2,885,067 |
| 33,547 | 71 | 2.3778e-5 | 136,188 | 1,728 | 27,650 | 2,879,817 |
| 63,647 | 125 | 1.6601e-5 | 216,216 | 2,744 | 43,906 | 2,889,267 |
| 999,377 | 63 | 9.8438e-7 | 630,180 | 8,000 | 128,000 | 2,878,417 |

The sampled wedge column is 256 fixed probes per target plus all direct hits; it is diagnostic and cannot be compared as a full search to the direct 3+3 column. Each dot alone costs exactly 175 M. Independent Sage replay regenerated all 360 relations by full-point 3+3 matching and verified every relation by group summation and determinant `[pcc:unverified]`. The direct control and wedge arm share inputs. Peak process RSS was 27,967,488 bytes. The raw contains per-target scans, all failures, exact M/S/A/I and exponentiation counters, and verification costs.

The 35-minor representation has an `Omega(N³)=Omega(sqrt(r))` cold construction floor and `Theta(N⁶)=Theta(r)` exhaustive probe count. These statements are about this explicit representation, not an algebraic lower bound for all relation algorithms. No full logarithm recovery or rho comparison was performed, so there is no end-to-end claim.

## Reproduction

```sh
python3 experiments/prime-m6-wedge-incidence-20261221/run.py > benchmarks/20261221-prime-m6-wedge-incidence/raw.json
sage -python experiments/prime-m6-wedge-incidence-20261221/verify.sage benchmarks/20261221-prime-m6-wedge-incidence/raw.json
python3 research/prime_m6_wedge_incidence_20261221/reports/run-20261221T2104Z/plot.py benchmarks/20261221-prime-m6-wedge-incidence/raw.json research/prime_m6_wedge_incidence_20261221/reports/run-20261221T2104Z
dot -Tsvg research/prime_m6_wedge_incidence_20261221/reports/run-20261221T2104Z/flow.dot -o research/prime_m6_wedge_incidence_20261221/reports/run-20261221T2104Z/flow.svg
typst compile research/prime_m6_wedge_incidence_20261221/reports/run-20261221T2104Z/report.typ research/prime_m6_wedge_incidence_20261221/reports/run-20261221T2104Z/report.pdf
```

Seed SHA-256 `07354a01d2c559db3e47c2e4fc79fc89e08ada9450db9fa8e31b1f796e97239f`; source SHA-256 `f7a14e02d34fe8041a48a626b20044eaab1158453993f10fe87d97b0f85f41e8`; raw SHA-256 `11047e7ec4cd94583d5acce8a660edb923b80028694fdd8e936e9ce2841038ed`. Python 3.13, Sage installed via `/Users/adamburan/.local/bin/sage`, matplotlib 3.10.3, one local macOS process, no thread parallelism or timing speed claim. FactorDB API fetched 2026-12-21 21:10 UTC: field-prime FIDs [2579](https://factordb.com/index.php?id=2579), [33647](https://factordb.com/index.php?id=33647), [63211](https://factordb.com/index.php?id=63211), [1000003](https://factordb.com/index.php?id=1000003) and subgroup-prime FIDs [2621](https://factordb.com/index.php?id=2621), [33547](https://factordb.com/index.php?id=33547), [63647](https://factordb.com/index.php?id=63647), [999377](https://factordb.com/index.php?id=999377) all status `P`; exception field fid [127](https://factordb.com/index.php?id=127) status `P`, exception group-order fid [106](https://factordb.com/index.php?id=106) status `FF = 2·53`. Full study interpretation is in `research/prime_m6_wedge_incidence_20261221/REPORT.md`.
