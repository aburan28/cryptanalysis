# Run 2026-12-21 21:24 UTC — rational pair filter

Protocol and seed streams were committed in `577865450f`; source commit `ba481d6e17` preceded the run. The benchrec command started at `2026-12-21T21:24:27+00:00`, exited 0 and took 0.62 wall seconds on one local macOS process. The operation ledger, rather than wall time, is the endpoint. Exact command:

```sh
python3 tools/benchrec.py run benchmarks/records/20261221T2124Z-prime-m6-rational-pair.json -- sh -c 'python3 experiments/prime-m6-rational-pair-filter-20261221/run.py > benchmarks/20261221-prime-m6-rational-pair/raw.json'
sage -python experiments/prime-m6-rational-pair-filter-20261221/verify.sage benchmarks/20261221-prime-m6-rational-pair/raw.json experiments/prime-m6-rational-pair-filter-20261221/SEEDS.json
```

| r | N | H | rational sizes | direct relation tuples | rational / random survivors | first-two table T | measured rational probes (64 Q) | optimistic queries for 6N rows |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 2,621 | 4 | 25 | 3,6,6 | 104 | 6 / 2 | 18 | 384 | 582 |
| 33,547 | 6 | 74 | 6,4,10 | 103 | 1 / 0 | 24 | 640 | 5,032 |
| 63,647 | 7 | 95 | 7,9,7 | 124 | 1 / 1 | 63 | 448 | 6,062 |
| 999,377 | 10 | 316 | 9,16,12 | 65 | 0 / 1 | 144 | 768 | 34,701 |

Each probe used one affine full-point translation and hash lookup, generally `2 M + 1 S + 1 I`. The source separately counted every inversion exponent square/multiply, Legendre and sqrt operation, rejected x candidate, three N² pair sums, failed Euclidean reconstruction, 3-pair table entry, unsuccessful probe and witness check. The pair filter made `48,108,147,300` rational-reconstruction attempts and `189,535,796,1997` Euclidean quotient steps. Direct 3+3 setup used `256,864,1372,4000` EC additions. Peak RSS was `23,003,136` bytes. The 64 target queries are diagnostic and are never credited as an amortized single-target solve.

The independent Sage audit reconstructed all 603 pair points, brute-forced every bounded denominator, checked all 396 direct six-tuples and the exact 8/4 rational/random subsets, and exercised exceptional multimap, empty-list, torsion and wrong-sign controls `[pcc:unverified]`. The graph plots an optimistic *lower* bound for explicit 3-pair hashing: `T+6Nr/T`; even free pair construction and no rank loss give `Omega(r^(7/12))` at N near `r^(1/6)`. This does not measure a full DLP method. No held-out cold log or matched rho was run.

Seed SHA-256 `4cf2caa6b7b9260e0dcb6cd3ab417573da18fe98665607942dc4e65defc227c3`; source SHA-256 `ee39ee239da008ae840b4043659ae7d1475f5ecd3ce64dade1887ea9eec41954`; raw SHA-256 `9c83e7e6e608422727c29711ce5735ff2b31a9b2fe4f2545a7925db4cc7db75f`. Python 3.13, Sage via `/Users/adamburan/.local/bin/sage`, matplotlib 3.10.3, one process, no timing speed claim. FactorDB API fetched 2026-12-21 21:21 UTC: field fids [2579](https://factordb.com/index.php?id=2579), [33647](https://factordb.com/index.php?id=33647), [63211](https://factordb.com/index.php?id=63211), [1000003](https://factordb.com/index.php?id=1000003) and subgroup fids [2621](https://factordb.com/index.php?id=2621), [33547](https://factordb.com/index.php?id=33547), [63647](https://factordb.com/index.php?id=63647), [999377](https://factordb.com/index.php?id=999377) all had `P`; exception fid [127](https://factordb.com/index.php?id=127) had `P`, fid [106](https://factordb.com/index.php?id=106) had `FF=2·53`.
