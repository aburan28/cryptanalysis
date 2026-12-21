# Split Plucker incidence for six-summand decomposition

**Decision:** scoped negative for the explicit exterior-algebra feature scan. On four fresh public ordinary prime-order toy curves, it identifies exactly the same full-point relations as the direct group matcher, but costs far more counted Fp arithmetic. Its expected relation collection is `Omega(Nr)` for at least `N+1` independent rows; it cannot instantiate the cold cube-root oracle in [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354). The persistent general ECDLP goal remains open. [pcc:unverified]

## Mechanism and prior work

The standard genus-one divisor criterion says seven distinct affine points sum to O precisely when their evaluation rows in `L(7O)` are dependent; see [Milne, Elliptic Curves](https://www.jmilne.org/math/Books/EC2.pdf). This repository's [earlier Riemann–Roch study](../relation_leads_20261202/README.md) tested a norm/Gröbner presentation and notes an exactness-only determinant presentation. This cycle tests a different concrete search routine: split the seven-by-seven determinant into 35 Plucker minors for the first triple and 35 target-contracted complementary minors for the second triple. Each distinct six-subset is then one 35-term dot product, followed by full-point verification. An implicit sublinear hyperplane index is *not* implemented. [pcc:unverified]

The frozen `PROTOCOL.md` and `SEEDS.json` were pushed before selecting curves, and `PANEL.json` was committed before the benchmark. The selection trace contains all 69 candidates, including rejected composite-order curves. The first selector attempt failed Python's TLS certificate verification before writing a panel; the recorded rerun used system curl with TLS checks intact. FactorDB API returned status P for p and r in every selected curve (fids equal to the displayed integers), fetched 2026-12-21 UTC and checked again before this report. Prime group order, `[r]G=O`, Hasse bounds and nonzero trace pin ordinary prime-order instances. [pcc:unverified]

| Rung | p | a | b | r | N | Role |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 0 | 4,099 | 3,368 | 1,303 | 4,073 | 9 | development |
| 1 | 65,519 | 35,217 | 65,113 | 65,831 | 14 | development |
| 2 | 131,071 | 35,095 | 108,302 | 131,009 | 15 | development |
| 3 | 524,287 | 45,093 | 323,012 | 524,497 | 19 | untouched source holdout |

Each curve has one upper-x coordinate-only target Q, one common low-x factor base F, and 128 shared uniform sources `aG+bQ`. The two arms receive identical points and masks. Their first-hit rows are in the same `N+1` columns; common and native ranks are both reported, but none is a recovered logarithm. The verifier-only scalar table checks each row against its *exact source case*. Exact support from full-point six-subset sums matches independent scalar enumeration; candidate and direct hit flags match exact support for all 512 sources. Across four rungs, 256 sampled algebraic contractions match direct seven-by-seven determinants and full-point sums. Three focused Rust tests cover seed replay, wrong signs, all-equal/repeated rows, coincident targets, inverses, doubling, opposite signs at equal x, infinity and absent rational 2-torsion. The distinct-label production family excludes repeated summands; raw determinant zeros from repeated rows are correctly treated as false candidates, not relations. A leading-degree drop of a resultant is inapplicable here: the scan forms no resultant or root polynomial, and a nonzero function with pole order below seven cannot vanish at seven distinct affine points. [pcc:unverified]

## Frozen component measurements

| r | Exact support / r | Paired hits / 128; common rank | Plucker Fp query ops / 128 | Direct Fp query ops / 128 | Plucker optimistic cold Fp ops |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 84 / 4,073 | 5; 5 | 3,903,036 | 236,994 | 15,196,691 |
| 65,831 | 2,926 / 65,831 | 3; 3 | 40,438,364 | 1,740,324 | 107,368,303 |
| 131,009 | 4,972 / 131,009 | 3; 3 | 61,457,012 | 2,341,100 | 203,464,117 |
| 524,497 | 26,007 / 524,497 | 5; 5 | 274,532,474 | 5,414,087 | 866,556,091 |

At the holdout rung the candidate used 3,397,407 dot tests versus 120,313 direct group probes, and 477,224 Fp setup operations versus 89,548. Both arms found five relations in 128 sources and had native and common rank five, short of the 20 columns required for a cold solve. The process peaked at 74,760,192 bytes RSS, including the verifier's O(r) log table and exact-support diagnostic; the attack feature representation's 73,644 stored scalar entries at this rung are counted separately. The final case-level rows and all M/S/A/I, Legendre, square-root, group-add and exception counters are in `cost_ledger.csv`, `raw.csv`, `raw_rows.csv` and `raw.stderr`. The initial, strengthened-verifier and final phase-ledger runs have bitwise-identical mathematical rows and summary counters; all three raw versions are retained. Actual observed modular elimination costs over these incomplete rows are in `rank_cost.csv`, in modular-r operations, never added to Fp counts as if they were the same field. [pcc:unverified]

The optimistic cold number in `analysis.csv` is counted factor-base/feature setup plus `(N+1)*(mean source and query Fp ops)/exact p_rel` plus `(N+1)*mean witness verification cost. It assumes every successful relation is independent, so it is a favorable diagnostic, not an achieved solve. The actual 128-source matrices are rank deficient; their cost to full rank is unobserved. Initial square-root and Legendre work is charged in setup; inversions include their exponentiation operations exactly once. There is no separate target descent because Q is a live relation column, but a complete attack would still require enough independent equations, modular-r solve and `[d]G=Q` verification. Every omitted nonnegative cost worsens the candidate. [pcc:unverified]

## Failure term and limits

With S=`binom(N,6)` explicit distinct-subset candidates and M≤S distinct group sums, a uniform source succeeds with probability M/r. Scanning the candidates to first success costs `Omega(r)` tests per successful relation even if all M sums are distinct: after t tests only t group values can have been covered, and unsuccessful sources exhaust S. Hence at least `N+1` independent relations cost `Omega(Nr)` tests, plus `Theta(binomial(N,3))` feature setup and memory. At `N=Theta(r^(1/6))`, the relation term is `Omega(r^(7/6))`, far above the requested cube-root boundary. This conclusion applies to the *explicit scan*; it is not a general lower bound against a future compressed or implicit incidence index. [pcc:unverified]

The four sizes are toy-only, and 128 paired cases are descriptive: no exponent fit, confidence interval or equivalence inference is claimed. There is no natural held-out cold log recovery in this screen and no matched same-target rho or strongest IC timing; therefore the arithmetic comparison above is a component diagnostic only, not an attack speed comparison. The complete seeded replay, raw failures, Rust source, rank cost script and visually inspected PDF are part of this PR. [pcc:unverified]
