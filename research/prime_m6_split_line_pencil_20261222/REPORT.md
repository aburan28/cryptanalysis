# Split-line Riemann–Roch pencil for six-summand ECDLP

**Disposition: scoped negative for fully split horizontal-line fibers plus the explicit materialized 3+3 lookup.** The pencil produces valid short relations and improves toy native target-row span, but its known identities collapse only `K-1` triple keys and do not change the cold square-root setup/query floor. It does not instantiate the `r^(1/3+o(1))` single-target routine requested of PR #354. All claims here are unverified producer findings, toy-only unless an asymptotic identity is stated. [pcc:unverified]

## Mechanism and exact obstruction

For an ordinary `E/F_p: y²=x³+Ax+B`, the pencil `span{1,y}⊂L(3O)` cuts the curve with horizontal lines `y=c`. If `x³+Ax+B-c²` splits into three distinct rational roots, their three full points sum to `O`. Select `K` disjoint fibers and let the `N=3K=Theta(r^(1/6))` factor-base points be their union. The `K` disjoint all-ones triple rows have certified rank `K` over the full prime group order `r`; that is a divisor identity, not a logarithm certificate. This is distinct from PR #3338's single prescribed `N`-point divisor. [pcc:unverified]

Within the span of these `K` known rows, two canonical three-multisets can have equal sums only by exchanging one **complete** fiber triple for another. Indeed, their coefficient difference has total coefficient sum zero and support at most six, while each known row is supported on its own three points. Thus the pencil forces exactly `K-1` triple-key duplicates among `binom(N+2,3)` canonical triples; any further equality must come from an additional relation. All four frozen curves have precisely that count and no additional triple-key collision. A six-multiset affected by a known fiber-row exchange must contain a complete fiber, and there are at most `K*binom(N+2,3)=O(N^4)` such multisets among `binom(N+5,6)=Theta(N^6)`. The prescribed relations therefore change only a lower-order part of the six-tuple space. [pcc:unverified]

The explicit tested routine builds every canonical triple and scans its `T≤binom(N+2,3)=O(r^(1/2))` distinct full-point keys per failed source. Its full six-sum support obeys `S≤T²` and `S≤binom(N+5,6)=(1+o(1))r/720`, so `p_rel=S/r≤T²/r` while misses have asymptotically constant probability. Even granting free fiber discovery and root recovery, the materialized setup is `Omega(N³)=Omega(r^(1/2))`, the optimistic one-use search term is `Omega(T/p_rel)≥Omega(r/T)≥Omega(r^(1/2))`, and `Theta(N)` independently useful source rows would incur an `Omega(r^(2/3))` scanned-table term. The one-row floor alone rules out the requested cube-root cold bound **for this explicit lookup**. It is not a lower bound on a future implicit algebraic oracle. [pcc:unverified]

## Frozen natural-target screen

The [protocol](PROTOCOL.md) preceded curve selection and probes. A byte-identical import rename and a macOS RSS-unit correction are preserved in the [dated amendment](AMENDMENT.md) and two invalid benchmark records; the corrected [selection](selection.json), direct [screen source](probe.py), and [development decision](DEV_DECISION.md) were committed before the untouched `p=640007` [holdout output](HOLDOUT_FREEZE.md). Curves were selected only by exact point counts and FactorDB `P` status; base points and four target `Q` per curve came from coordinates, without candidate log witnesses. Both arms used the identical 256 SHA-256 scalar masks per target and full-point six-multiset semantics. [pcc:unverified]

| `p` | `r` | `N`,`K` | triple keys split / paired | six-support split / paired | hits split / paired, each 1024 | split known rank |
|---:|---:|---:|---:|---:|---:|---:|
| 10,007 | 9,851 | 6,2 | 55 / 56 | 406 / 441 | 47 / 41 | 2 |
| 40,009 | 39,901 | 6,2 | 55 / 56 | 404 / 461 | 15 / 13 | 2 |
| 160,001 | 159,977 | 9,3 | 163 / 165 | 2,674 / 3,000 | 18 / 14 | 3 |
| 640,007 holdout | 639,311 | 12,4 | 361 / 364 | 11,278 / 12,235 | 29 / 22 | 4 |

The exact support fraction `S/r`, rather than the noisier 1024-probe hit count, is the uniform-source yield measure. It was **lower** for the split-line base on all four curves. The split base's short rows improved post-freeze *native* single-Q row-span diagnostics: 8/16 targets had their Q column in the span of that target's known fiber and hit rows, versus 0/16 in the paired arm under the frozen 256 probes. These are separate `N+1` column spaces for each target and arm; neither their ranks nor the pooled `N+5` ranks are a common certified rank or a candidate log recovery. No candidate linear solve was run after the development cost gate failed. The [target-specific audit](target-rank.json) is descriptive, not an end-to-end speed claim. [pcc:unverified]

## Cold cost boundary and controls

The executed selector charged the `p`-entry square table, `p` cubic-value entries, every rejected line, coordinate draws and fiber verification. The direct arm precomputed pair sums, then all triple sums, and scanned a hash table with early exit; every source and query carries separate Fp `M/S/A/I` vectors and hash-lookup counts in the frozen raw JSON. `I` is one field inversion and is never charged again as exponentiation. The exact six-support census is diagnostic `Theta(N^6)` work, not a hidden online oracle cost. Curve selection inspected `28,12,53,13` candidate orders and is recorded separately because an attack on a given curve receives that curve as input. If the actual selection scan were charged to a curve-search workload, it would only increase cost. Peak selector RSS was `22.9,24.7,32.0,63.8` MB; the root tables use `O(p)` memory. [pcc:unverified]

The favorable one-row proxy is executed base plus triple-table setup plus measured mean `(source+direct query)/exact p_rel`; it **omits** sparse linear algebra, descent and target verification. The root-free column removes all base setup, granting an even stronger hypothetical root routine for free. These are proxies, not measured end-to-end attack costs. They must be increased for a completed solver. [pcc:unverified]

| `p` | split cold one row Fp ops | split root-free one row | paired cold one row | same-Q cold BSGS mean | same-Q cold rho mean |
|---:|---:|---:|---:|---:|---:|
| 10,007 | 80,336 | 20,213 | 29,364 | 1,824 | 57,962 |
| 40,009 | 324,765 | 84,645 | 116,247 | 3,557 | 87,527 |
| 160,001 | 1,085,590 | 125,493 | 274,310 | 5,842 | 331,774 |
| 640,007 holdout | 4,083,956 | 243,797 | 868,563 | 12,121 | 3,066,335 |

The [CSV](summary.csv), [SVG](cost-comparison.svg) and [PDF](cost-comparison.pdf) give setup, source, query, lookup, root-free, `N`-row and memory columns. BSGS and 32-jump negation-aware rho each recovered **all 16** frozen natural target logarithms cold on the same `Q`, with table setup, rho jump construction, failed restarts, walks and scalar verification charged. Holdout rho needed 98–147 retries, all included. BSGS was the stronger toy control. There is no multi-target amortization in any proxy or control. A matched current IC quotient-Horner run was unavailable in this sparse checkout; no IC-relative or end-to-end improvement claim is made. The analytic explicit-table floor does not depend on that run. [pcc:unverified]

## Independent checks and evidence limits

The independent [affine audit](audit.py) imports neither producer group arithmetic nor candidate hit booleans. It reconstructed all four complete curve orders and line root sets, both six-sum supports, every one of 4096 source points, each hit's six-vector and native ranks, rejected 199 wrong rows, and verified the 16 control logs. The additive [single-Q rank audit](target_rank.py) used one target column at a time, with no log inputs. The separate [directed exceptional check](exceptions.py) exercised a repeated horizontal root, leading-degree drop, infinity, all-equal triple, same-x sign multimap, 2-torsion fixed orbit, wrong sign/map, cancellation, coincident target and a unit-scaled row. Its `p=17` control gives no natural-target performance evidence. [pcc:unverified]

FactorDB was checked before field/group selection and again at `2026-12-22T19:59:43Z`. The four performance fields and group orders have status `P` with fids equal to `10007,9851,40009,39901,160001,159977,640007,639311`. The exception field `17` is `P`, fid `17`, and its control group order `16` is `FF`, fid `2`; [raw statuses](factordb-recheck.json) retain the returned factors. No PRP was called proven. [pcc:unverified]

The [persistent negative ledger](NEGATIVE_RESULTS.md) records this explicit mechanism's exact failure term. Raw selection, development, holdout, controls and audit outputs are SHA-256 pinned in [source-hashes.json](source-hashes.json) and in seven benchmark records, including the two invalid selector runs. The result is toy-only empirical evidence plus a proof about this materialized lookup. It does not rule out a field-specific implicit six-sum solver, and no security claim follows from these 10–20-bit curves. [pcc:unverified]
