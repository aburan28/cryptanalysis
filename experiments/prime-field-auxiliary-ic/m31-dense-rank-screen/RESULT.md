# Cold M31 pair-index width screen

The source and protocol were committed at `d8b119680` before measurement.
`MANIFEST.json` contains source and binary hashes; `RAW.jsonl` holds all 15
fresh-process arms (SHA-256
`f527611cad91a550f3c3abf5add4bfca5d43c35d4f7350edef624b66cf4c9ecc`).
The host was Apple M4 Pro, Darwin arm64. Compilation was excluded; basis
generation, pair-index setup, walk, relation collection, elimination,
certificate replay, output parsing and exit were charged. The target was
`(1767503692,244402461)`. All 15 arms solved with scalar `264620306`, and
every scalar passed an independent Python group multiplication. No timeout or
budget exhaustion occurred. Host scheduling and OS caches were uncontrolled.
[pcc:unverified]

| Width | Index classes | Queries across seeds | Relations across seeds | Setup median ms | Charged wall median ms | Charged CPU median ms | Median paired B195/width wall | Median paired CPU |
| ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 195 | 38,025 | 519, 519, 504 | 191, 187, 192 | 0.986 | 285.628 | 283.700 | 1.000 | 1.000 |
| 384 | 147,450 | 357, 365, 365 | 357, 365, 362 | 3.455 | 150.880 | 138.815 | 1.893 | 1.924 |
| 512 | 262,102 | 471, 488, 483 | 471, 488, 483 | 5.758 | 123.237 | 120.929 | 2.318 | 2.346 |
| 768 | 589,627 | 712, 700, 706 | 712, 700, 706 | 14.752 | 135.118 | 129.623 | 1.995 | 2.158 |
| 1024 | 1,048,024 | 924, 943, 943 | 924, 943, 943 | 28.403 | 164.204 | 160.790 | 1.707 | 1.740 |

Ratios are medians of same-seed ratios. Width 512 is the best of these five
for both charged wall and CPU, meeting the protocol's local falsifier for a
single-target screen. The larger table makes almost every query productive,
but the number of required relations grows with the width. The optimum is a
generic density/cost trade-off, not a novel elliptic-curve mechanism.

A separately labelled same-source `/usr/bin/time -l` diagnostic at seed
`12345` found maximum resident sets of 8,421,376 bytes for B195 and
34,734,080 bytes for B512. This was not the same seed as the frozen panel and
does not give all-arm memory peaks. The diagnostic binary SHA-256 was
`ea25e470f8104bb2d2c22e166250dc2ef872b2dad6c699d455356407616654c8`.

The matched archived rho distance from the immediately preceding M31 study
was around 11 ms median CPU. This one-target width screen did not rerun rho,
and its 121 ms B512 median CPU does not establish a cold crossover. The next
structural test should ask whether collecting several independent rows from
one residual reduces paid probe work enough to offset the same rank and
certificate obligations; a component-only lookup count is insufficient.

**Arity boundary.** The earlier `m31-fused-pair-build` full panel measured a
roughly 30 ms CPU B384 control, but it used **two-summand** indexed relations
and a different source, target set and seed panel. This screen uses
**four-summand** indexed relations. Its B384 median of 138.815 ms is not a
regression against that earlier control and its B512 optimum is not the best
known M31 pipeline. A breakthrough comparison must include the two-summand
path on the same targets and clocks before promoting this width result.
