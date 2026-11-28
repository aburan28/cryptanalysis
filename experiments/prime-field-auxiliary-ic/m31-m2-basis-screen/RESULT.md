# Cold fixed-width M31 two-summand basis comparison

The source and protocol were committed at `434ef9d9c` before timing.
`MANIFEST.json` pins the source, public fixture and binary hashes;
`RAW.jsonl` preserves all 45 fresh-process arms (SHA-256
`7c5f9daf0b29cc494d7777cb283df44ceaf3144a06b72b1e19bbba1a9bb248ad`).
The host was Apple M4 Pro, Darwin arm64. Every arm charged basis construction,
pair-index setup, relation collection, sparse elimination, certificate replay,
process exit, JSON parsing and independent generator multiplication. All 45
arms solved with verified scalars and no timeouts or censored outcomes.
[pcc:unverified]

Each arm used B384, m2, 64 walk lanes and the same public target/seed within
its three-way block. The ordered point-list SHA-256 values (compact JSON
encoding) were constant across all 15 arms of each base:

| Base | Point-list SHA-256 | Torus depth | Pair classes |
| --- | --- | ---: | ---: |
| Interval | `b86bab14be51c63131d009b66b64536cc242bf65ef48aab65ac69a5e5189a87d` | — | 147,450 |
| Torus | `3a74936f99a8d47a3b9124dbc17dac9c9dc9c65f833d97c3fe0c5f70270921a2` | 10 | 147,453 |
| Random (fixed base seed 42) | `50095ec94ac58f3c2bc6c549018aa5add356e82c5228445813af4ee035e9c85d` | — | 147,444 |

| Base | Charged wall median ms | Charged CPU median ms | Base construction median ms | Pair index median ms | Online median ms | Query median | Rank median |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Interval | 32.433 | 30.184 | 0.101 | 3.157 | 24.486 | 1,606,146 | 217 |
| Torus | 31.180 | 29.074 | 0.325 | 3.125 | 22.868 | 1,535,082 | 210 |
| Random | 30.852 | 28.575 | 0.113 | 3.389 | 22.621 | 1,501,726 | 205 |

The median paired interval/torus ratios were **1.0551 wall** and **1.0661
CPU**, with torus winning 10/15 wall and 9/15 CPU blocks. The paired
interval/random ratios were 1.0153 wall and 1.0701 CPU, with random winning
8/15 and 10/15. Torus missed the frozen requirement of at least 1.20 on both
clocks and 12/15 wins each. Target-level paired CPU ratios for torus were
1.066, 0.986, 0.797, 1.156 and 1.098. A large random-base benefit on target
1 did not persist over the other four targets. Ratios are medians of paired
ratios, not quotients of arm medians. [pcc:unverified]

The torus basis is a structured auxiliary predicate, but every accepted
factor-base point lies on the original target curve and the solver verifies
all target-curve equations. Its extra setup cost was charged. These data do
not establish a stable end-to-end advantage for the structured basis at fixed
width. The archived same-target m2 control was around 30 ms CPU versus about
11 ms matched rho; this new panel does not contain a rho arm and cannot
establish a crossover. The remaining performance gap is predominantly online
relation search, not factor-base construction. [pcc:unverified]

The pair-key capacity gives a sharper structural check. At B384 the index
can retain at most B² = 147,456 negation classes of signed pair sums;
`m31-four-coverage/PairSupportBound.lean` proves the corresponding generic
point-support bound. Interval already retained 147,450 classes, torus 147,453
and random 147,444. The torus adds only three classes over interval, about
0.002% of the interval support. Under a uniform target-query model this
cannot explain a 20% relation-probability increase at fixed B. The model is
not a proof that the actual deterministic walk is uniform, but it rules out
pair-key capacity as a plausible large gain for these three bases.
