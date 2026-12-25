# Repeated-abscissa six-sum mechanism — negative-results ledger

Recorded 2026-12-24 UTC. Classification: **scoped negative**, exploratory toy-only. All conclusions below are [pcc:unverified].

## Mechanism and exact obstruction

On `E: y²=x³+ax+b`, the three-point Semaev polynomial restricted to `x_1=x_2=x` is

`S_3(x,x,z)=(x²-a)²-8bx-4(x³+ax+b)z`.

For `y≠0`, the same-sign root is `z=x(2P)`. The opposite-sign choice `P+(-P)=O` cancels and supplies no new factor-base column information. When `y=0`, the linear coefficient vanishes and the constant is `(3x²+a)²≠0` on a nonsingular curve; the third point is at infinity, so no finite root may be manufactured. These identities simplify an intermediate root, but do not prove that every point with repeated abscissa is singular on the full summation variety. [pcc:unverified]

The screened explicit collector precomputes each `2P_i` and samples `(P_i,P_i,P_j,P_k,P_l,P_m)`, using five full-point additions per trial. For a base of size `B`, it has at most `B^5` ordered choices. A uniform coordinate-only target outside the base is covered with probability at most `B^5/(r-1-B)`. At the proposed oracle-scale `B=Theta(r^(1/6))`, this is `O(r^(-1/6))`: most arbitrary targets admit **no** diagonal relation. At `B=Theta(r^(1/3))`, coverage is no longer the obstacle, but every independently sampled tuple hits a uniform target with probability at most `1/(r-1-B)`. Even granting one useful rank unit per hit, free root recovery, free sparse linear algebra, and free descent, collecting `Theta(B)` rows by these independent trials needs `Omega(r B)=Omega(r^(4/3))` field-operation-scale work. The `B=Theta(r^(1/6))` optimistic collection term would be `Omega(r^(7/6))` even before its coverage failure. Neither reaches `O(r^(1/3+o(1)))` cold total or the `O(r^(1/2))` rho threshold. This bound applies only to this explicit independent diagonal sampler, not to an implicit algebraic solver or correlated search. [pcc:unverified]

## Frozen toy screen

Protocol was pushed before outcomes at commit `299ab9683e`. The first run failed before relation trials because the negation-canonical rho control exhausted a fixed walk table; the correction retries deterministic fresh walk tables and charges every failed walk, preserving the target and tuple streams. The final source SHA-256 is `4d6fced7441299341edb08e5b69f0130a8eacd4bcb36a48429caa5a41955ab03`. Raw JSON SHA-256 `8ade02c7835bb82e6b54cc1539732cfda15b7a645340d8ff3d37d180773398da` is at `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/8a/8ade02c7835bb82e6b54cc1539732cfda15b7a645340d8ff3d37d180773398da`; metadata digest and downloaded bytes were checked. A same-source local replay matched byte for byte. [pcc:unverified]

The screen uses three ordinary, nonsingular, nonanomalous prime-order curves. Each curve has one coordinate-only target sampled uniformly outside both nested bases, shared by the direct and diagonal arms. The candidate sees only `Q` coordinates and freezes its first matching coefficient vector before the cold toy log table or either rho walk is built. For every arm, the final target logarithm is recovered and checked as `[k]G=Q`; when the candidate misses, a charged same-target rho fallback supplies it. The table of all `r` logarithms is a correctness control, **not** a proposed index-calculus solver. No natural end-to-end IC speedup, rank certificate, or security-size extrapolation is claimed. [pcc:unverified]

| `p/r` | `B` | arm | hits / 10k | A+M+S / trial | optimistic `B·cost/p_rel` floor | best same-target rho A+M+S | diagonal target-coverage cap |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1019/1061 | 3 | direct | 0 | 131.0 | 412,651 | 7,492 | — |
| 1019/1061 | 3 | diagonal | 0 | 104.0 | 327,600 | 7,492 | 0.231 |
| 1019/1061 | 10 | direct | 16 | 129.9 | 1,364,343 | 7,492 | — |
| 1019/1061 | 10 | diagonal | 11 | 104.0 | 1,091,713 | 7,492 | 1.000 |
| 2027/1951 | 4 | direct | 0 | 135.7 | 1,052,311 | 6,222 | — |
| 2027/1951 | 4 | diagonal | 0 | 108.0 | 837,216 | 6,222 | 0.528 |
| 2027/1951 | 12 | direct | 5 | 135.2 | 3,145,139 | 6,222 | — |
| 2027/1951 | 12 | diagonal | 5 | 108.0 | 2,511,708 | 6,222 | 1.000 |
| 5009/5011 | 4 | direct | 0 | 145.7 | 2,910,697 | 5,526 | — |
| 5009/5011 | 4 | diagonal | 0 | 116.0 | 2,316,752 | 5,526 | 0.205 |
| 5009/5011 | 17 | direct | 1 | 145.2 | 12,321,182 | 5,526 | — |
| 5009/5011 | 17 | diagonal | 4 | 116.0 | 9,842,894 | 5,526 | 1.000 |

The cost floor uses the exact target-averaged probability upper bound `1/(r-1-B_large)` and the measured trial price, then optimistically assumes `B` independent useful rows. It is a screening lower bound for this sampler, not an estimate of actual fixed-target completion time. The zero-hit small-base cells are observations; the support bound is the mathematical reason that arm cannot provide arbitrary-target descent asymptotically. [pcc:unverified]

## Complete accounting and limits

Each arm charges construction of a `p`-entry square-root table, full curve enumeration, rejected base candidates, diagonal doubles, every failed point-sum trial, an `r`-entry cold toy logarithm table, output verification, and rho fallback when needed. M/S/A counts include exponentiation used for inversions; `I` is reported separately and never added twice. The raw record includes each arm's root, setup, trial, verification, and cold total counts. Peak simultaneous storage includes `r` log entries, all `r-1` curve points, `B` base points, optional `B` doubles, and `p` root entries. The measured screen does **not** implement a sparse relation matrix, algebraic root solver, or real target descent; setting their costs to zero in the lower-bound comparison only favors the rejected mechanism. [pcc:unverified]

Full-point row coefficients retain multiplicity 2. The factor base keeps only one sign per abscissa and has no cancellation rows, orbit columns, torsion columns, or maps. Directed tests cover identity, inverse/same abscissa, doubling, all-equal six-tuples, wrong sign, degree drop on the S3 diagonal, and the two-torsion infinity branch. The target-selection code excludes coincident base targets. Other S6 Gröbner/projective exceptional branches are outside this evaluator and remain untested; this screen makes no claim about them. [pcc:unverified]

FactorDB looked up before work and again before reporting on 2026-12-24 UTC: `p=1019` fid 1019 `P`, `r=1061` fid 1061 `P`; `p=2027` fid 2027 `P`, `r=1951` fid 1951 `P`; `p=5009` fid 5009 `P`, `r=5011` fid 5011 `P`. Curve orders are independently enumerated by the harness. The algebraic context is Semaev's [summation-polynomial paper](https://eprint.iacr.org/2004/031.pdf); the [prime-field index-calculus survey](https://pure.tue.nl/ws/files/91158650/609.pdf) explains the point-decomposition dependency. This result does not instantiate that missing solver. [pcc:unverified]
