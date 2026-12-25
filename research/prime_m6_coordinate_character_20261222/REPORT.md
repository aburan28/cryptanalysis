# Native-field coordinate-character six-sum filter

**Decision: toy-only scoped negative for the exact additive x-coordinate checksum.** On four ordinary prime-field curves with full prime subgroup, an x-coordinate additive character did not preserve six-point addition. The proposed equality `sum x(P_i) mod p == x(sum P_i)` retained only 33 of 383,272 canonical true six-tuples across all 64 frozen arms, and 44 of 64 arms had no retained useful point at all. Those finite counts do not establish an asymptotic retention exponent; the exact character obstruction and explicit cost boundary below are the reasons this route does not instantiate the six-summand oracle. [pcc:unverified]

## Mechanism and exact obstruction

The factor base has known scalars (P_i=[a_i]G), with `a_i` drawn from public SHA streams, and the target `Q` is supplied only as coordinates. For a six-multiset `I`, the full group sum is (R_I=\sum P_i) and the checksum is (c_I=\sum x(P_i)\bmod p). A proposed native-field character \(e^{2\pi i x(P)/p}\) would turn group addition into checksum addition only if it were a group homomorphism. But (x(P)=x(-P)). On the odd-prime-order group, a character must obey φ(-P)=φ(P)<sup>-1</sup>, so an x-only character would have both φ(P)<sup>2</sup>=1 and φ(P)<sup>r</sup>=1; it is therefore trivial. The proposed nontrivial checksum cannot be a sound identity. Likewise, a homomorphism into the additive group of (F_p) is trivial because `r!=p`. [pcc:unverified]

The checksum could still be a lossy heuristic filter, so the frozen screen counted exact tuple-level recall, distinct retained full-point support `T`, exact unfiltered support `S`, and checksum false-positive point pairs. For a uniformly shifted natural source `R=Q+[u]G`, the exact population hit rates are `S/r` without the checksum and `T/r` after it. These are full-point rates; opposite points share x but have different logs. One accepted full-point row yields the log `k=s_I-u mod r`, verified by `[k]G=Q`, so no sparse linear algebra or descent is required in this known-scalar control. No rank claim is made. [pcc:unverified]

## Frozen development and family-disjoint holdout

The development curves used `p/r=1429/1451, 5741/5807, 22961/22921`; the untouched holdout used `91867/91639`. The selected `(a,b)` values were `(2,9),(2,20),(2,18),(2,31)` under the frozen lexicographic rule. FactorDB was consulted before selection and rechecked at **2026-12-22 18:28:07 UTC**: all eight displayed p/r integers and the directed-control modulus 17 had status `P`, with fid equal to the integer. `curve-selection.json` retains the 78 selected/rejected order checks and SHA-selected target coordinates. No candidate was given a target scalar. These curves are ordinary, nonsingular, and full-prime-order; there is no extension-field or transfer step. [pcc:unverified]

Eight independent bases were screened at primary `B=ceil(r^(1/6))` and stress `2B` on each curve. `candidate-dev.json` and its SHA-256 freeze and the development decision were committed before `candidate-holdout.json` existed. The holdout was then frozen before cold log controls and independent replay. The first development launcher failed while printing a zero count; `CORRECTION.md` records the pre-output key initialization, and the failed invocation remains in an invalid benchmark record. A later repeat invocation reproduced all 48 development arms' scientific fields, but its process peak RSS differed, so `candidate-dev-repeat.json` retains that output separately and the original frozen file was restored. The repeat is a repeatability check, not an independent sample. No sample size, checksum or target rule changed. [pcc:unverified]

| p | B | canonical tuples across 8 bases | retained true tuples | distinct S across bases | distinct T across bases | zero-T bases | checksum false point pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1429 | 4 | 672 | 2 | 671 | 2 | 6/8 | 702 |
| 1429 | 8 | 13,728 | 14 | 8,320 | 14 | 1/8 | 13,832 |
| 5741 | 5 | 1,680 | 0 | 1,640 | 0 | 8/8 | 1,668 |
| 5741 | 10 | 40,040 | 8 | 26,936 | 8 | 2/8 | 40,252 |
| 22961 | 6 | 3,696 | 0 | 3,687 | 0 | 8/8 | 3,672 |
| 22961 | 12 | 99,008 | 4 | 78,129 | 4 | 6/8 | 99,104 |
| **91867** | **7** | **7,392** | **1** | **7,320** | **1** | **7/8** | **7,409** |
| **91867** | **14** | **217,056** | **4** | **186,885** | **4** | **6/8** | **216,866** |

`S` and `T` are summed over independent bases in this table, not merged into one reusable multi-target table. For each arm, `summary.csv` gives the exact `S/r` and `T/r`, its setup M/S/A/I vector, the mean of 16 source-query cost vectors, the gate `setup + mean_query*r/T` (infinite for `T=0`), and peak RSS. This gate uses independent source draws; a sequential walk can lower per-probe group cost, but cannot repair the checksum's missing true points or the explicit setup floor. The false-point pairs count every `(six-tuple, full point)` for which the x checksum matches but the group sum does not, including opposite-point ambiguity. The holdout peak process RSS was 53.0 MB. [pcc:unverified]

At holdout primary size, the only finite filtered arm had `T=1` and an independent-probe gate of **24,671,557** counted Fp primitives (M+S+A+I as separate units); seven arms had infinite gates. At stress size, the best finite arm had `T=3` and a gate of **10,777,507** primitives; six arms had infinite gates. These scalar sums are diagnostics, not timings or a claim that I and M have equal hardware cost. The current explicit checksum construction enumerates `binomial(B+5,6)=Theta(B^6)=Theta(r)` canonical tuples and has that cold host-work floor even before probes. A direct 3+3 lookup uses `Theta(B^3)=Theta(r^(1/2))` entries; a full native-field FFT would touch `Theta(p)` coefficients. The observed retained counts cannot be extrapolated beyond these toy orders. [pcc:unverified]

## Cold target-log controls and independent replay

For **each of the 16 coordinate-only targets**, a fresh exact 3+3 table was built from scratch and a source walk recovered its log; no table was amortized across targets. A separate cold 32-jump negation-aware rho and three-partition classical rho recovered that *same Q*, counting jump setup, failed retries, Fp M/S/A/I and verification. The four holdout target logs were `43347,30936,9974,1872`. For the first holdout target, the exact 3+3 control used M/S/A/I=`9862/4931/28294/4667`, negation-aware rho used `11526/5763/20456/3693`, and classical rho used `20700/10350/61848/10314`; all three recovered log 43347 from cold start. Full per-target vectors, retries, pair tests and memory are in `controls.json`. These are correctness controls, not filtered-algorithm successes or population speedups. [pcc:unverified]

`audit.py` uses a separate affine group law to replay **all 64 arms**: base SHA streams, canonical/ordered/six-distinct counts, full-point support, retained support, false-positive pairs, 16 diagnostic sources and exact 3+3 pair tests. It also replays both rho walks' step sequences and independently checks each recovered `[k]G=Q`. Directed controls cover opposite-to-infinity, doubling, all-equal six-tuples, wrong log/sign, x-multimap opposite points, and a rational 2-torsion fixed-sign point over F17. Projective roots, auxiliary maps, singular systems, orbit bookkeeping and Gröbner regularity are outside this affine checksum mechanism. The audit is producer-run; the claims remain **[pcc:unverified]** pending independent signed verification. [pcc:unverified]

The exact 3+3 control, the existing direct quotient-Horner evaluator, the best IC implementation and automorphism-aware rho remain comparison boundaries. This work makes **no end-to-end gain, security or exponent claim**. Its evidence class is a scoped negative for the proposed native-field x-character checksum and a toy natural-target recovery control. [pcc:unverified]

## Reproduction

The committed `PROTOCOL.md`, `CORRECTION.md`, freeze manifests, `screen.py`, `solve_controls.py`, `audit.py`, `summarize.py` and raw JSON/CSV reproduce the panel. `REPORT.pdf` and `support.svg` render the outcome. Three measured benchrec records retain successful development-repeat, holdout and cold-control launchers; one invalid record retains the failed first development launcher and its subsequent successful invocation. Each record retains raw hashes and this report. [pcc:unverified]

The decomposition setting follows [Semaev's summation-polynomial paper](https://eprint.iacr.org/2004/031.pdf) and [Petit's prime-field index-calculus study](https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf). Their general decomposition formulations do not establish the coordinate checksum tested here. [pcc:unverified]
