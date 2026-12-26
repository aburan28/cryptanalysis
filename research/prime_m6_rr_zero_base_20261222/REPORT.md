# Uniform Riemann–Roch zero divisors as six-summand factor bases

**Disposition: scoped negative, toy experimental panel plus exact asymptotic rejection bound.** [pcc:unverified]

## Mechanism and proof

For an ordinary full-prime-order curve `E(F_p)` of order `r`, set `B=ceil(r^(1/6))` and `d=B+1`. Draw a nonzero `f=A(x)+Bpoly(x)y` uniformly from the `d`-dimensional space `L(dO)`. Accept its distinct affine rational zero set as a factor base only if it contains at least `B` points. This is target-independent and has no planted point or hidden scalar. [pcc:unverified]

For any `B` distinct specified affine points `P_i`, genus-one Riemann–Roch gives `dim L(dO-sum P_i)=d-B=1`: a divisor of degree one on a genus-one curve has one-dimensional function space. Therefore `Pr(f(P_i)=0 for all i)=(p-1)/(p^(B+1)-1)` under the uniform nonzero law. If `Z` is the number of distinct affine rational zeros, linearity of expectation and Markov give the **exact factorial moment and acceptance bound**

`E[binom(Z,B)] = binom(r-1,B)*(p-1)/(p^(B+1)-1)`, and `Pr(Z>=B) <= E[binom(Z,B)]`.

Hasse's bound gives `r/p=1+O(p^(-1/2))`. For `B=Theta(r^(1/6))`, the bound is `(1+o(1))/B!`; hence independent random-function rejection needs `Omega(B!)` trials even if a trial costs one field operation. This is superpolynomial in `r` and rules out this sampling law as the missing `r^(1/3+o(1))` six-summand oracle. It is **not** an impossibility result for structured or adaptive functions. [pcc:unverified]

## Frozen panel and measured gate

The [protocol](PROTOCOL.md) and source preceded candidate results. The first three curves were development, and `p=102461` was untouched until the [development decision](DEV_DECISION.md) and raw results were committed. Each curve used 256 uniformly sampled nonzero functions and four coordinate-only natural targets. The selection tried 9, 17, 8 and 30 lexicographic curve candidates respectively, counting the full group order before accepting a prime-order ordinary curve. Curve selection, failed candidates and target rejections are recorded in [curve-selection.json](curve-selection.json); their costs are extra to the favorable gate below. [pcc:unverified]

| `p` | `r` | `B` | accepted / 256 | mean root Fp ops (M+S+A+I) | exact upper `p_base` | mean ops / upper `p_base` | `sqrt(r)` | cold BSGS mean | cold rho mean |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1601 | 1637 | 4 | 3 | 1,428 | 0.04523675 | 31,567 | 40.46 | 906 | 14,485 |
| 6421 | 6367 | 5 | 1 | 2,451 | 0.007968720 | 307,556 | 79.79 | 1,431 | 70,763 |
| 25621 | 25603 | 6 | 0 | 3,644 | 0.001381857 | 2,636,854 | 160.01 | 2,640 | 134,105 |
| 102461 (holdout) | 102547 | 7 | 0 | 5,741 | 0.0001995250 | 28,774,048 | 320.23 | 5,122 | 559,299 |

The arithmetic vector charges norm construction, `x^p-x` reduction, gcd, polynomial splitting and rejected split attempts, square-root/Legendre and `y` recovery, and candidate verification. `I` is one primitive field inversion; it is not also charged as exponentiation. [summary.csv](summary.csv) retains the separate M/S/A/I components, split counts and peak RSS. SHA coefficient draws and ordinary host bookkeeping are recorded but not converted to field operations. Measured mean cost divided by the *proved upper* acceptance probability is a favorable estimated cost floor, not an end-to-end solver timing or a confidence interval. The rigorous asymptotic floor uses only one operation per rejection trial. [pcc:unverified]

The gate sets `N_relations=1` favorably; actual index calculus would require enough independent verified rows, sparse linear algebra and target descent. Accepted bases at the first two rungs had six-sum support `S/r=84/1637` and `209/6367`; this is for a uniform full-point source and is not a held-out target hit rate. The 256-trial sample has no exponent inference. There is no end-to-end gain, and no algorithm here recovers a target log from these bases. The strongest direct resultant/quotient-Horner IC baseline would only strengthen this negative decision, since even one accepted random base costs more than cold BSGS on the tested curves. [pcc:unverified]

## Controls and replay

The [candidate development](candidate-dev.json) and [holdout](candidate-holdout.json) outputs froze before logs were computed. Cold BSGS and a 32-jump negation-aware rho independently recovered **all 16** natural target logs from coordinates on the same curves and points; the table above counts each control's full setup, walk, failed rho retries and verification, in underlying `F_p` primitive operations. Rho has poor mixing on some toy rows, so BSGS is the stronger measured control and no rho speedup is claimed. [controls.json](controls.json) holds every recovered log and cost vector. [pcc:unverified]

An independent affine group law and direct evaluation at **every rational point** matched all 1,024 candidate zero sets and verified the 16 logs. The audit evaluated 34,854,400 point/function pairs in total, checked evaluation-matrix rank `B` in each curve, and checked directed constant, repeated-abscissa and repeated-factor functions. The natural samples had no leading-degree drop, repeated norm, double branch or rational 2-torsion; the last is impossible in these odd prime-order groups. [audit.json](audit.json) and [audit.py](audit.py) hold the replay. This is an independent program path, but not a PCC signed verdict. [pcc:unverified]

FactorDB was queried before selection and again at **2026-12-22 18:54:22 UTC**. All field and subgroup numbers have status `P`, with fids `1601,1637,6421,6367,25621,25603,102461,102547` respectively; [factordb-recheck.json](factordb-recheck.json) contains the returned records. No factorization or probable-prime claim is inferred. [pcc:unverified]

## Boundary and next obligation

This eliminates only independent uniform nonzero sampling in `L((B+1)O)` as a way to manufacture a `B≈r^(1/6)` factor base. A next mechanism must construct or find a dense rational zero divisor with a proven and measured **total cold** setup below the same-target square-root boundary, including its structure search, root recovery, relation rank, sparse solve, target descent and memory. A chosen product of known factors is a correctness construction, not a random-yield result. The wider `r^(1/3+o(1))` goal remains open. [pcc:unverified]

## Reproduction and provenance

Run `python3 screen.py select`, then `dev`, freeze the development decision, then `holdout`; run `solve_controls.py` only after both candidate files are frozen, followed by `audit.py` and `render_report.py`. The source and raw-output SHA-256 values are in [source-hashes.json](source-hashes.json). The four benchmark records under `benchmarks/records/` capture host, commit, command, raw hashes and report paths. The [cost diagram](cost-comparison.svg) and [PDF](cost-comparison.pdf) use the same summary values. [pcc:unverified]
