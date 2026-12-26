# Quadratic-twist relation generation after Frobenius projection

## Abstract

We test whether a quadratic twist can be used only as an auxiliary source of
relations for ordinary prime-field ECDLP index calculus. On a public
prime-order toy curve, exhaustive formal-Semaev S5 searches produce many mixed
decompositions, including nondegenerate three-twist zero relations. Frobenius
trace nevertheless removes every twist term from the ordinary relation.
After deduplication, the mixed rows are exactly the direct one-/two-summand
rows, with no rank or coverage gain and substantially more polynomial work.
This is a finite operation-count validation of the projection obstruction, not
an asymptotic impossibility theorem or an ECDLP security claim.
[pcc:unverified]

## 1. Exact projection argument

Let E: y^2 = f(x) = x^3 + Ax + B over F_p, choose a nonsquare delta, and write
F_(p^2) = F_p(u), u^2 = delta. Represent the twist by delta*y^2 = f(x), embedded
in E(F_(p^2)) by (x,y) maps to (x,uy). For ordinary R and embedded twist T,
Frobenius pi satisfies pi(R) = R and pi(T) = -T. [pcc:unverified]

Suppose an ordinary target R has a mixed decomposition

    R = S_E + S_T,
    S_E = sum_i s_i R_i,  S_T = sum_j t_j T_j.

Trace 1 + pi and anti-trace 1 - pi give

    2R = 2S_E,       O = 2S_T.

On odd-order components, R = S_E and S_T = O. The ordinary projection therefore
contains no twist term. A mixed relation with k ordinary summands projects to a
k-summand ordinary relation, while its twist part is an independent zero-sum
relation. Pure twist relations project to 0 = 0. Twist rows cannot add
independent ordinary rank or couple ordinary and twist logarithms through this
construction. Small cofactors require only bounded two-torsion bookkeeping;
the test curve and its twist both have odd order. [pcc:unverified]

The remaining possible advantage would be algorithmic: a padded higher-arity
system could conceivably recover shorter rows faster than direct search. Raw
mixed counts do not establish that advantage. The acceptance metric must be
unique projected rows, rank, coverage, failed targets, and fully charged root
search and linear algebra. [pcc:unverified]

## 2. Frozen instance and arms

The curve is

    E/F_103: y^2 = x^3 + 2x + 11,
    #E(F_103) = 97,  twist order = 111,  delta = 3.

The boxes are x = 0..7 and x = 0..11. Square f(x) supplies an ordinary
x-position; nonsquare f(x) supplies a twist x-position. No selected x has
f(x) = 0. All 96 affine ordinary targets are searched, paired by x(R), with
complete sign recovery. No secret logarithm is used to generate or certify a
relation. [pcc:unverified]

The three searches are:

1. twist-augmented four-summand S5 over the full box;
2. ordinary-only four-summand S5 over ordinary x-positions;
3. direct lower-arity ordinary search using S3, plus one-summand membership
   when the larger box produces one-ordinary/three-twist relations.

For the smaller box all mixed rows have two ordinary summands, so the exact
direct comparator is S3 alone. For the larger box the comparator includes the
14 one-summand membership rows. [pcc:unverified]

## 3. Formal Semaev resultants

The implementation evaluates

    S3(u,v,z) = (u-v)^2 z^2
              - 2((uv+A)(u+v)+2B)z
              + (uv-A)^2 - 4B(u+v),
    S4(x1,x2,x3,X) = Res_z(S3(x1,x2,z), S3(x3,X,z)),
    S5(x1,x2,x3,x4,xR) = Res_X(S4(x1,x2,x3,X), S3(x4,xR,X)).

Resultants use their formal degrees: quadratic/quadratic for S4 and
quartic/quadratic for S5. Zero leading coefficients are retained in the
Sylvester matrices. This is the specialization of the generic recursive
Semaev polynomial, not a new resultant computed after reducing the degree at
the specialized point. Sign recovery and direct group-law addition then reject
spurious roots. [pcc:unverified]

This distinction matters only on degenerate loci. Independent symbolic S4 and
S5 controls pin both ordinary and leading-coefficient-zero cases. A separate
full-degree quartic/quadratic formula agrees with the Sylvester implementation
on 150 deterministic random controls. [pcc:unverified]

## 4. Mixed versus direct lower-arity rows

| Box | Mixed raw | Direct raw | Unique mixed (R,row) | Unique direct (R,row) | Rank | Coverage |
|---|---:|---:|---:|---:|---:|---:|
| 0..7 | 6,480 | 180 | 50 | 50 | 5 | 36/96 |
| 0..11 | 23,184 | 378 | 112 | 112 | 7 | 64/96 |

For both boxes the mixed and direct target--row sets are exactly equal; the
set differences are empty in both directions. Raw mixed decompositions per
unique target--row pair are 129.6 and 207, versus 3.6 and 3.375 for the direct
searches. [pcc:unverified]

Degeneracy accounting:

| Box | Two ordinary + two twist, repeated twist x | One ordinary + three nonrepeating twist | Other mixed |
|---|---:|---:|---:|
| 0..7 | 6,480 | 0 | 0 |
| 0..11 | 21,840 | 1,344 | 0 |

Every accepted mixed decomposition was checked by explicit F_(103^2) group
arithmetic. Ordinary_sum = R and twist_sum = O hold in every case. The 1,344
nondegenerate three-twist decompositions reduce to only 14 one-summand
ordinary target--row pairs. [pcc:unverified]

## 5. Ordinary union, rank, and failed targets

| Box | Ordinary S5 unique rows | Ordinary + mixed union | Ordinary + direct union | Union rank | Union coverage |
|---|---:|---:|---:|---:|---:|
| 0..7 | 492 | 492 | 492 | 5 | 94/96 |
| 0..11 | 1,742 | 1,756 | 1,756 | 7 | 96/96 |

The complete unions are exactly equal. The small box leaves the same two
targets uncovered on both arms; the large box covers all targets on both arms.
Rank is computed modulo the prime order 97. [pcc:unverified]

## 6. Polynomial-evaluation accounting

| Box | Twist-augmented S5 | Ordinary S5 | Direct lower arities | Separate baseline | Augmented / baseline |
|---|---:|---:|---:|---:|---:|
| 0..7 | 196,608 | 30,000 | 1,200 | 31,200 | 6.301538x |
| 0..11 | 995,328 | 115,248 | 2,688 | 117,936 | 8.439560x |

The separate baseline is ordinary S5 plus direct lower arities and reproduces
the complete twist-augmented union. These are exact evaluation counts, not
elapsed times. No CPU-isolation tier, wall-time speedup, end-to-end DLP solve,
or Pollard-rho comparison is claimed. The higher-degree S5 evaluation is also
more expensive than an S3/membership check, so the ratios are not evidence of
a hidden wall-time gain for the twist arm. [pcc:unverified]

## 7. Correction to exploratory raw counts

An earlier interactive evaluator reduced resultants to their actual specialized
degrees on leading-coefficient zeros. Formal Semaev specialization gives the
following corrected values:

| Metric | Exploratory | Formal | Delta |
|---|---:|---:|---:|
| Small-box S5 roots | 4,352 | 4,364 | +12 |
| Small-box ordinary S5 decompositions | 19,156 | 19,252 | +96 |
| Large-box S5 roots | 17,913 | 17,994 | +81 |
| Large-box ordinary S5 decompositions | 74,740 | 75,052 | +312 |
| Large-box mixed decompositions | 22,848 | 23,184 | +336 |
| Large-box nonrepeating three-twist decompositions | 1,008 | 1,344 | +336 |

Unique target--row sets, exact set equalities, rank, coverage, evaluation
counts, and the negative interpretation are unchanged. The formal values in
this report and results.json supersede the exploratory raw values.
[pcc:unverified]

## 8. Interpretation and limits

The twist is a source of padded encodings of shorter ordinary relations, not a
source of new independent ordinary rows in this construction. Repeated twist
pairs create many duplicate two-summand rows. Nondegenerate three-twist zero
relations can also pad trivial one-summand rows. Neither observation supplies a
relation-counting speedup. [pcc:unverified]

The exact projection argument is independent of these finite counts. The
operation-count tables are limited to one public toy curve, two boxes, and
four-summand S5. They do not exclude an unrelated root solver, a different
auxiliary construction, or a special curve/oracle model. A future claim must
show additional projected ordinary rank/coverage or a fully charged solver
that beats direct lower-arity search after deduplication, failed attempts, and
linear algebra. [pcc:unverified]

## 9. Validation summary

The standalone Rust source compiles in release and test modes with -D warnings.
Seven tests pass: Frobenius separation, five exact formal S4 controls plus
symmetry/degree, 150 full-degree resultant cross-checks plus additional S5
controls, 15 independent formal symbolic S5 values, actual S3 decomposition
roots, and both complete expected-count replays. The main executable checks
all frozen metrics and writes results.json. [pcc:unverified]

See VALIDATION.md for commands, toolchain, hashes, and submission limitations.
No PCC claim is minted by this producer. [pcc:unverified]

## 10. Sources checked

- Antoine Joux and Vanessa Vitse, "Elliptic Curve Discrete Logarithm Problem
  over Small Degree Extension Fields," Journal of Cryptology 26 (2013).
  Their sign-finding discussion notes that non-factor-base roots can lie on
  the quadratic twist and that ordinary/twist intersection is only 2-torsion:
  https://hal.science/hal-01981543/document
- I. A. Semaev, "New algorithm for the discrete logarithm problem on elliptic
  curves," summation-polynomial background:
  https://arxiv.org/abs/1504.01175
- SafeCurves twist-security discussion, separating invalid-curve/ladder
  attacks from passive ECDLP relation generation:
  https://safecurves.cr.yp.to/twist.html

These sources provide prior-art context. The finite counts are produced by the
committed Rust implementation, not quoted from those sources. [pcc:unverified]
