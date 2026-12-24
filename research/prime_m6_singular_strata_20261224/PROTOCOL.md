# Repeated-abscissa six-sum screen — frozen protocol

Frozen before outcomes on 2026-12-24 UTC. Evidence class: exploratory toy-only mechanism screen. The diagonal `x_1=x_2` is called a *candidate* singular stratum; repeated abscissae alone do not prove a singular point of the full Semaev variety. No Gröbner or general-solver claim is made. [pcc:unverified]

## Hypothesis and algebra

For `E: y²=x³+ax+b`, the three-point summation polynomial becomes linear in its third abscissa on `x_1=x_2=x` when `y≠0`. The same-sign full-point branch is `P+P=2P`; the opposite-sign branch is `P+(-P)=O` and carries a cancellation, not an independent relation. Test whether selecting this diagonal makes six-summand target relations cheap enough to offset its smaller search space. The exact oracle-scale obstruction to test is that at most `B^5` ordered full-point tuples of the form `(P_i,P_i,P_j,P_k,P_l,P_m)` exist. For a uniform arbitrary target in a prime subgroup of order `r`, coverage is at most `B^5/(r-1-B)` after excluding the base. At `B=Theta(r^(1/6))`, this tends to zero. This bound does not address implicit algebraic solution methods outside the diagonal.

## Frozen experiment

- Curves `(p,a,b,r)`: `(1019,6,19,1061)`, `(2027,5,29,1951)`, `(5009,7,31,5011)`. Confirm ordinary, nonsingular, prime-order, nonanomalous by counted points. FactorDB p/r status checked before this protocol. The base contains the first `B` full points with canonical smaller `y` as abscissae increase, rejecting nonresidues. Two independently reported base sizes per curve: `B=round(r^(1/6))` and `B=round(r^(1/3))`, minimum 2.
- One target per curve, sampled uniformly from all nonidentity points outside the union of the two bases using child stream `target:<p>`. Only its coordinates enter the candidate and rho solvers. Same target for every arm on a curve. Seed manifest below; public master does not encode a planted target scalar.
- For each base size, compare a random ordered six-tuple arm with a forced diagonal `(i,i,j,k,l,m)` arm, 10,000 trials each. The primary endpoint is `charged A+M+S per trial / target-averaged p_rel` multiplied by `B` required rows. Report observed fixed-target hits and exact target-averaged upper bound separately; zero hits are zero observations, not a proof of impossible decomposition.
- Construct the root table and curve-point list cold, charge rejected base candidates, failed trials, all affine group operations and exponentiation work inside inversions (report `I` separately, without double counting). Build an `r`-entry log table only for the toy correctness control and charge it and its memory. Recover every held-out target log from cold via a separate 16-jump negation-canonical rho and plain three-way rho; report the cheaper same-target rho arm, its setup, all field operations, and verification. Candidate attempts only need to find relations; no sparse matrix, descent engine, or generalized solver is implemented, so no end-to-end speedup may be claimed. [pcc:unverified]
- Check point-law exceptional branches: identity, doubling, opposite points, `y=0`, repeated abscissae, wrong sign, and six-tuples with all entries equal. Any cancellation row is excluded from useful-rank claims. There are no orbit, torsion, or isogeny columns; full-point rows keep integer coefficients, so diagonal entries have coefficient 2.

## Interpretation and limits

Prediction: the `B=Theta(r^(1/6))` diagonal misses most arbitrary targets by support count, and independent diagonal draws still cost at least `Omega(r B)` primitive trials to collect `B` relations for a varying uniform target, even granting independent useful rank and free linear algebra. At `B=Theta(r^(1/3))`, this is `Omega(r^(4/3))` trials. The exact target-averaged bound, not a fitted toy exponent, decides the scoped mechanism. A successful explicit implicit solver for the diagonal or a demonstrably correlated search would change this conclusion and requires a new complexity screen.

No performance confidence interval, equivalence test, growing-security-size claim, or family-disjoint final holdout is planned. The panel is a mechanism falsification control, not evidence for security. Current best direct IC and automorphism-aware rho remain required for any later performance claim.

## Replay and seed manifest

`python3 research/prime_m6_singular_strata_20261224/screen.py --seed 20261224 --trials 10000` writes JSON to stdout. Child streams use SHA-256 of `prime-m6-diagonal-v1|20261224|<label>` interpreted as an integer for Python 3.12 `random.Random`. Labels are `target:<p>`, `tuple:<p>:<B>:<arm>`, `rho:<p>`. Source/runner hashes and exact replay receipt will be recorded after implementation.
