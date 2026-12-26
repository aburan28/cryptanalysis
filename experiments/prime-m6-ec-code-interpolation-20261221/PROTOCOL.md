# Frozen zero-word elliptic-code interpolation screen

Study `prime-m6-ec-code-interpolation-20261221`, v1. Freeze this and `SEEDS.json` before implementing code or sampling outcomes. The tested mechanism is the standard Guruswami–Sudan style root-forcing argument for the zero word in the elliptic evaluation code L(7O). This is a component falsification attempt, not a list-decoder impossibility theorem or a logarithm recovery claim.

## Relation and candidate

On an ordinary prime-field elliptic curve, form six disjoint ordered factor-base lists of N points. An ordered six-index tuple is a valid relation only when its exact full-point sum equals the coordinate-only target Q. For a relation with distinct base points and -Q, Riemann–Roch gives a unique line of functions f in L(7O) vanishing at those seven points. In basis (1,x,y,x²,xy,x³,x²y), inspect the kernel of the 7×7 evaluation matrix and verify the pole-order-seven coefficient is nonzero. Do not confuse a matrix-kernel dimension with logarithm rank or count x-only/sign-reversed hits.

Candidate interpolation sets A(Z)=sum a_j Z^j, a_j in L((D-7j)O), so A(f) has pole degree at most D. The standard root-forcing certificate requires D at least 7 to include Z and D strictly less than seven distinct zeros to imply A(f)=0. Test D=0..14 and multiplicities s=1..3, where the bounds scale to D>=7s and D<7s. Record the equality barrier, including trivial Z^s. This tests this root-forcing method, not arbitrary algebraic solvers.

## Frozen panel and endpoints

Use public ordinary prime-order toy curves (p,a,b,r,N): (2579,983,1748,2621,4), (33647,24268,14204,33547,6), (63211,54713,13500,63647,7), (1000003,484738,561450,999377,10). Check p and r in FactorDB before run and again before reporting. SHA child streams select 6N disjoint low-third-x points and 64 high-third-x natural targets per curve, canonical even y. Save accepted and rejected x candidates. No planted log enters the evaluator.

For every target, enumerate exact 3+3 full-point relations as the strongest direct control. Sample 256 deterministic six-index tuples per target; evaluate 7×7 matrices with counted Fp M/S/A/I and count exact hits. Report complete hit count, sample hit count and `p_rel` under a uniform target of exactly 1/r. Empirical hits/(64·N^6) is descriptive, with zeros censored. The primary gate is whether `(cost_per_trial/p_rel)·6N` can trend below r^(1/2); include the optimistic lower bound `6N·r` for one tested tuple per relation absent useful interpolation. Do not fit a security exponent from toy rungs. Charge base construction/rejections, root/Legendre, matrix elimination, failed tuples, matching memory, possible sparse linear algebra, descent and verification at the stated boundary. Any performance claim would require cold held-out logs with matched same-target automorphism-aware rho counting Fp operations; this screen makes none.

Verify relation points distinct, infinity, repeated abscissae, all-equal triples, 2-torsion, proportional rows, wrong sign/target, and leading-degree drops explicitly where feasible. Preserve raw inputs and independent Sage replay of every hit. The result taxonomy is a scoped negative or inconclusive component mechanism. Log an exact asymptotic failure term; a small matrix is not an attack.
