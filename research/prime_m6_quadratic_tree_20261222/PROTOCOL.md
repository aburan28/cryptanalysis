# Frozen quadratic preimage-tree six-summand screen

## Mechanism and scope

Test a factor base whose x-coordinates are rational leaves of a composed chain of degree-two maps `f_j(X)=(X-c_j)^2+d_j` over Fp. Starting from a public `t0`, reverse each map: every current target `t` has two distinct Fp preimages exactly when `t-d_j` is a nonzero quadratic residue. Choose `d_j` by a target-independent affine permutation of Fp; choose `c_j` by a separate public hash. On the final successful level, try 64 public `c_j` translations and keep the one yielding the largest number of distinct curve lifts. Select the positive canonical y for each lift. This is an explicit, low-degree composition of the sort proposed for prime-field index calculus by Petit et al., without their smooth `p-1` or auxiliary-curve construction. It is not a general factor-base construction theorem. [pcc:unverified]

The primary cold construction screen counts **every** rejected candidate `d`, each Legendre test, accepted square root, each final translation's curve lift, hash draw, field M/S/A/I, wall time, and peak memory. Search at most `min(p, 262144)` distinct `d` candidates at each level. On exhaustion retain the last completed level as a censored partial tree and do not claim a full-size basis. The first `c_j` for nonfinal levels is one public SHA-256 draw; the final translation is best of 64 public SHA-256 draws and its tests are charged. Branch duplicates, zero radicands, 2-torsion, fixed points and wrong inverse maps are controls. A quadratic composition root is accepted only after direct forward-map replay and full curve lift. [pcc:unverified]

## Frozen panel and source law

Use four previously audited ordinary full-prime-order toy curves `(p,a,b,r,G,depth)`:

- `(4099,3368,1303,4073,(2,1636),4)`;
- `(65519,35217,65113,65831,(0,23000),5)`;
- `(131071,35095,108302,131009,(1,58832),5)`;
- `(524287,45093,323012,524497,(0,415214),5)`.

FactorDB recheck at `2026-12-22T15:02:04Z`: the eight p/r fids equal their displayed integers and all statuses are `P`. New domain-separated SHA-256 streams determine `t0`, the `d` permutation, all translations, the coordinate-only Q, and eight public nonzero source shifts. Q must be out of the base and generator x-coordinate. For each shift `u`, set `T=Q+[u]G`; reject only `T=O`. The exact eligible source law has `r-2` elements, excluding Q (zero shift) and O. [pcc:unverified]

## Minimal relation and control gate

Before any solver plumbing, build only a signed 3+3 meet-in-the-middle relation probe on the *same* tree base and eight natural sources. It includes all distinct six-label, 64-sign witnesses, full-point verification, and its cold table/query Fp and memory costs. Independently audit the exact signed six-summand support probability after candidate output freeze using BSGS base logs and a distinct-label cyclic bitset DP; the auditor never supplies scalars to the candidate. Run a same-Q cold Pollard rho that recovers each held-out log, counting underlying Fp operations. The primary gate is `(fully charged 8-source cold Fp / 8 / exact p_rel) * N`, compared with `sqrt(r)` and direct signed 3+3. Also report an optimistic construction-only floor granting free relation queries and independent row rank: `C_setup + N` and the stage-specific exact good-`d` density `M/p`. A zero support arm has infinite projected cost, not mathematical failure. No sample CI or equivalence claim is needed for exact finite support and an eight-source correctness control. [pcc:unverified]

For an asymptotic negative, distinguish a proved output/setup term from the heuristic independent-residue model: with `k` current leaves, a uniformly sampled `d` succeeds with observed density `M/p`; if independent quadratic characters held, its expected density would be `2^(-k)` and the final `k=Theta(N)` split would cost `2^Theta(N)` rejected trials. Do not claim that model as a theorem for every ordinary curve or every adaptive composition. Test repeated branches, all-equal inputs, degree drops, projective infinity, double/proportional matches, coincident targets, 2-torsion, fixed orbits, wrong signs/maps and multimap collisions before any general performance claim. No end-to-end rank, sparse LA, descent or growing-size security inference follows from this component screen. [pcc:unverified]

Freeze candidate outputs and hashes before BSGS support/log recovery. Keep invalid runs and denominator corrections as dated amendments rather than changing this source-law declaration after outcomes. Report direct signed 3+3, best available IC implementation and automorphism-aware rho as stronger baselines if making any performance claim; the plain rho here is a same-target correctness control. [pcc:unverified]
