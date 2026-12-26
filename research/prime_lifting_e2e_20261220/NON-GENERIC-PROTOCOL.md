# Non-generic prime-field relation-structure protocol

Protocol `EXP-PRIME-HILBERT-RELATION-20261220-V1`, frozen before outcomes. Tracking draft
cryptanalysis#3108. This is the first coordinate-level mechanism screen after the lifting E2E baseline.

## Question

For two-summand signed relations `(x(P_i), x(P_j), x(±P_i±P_j))`, does restricting the first two
coordinates to a constructed factor base create polynomial dependencies beyond those on matched curve
controls? A robust dependency below the factor-base membership degree could supply a non-generic
algebraic decomposition mechanism. A rank observation alone is not an algorithm; any positive requires
an explicit polynomial and a fresh end-to-end decomposition-cost test.

## Fixed inputs

Public curves `(p,a,b) = (67,3,5), (127,3,2), (251,3,12)`. For each, construct actual x-liftable point
sets of size `N=8` by three deterministic laws:

1. interval: increasing integer x candidates;
2. quadratic: increasing z with `x=z^2+1`;
3. random: SplitMix64 seed 20261220 x candidates.

Enumerate all four sign choices for every ordered pair, omit infinity sums and retain affine coordinates
and duplicates. Generate the same number of control rows from deterministic random curve points. For
each total degree `d=1..N`, evaluate all three-variable monomials through degree d and compute exact
row rank over the source prime field for both relation and control matrices.

Record both full-minus-box and control-minus-box differences; do not clamp negative sampling fluctuations.
Control rank may itself be deficient from universal curve relations, so control-minus-box is the primary
rank signal and every candidate must also be nonzero on a control row. The built-in membership
polynomials `prod_{s in S}(x_i-s)` for i=1,2 must produce at least two missing box directions relative
to the control at d=N.

## Decision and limits

- Positive control required on every instance/base; failure invalidates that cell.
- Mechanism signal: full rank minus box rank and control rank minus box rank are both positive for the
  same d<N, reproducibly in a second identical run. Extract a box-nullspace polynomial and show it does
  not vanish on a control row before escalation.
- Null in scope: no such d<N across the three construction laws. Larger N, other factor bases and
  specialized target systems remain outside the bounded result.
- Deterministic development screen only: three small curves, N=8, at most 256 ordered rows before
  infinity omissions and 165 monomials per matrix. No wall-time comparison, paid job or target recovery.
- Two byte-identical runs. Rank data alone carry no novelty or general ECDLP conclusion.

## Evidence

Native Rust source/unit controls, frozen JSON input, source/binary hashes and both raw reports under
`raw/hilbert/`. Store large evidence on NAS. Any positive polynomial goes to a separately frozen
coordinate-only target/decomposition protocol with full per-query cost and same-target rho. Preserve the
result in the study's combined visual report.
