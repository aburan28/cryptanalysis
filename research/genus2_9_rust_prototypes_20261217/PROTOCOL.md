# Bounded Rust screens for 24 genus 2–9 leads

This is an implementation protocol for the proposal cards in
[the lead report](../../docs/ic/index-calculus-leads-genus-2-9-20261217/REPORT.md).
It does not support an attack-cost or discrete-logarithm claim.

## Fixed inputs and controls

- The executable table is the 24 IDs in src/probes.rs, in report order.
- Only public deterministic toy inputs are used. Prime fields are 5, 7, 11,
  and 13. Nodal fixtures search seeds 1 through 4096 with the fixed LCG in
  src/plane.rs and require the prescribed rational nodes to be ordinary
  and split with no other *rational* projective singularities.
- The quartic and smooth quintic are Fermat models in characteristic 7.
  Their derivative criterion establishes geometric smoothness.
- The cubic-cover RHS is checked squarefree by polynomial gcd. The split
  genus-five sample has four simple and two double finite branch points,
  with ramification at infinity; it is not a one-point squarefree sample.
- Formal relation rows and cold-cost inputs are synthetic. Their entries
  are in source. They are controls for rank, folding, graph, and selection
  logic, not observations of a relation collector or a timed solver.
- Direct versus cached line sections, staged versus full toy factorization,
  missing versus supplied formal automorphism scalars, and rank versus
  graph nullity are explicit internal controls.

## Run and acceptance criteria

From the repository root, with a Rust 1.87 or newer toolchain:

    cargo test --manifest-path research/genus2_9_rust_prototypes_20261217/Cargo.toml
    cargo run --manifest-path research/genus2_9_rust_prototypes_20261217/Cargo.toml -- --all

The test suite must pass, the CLI must print exactly two lines for each
distinct ID (diagnostic and blocker), every diagnostic and blocker must be
nonempty, and invalid IDs must fail. The direct and cached line-section
polynomials and the staged/full smoothness decisions must agree exactly.
Every nodal fixture must satisfy its rational-point and tangent-cone
checks. A supplied formal fold scalar must satisfy orbit consistency; an
absent scalar must refuse folding.

This screen is bounded to unit tests and one accepted --all CLI invocation.
An initial exploratory invocation exposed missing endpoint, pencil-union,
and core/selector diagnostics; the code was revised before the accepted
output was retained. No
timing, subgroup, target, Jacobian order, relation replay, or discrete
logarithm is attempted. Do not compare these toy operation counts to rho
or transfer any model screen to a cryptographic curve.

## Interpretation

The output is a reproducible software smoke screen for each card. Geometric
genus of nodal models, normalization and branch preimages, Picard/Jacobian
arithmetic, subgroup automorphism scalars, full relation rank, and matched
cold costs remain separate proof or implementation obligations. A later
performance experiment would need its own frozen same-instance protocol,
controls, and independent evidence.
