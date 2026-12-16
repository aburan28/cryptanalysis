# Codex goals for Zhang's weighted net queries

1. **Validate bounded Gaussian-backed recovery on CPU.** Compare answers
   with independent finite-field arithmetic. Check scalar recovery on F47,
   absence in independent 7-torsion, cancellation, and signed exponents.
   Exercise the same tests through the published Cargo examples.
2. **Replace explicit sphere-term enumeration for one bounded query family.**
   Compile the constraints and coefficient tables without evaluating every
   digit vector. Compare the certified result with the exhaustive reference
   on frozen queries, including cancellation and repeated representations.
   Record how many coefficients and Gaussian calls each evaluation uses.
3. **Extend the verified query family.** Work from small binary and prime-field
   controls to bounded queries on ECC2K-130, ECC2-130 and ECCp-130. Check
   expected support and recovered witnesses with independent point arithmetic.
   [pcc:unverified]

The current work is CPU correctness. Challenge-scale solving and RTX PRO 4500
throughput remain later milestones. Measure GPU throughput after the GPU path
passes the same query and recovery checks. [pcc:unverified]

Draft PR #2968 builds on PR #2963. The existing Rust reference and separate
Lean replay provide test oracles. The published Lean policy takes its
finite-scan branch at all three Certicom field sizes. [pcc:unverified]

## Current integration

The scalar-node example lowers signed powers to a quadratic phase and
retains the box, windows and weight tables. The conformance evaluator
forms rational enclosures for individual Gaussian residue selectors with
Fourier inversion and an explicit bound on the positive aliases. It combines
those intervals and certifies integer rounding. It still visits each digit
vector to form the coefficient. [pcc:unverified]

The F47 recovery example now uses that backend for sphere and digit queries.
Sphere terms are still enumerated to form the requests. Repeated
representations of a scalar are counted with their multiplicities.
[pcc:unverified]

From `suite/`:

```sh
exp build -- cargo test --locked --release --example zhang_query --example zhang_reference
exp build -- cargo build --locked --release --example zhang_query --example zhang_reference
target/release/examples/zhang_query
target/release/examples/zhang_query --request
target/release/examples/zhang_reference --certified-recovery
```
