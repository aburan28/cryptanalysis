# Rust screens for the genus 2–9 index-calculus leads

This dependency-free crate gives each of the [24 proposal cards](../../docs/ic/index-calculus-leads-genus-2-9-20261217/REPORT.md) an executable, bounded toy screen. The [literature review](../../docs/ic/literature-genus-2-9-20261217/REPORT.md) supplies the published context and references. The [protocol](PROTOCOL.md) fixes inputs and controls; [CLI output](OUTPUT.txt) records the self-check. [pcc:unverified]

Run with Rust 1.87 or later:

    cargo test --manifest-path research/genus2_9_rust_prototypes_20261217/Cargo.toml
    cargo run --manifest-path research/genus2_9_rust_prototypes_20261217/Cargo.toml -- --all
    cargo run --manifest-path research/genus2_9_rust_prototypes_20261217/Cargo.toml -- G7-M

The executable returns a diagnostic and a blocker for every ID. These are toy screens, not index-calculus solves. No complete Jacobian relation collector, target descent, or matched cold cost is implemented here. Formal matrix rows and costs are synthetic inputs, not attack measurements. The plane-node search checks rational singularities and tangent cones, while geometric normalization still needs a certificate. [pcc:unverified]

| Lead | Executable screen | Missing for the proposed attack |
| --- | --- | --- |
| G2-M | Squarefree hyperelliptic fixture, both Mumford signs, support smoothness | Kummer coordinate filter and signed replay |
| G2-R | Degree-two factor profile, capped partial graph | Replayed genus-two partial relations |
| G2-C | Involution orbit columns and rank threshold | Subgroup scalar and cold solve |
| G3-M | Cached and direct four-point quartic line sections through rational point pairs | Picard hyperplane-column replay and cost |
| G3-R | Two-large-prime graph nullity and formal row rank | Hyperelliptic relation replay |
| G3-C | Cubic orbit fold, rank threshold, missing-scalar refusal | Certified Picard scalar and cold solve |
| G4-M | Split-quadric ruling and degree-three cubic restrictions | Mixed-section Picard relations |
| G4-R | Two split rational nodes and node-pencil residuals | Normalization and line-divisor pullback |
| G4-C | Mixed-degree smoothness and charged toy cold selector | Measured same-instance matrix costs |
| G5-M | One-node plane-quintic pencil | Normalization and line-divisor pullback |
| G5-R | Six finite branch points, infinity, and cubic-cover line schedule | Relation replay and paired collector |
| G5-C | Pool cap, graph nullity, and marginal formal rank | Charged partial-relation cost |
| G6-M | Smooth Fermat quintic and two-point line sections | Plane-quintic Picard arithmetic |
| G6-R | Squarefree degree-seven cubic-cover schedule | Divisor identities and full relation rank |
| G6-C | Cubic formal fold and rank threshold | Certified subgroup scalar and solver cost |
| G7-M | Three-node sextic pencils and unique projective line union | Geometric genus and branch normalization |
| G7-R | Squarefree degree-eight cubic-cover schedule | Replayed relation yield and cost |
| G7-C | Degree-two/three factor screen, formal rank, incidence two-core | Measured sparse LA and cold total |
| G8-M | Two-node sextic pencils and unique line union | Geometric genus and branch normalization |
| G8-R | Exact staged/full toy factorization comparison | Production path timing and cold solve |
| G8-C | Quadratic-field Frobenius orbit and refused unknown-scalar fold | Jacobian scalar certificate |
| G9-M | One-node sextic pencil capacity | Geometric genus and branch normalization |
| G9-R | Squarefree degree-ten cubic-cover schedule | Replayed relation yield and cost |
| G9-C | Relation-only proxy versus train/held-out synthetic cold selector | Frozen measured A/B costs |

The arithmetic primitives live in src/field.rs, src/polynomial.rs, src/plane.rs, src/cover.rs, and src/relations.rs. The card registry and CLI live in src/probes.rs and src/main.rs. Existing suite code has production-oriented smoothness, collectors, folding, and plane-quartic arithmetic; this crate isolates the proposed screens so unsupported higher-degree plane arithmetic is not presented as a completed attack. [pcc:unverified]

## Local self-check

With Rust 1.87, 13 unit tests passed, the formatting check passed, and the accepted CLI output contained 48 lines for 24 distinct IDs. The SHA-256 of OUTPUT.txt is `2d368340dfbf6fe5741ca5d9e1ee0b274466badbd0dc5c50e03bdb97d5959232`. These are author-run checks and remain unverified under the repository evidence policy. [pcc:unverified]
