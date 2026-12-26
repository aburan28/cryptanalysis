# Protocol: base-field p+1 weak Solinas and pseudo-Mersenne fields

Status: retrospective/exploratory protocol for experiments already run in the research session; no speedup or standard-curve claim is made.

## Question

Determine whether sparse Solinas or pseudo-Mersenne p+1 structure gives a base-field ECDLP attack, separating (a) trace-zero curves with #E(F_p)=p+1 from (b) arbitrary nonzero-trace curves and auxiliary Chebyshev-Semaev systems.

## Fixed scope

- Work only on synthetic fields and explicitly constructed trace-zero curves.
- Do not claim an attack on standardized P-256, Curve25519, or other nonzero-trace groups.
- Use only F_p arithmetic for the ECDLP recoveries.
- Report the largest prime factor of p+1, the algebraic component bound, exact factorization checks, recovered-scalar verification, failures, and bounded-search limits.
- Treat wall times from the exploratory container as correctness diagnostics, not isolated benchmark results or speedup measurements.

## Reproduction plan

1. Native Rust example `suite/examples/pplus1_solinas.rs` will contain sparse polynomial evaluation, explicit component-bound accounting, pinned factorization fixtures, trace-zero constructors, and PH recovery tests.
2. Unit tests will verify the 104-, 113-, 129-, and 256-bit p+1 identities and the 512-bit generated-prime fixtures.
3. The full 256-bit control will recover a pinned synthetic scalar on y^2=x^3+x and verify [d]G=Q.
4. Nonzero-trace controls will check [p+1]P=[t]P and will not be described as PH-vulnerable from p+1 alone.
5. The report will include the negative cyclotomic-orbit result, its sample boundaries, the j=1728 parity obstruction, and the CM-model validation scope.

## Determinism and custody

All reproduction inputs are public synthetic fixtures. Recovery tests use fixed scalar witnesses held by the test evaluator, never by the PH solver. No wall-clock, process-ID, OS-entropy, worker-ID, or scheduling-dependent instance generation is used. Exploratory random seeds are disclosed in the report only as historical provenance; the committed reproduction replaces them with fixed public synthetic fixtures.

## Acceptance criteria

- `cargo test --release --example pplus1_solinas` passes.
- `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings` passes for the complete suite, or any access/build limitation is recorded exactly.
- Every reported p+1 product expands to the pinned integer and every listed factor is prime.
- Every reported recovered scalar satisfies [d]G=Q.
- The report distinguishes producer-run checks from independent verification using [pcc:unverified].

## Explicit non-goals

- No index-calculus speedup claim.
- No generic transfer from an arbitrary E(F_p) to the order-(p+1) torus.
- No production-key or third-party target.
- No PCC claim is minted by this protocol.
