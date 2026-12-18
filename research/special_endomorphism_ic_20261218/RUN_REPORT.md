# Run report

- **Task:** Conductor `T-14029`; umbrella PR `#3048`.
- **Coordinator:** OpenCode `openrouter/moonshotai/kimi-k3.1-pro`.
- **Research worker:** Anthropic `claude-mythos-5-1`, `effort=max`, 128,000 maximum output tokens, through Delphi WIF.
- **Protocol request:** `special-endomorphism-ic-protocol-mythos51-20261218`, submitted 2026-12-18 and pending.

## Required evidence

The frozen protocol must distinguish full-point and x-only orbit sizes, prime-field and extension-field Frobenius actions, relation conservation and representation cost, and arithmetic-stage versus end-to-end gains. Every arm requires arbitrary-target verification, natural and planted controls, a common rank target, complete cold costs, and a replay certificate.

## Implementation

`suite/src/cryptanalysis/special_endomorphism_ic.rs` implements counted prime-field arithmetic, j=0/j=1728 maps and orbits, stabilizers, closed bases, special S3/S4 evaluation, coordinate-only targets, exact relation verification, scalar helpers, and limited quadratic-extension Frobenius arithmetic. It passes 17/17 standalone tests and 17/17 Cargo-selected tests (4,585 unrelated tests filtered). Warnings are pre-existing in unrelated suite files.

Missing: general `Fp^n`, extension-field Semaev systems, relation solver, complete IC/rho pipeline, and isogeny transport. These remain implementation gates, not negative results.

## Evidence limits

No experiment, benchmark, proof, or PCC claim has run. The protocol and seeds will be frozen before execution, and a durable GCS plus `/Volumes/data` checkpoint will precede measurements.
