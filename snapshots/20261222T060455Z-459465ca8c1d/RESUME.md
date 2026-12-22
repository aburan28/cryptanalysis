# Resume: cryptanalysis @ research/prime-m6-rr-function-sampling-20261222

## Goal
Find an explicit classical cold single-target O(r^(1/3+o(1))) ECDLP method on general ordinary prime-field curves. This cycle tests uniform random L(7O) function sampling.

## Lead / hypothesis
Sample a nonzero function in L(7O) conditioned on vanishing at -Q and recover six distinct base zeros. The frozen protocol and dated exceptional-target amendment are in research/prime_m6_rr_function_sampling_20261222/.

## Spec
Four ordinary prime-field toy curves, exact eligible full-group function yield, 4096 frozen SplitMix64 draws per rung, Fp operations, independent Sage divisor and nullity replay. No planted successes or attack-performance claim.

## State
Exact eligible-source yield is at most O(r^-5) at N=r^(1/6), p=Theta(r). Even one-Fp-op trials need Omega(r^(31/6)) favorable N-row draws. Report, negative ledger, source-linked PDF, raw data, run report, benchmark record and ACTIVE line are staged. Branch is based on upstream/main 459465ca8c.

## Next steps
Push checkpoint, restore this temporary RESUME.md edit, commit staged work, run research gate, push to upstream, open draft PR and finish PR hygiene. Keep original goal active.

## Runs in flight
None.

## Stop and success conditions
Stop uniform conditioned-function sampling after the exact yield gate fails. A structured nonuniform witness sampler remains untested. No toy extrapolation or target-log claim.
