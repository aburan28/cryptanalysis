# Resume for centered-height prime-field screen

## Goal
Test whether simultaneously small centered x and y representatives provide an explicit classical six-summand relation mechanism with cold cost below the square-root boundary on ordinary prime-field curves. This is the active user goal's first micro-benchmark cycle, not an end-to-end algorithm.

## Lead / hypothesis
A factor base selected by |x|,|y| <= floor(p^(2/3)) may have unusually high six-summand residual hit probability. The falsifier is a measured cost per hit times B needed rows that remains above sqrt(p), even before sparse linear algebra and descent. Distinct from the prior lift-bounded oracle, this selector stays entirely in F_p and does not test rational relations over Q. The prior-art fallback was the committed cryptanalysis lift-bounded claim PCC-20261213-c02207 and crypto research lead map; the shared research-kb tool was unavailable in this runtime.

## Spec
Frozen experiment protocol and Rust source at experiments/prime-height-filter-20261221/PROTOCOL.md and screen.rs, commit c44f46daa3. FactorDB confirmed all six p values as P on 2026-12-21 UTC. Deterministic SplitMix64 seeds and target selection are in the protocol and source. Trial count 20000 per p.

## State
Draft PR https://github.com/isogeny-labs/cryptanalysis/pull/3203, branch codex/prime-height-filter-20261221, Conductor T-633. Tracking and protocol commits pushed. No harness run has started. No ECDLP or performance claim has been made.

## Next steps
Run scripts/checkpoint.sh gate, then rustc -O experiments/prime-height-filter-20261221/screen.rs -o experiments/prime-height-filter-20261221/screen; run it with stdout captured. Query FactorDB for every measured group order before analyzing primality or factors. Check ordinary status, field operation accounting, scope of negative conclusion, and stronger baseline. Add a persistent negative-results entry, run lint and research gate, push to draft PR. Matched cold log recovery and same-target rho must precede any end-to-end experimental claim.

## Runs in flight
None. The planned local process is the Rust screen command above; capture its output to experiments/prime-height-filter-20261221/raw.txt and record exit status. Stop on an anomalous curve, arithmetic assertion, zero base, or checkpoint gate failure.

## Stop and success conditions
Stop this cycle when all preregistered rows, including failures, are recorded and the screened mechanism has a precisely scoped verdict. The full user goal remains open until an explicit verified single-target O(r^(1/3+o(1))) cold algorithm and matched rho evidence exist.
