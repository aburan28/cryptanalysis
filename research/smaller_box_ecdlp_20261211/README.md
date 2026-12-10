# Smaller-box prime-field ECDLP: tracking draft

Status: draft research and implementation in progress. Mathematical and executable results in this directory are `[pcc:unverified]` unless independently established otherwise.

## Objective

Implement and document the arbitrary-`X` smaller-box balance for Kaarelson-style prime-field index calculus, with exact exponent arithmetic and deterministic toy dilation-energy controls. Compare candidate arity `m` against the previously published arity `m + 1` formulation without claiming a new asymptotic exponent set.

## Planned artifacts

- `suite/src/cryptanalysis/ecdlp_variants/smaller_box.rs`: checked integer roots, interval side conditions, exact rational cost exponents, explicit averaged-energy bounds, and exhaustive toy controls.
- Unit tests for degenerate inputs, overflow, balance, the five-summand cube-root case, and toy energy/coverage calculations.
- `REPORT.md` and `IDEA_LOG.md`: formulas, accepted and rejected leads, source audit, reproducibility, novelty limits, and remaining mathematical and Lean obligations.
- A source-linked explanatory visual and PDF, or an explicit record that no existing graph changes.

## Scope and claim limits

Only toy or synthetic parameters are used. This is not an operational attack on deployed keys or curves. Toy enumeration does not prove the asymptotic coverage theorem, decomposition cost, rank, or an end-to-end ECDLP result. No PCC claim is minted by this draft.

The candidate balance is `X = p^(1/(m+1))`, with conditional expected time `p^(2/(m+1)+o(1))` and space `p^(1/(m+1)+o(1))`, assuming the stated decomposition and averaged-energy prerequisites. For `m = 5`, this is the already achievable cube-root exponent, not a new exponent record.

## Tracking limitation

The branch was created from `aburan28/cryptanalysis:main` at `007ee6bd2ae1a6af8c7c103109981b7d60014303`. The required `docs/ACTIVE.md` line remains open: the available whole-file connector cannot safely patch that concurrently maintained 449-line register without risking truncation, and local authenticated Git transport is unavailable. The complete register was retrieved read-only through the public repository API for a future non-destructive update. This limitation is not a completed tracking step.
