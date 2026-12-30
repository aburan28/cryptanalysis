# Telescoped Frobenius decomposition audit

Status: draft research; all results `[pcc:unverified]`.

## Question

Can additive-character trace families, group convolution, or low-rank configuration tensors yield a prime-field point-decomposition oracle cheaper than the established enumeration and meet-in-the-middle bounds?

## Scope

This directory will retain a Rust-native replay, exact finite-field controls, a source-linked report, an explanatory diagram, and a combined PDF. The work is limited to toy curves and structural/complexity diagnostics. It does not implement or claim a Semaev/Nagao replacement algorithm, a Pollard-rho improvement, a production-curve attack, PCC standing, or literature-wide novelty.

The report separates the positive fixed-rank local exponential-sum family from the negative dual-support, low-rank approximation, and Kummer-saturation results. The remaining obstruction is an explicit non-low-rank analytic telescoper with bounded total cost.

## Administrative limitations

Upstream PR creation to `isogeny-labs/cryptanalysis` was attempted on 2026-12-30 and rejected by the organization OAuth-app restriction. The authenticated fork is the publication fallback. The large `docs/ACTIVE.md` administrative update remains open because the available whole-file API route could import unrelated ledger changes; this is an access/tool limitation, not research evidence.
