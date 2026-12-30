# Telescoped Frobenius decomposition audit

Status: draft research; all results `[pcc:unverified]`.

## Question

Can additive-character trace families, group convolution, or low-rank configuration tensors yield a prime-field point-decomposition oracle cheaper than established enumeration and meet-in-the-middle bounds?

## Outcome

The generic two-summand local L-family has degree 6 (degree 3 on either coefficient axis) and nontrivial x(R)-dependence. The tested algorithmic compressions do not follow: dual support is full, two-summand rank has a linear Frobenius-mass lower bound, four-summand balanced low rank is intermediate-sum factorization, and the target family saturates the Kummer dimension even for small boxes. No Semaev/Nagao replacement algorithm, Pollard-rho improvement, production-curve attack, PCC standing, or literature-wide novelty claim is made.

## Artifacts

- `REPORT.md`: construction, corrected measurements, proof and complexity boundaries.
- `LEAD_MAP.svg`: explanatory route and obstruction map.
- `REPORT.pdf`: report and map, produced by `render_report.py`.
- `frobenius-results.txt`, `tensor-results.txt`: raw replay outputs.
- `VALIDATION.md`: commands, environment, controls, corrections, and limitations.
- `SHA256SUMS`: hashes of published source and evidence files.
- `../../problems/telescoped-frobenius-telescoper.md`: remaining analytic-telescoper obstruction.

Rust-native replay sources are `suite/examples/telescoped_frobenius_replay.rs` and `suite/examples/telescoped_tensor_replay.rs`. `render_report.py` is non-arithmetic document glue only.

## Administrative limitations

Upstream PR creation to `isogeny-labs/cryptanalysis` was attempted on 2026-12-30 and rejected by the organization OAuth-app restriction. The authenticated fork is the publication fallback. The large `docs/ACTIVE.md` administrative update remains open because the available whole-file API route could import unrelated ledger changes; this is an access/tool limitation, not research evidence.
