# Cross-scheme cryptanalysis state of the art and leads

**Coordination status:** active; no cryptanalytic result is claimed. All literature readings and unexecuted lead predictions are `[pcc:unverified]`.

This batch assesses the state of the art as of 2026-12-17 and develops falsifiable research leads for MD5, SHA-1, SHA-2, SHA-3/Keccak, RLWE/MLWE/LWE, ML-KEM, ML-DSA, HQC and code-based schemes, XMSS/WOTS+/LMS/SLH-DSA, and cross-scheme SMT/SAT/CP/MaxSAT methods.

## Method

- Eight independent requests use `claude-mythos-5-1` with `effort=max` and 64,000 output tokens through the Anthropic Batch API via Delphi workload-identity federation.
- Frozen prompts are in [`prompts/`](prompts/). Request IDs are `cross-scheme-20261217-{legacy,sha2,sha3,rlwe-mlkem,mldsa,hqc,xmss,smt-sat}`.
- Independent retrieval agents check current primary literature, official solver documentation, and repository evidence. Source packs are under `source_packs/` as they become available.
- The shared `research-kb` catalog is unavailable because its configured executable and catalog checkout are not mounted. `scripts/research-kb status` returns “no executable found.” Direct repository and primary-source review is the fallback; no absence claim rests on the failed KB query.
- Every final lane is reviewed for exact attack goal, parameter set, full versus reduced rounds, theoretical versus practical status, oracle/leakage assumptions, cost model, primary citation, and post-cutoff uncertainty.

## PR layout

Tracking PR: **isogeny-labs/cryptanalysis#2992**. Every completed lane has a separate focused PR containing the complete Mythos report, source-verification addendum, prioritized lead cards, frozen prompts, source packs, and run provenance. No attack experiment was executed by this coordination batch.

| Lane | Reviewed research PR |
|---|---|
| RLWE/MLWE/LWE and ML-KEM | [#2998](https://github.com/isogeny-labs/cryptanalysis/pull/2998) |
| ML-DSA | [#2999](https://github.com/isogeny-labs/cryptanalysis/pull/2999) |
| MD5 and SHA-1 | [#3000](https://github.com/isogeny-labs/cryptanalysis/pull/3000) |
| SHA-2 | [#3001](https://github.com/isogeny-labs/cryptanalysis/pull/3001) |
| SHA-3 and Keccak | [#3002](https://github.com/isogeny-labs/cryptanalysis/pull/3002) |
| XMSS/WOTS+/LMS/SLH-DSA | [#3003](https://github.com/isogeny-labs/cryptanalysis/pull/3003) |
| HQC and code-based schemes | [#3004](https://github.com/isogeny-labs/cryptanalysis/pull/3004) |
| Cross-scheme SMT/SAT/CP/MaxSAT | [#3005](https://github.com/isogeny-labs/cryptanalysis/pull/3005) |

## Required lead-card fields

Each proposed lead must name its mechanism and prior-art boundary, falsifiable hypothesis, fully charged cost model, smallest discriminating Rust-first experiment, matched baseline and controls, support and kill thresholds, resource limit, replay/correctness certificate, and proof/formalization obligations. Solver leads must additionally specify encoding growth and the reason a solver could beat the matched exhaustive or algebraic baseline.
