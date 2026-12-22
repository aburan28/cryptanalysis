# Resume: six-point elliptic-code list-decoding gate

## Goal
Pursue the strict classical single-target prime-field ECDLP cube-root goal. Current component tests standard-radius elliptic-code list decoding as an explicit six-summand relation generator. Draft PR https://github.com/isogeny-labs/cryptanalysis/pull/3240, Conductor task T-14064, worktree /Users/adamburan/.codex/worktrees/prime-m6-ag-list-decode/cryptanalysis.

## Lead / hypothesis
A six-point relation gives a seven-zero codeword of the L(7O) evaluation code. Test whether standard Guruswami-Sudan decoding from zero or an independent uniform received word can find it. The primary falsifier is the exact radius/capture-probability bound, including all p-1 scalar multiples and exact natural relation support.

## Spec
Frozen research/prime_m6_ag_list_decode_20261222/PROTOCOL.md at commit 78854f3e6a; PANEL.json and SEEDS.json pin the public reused four-curve panel and exact probability laws. No PRNG is used; prior support will be recomputed by group law. Rust harness suite/examples/prime_m6_ag_list_decode_gate.rs has three passing unit tests and compiled to /tmp/prime_m6_ag_list_decode_gate. FactorDB status P checked for all p and r on 2026-12-22 UTC before protocol.

## State
Branch and draft PR pushed. Protocol frozen before implementation. Benchmark record benchmarks/records/20261222T0022Z-prime-m6-ag-list-decode-gate.json is open. No outcome run yet. No PCC claim or attack performance claim. The unrelated main checkout remains busy.

## Next steps
Run `scripts/checkpoint.sh gate`, then `python3 tools/benchrec.py run benchmarks/records/20261222T0022Z-prime-m6-ag-list-decode-gate.json -- /bin/sh -c '/tmp/prime_m6_ag_list_decode_gate > research/prime_m6_ag_list_decode_20261222/raw.csv'`. Inspect exact support, code rank, planted zero count, wrong-sign rejection, radius and beta. If the frozen gate rejects the route, write the negative ledger, source-linked report, quantitative graph and inspected PDF. Close record, run local checks, commit/push and update PR.

## Runs in flight
None.

## Stop and success conditions
Component success is an exact four-rung support replay, code-rank and planted-control checks, complete field-op ledger for tested setup/probe, and a rigorously scoped radius/capture bound. A full ECDLP result requires a terminating decoder/backend, cold coordinate-only arbitrary-target logs, matched rho and complete costs. Stop this component if the optimistic minimum cost exceeds rho; do not claim all decoders fail.

## Open questions
Structured target-dependent received words, beyond-radius decoders, exceptional geometric charts, full GS root work, full solver memory and end-to-end rank/log recovery remain untested. This screen cannot certify an attack gain.
