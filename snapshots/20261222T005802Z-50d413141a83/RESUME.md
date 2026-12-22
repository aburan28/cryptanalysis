# Resume: multiplication-pullback received-word gate

## Goal
Advance the persistent classical prime-field single-target ECDLP goal by testing one explicit six-summand relation-selection mechanism. This component gate tests x([m]P-R) in the elliptic code C(F union {-R},7O). It is not a DLP solver.

## Lead / hypothesis
Source: PR #3241 found that the degree-two x(P-R) word has a nine-match divisor ceiling. Pullback by multiplication-by-m raises pole degree to 2m^2. The adaptive arm chooses the smallest m>=2 that clears the standard-radius threshold; an arm at m+1 probes extra degree. Fixed m fails asymptotically, but the adaptive m~r^(1/24) is unresolved. The new question is whether exact natural relation capture occurs and what a word costs.

## Spec
Frozen protocol: research/prime_m6_lattes_word_20261222/PROTOCOL.md, commit 50d413141a; PANEL.json and SEEDS.json beside it. Draft PR #3242, Conductor T-14066. Four reused ordinary prime-order public toy curves, N=9,14,15,19. FactorDB statuses P checked 2026-12-22 UTC. Full six-subset census 84,3003,5005,27132 per arm, exact scalar-optimized codeword matches, coordinate-only upper-third query for word cost.

## State
The protocol and panel were pushed before outcomes. Standalone Rust source: suite/examples/prime_m6_lattes_word_gate.rs. Four rustc -D warnings unit controls passed. Optimized binary: /tmp/prime_m6_lattes_word_gate. The benchrec run completed under benchmarks/records/20261222T0053Z-prime-m6-lattes-word-gate.json. Raw data is research/prime_m6_lattes_word_20261222/raw.csv: eight rows, all 2*35,224 six-subset witnesses processed; m=2/3 arms on four curves have zero captured generic sources and maximum 1,2,2,2 matches versus thresholds 9,11,11,12. Coordinate-only word Fp costs are 255/257, 610/612, 699/701, 947/949. The record is closed with raw.csv and audit.json; all eight arms independently replayed. REPORT.md, NEGATIVE_RESULTS.md, quantitative SVG/PNG and visually inspected REPORT.pdf are present. No target logarithm is used.

## Next steps
Run scripts/checkpoint.sh gate, initialize a benchrec record, run the binary under benchrec, check exact census completion and captured-source counts, independently replay at least support and selected witness matches. Write a scoped report and quantitative SVG/PNG/PDF, negative ledger for fixed-m route, and clear adaptive-arm status. Run tests, prose lint, research gate, record checks, commit/push to PR #3242, mark ready and enable auto-merge, then update the existing PR heartbeat.

## Runs in flight
None. The benchrec census completed on this Mac in under one second; no detached or remote process. Exact record and raw paths are in State.

## Stop and success conditions
Complete this exact component census and report its rigorous scope, including exceptions, full Fp word work, diagnostic work, and memory. An interrupted arm is censored. Do not claim ECDLP performance without cold held-out coordinate-only logs against matched Fp-counted rho and strongest direct/IC controls. The persistent goal remains active unless a fully verified cube-root solver exists.

## Open questions
Does the adaptive growing-degree word have nonzero natural relation capture at useful scaling? Can a target-conditioned word gain many matches without already solving decomposition? What is the actual cold decoder, root, LA and descent cost if it passes a gate?
