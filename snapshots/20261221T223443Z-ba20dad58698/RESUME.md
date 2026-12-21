# Resume: cryptanalysis @ research/prime-m6-hypercube-20261221

## Goal
Test whether a Boolean subset-sum factor base supplies the explicit cold six-summand routine missing from workspace PR #354, with a justified exponent below one-half on ordinary prime-field ECDLP.

## Lead / hypothesis
Choose d unknown-log atomic points P_i and let F be their 2^d binary subset sums. Six F summands correspond exactly to coefficient vectors in {0,...,6}^d. Two-list meet-in-the-middle searches this box. The frozen gate rejects this explicit algorithm if setup plus failed probes divided by natural relation yield retains an Omega(sqrt(r)) term. Related dense-transform obstruction is already in workspace PR #354; this route tests non-indexed structure.

## Spec
`research/prime_m6_hypercube_20261221/PROTOCOL.md` and `SEEDS.json`, frozen at commit a4cceb7da5 on draft PR #3235. Four public ordinary prime-order toy curves, 128 uniform source tests per rung, exact support enumeration. FactorDB p/r status P fetched 2026-12-21 UTC. No end-to-end performance claim, so no same-target rho trial is authorized by this component gate.

## State
Conductor check clear, task T-14059 claimed; caveat: its configured project is `conductor` rather than this repository, so link-pr failed. Separate worktree `/Users/adamburan/.codex/worktrees/prime-m6-hypercube/cryptanalysis`, branch `research/prime-m6-hypercube-20261221`, draft PR #3235. Rust source added in `suite/src/cryptanalysis/prime_m6_hypercube.rs`, thin example in `suite/examples/prime_m6_hypercube.rs`; direct rustc compilation succeeded and 2/2 unit controls passed. No measured outcomes yet. Sparse checkout and 4+ GiB disk free; full suite cargo build may need more disk.

## Next steps
In the worktree: commit and push Rust source/checkpoint. Initialize a benchmark receipt with `python3 tools/benchrec.py init --slug prime-m6-hypercube --problem prime-m6-six-summand`. Run `.resume/prime_m6_hypercube` under `python3 tools/benchrec.py run <record> -- ...` with stdout/stderr in `research/prime_m6_hypercube_20261221/`. Independently check support/witnesses using the checked `./sage` launcher or a mathematical Rust verifier; apply the frozen exponent gate; write `REPORT.md`, `NEGATIVE_RESULTS.md`, diagram and PDF; close/upload bench record, run gates, push PR and mark ready.

## Runs in flight
none

## Stop and success conditions
The screen stops before full solver plumbing if the derived optimistic cost has an Omega(sqrt(r)) term. A positive component requires a justified exponent below 1/2 with full field-op accounting, then a separately frozen cold held-out ECDLP and matched rho trial before any performance claim. No toy-only exponent fit or security claim. Preserve all misses and failures. Peak memory is mandatory.

## Open questions
Whether the frozen hash stream yields any duplicate F points; abort and amend the protocol before outcomes if it does. Independent curve-order/Sage replay and benchmark record upload remain.
