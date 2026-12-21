# Resume: cryptanalysis @ research/prime-m6-hypercube-20261221

## Goal
Test whether a Boolean subset-sum factor base supplies the explicit cold six-summand routine missing from workspace PR #354, with a justified exponent below one-half on ordinary prime-field ECDLP.

## Lead / hypothesis
Choose d unknown-log atomic points P_i and let F be their 2^d binary subset sums. Six F summands correspond exactly to coefficient vectors in {0,...,6}^d. Two-list meet-in-the-middle searches this box. The frozen gate rejects this explicit algorithm if setup plus failed probes divided by natural relation yield retains an Omega(sqrt(r)) term. Related dense-transform obstruction is already in workspace PR #354; this route tests non-indexed structure.

## Spec
`research/prime_m6_hypercube_20261221/PROTOCOL.md` and `SEEDS.json`, frozen at commit a4cceb7da5 on draft PR #3235. Four public ordinary prime-order toy curves, 128 uniform source tests per rung, exact support enumeration. FactorDB p/r status P checked twice 2026-12-21 UTC. No end-to-end performance claim is made after this failed component gate.

## State
Conductor T-14059 was cancelled when its lease was released; T-14061 is claimed with the expanded scopes. The configured Conductor project is `conductor`, not cryptanalysis, so linking PR #3235 failed; no transcript was placed in metadata. Separate worktree `/Users/adamburan/.codex/worktrees/prime-m6-hypercube/cryptanalysis`, branch `research/prime-m6-hypercube-20261221`, draft PR #3235. Frozen run `20261221T2234Z-prime-m6-hypercube` and deterministic RSS repeat `20261221T2237Z-prime-m6-hypercube-rss` are closed; raw data in `research/prime_m6_hypercube_20261221/`, report and exact negative ledger there. Rust checks 3/3 pass including independent cyclic-support replay; report PDF two pages inspected. Exact support counts: 1479, 12797, 44055, 558261; peak process RSS 55,377,920 bytes. The explicit two-list mechanism has an Omega(sqrt(r)) cold lower bound. Full benchrec gate fails on historical records absent from sparse checkout, and even the main checkout has historical failures.

## Next steps
In the worktree: review `git diff --check`, `python3 tools/pcc/pcc.py lint-prose` and `python3 tools/prepush_research_gate.py --base upstream/main`; commit the report, ledger, raw files, visuals, receipts, progress and active line. Push PR #3235, update its body with measured result, mark ready and enable auto-merge. Follow PR activity at the repository cadence. The next research cycle should freeze a genuinely different mechanism whose probe covers superlinear combinations without explicit sqrt(S) full-point labels.

## Runs in flight
none

## Stop and success conditions
The screen stops before full solver plumbing if the derived optimistic cost has an Omega(sqrt(r)) term. A positive component requires a justified exponent below 1/2 with full field-op accounting, then a separately frozen cold held-out ECDLP and matched rho trial before any performance claim. No toy-only exponent fit or security claim. Preserve all misses and failures. Peak memory is mandatory.

## Open questions
No F duplicates occurred. The checked Sage launcher is absent on this host; the Rust cyclic-label verifier supplied independent representation replay. S3 upload from this host lacks AWS credentials; small raw files are committed for CI upload. Full historical benchrec gate is red on missing historical objects, unrelated to this branch; new records are closed and self-contained. Cold held-out log/rho testing remains a future obligation only for a mechanism that clears the component exponent gate.
