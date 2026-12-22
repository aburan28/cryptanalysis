# Resume: cryptanalysis @ research/prime-m6-displacement-20261222

## Goal
Test quadratic displacement of the elliptic x-addition kernel as a six-summand relation locator. Goal remains explicit classical cold single-target cube-root ECDLP on ordinary prime-field curves.

## Lead / hypothesis
The off-diagonal kernel has a four-term numerator after multiplication by (xi-xj)^2. Test whether compressing this pair kernel helps an explicit six-summand lookup. The frozen protocol is research/prime_m6_displacement_20261222/PROTOCOL.md.

## Spec
Four ordinary prime-field toy curves in PANEL.json; exact full-point natural source support, Fp operation counters, independent Sage replay, and optimistic explicit triple-table gate. No target solve or attack-performance claim.

## State
Rust and Sage identity checks passed 2,660 entries. The explicit table has Theta(r^(1/2)) setup and space and Theta(r^(2/3)/p_rel) N-row scans at N=r^(1/6). Results, report, negative ledger, graph, PDF, run report, benchmark record, and ACTIVE line are staged. Branch is based on upstream/main 459465ca8c.

## Next steps
Push checkpoint, restore this temporary RESUME.md edit, run prose and research gates, commit only staged work, push branch to upstream, open draft PR, complete PR hygiene.

## Runs in flight
None.

## Stop and success conditions
Stop this specific explicit-table route if the preregistered lower bound fails the cold cost gate, as it did. Continue the standing goal with a genuinely implicit locator in a later cycle. No extrapolation from toy data.
