# Resume: corrected degree-elevated RR sampler

## Goal
Find an explicit classical cold single-target six-summand ECDLP decomposition routine below square-root work on general ordinary prime-field curves.

## Lead / hypothesis
Uniform L(dO), d>=8, with k<=5 base pins. A post-run audit found that degree-nine functions can also hold one pin outside the six-point witness; the original d9 probability bound was invalid. Correct the incidence classification and preserve the original raw/record as superseded.

## Spec
Original frozen research/prime_m6_rr_degree_20261222/PROTOCOL.md commit 54244ebd8d, with dated amendment appended to the same file. Four reused ordinary prime-order toy curves, d=8,9, k=1..5, 1024 draws/cell. FactorDB P statuses checked 2026-12-22 UTC.

## State
Conductor correction task T-14094 claimed; PR #3269 ready and auto-merge. Original raw and benchmark record are retained. Corrected harness and Sage scripts are uncommitted. No corrected run yet.

## Next steps
After checkpoint push/gate, run corrected harness to results_v2.jsonl and independent Sage to sage_audit_v2.jsonl; compare 40 rows. Create separate benchmark record for correction, update report/ledger/run prose and graph/PDF, then prepush checks and push PR defect fix.

## Runs in flight
None.

## Stop and success conditions
Correct d9 natural-source incidence and source pins without hiding the first run. Retain exact d8 result and the general d>=8 asymptotic bound. No solver or attack-performance claim. The wider ECDLP goal stays open.
