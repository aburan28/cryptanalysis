# Amendment A1: planted-control repair and null-selection comparison

Date: 2026-12-23, after r1 and before r2. R1 and its raw output are preserved. The candidate construction, cells, seeds, matrix/work gates, and escalation rule are unchanged.

## R1 diagnostic that requires repair

R1 (`9524ac6db0`, raw SHA-256 `d469aa858e8d3b767d6621c65310fcd2984996f1fadbcaf3544fe6cd0b27c799`) completed all 21 direct/screen cells and all 7 full/tropical/null F4 cells with exact maps and clean independent replay. It formed zero realized F4 matrices and skipped zero direct evaluations. Its control object is `{"error":"no planted relation","pass":false}` because the fixture incorrectly required a natural relation in `dev-p103-a0-B3` before planting one. This is an invalid positive control, not evidence against the candidate. [pcc:unverified]

## Repair for r2

Use the already unit-tested public control instance `(p,a,b)=(103,0,5)`, `base=[2,3,19]`, `target=(102,2)`. Its direct evaluator has four relations. Plant the first canonical relation by adding its four signed points outside every arm and setting the target to their sum, exactly as in the r5 unit control. Require direct, full, tropical, and null outputs to contain that key and pass independent replay. Off-curve, same-field wrong-curve, wrong-field, target-mutation, and null controls remain unchanged.

Add an explicit comparison of selected node vectors between tropical and null arms. The r1 vectors are identical on every left pair; the earlier ad hoc JSON comparison differed only in the `nonconvex` Boolean, which is intentionally computed for the tropical arm alone. Therefore r1 does not establish a p-adic valuation effect on shift selection. R2 must report node-vector mismatches separately from nonconvexity flags.

## Memory audit

No formula change is required. The full-box lifted support has at least as many terms as the transient nonzero coefficient map, and both are priced at 24 bytes per term, so the existing lifted-support bound dominates that map. In the cell screen, the expanded-S5 construction payload dominates the fixed-size S3/S4/resultant/GCD temporaries. R2 retains the r1 memory formula and makes these dominance arguments explicit in the report. No RSS claim is introduced.

R2 is both the corrected-control run and the semantic replay. Compare every mathematical output and all non-timing counters with r1; only the previously invalid control object may change. Any other difference requires a new amendment and investigation.
