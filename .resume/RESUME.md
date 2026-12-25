# Resume: genus-five pair-to-pencil finite control

## Goal
Continue the fixed-genus g>=2 prime-field DLP goal: seek a generic algorithm with expected p^{o(1)} total work, including setup, collection, linear algebra and verification. This control checks one finite algebraic primitive only; the full goal remains open.

## Lead / hypothesis
The genus-five pair-to-pencil primitive in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md predicts that a rational pair on a canonical genus-five curve determines candidate rank-four quadrics and tetragonal fibers. A split four-point fiber on the fixed toy curve would validate the supplied-pair geometry but not generic density or DLP savings.

## Spec
Frozen original protocol: experiments/prime-field-subexponential/genus5_pair_pencil_protocol.md. Source: experiments/prime-field-subexponential/genus5_pair_pencil_control.py. v1 pushed at f996be7e6e; v1.1 zero-vector correction and run 1 failure pushed at eab5013365. Amendment v1.2: experiments/prime-field-subexponential/genus5_pair_pencil_amendment_v1_2.md, correcting kernel right-hand-side coefficients after the invalid zero-pair run 2. Fixed p=31, diagonal parameters 0,1,2,3,4, first 300 lexicographic unordered point pairs. Deterministic, no seeds or A/B arm. One 120-second corrected run, one single CPU process, no private instances. Output path experiments/prime-field-subexponential/genus5_pair_pencil_control.json.

## State
Run 1 exited 1 before any pair (zero projective vector), recorded in genus5_pair_pencil_control_run1.status and zero-byte genus5_pair_pencil_control_run1.empty.json. Run 2 exited 0 but its zero-point output was invalid because the kernel equations were wrong; recorded in genus5_pair_pencil_control_run2.status and genus5_pair_pencil_control_run2.invalid.json. The v1.2 correction was pushed at 78b6512960 and gated by a Git checkpoint before run 3. Run 3 exited 0: 48 curve points, 300 pairs, 1372 eligible singular quadrics, 1036 planes with four distinct rational points and 336 others. Raw JSON is genus5_pair_pencil_control.json; run metadata and replay are in genus5_pair_pencil_control_run3.status. Exact replay matched bytes, and an independent first-fiber calculation passed. This is a special diagonal-curve toy control, not a generic rate. The note now records a random sparse-base pencil-label collision screen and ten follow-on designs. Source, raw data, failure artifacts, and note were pushed at e2b35f1c44. Draft PR #3485 body was updated with the narrow result. Draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485 is stacked on PR #3447. A follow-on prose proof now screens the class-only five-root trace by Albanese factorization, a low-degree one-shot target-to-discriminant locator by curve-map rigidity, a rational unordered anchor selector for r<min(gonality,g) on simple Jacobians, first-generation rational residual overlap by a bounded-degree graph argument when the discriminant is smooth, and deterministic separation of residual supports from distinct quadrics for one input pair. Together these give a one-round private-column pivot obstruction for regular split rows on a random subpolynomial base. These are not Lean-formalized. No generic subexponential proof exists.

## Next steps
1. Push the algebraic trace and rational-locator rigidity note to draft PR #3485, and update the PR body with its assumptions and limits.
2. Test the surviving finite-correspondence branch-selection route: an individual discriminant root or rational-only root filter may carry information lost by the all-root trace. Same-pair duplicate residuals are now screened on the smooth complete intersection; quantify nonrational places, degenerate fibers, or feedback walks with complete row-rank accounting. Count algebraic degree, branch selection and positive/empty target coverage.
3. Continue the full goal. A new randomized panel requires a frozen seed manifest, source/protocol push, and pre-run checkpoint gate. Do not claim generic subexponential DLP from the toy control or these restricted screens.

## Runs in flight
None. The fixed control and its replay have finished. Worktree: /workspace/fixed-genus-unique-thinning-20261225.

## Stop and success conditions
Use the original p=31 fixed panel and 120-second cap. Retain all failures. Four distinct rational points in a candidate plane verify a toy split fiber. This neither establishes generic output density nor improves end-to-end DLP complexity. The broader goal succeeds only with a proof of a generic fixed-genus p^{o(1)} end-to-end algorithm; do not mark it complete from this finite control.
