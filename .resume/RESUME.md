# Resume: genus-five pair-to-pencil finite control

## Goal
Continue the fixed-genus g>=2 prime-field DLP goal: seek a generic algorithm with expected p^{o(1)} total work, including setup, collection, linear algebra and verification. This control checks one finite algebraic primitive only; the full goal remains open.

## Lead / hypothesis
The genus-five pair-to-pencil primitive in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md predicts that a rational pair on a canonical genus-five curve determines candidate rank-four quadrics and tetragonal fibers. A split four-point fiber on the fixed toy curve would validate the supplied-pair geometry but not generic density or DLP savings.

## Spec
Frozen original protocol: experiments/prime-field-subexponential/genus5_pair_pencil_protocol.md. Source: experiments/prime-field-subexponential/genus5_pair_pencil_control.py. v1 pushed at f996be7e6e; v1.1 zero-vector correction and run 1 failure pushed at eab5013365. Amendment v1.2: experiments/prime-field-subexponential/genus5_pair_pencil_amendment_v1_2.md, correcting kernel right-hand-side coefficients after the invalid zero-pair run 2. Fixed p=31, diagonal parameters 0,1,2,3,4, first 300 lexicographic unordered point pairs. Deterministic, no seeds or A/B arm. One 120-second corrected run, one single CPU process, no private instances. Output path experiments/prime-field-subexponential/genus5_pair_pencil_control.json.

## State
Run 1 exited 1 before any pair (zero projective vector), recorded in genus5_pair_pencil_control_run1.status and zero-byte genus5_pair_pencil_control_run1.empty.json. Run 2 exited 0 but its zero-point output was invalid because the kernel equations were wrong; recorded in genus5_pair_pencil_control_run2.status and genus5_pair_pencil_control_run2.invalid.json. No pair outcome has yet been observed. The v1.2 correction is prepared but must be pushed before the next run. Draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485 is stacked on PR #3447. No generic subexponential proof exists.

## Next steps
1. Commit and push v1.2 source, amendment, run 2 records, and this handoff. Run CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push and CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate.
2. Run timeout 120s python3 experiments/prime-field-subexponential/genus5_pair_pencil_control.py > experiments/prime-field-subexponential/genus5_pair_pencil_control.json. Preserve exit status.
3. If valid, replay once to compare JSON bytes, append a narrow interpretation to the research note, run focused prose and research gates, commit, push, and update PR. If another defect occurs, preserve all artifacts and disclose it.
4. Push a postrun checkpoint. Continue the broader goal.

## Runs in flight
None. The next exact command and output path are in Next steps. Worktree: /workspace/fixed-genus-unique-thinning-20261225.

## Stop and success conditions
Use the original p=31 fixed panel and 120-second cap. Retain all failures. Four distinct rational points in a candidate plane verify a toy split fiber. This neither establishes generic output density nor improves end-to-end DLP complexity. The broader goal succeeds only with a proof of a generic fixed-genus p^{o(1)} end-to-end algorithm; do not mark it complete from this finite control.
