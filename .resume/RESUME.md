# Resume: genus-five pair-to-pencil finite control

## Goal
Continue the fixed-genus g>=2 prime-field DLP goal: seek a generic algorithm with expected p^{o(1)} total work, including setup, collection, linear algebra and verification. This control checks one finite algebraic primitive only; the full goal remains open.

## Lead / hypothesis
The genus-five pair-to-pencil primitive in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md predicts that a rational pair on a canonical genus-five curve determines candidate rank-four quadrics and tetragonal fibers. The exact diagonal toy curve might yield a split four-point fiber. The control confirms the implementation on this one instance if such a fiber is found; zero outcomes on the fixed panel are retained and do not falsify the general algebra. Neither outcome proves generic density or target-aware DLP savings.

## Spec
Frozen protocol: experiments/prime-field-subexponential/genus5_pair_pencil_protocol.md. Frozen v1 protocol and script: experiments/prime-field-subexponential/genus5_pair_pencil_protocol.md and genus5_pair_pencil_control.py. Original source commit f996be7e6e was pushed before run 1. Amendment v1.1 at genus5_pair_pencil_amendment.md fixes only the invalid all-zero projective vector; the correction is to be committed and pushed before run 2. Fixed p=31, diagonal parameters 0,1,2,3,4, first 300 lexicographic unordered point pairs. Deterministic, no random seeds or A/B arm. One run with 120-second wall cap. Raw JSON path experiments/prime-field-subexponential/genus5_pair_pencil_control.json. Single CPU process. No private instances.

## State
Run 1 exited 1 before evaluating any pair (ValueError: zero projective vector); see genus5_pair_pencil_control_run1.status and zero-byte genus5_pair_pencil_control_run1.empty.json. No panel outcome has been inspected. Script syntax compile and protocol prose lint passed before freeze. Worktree source is committed and pushed. A draft research PR #3485 exists at https://github.com/isogeny-labs/cryptanalysis/pull/3485, stacked on PR #3447. Lean PR #58 is separate and does not formalize this geometry. The complete generic subexponential algorithm remains unproved.

## Next steps
1. Commit and push v1.1 source, amendment, and run 1 failure record. Run CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push, then CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate.
2. Run timeout 120s python3 experiments/prime-field-subexponential/genus5_pair_pencil_control.py > experiments/prime-field-subexponential/genus5_pair_pencil_control.json, preserving exit status.
3. If successful, exact replay once with same command and compare JSON bytes, then interpret narrowly, append result to note and PR, rerun focused lint and gate, commit and push. Record Python version and hash. If timeout/error, preserve that result and debug without covertly reselecting inputs.
4. Push postrun checkpoint and keep the research goal open.

## Runs in flight
None. No process has been launched for this control. The exact command and output path are in Next steps. Host is the current cloud environment, worktree /workspace/fixed-genus-unique-thinning-20261225.

## Stop and success conditions
The single fixed panel is 300 pairs at p=31 and a 120-second run; retain the v1 implementation failure and the one corrected run. A four-point fiber verifies a toy split output, while all other counts remain reported. This is not a generic output-density test or DLP speedup. The broader goal succeeds only with a proof of a generic fixed-genus p^{o(1)} end-to-end algorithm; do not mark it complete from this finite control.
