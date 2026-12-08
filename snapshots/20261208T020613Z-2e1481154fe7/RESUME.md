# Resume: local μ4 known-answer run

## Goal
Run one bounded, public known-answer index-calculus case with the mu4-enumerate solver and replay it once, as authorized by the user for local execution.

## Lead / hypothesis
The opt-in μ4 path from cryptanalysis PR #2393 should collect relations and recover scalar 3 on the K_0 binary toy curve. The baseline for correctness is the CLI's final check using existing curve arithmetic; previous unit tests compare the decomposition oracle with affine arithmetic. This is not a performance experiment.

## Spec
experiments/mu4_known_answer_20261207/PROTOCOL.json, SHA-256 41ca770631af96681df02c0ad8adb3595d02f75828984cab613edcc1c51439c5; seed-manifest.json SHA-256 afbd6fe6710ee1b86312065c91a7c2f488176ca7bfe4715f713a87dae016fecb. Source commit 35c8194fd56d42261051881f22c1aff5176220b7; public toy curve icv1-f2m9-t5-81e744be, scalar 3, seed 42, one worker, max 5000 trials, 60 seconds per invocation, no performance claim.

## State
The protocol and seed manifest are frozen and pushed on branch codex/mu4-local-smoke-20261207. The exact executable was built with cargo and copied to /tmp/mu4-known-answer-ca-ic, SHA-256 91eec5390c342a9dac477b3754dae00549764b3f2203ddf7332d3acf1a5e5813. Both bounded invocations exited 0 and reported status complete, expected and recovered 3, verified true, 3 independent relations in 3 trials, and a 55-point factor base. Their semantic outputs, factor-base parameters, counts and dispositions matched. Raw output, stderr and exit code for both runs and RESULT.json are under experiments/mu4_known_answer_20261207/ and committed at 2e1481154fe7bcb4abf820d76754c021afcd8de4; evidence PR https://github.com/isogeny-labs/cryptanalysis/pull/2418. These are local, not independently verified observations. Two related implementation PRs #2393 and crypto #7209 have merged. docs/ACTIVE.md is reserved by another Conductor task.

## Next steps
From /home/adamburan/work/cryptanalysis-mu4-smoke run scripts/checkpoint.sh gate with CHECKPOINT_TRANSPORT=git, verify the pinned binary and manifest hashes, inspect evidence PR #2418 and report the functional result without a performance claim; no additional runs are planned. Update this checkpoint after the run and create a small evidence PR.

## Runs in flight
None. After launch, the bounded command is /tmp/mu4-known-answer-ca-ic run --json --degree 9 --curve-a 0 --subfield 1 --curve-b 1 --known-log 3 --seed 42 --factor-index 0 --summands 2 --max-trials 5000 --solver mu4-enumerate --batch 1; host is the local x86-64 machine, output is under experiments/mu4_known_answer_20261207/.

## Stop and success conditions
Stop after one run and one identical-seed replay, or at first error, timeout, hash mismatch or failed correctness check. Limit each invocation to 60 seconds and 4 GiB virtual memory with a single worker. Success requires status complete, verified true, recovered scalar 3, no inconsistent relations, and matching semantic replay. No timing comparison or speedup claim is authorized by this protocol.

## Open questions
The environment has no AWS credentials; the user explicitly approved this local backend. This small functional run is not an independently verified result.
