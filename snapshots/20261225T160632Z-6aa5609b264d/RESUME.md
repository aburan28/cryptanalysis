# Resume: synthetic ECDSA ASA and provenance study

## Goal
Evaluate SETUP/ASA obligations and parameter-provenance falsification using only synthetic authorized controls. Draft PR: https://github.com/aburan28/cryptanalysis/pull/6 . Current Conductor task T-677 covers the frozen augmented-session run and result.

## Lead / hypothesis
Standard ECDSA (r,s) cannot carry the independent Elligator ephemeral E used by the planted decoder. A hypothetical session API with a pre-existing 32-byte auxiliary field can carry it, but must be evaluated under its own honest field law, timing, reset, and owner-known-key observation. This next run is only one planted correctness control, not SETUP or a deployed vulnerability.

## Spec
Frozen manifest: research/klepto-asa-20261225/FULLTRANSCRIPT_MANIFEST.json (seed commitment, commit 990182d723). Frozen protocol and exact command: research/klepto-asa-20261225/FULLTRANSCRIPT_PROTOCOL.md (pre-outcome amendment pending push). Rust source: suite/src/cryptanalysis/klepto_asa/mod.rs and suite/examples/klepto_fulltranscript_control.rs, pushed at fdbb287855. The 32-byte seed remains withheld at /tmp/klepto_fulltranscript_seed_20261225.bin. Do not publish it before the output root is committed and pushed.

## State
Release example build passed. No augmented evaluator run has started. The strict interface syntax distinguisher and hidden-E ideal-model negative are documented in RESULT.md. Earlier 131-representative map digest and 5/5 targeted Rust controls are in FULLGROUP_RESULT.md. S3 returns 403, GitHub Actions jobs do not start due an account billing lock, historical benchrec gate fails on commands 3 and 4 of 20261104T0352Z-descent-walks-k0n53.json. Host disk space is low and variable. Only the ignored resume file and the protocol command amendment are uncommitted.

## Next steps
1. Lint and push the pre-outcome command amendment to draft PR #6.
2. Run CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate from this worktree.
3. Run the exact binary command in FULLTRANSCRIPT_PROTOCOL.md once. Record the output root without printing the seed or secret scalars.
4. Independently hash the raw output, commit and push the output-root result before revealing the seed. Then reveal, replay, and compare roots.
5. Keep the PR draft and evidence classification scoped; do not claim stealth, exclusivity, timing equivalence, or a curve backdoor.

## Runs in flight
None. A release build completed; the augmented evaluator has not run.

## Stop and success conditions
Stop if checkpoint gate fails, the secret-seed commitment mismatches, the point or DH check fails, a signature fails verification, GF(2) rank or public-key recovery fails, the wrong holder recovers, or a frozen input differs. Passing one augmented-session control establishes only planted correctness for that invented interface; the broader SETUP/provenance goal remains open.

## Open questions
Can any legitimate signer host supply an auxiliary field with the specified cover law? Can full-transcript owner-known-key, reset, and timing games be proved or measured under restored custody? Is there authenticated evidence for the alleged secp1024k1 tuple or an arbitrary-target secret solver?
