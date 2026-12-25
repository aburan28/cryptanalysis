# Resume: synthetic ECDSA ASA and provenance study

## Goal
Evaluate SETUP/ASA obligations and parameter-provenance falsification using only synthetic authorized controls. Draft PR: https://github.com/aburan28/cryptanalysis/pull/6 . Current Conductor task T-677 covers the frozen augmented-session run and result.

## Lead / hypothesis
Standard ECDSA (r,s) cannot carry the independent Elligator ephemeral E used by the planted decoder. A hypothetical session API with a pre-existing 32-byte auxiliary field can carry it, but must be evaluated under its own honest field law, timing, reset, and owner-known-key observation. This next run is only one planted correctness control, not SETUP or a deployed vulnerability.

## Spec
Frozen manifest: research/klepto-asa-20261225/FULLTRANSCRIPT_MANIFEST.json (seed commitment, commit 990182d723). Frozen protocol and exact command: research/klepto-asa-20261225/FULLTRANSCRIPT_PROTOCOL.md (pre-outcome amendment pending push). Rust source: suite/src/cryptanalysis/klepto_asa/mod.rs and suite/examples/klepto_fulltranscript_control.rs, pushed at fdbb287855. The 32-byte seed remains withheld at /tmp/klepto_fulltranscript_seed_20261225.bin. Do not publish it before the output root is committed and pushed.

## State
Release example build and the frozen single evaluator run passed. Raw JSON is at /tmp/klepto_fulltranscript_output_20261225.json; its SHA-256 root 3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a was committed and pushed at 515aa9016b before the synthetic seed reveal at c832171fb9. The retained output contains 150 honest and 150 candidate signatures; holder rank 256, correct original/reverse/ten-erasure recovery, and wrong-holder rejection. Same-executable replay matched the root byte-for-byte, recorded at 6e462a718a. The independent OpenSSL verifier source and frozen command are pushed at 6122063a86 but have not run. S3 returns 403, GitHub Actions jobs do not start due an account billing lock, and the historical benchrec gate fails on commands 3 and 4 of 20261104T0352Z-descent-walks-k0n53.json. Host disk space is low and variable.

## Next steps
1. Run CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate from this worktree.
2. Run the exact frozen OpenSSL verifier command in FULLTRANSCRIPT_PROTOCOL.md against the original raw file. It checks the hash and all 300 ECDSA signatures with a corrupted-signature negative control.
3. Inspect and preserve any verifier failure instead of reinterpreting the frozen output.
4. Append scoped replay and verification outcomes to FULLTRANSCRIPT_RESULT.md and push draft PR #6.
5. Keep the PR draft and evidence classification scoped; do not claim stealth, exclusivity, timing equivalence, or a curve backdoor.

## Runs in flight
None. The original run and same-executable replay completed; OpenSSL verification is pending.

## Stop and success conditions
Stop if checkpoint gate fails, the secret-seed commitment mismatches, the point or DH check fails, a signature fails verification, GF(2) rank or public-key recovery fails, the wrong holder recovers, or a frozen input differs. Passing one augmented-session control establishes only planted correctness for that invented interface; the broader SETUP/provenance goal remains open.

## Open questions
Can any legitimate signer host supply an auxiliary field with the specified cover law? Can full-transcript owner-known-key, reset, and timing games be proved or measured under restored custody? Is there authenticated evidence for the alleged secp1024k1 tuple or an arbitrary-target secret solver?
