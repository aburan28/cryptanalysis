# Resume: synthetic ECDSA ASA reset study

## Goal
Complete a synthetic-only study of ECDSA signature subversion, saved-state reset detection, and the separate independent-ephemeral leakage component. The task is tracked by Conductor cryptanalysis T-666 and draft PR https://github.com/aburan28/cryptanalysis/pull/6 . No third-party signer or production key is tested.

## Lead / hypothesis
The 117-carrier count-vector code can recover a planted key from unordered identical-message signatures in an output-only model, but a snapshot reset exposes its fixed or finite bucket support. A separate X25519 ephemeral could hide two GF(2) signing-key equations per signature, assuming its public point is already available. Sources: Young–Yung SETUP, BPR14, Hodges–Stebila 2021 reset model, and the user's supplied provenance paper. The missing transport is the main unresolved obligation.

## Spec
Frozen protocol: research/klepto-asa-20261225/PROTOCOL.md . Seed manifest: research/klepto-asa-20261225/MANIFEST.json (commit 82f424ef10). The 32-byte synthetic planting seed is withheld at /tmp/klepto_asa_20261225_secret_seed.bin until a committed output-root freeze. Its SHA-256 commitment is in MANIFEST.json. No external targets are admitted. Baselines are honest randomized ECDSA and ideal independent uniform bucket samples.

## State
The tracking commit, frozen protocol, and synthetic evaluator are pushed to origin through commit 3241ba2458. Unit tests pass (3/3); no retained experiment has run after protocol freeze. Previous in-memory exploratory controls are not project evidence. Main checkout is busy; this sparse worktree is isolated. Local benchmark-record gate fails on pre-existing malformed historical record benchmarks/records/20261104T0352Z-descent-walks-k0n53.json, not on this PR.

## Next steps
1. From /Users/adamburan/.codex/worktrees/klepto-asa/cryptanalysis, push a Git-transport checkpoint: CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push .
2. Check gate: CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate .
3. Run `python3 research/klepto-asa-20261225/study.py --seed-file /tmp/klepto_asa_20261225_secret_seed.bin --out research/klepto-asa-20261225/RESULT_FROZEN.json` only after the checkpoint gate succeeds; commit and push its output hash before seed reveal.
4. Reveal the synthetic seed in a separate commit and independently replay against the frozen output hash.
5. Check prose lint and research gate, update PR #6, keep it draft until all checks and required review are clear.

## Runs in flight
None.

## Stop and success conditions
Stop if checkpoint gate fails, the secret-seed commitment mismatches, a signature fails library verification, GF(2) rank or public-key recovery fails, the wrong-master control unexpectedly succeeds, or the reset bound is computed with a different model. The scoped study succeeds only as a documented synthetic component and negative reset result. It does not establish a deployed vulnerability, full SETUP, or static curve-constant trapdoor.

## Open questions
How to transport independent X25519 E through unordered signatures while resisting owner-known-key detection and saved-state cloning; whether strong reverse-engineering access can expose session e or K; timing mitigation at an honest cost boundary.
