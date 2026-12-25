# Resume: synthetic ECDSA ASA and provenance study

## Goal
Evaluate SETUP/ASA obligations and parameter-provenance falsification using only synthetic authorized controls. Draft PR: https://github.com/aburan28/cryptanalysis/pull/6 . Current tuple-audit Conductor task: T-14212.

## Lead / hypothesis
Standard ECDSA (r,s) cannot carry the independent Elligator ephemeral E used by the planted decoder. A hypothetical session API with a pre-existing 32-byte auxiliary field can carry it, but must be evaluated under its own honest field law, timing, reset, and owner-known-key observation. The pasted paper gives a complete synthetic secp1024k1-B tuple. The next deterministic run checks its internal arithmetic, not historical provenance or an ECDLP trapdoor.

## Spec
Frozen manifest: research/klepto-asa-20261225/FULLTRANSCRIPT_MANIFEST.json (seed commitment, commit 990182d723). Frozen protocol and exact command: research/klepto-asa-20261225/FULLTRANSCRIPT_PROTOCOL.md (all amendments pushed). Rust source: suite/src/cryptanalysis/klepto_asa/mod.rs and suite/examples/klepto_fulltranscript_control.rs, pushed at fdbb287855. The synthetic seed was revealed only after output-root commit 515aa9016b was pushed.

Tuple audit: research/klepto-asa-20261225/SECP1024_TUPLE_PROTOCOL.md, source suite/src/cryptanalysis/klepto_asa/secp1024_tuple.rs and suite/examples/klepto_secp1024_tuple_audit.rs. The pasted input SHA-256 is 62ed65a9e5f137c000c5d23f75f1942d590f2003c94a916a4ec76345ccab933d. Source commit 5ff7e8b975 and exact command amendment commit cbdcbe768b are pushed. FactorDB p/n records are P with certificates, fids 1100000016600703251 and 1100000016600706019, fetched 2026-12-25T16:24:43Z–16:24:47Z.

## State
Release example build and the frozen single evaluator run passed. Raw JSON is at /tmp/klepto_fulltranscript_output_20261225.json; its SHA-256 root 3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a was committed and pushed at 515aa9016b before the synthetic seed reveal at c832171fb9. The retained output contains 150 honest and 150 candidate signatures; holder rank 256, correct original/reverse/ten-erasure recovery, and wrong-holder rejection. Same-executable replay matched the root byte-for-byte, recorded at 6e462a718a. The independent OpenSSL verifier source and frozen command were pushed at 6122063a86; OpenSSL 4.1.0 accepted all 300 signatures and rejected a corrupted control, recorded at 52e2e5c24a. S3 returns 403, GitHub Actions jobs do not start due an account billing lock, and the historical benchrec gate fails on commands 3 and 4 of 20261104T0352Z-descent-walks-k0n53.json. Host disk space is low and variable.

The tuple audit ran after Git checkpoint snapshot 20261225T162903Z-cbdcbe768bd8. Release example build, targeted unit test (1/1), example, and release ca-icx build passed; the result was pushed at bf0e1edb67 and integrated into the result index and provenance report at 1cb2344c85. Both paper-defined curves passed in-range point membership, G=2H, nG=O, displayed S*/T166 coordinates, and the sixth-power coset criterion. FactorDB recheck on 2026-12-25T16:33:23Z returned P for p and n with certificate metadata. Strict Clippy fails on 31 diagnostics outside the new module. This is synthetic tuple coherence, not historical provenance or a trapdoor. Read-only GitHub branch review at Rick's main 61229fc found the three other branches all behind main; the forward generator rule is modern illustrative code, not a dated SEC provenance witness. Report update pushed at 4d69f6846e. A further exact rule check found that generate.py selects the smallest eligible coefficient, so it cannot literally select the paper's b=7 when b=3 qualifies at the same p; this scoped mismatch is pushed at df70ec56cc. Current S3 HeadBucket remains 403. Current GitHub check-run annotation says jobs were not started due account billing lock; no CI verdict is available.

## Next steps
1. Push this completed state with CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push.
2. Seek independent arithmetic verification, authenticated prepublication provenance evidence, and an actual signer/RNG path. Keep PR #6 draft.
3. If custody or CI access recovers, rerun their exact gates before any population or readiness claim.

## Runs in flight
None. The augmented-session run, replay, OpenSSL verification, and tuple audit completed.

## Stop and success conditions
The tuple audit passed its fixed assertions. Do not claim historical SEC provenance, SETUP, or an ECDLP shortcut from it. Future experiments require their own frozen protocol and checkpoint. The broader goal remains open.

## Open questions
Can any legitimate signer host supply an auxiliary field with the specified cover law? Can full-transcript owner-known-key, reset, and timing games be proved or measured under restored custody? Is there authenticated evidence for the alleged secp1024k1 tuple or an arbitrary-target secret solver?
