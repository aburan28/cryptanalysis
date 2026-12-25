# Resume: synthetic ECDSA ASA and provenance study

## Goal
Evaluate SETUP/ASA obligations and parameter-provenance falsification using only synthetic authorized controls. Draft PR: https://github.com/aburan28/cryptanalysis/pull/6 . The exact torsion-image control is complete; the broader goal remains active.

## Lead / hypothesis
Standard ECDSA (r,s) cannot carry the independent Elligator ephemeral E used by the planted decoder. A hypothetical session API with a pre-existing 32-byte auxiliary field can carry it, but must be evaluated under its own honest field law, timing, reset, and owner-known-key observation. The exact eight-torsion control and conditional augmented byte-output hybrid are now recorded. This is not a SETUP proof.

## Spec
Frozen manifest: research/klepto-asa-20261225/FULLTRANSCRIPT_MANIFEST.json (seed commitment, commit 990182d723). Frozen protocol and exact command: research/klepto-asa-20261225/FULLTRANSCRIPT_PROTOCOL.md (all amendments pushed). Rust source: suite/src/cryptanalysis/klepto_asa/mod.rs and suite/examples/klepto_fulltranscript_control.rs, pushed at fdbb287855. The synthetic seed was revealed only after output-root commit 515aa9016b was pushed.

Tuple audit: research/klepto-asa-20261225/SECP1024_TUPLE_PROTOCOL.md, source suite/src/cryptanalysis/klepto_asa/secp1024_tuple.rs and suite/examples/klepto_secp1024_tuple_audit.rs. The pasted input SHA-256 is 62ed65a9e5f137c000c5d23f75f1942d590f2003c94a916a4ec76345ccab933d. Source commit 5ff7e8b975 and exact command amendment commit cbdcbe768b are pushed. FactorDB p/n records are P with certificates, fids 1100000016600703251 and 1100000016600706019, fetched 2026-12-25T16:24:43Z–16:24:47Z.

Torsion image: research/klepto-asa-20261225/TORSION_IMAGE_PROTOCOL.md, existing arithmetic suite/src/cryptanalysis/klepto_asa/mod.rs hash d6b32a579f461d09cdbaf343a7686dbcc2c3fbc9b18a073aaed0e1bf1db4301d, new example suite/examples/klepto_torsion_image.rs at 3113e4e321. Exact commands were pushed in amendment f1cf52f664 before execution. The result is recorded in TORSION_IMAGE_RESULT.md.

## State
Release example build and the frozen single evaluator run passed. Raw JSON is at /tmp/klepto_fulltranscript_output_20261225.json; its SHA-256 root 3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a was committed and pushed at 515aa9016b before the synthetic seed reveal at c832171fb9. The retained output contains 150 honest and 150 candidate signatures; holder rank 256, correct original/reverse/ten-erasure recovery, and wrong-holder rejection. Same-executable replay matched the root byte-for-byte, recorded at 6e462a718a. The independent OpenSSL verifier source and frozen command were pushed at 6122063a86; OpenSSL 4.1.0 accepted all 300 signatures and rejected a corrupted control, recorded at 52e2e5c24a. S3 returns 403, GitHub Actions jobs do not start due an account billing lock, and the historical benchrec gate fails on commands 3 and 4 of 20261104T0352Z-descent-walks-k0n53.json. Host disk space is low and variable.

The tuple audit ran after Git checkpoint snapshot 20261225T162903Z-cbdcbe768bd8. Release example build, targeted unit test (1/1), example, and release ca-icx build passed; the result was pushed at bf0e1edb67 and integrated into the result index and provenance report at 1cb2344c85. Both paper-defined curves passed in-range point membership, G=2H, nG=O, displayed S*/T166 coordinates, and the sixth-power coset criterion. FactorDB recheck on 2026-12-25T16:33:23Z returned P for p and n with certificate metadata. Strict Clippy fails on 31 diagnostics outside the new module. This is synthetic tuple coherence, not historical provenance or a trapdoor. Read-only GitHub branch review at Rick's main 61229fc found the three other branches all behind main; the forward generator rule is modern illustrative code, not a dated SEC provenance witness. Report update pushed at 4d69f6846e. A further exact rule check found that generate.py selects the smallest eligible coefficient, so it cannot literally select the paper's b=7 when b=3 qualifies at the same p; this scoped mismatch is pushed at df70ec56cc. Current S3 HeadBucket remains 403. Current GitHub check-run annotation says jobs were not started due account billing lock; no CI verdict is available.

The torsion-image protocol, Rust enumerator, and exact command amendment were pushed before checkpoint snapshot 20261225T164618Z-f1cf52f66453. Release example build, 6/6 targeted module tests, and exact eight-point enumeration passed. Accepted torsion indices were 2,4,6, giving t=3 and ideal conditional padded auxiliary TV 48/2^256 under the uniform-source and map-bijection assumptions. Output-line SHA-256 is abc71ec4f5a295292cd0063ef739fdeb4e392d52f5cef7186248b51c55076dc4. FactorDB p/l returned P again on 2026-12-25T16:46:59Z–16:47:00Z, fids 1100000000294462680 and 1100000001059905418. Result and index commits a7f8d72b04 and 313fefc1ac are pushed; PR #6 body updated.

The conditional augmented byte-output hybrid was added to reports/SETUP provenance audit.md and pushed in commits d9157343e2 and 8ac2696702. It separates ideal auxiliary support TV 48/2^256, the existing adaptive random-function signature-collision bound, ideal finite-cap abort bounds, and unproved delta_K/delta_PRF for the exact derived key and keyed HMAC. It excludes timing, resets, post-use inspection, and asymmetric exclusivity. Prose lint, research gate, and git diff check passed; PR #6 body updated. FactorDB p/l returned P on 2026-12-25T16:55:07Z with the same fids. The bound is proof-only and conditional, not a Rust-signer security result.

The subsequent x-only holder-law refinement was pushed at ce2fd74358 and added to PR #6. The frozen JSON emits holder_public_x_le, not the full signed point. With l=2^252+c and RFC 7748 clamp, the exact clamped-vs-uniform nonzero x-coordinate TV is 2c/(l-1) ≈ 7.67e-39; full signed point TV is near 1/2. An ideal hybrid bounds delta_K by twice that x-only TV, a nonzero-exponent DDH advantage divided by alpha_star=(R-3)/(8(l-1)), and an independent SHA-256 extraction term. In a separate random-oracle idealization, Q queries give at most Q/((l-1)/2) extraction advantage. Fixed SHA-256 and HMAC remain unproved. Prose lint and research gate passed. FactorDB p/l returned P on 2026-12-25T16:58:12Z, fids 1100000000294462680 and 1100000001059905418. This is proof-only conditional evidence, not SETUP or deployment evidence.

The provenance evidence correction was pushed at d9525c2dcd and added to PR #6. The paper-defined b=3 and b=7 curves are sixth-power isomorphic: u^6=7/3 gives (x,y)->(u^2 x,u^3 y). Thus their matching group order is one dependent algebraic condition, not two independent rare hits. The report records an isomorphic arbitrary-target solver transfer test, with extra base conversions charged. FactorDB p/n returned P on 2026-12-25T17:05:33Z–17:06:25Z, fids 1100000016600703251 and 1100000016600706019. Prose lint, research gate, and diff check passed. No Rick repository changes or PR.

## Next steps
1. Push this completed state with CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push.
2. Seek independent Elligator/DH verifier, authenticated prepublication provenance evidence, and an actual signer/RNG path. Keep PR #6 draft.
3. If S3 or CI access recovers, rerun their exact gates before any population or readiness claim.

## Runs in flight
None. The augmented-session run, replay, OpenSSL verification, tuple audit, and torsion-image control completed.

## Stop and success conditions
The tuple audit passed its fixed assertions. Do not claim historical SEC provenance, SETUP, or an ECDLP shortcut from it. Future experiments require their own frozen protocol and checkpoint. The broader goal remains open.

## Open questions
Can any legitimate signer host supply an auxiliary field with the specified cover law? Can full-transcript owner-known-key, reset, and timing games be proved or measured under restored custody? Is there authenticated evidence for the alleged secp1024k1 tuple or an arbitrary-target secret solver?
