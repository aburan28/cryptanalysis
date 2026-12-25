# Resume: synthetic ECDSA ASA and provenance study

## Goal
Evaluate Young–Yung SETUP and BPR14 ASA obligations for a synthetic ECDSA nonce selector, distinguish signer subversion from curve-parameter provenance, and test only authorized synthetic controls. Draft PR: https://github.com/aburan28/cryptanalysis/pull/6 . Current Conductor control: T-675. No production keys or third-party signer are targets.

## Lead / hypothesis
The planted decoder recovers only when its independent ephemeral point E is supplied outside standard (r,s) signatures. In the ideal hidden-E random-function game, the holder's master secret alone gives no extra transcript advantage beyond the finite collision bound. Published Elligator mathematics can make a hypothetical auxiliary field nearly uniform after full-group inverse rejection, but the signer-only transport, timing, reset, and actual X25519/HMAC proof remain open. SEC 2 v2 does not list secp1024k1; an escrow claim needs an exact tuple plus authenticated history or an arbitrary-target secret-assisted solver.

## Spec
Main protocols: research/klepto-asa-20261225/PROTOCOL.md and FULLGROUP_CONTROL.md. Current cross-language fixture is frozen in FULLGROUP_CONTROL.md at commit 5e4b7b76f2. Source test was pushed at 26b8f53f50 before its first Rust execution. Formal assessment: reports/SETUP provenance audit.md. All assertions are scoped and [pcc:unverified].

## State
Draft PR head f203c3ae0b records the 131-representative Python/Rust digest match and targeted Rust 5/5 controls in FULLGROUP_RESULT.md. Digest: 7e5e965faeefe1ca1af4fcb5e1f08a26405bb3c5ae56f6e65ef8ef52a77b3dbf. The hidden-E lemma is in RESULT.md. Local prose lint and research gate pass. GitHub Actions jobs do not start because fork account billing is locked. S3 HeadBucket returns 403, so raw-custodied benchmark work cannot yet run. The historical benchrec gate fails on commands 3 and 4 of 20261104T0352Z-descent-walks-k0n53.json. The host data volume is nearly full. Do not stage this ignored resume file.

## Next steps
1. Check current Conductor state and PR head; do not reuse an expired claim.
2. Specify an honest augmented-output endpoint and a matching candidate endpoint, with full bytes, auxiliary-field lifecycle, owner-known-key observation, timing, reset fork, and failure behavior frozen before testing.
3. Restore S3 artifact custody and GitHub Actions account state before any population benchmark or readiness claim. Use the repository checkpoint gate before every run.
4. Keep the PR draft and docs/ACTIVE.md item open until required gates, independent verification, and full-transcript evidence are satisfied.

## Runs in flight
None. The targeted cross-language Rust test and 5/5 module panel have finished.

## Stop and success conditions
Stop an experiment if checkpoint gating fails, its frozen inputs differ, output-root verification fails, a signature or DH equality fails, or artifact custody is unavailable for a retained benchmark. The 131-case digest agreement is only a deterministic correctness control. Strong SETUP or a curve backdoor requires the separate formal and empirical obligations stated in the report; do not infer either from current results.

## Open questions
Can E be delivered through an already legitimate output channel with asymmetric recovery and full-transcript stealth under owner-known-key, timing, and saved-state observation? Is there authenticated provenance for any alleged secp1024k1 tuple? Can an independent verifier certify the map implementation and complete signer experiment?
