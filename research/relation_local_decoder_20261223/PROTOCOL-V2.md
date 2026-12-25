# RLD-20261223-v2 additive evidence and certificate-replay amendment

Frozen before v2 implementation outcomes, 2026-12-24. All v2 results are `[pcc:unverified]`. This amendment preserves the v1 protocol, seeds and 85 JSONL rows as historical evidence. It changes evidence/provenance and the wrong-`d` fixture, not the decoder, gates, curve panel, target streams, degree bound or acceptance criteria.

## Encoding correction

The scalar-to-symbol map `chi(s)=enc([s]G)` is one-to-one on scalar classes, but the point-to-symbol map is the quotient by `P ~ -P`, plus infinity. It is not injective on points: `x(P)=x(-P)`. All recovery therefore requires full-coordinate replay `[d]G=Q`; an `x` match supplies only a sign/orbit candidate. V1 uses the word "injective" incorrectly; this correction does not change any computation or frozen outcome.

## Versioned per-row provenance

Every v2 `rld.experiment-row/v2` includes an `rld.evidence-identity/v2` containing:

- study and evidence versions;
- 40-hex source revision supplied by the caller for the exact checked-out build;
- protocol and seed SHA-256;
- exact CLI command, including protocol, seed, output and source-revision arguments.

The same identity is embedded in every certificate and checked by replay. The v2 CLI is:

```
target/release/ca-icx relation-local-decoder-v2 \
  --protocol PROTOCOL-V2.md --seeds seeds-v2.json \
  --source-revision <40-hex> --output results-v2.jsonl --json
```

Old output files are never overwritten. V2 emits `results-v2.jsonl`; replay writes fresh `certificate-replay-v2.jsonl` and does not regenerate fixtures.

## Certificates for every arm

Every v2 row carries an `rld.replay-certificate/v2`, including the arm, case/replicate, identity, original charged ledger, public inputs, transcript and status reason. No scalar is present on a negative certificate; its `reason` explicitly records the failed stage.

- Actual candidate: instance, target coordinates, polynomial, transcript, root lists and recovered scalar when exact. Replay uses the independent `u64` affine group implementation and checks the complete transcript and full target coordinates. For a degree-screen negative, replay independently reconstructs the quadratic and verifies the first held-out mismatch.
- Wrong-`d`: actual target and distinct response-target coordinates, transcript and negative reason. Replay checks the actual group transcript using the response target. Frozen actual nulls that stop at the base-word degree screen certify only that screen, not target-dependent rejection.
- Random permutation: the actual instance plus the complete permutation-index vector. Replay independently computes the base `x`/orbit word, verifies that the vector is a permutation and changes at least one value, and checks every emitted base-line response and the held-out mismatch.
- Direct join: complete enumerated symbol vector, target and recovered scalar. Replay independently checks every enumerated point, both sign candidates, full target coordinates and `[d]G=Q`.
- Synthetic positive: modulus, target symbol, fixture polynomial/scalar, recovered polynomial/scalar, transcript and root lists. Replay checks algebraic transcript and target relations, recomputes the algebraic roots, and verifies the recovered scalar is in the intersection. Synthetic replay is algebraic, not an ECDLP group certificate. `[pcc:unverified]`

Certificates include the source identity and original charged ledger. Replay output additionally carries the replay source revision, exact replay command, certificate SHA-256, result/reason and a newly charged replay ledger. Replay parses emitted certificates and never calls the fixture generator or deterministic experiment runner.

## Wrong-`d` stream and strengthened root-stage control

V2 consumes the declared `wrong-d-delta` stream. For actual target scalar `d`, draw `delta` uniformly from `1..r-1` by the manifest's bounded BLAKE3 rule and construct the response target as `[d+delta mod r]G`. Pre-outcome v2 correction: if this scalar is zero, reject the draw and increment its suffix until the response is nonzero. The result is distinct from `[d]G`, nonzero and coordinate-only at solver input. The v1 deterministic wrong-target rule is documented historically as `[2]G` when `Q=G`, otherwise `[1]G`; it is not reused in v2.

The supplementary fixed root-stage control uses `r=17`, `H=2+3s^2`, `d=4`, and `d_wrong=2=d-2`. Both root lists and the candidate intersection are computed; the test asserts nonempty intersection `{13}` (the `-d` root) and then rejects its transcript against the correct fixture. This tests target-dependent list/replay behavior rather than accepting an empty-intersection rejection.

## Additive frozen run and replay

The v2 panel repeats the six public curves and three targets with the v1 target streams, together with the 12 synthetic positives. Expected structural counts are 85 rows, with 18 actual, 18 v2 wrong-`d`, 18 permutation, 18 direct and 12 synthetic rows. This is a control/provenance rerun, not a new mathematical panel. Predictions remain those of v1: actual high-degree rejection, direct/synthetic exactness, null rejection and no escalation.

Replay command:

```
target/release/ca-icx relation-local-replay \
  --input results-v2.jsonl --source-revision <40-hex> \
  --output certificate-replay-v2.jsonl --json
```

Replay all 85 emitted certificates. Acceptance requires every actual/direct/synthetic/permutation/wrong-`d` certificate to replay consistently, every row identity/cost/certificate binding to match, and the supplementary nonempty-intersection control to pass. Preserve v1 evidence and add `results-v2.jsonl`, `certificate-replay-v2.jsonl`, replay summary and raw logs. V2 does not alter the frozen negative conclusion or permit sub-rho claims.
