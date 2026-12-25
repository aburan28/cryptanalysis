# The planted decoder needs the stage boundary

The [pre-outcome protocol](BOOTSTRAP_UNORDERED_PROTOCOL.md) and source were
pushed at `29d527592ff51436ab4841be95504743f8b85021` before the run.
Source SHA-256:
`f37f21dc38563d26fb834419cd7f8aa0e516759d4f11dd2775129370bbcc2a4a`.
The input rehashed to the frozen root
`ce963014f6b9f149a0be691ecf10a2adf8d39b7612d4cc26ee3ef5ef8b60c5bb`.
The UTC result record was taken at 2026-12-25T19:42:43Z
`[pcc:unverified]`.

| Holder input, same 388 candidate signatures | Bootstrap rank | Candidate encodings tried | Payload-consistent holder keys | Signing key recovered? |
| --- | ---: | ---: | ---: | --- |
| Original chronological stages | 248 | 256 | 1 | Yes |
| Shuffled within each known stage | 248 | 256 | 1 | Yes |
| Full fixed shuffle, first 248 treated as bootstrap | 248 | 256 | 0 | No |

The full permutation used `random.Random(20261225)` and had SHA-256
`9e84c2984c9c438cb5f358f98992df968f743cc3da43ea0b99212c6c32dc779f`
when indices were serialized as two-byte big-endian integers. It preserved
the exact signature multiset. Only 160 of the first 248 shuffled signatures
were true bootstrap outputs; 88 payload outputs took their places.
Treating **all** 388 unlabelled outputs as bootstrap equations yielded
rank 256 and a contradiction at zero-based index 256 in both honest and
candidate arms. That public test does not distinguish the arms; it shows
why simply feeding all outputs to the current linear bootstrap solver
cannot work `[pcc:unverified]`.

This corrects the earlier [planted recovery result](BOOTSTRAP_ECDSA_RESULT.md):
the source gives a **signature-only, chronologically framed** stream, with
the first 248 positions known to be bootstrap and the next 140 known to be
payload. The research JSON's two arrays encode that order for the decoder;
they are not extra bytes in a signature. Recovery is insensitive to order
*within* each stage, but has not been shown for an unordered, unlabelled
multiset. The failed fixed permutation is a scoped negative for this
decoder, not a proof that no other decoder or stage-coding construction
could recover `[pcc:unverified]`.
