# Separate verifier agrees on dual-layer recovery

The [pre-outcome protocol](DUAL_LAYER_VERIFY_PROTOCOL.md) and separate
source were committed and pushed at
`c58dc53cdca8823fa0c1655760deb753c1a83033` before execution. Source
SHA-256:
`cd66a56e045a382062ef51ce41fba5a80f68aec7187acf3acf995955a228b92f`.
The input rehashed to the previously committed 71,854-byte transcript root
`994d5f66e48870f181be252cee4f38d3b290709b1ec34a8018aabbce3feb6e4f`.
This UTC result record was taken at 2026-12-25T19:56:09Z
`[pcc:unverified]`.

The verifier read no planting seed or signing scalar and imported no
producer module. It independently implemented the Elligator2 direct
abscissa, row and selector hashes, and a low-pivot GF(2) solver with
descending back-substitution. All **496** ordinary ECDSA signatures
verified. The frozen command exited zero and returned `[pcc:unverified]`:

| Input | Bootstrap rank | Packed candidates | Holder keys tried | Payload-consistent keys | Public-key matches |
| --- | ---: | ---: | ---: | ---: | ---: |
| Candidate, original order | 248 | 256 | 256 | 1 | 1 |
| Candidate, full shuffle | 248 | 256 | 256 | 1 | 1 |
| Honest, correct holder | 248 | 256 | 256 | 0 | 0 |
| Candidate, wrong holder | 248 | 256 | 256 | 0 | 0 |

The original and shuffled candidate runs recovered **the same scalar set**
without printing the scalar. This algorithmically separate check supports
the planted unordered recovery claim in the
[producer result](DUAL_LAYER_RESULT.md). It is still authored in the same
research session, unsigned, and limited to one synthetic seed. It does not
prove a real-world vulnerability, owner-known-key indistinguishability,
adversarial holder exclusivity, timing safety, saved-state security, or a
Young–Yung/BPR14 SETUP theorem. The artifact-store receipt and independent
PCC signed verdict remain open `[pcc:unverified]`.
