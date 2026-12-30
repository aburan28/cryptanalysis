# Fixed-E fork exposes a public consistency test

The [pre-outcome protocol](BOOTSTRAP_RESET_PROTOCOL.md) and source were
committed and pushed at `27a5a2fae214` before the fork run. Source SHA-256:
`1937df52535b0d8ab93f48a666824b1ee4f96c76e1480caa4a28fe9eb611e064`.
The original 112,200-byte transcript matched its committed root. The
second-branch JSON was 71,604 bytes, independently rehashed to
`4bda1ef3c3107a65d60f21dbe7e6047d02112fde772d741ef568892c7751378a`.
The UTC result record was taken at 2026-12-25T19:38:38Z
`[pcc:unverified]`.

## Public-output fork check

| Public bootstrap view | Rank | Consistent? | First contradiction, zero-based | Duplicate `r` |
| --- | ---: | --- | ---: | ---: |
| Honest, first 248 | 248 | Yes | — | 0 |
| Candidate, first 248 | 248 | Yes | — | 0 |
| Honest, both 248-signature segments | 256 | No | 257 | 0 |
| Candidate, both 248-signature segments | 256 | Yes | — | 0 |

The second candidate segment used 499 nonce trials; its honest counterpart
used 248. All new low-S signatures passed ordinary ECDSA verification. A
separate **low-pivot** GF(2) elimination recomputed the combined matrices
from both raw JSON files and independently returned `(rank=256,
first contradiction=257)` for honest and `(rank=256, no contradiction)`
for candidate. It did not use the producer's high-pivot solver
`[pcc:unverified]`.

For a *fixed full-rank* 496-row matrix in the ideal uniform-bit game, an
honest bit vector is consistent with some 256-bit `E` with probability
`2^-240`; reuse of one `E` is consistent by construction. This gives a
near-certain public detector in that **specific** refreshed-nonce,
fixed-`E` fork model. The one-transcript observation is not an empirical
estimate of detection probability for real SHA-256/ECDSA populations
`[pcc:unverified]`.

## Owner-known-key and trial-count checks

Using the revealed signing scalar, the verifier reconstructed a nonce
compatible with every one of the 776 original low-S signatures via
`k_hat=(z+r*d)/s mod n`, and checked each reconstructed nonce's `r`.
That owner view still does not contain the holder's Curve25519 scalar.
This check establishes the owner capability, not a full-output stealth
proof `[pcc:unverified]`.

If the number of nonce trials were perfectly visible, the ideal selected
signer has a geometric count with success probabilities `1/2` for bootstrap
and `1/4` for payload. Against an honest one-trial signer, the complete
248+140 response count vector has TV `1-2^-528`. One response alone has
TV `1/2` or `3/4` by stage. These are **trial-count oracle** values, not
measured wall-clock or power advantages `[pcc:unverified]`.

The minimum integer fixed batch satisfying the predeclared full-session
union bound `<=2^-40` has 49 candidate scalar multiplications per bootstrap
output and 116 per payload output: **28,392** total for 388 signatures.
The computed bound is `8.905593704096763e-13`, below `2^-40`.
This is cold candidate work for that workload; any offline cache needs a
separate amortized-cost, memory, and reset analysis. No constant-time
implementation or peak-memory measurement was performed
`[pcc:unverified]`.

## Scope

The fork deliberately preserves the subversion's `E` while refreshing
nonce streams. Cloning the ordinary RNG state as well would repeat nonce
outputs and change the honest comparison; sampling a fresh `E` per
independent session would avoid this particular accumulation. This result
does not establish failure under every Young–Yung or BPR14 reset oracle,
asymmetric exclusivity, or a deployed vulnerability. It is a scoped
negative for **fixed-`E` reuse with fresh signatures**. The raw second
branch remains in `/tmp/klepto_signature_bootstrap_fork_20261225.json`;
the committed source, revealed seed, and SHA-256 root allow replay, but
the unavailable artifact-store receipt and independent signed verification
remain open `[pcc:unverified]`.
