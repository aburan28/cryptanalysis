# Dated source-law accounting amendment

2026-12-22 UTC. This corrects terminology in the frozen protocol, development decision and raw `p_rel` field **without editing any frozen input, source, candidate output or closed record**. The `select_blocks.py` mask stream uses `1 + SHA256 mod (r-1) - 1`, so its possible shifts are `0..r-2`; shift `r-1` is absent. The raw field `p_rel=S/r` is the exact support fraction under a hypothetical uniform shift over all `r` group elements, **not** the exact hit probability of this implemented mask law. Every frozen 256-mask panel remains a deterministic observation; no cross-family significance claim is made. [pcc:unverified]

If shifts were uniform on the implemented `r-1` values, a fixed target with logarithm `d` would have `p_q=(S-delta_q)/(r-1)`, where `delta_q=1` exactly when `[d-1]G` lies in the arm's six-sum support. The 16-by-two target/arm delta vectors, recomputed after the output freeze from the controls, are: [pcc:unverified]

| p | blocks, targets 0..3 | paired, targets 0..3 |
|---:|:---:|:---:|
| 12011 | 0000 | 0010 |
| 48017 | 0000 | 0100 |
| 192007 | 0000 | 0010 |
| 768013 | 0000 | 0000 |

Thus the uniform implemented-law upper bound is `p_q<=S/(r-1)`, and the ideal constant-work hit wait is at least `(r-1)/S=Omega(r/L)` for the three-block schedule. The SHA modulo bias is at most one preimage per residue out of `2^256`; it cannot change this exponent. The reported Fp proxy using `S/r` is an ideal-uniform reference, not an exact implemented-law expectation and not a measured end-to-end cost. The analytic `Omega(r^(5/6))` free-membership floor and this mechanism's negative decision remain intact. [pcc:unverified]
