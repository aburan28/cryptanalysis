# FA review summary

`MYTHOS_REPORT.md` is unchanged. `SOURCE_REVIEW.md` is the independent review against `prompts/COMMON.md`, `prompts/FA.md`, and the two supplied source packs. No experiments were run, no PCC claims were made, and no other files are part of this review.

## Disposition

| Card | Result |
|---|---|
| FA-1 | Retain exact additive-energy/Fourier identities and the conditional certified-uniformity calculation as an **audit only**; no decomposition speedup |
| FA-2 | Retain a corrected sparse-dictionary uncertainty barrier modulo W; A″/RIP remains conjectural and nonlinear/kernel attacks are not covered automatically |
| FA-3 | Retain moment/Hankel identities and the **nontrivial**-character oracle equivalence; withdraw the advertised quantitative spectral-cost floor pending proof |

**Attack survivors: none.** The report supplies three developed cards rather than the five required by `COMMON.md`. [pcc:unverified]

## Main findings

- FA-1's original full grid is infeasible under its 2-hour/4-GB cap: near `r≈2^20`, one `H≈r^0.6`, `m=3` row entails about `2^36` ordered tuples. The retained toy diagnostic is explicitly not an asymptotic validation.
- FA-2's single-character bound should use the coefficient estimate directly, giving `K≥p(r−1)/16`; the zero-at-O character is not mean-zero. Its stated `ρ>6r^(−1/4)` threshold also yields `1.125√r`, not `1.25√r`.
- FA-2 covers sparse additive-character surrogates, not arbitrary kernel, tensor, resultant, or coordinate algorithms. December 2026 literature claims must be acknowledged with the source pack's conditional status.
- FA-3 must exclude the trivial character `k=0`; it carries no logarithm. Lanczos also needs symmetry. The discrete Remez degree bound and the claimed universal moment-enumeration/sampling lower bounds are not established, so the `r^(3/2)|F|` floor is not rigorous.
- All retained numerical work remains subject to arbitrary-target coordinates, exact scalar verification, feasible frozen grids, matched controls, complete cost charging, and the kill gates in `SOURCE_REVIEW.md`.
