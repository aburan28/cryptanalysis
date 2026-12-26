# Prime-field six-summand research cycle, 2026-12-25

Goal: find an explicit classical single-target cold $O(r^{1/3+o(1)})$ ECDLP decomposition routine on general ordinary $E(\mathbb F_p)$, replacing the uninstantiated oracle. [pcc:unverified]

1. Screened fixed $L(7O)$ Riemann-Roch interpolation. Its residual zero is direct point addition; prior L1 work already covered the selector family, so no duplicate benchmark was run. Derivation and sources: `research/prime_rr_interpolation_20261225/research_notes/rr_literature.md`.
2. Froze an explicit scalar-radix six-block base and a counted microgate before results. The first development source had repeated identity labels; A1 corrected them to distinct nonzero labels, kept the same gate and target law, and preserved the superseded receipts in GCS.
3. On four new toy ordinary prime-order curves, measured exact per-probe yield and $\mathbb F_p$ cost. All 64 family-disjoint final coordinate-only targets were solved by the candidate, plain rho and negation-aware rho from cold start, with independent full-point replay. The route is baby-step/giant-step in radix form: $\Theta(r^{1/2})$ cold time and space, so the strict cube-root gate fails. Exact terms and all costs are in `research/prime_radix_six_20261225/REPORT.md` and `NEGATIVE_RESULTS.md`.
4. Raw curve selection, both development versions, final candidate/rho/audit receipts and peak-memory replay were uploaded to GCS, freshly downloaded and byte-matched; `ARTIFACTS.md` gives all object keys. [pcc:unverified]

Next discriminating action: find a **coordinate-specific** selector that tests or recovers many six-summand candidates in sublinear aggregate cost without using known scalar labels; first prove its per-trial yield/cost gate and compare with the best direct resultant and matched rho before solver plumbing. No such routine has been established here. [pcc:unverified]
