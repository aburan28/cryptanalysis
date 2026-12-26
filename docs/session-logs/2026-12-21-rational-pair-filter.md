# Session log: rational-height pair-sum screen

Timestamp: 2026-12-21 21:31 UTC (`date -u`). Conductor T-644; branch `codex/prime-m6-rational-pair-20261221`; draft PR #3227. Task-line commit `a2ae2b9f8a` preceded frozen protocol/seed commit `577865450f`, which preceded source commit `ba481d6e17` and the run.

The candidate uses bounded-height rational reconstruction of each of three full-point pair-sum x-coordinates. Four public ordinary prime-order toy curves and 64 fresh coordinate-only targets per curve produced 396 complete direct six-point relations; only 8 passed the rational predicate and 4 passed equal-size SHA-random filtering. Independent Sage rebuilt all 603 pair points, brute-checked every rational fraction and reproduced all relation tuples `[pcc:unverified]`. The source charges pair generation, Euclidean failures, query probes and Fp operations; a separate benchmark record retains raw output.

An explicit first-two-pair hash table of size T with third-pair probes needs optimistic `T+6Nr/T` group operations to collect 6N relation tuples under a uniform source law, minimized at `Omega(r^(7/12))` for `N=Theta(r^(1/6))`. The negative result is scoped to this explicit schedule. The diagnostic coordinate-only targets lack known combination coefficients for a DLP solver. No held-out cold logarithm recovery, matched rho, sparse linear algebra or descent occurred, so no end-to-end claim is made.

The run report, visual PDF, independent verifier and `NEGATIVE_RESULTS.md` are in `research/prime_m6_rational_pair_filter_20261221/`. After local gates, mark PR #3227 ready, enable auto-merge, and track hosted checks under repository cadence.
