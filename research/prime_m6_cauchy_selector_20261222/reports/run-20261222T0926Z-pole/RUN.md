# Pole replay, invalid

**Record:** `benchmarks/records/20261222T0926Z-prime-m6-cauchy-pole-invalid.json` · **started UTC:** `2026-12-22T09:27:05Z` · **host:** Adams-MacBook-Pro-4.local, macOS ARM, 14 online CPUs · **isolation:** unstated. [pcc:unverified]

**Command:** `python3 research/prime_m6_cauchy_selector_20261222/harness_v0.py`. [pcc:unverified]

**Outcome:** Exit 1 after 0.052 s; zero output rows. A natural target was the inverse of a base point, making a score denominator zero. Source commit 61ce476c1f; dated amendment fixes this branch. No result count is admitted. [pcc:unverified]

The frozen protocol and SHA streams are `../../PROTOCOL.md` and `../../seed_manifest.json`. The dated correction is `../../AMENDMENT.md`. The run diagram/graph is `../../invalid_flow.svg` and the inspected PDF is `RUN.pdf`. Raw files are pinned by the benchmark record. No matched rho or full solver run was attempted. [pcc:unverified]
