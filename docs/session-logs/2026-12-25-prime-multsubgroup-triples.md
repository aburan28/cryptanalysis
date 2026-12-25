# Multiplicative-subgroup triple screen — 2026-12-25 UTC

- Conductor T-14184, branch `codex/prime-multsubgroup-triples-20261225`, PR #3445. Model GPT-6 Codex; run hash and thinking-level metadata unavailable, not inferred. [pcc:unverified]
- Literature and prior-art screen checked workspace PR #354 and cryptanalysis PRs #3243, #3302 and #3345 before freezing a distinct multiplicative-x-subgroup triple-key compression test. Development and final curve families, source hashes, target law, subgroup cap and primary endpoint were frozen before their corresponding outcomes. [pcc:unverified]
- The final 32 coordinate-only targets per family, two relation controls, cold plain/negation-aware rho logs, independent group replay and five raw GCS objects are recorded in `research/prime_multsubgroup_triples_20261225/`. [pcc:unverified]
- Scoped negative: explicit triple enumeration has \(\Omega(r^{1/2})\) setup and retained labels; the fixed-order scanner has \(\Omega(r^{2/3})\) optimistic \(B\)-row query work at \(B=\Theta(r^{1/6})\), regardless of compression. No rank, descent, or end-to-end candidate DLP gain is claimed. [pcc:unverified]
