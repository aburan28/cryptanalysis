# Implicit displacement relation screen — 2026-12-25 UTC

- Task T-14183; branch `codex/prime-implicit-displacement-20261225`; PR #3443; model GPT-6 Codex. Run hash and thinking-level metadata were unavailable and are not inferred. [pcc:unverified]
- Froze an implicit rational moment of the elliptic pair kernel before the final families. Development microbench failed the required relation-cost gate, so no candidate DLP solver was built. [pcc:unverified]
- Final microbench used two new ordinary prime-field curve families, counted setup and trial Fp operations, checked exact six-label support, and matched sixteen coordinate-only targets to cold plain and negation-aware rho recoveries. Independent replay checked all logs and seven witnesses. [pcc:unverified]
- Scoped negative: the exact fallback scans \(\Theta(B^4)\) cells on misses, causing \(\Omega(r^{5/6})\) optimistic relation-stage cost at \(B=c r^{1/6}\), \(c<720^{1/6}\). No rank, descent, general attack, or asymptotic exponent improvement is claimed. [pcc:unverified]
- Raw development, final, rho, and audit JSON are stored in GCS with byte-verified SHA-256 keys; see `research/prime_implicit_displacement_20261225/ARTIFACTS.md`. [pcc:unverified]
