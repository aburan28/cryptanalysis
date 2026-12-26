# 2026-12-24 pair-collision research session

Conductor T-14180; branch `codex/prime-pair-collision-20261224`; PR #3441. First ACTIVE commit `f509568856`; protocol commit `453bbd00fc`; development source and decision `f28922be73` were pushed before final points; final output freeze commit `ade5027439` was pushed before target-log recovery. UTC date rolled to 2026-12-25 during artifact completion. [pcc:unverified]

The explicit 4+2 collision table gave exact development relation probabilities `438/4988` and `912/10068`. Its best optimistic fixed-algorithm cold term is `Omega(r^(4/7))` time and space after tuning B, while the original target remains `O(r^(1/3+o(1)))`. Final holdouts gave three full-point witnesses over 64 natural coordinate-only targets. Both cold rho controls recovered all 64 logs; candidate plus plain-rho fallback was costlier than plain rho alone. Independent audit replayed 512 development rows, all 64 frozen/final rows and 128 recovered logs. The seven raw files and hashes are in `ARTIFACTS.md` on GCS. Five directed tests, byte-identical stage replay, prose lint, artifact policy and research gate were run. [pcc:unverified]

This is a scoped negative, not an end-to-end ECDLP algorithm. The original goal stays open. [pcc:unverified]
