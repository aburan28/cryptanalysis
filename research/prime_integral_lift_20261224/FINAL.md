# Family-disjoint cold result

Final families `(10009,22,44,9931)` and `(20011,33,46,20117)` were not examined for integral-point supply before source and development decision commit `e3bc7b8ff9`. Both supplied only **one** canonical integral base point within the frozen height box, versus intended N=10 and 11. Across 32 fresh coordinate-only arbitrary targets each, the lift filter passed zero, and no six-subset could exist. Both plain and negation-canonical rho recovered and verified all 64 logs cold on the identical targets; the candidate used charged plain-rho fallback on every target. No relation rank, factor-base logarithm, sparse linear algebra, descent or ECDLP gain is claimed. [pcc:unverified]

| `(p,a,b,r)` | Actual B/N | Lift passes / 32 | Median plain rho `F_p` ops | Median negation rho `F_p` ops | Median candidate with rho fallback `F_p` ops | Median candidate integer ops |
|---|---:|---:|---:|---:|---:|---:|
| `(10009,22,44,9931)` | 1/10 | 0 | 14,558 | 76,644.5 | 14,570 | 1,957 |
| `(20011,33,46,20117)` | 1/11 | 0 | 16,315.5 | 170,035 | 16,327.5 | 2,631 |

The candidate `F_p` column charges cold base construction, its per-target validity check and rho fallback; the integer column charges rejected base candidates, exact square-root iterations, centered bounds and equality tests. Counted integer operations are reported separately from `F_p` operations and as a unit proxy in raw data, not assumed equal in runtime. Full raw `F_p` A/M/S, `F_r` arithmetic, failed rho restarts and target selection/root work are in GCS. The independent audit verified all 8,618 development rows and 128 final rho logs. Peak final process RSS was 24,772,608 bytes by `/usr/bin/time -l`, below the 128 MiB cap. [pcc:unverified]

FactorDB rechecked 2026-12-24 UTC: final p/r fids `10009,9931,20011,20117`, all status `P`. Exact point counts confirm nonsingular, ordinary, nonanomalous prime-order curves. The toy panel and fixed-family theorem do not rule out other rational-lift mechanisms or establish any exponent for general ECDLP. [pcc:unverified]
