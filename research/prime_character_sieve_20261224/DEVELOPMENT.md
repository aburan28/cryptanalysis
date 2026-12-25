# Development decision: coordinate-character sieve

Frozen 2026-12-24 UTC after protocol commit `423ca8b91a`. This is a **dominated mechanism**, toy-only, with no ECDLP exponent inference. The `χ(x)=+1` base made every six-subset character product `+1`; the target-coordinate filter retained roughly half of both actual relations and unrelated points. These are exact full-point censuses, not planted targets or an attack solver. [pcc:unverified]

| `(p,a,b,r)` | `N` | Eligible | True six-sums | Passed | Useful | True retention | Mean charged character `F_p` A+M+S | Optimistic screen floor for `N` rows |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(1201,4,13,1213)` | 7 | 1,198 | 7 | 580 | 3 | 3/7 | 13 | 37,118.33 |
| `(2503,4,14,2477)` | 8 | 2,460 | 27 | 1,256 | 11 | 11/27 | 16 | 29,619.45 |
| `(5003,5,15,4973)` | 9 | 4,954 | 84 | 2,430 | 43 | 43/84 | 17 | 19,141.02 |

The screen floor is cold factor-base setup plus `N·mean_character_ops/p_useful`; it gives verified witness recovery, rank, linear algebra and target descent for free. It is therefore not a decomposition-oracle cost. One concrete missed relation on the first curve is `R=(330,871)`, from base indices `(0,1,2,3,4,6)`, with `χ(R)=-1` although each base point has sign `+1`. The first false pass there is `R=(19,594)`. Every true support witness was re-added as a full point with six distinct base indices. Raw coordinates and charged operations are retained in GCS evidence. [pcc:unverified]

The mathematical obstruction is exact: any group homomorphism from the odd prime-order subgroup to `{±1}` has trivial image, whereas this coordinate character takes both signs. Thus the surrogate cannot preserve six-sum membership by multiplicativity. In the explicitly charged three-plus-three match fallback, a target trial takes `Θ(N³)` candidate group work after `Θ(N³)` table setup and storage. At optimistic constant six-sum density and `N=Θ(r^{1/6})` rows, the term is `Θ(N⁴)=Θ(r^{2/3})` total cold work before sparse linear algebra or target descent. This is a bound for the specified fallback, not a universal decomposition lower bound. The measured retained relation density is `57/8612`; the pass density is `4266/8612`, so passing loses about half the true relations while halving candidate match work. Its full cost and held-out logs are reserved for the family-disjoint final stage. [pcc:unverified]

FactorDB recheck 2026-12-24 UTC: fids `1201,1213,2503,2477,5003,4973` all have status `P`. The harness counted each full curve order as r, checked nonsingularity and `r≠p`, and used nonzero a and b, so these are ordinary, nonanomalous, nonspecial prime-field curves. [pcc:unverified]
