# Root-free joint two-root test on six-summand section pencils

**Decision:** scoped negative for uniform or target-independent four-pin selection. A fraction-free quotient-Horner gcd tests both residual roots together without enumerating fifth points, but the pinset hit density alone imposes `Omega(r^(5/6))` cold relation work at the fixed six-summand scale. The explicit near-linear decomposition oracle of [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354) remains open. [pcc:unverified]

## Mechanism and natural law

The [protocol](PROTOCOL.md) was pushed at commit `a2e2e812a8` before outcomes. For a target-conditioned four-pin pencil, write its residual quadratic as `R_t(X)=a(t)X²+b(t)X+c(t)` and the unpinned abscissa polynomial as `M_B(X)`. The exact fraction-free recurrence in the protocol computes `U,V,D` so that `M_B mod R_t=(U X+V)/D` whenever `a(t) != 0`. The gcd of `U,V`, after stripping factors shared with `a`, gives finite x-only *joint two-root* parameters. Leading-degree drops and projective infinity are evaluated separately. Every candidate then undergoes actual quadratic root recovery and full-point sign/base checks. This differs from [PR #3298](https://github.com/isogeny-labs/cryptanalysis/pull/3298), which enumerates fifth-point linear-form roots. [pcc:unverified]

For each fixed unordered four-pin set, every unordered pair of the remaining `N-4` full base points determines one target `Q`. Under uniform arbitrary `Q`, the expected number of completions is exactly `C(N-4,2)/r`, and the probability of *at least one* completion is bounded above by it. The harness independently enumerates all pair-sum support points for each measured pinset, so its event probability is exact even when pair sums collide. At `N=Theta(r^(1/6))`, a perfect one-operation pinset test still requires `Omega(r^(5/6))` operations for `Theta(N)` relations. This is a method-specific density bound, not a general lower bound on ECDLP or adaptive selection. [pcc:unverified]

| `p`, `r`, `N` | Exact mean event `p_rel` | Gcd Fp ops/pinset | Direct Fp ops/pinset | X-only roots / full hits | Optimistic `N*ops/p_upper/sqrt(r)` |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4,099; 4,073; 20 | 0.0292782 | 13,371 | 477 | 3 / 0 | 142,223 |
| 65,519; 65,831; 24 | 0.00288618 | 20,607.69 | 933 | 1 / 0 | 667,886 |
| 131,071; 131,009; 28 | 0.00210673 | 28,767.31 | 1,173 | 1 / 0 | 1,056,328 |
| 524,287; 524,497; 30 | 0.000619641 | 33,534.31 | 1,377 | 0 / 0 | 2,241,810 |

The final column uses measured fixed-target Fp work and the *upper bound* `p_upper=C(N-4,2)/r`, making it optimistic; it is a diagnostic rather than end-to-end timing. Fixed-target zero hits are censored. The 32 lexicographic pinsets are a deterministic component panel, not independent replicates, and the toy `N` values exceed `r^(1/6)`. No exponent is fitted to four toy sizes. The paired direct group-completion arm is 22–28 times cheaper on counted operations. Explicit 3+3 meet-in-the-middle, best existing IC and same-target automorphism-aware rho remain stronger attack controls; no cold log recovery is claimed. [pcc:unverified]

## Accounting and independent replay

The harness counts coordinate-base/target scanning, Legendre and square-root work, five-equation section kernels, three residual-polynomial evaluations, factor-base polynomial construction, every coefficient M/S/A/I in quotient-Horner and Euclidean gcd, leading-factor stripping, linear/quadratic root recovery, rejected x-only candidates, exceptional leading drops, projective infinity, full-point signs, direct group completion and verification. Inversion and square-root exponentiations are already counted in M/S; I/Legendre/sqrt are event columns and are not added again. Raw rows record setup and recovery separately. A factorized or dense `U,V,D` representation uses `O(N)` field elements; the measured largest-row peak field-element count was 227 and Python process RSS was at most 19,415,040 bytes. A full relation matrix was not built. [pcc:unverified]

The first rung produced 3 finite gcd roots that failed full-point sign checks; the next two produced one each, and the last produced none. All fixed-target direct and gcd arms agreed. The first attempt on a planted six-point section exposed a raw gcd factor from `a(t)=0`; the charged implementation now strips that factor and separately tests the degree drop. Four planted controls passed, kept outside the natural panel. [Independent Sage replay](independent_sage.sage) checked all 32 first-rung section kernels, residual quadratic coefficient polynomials, fraction-free quotient identities, raw and stripped gcds, roots, signs, exact pair-sum support, direct parity and planted control. Its first-rung support sum was 3,816, exactly matching the producer rows. [pcc:unverified]

This is a natural-mechanism negative, not a full solver. No Macaulay leading ideal/rank, target descent, held-out cold logs, matched rho run or growing-size security statement is provided. The [negative-results ledger](NEGATIVE_RESULTS.md) states the precise failure term and exit criterion. Source checks include [crypto PR #7886](https://github.com/isogeny-labs/crypto/pull/7886), [cryptanalysis PR #3297](https://github.com/isogeny-labs/cryptanalysis/pull/3297), [PR #3298](https://github.com/isogeny-labs/cryptanalysis/pull/3298), and [the prime-field index-calculus discussion in 2017/1262](https://opencryptology.org/2017/1262/text). Shared `research-kb` and the local lead-atlas checkout were unavailable, so novelty is unverified. No canonical curve/isogeny graph edge changed. [pcc:unverified]

![Cold joint-root gcd cost relative to direct completion](cost_gap.svg)

Reproduce: `python3 research/prime_m6_pencil_gcd_20261222/harness.py`; `sage research/prime_m6_pencil_gcd_20261222/independent_sage.sage`. Raw rows, Sage audit, benchmark record and session log are committed. [pcc:unverified]
