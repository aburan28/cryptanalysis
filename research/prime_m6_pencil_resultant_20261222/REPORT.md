# Factor-base resultant selection on six-summand section pencils

**Decision:** scoped negative for the explicit factorized-resultant selector. It recovers candidate pencil parameters without a full `p+1` scan, but they are the same fifth-point incidences as direct group completion. The missing `N^(1+o(1))` decomposition oracle in [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354) remains open. [pcc:unverified]

## Mechanism and exact cost

The [protocol](PROTOCOL.md) was pushed in commit `3593adf177` before the outcomes. Four pinned full base points leave a projective pencil `f_t` in `L(5O+Q)`. For an unpinned base point `P`, the residual norm `R_t(x(P))` factors into linear forms `f_t(P)f_t(-P)`, up to a parameter-independent nonzero factor. The factor-base resultant `Res_x(R_t,M_B)` therefore factors into `2(N-4)` projective linear forms, including inverse-point x-only candidates. We recovered every parameter, deduplicated proportional forms, evaluated the residual quadratic, recovered full-point signs, and compared the final sixth base point with direct group completion on the same pins and Q. This is distinct from [PR #3297](https://github.com/isogeny-labs/cryptanalysis/pull/3297), which sampled uniform pencil parameters. [pcc:unverified]

For a uniform arbitrary target `Q`, a fixed four-pin set and a distinguished fifth base point, exactly `N-5` other base points can complete the six-word. Hence `p_rel=(N-5)/r`, with no random-independence assumption. There are `C(N,4)(N-4)=Theta(N^5)` fifth-point incidences per target and `Theta(N)` relations are required. At `N=Theta(r^(1/6))`, even one charged field operation per incidence gives `Omega(N^6)=Omega(r)` total cold relation work. Direct fifth-point completion shares that exponent; explicit 3+3 meet-in-the-middle has `Theta(N^3)=Theta(r^(1/2))` setup/space per target and is the stronger structural baseline. Best existing IC and same-target automorphism-aware rho remain stronger end-to-end controls; no cold log was solved here. [pcc:unverified]

| `p`, `r`, `N` | Fifth tests | Distinct parameter hits | Selector Fp ops / fifth test | Direct Fp ops / fifth test | Selector/direct | Diagnostic `N*ops/p_rel/sqrt(r)` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,099; 4,073; 20 | 2,048 | 0 | 695.44 | 29.81 | 23.33 | 59,177 |
| 65,519; 65,831; 24 | 2,560 | 0 | 871.66 | 46.65 | 18.69 | 282,501 |
| 131,071; 131,009; 28 | 3,072 | 0 | 880.14 | 48.88 | 18.01 | 387,822 |
| 524,287; 524,497; 30 | 3,328 | 0 | 923.19 | 52.96 | 17.43 | 802,317 |

The last column multiplies measured fixed-target per-fifth work by the exact global natural-target probability; it is a diagnostic, not a measured end-to-end cost. Zero fixed-target hits are censored. The 128 lexicographic four-pin sets on each rung are not a random sample; no slope is fitted. The base sizes exceed the asymptotic `r^(1/6)` scale and favor hits. The exact `Omega(r)` bound does not rely on this toy panel. [pcc:unverified]

## Operations, exceptions and replay

`harness.py` materializes the factorized resultant through two signed linear forms per unpinned base point, solves each projective root, and deduplicates parameter values. Its counters include coordinate-base and target scans, Legendre/square roots, five-equation section kernels, polynomial and quotient work, parameter inversions, failed residual roots, full-point signs, and direct group additions. Exponentiation is already in M/S, so I/Legendre/sqrt event counters are not added again. The factorized resultant retains `O(N)` field elements; Python peak RSS was 18.35–19.02 MB. This is not a full solver memory measurement. Relation-matrix storage, sparse linear algebra, target descent and verification would add nonnegative cost. [pcc:unverified]

The four rungs produced 13, 1, 1, and 2 duplicate signed linear-form roots respectively; the first has one projective-infinity candidate and one leading-degree drop. No identically vanishing unpinned linear form occurred. Every resultant-arm hit count matched the paired direct arm. The separate planted six-word control succeeded on all four rungs, solely checking algebraic correctness. [Independent Sage 10.9 replay](independent_sage.sage) verified the first full rung: exact curve order and ordinary trace, 128 section kernels, 4,083 distinct projective candidate parameters, all residual roots/signs, 13 proportional-form collisions, infinity and degree drop, direct-arm parity, and the planted control. The first serialization-only Sage attempt failed after the mathematical assertions; the corrected replay passed. [pcc:unverified]

The test does not establish an exact Macaulay leading ideal, natural end-to-end rank, arbitrary-target held-out logs, or growing-size security behavior. Prime-order panel curves have no nontrivial rational 2-torsion; other exceptional geometries require separate tests for any positive algorithm. The [negative-results ledger](NEGATIVE_RESULTS.md) states the precise obstruction and an exit criterion. The shared `research-kb` executable and local lead-atlas checkout were unavailable, so novelty is unverified; no canonical curve/isogeny graph source changed. [pcc:unverified]

![Cost of explicit factor-base resultant selection relative to direct completion](cost_gap.svg)

Reproduce: `python3 research/prime_m6_pencil_resultant_20261222/harness.py`; `sage research/prime_m6_pencil_resultant_20261222/independent_sage.sage`. Raw rows and run checks are in `results.jsonl`, `sage_audit.json`, the benchmark record and session log. [pcc:unverified]
