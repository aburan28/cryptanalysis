# Frozen protocol: target-conditioned four-pin section pencils

Study `prime-m6-pencil-sampling/1`, frozen before outcome generation. The candidate samples a uniform target `Q` from the full prime-order group, four unordered distinct full points from a coordinate-defined base `B`, and a uniform parameter of the projective pencil of sections in `L(5O+Q)` vanishing at those four points. A hit requires the remaining two zeros to be distinct points of `B`, disjoint from the pins. This is a cold single-target component screen, not a discrete-log solver or speedup claim. [pcc:unverified]

Inputs are the four public ordinary prime-order toy curves `(p,a,b,r,N)` below. Generator is the first even-`y` point of increasing `x` in the low third; `B` is the next `N` such points. The natural target law is uniform over all `r` group points, independent of `B`; the finite full-group sum-incidence formula evaluates it exactly without planting. The coordinate-only operational target is the first finite even-`y` point in the upper half of `x`. The first four base points define the measured pencil. Parameters `t=0..127` and projective infinity are deterministic replay controls. No PRNG, scalar blind, or selection after outcomes is used.

| p | a | b | r | N |
| ---: | ---: | ---: | ---: | ---: |
| 4099 | 3368 | 1303 | 4073 | 20 |
| 65519 | 35217 | 65113 | 65831 | 24 |
| 131071 | 35095 | 108302 | 131009 | 28 |
| 524287 | 45093 | 323012 | 524497 | 30 |

Exact upper bound for one uniform `(Q, four pins, projective parameter)` trial: each six-distinct word gives exactly `C(6,4)=15` pin incidences, so the word-incidence probability is `C(N-4,2)/(r(p+1))`; event probability is no greater when words collide. The asymptotic test is `(operations_per_trial / p_rel) * N_relations` against `r^(1/2)`, with `N_relations=Theta(N)` and `N=Theta(r^(1/6))`. A zero observed hit is censored, never a mathematical failure. The incidence upper bound yields a lower bound on expected cost regardless of zero counts.

Build actual sections as `(A(x)+yB(x))/(x-x_Q)` with `deg A<=3`, `deg B<=2`, and numerator vanishing at `-Q`. Four pin conditions leave a two-dimensional vector space. For each parameter compute `(A^2-(x^3+ax+b)B^2)/(x-x_Q)`, remove the four pinned linear factors, solve the residual quadratic, recover full-point signs, and test distinct base membership. Count setup, all `Fp` M/S/A/I, Legendre/sqrt, rejected cases, and root recovery. Compare with direct five-point completion and the best published IC/rho exponent boundaries; do not infer end-to-end performance from this component screen. Independently verify one ordinary toy rung in Sage, including actual divisor zeros and exceptional degree/sign branches. No positive speed or scaling claim is authorized from these toys.

Sources checked: crypto PR #7886 (`research/semaev_polynomial_row_basis_20261212/REPORT.md`, row-reduced pencil certificates); workspace PR #354 (uninstantiated m6 oracle); cryptanalysis PR #3295 (affine S3 component negative), #3255 (p-adic section negative), #3268 (different L(4O) Vieta pencil). `research-kb` CLI was unavailable (`no executable found`); the lead-atlas local clone was unavailable. [pcc:unverified]
