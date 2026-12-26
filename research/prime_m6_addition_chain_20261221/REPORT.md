# Flat-base six-point addition chain: bounded-degree screen

**Verdict:** scoped negative. The full-point affine chain is an exact generic-chart encoding, but degree-3 sparse Macaulay elimination sees neither signed flat-base selection equation. It certifies no relation, despite positive *potential* natural support. This gives no cube-root ECDLP algorithm and no general lower bound on a full-degree implicit solver. [pcc:unverified]

## Mechanism and evidence

The [frozen protocol](PROTOCOL.md) defines 30 variables: twelve input coordinates, eight intermediate coordinates, five slopes and five nonzero-denominator witnesses. Six curve equations and twenty quadratic addition/witness equations encode the generic chain. Each signed factor-base point additionally requires a degree-`N` polynomial `B(x_i)` and the signed interpolation equation `y_i-L(x_i)`, whose actual degree is `N-1` on this panel. The Rust [source](../../suite/examples/prime_m6_addition_chain_gate.rs) constructs the 26 low-degree equations, all their degree-at-most-3 monomial multiples, and computes exact modular sparse row rank, counting Fp multiplication, addition and inversion exponentiation once. Three unit controls pass, including a valid generic chain witness and a deliberately wrong slope. The panel-aligned [raw run](raw-v2.csv) is retained in the [corrected benchmark record](../../benchmarks/records/20261222T0004Z-prime-m6-chain-d3-panel-corrected.json); the [amendment](AMENDMENT-20261222.md) preserves and explains the deviating first run. [pcc:unverified]

| p / r | N | Potential distinct-label `p_rel` | D=3 rows / columns / rank | Fp M / A / inversion M | `deg L` / `deg B` | Dense columns at D=N | Certified relations |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4099 / 4073 | 9 | 0.020623619 | 626 / 5456 / 626 | 2823 / 382 / 9390 | 8 / 9 | 211915132 | 0 |
| 65519 / 65831 | 14 | 0.044447145 | 626 / 5456 / 626 | 2823 / 382 / 18780 | 13 / 14 | 114955808528 | 0 |
| 131071 / 131009 | 15 | 0.037951591 | 626 / 5456 / 626 | 2823 / 382 / 20658 | 14 / 15 | 344867425584 | 0 |
| 524287 / 524497 | 19 | 0.049584650 | 626 / 5456 / 626 | 2823 / 382 / 23162 | 18 / 19 | 18851684897584 | 0 |

The support values are from the exact six-distinct-signed-point set in [PR #3238](https://github.com/isogeny-labs/cryptanalysis/pull/3238); they are paired potential yields, not outputs of this truncated solver. The four curves and their orders were checked in FactorDB again on 2026-12-21 UTC: fids equal 4099, 4073, 65519, 65831, 131071, 131009, 524287 and 524497, all status `P`. The rank calculation's inverse powers are counted once. The table excludes factor-base construction, Horner checks, root recovery, exceptional branches and linear algebra because no decomposition was produced; these would only increase a complete cold cost. [pcc:unverified]

## Cost gate and limits

With `p_verified=0`, the preregistered `(cost_per_trial / p_verified) * (N+1)` is infinite on all four rungs, so the bounded-degree proposal fails before any solver integration. The exact obstruction for this encoding is **selection-generator entry degree `Omega(N)`**: `B` has degree `N`; any polynomial `L` passing through `N` distinct points of `y²=x³+ax+b` has degree at least `ceil(N/2)` for `N>=4`, since the nonzero polynomial `L(x)²-(x³+ax+b)` has all `N` abscissae as roots and degree `2 deg L`. The measured `deg L=N-1` is stronger on these rungs. Thus a fixed `D=3` excludes both selection generators. If `N=Theta(r^(1/6))`, the entry degree grows as `Omega(r^(1/6))`. The displayed dense column counts are `binomial(N+30,30)` for the `B` entry degree and do not lower-bound a sparse F4 implementation. First-fall degree, complete leading ideal, regularity, termination and independently verified roots at full degree remain unmeasured. No held-out log or matched rho run exists for this mechanism, hence no end-to-end performance claim. [pcc:unverified]

The [diagram](REPORT.svg) shows the missing membership entry. The canonical graph sources were checked for this screen and need no update: it discovers no new curve, isogeny, scalar rule or verified ECDLP mechanism. Next experiment: try a sparse full-degree solver on a predeclared tiny panel with exceptional-branch replay and stop on a strict cost/yield gate; keep its output separate from this fixed-degree negative. [pcc:unverified]
