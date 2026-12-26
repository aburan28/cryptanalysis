# Prime-field single-relation cover/Prym findings

**Status: exploratory, [pcc:unverified].** This independent Rust CLI runs on
small, certified prime-field elliptic-curve fixtures. It supplies neither a
general `O(p^(1/3))` ECDLP solver nor a near-linear algebraic pair reporter.
The target scalar used by several commands is planted, so those commands are
diagnostics and cannot be treated as coordinate-input ECDLP evaluations.

## Reproduce

From this directory, run:

```sh
cargo test --release
cargo run --release -- relation-budget --field-p 10009 --selected-points 676
cargo run --release -- cover-fiber-genus --field-p 10009
cargo run --release -- isogeny-row-coefficient-rank --length 64 --seed 20261206 --filter-index 3
```

The seed `20261206` fixes the local xorshift64 stream. The relation budget is
deterministic. The fixture has `p=10009` and prime curve order `q=10099`.
`README.md` documents the remaining commands, work counters, assumptions, and
limits. The code uses no external Rust crates.

## Findings and boundaries

1. **Explicit relation budget.** In the model of independent uniform explicit
   pair-sum queries on each side, with `s` accepted points among `q` and `t`
   queries per side, the expected filtered cross matches are `t²s/q²`.
   First-moment/Markov gives `Pr[at least one] <= min(1,t²s/q²)`. The CLI now
   computes the smallest integer `t` with `t²s >= q²` using integer arithmetic;
   on this fixture, `s=676` gives `t=389`. With `t=22` the expectation is
   `0.003208007`; enumerating all `22²=484` pair sums per side raises it to
   `1.552675409`. These are an explicit-query model calculation, **not** a
   lower bound for a cross-cell algebraic reporter. [pcc:unverified]

2. **Cover/Prym geometry does not yet locate relations.** The bielliptic
   double cover and its Prym give exact maps and extra predicates. Fiber
   products of more cover factors quickly increase genus (the local K4,
   K5, K8, K11 fixtures have genera `65,209,4353,68609`). The current
   filter construction scans the whole finite field; no indexed preimage or
   target-dependent near-linear reporter follows. [pcc:unverified]

3. **Weighted pullbacks have a compact single-pair expression, but expanded
   row coefficients grow.** For a degree-`d` pullback, the weighted addition
   section `H(P,Q)=D^d F(N/D)` lies in `L(4d O)` as a function of `P`.
   Conditional on the sections `H(·,Q)` spanning that space and `n<p`, the
   `T^(n-k)` coefficient of `prod_j(T-H(P,Q_j))`, as the right list varies,
   spans `L(4dk O)`. The code certifies the premise for eleven fixed toy
   pullbacks and measures the corresponding rank saturation. This obstructs a
   universally smaller **linear coefficient expansion** on those fixtures;
   it says nothing about a compact nonlinear product circuit or fast gcd/root
   reporting. [pcc:unverified]

## Next falsifiable lead

Implement a coordinate-input `Report_T(A,B,Q)` on arbitrary indexed point
lists that returns every qualifying pair with signed labels. Test a common
translation of one list and arbitrary coordinate-only target points. Charge
setup, misses, pair work, root extraction, and verification. The needed
breakthrough is a reporter whose work is near `n + h` for `h` outputs under
the actual cover/Prym predicate; the current row-product and direct checks
still materialize quadratic pair information. Compare on every nonzero target
of a finite control curve against same-target Pollard rho before asserting an
ECDLP improvement. This is a proposed experiment, not an achieved bound.

## Validation and evidence gap

On 2026-12-23, `cargo test --release` passed all six tests after the integer
threshold change. These are producer tests. There is no PCC ledger claim,
independent signature, matched-rho control panel, or end-to-end cube-root
work bound. In particular, relation supply, linear algebra, target descent,
and verification cannot be omitted from a complexity claim.
