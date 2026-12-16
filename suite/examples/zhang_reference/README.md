# Zhang elliptic-net reference

This example implements an exhaustive reference for the weight and search
steps in the December 15 sphere-sum paper. It is intended for checking
inputs to a future accelerated evaluator. [pcc:unverified]

From `suite/` run the following commands.

```sh
exp build -- cargo test --locked --release --example zhang_reference
exp build -- cargo build --locked --release --example zhang_reference
target/release/examples/zhang_reference
target/release/examples/zhang_reference 47 5 8 0 14 26 18
```

The coordinate arguments are `P A B PX PY QX QY [M]`, with the curve
given by `y² = x³ + A*x + B` over the prime field of order `P`.
Without `M` the example counts points by enumeration and solves the
primary components before combining their results. The default limit is
`P <= 2048`. With `M` the caller supplies an odd annihilator coprime
to the characteristic. The example prints the base order and the least
logarithm, or reports that the target is outside the subgroup. The three
Certicom checks use constructed relations on the exact challenge fields.
[pcc:unverified]

The example also checks the Tate coordinate lift, signed theta terms,
common shell weights, interpolation, signed CRT, and scalar-node
arithmetic. Gaussian controls include small numerical doubling and
recursion fixtures and independent rational enclosures. The Rust search
currently evaluates sphere sums by exhaustive enumeration. Connecting
the analytic components to that search, with certified precision at
every node, remains open. [pcc:unverified]

The connected analytic control uses a damped Fourier filter and
certified Gaussian recursion for the shell z² = 1. It checks the
enclosure against the known value √2. It can take several minutes in
release mode. [pcc:unverified]

```sh
exp compute -- target/release/examples/zhang_reference --analytic-shell
```

Sources are the
[December 15 preprint](https://github.com/kzoacn/math/tree/c2c6968e5acc5d9d74a7b25863c8f4e8d6e1413d/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026)
and the
[December 16 Lean repository](https://github.com/kzoacn/math/tree/2497f9b/lean/ec-dlog-lean).
The latter uses its own summation scheme and publishes the F47 weight
fixture shared by the reference. [pcc:unverified]
