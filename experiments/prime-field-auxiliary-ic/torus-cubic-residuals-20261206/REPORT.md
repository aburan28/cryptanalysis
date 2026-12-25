# Cubic-orbit residual batching on toy fields

At the primary setting, the cubic-orbit routine was 1.20–1.24× faster
cold than the ordinary signed-addition batch on the same seeded base.
It passed the frozen test against the width-matched random base at
1.22–1.36×. Against the stronger generic paired-x routine on the same
seeded base, the four cold ratios were 0.97×, 0.99×, 1.02× and 0.98×.
That comparison failed the threshold. The prepared decomposition scan
was 1.39–1.41× faster than ordinary addition and 0.98× relative to
paired-x in all four rounded panels. These scan timings exclude setup.

In the primary cold cell, the median was 216 µs for cubic orbits,
211 µs for paired x, 265 µs for ordinary addition, 284 µs for width-matched
random IC using paired x, 75 µs for Pollard rho, and 28 µs for BSGS. Cubic-orbit preparation
alone took 24.31 µs at the median, close to the full BSGS call.
All 1,536 cold calls completed in each execution. All three torus arms
returned identical cold certificates and identical witnesses across the
8,192 prepared-scan points. The second launch replayed the point inputs,
witnesses, non-timing counters and certificates byte for byte.
[Full results](cold-results.md) · [Frozen protocol](PROTOCOL.md)

For target $(u,v)$ and horizontal orbit $(x_i,y)$, the roots
$x_0,x_1,x_2$ satisfy
$$
(u-x_0)(u-x_1)(u-x_2)=v^2-y^2.
$$
The orbit plan validates this identity's hypotheses and requires its
triples to partition the complete factor base. It uses one denominator
per orbit for a Montgomery inversion batch and reuses its inverse for
both signs and all three residuals. Singular denominators use exact
ordinary additions. This handles repeated tangent roots and equality
of a target's abscissa with a base column. The ordinary and accelerated
routes retain pair-witness lookup order and group replay.

## Replay

The source benchmark commit is `86ee584b`. The launches used Rust
1.100.1 and CPU 2. Plug in an available single CPU if needed.

```sh
study=experiments/prime-field-auxiliary-ic/torus-cubic-residuals-20261206
out=$(mktemp -d)
sha256sum --check "$study/input-source.sha256"
cargo build --release --locked --manifest-path "$study/Cargo.toml" --target-dir "$out/build"
taskset -c 2 "$out/build/release/auxiliary-torus-residuals" "$study/seeds.csv" "$out/original"
taskset -c 2 "$out/build/release/auxiliary-torus-residuals" "$study/seeds.csv" "$out/replay"
python3 "$study/summarize.py" "$out/original" "$out/replay"
```

The original and replay archives and closed benchmark records are
preserved locally at
`/workspace/torus-ecdlp/torus-cubic-residuals-20261206`.
Repository registration awaits artifact-store credentials. These are
local toy measurements. [pcc:unverified]
