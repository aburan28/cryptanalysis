# Orbit-normalized partial collisions on toy prime fields

In the primary cell, the table-free partial collector took
30.41 µs cold at the median, compared with 29.96 µs for the
folded index and 30.90 µs for the equally wide random-base
partial collector. Pollard rho took 32.32 µs, ordinary BSGS
13.81 µs, and orbit BSGS 7.81 µs. The primary comparisons
did not pass the frozen threshold.

At the narrower F8191 setting of torus order 21, the
descriptive medians were 24.56 µs for torus partials,
24.27 µs for random partials, 45.71 µs for the folded index,
30.76 µs for rho, and 7.65 µs for orbit BSGS. The four
paired panels cleared the frozen numerical threshold
against the folded torus index at 1.75–1.92× and against
rho at 1.12–1.38×. This was a secondary cell. Both launches
completed all 1,792 cold calls. The public inputs,
certificates and non-timing counters replayed exactly.
[Full results](cold-results.md) · [Frozen protocol](PROTOCOL.md)

Each lane subtracts a fixed signed base anchor before starting
its walk. It then advances the residual directly. Shared
residuals are matched after checked cubic rotation and
negation. Subtracting the two normalized partials yields an
exact pair row, with the rotated anchor columns and adjusted
public coefficients. The ordinary folded-column proof DAG
and certificate replay check recovered scalars. Identical
signed anchor collisions are counted separately and skipped.

An initial one-direction prototype assembled rows but hit
its relation budget without recovering some test targets.
The transverse coefficient invariant is fixed at each
anchor when all jumps come from a single direction. A
folded cancellation then has zero coefficients on both
public points if its jump is nonzero. The tested collector
uses a second independent direction by reusing checked
rotations of the generator. [Scalar invariant proof](SingleDirection.lean)

## Replay

The benchmark source commit is `3a9fc46e`. The launches used
Rust 1.100.1 and CPU 2. Substitute an available single CPU
if needed.

```sh
study=experiments/prime-field-auxiliary-ic/torus-partial-collisions-20261206
out=$(mktemp -d)
sha256sum --check "$study/input-source.sha256"
cargo build --release --locked --manifest-path "$study/Cargo.toml" --target-dir "$out/build"
taskset -c 2 "$out/build/release/auxiliary-torus-partial-collisions" "$study/seeds.csv" "$out/original"
taskset -c 2 "$out/build/release/auxiliary-torus-partial-collisions" "$study/seeds.csv" "$out/replay"
python3 "$study/summarize.py" "$out/original" "$out/replay"
```

The raw archives and closed benchmark records remain local at
`/workspace/torus-ecdlp/torus-partial-collisions-20261206`.
Repository registration awaits artifact-store credentials. These
are local toy measurements. [pcc:unverified]
