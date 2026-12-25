# Cubic torus seed rows improve cold toy index calculus

On the preregistered 131071-field curve and order-102 split torus, cubic
seed rows made complete index-calculus recovery 1.20–1.39× faster than
the identical unseeded factor base across the four paired panels. The
speedup against the equally wide random factor base was 1.30–1.44×.
Both comparisons passed the frozen timing rule. The median number of
processed queries fell from 159.5 to 107.5 on the identical base. No
other cell passed the timing rule against either IC control.

The primary cold medians were 248 µs for the seeded method, 304 µs for
the unseeded method, 323 µs for the random base, 73 µs for Pollard rho,
and 27 µs for BSGS. Both generic methods remained ahead in every cell.
Each execution completed all 1,280 calls. A second execution reproduced
all fixtures, scalar answers, certificates and non-timing counters
byte for byte. [Full results](cold-results.md) · [Frozen protocol](PROTOCOL.md)

The split torus is the multiplicative subgroup in the toy field.
Project an orbit of (z), (omega z), (omega^2z) by
(x=z+z^{-1}), where (omega) has order three. The Dickson identity
(x^3-3x=z^3+z^{-3}) means that each of the three abscissas gives
the same ordinate on (y^2=x^3-3x+b). A horizontal chord gives
(P_0+P_1+P_2=O). Repeated abscissas are counted with their tangent
multiplicity. The orbit partition yields seed rows with disjoint
column support. Both torus arms share the one-lift-per-orbit builder.
Only the seeded arm charges construction, checking and ingestion of
the zero-sum rows. The order-102 cell supplies nine independent seed
rows over its 25 columns. The Lean proofs check the Dickson identity,
the shared ordinate equation, the trace sum and independence from
private pivots. The native certificate checker verifies the signed
point equations in the actual curve group. [Lean source](CubicTorus.lean)

## Replay

The pinned source commit is `70010a97`. The two runs used Rust
1.100.1 and CPU 2, with the release executable pinned by SHA-256.
From the repository root, replace CPU 2 with another available CPU
if needed.

```sh
study=experiments/prime-field-auxiliary-ic/torus-cubic-local-20261206
out=$(mktemp -d)
sha256sum --check "$study/input-source.sha256"
cargo build --release --locked --manifest-path "$study/Cargo.toml" --target-dir "$out/build"
taskset -c 2 "$out/build/release/auxiliary-torus-cubic" "$study/seeds.csv" "$out/original"
taskset -c 2 "$out/build/release/auxiliary-torus-cubic" "$study/seeds.csv" "$out/replay"
python3 "$study/summarize.py" "$out/original" "$out/replay"
```

The original and replay archives and closed benchmark records are
preserved locally at `/workspace/torus-ecdlp/torus-cubic-local-20261206`.
Repository registration awaits artifact-store credentials. These are
local toy measurements. [pcc:unverified]
