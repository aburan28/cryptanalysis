# Folded pair tables on toy curves with order-three symmetry

In the primary toy cell, the folded split-torus route was
2.57–2.89× faster than the plain route over the four paired panels.
It built 48 pair sums instead of 144 and used four orbit columns
in place of 12 signed columns. The measured gain combines the
smaller table, weighted column elimination and cheaper preparation
of the target walk. The comparison did not isolate each improvement.

Median cold recovery in the primary cell took 29.17 µs for the
folded torus and 28.95 µs for the equally folded random control.
The paired ratios against random were 0.88×, 1.02×, 0.91× and 0.91×.
The generic references took 30.79 µs for negation-map rho, 13.86 µs
for ordinary BSGS and 7.22 µs for orbit BSGS. The folded torus did not
pass the frozen test against folded random IC or any generic reference.
The 6.33 µs median preparation of the folded torus was close to the
complete orbit BSGS call. [Full results](cold-results.md)

For a point pair from orbit representatives $P_i,P_j$, simultaneous
rotation preserves its canonical point class. A single relative
exponent $k$ suffices for pairs of the form $P_i±phi^k P_j$.
Reversing the query normalization reconstructs a signed pair in the
original columns. Elimination then replaces each rotated column
by its representative weighted with the corresponding power of
the checked scalar eigenvalue. Certificate replay evaluates the
original pair equations, checks the folded column cancellation, and
checks the final scalar by multiplication. The six signed rotated
jumps are derived from one public coefficient combination.
[Protocol](PROTOCOL.md)

Both launches completed all 1,536 calls. The repeated launch matched
all public inputs, certificates and non-timing counters byte for byte.
The focused test independently compared pair coverage over all finite
points of the 8011-element subgroup for torus and random bases and
replayed every returned folded witness.

## Replay

The benchmark source commit is `aaa3aedf`. The two launches used
Rust 1.100.1 and CPU 2. Select an available single CPU if needed.

```sh
study=experiments/prime-field-auxiliary-ic/torus-orbit-index-20261206
out=$(mktemp -d)
sha256sum --check "$study/input-source.sha256"
cargo build --release --locked --manifest-path "$study/Cargo.toml" --target-dir "$out/build"
taskset -c 2 "$out/build/release/auxiliary-torus-orbit-index" "$study/seeds.csv" "$out/original"
taskset -c 2 "$out/build/release/auxiliary-torus-orbit-index" "$study/seeds.csv" "$out/replay"
python3 "$study/summarize.py" "$out/original" "$out/replay"
```

The raw archives and closed benchmark records remain local at
`/workspace/torus-ecdlp/torus-orbit-index-20261206`.
Repository registration awaits artifact-store credentials. These are
local toy measurements. [pcc:unverified]
