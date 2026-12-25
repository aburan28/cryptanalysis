# Table-free multiplicative-ratio lookup on a toy elliptic curve

The quartic gcd oracle matched the exact pair index's success set for
every finite point of the 8,011-element subgroup at all three tested
base sizes. Every returned signed witness passed point replay. The
complete timing launches each solved all 1,344 calls, with identical
fixtures, certificates and non-timing counters across launches.

At the primary torus order of 42, quartic preparation took 5.56 µs
at the median, compared with 6.41 µs for the folded index. Its median
solve phase took 906.64 µs, compared with 22.49 µs for the index.
Cold medians were 911.97 µs for the quartic, 120.10 µs for direct
scan, 29.58 µs for the folded index, 31.68 µs for the matched random
index, and 7.62 µs for orbit BSGS. The quartic failed each frozen
cold comparison threshold. Median processed queries were close at
159 for the quartic and 156 for both direct scan and folded index.

At order 126, direct scan's descriptive cold median was 119.64 µs
versus 141.40 µs for the folded index. This was a secondary cell.
Orbit BSGS took 7.77 µs there. [Full results](cold-results.md)

The implementation stores coefficients for each unordered ratio
class with a nonempty intersection of the lifted base and its shift.
For each target and ratio, it takes the gcd of the quartic and the
torus membership polynomial using a reduced modular power. A linear
gcd supplies a root directly. A higher-degree gcd is checked against
the lifted columns. Elliptic point addition validates the signs in
either case. This exchanges a target-independent table of orbit
pairs for polynomial reduction and gcd work per probe. The control
that scans affine residuals directly also avoids the pair table.
All torus arms use the same checked orbit projection and walk.
[Protocol](PROTOCOL.md)

## Replay

The benchmark source commit is `47aad84c`. The launches used Rust
1.100.1 and CPU 2. Substitute an available single CPU if needed.

```sh
study=experiments/prime-field-auxiliary-ic/torus-implicit-pairs-20261206
out=$(mktemp -d)
sha256sum --check "$study/input-source.sha256"
cargo build --release --locked --manifest-path "$study/Cargo.toml" --target-dir "$out/build"
taskset -c 2 "$out/build/release/auxiliary-torus-implicit-pairs" "$study/seeds.csv" "$out/original"
taskset -c 2 "$out/build/release/auxiliary-torus-implicit-pairs" "$study/seeds.csv" "$out/replay"
python3 "$study/summarize.py" "$out/original" "$out/replay"
```

The raw archives and closed benchmark records remain local at
`/workspace/torus-ecdlp/torus-implicit-pairs-20261206`.
Repository registration awaits artifact-store credentials. These
are local toy measurements. [pcc:unverified]
