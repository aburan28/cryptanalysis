# Auxiliary torus index calculus across arities 2–9

The Rust sweep completed on two toy prime-order curves at tower depths 4
and 5. No arity and depth passed the frozen speedup test against a
width-matched random factor base, Pollard rho with negation, or BSGS.
The higher-arity index uses the same group arithmetic and lookup on
both factor bases. The experiment tests the effect of selecting points
from a torus subgroup when the decomposition algorithm is shared.

Each execution ran 6,144 cold calls. The torus arm recovered 1,520 of
1,536 logs and the random arm 1,526 of 1,536. Each generic arm recovered
all 1,536. All unfinished cases reached the query cap, in the
131071-field depth-4 cells at arities 2 and 3. Every recovered scalar
matched the planted evaluator value and group multiplication. Each
successful index-calculus solve also replayed its sparse certificate.
The second execution produced identical fixtures, certificates and
non-timing records.

In the preregistered 131071-field, depth-5, five-summand cell, the first
execution's median cold times in microseconds were 946 for the torus,
952 for random, 73 for rho, and 25 for BSGS. For the paired
random-over-torus comparison, median ratios were 1.17 and 0.88 in
panels A and B, with torus wins on 7 and 5 of 12 targets. The replay
gave paired ratios of 1.15 and 0.74 with 8 and 5 wins. All four
arm-specific median cold times and the completion counts at every
setting are in [the full sweep](cold-results.md).

The half-sum join orders the signed terms and splits each row at a fixed
position. A suffix is admissible when its first signed term is at least
the prefix's last signed term and avoids the opposite sign of that
index. For each suffix sum, storing a witness for each of the two
largest distinct first-term codes preserves coverage under the single
excluded code. A separate Rust correctness test compares the join with
exhaustive signed-coefficient enumeration at every affine point of an
independent field. The join still enumerates half multisets and charges
its setup. This result measures the tested finite-field instances and
solver. A prime-field ECDLP speedup remains unestablished.

## Replay

From the repository root, run the following with Rust 1.100.1 and a
single available CPU. The archived commands used CPU 2.

```sh
study=experiments/prime-field-auxiliary-ic/torus-arity-local-20261206
out=$(mktemp -d)
sha256sum -c "$study/input-source.sha256"
cargo build --release --locked --manifest-path "$study/Cargo.toml" --target-dir "$out/build"
taskset -c 2 "$out/build/release/auxiliary-torus-arity" "$study/seeds.csv" "$out/original"
taskset -c 2 "$out/build/release/auxiliary-torus-arity" "$study/seeds.csv" "$out/second"
python3 "$study/summarize.py" "$out/original" "$out/second"
```

The protocol froze the timing criterion. [Protocol](PROTOCOL.md)

The per-file digests and plot are in this study folder. The compressed
raw data and closed benchmark records are preserved in the local
`/workspace/torus-ecdlp/torus-arity-local-20261206` run directory. Artifact
store credentials were unavailable. The benchmark registration awaits
archival of the raw runs.

This local study carries no independently qualified timing or PCC
verdict. [pcc:unverified]
