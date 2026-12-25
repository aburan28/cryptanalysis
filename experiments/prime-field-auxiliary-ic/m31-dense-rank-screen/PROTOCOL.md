# Cold M31 dense pair-index size screen

The lead is to raise the factor-base width so the signed pair table produces
more four-summand relations per target residual and the sparse relation graph
reaches rank with fewer walk queries. This is a generic density trade-off;
any speed claim must charge the enlarged index and elimination.

Use the public target `(1767503692,244402461)` on
`y²=x³+2x+14` over `p=2147483647`, generator `(1,814455902)`, order
`2147505293`. For widths `195,384,512,768,1024`, select the first `B`
liftable x values exactly as in the prior M31 full panels. Use three seeds
derived as the first eight bytes, big endian, of SHA-256 of
`m31-dense-rank/v1:<replicate>` for replicates 0..2. Compare each width on
the same target and seed. Build with `M31_PAIRED_FILTER=1`, Rust `-O`, and
64 walk lanes. Bound each solver to 100,000 queries and 12 seconds soft
duration, each fresh process to 18 seconds. No retries or replacement.

Charge process start, basis generation, pair-index construction, relation
collection, elimination, complete certificate replay, output parsing and
exit to wall and child CPU. Compilation is outside timing. Preserve all
outcomes, including timeouts and exhausted searches. Independently check
each returned scalar by affine Python multiplication. Record peak memory in
one separately labelled diagnostic if the screen identifies a promising
width. This one-target screen cannot establish broad performance or a rho
crossover. Falsify the lead locally if no larger width beats B195 in both
median charged wall and CPU time with all three verified solves.
