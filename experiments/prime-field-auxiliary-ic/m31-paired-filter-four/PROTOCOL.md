# Cold four-summand PairIndex paired-x filter

Compare the merged `PairIndex` CPU path with the same crate compiled with
`M31_PAIRED_FILTER=1`. The candidate applies the existing paired-x batch
addition and exact no-false-negative x bitmap before materializing y. This
is an integration of an existing field kernel into four-summand probing, not
a new decomposition formula. Both arms retain the same pair index, signed
first-witness order, factor base, walk, elimination and public answer check.

Use the five public coordinates in `m31-metal-four-sum/confirm2.py` on
`y²=x³+2x+14` over `p=2147483647`, subgroup order `n=2147505293`, generator
`(1,814455902)`, B195, four summands, 64 walk lanes and 16,384 pair chunk.
Build `m31-metal-four-sum/full.rs` twice against the two crate variants with
the same `rustc -O --edition 2021`; invoke `cpu` in both. The same Swift
library is linked to satisfy the binary's symbols, but neither arm calls
Metal. The source and exact binary hashes go in the manifest.

The master seed is `93b487ab09651039e6d420b315afc827`. For each ASCII
label `walk0`, `walk1`, `walk2`, and `order`, compute SHA-256 of ASCII
`m31-paired-filter/v1`, NUL, 16 master bytes, NUL, ASCII label; take the
first eight bytes big-endian with the high bit cleared. Derived walk seeds
are 8049941987401493471, 4248811806857678601 and 3493992451959027317;
order seed is 8731221683392747787. Shuffle the 15 target/seed-index blocks
with Python `random.Random(order_seed)`, then rotate three arms `control`,
`paired`, `rho` by block index. The original C++ rho source is pinned by its
bytes from `snapshot/comparison/`; it sees the same public target and numeric
walk seed, but its walk algorithm differs. No target scalar is passed.

Before timing, run `control` and `paired` on Q0/seed0 and require equal scalar,
complete certificate digest, queries, relation count, rank and candidate
counters. Compile and run the library's fifteen unit tests under both
compile-time modes. For each timed arm use a fresh process. Start wall and
parent-observed child CPU before process launch (and before rho's public input
write); stop after exit. Include factor-base generation, pair index, relation
collection, elimination, certificate verification and exit. Compilation and
public fixture loading precede timing. Timeout at 12 seconds, retain every
failure, and do not replace arms.

Independent Python affine arithmetic must verify every public scalar and
the three arms' scalar agreement in every block. Report absolute and paired
wall/CPU, all failures and censored arms, setup/online clocks, queries,
relations, rank and certificate digests. The candidate clears a local first
panel only if 15/15 blocks complete, paired control/paired medians are at
least 1.20 for wall and CPU, paired wins at least 12/15 on both, and every
certificate digest matches. A passing result requires a fresh-seed frozen
confirmation before selection. Matched rho is a distance control; no ratios
from separate runs are multiplied.
