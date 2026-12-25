# Cold strong meet-in-the-middle control

Freeze after the known-log B256/rho confirmation and before this panel.
Compare the unchanged B256 known-log solver with a batch-generated BSGS
control and the same archived C++ rho on the five public M31 targets. BSGS
uses `m=46342=ceil(sqrt(n))`, an exact point hash of all `jG`, and 64-lane
batched affine additions for both baby and giant sequences. It verifies the
recovered scalar by public multiplication. Both MITM algorithms build their
tables in each fresh process. This is a calibrated classical algorithmic
control, not a claim that this BSGS implementation is globally optimal.

Master seed `e6d660d03a85f1ba71a955a0530d0718`. Derive children from
SHA-256 of ASCII `m31-knownlog-bsgs/v1`, NUL, 16 raw master bytes, NUL,
ASCII label, first eight bytes big endian with top bit cleared. B256 basis
seeds are `5144460546973054960`, `4000205780899124779`,
`3558417963048252169`; schedule seed `2973064547203708726`.
`random.Random(schedule).shuffle` orders five targets times three repeats,
rotating all three arms. BSGS is deterministic for a fixed target, so its
three arms per target are repetitions, not independent problem samples.
Rho receives the block's numeric seed for its own random walk. Compilation
and fixed target loading precede timing. Charge public rho input writing,
process startup, table/basis generation, all search, scalar verification and
exit. Retain every failed, timed-out or bounded arm without replacement.

Require independent Python affine checks of every answer, every B256
signed-basis payload, and BSGS's `i*m+j` relation. Report absolute and
paired wall/child CPU, wins, table setup, search work and all outliers. The
known-log B256 path establishes a gain over this BSGS control only if all
15 blocks complete, median paired BSGS/B256 wall and CPU ratios are at least
1.20, and B256 wins at least 12/15 on both. A loss against BSGS means the
rho comparison showed a fast classical MITM route, not a novel ECDLP
algorithmic gain. Keep the earlier panel and confirmation unchanged.
