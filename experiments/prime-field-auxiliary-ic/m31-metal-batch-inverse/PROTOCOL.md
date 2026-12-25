# Batched Metal inverses on public M31 solves

Frozen before any timed comparison. Compare the merged paired exact-x Metal
kernel (mode 3) with per-thread groups of four (mode 4) and eight (mode 5)
pair entries. Modes 4 and 5 use the same coarse/fine bitmaps, exact x table,
Rust first-witness collector, relation equations and elimination as mode 3.
The only candidate change is sharing one field inverse across each group of
ordinary denominators, with exceptional entries delegated to the old path.

The correctness admission on public Q0 and archived seed
`2911332506172719186` enables `M31_AUDIT_EXACT_X=1` and
`M31_AUDIT_FLAGS=1` for modes 3, 4, 5. Every first-round flag must agree with
Rust affine arithmetic. Require equal complete certificate digest, ordered
flag digest, scalar, query count, relation count and rank. The separate edge
check covers identity, vertical, tangent and a short final batch. Admission
is excluded from timing. A failure stops the panel.

Time five public targets from `m31-metal-paired-screen/CONFIRM_PROTOCOL.md`
with B195 interval basis, four summands, 64 walk lanes, chunk 16384, 100000
query and 5-second online bounds. Master seed
`f37032414f03056aaf62ec45a0a3d2da`. Derive children with SHA-256 of ASCII
`m31-metal-batch-inverse/v1`, NUL, the 16 raw master bytes, NUL, ASCII label;
take the first eight digest bytes big endian and clear the top bit. The three
walk seeds are `9134502475811484080`, `4961368803054146078` and
`1611696601276038097`; schedule seed is `4442373048793158032`. Python
`random.Random(schedule).shuffle` orders the 15 target/seed blocks. Rotate
the order of all three arms per block. Each arm starts a fresh Rust process;
the wrapper wall and child CPU clocks start before it and end after exit.
This charges process startup, Metal initialization, basis generation, relation
collection, elimination and answer verification. Compilation and fixed input
loading precede timing. Do not flush OS caches.

Keep every arm, timeout and failure. Independently check every reported scalar
by public affine multiplication and all three complete certificate digests in
each block. Report medians of paired mode3/candidate wall and child CPU ratios,
win counts, absolute medians, screen phases, and matched same-target rho
distance separately. Selection requires at least 1.20 median wall and CPU
ratios and at least 12/15 wins on both for a candidate. If both pass, select
the larger median wall ratio; if neither passes, select neither. These local
gates are about an IC implementation comparison, not a complexity theorem.
The existing Lean reverse-product theorem covers the field identity; it does
not establish GPU code refinement or timing.
