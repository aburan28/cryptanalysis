# Independent-seed confirmation of public M31 known-log MITM

Freeze after the first 45-arm panel and before these outcomes. Select B256
by the first panel's prespecified largest median paired wall ratio. Keep
`knownlog.rs`, the public curve/generator, B256, 64-shift bound, exact pair
index, five Q coordinates, archived rho source, fresh-process wall/child CPU
accounting, independent payload replay and the same local gate unchanged.
Do not compare ratios from different panels as if paired. Verify the
`knownlog.rs` SHA-256 is byte-identical to the first panel's manifest before
starting.

Use new master `465e264d9066c2ea0d9d7747b12b6078`. Derive children
from SHA-256 of ASCII `m31-knownlog-confirm/v1`, NUL, 16 raw master bytes,
NUL, ASCII label; take eight bytes big endian and clear the top bit.
`basis/0..2` are `7056118488134724879`, `5458989616951439985`,
`7364044805811546176`; schedule `6798127671886292874`. Shuffle the 15
target/seed blocks with Python `random.Random(schedule)` and alternate arm
order. The rho arm receives the same numeric seed but uses its own walk.
Compilation and fixed target loading precede the clock. Charge public rho
input writing, basis/index construction, all search, verification and exit.
Retain every failure, bounded result and timeout, with no replacement.

The unchanged gate requires all 15 B256 and rho arms to complete, median
paired rho/B256 wall and child CPU ratios at least 2.0, and at least 12/15
wins on each measure. Independently regenerate the basis, replay every
payload and public answer in Python. A passed local panel still needs a
kernel-checked Lean theorem for the payload-to-scalar relation, independent
performance standing, and comparison with stronger meet-in-the-middle
controls before calling the method a general breakthrough.
