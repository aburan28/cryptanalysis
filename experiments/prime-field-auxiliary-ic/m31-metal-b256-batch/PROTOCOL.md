# M31 batched Metal factor-base size

Freeze before outcomes. Compare B195 and B256 on the same five public M31
targets, three new walk seeds, 64 lanes, four summands, chunk 16384, 100000
query and 5-second online bounds. Both arms use mode 5: eight consecutive
signed-pair entries per field inverse, the identical exact GPU x hash, and
the same Rust relation collector and elimination. The basis is the first B
liftable abscissae in increasing order on the public curve. B changes the
index, relation probability, rank demand and setup; none of these is held
equal by design. The source and process-start wall/child CPU windows are
otherwise identical. Charge basis generation, pair-index and GPU setup,
relation collection, elimination, certificate replay and process exit.

The source for this comparison is stacked on the frozen batch-inverse PR;
that earlier B195 panel remains untouched. Master seed
`6ff2eb1265144f491d616befba308b02`. Derive children from SHA-256 of
ASCII `m31-metal-b256-batch/v1`, NUL, the 16 raw master bytes, NUL, ASCII
label, taking the first eight bytes big endian with top bit cleared.
`walk/0..2` are `48738553941994745`, `4681010701924941439`,
`3588847579703400779`; `schedule` is `6059097264018866976`.
`random.Random(schedule).shuffle` orders the 15 target/seed blocks and arm
order alternates. Each arm is a fresh Rust process. Compilation and fixed
target loading precede the clock; no OS cache flushing.

The fixed Q0 archived-seed admission enables exact-x and full flag audits
separately for B195 and B256, checking the first GPU round against Rust affine
arithmetic. The two bases need not have matching flags or certificates, but
each answer must pass independent affine multiplication. A failure stops the
timed panel. Retain every failure and timeout without replacement. For the
timed arms, independently check all public answers and require the reported
scalar to match across B195/B256 in each block. Report median paired B195/B256
wall and CPU ratios, wins, absolute medians, query/relations/rank counts and
GPU screen phases. Selection requires at least 1.20 median wall and CPU gain
and 12/15 wins on both metrics. If it passes, freeze a fresh-seed confirmation
before claiming a durable improvement. Compare the selected arm with matched
archived rho as a separate measurement. The local timing result is empirical;
Lean proofs of arithmetic identities do not establish it.
