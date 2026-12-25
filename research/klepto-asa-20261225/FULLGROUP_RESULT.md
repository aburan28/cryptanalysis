# Full-group Elligator fixed controls: scoped result

The [frozen protocol](FULLGROUP_CONTROL.md) and Rust source were pushed at
`2c3194899b` before the first test. The prospective sampler extension was
pushed at `3f4fc65d1c` before its first run; the dated rejection-ledger
amendment was pushed at `7aa7335759` before replay. The source uses the
repository's BigUint Curve25519 field backend, `rand` 0.8.8 `StdRng`, and
`rustc 1.93.1`. Every result below is a synthetic correctness control
`[pcc:unverified]`.

## Observed controls

`CARGO_HOME=/tmp/klepto_asa_cargo_home CARGO_TARGET_DIR=/Users/adamburan/cryptanalysis/suite/target cargo test --release --lib klepto_asa -- --nocapture`
passed three targeted tests. One published Elligator2 direct/inverse vector
matched. For the fixed `e=1..3`, eight-torsion-index panel, all 24 DH
equalities and all available inverse/direct round-trips passed; the test
required both invertible and noninvertible points. It also checked `[l]G=O`,
exact order-eight torsion, the scalar-41 noncancellation control, infinity
rejection, and the `(0,0)` exceptional representative `[pcc:unverified]`.

The four accepted sampler cases used the frozen 32-byte seed. The first run
printed inverse-point attempt counts `1, 2, 7, 2`. The amended replay
preserved that sequence exactly and recorded all scalar draw counts and
retained torsion indices:

| Case | Point attempts | Scalar draws | Retained torsion index |
| ---: | ---: | ---: | ---: |
| 0 | 1 | 1 | 2 |
| 1 | 2 | 2 | 4 |
| 2 | 7 | 11 | 0 |
| 3 | 2 | 4 | 5 |

Thus this fixed panel made 12 full-group point attempts and 18 scalar draws
for four accepted representatives. The test checked inversion round-trip,
prime-subgroup membership exactly for torsion index zero, and DH equality
on each accepted case. These are a deterministic replay, not four
independent replicates or an inverse-acceptance estimate `[pcc:unverified]`.

## Evidence boundary

Uniform `e` modulo `l` and uniform eight-torsion `T` make `[e]G+T` uniform
over the full group by counting. If the Elligator direct/inverse algorithms
form a bijection between all canonical representatives and their image, then
rejection from that uniform group yields uniform retained representatives.
The fixed tests do **not** establish that global image/bijection condition,
a measured output-law TV, key secrecy after conditioning, constant-time
behavior, or signature-only delivery of the representative. The prior
clamped-X25519 subgroup fingerprint was a detector for a different point
source; these four cases are too small to estimate any detector advantage.
The next gate is exhaustive exceptional-branch verification plus an
independent direct/inverse proof or verifier, followed by a preregistered
raw-custodied distribution comparison when S3 artifact storage is available
`[pcc:unverified]`.

## Build and CLI replay

The release `ca-icx` build passed. After the one-line Clippy cleanup in the
new module, the targeted release tests again passed `3/3` with the same four
tuples above. The committed CLI example, run with
`cargo run --release --example klepto_fullgroup_control`, printed those
four tuples byte-for-byte. It is another replay of the same seed, not an
independent sample `[pcc:unverified]`.

The required strict command
`cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`
failed with 31 diagnostics outside `cryptanalysis/klepto_asa` on the final
source. An earlier run had 32, including one `is_multiple_of` suggestion in
the new module; that line was corrected before the final Clippy run. The
remaining diagnostics include existing code in `highgenus` and `isogeny`.
This is a repository-wide gate failure, so the draft PR is not ready for
review even though these targeted controls pass `[pcc:unverified]`.
