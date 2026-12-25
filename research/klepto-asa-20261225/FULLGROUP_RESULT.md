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

## Algebraic image and ideal sampler law

The new fixed edge test passed, bringing the targeted release suite to
`4/4`. It checked that `-1/2` and `A^2-4` are nonsquares in the field,
that representative zero maps to `(0,0)`, that the highest canonical
representative round-trips, and that the first out-of-range value is
rejected. FactorDB returned `P` on 2026-12-25 for field modulus
[fid 1100000000294462680](https://factordb.com/index.php?id=1100000000294462680)
and subgroup order
[fid 1100000001059905418](https://factordb.com/index.php?id=1100000001059905418).
These checks support, but do not independently certify, the following map
argument `[pcc:unverified]`.

Let `R=(p+1)/2=2^254-9` and `f(x)=x^3+A*x^2+x`. For nonzero canonical
`r<R`, put `w=-A/(1+2r^2)`. The nonsquare `-1/2` makes the denominator
nonzero; the nonsquare discriminant `A^2-4` excludes extra rational
2-torsion abscissae, so `f(w)` is nonzero. If `f(w)` is square, the direct
map selects `u=w` and the negative of the canonical square root; the
inverse's upper-half ordinate branch returns `-(u+A)/(2u)=r^2`. Otherwise
the direct map selects `u=-w-A`; the identity
`f(-w-A)=2r^2*f(w)` and nonsquareness of `2` make this branch square, and
the lower-half ordinate inverse returns `-u/(2(u+A))=r^2`. The canonical
root of `r^2` is `r`. The zero representative is handled separately. Hence
`inverse(direct(r))=r` for every canonical `r` under these field facts; the
implementation's reverse check admits no point outside the direct image.
This is an algebraic proof sketch, not a Lean or independent-verifier
certificate `[pcc:unverified]`.

If `e` is exactly uniform in `Z_l` and `T` exactly uniform in the cyclic
eight-torsion subgroup, then `[e]G+T` is uniform over the full group of
order `8l` specified for Curve25519 in [RFC 7748](https://www.rfc-editor.org/rfc/rfc7748).
With the image bijection above, inverse rejection accepts with
probability `R/(8l)` and yields a uniform representative. The model means
are `8l/R` full-group point attempts and `2^256/R` 253-bit scalar draws per
accepted representative, since a scalar draw accepts with probability
`l/2^253`. An independent two-bit pad makes `4R=2^256-36` equally likely
byte strings, with exact TV `36/2^256` from uniform 256-bit strings. These
are distribution and count identities under uniform RNG bytes, **not**
measured timing or proven DH key secrecy after conditioning. The four-case
panel's observed means `3` point attempts and `4.5` scalar draws are merely
fixed-seed controls `[pcc:unverified]`.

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

## Cross-language map fixture, 2026-12-25T15:48:31Z

The [frozen extension](FULLGROUP_CONTROL.md) was pushed at `5e4b7b76f2`
before computing its reference digest. The Python reference source was
committed at `737f3edbf3` and has SHA-256
`ebd5e6fab68c923b3e75ebe49dfc06742cccdb9343471eb37f9906f809fcee28`.
It evaluated the three specified edge representatives and 128 hash-derived
representatives: 131 direct/inverse round-trips, 128 hash counters, zero
out-of-range rejections. Its ordered little-endian `(r,x,y)` transcript hash
was `7e5e965faeefe1ca1af4fcb5e1f08a26405bb3c5ae56f6e65ef8ef52a77b3dbf`.
The Rust test source containing that expected digest was pushed at
`26b8f53f50` before its first execution; its SHA-256 is
`1d05c42262e5e08a0f67953c7524410b11e77d9d54fe04e5bf79c3f4d162e9e6`.
The checkpoint gate passed, the targeted release digest test passed, and
the complete targeted `klepto_asa` release panel passed `5/5`. The four
sampler tuples remained unchanged `[pcc:unverified]`.

This is a deterministic differential correctness control between two
self-authored implementations and a previously vector-checked Python map.
It narrows implementation-conformance risk on these 131 representatives but
is neither an exhaustive field proof nor an independent PCC verdict. It
does not measure the sampler's output distribution, side channels, or a
signer-level transcript `[pcc:unverified]`.
