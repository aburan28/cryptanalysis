# Deterministic full-group Elligator correctness control

This is a synthetic fixed-input unit control for the prior-art full-group
transport route described in [RESULT.md](RESULT.md). It is not a retained
randomized benchmark, an output-law measurement, a signer implementation, or
a SETUP claim `[pcc:unverified]`.

## Inputs frozen before the first test

- Rust evaluator: `suite/src/cryptanalysis/klepto_asa/mod.rs`, using the
  repository's existing `ecc::curve25519` field backend. No random stream is
  used in these controls.
- Published Curve25519 Elligator2 direct/inverse vector: the first nonzero
  triple in the direct vector file at [elligator.org](https://elligator.org/vectors/),
  whose complete fetched bytes had SHA-256
  `72f62921dda03063b6af551430da7252685f05f1e2f59030910b048e0d627c81`.
  The vector's exact representative and point bytes are embedded in the Rust
  test; the external file is not required at test time.
- Fixed control panel: subgroup scalar `e` in `{1,2,3}`, torsion index in
  `{0,...,7}`, holder scalar `40`. The expected outcome is DH equality on all
  24 cases, inverse/direct round-trip wherever inversion succeeds, at least
  one accepted and one rejected point, plus `[l]G=O` and exact order-eight
  torsion. Scalar `41` with nonzero torsion is a deliberate negative control.
- Exceptional controls: infinity fails inversion, while `(0,0)` maps to
  representative zero. Other exceptional branches remain outside this first
  fixed panel and cannot be inferred from it.

## Decision rule and boundary

Any failed assertion falsifies this Rust control. Passing only validates
these fixed arithmetic cases and the one published vector. Uniformity of
`E=[e]G+T` when `e` and `T` are sampled uniformly is a group-counting
identity, conditional on the stated Curve25519 group decomposition; the
fixed panel does not sample that distribution. The inverse-image bijection
and scalar sampler require separate verification before claiming the
`36/2^256` byte-law distance for a working transport. Signer-only framing,
timing, key secrecy, and S3-backed benchmark custody remain open
`[pcc:unverified]`.

## Prospective sampler extension (frozen before its first run)

Use `rand` 0.8.8 `StdRng` initialized from the exact 32-byte seed
`4242424242424242424242424242424242424242424242424242424242424242`.
For each scalar draw, take 32 little-endian bytes, clear the high three bits,
and reject integers at least `l`. Draw one more byte and take its low three
bits for the torsion index. Reject full-group points without an Elligator
inverse and continue with the same stream. Run four accepted cases, checking
inverse/direct round-trip, `l`-subgroup membership exactly when torsion index
is zero, and DH equality for holder scalar `40`. Retain all rejection counts;
these four deterministic cases are correctness controls, not a sample for
uniformity or timing inference. The exact Cargo.lock revision and source
commit precede the run. No independent replicate or population claim follows
from this extension `[pcc:unverified]`.

## Ledger amendment, 2026-12-25T14:59:29Z

The first sampler run passed all three Rust tests and printed inverse-point
attempt counts `1, 2, 7, 2`. It did not print the number of scalar rejection
draws or torsion indices, although the protocol called for retaining
rejections. Before any rerun, the Rust source is amended to count scalar
draws without changing the byte stream, and to print each retained torsion
index. The rerun must preserve the four inverse attempt counts above, pass
the same assertions, and report the additional fields. It is a replay and
ledger repair, not an independent sample `[pcc:unverified]`.

The standalone CLI example `suite/examples/klepto_fullgroup_control.rs` is a
third replay surface for the same four seeded sampler cases. It must print
the amended test's attempt counts, scalar draw counts, and torsion indices
byte-for-byte; it adds no new randomness or independent evidence
`[pcc:unverified]`.

## Exceptional algebra extension, 2026-12-25T15:17:45Z

Before executing the new unit control, check two field obstructions and
the representative endpoints. The elements `-1/2` and `A^2-4` must be
quadratic nonresidues modulo `p=2^255-19`; the former excludes a zero
Elligator denominator, and the latter excludes extra rational 2-torsion
abscissae. Check `direct(0)=(0,0)`, `inverse(direct(R-1))=R-1` for
`R=(p+1)/2`, and `direct(R)` rejects. These fixed checks support a separate
algebraic bijection argument; they do not exhaust all `R` representatives
or independently certify the group order `[pcc:unverified]`.

## Cross-language map fixture, frozen 2026-12-25T15:43:35Z

Compare the Rust direct/inverse implementation against the separately coded
Python reference in `elligator_point_study.py`, which already passed the
published direct/inverse vector files. Start with representatives `0`, `1`,
and `R-1`. Then append 128 accepted representatives from consecutive counters
starting at zero: SHA-256 of the ASCII prefix `klepto-asa-map-v1|` followed
by a four-byte big-endian counter, interpreted little-endian, masked to 254
bits, rejecting values at least `R`. Do not deduplicate. For each of the 131
representatives in order, require `inverse(direct(r))=r` and hash the 32-byte
little-endian encodings of `(r,x,y)` in that order with SHA-256. The Python
reference digest is frozen in the Rust test before its first execution; a
digest mismatch or any failed inverse is a failed control. Run the targeted
release unit test only after the protocol, source, and expected digest are
pushed and `scripts/checkpoint.sh gate` succeeds. Record the reference digest,
counter and rejection count, source commits, Rust outcome, and limits in
`FULLGROUP_RESULT.md`. This is a deterministic cross-language correctness
check, not a uniformity sample, proof of all field elements, independent PCC
verification, or a signer-level security result `[pcc:unverified]`.
