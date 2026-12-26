# Amendment 08 — deterministic result versus elapsed receipt

Frozen before the next post-review invocation. Amendment 07 placed elapsed milliseconds inside `result`, which made
otherwise deterministic F7 result payloads differ. The first two review-07 receipts are preserved as evidence of
that envelope issue. `[pcc:unverified]`

Elapsed milliseconds now appear only in the top-level `receipt`, beside binary BLAKE3, source commit and exact
invocation. Repeatability compares canonical serialized `.result` payloads byte-for-byte. Full receipt files may
differ in elapsed time and are not independent samples. New runs use `development-p7-review-07-v2` and
`frozen-p67-review-07-v2`. No mathematics, limits, inputs or gates change.
