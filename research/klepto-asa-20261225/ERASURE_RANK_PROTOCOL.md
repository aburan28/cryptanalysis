# Frozen augmented transcript: unordered erasure-rank audit

Freeze this protocol and `erasure_rank_audit.py` in Git before execution.
Input is the already revealed, synthetic augmented-session JSON with SHA-256
root `3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`.
The file is local at `/tmp/klepto_fulltranscript_output_20261225.json` and
can be regenerated from [FULLTRANSCRIPT_PROTOCOL.md](FULLTRANSCRIPT_PROTOCOL.md).
No planting secret or new curve target is sampled here `[pcc:unverified]`.

Independently recompute the two public 256-bit rows from each candidate
signature's `r` as `SHA-256("row-v1" || j || r_be32)`, `j=0,1`, and compute
GF(2) rank with low-pivot elimination (the Rust decoder uses high pivots).
Require exactly 150 candidate signatures and 150 distinct `r` values.
Check the all-retained matrix, then exhaustively delete each single
signature and each unordered pair. For erasure counts `e=10,20,21,22,23`,
draw exactly 2,048 masks per count with Python `random.Random` seeded by the
integer value of
`SHA-256("erasure-rank-v1|" || frozen_root_bytes || uint8(e))`, then call
`sample(range(150),e)` in sequence. Record the full-rank count, distinct
masks, minimum and maximum observed rank. The primary endpoint is the
full-rank count at `e=22`; the other counts expose the shape and the
hard `e>=23` impossibility (`2*(150-e)<256`).

For context only, calculate the independent-uniform-row reference
`prod_{i=0}^{255}(1-2^(i-2*(150-e)))` when at least 256 rows remain.
This reference is an assumption, not the law of the fixed SHA-256 rows.
Report counts without a population-performance or equivalence claim;
there is one fixed planted transcript and no family-disjoint holdout.
No p-value, effect margin, or multiplicity inference is planned. The
recorded masks are random erasures, not a worst-case adversarial guarantee.

Run exactly from the repository root after the source commit is pushed:

```sh
python3 research/klepto-asa-20261225/erasure_rank_audit.py --input /tmp/klepto_fulltranscript_output_20261225.json
```

Record source commit, source hash, UTC execution time, complete JSON output,
and limitations in `ERASURE_RANK_RESULT.md`. Do not change the mask plan
after seeing results `[pcc:unverified]`.
