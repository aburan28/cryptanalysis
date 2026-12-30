# Frozen unordered-stage dependency check

Input is the [frozen 388-signature-per-arm transcript](BOOTSTRAP_ECDSA_ROOT.json)
with SHA-256
`ce963014f6b9f149a0be691ecf10a2adf8d39b7612d4cc26ee3ef5ef8b60c5bb`,
its [revealed seed](BOOTSTRAP_ECDSA_REVEAL.json), and the committed
signature-only decoder. The two arrays in the research JSON are a
representation of a **chronological** 248-bootstrap, 140-payload stream;
they are not a stage marker emitted inside an ECDSA `(r,s)` pair. The
existing holder knows the fixed boundary from stream position. This
experiment removes that position information while preserving every
signature byte `[pcc:unverified]`.

Freeze `random.Random(20261225)` and one permutation of positions `0..387`,
applied to both honest and candidate arms. Compare three holder inputs:
the original ordered stream, a stream shuffled *within* the two known
stages, and a full 388-signature shuffle whose first 248 positions are
naively treated as bootstrap. The primary endpoint is the existing holder
decoder's public-key recovery in all three cases, plus how many true
bootstrap signatures land in the first 248 shuffled positions. Report its
bootstrap rank and number of candidate `E` encodings. A separate public
check treats **all** 388 unordered signatures as bootstrap equations and
reports rank/consistency for each arm. This tests the current direct linear
decoder; failure is not an impossibility result for every unlabelled
decoder `[pcc:unverified]`.

The source and protocol must be pushed before execution. Run from the
repository root after the checkpoint gate:

```sh
/usr/local/bin/python3.13 research/klepto-asa-20261225/bootstrap_unordered_audit.py --input /tmp/klepto_signature_bootstrap_output_20261225.json
```

Record the exact output and source hash in `BOOTSTRAP_UNORDERED_RESULT.md`.
If full shuffling breaks the current decoder, amend the ordered recovery
report and the main SETUP audit to state the temporal boundary explicitly.
No new sample, claim of statistical power, general LPN hardness theorem,
or SETUP advantage follows from this fixed permutation
`[pcc:unverified]`.
