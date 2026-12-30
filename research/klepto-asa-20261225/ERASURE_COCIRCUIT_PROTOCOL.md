# Frozen holder rows: adversarial signature-erasure distance

This is a fixed-matrix control on the previously revealed synthetic
augmented transcript, SHA-256
`3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`.
No new signing key, nonce, target, or erasure mask is sampled. The earlier
[erasure audit](ERASURE_RANK_RESULT.md) checked all one- and two-signature
erasures plus random larger masks; it did not certify a worst-case threshold
`[pcc:unverified]`.

Recompute each of the 300 public rows as
`SHA-256("row-v1" || j || r_be32)`, with `j=0,1` per signature. Require
150 distinct `r` values and row rank 256. Construct 44 independent
left-nullspace vectors by GF(2) elimination, verify each dependency, and
transpose them into a 44-bit parity-check syndrome for each public row.
An erased set preserves rank 256 exactly when its parity-check columns
are linearly independent. Each signature contributes two columns; for
one signature, enumerate the three nonzero combinations of those columns.
Enumerate all supports of one through five signatures using singleton,
pair, and triple syndrome sums; a zero sum gives a rank-loss witness.
If none exists, sort all `C(150,3)*3^3=14,885,100` triple sums and find
an equal-syndrome pair, which gives a support of at most six signatures.
If none exists, report only the lower bound `min_erased>=7`. There is no
sampling, p-value, performance comparison, or population claim. Charge
the full search and report peak memory; a sorted triple array uses 16
bytes per entry before runtime overhead, about 227 MiB
`[pcc:unverified]`.

Freeze this protocol and both source files on the existing draft PR before
execution. Run the Git checkpoint gate, then exactly from repository root:

```sh
python3 research/klepto-asa-20261225/erasure_cocircuit.py prepare --input /tmp/klepto_fulltranscript_output_20261225.json --out /tmp/klepto_erasure_syndromes_20261225.txt
clang++ -O2 -std=c++17 research/klepto-asa-20261225/erasure_cocircuit_search.cpp -o /tmp/klepto_erasure_cocircuit_search_20261225
/usr/bin/time -l /tmp/klepto_erasure_cocircuit_search_20261225 --input /tmp/klepto_erasure_syndromes_20261225.txt > /tmp/klepto_erasure_cocircuit_result_20261225.json
python3 research/klepto-asa-20261225/erasure_cocircuit.py verify --input /tmp/klepto_fulltranscript_output_20261225.json --syndromes /tmp/klepto_erasure_syndromes_20261225.txt --search-output /tmp/klepto_erasure_cocircuit_result_20261225.json
```

The final verifier must recompute direct low-pivot rank on the surviving
rows and reject a purported witness unless its support has the reported
size and rank below 256. Record source hashes, the complete command
outputs, UTC time, peak memory, and limits. If build or execution fails,
retain that outcome and amend before retrying. A rank-loss witness is a
scoped negative for this fixed planted transcript's erasure tolerance,
not an attack or a SETUP detection result `[pcc:unverified]`.
