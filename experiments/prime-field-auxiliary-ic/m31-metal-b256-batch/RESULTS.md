# B195 versus B256 with batched Metal inverses

The protocol and source were committed at `63e43926a` before outcomes.
Both arms used the same batch-eight Metal kernel, exact GPU x hash, five public
M31 targets, three newly derived walk seeds, Rust collector and elimination.
Only the number of first liftable abscissae changed from 195 to 256. Each of
the 30 timed arms started a fresh process and charged factor-base generation,
pair-index and GPU setup, collection, elimination, certificate replay and
exit. The fixed exact-x admission checked each basis's first GPU round
against Rust affine arithmetic before timing. [pcc:unverified]

All 30 arms completed. `verify.py` independently checked the 30 public
answers and both admissions by affine multiplication. The scalar matched
across B195/B256 in all 15 target/seed blocks; certificates and relation
counts differ as expected when the basis changes. No arm failed or was
censored. Raw process records, the schedule, source and binary hashes,
admissions and paired ratios are retained in `RAW.jsonl`, `MANIFEST.json`,
`ADMISSION.jsonl` and `SUMMARY.json`. [pcc:unverified]

| Metric | B195 | B256 |
| --- | ---: | ---: |
| Median charged wall | 113.473 ms | 126.375 ms |
| Median child CPU | 62.420 ms | 70.780 ms |
| Median Rust setup | 0.925 ms | 1.507 ms |
| Median Metal initialization | 37.169 ms | 39.411 ms |
| Median accumulated GPU screen | 27.183 ms | 31.051 ms |
| Median queries | 536 | 332 |
| Median relations | 192 | 250 |
| Median rank | 191 | 249 |
| Median GPU-positive flags | 1,506 | 2,984 |
| Median Rust exact lookups | 205 | 283 |

The median paired B195/B256 ratios were **0.893 wall** and **0.881 child
CPU**. B256 won only 1/15 pairs on each metric, failing the frozen 1.20
and 12/15 selection gates. Its lower query count did not repay its larger
rank target, hash workload and setup in the full cold process. These phase
medians describe associations rather than an isolated causal breakdown.
The protocol called for a matched rho panel only for a selected arm, so no
new rho run was launched. This is a local producer result without independent
PCC standing. [pcc:unverified]
