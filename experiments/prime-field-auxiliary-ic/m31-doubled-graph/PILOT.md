# Unknown-log four-term graph screening

This branch tests two target-independent M31 factor-base constructions without known generator shifts. `graph4double` derives `R = ±2P_i ± P_j` and inserts `±P_i ±P_i ±P_j - R = 0`. `graph4dag` derives each new point as the sum of three distinct earlier points and inserts a four-term row; `graph4dag-signed` also samples signs. The roots are public x-lifted points whose logarithms are not used. The Rust seeded solver checks each row, and an independent Python affine replay checked all 376 seed rows and the reported scalar for each DAG sign mode at B384, eight roots. The release test suite and all-target Clippy passed.

A first-target, seed-17 screen showed the doubled-root graph has too many additive identities. At B192, eleven roots, it retained only 17,824 distinct pair-index entries from 36,864 constructed pairs, made 1,414 target queries and took 451.963 ms inside the worker. At B384, fifteen roots, it retained 72,469 of 147,456 pair classes, made 86 queries and took 107.113 ms. These are full worker timings including setup, collection, elimination and replay; they are exploratory, not frozen comparisons.

The sparse DAG removed most pair-key duplication. On the same first target at B384, eight roots, it retained 146,108 pair classes, made nine queries and took 8.99 ms inside the worker in one run. Signed edges retained 146,060 pair classes and took 7.20 ms in one run. The four modes below were then screened on the same five frozen public targets with three deterministic seeds per target (`m31-dag/v1:<target>:<replicate>`), 15 fresh processes per mode, B384, 64 lanes, chunk 256, 22-bit bitmap, 100,000-query and five-second online caps. All 60 processes solved and returned the expected public scalar. OS scheduling and caches were uncontrolled; this was an exploratory parameter screen, not a preregistered performance claim.

| Mode | Roots | Median wall ms | Median child CPU ms | Median / maximum queries |
| --- | ---: | ---: | ---: | ---: |
| Positive-edge DAG | 8 | 10.432 | 8.304 | 9 / 9 |
| Positive-edge DAG | 16 | 12.460 | 10.583 | 17 / 17 |
| Signed-edge DAG | 8 | 10.484 | 8.439 | 9 / 10 |
| Signed-edge DAG | 16 | 12.140 | 10.517 | 17 / 17 |

The earlier frozen batched BSGS panel measured 3.358 ms median child CPU; it is not pooled with this screen. Even the best DAG median remains more than twice that control, so this configuration does not justify a new frozen crossover claim. The root count trades target-dependent rank against additive structure: at four roots, a B384 positive DAG scanned 7,421,037 candidate positions for five accepted hits on the first target, while the eight-root DAG scanned 320,482 for nine hits. Distinct pair-key count alone did not predict this difference; the distribution of target translates and valid four-term witnesses matters. A new candidate needs to reduce that work while preserving unknown-log seed equations and charging its construction.

The complete 60-arm exploratory process records are retained as `RAW.jsonl.gz` (uncompressed SHA-256 `907925043583929083048b1d15cae7eed154f5ecc7469db9c62d808f5d5f1147`, compressed SHA-256 `e92717946aa9c4d5bfde9cf5c050a7d2127bae6b13f592d00ac44948d656afaf`). All 60 reported scalars were subsequently checked by independent Python affine generator multiplication against the five public Q coordinates. This independent replay was outside the exploratory timing clocks.
