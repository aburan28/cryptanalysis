# R=20 f-collision pair floors

Raw data for round 23 (2026-12-24). Each row is one f-collision pair found by
the birthday search in `sha256_progsat.rs::find_fcoll_near_collision`, seeded as
shown, with the best R=20 near-collision distance reached over 2^20 BMM trials.

Columns: `seed`, `delta` (= y − x for the f-collision pair, hex), `floor`
(Hamming distance between the two 8-word chaining values, of 256 bits).

Reproduce a row with:

```
ca-icx sha2-prog-sat --r 20 --timeout 1 --seed <seed> --phase-trials-log2 20
```

Summary: n=40, min 21, median 54, max 71, mean 51.4.

Raw rows are in `r20-fcoll-pair-floors.tsv` beside this file.

Status: `[pcc:unverified]` — measured in-session, not yet through the
validation gate (no replay certificate, validator report or benchmark record).
