# Dated exceptional-branch amendment

Recorded at `2026-12-22T09:26:02Z` after the first frozen run stopped before producing a row. The original score in `PROTOCOL.md` has a pole when a natural target equals the negative of a base point: the full point is outside the base, yet `x(Q)=x_j`. The observed first-run exception was `AssertionError` in `Field.inv` after `score` passed a zero denominator. `results.jsonl` remained empty. [pcc:unverified]

The corrected score takes the finite part by omitting each term with `x_j=x(Q)` (weight zero), counts this exceptional branch, and keeps exactly the original target stream, base, score ranking and controls. This is a protocol amendment before the second run, not an outcome-dependent target rejection. The first run is invalid and retained in the benchmark record; its absence of measured rows is not a failure rate. [pcc:unverified]
