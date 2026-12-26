# Fresh-seed paired target-origin Xedni recovery: results (2026-12-05)

Protocol: [`PROTOCOL.md`](PROTOCOL.md), frozen at commit `5f767ba9cf`
(`FREEZE.json`; supersedes the first freeze `e66750f857` after a pre-outcome
selftest type fix — no outcomes existed under either). Binary built
`--frozen` from the freeze commit, sha256 `ef86edb1a256bffd…`. All numbers
are producer-side `[pcc:unverified]`.

## Verdict

* **The frozen decision rule is not met.** It required at least one
  origin-only recovery (observed: 2), strictly more origin-only than
  baseline-only recoveries (observed: 2 vs 7), and complete exact-check
  accounting (met: zero internal failures, every certified origin-arm
  relation passed the exact lifted-cubic certificate and the independent
  source-residue replay). The strict-majority condition fails: replacing the
  generic chord origin with the target-dependent chord origin is a **net
  loss of 5 end-to-end recoveries** (42 -> 37 of 1,176 `ok` rows) on this
  panel.
* Mechanism accounting: the origin arm certified fewer relations (65 vs 72;
  the target-origin relation lattice admits fewer box relations), had 7
  degenerate origins (the residual chord point landed on a selected point;
  retained, not excluded), and its channel was invertible on 37 of 65
  certified relations versus 42 of 72 for the baseline channel.
* Descriptive only, not preregistered: the union of both arms' recoveries is
  44 (35 both + 2 origin-only + 7 baseline-only) versus 42 for the baseline
  arm alone. Any claim that an or-combination of the two channels improves
  recovery requires a separate preregistered protocol.
* This is a stage-level negative result at toy primes {31, 67, 127, 251}; it
  does not change the lift-success denominator, the classical `O(1/p)`
  obstruction, or any asymptotic statement, and no timing claim is made.

## Execution provenance

| item | value |
|:---|:---|
| freeze commit | `5f767ba9cf` (re-cut; first freeze `e66750f857`) |
| binary | `cargo build --release --bin ca-icx --frozen`, sha256 `ef86edb1a256bffd…` |
| command | the frozen post-freeze command, verbatim, master seed `xedni-target-origin-frequency-20261202-v1` |
| first attempt | 2026-12-02, crashed at 768/1,600 rows on `OSError [Errno 28] No space left on device` (temp volume), partial retained at [`run/rows-crashed-enospc-dec2.jsonl`](run/rows-crashed-enospc-dec2.jsonl) |
| resume | 2026-12-05T06:22Z, identical frozen command re-run; **the first 768 rows are byte-identical to the crashed partial** (per-cell deterministic seeds) |
| rows | 1,600/1,600 complete; `ok` 1,176; `small_order` 419 (excluded per protocol); `no_integer_solution` 5 (reported, excluded) |
| invariant failures | 0 (no `origin_internal_error`, no `origin_source_cert_failed`, no `origin_construction_error`) |
| wall | 793.97 s against the 1,800 s cap; no censoring |

## Counts (`ok` rows)

| r | baseline certified | origin certified | baseline recovered | origin recovered | origin-only | baseline-only | both | neither | degenerate origin |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 17 | 17 | 11 | 11 | 0 | 0 | 11 | 310 | 0 |
| 7 | 15 | 11 | 10 | 7 | 1 | 4 | 6 | 274 | 4 |
| 8 | 17 | 17 | 8 | 8 | 0 | 0 | 8 | 281 | 0 |
| 9 | 23 | 20 | 13 | 11 | 1 | 3 | 10 | 267 | 3 |
| all | 72 | 65 | 42 | 37 | 2 | 7 | 35 | 1,132 | 7 |

Full per-cell counts (prime x family x lift x r): [`run/summary.json`](run/summary.json).
Raw rows: [`run/rows.jsonl`](run/rows.jsonl). Data files are committed
locally under the `large-file-ok` override per the owner directive while the
artifact-store transport is unavailable (see PR #2249 for the same
treatment).
