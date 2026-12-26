## Outcome

**Negative for this protocol; kill H1 and do not escalate.** The actual Rust transforms and coordinate-only extractor recover exactly on every case, but matched random permutations recover equally well, spectral concentration fails the frozen separation gate, and counted work exceeds direct BSGS/rho throughout the growing toy panel. `[pcc:unverified]`

Implementation: `suite/src/cryptanalysis/radon_tomography.rs`, exported in `suite/src/cryptanalysis/mod.rs` and exposed as `ca-icx radon-tomography` in `suite/src/cli/tools/icx.rs`. It includes exact x-line/line sampling, DFT + top-4 sparse selection, finite integer Radon and 2D Fourier-slice controls, all-candidate direction-frequency extraction, winner/runner-up `[e]G=Q` replays, and direct counted BSGS/rho on each same target.

Full evidence: `REPORT.md`, readable three-page `REPORT.pdf`, `RUN_MANIFEST.md`, `pipeline.{dot,svg,png,pdf}`, control/check logs, and the dated session log. `[pcc:unverified]`

## Exact natural outcomes

- 8/8 actual curves and 32/32 matched random permutations recover uniquely with zero true-score residual and successful winner replay: 16/16 unconstrained + 16/16 negation-matched nulls. All 40 runner-up replays mismatch. Maximum Parseval error: `4.144068069880106e-16`. `[pcc:unverified]`
- E2 fails because every null recovers. E3 fails on every case: actual top-4 concentration is below the maximum null on 6/8 and never reaches twice the null/wrong-direction controls. E4 fails on every case in both EC and transform work. `[pcc:unverified]`
- Every actual arm has 36/36 unique target queries, 14 scalar multiplications, `r` candidates, `3(r+1)` DFT calls and `432(r+1)` complex multiplications. This is an exact counted subset, not all spectral work: root generation, DFT additions, residual/norm/accumulation, square roots, peak/candidate sorting, allocation and hashing are omitted. The subset already exceeds E4 everywhere, so the omissions cannot reverse the decision. `[pcc:unverified]`
- BSGS and rho both recover/replay on 8/8 targets; rho uses zero restarts. `[pcc:unverified]`

| Held-out case | `r` | Actual EC work | Complex multiplications | BSGS EC work | Rho EC work |
| --- | ---: | ---: | ---: | ---: | ---: |
| hold10 | 719 | 794 | 311040 | 45 | 83 |
| hold12 | 3301 | 3387 | 1426464 | 103 | 364 |
| hold14 | 9539 | 9627 | 4121280 | 189 | 328 |
| hold16 | 53569 | 53664 | 23142240 | 305 | 1400 |

EC work is additions plus doublings, including public setup, target queries and both replays. The complete eight-case table, operation splits and reference step counts are in `REPORT.md` and raw JSON. Candidate evidence is summary-level: true rank/score, winner/runner-up identities/scores, best-wrong and median wrong scores, ties and replay outcomes. Full candidate score vectors are not retained, so the raw JSON cannot independently reconstruct every candidate ranking; amendment item 11 narrows the original protocol promise without rewriting frozen history. `[pcc:unverified]`

For this frozen full-x-line design only, materialization requires `r` successive EC additions and the all-candidate scan has `Omega(r)` candidate work. Parseval allows direct sampled-vector equality to replace each spectral residual without changing the selected candidate. This is not a lower bound for arbitrary coordinate-only ECDLP methods, and no new measurement is claimed. `[pcc:unverified]`

## Controls, replay, and provenance

- Frozen protocol SHA-256 `7deaa82902faf34a4555cc79bb4bb094c9f7904a87df373aabae295151a017c2`; seeds SHA-256 `5952a166470b3e2bb77346771cb2bae4a498b12c21c626e6193625d6ec188895`. Measured source commit: `97d3ccc0eb`.
- Final focused release controls: **9 passed, 0 failed**, including actual-vs-public sampling at all 36 points, planted tones/permutation, finite Radon/Fourier slices and both generic references. Planted serialized controls all pass. `[pcc:unverified]`
- The valid panel and full-panel replay each exited 0. Both 93,517-byte JSON files have SHA-256 `3604e55c57447cc24f9c290124a26a7b76c6cb807cb7df07822a558e6301cad2`; both stdout files have SHA-256 `3ce1b500e539c3768d40d0c5f04caf98322f299087f0f8f643f3dbd464fc56f6`. Both `cmp` commands passed. Measured executable SHA-256: `c0c4249af1d5791efc89b6092139e3e4cc5aa472e701d9f652c24ef1a9e7fc21`. `[pcc:unverified]`
- `AMENDMENT-20261222.md` retains initial control defects, stale-build cancellations and the invalid `d*v` offset panel. The invalid run supplies no conclusion. The corrected full panel was rerun in full. Items 10-12 record the independent-review accounting/evidence clarifications and scoped `Omega(r)` observation without changing frozen history or adding a measurement. `[pcc:unverified]`

## Checks and remaining gaps

Passing locally: release `ca-icx` build, 9/9 focused release tests, new-module rustfmt, prose lint, artifact policy, research gate, skills/shared-code parity, and the 3882-entry PCC ledger chain. `[pcc:unverified]`

Strict Clippy remains red on **40 pre-existing library errors**, none in the new module (`clippy-strict.log`). Standard cargo fmt remains red on pre-existing suite formatting, including an existing nested `icx/isogeny_class.rs` difference (`fmt-check.log`, `final-checks.log`). Benchrec remains red on the existing `20261104T0352Z-descent-walks-k0n53` integrity exclusion; the documented non-benchmark push opt-out was used. These checks were not bypassed in the report.

GitHub parity jobs 158340011938 and 158378696063 failed during runner startup with `steps: []`; local parity passes. Other CI is tracked on this PR. S3 artifact/checkpoint upload lacks usable credentials, so oversized raw results/logs are gitignored, hash-pinned and retained in `refs/heads/checkpoints/cryptanalysis/research__radon-tomography-20261223`. Independent signed PCC verification remains absent; all outcomes stay `[pcc:unverified]`.

`docs/ACTIVE.md` remains untouched under T-952's reservation; T-948 is done. Conductor T-953 is the clean scope. The 2026-12-24 shared log was held by T-962, so the entry is in the clear study-date log `docs/session-logs/2026-12-23.md`.

Run hash: `rh1-99d573054f4467e5` (SHA-256 of model/runtime, study and branch labels, truncated to 16 hex; canonical run_hash.py unavailable).
