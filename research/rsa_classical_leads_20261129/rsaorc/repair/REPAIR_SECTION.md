## Repair (2026-11-29)

**local development check, not a benchmark record, [pcc:unverified].** Triggered by two blocking issues in the
independent verifier's report (`VERIFY.md`). Nothing outside `tools/rsa_oracle/` and this directory was touched.

### Issue 1: the H3 headline "resolution <= 1 us" was wrong

- **What was wrong.** The original planted server ran `if not valid: spin_us(delay)`. With D = 0 the bad-padding
  path still made the `spin_us(0)` call and its two `perf_counter_ns` reads, which the valid path never made. The
  verifier's fresh-seed D = 0 control (base seed 20261199, n = 10^4) showed that path about 1.6 us slower (mean |z| 2.45,
  Friedman p = 3.1e-15). Flagging D = 1 therefore meant detecting a realised shift of about 2.2 to 2.6 us, most of it
  present without any planted delay, and no D = 0 arm had been run. The resolution in nominal D was not measured.
- **What the original data support, and nothing more.** "About 2.2 us realised shift detected at n = 10^5 (12/12) and
  only partly at n = 10^4 (2/12, 6/12 and 10/12 across three runs)." The headline "resolution <= 1 us" and the
  `measured` entry "smallest D flagged 1 us" are withdrawn. The original planted rows are kept in the "Superseded"
  section above with that label.
- **What changed.**
  - `tools/rsa_oracle/server.py`: planted mode now runs `spin_us(delay * (1 - valid))` on every request, so both paths
    make identical calls and `--delay-us 0` has no planted delay and no path asymmetry by construction.
  - `tools/rsa_oracle/run_panel.py`: new D = 0 control arm (`planted0`); the D ladder (1000, 100, 10, 3, 1, 0 us) runs
    unconditionally; D = 1 and D = 0 have three n = 10^4 replicates (interleaved by replicate) and one n = 10^5 run;
    `--base-seed` and `--only planted` options; signed realised shift, replicate pooling and the preregistered resolution
    rule (stated in `repair/seeds.json`: the control must have 0 flagged expected-differ pairs, and a D counts only if
    every replicate flags it); `write_markdown` moved out.
  - `tools/rsa_oracle/make_results.py` (new): re-derives every analysis from the raw files and builds this file.
  - `tools/rsa_oracle/README.md`: documents the repaired server and the new commands.
  - Not weakened: the verdict rule (adjusted pairwise p < 0.001), the Bonferroni families and the expected-same pairs
    are unchanged. The D = 0 control was frozen as a pass/fail check before the data.
- **Seeds (policy isogeny-labs/experiment-seeds/v1).** Fresh base seed 20261203, MT19937, 113 named streams
  (`rsaorc/<arm>/<class>/<rep>`, `rsaorc/<arm>_<stage>/order/<rep>`, `rsaorc/key/0`), written to `repair/seeds.json` at
  04:11:34 before the first server started. All 113 re-derived: 0 mismatches. The four source sha256 values in the
  manifest match the files on disk. The original run's seeds (base 20261129) are untouched.
- **Command and cost.** `python3 tools/rsa_oracle/run_panel.py --outdir research/rsa_classical_leads_20261129/rsaorc/repair
  --n1 10000 --n2 100000 --only planted --base-seed 20261203`, exit 0, 14 runs, 0 failed queries, no server left running.
  Wall 2951 s in total; client CPU 1008 s and server CPU 1618 s summed over runs (per run in the Runs table). Client on
  CPU 0, server on CPU 2, no frequency control, other agents' jobs in the same container (1-minute load average at the
  end of runs 2.0 to 6.5).
- **Results (local development check, [pcc:unverified]).**
  - D = 0 control passes: 0/36 expected-differ pairs flagged at n = 10^4 (3 replicates), 0/12 at n = 10^5; signed realised
    shift +6 ns and -107 ns; max |z| 1.49 and 1.51; Friedman p 0.50, 0.63, 0.29 (n = 10^4) and 0.25 (n = 10^5). Expected-same
    pairs: 0 flagged in every planted run (0/9 per run). The path asymmetry is gone.
  - n = 10^5 per class: D = 1 us flagged 12/12 (signed realised shift 710 ns, mean |z| 6.59), D = 3 us 12/12 (3049 ns),
    D = 10 us 12/12 (10099 ns). Resolution in nominal D at n = 10^5: at most 1 us, with D = 0 the only smaller arm
    (no D strictly between 0 and 1 us was run, so it is an upper bound).
  - n = 10^4 per class: D = 1 us flagged in none of 3 replicates (0/36; signed realised shift 635 ns; the Friedman test
    does reject, p = 3.8e-6, 0.013 and 7.3e-6); D = 3 us flagged 11/12 (2988 ns, one replicate); D = 10 us 12/12. Resolution in
    nominal D at n = 10^4: between 1 and 3 us, with D = 3 resting on a single replicate.
  - The realised shift now tracks D at D = 3 and 10 us (3.0 and 10.1 to 10.6 us). At D = 1 us it is 0.64 to 0.71 us, below 1 us
    by roughly two median standard errors (about 0.1 us per cell median at n = 10^5); not investigated.
  - H3 falsification clause: largest null |z| 2.22 (n = 10^4) and 1.75 (n = 10^5) against mean |z| 5.55 at D = 3 and 6.59 at
    D = 1: not triggered.
  - Restated claim: "On a clean planted server (D = 0 control passing), a delay of 1 us is detected at n = 10^5 per class
    (12/12, realised shift about 0.7 us) and not at n = 10^4 (0/36 over 3 replicates); 3 us is detected at n = 10^4 (11/12,
    one replicate)." Comparison with the original data: at D = 1 the original run reported a realised shift of 2.2 us;
    about 1.5 us of it was the path asymmetry.
- **Checks.** `make_results.py` recomputed the full analysis (all pairwise tests, A/A pairs, Friedman, drift) from the
  raw bytes for all 27 raw files (13 original, 14 repair): sha256 13/13 and 14/14 match, 0 differences from the stored
  analysis, every round a permutation. `python3 tools/rsa_oracle/test_stats.py`: exit 0, 12 tests OK.

### Issue 2: H2 was labelled "supported"

- **What was wrong.** The card's H2 targets rustls 0.23.x and Go `crypto/rsa`, with an A/A pair of rustls servers. None was
  built or run. The implementer's report labelled H2 `supported`; RESULTS.md said `supported_partial`.
- **What changed.** `run_panel.h2_summary` now returns `not_tested` with the reason, and keeps the cryptography 50.0.1 /
  OpenSSL 4.0.2 result as `substitute_observation`. In this file H2 reads `not_tested`.
- **Separate, unresolved observation (not an H2 result).** On the OpenSSL server the pairwise rule gives
  `not_distinguishable` in all four runs, but the Friedman test across the 7 classes at n = 10^5 gives p = 5.1e-4 (A) and
  1.0e-4 (B), so "no distinguishable timing class" is not cleanly met even for that library. It is not a finding and not a
  negative-control pass; it would need fresh seeds and a replicate. It was not re-run in this repair.
- The original `results.json` still carries its old hand-written H2 and H3 labels as run records; it now has a
  `repair_note` key pointing here. Its raw files and numbers are unchanged.

### Not done

H2 targets (rustls, Go, rustls A/A pair) were not built. No D between 0 and 1 us was run, and no replicate of D = 3 at
n = 10^4 or of any D at n = 10^5. The leaky and correct arms were not re-run (their server code paths are unchanged), so
the original run's `source_sha256` entries for `server.py` and `run_panel.py` no longer match the files. No benchrec
record, S3 upload, checkpoint, replay certificate or validator report (no store in this container). No commit was made.
