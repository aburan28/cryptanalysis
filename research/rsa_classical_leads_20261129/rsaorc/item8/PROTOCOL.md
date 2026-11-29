# RSAORC item 8: plaintext-length discriminator, preregistered protocol

**Local development check, not a benchmark record, [pcc:unverified].** Frozen 2026-11-29 13:2x UTC, after `seeds.json`
was written and before any item-8 run. Answers RED_TEAM.md finding 16 (the Friedman signal of the `correct`
cryptography/OpenSSL server is most simply explained by plaintext length). No threshold of REPORT.md, the LEAD-4 card
or the earlier runs is moved: alpha stays 0.001 for the pairwise Bonferroni rule, the Friedman test stays the one
defined in `tools/rsa_oracle/detector.py`.

Scope (CLAUDE.md "Authorized target scope"): loopback `127.0.0.1` only, one `server.py --mode correct` process, the
seeded throwaway 2048-bit key `rsaorc/item8/key/0`. No other host, no real key.

## Frozen files

- `seeds.json`, sha256 `a95472825fc1a92bbbab2d35543ae092d22f0d7759e1e28b10313e5576e2a801`, written by
  `python3 run_item8.py --seeds-only` at 13:21:35Z before any server started. Policy `isogeny-labs/experiment-seeds/v1`,
  PRNG MT19937 (`random.Random`), base seed 20261211 (fresh; earlier runs used 20261129, 20261203, 20261207), 45 named
  streams, the schedule, and the sha256 of `server.py`, `detector.py`, `rsaorc_stats.py`, `run_panel.py` and
  `run_item8.py`. `run_item8.py --run` refuses to run if the manifest on disk differs from what it would write.
- Streams: `rsaorc/item8/key/0`; `rsaorc/item8/ct/<class>/<rep>` (valid, bad_header, zero_early, no_zero, short_pad: the
  same stream feeds both variants of replicate `<rep>`, so those five classes are byte-identical round for round, paired
  public workload); `rsaorc/item8/<variant>/<class>/<rep>` (other_len, empty_msg, whose construction differs between
  variants); `rsaorc/item8/<variant>/order/<rep>` (visiting order of the 7 cells in a round).

## Design

- Variants. **orig**: the seven classes as in every earlier run (valid 32 B message, other_len 100 B, empty_msg 0 B).
  **uniform**: `detector.py --uniform-length`, the only code change: valid, other_len and empty_msg are all conformant
  blocks `00 02 PS 00 msg` with a 32-byte random message (L_OTHER = 32, empty_msg given 32 bytes); bad_header,
  zero_early, no_zero, short_pad are untouched. With the option off the classes are byte-identical to the earlier ones
  (checked on 20 seeds x 7 classes against the pre-edit file).
  Consequence to keep in mind: in uniform, valid / other_len / empty_msg have the same construction and differ only in
  their stream; they are a within-run null among conformant classes.
- Server: `server.py --mode correct` (cryptography PKCS1v15 decrypt, one constant response byte), one server per run.
- n = 10^4 samples per class, 7 classes, 300 warm-up rounds discarded, client pinned to CPU 0, server to CPU 2.
- 6 runs, strictly sequential, interleaved **A B B A A B** with A = orig, B = uniform: orig rep0, uniform rep0, uniform
  rep1, orig rep1, orig rep2, uniform rep2 (replicate index = order of appearance within a variant).
- Host: nothing else of mine runs. `/proc/loadavg` is read before the first run and at the start and end of every run
  together with the per-CPU busy fraction; wall and CPU time of client and server are recorded for every run. A load
  mismatch between variants is reported, not corrected.
- Per run: Friedman test across the 7 classes (rounds as blocks, tie-corrected, chi-square on 6 df) and the 21 pairwise
  Mann-Whitney tests with Bonferroni over 21 (verdict `distinguishable` iff adjusted p < 0.001).

## Decision (frozen)

Let p(v, r) be the Friedman p of the run of variant v, replicate r.

- U = (p(uniform, r) > 0.01 for all three r = 0, 1, 2).
- O = (p(orig, r) < 0.001 for all three r = 0, 1, 2).
- **U and O**: the signal is plaintext-length dependence on the Python/OpenSSL side and the observation closes.
- **Otherwise**: the observation stays open and is disclosure-governed. Nothing is written about any library beyond that
  sentence.

The rule is applied exactly as written; no other statistic enters it. The sub-case is reported as a label only
("O false" = the original signal was not reproduced at n = 10^4; "O true, U false" = the signal survives uniform length).

## Known before the first run (stated so the outcome cannot be read as a surprise)

The earlier `correct` arm at n = 10^4 gave Friedman p = 0.29, 0.039, 0.54 (server A) and 0.49, 0.74, 0.77 (server B)
over three replicates: 0 of 6 below 0.001. The signal was seen only at n = 10^5 (p = 5.1e-4 and 1.0e-4). The condition O
at n = 10^4 is therefore a priori unlikely to hold, and if it fails the rule returns "stays open" without U carrying
information. The requested n = 10^4 and the thresholds are kept; the exploratory arm below is the check at n = 10^5.

## Reported, not decision rules

Mean Friedman ranks per class and Q; the number and identity of flagged pairs among the 21; minimum adjusted p; per-class
medians; the three within-run conformant-class pairs of uniform (identical construction: expect no flag); Fisher
combined p over the three replicates of a variant (independent runs); first-versus-second-half drift per cell; the
paired difference of the five shared classes between variants.

## Exploratory arm (labelled; never enters the decision)

One pair at n = 10^5 per class, orig rep 10 then uniform rep 10 (streams frozen in `seeds.json`), run with
`run_item8.py --run-exploratory` only if the primary schedule has finished and at most 25 minutes of the 45-minute
budget are used. One replicate each; a single pair cannot establish anything on its own and is reported as exploratory.

## Outputs and retention

`run_results.json`, `raw/*.bin.gz`, `run.log` (runner); `results.json` and `RESULTS.md` (written by
`make_item8_results.py`, which re-reads every raw file, checks its sha256, recomputes every analysis from the raw bytes
and aborts on a mismatch with the runner's numbers). Failed or misaligned runs are kept and reported; only a run that
crashes before completing may be repeated with the same streams, both attempts kept. No arm, seed, rule or threshold
is changed after the first run. Anything outside this schedule is labelled exploratory.

## Budget

45 minutes total from the first command (13:18Z).
