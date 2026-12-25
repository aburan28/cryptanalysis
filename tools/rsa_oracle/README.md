# tools/rsa_oracle: RSAORC timing-detector harness (lead card LEAD-4)

**Scope: loopback only, test keys only.** Everything here talks to `127.0.0.1`
and nothing else. The servers bind `127.0.0.1`, and `detector.py` refuses any
host that does not resolve to a loopback address. Keys are throwaway 2048-bit
keys derived from a frozen seed with `random.Random`: reproducible, with no
secrecy, never written to disk, never printed (only SHA-256 of the modulus
is). Do not point real keys, deployed services or non-public moduli at these
programs (CLAUDE.md "Authorized target scope").

Status: local development check. Numbers produced with these tools without the
benchrec / S3 / replay-certificate path are labelled "local development check,
not a benchmark record, [pcc:unverified]".

## Files

| file | role |
|:--|:--|
| `server.py` | loopback decryption server: `leaky` (early-return PKCS#1 v1.5 unpadding, distinct error codes; positive control), `planted` (constant-shape handling; every request calls `spin_us(delay * (1 - valid))`, so both paths make identical calls and `--delay-us 0` is the no-planted-delay control; sensitivity control), `correct` (`cryptography` PKCS1v15 decrypt, errors swallowed, constant response; negative control) |
| `detector.py` | Marvin-style classes (valid, bad_header, zero_early, no_zero, short_pad, other_len, empty_msg), seeded interleaved rounds, `perf_counter_ns` round-trip timing, Mann-Whitney U per class pair with Bonferroni, same-class cross-server (A/A) pairs, Friedman test across classes; verdict "distinguishable" only if an adjusted p < 0.001 |
| `rsaorc_stats.py` | the statistics in pure Python (no numpy/scipy) |
| `test_stats.py` | self-tests of the statistics (`python3 tools/rsa_oracle/test_stats.py`) |
| `run_panel.py` | writes `seeds.json` first, starts the servers, runs the arms (leaky, correct, planted ladder D = 1000, 100, 10, 3, 1, 0 us with D = 0 as the control), writes `results.json` and raw data, stops every server it started |
| `make_results.py` | re-derives every analysis from the raw files (sha256 and full recomputation, aborts on mismatch), then builds the lane's `RESULTS.md` from `results.json`, `repair/results.json` and `repair/REPAIR_SECTION.md` |

Not built: the Bleichenbacher driver (H1). The `leaky` server's one-byte
response (0x01 ok, 0x02 bad padding, 0x03 short message) is the oracle for it.

## Use

```
python3 tools/rsa_oracle/test_stats.py
python3 tools/rsa_oracle/run_panel.py --outdir <dir> [--n1 10000] [--n2 100000] [--no-stage2] [--smoke] [--base-seed N] [--only planted]
python3 tools/rsa_oracle/make_results.py [--lane <rsaorc dir>] [--skip-verify]
```

`--only planted --base-seed <fresh>` is the 2026-11-29 repair: it runs just the planted ladder under fresh
frozen seeds, with D = 0 and D = 1 replicated three times at n = 10^4.

Default output directory:
`research/rsa_classical_leads_20261129/rsaorc/`.

## Design notes

- **Seeds** (`isogeny-labs/experiment-seeds/v1`): every random choice reads a
  named logical stream from `seeds.json` (`rsaorc/<arm>/<class>/<rep>`,
  `rsaorc/<arm>_<stage>/order/<rep>`, `rsaorc/key/0`); the detector refuses to
  run if a stream was not frozen. PRNG: MT19937 (`random.Random`).
- **Pairing:** every server in an arm receives byte-identical ciphertexts in a
  round (A/A pairs identical inputs); the visiting order of cells within a
  round is a seeded shuffle.
- **Confounders handled:** client pinned to one CPU and servers to another
  (`os.sched_setaffinity`), GC disabled in the timed loops, warm-up rounds
  discarded, interleaved classes, one client binary for all arms. Not
  handled: CPU frequency (no cpufreq control in the container), shared-host
  noise.
- **Different engines:** `leaky` and `planted` use the system `libcrypto.so.3`
  raw RSA operation through `ctypes` (`RSA_private_decrypt`, no padding) plus
  Python unpadding; `correct` uses the `cryptography` wheel's bundled OpenSSL.
  Compare classes within an arm, not absolute times across arms.
- "Constant shape" in `planted` means no data-dependent branch or loop bound
  in the Python code; Python is not constant time at the machine level.

## Repair note (2026-11-29)

The original `planted` server ran `spin_us(delay)` only on the bad-padding path, so even with no planted delay that
path made two extra `perf_counter_ns` calls and was about 1.6 us slower (independent verifier, D = 0, n = 10^4,
mean |z| 2.45, Friedman p = 3.1e-15). The reported "resolution <= 1 us" therefore mixed a path offset with the planted
delay. The server now makes the same calls on both paths, the panel has a D = 0 control arm, and the resolution
rule requires the control to pass before any nominal-D resolution is stated.

## Item 7 additions (2026-11-29): load-matched paired panel

- `detector.py --primary` / `analyze(..., primary=True)`: adds the pooled delayed-versus-not Mann-Whitney (`pooled_test`,
  the item-7 primary test: 4 bad-padding classes against the 3 others, one test, alpha 0.001) and the server-side timing
  summary to the analysis. `collect(..., server_timing=True)` fetches the server's handler log (op `T`) and aligns it with
  the recorded rounds (refused, all -1, if any query failed or a count differs).
- `server.py --handler-timing` (planted mode): logs `perf_counter_ns` handler time and spin time per request on both paths.
- `run_panel.py --pairs [--seeds-only] [--blocks 4] [--n1 10000]`: 4 blocks x 3 pairs (D0vD0, D0vD1, D0vD3) x 2 runs, one
  throwaway key, ciphertexts shared inside a pair, schedule randomised from `rsaorc/item7/schedule/<block>`; writes
  `seeds.json` first (and refuses to run if the file on disk differs from what the code would write), records loadavg and
  per-CPU busy fraction per run, writes `run_results.json` and RSAORC2 raw files (RSAORC1 plus per-round server handler and
  spin ns). Default output `research/rsa_classical_leads_20261129/rsaorc/item7/`. The aggregator is
  `research/rsa_classical_leads_20261129/rsaorc/item7/make_item7_results.py`.
