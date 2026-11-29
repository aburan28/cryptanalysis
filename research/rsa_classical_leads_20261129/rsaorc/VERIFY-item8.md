# VERIFY-item8: independent adversarial verification of RSAORC item 8 (plaintext-length discriminator)

**Local development check, not a benchmark record, [pcc:unverified].** Verifier session: Claude Sonnet 5.5 workflow subagent, 2026-11-29 13:49Z to about 14:00Z. Scope observed: loopback `127.0.0.1` only, seeded throwaway 2048-bit keys only, no S3, no `benchrec.py`, no `checkpoint.sh`. No git commit, push, stash, checkout or reset. The only file written under the repository is this one; every working file of mine is in the scratchpad `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/v8/` (`seeds.json`, `verify_run.py`, `indep.py`, `raw/v*.bin.gz`, `run.log`, `run_results.json`, `indep_out_all.json`).

Implementer's paths checked: `/home/user/cryptanalysis/tools/rsa_oracle/detector.py`, `/home/user/cryptanalysis/research/rsa_classical_leads_20261129/rsaorc/item8/` (PROTOCOL.md, seeds.json, run_item8.py, make_item8_results.py, run_results*.json, results.json, RESULTS.md, raw/, run.log). Preregistration and critique read first: `REPORT.md`, `RED_TEAM.md` (finding 16).

## Verdict: PASS_WITH_NOTES

Every number in `item8/RESULTS.md` reproduces from the raw files with an independent implementation, my own fresh-seed re-run reproduces the qualitative result (O false, outcome OPEN), the implementer claims no success, and no preregistered threshold moved. There are no blocking issues. Notes below.

## Frozen seeds for my re-run (written before any run)

`seeds.json` (policy `isogeny-labs/experiment-seeds/v1`, PRNG MT19937 via `random.Random`, base seed **20261301**, fresh and different from the implementer's 20261211; derivation `seed = int.from_bytes(sha256(b"isogeny-labs/experiment-seeds/v1|<base>|<stream>")[:8], "big")`; 34 logical streams, one per cell stream as in the implementer's naming `rsaorc/item8/...`), frozen 13:51:26Z, sha256 `b9e52a87f786fca4959344c348b876f039d84d510e06066b4036c8891649b649`, before the first server start at 13:51:32Z. Key stream `rsaorc/item8/key/0` = 2944896472941979874. Schedule was the reverse of the implementer's, **B A A B B A** (B = uniform, A = orig): uniform rep0, orig rep0, orig rep1, uniform rep1, uniform rep2, orig rep2. Same n = 10^4 per class, 300 warm-up rounds, client CPU 0, server CPU 2, one `server.py --mode correct` per run. I imported the implementer's `run_item8.py` unchanged and overrode only base seed, schedule, output directory (`verify_run.py`). Per-cell stream seeds are in my `seeds.json` (all 34 are `derive_seed(20261301, name)`).

## What I checked and what I found

### 1. Frozen order of events and thresholds (no moved threshold)

- File mtimes: `detector.py` 13:20:18, `run_item8.py` 13:21:16, `seeds.json` 13:21:35, `PROTOCOL.md` 13:21:59, first run start 13:22:04 (`run.log`). Seeds and protocol both precede the first run. Verified.
- `seeds.json` sha256 = `a95472825fc1a92bbbab2d35543ae092d22f0d7759e1e28b10313e5576e2a801` (matches PROTOCOL.md and RESULTS.md). `source_sha256` in the manifest for `server.py`, `detector.py`, `rsaorc_stats.py`, `run_panel.py`, `run_item8.py` all still equal the current files (re-hashed: all True). All 45 streams equal `derive_seed(20261211, name)` (re-derived: True).
- `PROTOCOL.md` sha256 now = `560d6cf2...9709` = the value hard-coded in the aggregator and stored in `results.json`.
- Decision thresholds (U: all three uniform Friedman p > 0.01; O: all three orig p < 0.001; alpha 0.001 Bonferroni over 21) in `PROTOCOL.md` equal those coded in `make_item8_results.py::decide` and in `detector.py` (`ALPHA = 0.001`, unchanged). RED_TEAM finding 16 gives no numeric threshold ("if Friedman goes null"), so the U/O numbers are the implementer's own preregistration, set before data. Not moved.
- Exploratory precondition (at most 25 min of 45 used): first command 13:18Z, exploratory start 13:28:31Z, i.e. 10.5 min. Met. The exploratory arm has no decision role in code or text.

### 2. Code change in `detector.py` (scope of the edit)

- `diff detector_before.py detector.py` (scratchpad copy of the pre-edit file): only the `uniform_length` option (build_block, collect, argparse flag, one call site). Nothing else.
- Default-off byte identity re-derived by me: 200 seeds x 7 classes, `build_block` of the edited file equals the pre-edit file: **True**.
- Uniform structure re-derived: with `uniform_length=True`, `valid`, `other_len`, `empty_msg` all parse as `00 02 PS(221 B) 00 msg(32 B)`; `bad_header`, `zero_early` (msg 253 B), `no_zero`, `short_pad` unchanged; the five shared classes are byte-identical with and without the flag (100 seeds). In orig the messages are 32, 100, 0 bytes. Confirmed.
- Scope guard: `server.py` binds `127.0.0.1` (line 265), `detector.Conn` calls `assert_loopback`, `run_item8.py` uses `127.0.0.1` only. Keys are seeded throwaway. Scope respected.

### 3. Every number in RESULTS.md against raw data (independent implementation)

I wrote `indep.py` from scratch (numpy; closed-form chi-square survival for even df; own midrank Friedman with tie correction; own Mann-Whitney with tie correction and continuity correction, Bonferroni x21). It shares no code with `rsaorc_stats.py`. Also: raw sha256 of all 8 implementer raw files equal `run_results*.json` (True), no failures, every response byte 0x00 (asserted), file sizes parse exactly.

| run (implementer) | Friedman Q mine | p mine | p in RESULTS.md | flagged mine |
|:--|--:|--:|--:|--:|
| 00 orig rep0 | 2.8858 | 0.823 | 0.823 | 0 |
| 01 uniform rep0 | 9.1911 | 0.1631 | 0.163 | 0 |
| 02 uniform rep1 | 8.1928 | 0.2243 | 0.224 | 0 |
| 03 orig rep1 | 7.4907 | 0.2778 | 0.278 | 0 |
| 04 orig rep2 | 4.5339 | 0.6048 | 0.605 | 0 |
| 05 uniform rep2 | 2.2940 | 0.8908 | 0.891 | 0 |
| x00 orig rep10 (n=1e5) | 21.2475 | 0.001656 | 0.00166 | 0 |
| x01 uniform rep10 (n=1e5) | 10.8675 | 0.09256 | 0.0926 | 0 |

Further agreement with `results.json`: all 56 per-class mean ranks (max abs difference 5e-5, rounding), all 56 per-class medians (max abs difference 0 ns), maximum relative difference of Friedman p 1e-15, the 18 within-run conformant-pair adjusted p values (all 1) and median differences, and the worst first-versus-second-half drift per run (re-derived with my own Mann-Whitney: -5.0, -90.2, -10.7, -8.5, -68.7, -20.6 log10 p, same cell identities as reported). Fisher combined p re-derived by hand from the three p values: orig Q 3.96 p 0.683; uniform Q 6.85 p 0.335. Match. Wall, client CPU, server CPU, failures and loadavg start/end in the RESULTS table equal `run.log` and `run_results.json`. The shared-class median shifts (uniform minus orig; rep0 +24363..+26995 ns, rep1 -935..+1046 ns, rep2 +30219..+33805 ns) reproduce from my medians. Decision re-applied: U = True, O = False, OPEN. **No number failed to reproduce.**

### 4. My own re-run (fresh seeds, reversed schedule), 355.3 s total wall, exit 0

Per run: wall / client CPU / server CPU (s), loadavg start -> end (1 min), failures, Friedman p (my numpy recompute equals the runner's to 4 digits), flagged of 21.

| run | variant | wall s | client CPU s | server CPU s | loadavg start | loadavg end | failures | Friedman p | flagged |
|:--|:--|--:|--:|--:|:--|:--|--:|--:|--:|
| v00 | uniform rep0 | 60.1 | 22.0 | 35.1 | 0.17 | 0.72 | 0 | 0.04066 | 0/21 |
| v01 | orig rep0 | 60.6 | 22.5 | 34.6 | 0.72 | 0.90 | 0 | 0.0668 | 0/21 |
| v02 | orig rep1 | 56.3 | 20.8 | 32.8 | 0.90 | 0.96 | 0 | 0.1186 | 0/21 |
| v03 | uniform rep1 | 59.2 | 22.6 | 33.9 | 0.96 | 0.99 | 0 | 0.1041 | 0/21 |
| v04 | uniform rep2 | 56.3 | 21.0 | 32.6 | 0.99 | 1.03 | 0 | 0.01678 | 0/21 |
| v05 | orig rep2 | 56.5 | 21.9 | 32.0 | 1.03 | 1.01 | 0 | 0.7115 | 0/21 |

(Full loadavg strings are in `run.log`; start of schedule `0.17 0.64 0.85`, end `1.01 0.91 0.92`. Raw sha256 in `raw.sha256`.) Preregistered rule applied to my data: orig p = 0.0668, 0.1186, 0.7115 (O False), uniform p = 0.0407, 0.1041, 0.0168 (U True, narrowly: 0.0168 against the 0.01 threshold). Outcome **OPEN**, same as the implementer's. So the headline (the original Friedman signal is absent at n = 10^4 in all three orig replicates, in two independent seed sets) reproduces. This is a local development check, one host, shared container, no frequency control.

### 5. Do the controls control what they claim?

- Default-off identity control: genuine and re-derived (section 2).
- Uniform conformant triple as a within-run null (identical construction, different streams): all 18 conformant pairs (6 runs) unflagged, adjusted p = 1; reproduces in my run (conformant pairs all unflagged, min adjusted p over all 21 pairs in my six runs 0.918 to 1). It behaves as a null and does not "pass" something it should fail.
- The preregistered rule protects against the failure mode that matters: a CLOSED outcome requires O (signal present in orig) as well as U, so a null uniform arm over a null orig arm cannot close the observation. The implementer's "O false, therefore the uniform arm carries no information" is correct.
- Missing: item 8 has no positive control for the instrument at n = 10^4 (nothing shows that this panel can see a length effect of the size seen at n = 10^5). Earlier H3 (planted delay) sensitivity is on a different server mode and is not a control for this question. Not blocking, because no success or closure is claimed.

### 6. Success without an exact verification, or a negative control that passes

None. Item 8 claims no recovery and no detection; the outcome is OPEN. No negative control produced a flag.

## Notes (non-blocking)

1. **The uniform arm is not clearly null.** Post hoc, exploratory, not a preregistered statistic, and mixing the implementer's three and my three uniform runs (different seeds and base seeds): Fisher combined Friedman p over six uniform runs = 0.0109, over six orig runs = 0.281. Pooled mean ranks (uniform): valid 3.975, empty_msg 3.982, other_len 3.998, no_zero 4.026. In uniform, valid, other_len and empty_msg are constructed identically, so any rank structure there is not a length effect. Reading "U true" as "length removal removes the signal" would be wrong; the implementer does not read it that way (the report labels the uniform arm uninformative), and my data agree. This is a caution for whoever cites the item, not a defect in the work.
2. **Between-run level shift is not explained.** Median round trip of the five byte-identical shared classes, uniform minus orig: implementer +24 to +34 us (rep0, rep2) and about 0 (rep1); mine +3 to +7 us (rep0), +17 us (rep1), +5 us (rep2). Five of six pairs are clearly positive in the two datasets together. The workloads of these classes are identical across variants and the decision rule does not use level, so it does not affect the outcome, but "load or clock drift, not a variant effect" (implementer) is an assumption rather than a measurement (loadavg changes were 0.0 to 0.7 between runs; no frequency control). Not attributable from this data.
3. **Aggregator independence.** `make_item8_results.py` recomputes with the same `detector.py`/`rsaorc_stats.py` code as the runner, so its "recomputed matches runner" check is a replay, not an independent check. My numpy implementation closes that gap (section 3). The aggregator's mtime is 13:22:56 (after the first run began at 13:22:04, before it ended), and it is not in the manifest's `source_sha256`. Its `decide()` equals PROTOCOL.md, so no threshold moved, but it was not frozen with the rest.
4. **Smoke test.** The implementer states a 60-round-per-variant smoke test against a scratch server with a scratch manifest, discarded. I cannot verify that nothing from it informed the design; it is declared as not data.
5. **Wording.** The sub-case label text "not reproduced at n = 10^4 in every replicate" is ambiguous (the data say in no replicate: all three orig p > 0.27 against 0.001). The implementer's report wording ("in any replicate") is the correct one.
6. **Pre-existing doc inconsistency** (not item 8's change): `detector.CLASS_DOC["valid"]` says "PS(nonzero, 190 B)"; the actual padding string is 221 bytes (K - 3 - 32). The classes themselves are as the code builds them.
7. **Exploratory x00 (orig, n = 10^5) p = 0.00166** does not reproduce the earlier 5.1e-4 and 1.0e-4 and is above 0.001; with one replicate this neither confirms nor refutes the earlier observation (matches the implementer's own caveat).
8. All results are single host, single key per dataset, shared container; the implementer's "Limits" section states this and I found nothing contradicting it.

## Could not do / did not do

- No replay certificate, validator report, matched rho or S3 record (not available here, and not claimed by the implementer).
- I did not re-run the n = 10^5 exploratory pair (about 20 minutes, over the budget); I re-derived its numbers from the implementer's raw files instead.
- I could not independently confirm that the shared-class ciphertexts were byte-identical round for round during the implementer's runs (ciphertexts are not stored); I confirmed by construction that the stream names, keys and block builder give identical bytes.
- No statement is made about any deployed library; the observation remains open and disclosure-governed per the preregistered sentence.
