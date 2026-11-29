# RED TEAM: RSA classical leads 2–4, first local tests (2026-11-29)

- **Reviewer:** red-team subagent, 2026-11-29, reading only; no file other than this one was written, no experiment rerun, no status changed. The Coordinator and Validator decide.
- **Dispatch asked for:** `REPORT.md` and its inputs. **`REPORT.md` does not exist** (session log 2026-11-29, "Errors": its `Write` was refused in the synthesis subagent and never redone). The de facto report is the "First local tests" section of `README.md`. This review covers that section, `{coprsa,factexp,rsaorc}/{RESULTS,VERIFY}.md`, the raw files, `suite/src/cryptanalysis/lattice.rs` (`lll_compress`), `suite/src/cryptanalysis/factoring/rsa_attacks.rs` (`coppersmith_partial_p`), `suite/src/bin/coprsa_panel.rs`, `tools/rsa_oracle/`, `tools/factexp/`.
- **Everything here is my reading of the files; `[pcc:unverified]`.** Where I recomputed a number myself I say so.

## Frozen-evidence status (determines what can be cited)

| item | state at review time |
|:--|:--|
| HEAD | `a19f9a8951331d34b18d8f5f5944a648837ec986` (merge of PR #2090: the three cards and the pre-run README) |
| `README.md` "First local tests", `lanes.svg` status lines | modified, **uncommitted** |
| `coprsa/`, `factexp/`, `rsaorc/`, `tools/factexp/`, `tools/rsa_oracle/`, `suite/src/bin/coprsa_panel.rs` | **untracked** |
| `suite/src/cryptanalysis/lattice.rs` (+649/−58), `factoring/rsa_attacks.rs` (+427) | modified, **uncommitted** |
| source state of the measured COPRSA binary (`panel_binary.sha256` `cf6d58fe…`, built 04:07:08) | not recoverable from any commit: `rsa_attacks.rs` edited 04:19, `lattice.rs` 04:29 after the build (coprsa/VERIFY.md N3) |
| `compress_runner` used for the H3 fplll comparison | binary in the session scratchpad only; **no source in the repository** (VERIFY N6) |
| raw data > 64 KiB (`coprsa/results*.jsonl`, `rsaorc/raw/`, `rsaorc/repair/raw/`, 1.5 MB + 28 MB) | not in any store; hashes exist only inside uncommitted files |
| `benchrec`, replay certificate, validator report, S3, checkpoint | none (every RESULTS.md says so) |

Under the Red Team operating rules this is not durable evidence. The findings below are offered so the Coordinator can decide what to commit and what to rerun; none of the numbers may be cited by pcc id until the directory, the tools and the two source files are committed at one SHA and the raw files are in the store.

## Scope audit

- **Hosts.** `tools/rsa_oracle/server.py` binds `127.0.0.1` only; `detector.py` `assert_loopback` refuses any non-loopback resolution; `run_panel.py` starts servers on `127.0.0.1`. Grep of all five `.py` files, `factexp.py`, the coprsa scripts and `coprsa_panel.rs` finds no other IP, hostname or URL (one SVG namespace string). The RSAORC verifier saw only `127.0.0.1` sockets in `/proc/net/tcp`. **No scope violation found.**
- **Moduli.** RSA-155: I recomputed `p·q = N` from the constants in `make_seeds.py` / `coprsa_panel.rs` (true; p, q both 256 bits). All other moduli are seeded synthetic (`StdRng`/`random.Random`, manifests on disk) or the seeded throwaway 2048-bit RSAORC key. **No non-public modulus.**
- **Outbound network.** `pip install fpylll cysignals` (coprsa/RESULTS.md "Commands") reached PyPI at run time. Not a target, but the H3 reference arm depends on a wheel with no recorded hash (finding 10).

## Findings, ordered by severity

Each finding: evidence path; the exact assumption or number at fault; class (**wrong** / **unsupported** / **unpriced** / **procedural**); the cheapest test or fix.

### 1. BLOCKING (procedural): nothing under review is frozen, and the report file named by the dispatch does not exist

- **Evidence:** table above; `docs/session-logs/2026-11-29.md` line 79.
- **At fault:** README.md "First local tests" is cited by the session log as the result record, but it, the lane directories, the tools and the two edited library files are working-tree only; the measured COPRSA binary's source state is unrecoverable; the H3 timing runner has no source anywhere durable.
- **Class:** procedural (blocks citation; does not by itself make a number wrong).
- **Fix:** one commit containing `research/rsa_classical_leads_20261129/`, `tools/factexp/`, `tools/rsa_oracle/`, `suite/src/bin/coprsa_panel.rs`, `lattice.rs`, `rsa_attacks.rs`; write that SHA into each RESULTS.md; push raw files to the store by sha256; rebuild `coprsa_panel` at that SHA and re-run the verifier's 327-reduction subset (it already reproduced 0 mismatches on a fresh build, so this should take about 2 min); check the `compress_runner` source in or drop H3's compress timings and re-time with the panel binary.

### 2. HIGH (unsupported, scope): lane 3 presents a dimension-9/11 result under a card about dimension-40–200 lattices, and the measured scaling says the routine does not reach that scale

- **Evidence:** `LEAD-3-COPRSA` "Mechanism" ("lattices for 2048-bit N have dimension 40–200"); H1 measured at dim 9 (m = 4) and dim 11 (m = 5) only; `coprsa/h3_fplll.json` and RESULTS.md "H3": compress 40 ms / 170 ms / 714 ms / 95.8 s at dim 7 / 9 / 11 / 21 (512-bit), 6.43 s / 27.5 s at dim 9 / 11 (2048-bit).
- **At fault:** README row "COPRSA H1 (tooling) Mixed … reduced the lattice in 6.5–6.9 s" reads as a tooling result for the lane. My own fit of the four 512-bit points gives wall ∝ dim^7.2 (the 2048-bit dim 9→11 pair gives the same local exponent). Extrapolating from the measured 27.5 s at dim 11 (2048-bit): about 100 h at dim 41 (m = 20) and more than a year at dim 81. This is an extrapolation, labelled as such, but it is the only estimate anyone has, and it says the card's H3 clause "equal or better than fplll at dim ≥ 80" is predicted to fail by orders of magnitude, not merely "not measured". RESULTS.md itself says compress's cost is dominated by a full-width fixed-point pass, i.e. it is not an iterated-compression algorithm in the Ryan–Heninger sense at these sizes.
- **Class:** unsupported (the lane-level claim); the dim-9/11 numbers themselves reproduce.
- **Cheapest test:** one 512-bit lattice at m = 20 (dim 41), both arms, 2 h cap. If compress does not finish, the lane's "tooling" status is "correct at toy dimension; `fplll`/`flatter` through FFI is the tool", which the card already names as the useful negative.

### 3. HIGH (wrong framing / relabelling): H1 "SUPPORTED" and the compress-vs-hp speed table compare a routine that reduces the lattice with one that does not

- **Evidence:** `coprsa/RESULTS.md` "H1, headline clause: SUPPORTED", "Speed: lll_compress vs lll_reduce_hp where both return Ok" (2.2× / 5.3× / 12.6×); README row "compress is 2.2x / 5.3x / 12.6x slower than hp where both return, so the card's falsification clause triggers". I recounted from `results.jsonl`: at N ≥ 511 bits, `lll_hp` output is exactly reduced in 14/564, `compress` 564/564, `lll_f64` 0/564; hp recovered p in 3/564 (all `literal_card` cells with u ≤ 8, where exhaustive search works).
- **At fault:** both readings of the H1 falsification clause are meaningless because the baseline does not produce a valid output on this family: the speed ratio prices a wrong answer against a right one. The committed README's framing ("a measured, reproducible improvement over something the repository already has (`lattice.rs`)") sets up a degenerate baseline: against a non-functioning baseline any working routine is an infinite improvement. AGENTS.md §15 requires the fastest external implementation as the reference; that arm exists (fplll) and shows 96×–694× **against** compress at every measured dimension. Under "The rule: boundary, table, ratio" §3 this is a **capability added** (new correct output) with an **engineering ratio to the reference of 1/96 to 1/694**, not "supported".
- **Class:** wrong (as a classification), relabelling risk.
- **Fix:** replace the README H1 row and the RESULTS "Speed" table by one §2 table: arm | exact-reduced? | p recovered? | wall | ratio to fplll. Mark hp rows "output invalid (not reduced)". Drop or footnote the compress/hp ratio.

### 4. HIGH (wrong, known and uncorrected): `rsaorc/RESULTS.md` line 133 still states a number the raw data contradict, and the "generated" file hand-codes it

- **Evidence:** `rsaorc/RESULTS.md` line 133 "between -100 and -134 at n = 10^5"; `tools/rsa_oracle/make_results.py` line 381 (hard-coded string); `rsaorc/VERIFY.md` round 2: raw gives −100.0 to −133.6 (A) and −112.3 to −138.4 (B).
- **At fault:** the number (−134 should be −138), and the method: `make_results.py` docstring says "no number is typed by hand" while this one is. The README correctly reports the round-2 FAIL; the file is nonetheless still wrong at review time.
- **Class:** wrong (immaterial to any hypothesis outcome, material to the "generated from raw" guarantee).
- **Fix:** compute the range from `servers[*].drift_first_vs_second_half` in `make_results.py`, regenerate, request round 3.

### 5. HIGH (unsupported control): the H3 headline "1 us detected at n = 10^5" is one run, and its D = 0 control ran under a different host load produced by this workflow's own parallel lanes

- **Evidence:** `rsaorc/repair/run.log`: `planted1_n2` 04:42:14–04:51:44 (loadavg at start 3.4), `planted0_n2` 04:51:44–05:00:45 (loadavg at end up to 6.5 on 4 vCPUs). `coprsa/VERIFY.md`: the COPRSA verifier ran 04:40–05:00 including a 6 min 01 s `cargo build --release` and two 90 s panel re-runs; `factexp/RESULTS.md`: the FACTEXP run and verifier re-runs at 04:55–05:00. The n = 10^4 planted ladder (04:11–04:22) overlapped the COPRSA final panel (04:07–04:16) and the H3 fplll timing (runner built 04:17). RESULTS.md attributes the load to "other agents' jobs"; it was the COPRSA and FACTEXP lanes and their verifiers.
- **At fault:** "D = 0 control 0/12 flagged … D = 1 us flagged 12/12 at n = 10^5" (README row, RESULTS "Headline"). Arms were run sequentially, one run each at n = 10^5, under a load profile that changed between arms. Interleaving protects the within-run class contrast (both classes see the same load), so the flags are second-order sensitive; but the resolution claim is one run deep, its control is not load-matched, and the realised-shift and z calibration (valid robust sd 27205 vs 28788 ns) are load-dependent. The card's confounder list ("pinned CPU, fixed frequency where the host allows") was not met and the lanes were not scheduled apart.
- **Class:** unsupported (replication and control matching), not wrong.
- **Cheapest test:** on an idle host, three interleaved pairs (D = 0, D = 1, D = 0, D = 1, …) at n = 10^5, fresh manifest; or block-randomise D across runs. About 60 min of loopback traffic.

### 6. MEDIUM (unsupported as an instrument property): the reported "resolution" is a property of the 21-pair Bonferroni rule, not of the detector

- **Evidence:** `rsaorc/RESULTS.md` H3 table: at n = 10^4, D = 1 us is 0/36 pairwise flagged in 3 replicates while the secondary Friedman test rejects in all three (p = 3.8e-6, 0.013, 7.3e-6) and the D = 0 control's Friedman is 0.5 / 0.63 / 0.29. `run_panel.DELAYED` and `detector.analyze`: the planted hypothesis is a two-group contrast (4 delayed classes vs 3 not), tested as 21 pairwise Mann–Whitney tests at α = 0.001/21 (z ≈ 4.07), each using about 1/7 of the pooled sample.
- **At fault:** "Resolution in nominal D at n = 10^4: between 1 and 3 us" and "at n = 10^5: at most 1 us". The instrument demonstrably sees 1 us at n = 10^4 under its own secondary test; the preregistered rule throws away roughly a factor 3 in power. As "what the lab can and cannot see" (card H3) the number is biased conservative by that factor. For H2-style negative controls, where the class structure is unknown, the pairwise rule is the right one; for H3 it is not.
- **Class:** unsupported (as stated), with the correction visible in the same table.
- **Fix:** preregister a pooled delayed-vs-not Mann–Whitney (or Friedman) as the primary H3 test in a fresh manifest; rerun the n = 10^4 ladder only (about 10 min).

### 7. MEDIUM (unpriced / uncalibrated): the D axis is off by about 30 % at the 1 us point

- **Evidence:** `rsaorc/RESULTS.md` H3: realised shift 710 ns at D = 1 (n = 10^5), 635 ns pooled (n = 10^4); `rsaorc/VERIFY.md` round 2: `spin_us` in isolation adds 0.99 us at D = 1 and 2.98 us at D = 3; at D = 3 and 10 the realised shift matches D within 0.1 us.
- **At fault:** the headline unit "1 us" is nominal; the measured shift the detector flagged is 0.7 us and nobody knows where the 0.3 us went (RESULTS: "not investigated"). The server-side cost of the planted delay is never measured; only the client round trip is.
- **Class:** unpriced.
- **Fix:** have `server.py` record `perf_counter_ns` around the handler per request and write it into the raw record (`save_raw` has room for one more i32 per cell); report realised D from the server side. A one-line change plus a rerun of D = 0 and D = 1 at n = 10^4.

### 8. MEDIUM (card defect, unsupported): the FACTEXP S3 protocol cannot be executed by its own control arm

- **Evidence:** `LEAD-2-FACTEXP` "Cheapest discriminating test" (RSA-100, -110, -120, -129 as instances; control `crax qs`; budget 1 CPU-day); `factexp/RESULTS.md`: `crax qs` refuses RSA-100 (330 bits) without `--force`; `docs/CRAX.md` "60 digits about 16 s" (quoted, not measured here); measured control slope 0.025 log2(s)/bit at 60–120 bits against the L[1/2, 1] local slope of about 0.14 (verifier's arithmetic, which I checked: d/d(bits) log2 L[1/2,1] at 120 bits = (ln ln N + 1)/(2√(ln N ln ln N)) = 0.141).
- **At fault:** a claimed method that does not finish RSA-129 in 1 CPU-day "fails S3", but the control cannot finish it either (QS at 129 digits was a multi-month computation in 1994; `crax qs` at 60 digits is 16 s by the doc, so RSA-100 alone is far above a CPU-day on the doc's own curve). The control's measured slope at the sizes it can run is startup/parameter-dominated and "not usable" by the implementer's own reading. So S3 as frozen has no control slope at any size.
- **Class:** unsupported (the screen's calibration arm), card defect.
- **Cheapest test:** `crax qs --force` and `crax gnfs` on RSA-100 under a 1 CPU-day cap; report whichever finishes and its slope from 150, 180, 210 bits. Amend S3's size panel to sizes where the control slope is within 20 % of L[1/2].

### 9. MEDIUM (unsupported control): the COPRSA negative control is too far from the bound to catch a small leak, and the "fails beyond N^(1/4)" clause is evaluated only where failure is forced

- **Evidence:** `coprsa/make_seeds.py` NEG_K = [112] (144 unknown bits); RESULTS.md: finite (m, t = m) bound 108.9 / 113.0 / 115.7 unknown bits at m = 3 / 4 / 5, asymptote 127.9; edge scan (not preregistered) u = 118, 120 fail 0/8 at m = 5. I checked one edge cell from `results.jsonl`: at m = 5, u = 116, `b0_log2` = 1277.6 against `pm_over_sqrt_d_log2` = 1277.4 and recovery still succeeds, so the reach edge sits slightly past the sufficient condition, as expected.
- **At fault:** "Negative control k = 112: 0/144 (+0/27)" is 28 bits past the finite bound at m = 5; a routine that leaked a few bits past the bound (or a fixture leak that only helps near the edge) would pass it. The clause "fails for |x| > N^(1/4) on every instance holds: all cells with u ≥ 120 failed" is vacuous: every such cell is beyond the finite bound, so failure is forced by the lattice, not tested as a property of the routine. The real negative evidence is in the post-hoc edge scan.
- **Class:** unsupported (control design); the data to repair it already exist.
- **Fix:** amend the card: negative control at u = finite bound + 4 bits per m; add a per-cell garbage-`p_high` arm (the unit test `partial_p_fails_beyond_reach_and_never_leaks` does this once at 256-bit). Promote the edge-scan cells to the preregistered panel in a fresh manifest.

### 10. MEDIUM (unpriced provenance): the H3 fplll comparison is reproducible from `h3_fplll.json` but not from source

- **Evidence:** `coprsa/h3_fplll.py` lines calling `/tmp/.../scratchpad/compress_runner` (no source in repo; binary built 04:17, before the last `lattice.rs` edit at 04:29); synthetic N from `random.Random(7)`, outside `seeds.json`; fplll output never checked for reducedness; fpylll 0.6.4 installed from PyPI at run time with no wheel hash recorded; fplll timing in-process (matrix conversion excluded, good), compress timing via the runner's own `wall_s` (definition unknown).
- **At fault:** "fplll is 96x–694x faster" (README H3 row). The direction and magnitude are not in doubt (the panel binary's own compress times agree with the runner's to within noise: 6.43 s vs 6.5–6.9 s at 2048-bit m = 4), but the arm is unreproducible as an experiment.
- **Class:** unpriced / provenance.
- **Fix:** add an `h3` subcommand to `coprsa_panel` that writes the lattice and its own timing; take the synthetic N from a manifest stream; record `pip hash` of the wheel; run `LLL.is_reduced` on fplll's output.

### 11. MEDIUM (latent defect, unrecorded): `lll_reduce_hp` and `lll_reduce` return `Ok` on unreduced bases; no problem record exists

- **Evidence:** `results.jsonl` (my count): hp exactly reduced 14/564 at N ≥ 511 bits; addendum: hp fails 0/3 at 384-bit N, m = 4 (entries about 1.5k bits), works at ≤ 256-bit N. `coprsa/VERIFY.md` (b)6: identical behaviour in HEAD's `lattice.rs`, so it is not an artefact of the refactor. `problems/` has no record for it; `hnp_ecdsa` callers trust `Ok`.
- **At fault:** README "the baseline fails on precision silently: neither routine reports an error". True, and a correctness hazard for every existing caller outside the P-521 HNP envelope. AGENTS.md "Name the obstruction" asks for a `problems/<slug>.md` for a blocker that will recur; this one recurs the moment anyone calls hp on entries above about 1.5k bits.
- **Class:** procedural (the finding itself is correct and well evidenced).
- **Fix:** `lll_reduce_hp` runs `is_lll_reduced` on exit and returns `Err("not reduced at this precision")` on failure (cost: one exact Gram–Schmidt, negligible at dim ≤ 30); run the `hnp_ecdsa` P-521 fixtures through `is_lll_reduced` to confirm the envelope; open the problem record.

### 12. MEDIUM (unsupported certificate independence): raw records hold booleans, not the recovered p or the reduced basis, and the exactness certificate shares code with the routine it certifies

- **Evidence:** `coprsa_panel.rs` `cell_main` writes `success`, `verified_pq_eq_n`, `matches_true_p`, `lll_reduced_exact` (bools); `lattice.rs`: `is_lll_reduced` and `lll_compress` both call `int_gs` / `int_gs_is_reduced`. `coprsa/VERIFY.md` N7 and (b)3: the verifier covered this with `fractions.Fraction` Gram–Schmidt on five fresh lattices and fpylll reach on RSA-155.
- **At fault:** "exactly LLL-reduced … 564/564" rests on the same `int_gs` as the routine's own stopping test; a bug there passes both. The verifier's five-lattice check is the only independent evidence, and it is not in the repository.
- **Class:** unsupported (independence), mitigated.
- **Fix:** store `p` (decimal) and `b0` in each record; dump the reduced basis for a 2 % sample and run fpylll `LLL.is_reduced` on it in `analyze.py`.

### 13. LOW (wording): verifier verdicts attached to tests that did not run; load attributed to "another agent"

- **Evidence:** README table rows "FACTEXP | P1, P2, S1-S4 | Not run | PASS_WITH_NOTES"; "RSAORC H1 Not tested | FAIL"; coprsa/RESULTS.md "load average 2.5–2.9 from another agent compiling in the same checkout".
- **At fault:** a PASS on an untested hypothesis reads as support; the load was this workflow's own lanes (finding 5).
- **Fix:** "n/a" in the verdict column for untested rows; name the concurrent lanes.

### 14. LOW (preregistration drift, disclosed): every lane departed from its card and no card was amended

- **Evidence:** COPRSA: panel re-centred (k 144..112 for 272..248), "8 seeds of revealed bits" collapsed to repeated timings, positive control replaced post hoc (`seeds_addendum.json`), edge scan post hoc, H2 threshold ("within 4 bits at m = 5") shown unreachable by the t = m determinant bound — a derivation available before freezing. FACTEXP: 4 replicates not 8, no `<claim-id>` stream, mirrored not ABBA, analyst unmasked, three post-hoc hypotheses. RSAORC: stage-2 skip list, 120 s rule, conditional ladder, resolution rule and D = 0 pass rule all written after the v1 data; card's A/A arm (two rustls servers) replaced by planted expected-same pairs. All disclosed in the RESULTS/VERIFY files.
- **Class:** procedural; none of it hides a number.
- **Fix:** a "Deviations and amendments" section in each card, in the commit of finding 1; a fresh held-out manifest before any number is cited as a card outcome.

### 15. LOW (independence and knowledge-base rule): the COPRSA verifier is a subagent of the implementer's session; KB-first not done

- **Evidence:** `coprsa/VERIFY.md` line 5 "an adversarial subagent of session `session_01AXUKfTMFu4ffewxzax273n`" (the README's author session); `rsaorc/VERIFY.md` says "separate session". README "Prior-art check": `research-kb` unreachable, grep fallback only.
- **At fault:** AGENTS.md "Model tiers" expects red-team/validator in their own sessions; the "tooling gap" and novelty statements (`lattice.rs` only, no Coppersmith command) are grep-level.
- **Fix:** rerun the KB queries (positive and negative forms) when the server is back and add the receipt; note the verifier lineage in the README table.

### 16. LOW (unresolved observation, correctly labelled): the cryptography/OpenSSL Friedman signal is most simply explained by plaintext length, not padding validity

- **Evidence:** `rsaorc/RESULTS.md` "Separate observation": pairwise null, Friedman p = 5.1e-4 (A) and 1.0e-4 (B) at n = 10^5 with `empty_msg` and `other_len` lowest on both servers; `detector.py` classes: those two are the conformant blocks with 0- and 100-byte messages against 32 bytes for `valid`.
- **At fault:** nothing claimed; but if pursued it is a disclosure-governed path (card H2 falsification clause) and the cheapest discriminator is not in the plan.
- **Cheapest test:** rerun the correct arm with every conformant class carrying a 32-byte message (set `L_OTHER = 32`, give `empty_msg` 32 bytes); if Friedman goes null, the signal is Python-side length dependence, not an oracle on validity.

## Checklist against the review rules

| question | COPRSA | FACTEXP | RSAORC |
|:--|:--|:--|:--|
| obstruction named | finite-m reach gap (yes); compress cost scaling (**no**, finding 2); hp silent Ok (yes, no problem record, finding 11) | control slope unusable (yes); S3 control infeasible (**no**, finding 8) | path asymmetry (repaired); rule power (**no**, finding 6); D calibration (noted, not pursued, finding 7) |
| boundary / reference stated | fplll named and measured (yes); `flatter` not measured | GNFS slope named; no control at usable sizes | card's rustls/Go targets not built; A/A replaced |
| one table, one unit, ratio column | no single table; ratios split across H1/H3 (finding 3) | yes (slope + CI, both arms) | yes per run; one run per n = 10^5 arm |
| every arm priced incl. reference | construction, reduction, recovery timed separately; fplll conversion excluded; runner unpriced (finding 10) | wall + CPU + process floor | wall + client CPU + server CPU; server-side delay cost unmeasured (finding 7) |
| falsification target declared before run | yes; H2 target unreachable by construction; H3 dim ≥ 80 untested | S1–S4 frozen; post-hoc labels | yes; resolution rule written post v1 (disclosed) |
| scope | public RSA-155, synthetic | synthetic | loopback, seeded throwaway key |
| raw data reproduces report | verifier: 0 mismatches on 327/1782 re-run, all headline numbers; my recount agrees on 564/14/0, 0 leaks, 0 volume violations | verifier: all numbers; two re-runs within noise | verifier: 27/27 raw sha, 0 analysis mismatches; one hand-typed number wrong (finding 4) |

## What I did not do

No experiment rerun, no file edited except this one, no `lessons` entry in this repository (the red-team ledger is in the sibling `crypto` checkout; an outcome record was written there). The crypto repo's AGENTS.md sections "Preserve scope and report evidence", "Name the obstruction", "The rule: boundary, table, ratio", "Compare against the fastest external implementations" and "Model tiers" were read before this review.
