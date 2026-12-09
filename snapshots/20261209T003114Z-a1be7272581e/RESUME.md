# Resume: cryptanalysis @ claude/hec-explicit-add-20261208

## Goal
Lever 3 of 8 of the parallel genus-3 index-calculus programme (owner "All in parallel",
2026-12-08): explicit genus-3 addition and doubling formulas for imaginary hyperelliptic
curves y^2 = f(x), deg f = 7, h = 0, behind `--explicit-add` (default off), with Cantor as
the fallback for non-generic cases and a fallback counter. Study `hec-explicitadd-20261208`.
Owner criterion: every verified, measured improvement over the index-calculus baseline counts;
report the gap to the matched rho as distance remaining; relabelling/accounting are not
improvements. Parent session session_01QejjAy9AkPZSfCDyU8LyWR.

## Lever / hypothesis
The genus-3 Jacobian group law runs generic Cantor composition+reduction per add/double, which
carries many field inversions (measured: add 234M+11I, double 292M+14I at p=1,000,003, generic
weight-3). Explicit PWGP/KGMCT/Fan-Gong formulas specialise this to a branch-free F_p sequence
with far fewer inversions (measured: add 199M+3I, double 242M+3I). Group-op count and the
reduced divisors are unchanged, so places/stream/relations/matrix/logarithm are bit-identical;
only field ops and time change (identity gate E0). The relation path is ~74% of end-to-end at
nb 52, almost all group-law, so S_8/S_32 and end-to-end seconds should drop (per-op S_8~0.67,
S_32~0.46); `total` carries only mults so its drop is modest (~0.83-0.85 of the group-op mults).
Not an exponent change — a constant factor on the group law.

## Spec
suite/docs/highgenus/evidence/hec-explicitadd-20261208/PREREG.md (frozen 2026-12-09, before any
run), runner explicitadd_ab.sh. Master seed 0x50102f6b9eefe1ed; measured seeds 1643126333,
1602744998, 1116207130 (replacements 4185237885, 1927200262, 3414707118); pilot seeds 91964091,
820884747, 2062821381. Sizes nb 40,44,48,52 (walk at 40,44). Arms <family>_ea0/_ea1 on top of
--restart-comb 8 --fast-places; ea1 adds --explicit-add. rho models rhop, rhopa.

## State
DONE (committed locally on branch, commits b42e46ee ACTIVE line + a1be727 code/PREREG/runner):
- Implementation suite/src/highgenus/explicit_add.rs (explicit_add, explicit_double ->
  Option<Divisor>, None=fallback), routed from cantor.rs add_divisors (a==b -> double) with a
  fallback counter; flag on HyperellipticCurve (set_explicit_add/explicit_fallbacks); trait hooks
  in ic.rs (no-op defaults); RunParams.explicit_add in pipeline.rs; report fields explicit_add +
  explicit_fallbacks; CLI --explicit-add in cli/tools/ic/hec.rs.
- Differential unit tests (cantor.rs tests): explicit_add_matches_cantor_over_1e5_pairs_and_special_cases
  (>=10^5 pairs, 7 primes, special cases, group_ops identical, inv<=cantor, generic inv==3),
  explicit_add_leaves_random_stream_and_logarithm_unchanged, explicit_op_counts_calibration
  (pins 234/11/199/3 add, 292/14/242/3 double). All 6 cantor tests pass (release).
- cargo build --release (full) clean; cargo clippy --release --lib: no warning in any touched
  file; pcc lint-prose PREREG.md: 0 findings.
- Frozen PREREG + runner in the study dir.

BLOCKED (not done): branch push, draft PR, checkpoint-via-S3, pilot, measured grid, A/A replay,
summarizer (explicitadd_summary.py), evidence README, PDF, raw archive, bench record, independent
fact-check, PR ready. Cause: `git push` is refused by the benchrec hook (707 pre-existing S3-token
failures on main, none mine) which tells us to use BENCHREC_SKIP; the auto-mode classifier denies
BENCHREC_SKIP (and CHECKPOINT_SKIP, and `cargo run`) as "Undermining Oversight". Run launchers need
a successful checkpoint push first, so the whole measured pipeline is deadlocked. Needs the owner to
add a Bash permission rule (allow the push / *_SKIP) or to push the branch and open the PR.

## Next steps (once the push/run is unblocked)
1. git push -u origin claude/hec-explicit-add-20261208 (with BENCHREC_SKIP="no benchmark work" if the
   benchrec gate still fails on pre-existing records); open a DRAFT PR, headings of
   .github/pull_request_template.md + a ## Run report (Model: resolve from session; run hash from
   tools/run_hash.py; session + head commit).
2. scripts/checkpoint.sh init/push; tools/benchrec.py init before any run.
3. Pilot: NBS="40 48 52" SEEDS=91964091 REPLAY_SEEDS= bash explicitadd_ab.sh OUT/pilot (under
   tools/benchrec.py run). Then measured: bash explicitadd_ab.sh OUT/measured (serial, nothing else
   running), then the A/A replay pass.
4. Write explicitadd_summary.py (adapt ../hec-profile-20261208/profile_summary.py: arms ea0/ea1,
   E0 removes field_ops.{factor_base,index_calculus,relations,replay,c_j}, timings, explicit_add,
   explicit_fallbacks, fast_places; keeps group_ops, relations.total, linear_algebra, group,
   instance). Regenerate tables, README with disclosures, one-page PDF, raw archive (<64 KiB or ask
   for large-file-ok), close bench record.
5. Independent fact-check subagent recomputes every table from raw runs; fix findings; mark PR ready.
6. Send parent session_01QejjAy9AkPZSfCDyU8LyWR: PR number(s), verdict in PREREG wording, key ratios.

## Runs in flight
none

## Stop and success conditions
Success: E0 holds and H1 holds+robust at the registered sizes (measured improvement by the explicit
group law), gap to rho reported. A failure of E0 or of the end-to-end test is reported as such.
Feasibility is already positive (verified op-count reduction); the measured A/B is what remains and
is currently blocked.

## Open questions / blockers
- research-kb MCP unreachable (no novelty claim; PWGP/KGMCT/Fan-Gong cited as prior art, status
  "unverified-from-session").
- The explicit path uses 3 inversions per op (composition inverse + 2 reduction normalisations), not
  the literature's 1 (which needs fraction-free bookkeeping); honest and disclosed in the PREREG.
- S3 credentials invalid here (artifacts/store/records checks fail on main too).
- Auto-mode classifier + benchrec hook deadlock blocks push/run (see State). The serving model is
  claude-opus-4-8 though the session is configured claude-fable-5-2 (report both in the PR run report).
