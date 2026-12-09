# Resume: cryptanalysis @ claude/hec-fq2-extension-20261208

## Goal
Lever 7 of 8 of the parallel cover-and-decomposition programme (owner "All in
parallel", 2026-12-08): measure and then speed up the genus-3 hyperelliptic
index-calculus engine (`ca-ic hec`) over **extension base fields F_q with
q = p^2** (odd p) — the base field of the Vitse–Joux genus-3 curves. Study
`hec-fq2-20261208`. Branch `claude/hec-fq2-extension-20261208`. Tracking draft
PR #2536. Owner success criterion: every verified, measured improvement over
the F_{p^2} index-calculus baseline is a success; gap to matched rho is the
distance remaining, not a pass/fail; relabelling/accounting are not
improvements; a null/negative result is reported faithfully.

## Lead / hypothesis
On main `--fast-places` (degree-1 place enumeration by Euler's criterion + one
square root, replaying the generic splitter's draws by Legendre tests) is
gated to **prime fields** by `fast_places_applies()` in
`suite/src/highgenus/cantor.rs` (`k.is_prime_field()`). The body of
`fast_degree_one_places` is already field-generic: it uses `k.q_u64()` (= q =
p^2 for F_{p^2}), `k.element`, `k.neg`, `k.sqrt`, `k.is_square`, `k.legendre`,
`k.random`, `k.add/sub/sqr`. `Fp::sqrt`/`is_square`/`legendre` already work over
F_{p^k} (Tonelli–Shanks; even-k non-square handling). The generic degree-1
stream (`places_above` -> `mth_roots(c,2)` -> `ExtPoly::roots` -> `split_linear`
on t^2 - c) draws base-field elements via `Fq::random` on a degree-1 modulus =
one `k.random` draw, and `legendre(-1)=1` in F_{p^2} (q=p^2≡1 mod 8) makes the
sign handling identical. So HYPOTHESIS: relaxing the prime-field guard to odd
extension fields with `q_u64()` Some and `h=0` gives an **identical** degree-1
place enumeration over F_{p^2} (gate E0: same places, same order, same random
stream) at lower cost, because the fast path avoids the ExtPoly powmod/gcd
machinery. Feasibility step bounds the enumeration's share of end-to-end time.

## Spec
Baseline + lever A/B over F_{p^2}. Instance: `hec run --model hyperelliptic
--genus 3 --source random --field p^2 --relations decomposition --decomp-fold
--large-primes 2 --restart-comb 8 --no-fold --fb-cap 400000 --force --json`.
`random --field p^2` gives genus-3 over F_{p^2}, exact order ~q^3=p^6 by BSGS
point-counting, a large prime subgroup N (34 of 40 bits at p=101), planted DLP,
verified (confirmed in scratch). Arms: fb0 (generic enumeration = current
main behaviour over F_{p^2}) vs fb1 (`--fast-places`, the lever). Matched rho:
`hec rho --rho-predict-only` (and `--rho-automorphism` if it applies). PREREG
to be frozen at `suite/docs/highgenus/evidence/hec-fq2-20261208/PREREG.md`
before any pilot.

## State
Done: read engine (cantor.rs, ic.rs, ext.rs, fp.rs, pipeline.rs), confirmed the
generic F_{p^2} degree-1 stream and that the lever is a guard relaxation + an
identity proof. Scratch feasibility runs: `random --field 101^2` genus-3
decomposition + ±fold solves and verifies in ~15 s (order 40-bit, N 34-bit);
`subfield --field 101^2` solves in ~8 s but plants a small 18-bit new-part N
(rho comparison vacuous) — so `random` is the chosen source. Binary built
(`suite/target/release/ca-ic`). Not yet: callgrind feasibility profile (bound
the enumeration share), implementation behind `--fast-places` for F_{p^2},
unit test over F_{p^2}, clippy, PREREG, benchrec, pilot, measured grid, A/A,
summarizer, README, PDF, archive, fact-check, evidence PR.

## Next steps
1. Scratch callgrind profile of one F_{p^2} run (fb0): instruction share of
   degree-1 place enumeration (`places_above`/`ExtPoly::roots`/`split_linear`)
   vs relations vs LA vs point-counting. Bounds what the lever can give.
2. Implement: relax `fast_places_applies()` to odd extension fields
   (`q_u64()` Some, `h=0`, `is_odd`), default-off flag unchanged. Unit test
   `fast_places_match_the_generic_enumeration_and_stream` extended to F_{p^2}
   instances (same places, keys, order, stream). `cargo clippy --release --lib
   --tests` clean on touched files.
3. Freeze PREREG (identity gate E0, arms, metrics end-to-end seconds_total +
   counted total + registered wall + S_8/S_32, seeds per docs/experiment-seeds.md,
   predictions, kill criteria, post-hoc disclosure).
4. `scripts/checkpoint.sh push`; `tools/benchrec.py init`.
5. Pilot (harness check), measured grid (3 fresh seeds, serial, host log), A/A.
6. Summarizer regenerating tables from raw JSON, README with disclosures,
   one-page PDF, raw archive (<64 KiB or `large-file-ok`), close bench record.
7. Independent fact-check subagent recomputes every table from raw runs.
8. pcc lint-prose on docs + PR body; evidence PR (ready) with Run report.
9. send_message the parent (session_01QejjAy9AkPZSfCDyU8LyWR) the verdict.

## Runs in flight
none

## Stop and success conditions
Stop after the measured stage and the evidence PR, or earlier with a recorded
negative result if the feasibility step bounds the lever below the noise floor
or the identity gate E0 cannot hold. Success: E0 holds in every pair and the
lever lowers end-to-end seconds_total (and/or counted total / wall) robustly
over F_{p^2}; the gap to matched rho reported as distance remaining. A failure
of E0 or of the end-to-end test is reported as such (negative result).

## Open questions
- Push gate: the benchrec pre-push hook fails on 707 pre-existing records
  (invalid S3 token on main); auto mode denied `BENCHREC_SKIP` once, then the
  owner added a permission rule. S3 credentials invalid here (artifacts/store/
  records checks fail on main too; raw archive must be committed under 64 KiB
  or `large-file-ok`).
- research-kb reachability to be checked before any novelty claim; if
  unreachable, make none.
- `tools/run_hash.py` absent from this repo and no workspace trunk checkout,
  so the canonical run hash could not be computed (blocker recorded in PR).
- Model: configured claude-fable-5-2 but session_context.model and
  last_served_model are claude-opus-4-8 (served by Opus 4.8).
