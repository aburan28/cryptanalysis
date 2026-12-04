# Resume: cryptanalysis @ claude/upbeat-darwin-pckteq

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone. -->

## Goal
Improve the binding cost of **genus-3 hyperelliptic** index calculus in the
`ca-ic hec` engine (user objective: "plane quartics and hyperelliptic index
calculus speed ups for genus 3"). The plane-quartic (Picard) half was improved
by automorphism folding (~1.20×, merged PR #2253). The hyperelliptic half is
still unimproved. Draft PR #2258.

## Lead / hypothesis
The fold was null on hyperelliptic *walk* relations because the cost there is
the irreducible dense-core linear algebra (~8.5 % of the factor base at all
reachable q; confirmed at a forced q≈16 600 in the fold evidence), which the
involution's ±1 relabelling cannot shrink. Hypothesis: a **sparse
linear-algebra solver (block Lanczos / Wiedemann over Z/N)** behind the
existing dense Gaussian path reduces the walk-relation matrix cost and the
end-to-end wall for hyperelliptic genus 3. Kill criterion: if the diagnostic
shows the dense LA does *not* bind wall-clock at the largest reachable q
(as with quartic-y4, where LA is negligible), the lever is recorded as a
frontier finding and stopped with evidence.

## Spec
Frozen protocol to be written at research/hec-sparse-la-20261204/PROTOCOL.md
(not yet created). Follows docs/lead-testing/PROTOCOL.md and
docs/experiment-seeds.md: pinned fields/seeds, interleaved paired arms
(dense vs sparse), A/A noise floor, matched-rho reference, every log verified
by scalar multiplication. Prior evidence:
suite/docs/highgenus/evidence/fold-genus3-20261203/ (fold A/B, dense-core
bottleneck localization).

## State
- Branch reset to origin/main (52d730c) after #2253 merged; ACTIVE.md line +
  draft PR #2258 opened; subscribed to PR activity.
- `ca-ic` release binary built (exit 0) at the current head.
- DIAGNOSTIC NOT YET RUN. Next action: measure dense-LA wall share at the
  largest reachable hyperelliptic q.
- Engine facts from the fold work: hyperelliptic uses walk (Enge–Gaudry)
  relations; dense switch at DENSE_SWITCH_ENTRIES=40e6 / DENSE_SWITCH_ROW=400
  (suite/src/highgenus/sparse.rs); stats key `dense_columns`; engine refuses
  p whose factor base exceeds fb-cap 12000 unless --fb-cap/--force; size
  instances with --n-bits.

## Next steps
1. Diagnostic: `./target/release/ca-ic hec run --model hyperelliptic
   --source jacobi --n-bits <largest feasible>,56 --seed 1 --json` and read
   the report's timing/op breakdown (relation collection vs dense LA, the
   `dense_columns` and solve field-mul share). Push q up with --fb-cap/--force
   to the largest the container memory allows (watchdog/kill-on-OOM).
2. Decide: if dense LA wall share is large → implement sparse solver; else →
   record frontier finding, stop lever with evidence.
3. If implementing: block Lanczos/Wiedemann over Z/N in sparse.rs behind the
   dense path; unit tests; frozen paired A/B; bench.record/v1; results index.

## Runs in flight
none

## Stop and success conditions
Success = any verified, measured improvement over the current dense-path
hyperelliptic baseline (owner success criterion; relabelling/accounting
excluded). Stop = improvement landed and checked, OR diagnostic shows no
headroom (frontier finding recorded), OR a concrete blocker after alternatives
investigated. Budget: keep diagnostic to minutes; gate the implementation on
the diagnostic result. All results [pcc:unverified]; no headline speed claim
without isolation + A/A + positive controls + independent replay.

## Open questions
- Largest hyperelliptic genus-3 q reachable in this container before OOM, and
  whether the dense core there is big enough that sparse LA wins (at toy q the
  dense block may be small enough that dense elimination is already fast and
  the wall is relation-bound).
