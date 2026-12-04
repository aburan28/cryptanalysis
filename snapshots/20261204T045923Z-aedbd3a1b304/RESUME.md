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
- DIAGNOSTIC DONE: hyperelliptic g3 LA is 80–91% of wall, growing; dense core
  ~8.8% of cols; mulmods ~ fb^3.1. Mean relation weight ≈ 25–50 (measured via
  new `input_nonzeros` stat) — walk relations dense (~50), vertical weight 2.
- CONCLUSION (model, native mulmod unit): sparse iterative solver loses —
  Lanczos 2·n·nnz ≈ 4.5× dense; Wiedemann 6·n·nnz ≈ 13× — because elimination
  exploits column sparsity, which dense relations don't penalize.
- IMPLEMENTED: scalar Wiedemann solver (suite/src/highgenus/sparse.rs
  `solve_log_wiedemann`, Berlekamp–Massey, mv over Ring), `--wiedemann` CLI
  flag, pipeline dispatch, `input_nonzeros` stat. Unit test
  `wiedemann_agrees_with_dense_on_planted_systems` PASSES (narrow+wide primes).
- NEXT: rebuild ca-ic (in progress), run paired A/B dense vs wiedemann
  (ab.sh, small sizes) to get the measured iterative-loss artifact, fill
  evidence README §4, bench record, finalize PR #2258 as a negative/frontier
  result. Successor lever = sparse relations via decomposition (deck).
- Engine facts: hyperelliptic uses walk (Enge–Gaudry) relations; dense switch
  DENSE_SWITCH_ENTRIES=40e6 / DENSE_SWITCH_ROW=400; engine refuses p whose fb
  exceeds fb-cap 12000 unless --fb-cap/--force; size with --n-bits A,B.
- research-kb UNREACHABLE this session (MCP not connected; scripts/research-kb
  has no executable / RESEARCH_KB_BIN unset) — blocker recorded; solver choice
  rests on standard public prior art (Wiedemann/Lanczos sparse DLP LA).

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
