# Resume: cryptanalysis @ claude/pq-diem-lines-20261208

## Goal
Lever 5 of 8 of the owner's parallel "All in parallel" programme (2026-12-08):
plane-quartic (genus-3, non-hyperelliptic) Diem plane-curve (line) relation
index calculus. Study name `pq-diem-20261208`. Deliver an end-to-end
plane-quartic IC run (factor base of rational points -> Diem line relations ->
sparse solve -> logarithm recovered and checked) measured through the SAME
counted units and end-to-end seconds as the hyperelliptic engine, over sizes
comparable to nb 40-52 where feasible, with its distance to its OWN matched
Pollard rho on the same plane-quartic group order; and test whether the comb,
fast-places and double-large-prime levers carry over. Owner criterion: every
verified, measured improvement over the quartic path's own baseline is a
success; a null/negative is reported faithfully with evidence; distance to rho
is the distance remaining, not a pass/fail gate.

## Lead / hypothesis
(and what the feasibility step already found; scratch, not evidence)
The end-to-end path ALREADY EXISTS: `ca-ic hec run --model plane-quartic`
(engine `suite/src/highgenus/quartic.rs` implementing `LineModel`; line
relations in `suite/src/highgenus/lines.rs:308 collect_line_relations`; generic
`run_with` in `pipeline.rs`). So this study is its pre-registered measurement
(brief: "if the end-to-end path already exists, the study is its pre-registered
measurement and the improvement over its own baseline").

Feasibility findings (binary built at commit 28fded0f5, sha in
`feas_ladder.tsv`; RAYON_NUM_THREADS=1; scratch):
- Factor base = ALL ~q degree-1 rational points. `--fb-cap` below the degree-1
  place count is REFUSED ("smallest factor base (B=1) has about 2^k places"):
  the line path structurally needs the full base (a line's 4 intersections
  must all lie in the base). There is NO reduced (alpha<1) factor base on the
  line path.
- Therefore `--large-primes 2` is INERT on the line path: at p=1009 it formed
  0 large-prime columns (`accepted_by_count [987,0,0]`), IC cost identical to
  baseline. The GTTD double-large-prime regime (reduced base + large primes) is
  not available on the quartic line path as implemented.
- `--restart-comb 8` carries over mechanically but HURTS (ic group_ops
  1513->2492 at p=1009): the comb overhead is not amortized (only ~6 anchored
  walk rows; the homogeneous line rows do not restart).
- `--fast-places` is a no-op off the hyperelliptic Cantor engine (default trait
  impl does nothing; only HyperellipticCurve overrides it).
- the automorphism fold (`--no-fold` toggles it; help names "y -> zeta*y on the
  plane quartics") is inert on a RANDOM quartic (no nontrivial automorphism);
  only special families (Picard/superelliptic/Klein) have it.
- All arms recover the SAME logarithm and same group order (identity holds):
  p=1009 seed 5 -> n=59779, recovered 33149, verified, matches_planted, across
  baseline / largeprimes2 / comb8 / nofold.
- Matched rho works (`hec rho --model plane-quartic`, negation-map model;
  `--rho-automorphism` is hyperelliptic-only, refused). `--rho-predict-only`
  gives the cost model. At p=20011 the engine's own refusal text reports the
  matched rho cost (2^18.4 group ops for the 37-bit planted N).
- Reachable end-to-end IC-VERIFIED sizes: p=1009 -> nb 16-27 (~0.8-12 s),
  p=10007 -> nb 26 (fb 9999, ~10 s), p=20011 --fb-cap 25000 -> nb 37 (fb 20057,
  LA 4.4e9 mulmods, s_total 37 s, s_prep 17 s). LA mulmods ~ 11*fb^2, so nb ~44
  (p~70k) ~450 s, nb 48+ (p>=160k) exceeds a 1800 s single-run budget. So
  "comparable to nb 40-52" is reachable at the LOW end (nb ~37-44), with the
  ceiling disclosed.

Central measured picture (to be confirmed by the frozen grid): the full-base
quartic Diem line IC costs ~Theta~(q^2) = Theta~(n^{2/3}) (LA over ~q columns),
while matched rho is Theta~(q^{1.5}) = Theta~(n^{1/2}); so with the full base
the quartic IC is ABOVE rho and the gap WIDENS with size (Diem's theory). The
distance to rho is the distance remaining. The improvement lever that could
close it is a REDUCED-base double-large-prime (Diem/GTTD) on the line path,
which is NOT implemented (option (b): build behind a flag).

## Spec
`suite/docs/highgenus/evidence/pq-diem-20261208/` (PREREG.md frozen before any
pilot/measured run; runner `pq_ab.sh`; summarizer `pq_summary.py`). Binary
`suite/target/release/ca-ic`, built from this tree; sha256 recorded in the
bench record. Master seed 0x84d43085c1157a6e (= first 8 bytes of
sha256("pq-diem-20261208/master/v1")); measured seeds 3432585016, 1601178811,
2774610071 (replacements 2252159653, 1807873187, 3913834117); pilot seeds
1358957281, 1638567041, 2638818304.

## State
Done: survey (subagent report in session), feasibility ladder + lever
carry-over probe (above; raw in suite/{feas_ladder.tsv, probe_*.json, rho.json}
- scratch). ACTIVE line committed (aaaef095b); ledger bypass entries committed
(28fded0f5). PREREG/runner/summarizer: NOT yet written. No measured run yet.
No bench record yet.

## Next steps
1. Freeze PREREG.md (arms: baseline lines full-base; +comb; +largeprimes2 shown
   inert; matched rho rhop/rho; sizes nb ~26-44 by p ladder; identity gate =
   same recovered log + same n across arms; metrics total = linear_algebra.
   stats.mulmods + field_ops.index_calculus.mul, seconds_total, S_8/S_32 with
   field_ops.index_calculus.inv, distance to rho = total/rho-model and
   seconds_total/predicted; kill = identity gate fails or no verified recovery).
2. `tools/benchrec.py init ...` and ensure RESUME is checkpointed before runs.
3. Pilot (harness check), then measured grid (3 seeds, serial), A/A replay.
4. Summarizer regenerates tables from raw JSON; README with disclosures; 1-page
   PDF; raw archive (<64 KiB or `large-file-ok`); close bench record.
5. Independent fact-check subagent recomputes tables; fix; mark PR ready.
6. STRETCH / the actual improvement: implement reduced-base double-large-prime
   on the quartic line path behind a default-off flag (reduced rational-point
   base; out-of-base rational intersection points as large primes; large-prime
   graph combination), identity gate, unit tests, clippy; its own PREREG +
   measurement vs the full-base baseline. This is where an improvement over the
   baseline can come from.

## Runs in flight
none (feasibility probes finished).

## BLOCKER (surfaced to the user/parent)
Cannot push the branch or open the draft PR: the benchrec pre-push hook refuses
EVERY push because of 707 pre-existing benchrec problems across 108 records on
main (invalid ARTIFACTS_AWS_* S3 token; fails on main too), and the sanctioned
opt-out BENCHREC_SKIP=<reason> is denied by the auto-mode classifier as
"Undermining Oversight". Durability is safe meanwhile: the checkpoint hook
captures commits to the git checkpoint ref
refs/heads/checkpoints/cryptanalysis/claude__pq-diem-lines-20261208. Needs the
user: a permission rule allowing `git push` with BENCHREC_SKIP, or a restored
S3 token. research-kb MCP unreachable here (no novelty claim). ecdb MCP rejected
its auth header (403).

## Stop and success conditions
Stop after the measured stage and (if reached) the reduced-base-DLP attempt,
with the evidence PR(s) opened once push is unblocked. Success: the quartic
line IC end-to-end measurement is frozen, verified and robust at the reachable
sizes with its rho gap reported; the lever carry-over results (comb/fast-places
/double-large-prime) reported faithfully with their structural reasons; any
reduced-base-DLP improvement over the full-base baseline reported if achieved,
else the lever recorded as the named next step with evidence. Null/negative is
a valid faithfully-reported outcome.
