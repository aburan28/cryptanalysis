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
STUDY COMPLETE (measurement). Commits on branch (durable via checkpoint ref;
NOT pushed - see BLOCKER): aaaef095b ACTIVE line; 28fded0f5 ledger bypass;
e0801d8ff PREREG+runner+summarizer frozen; 2dd0390b8 bench record open;
95f50638f draft README; e7efec724 measured results+analysis+report+bench close.

Measured grid finished: P in {2003,8009,20011,40009} x 3 seeds x 5 arms (pass 1)
+ A/A replay (pass 2, seed 1); 80 feasible cells exit 0. P=80021 dropped: all 3
measured + 3 replacement seeds refused (auto-order does not plant at ~49-bit
groups -> relation-lattice path, LATTICE_FB_CAP=2000 < 2^16.3 places); recorded
via the frozen no-instance rule (PREREG amendment 2026-12-09). Raw in
suite/out/measured/ (git-excluded) + archived suite/docs/.../pq-diem-20261208/
raw/measured-raw.tar.gz (42 KiB, 115 JSONs). Binary blake3 9d2045e2...0d614e
identical across all 115 runs.

Results (medians; [pcc:unverified]): E0 PASS at all 12 feasible cells.
H1 null (comb total ratio >=1.00 never robust; lp inert 1.00). H2 base total
49.6/26.7/85.9/133x matched-rho model (above rho every size; non-monotone in P).
H3 base total slope 1.99 [1.90,2.01] ~ Theta(q^2); rho-model slope CI too wide
to assert "grows more slowly". A/A: counted units identical pass1<->pass2.
No improvement over baseline from carried-over levers (faithful null).

Artifacts (all committed in e7efec724): PREREG.md (+amendments), README.md
(tables+verdicts filled), pq_summary.py (extended: H4/AA/bootstrap), make_visuals.py,
summary.json/summary_as_frozen.json, tables.md/tables_as_frozen.md, report.pdf/svg,
bench record CLOSED (status measured, 6 metrics), benchmarks/progress regenerated.

## Next steps
1. Fact-check subagent is running (launched this session) - recomputes every
   table from raw JSON independently; fix any discrepancy it finds.
2. Once push is unblocked (BLOCKER below): push branch, open DRAFT PR with the
   ACTIVE line (note it could not be draft-first - blocker), fill Run report
   (model, run-hash by effort, session, head commit e7efec724), mark ready.
3. Message parent session_01QejjAy9AkPZSfCDyU8LyWR with PR number(s), verdict,
   key ratios, blockers. (Parent id to confirm; brief said that session.)
4. SUCCESSOR STUDIES (named, their own PREREG + bench record; not started):
   (a) superelliptic-quartic automorphism fold (Picard y^3=F4 order-3, y^4=F3
   order-4): the fold divides the Theta(q^2) LA phase by m - the most likely
   measured improvement over that family's own baseline; no new engine code.
   (b) reduced-base double-large-prime (Diem/GTTD) on the line path: needs new
   Rust behind a default-off flag (reduced rational-point base; out-of-base
   rational intersections as large primes; large-prime graph). Route to
   Theta(q^{4/3}) that could close the rho gap.

## Runs in flight
none (measured grid finished; fact-check subagent running, light compute).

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
