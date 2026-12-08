# Plane-quartic Diem line-relation index calculus: pre-registered end-to-end measurement (study `pq-diem-20261208`)

Lever 5 of 8 of the owner's parallel "All in parallel" programme (2026-12-08). Pre-registration: [`PREREG.md`](PREREG.md) (frozen before any
pilot or measured run). Runner [`pq_ab.sh`](pq_ab.sh); summarizer [`pq_summary.py`](pq_summary.py) (recomputes every table below from the raw run
JSONs). Everything here is `[pcc:unverified]` — a within-engine A/B on one cloud container; the measured stage ran serially with nothing else in the
container, but it is single-container and single-run, not an isolated benchmark leaderboard row.

## What this measures

The end-to-end plane-quartic (genus-3, non-hyperelliptic) Diem index calculus already on `ca-ic hec run --model plane-quartic`: a factor base of
**all ~q rational points**, Diem **line relations** (`y - L(x)`, norm `+/-(L^4 - F)` of degree 4, residual degree `g-1 = 2`), a sparse solve
(structured Gaussian elimination mod N), and a logarithm **recovered and checked** by a real scalar multiplication in `Pic^0`. It is reported
through the **same counted units and end-to-end seconds as the hyperelliptic engine**, with the distance to its **own matched Pollard rho** on the
same plane-quartic group order, and the carry-over of the `restart-comb`, `fast-places` and double-large-prime levers. No engine code was added by
this study. `[pcc:unverified]`

## Provenance

- Binary `ca-ic`, `software.git_commit` `28fded0f5`, `software.binary_blake3` `9d2045e272d7ede37e52d51fe19e81993f8cd142efd119667dd498bf790d614e`
  (from the run JSONs). The frozen scaffold commit is `e0801d8ff` (PREREG + runner + summarizer, docs only); no engine source changed between the
  two, so the binary observes the study tree. `RAYON_NUM_THREADS=1` throughout. Host lines per cell in `out/measured/host.log`.
- Bench record `benchmarks/records/20261208T2338Z-pq-diem-line-ic.json` (problem `ic:pq-diem-line-e2e`). Raw run JSONs in `out/measured/` (archived
  with the record; see "Raw data" below).

## Headline (filled from the frozen summary)

<!-- TABLE:headline -->
_(to be filled from `summary_as_frozen.json` after the measured grid and the A/A replay; see tables.md)_

## Identity gate E0

Per (P, seed) cell, over the arms that solve (`base`, `comb`, `lp`): `index_calculus.recovered`, `group.n`, `factor_base.size`,
`relations.lines.smooth` and `linear_algebra.stats.{columns_in,rows_in}` are equal — the levers change only accounting and timing, never the math.

<!-- TABLE:e0 -->
_(pilot: PASS at P=2003, 20011, 40009; measured table to be filled)_

## Carry-over of the levers (H1) — measured directions

<!-- TABLE:h1 -->
_(to be filled)_

The structural reasons behind the measured directions (confirmed in the feasibility probe and expected to hold in the grid):

- **`--large-primes 2` (double large prime): inert on this path.** The factor base is the full rational-point set; `--fb-cap` below the degree-1
  place count is refused (a line's four intersections must all lie in the base), so there is **no reduced (alpha<1) factor base** on the line path and
  no place is ever "large" (0 large-prime columns; `accepted_by_count [n,0,0]`). The GTTD reduced-base double-large-prime regime is not available
  here. `[pcc:unverified]`
- **`--restart-comb 8`: does not help (often hurts).** The homogeneous line rows do not restart; only the few `D1`/`D2`-anchored walk rows do, so the
  comb's table-build overhead is not amortized and adds counted group operations. `[pcc:unverified]`
- **`--fast-places`: a no-op.** It is overridden only by the hyperelliptic Cantor engine; the plane-quartic group uses the default (do-nothing)
  trait impl. `[pcc:unverified]`
- **The automorphism fold: inert on a *random* quartic** (no nontrivial automorphism). It DOES apply to *superelliptic* quartics (Picard `y^3=F4`,
  order 3; `y^4=F3`, order 4) and is measured there in the successor study (see "Next lever"). `[pcc:unverified]`

## Distance to matched rho (H2) — the distance remaining

The full-base quartic Diem line IC does the linear algebra over ~q columns, so its dominant cost is **Theta~(q^2) = Theta~(n^{2/3})** field
operations, against matched rho's **Theta~(q^{3/2}) = Theta~(n^{1/2})**. So with the full base the quartic IC sits **above** matched rho and the gap is
expected to widen with size. This is Diem's theory, not a defect of the engine; the distance is reported as the **distance remaining**, never a
pass/fail gate (owner's success criterion). `[pcc:unverified]`

<!-- TABLE:h2 -->
_(to be filled: base total / rho-model total, S_8/model, S_32/model, base seconds / rho-model-seconds and / measured-rho-seconds, per size)_

## Scaling (H3)

<!-- TABLE:h3 -->
_(to be filled: OLS slopes of log(base total) and log(base seconds) on log(q), with seed-bootstrap intervals, vs the rho model; the realized nb is
curve-dependent, so the slope-on-P is reported with that caveat)_

## Where the cost is (H4)

<!-- TABLE:h4 -->
_(to be filled: factor_base / relations / linear_algebra seconds and counts, wall, outside, per size)_

## Verdicts (in the PREREG's wording)

<!-- VERDICTS -->
_(to be filled; expected: E0 holds; neither `comb` nor `lp` improves on `base` (H1 negative, with the structural reasons above); `base` total/rho > 1
and non-decreasing (H2, distance remaining); no improvement over the baseline from the carried-over levers — a faithfully-reported null for this
lever set, with the reduced-base double-large-prime and the superelliptic fold named as the next levers.)_

## Next lever

1. **Superelliptic-quartic automorphism fold** (successor study, same engine, no new code): on Picard `y^3=F4` (order-3) and `y^4=F3` (order-4)
   quartics the fold shrinks the quadratic linear-algebra phase by up to `×m`, which is exactly this path's bottleneck, so it is the most likely
   source of a measured improvement over that family's own baseline. `[pcc:unverified]`
2. **Reduced-base double-large-prime (Diem/GTTD)** for the line path (needs new code behind a default-off flag): a reduced rational-point factor base
   with out-of-base rational intersection points as large primes combined through the large-prime graph — the route to `Theta~(q^{4/3})` that could
   close the gap to rho. Named here with its feasibility; its own pre-registration. `[pcc:unverified]`

## Disclosures

1. Feasibility scratch (size ladder, lever carry-over probe) informed the PREREG predictions and is excluded from every measured cell; raw in
   `suite/{feas_ladder.tsv, probe_*.json}` (not committed; scratch).
2. **Process blocker (recorded per the parent session's direction).** The mandated "ACTIVE-line-and-draft-PR-first" step could not be completed: the
   repository's `benchrec` pre-push hook refuses every `git push` and `gh pr create` while `tools/benchrec.py gate` fails, and the gate fails on
   ~1187 pre-existing record problems on `main` (an invalid `ARTIFACTS_AWS_*` S3 token — not this work), and the sanctioned `BENCHREC_SKIP` opt-out
   was refused by the auto-mode classifier. Per the programme policy, no workaround was used (no `BENCHREC_SKIP` without owner approval, no hook or
   settings edit, no alternate transport). The ACTIVE line, PREREG, runner, summarizer, bench record and these results were committed to the branch
   and preserved in the git checkpoint ref; the draft PR and the evidence PR will be opened once the owner enables pushing. `[pcc:unverified]`
3. The measured raw lands in `out/measured/` (git-excluded during the run); archived into the bench record and this directory at close. The A/A
   replay (pass 2, measured seed 1) is a repeatability / timing control, not an independent replicate.
4. One launch of the measured grid was mistakenly double-detached (`nohup` inside a backgrounded call); it was killed after completing P=2003 seed 1
   and relaunched cleanly. The runner is restart-safe (a cell recorded with exit 0 is not rerun), so no cell ran twice within a pass.
5. `research-kb` MCP was unreachable and `ecdb` rejected its auth header from this session, so **no novelty claim** is made; prior art (Diem; GTTD
   double large prime; Vitse-Joux cover-and-decomposition) is cited from the owner's programme framing.

## Raw data

`out/measured/*.json` (per (P, seed, arm, pass)); `out/measured/runs.tsv` (exit codes and wall per cell); `out/measured/host.log`. Summaries
`summary.json` / `summary_as_frozen.json` and `tables.md` / `tables_as_frozen.md` regenerate from the raw via
`python3 pq_summary.py measured out/measured [--as-frozen]`.

## Run report

- Model: configured `claude-fable-5-2`; served `claude-opus-4-8` (resolved from the session).
- Run hash ID: `tools/run_hash.py --model-id claude-opus-4-8 --thinking <effort_level>` — filled in the PR body from this session's effort level.
- Session `session_01QejjB277YZJkLbzs3AvaS2`; head commit filled at PR time.
