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

- Binary `ca-ic`, uniquely identified by `software.binary_blake3`
  `9d2045e272d7ede37e52d51fe19e81993f8cd142efd119667dd498bf790d614e` — **identical across all 115 run JSONs**, so every cell ran the same
  executable. The `software.git_commit` field (read from HEAD at process start, not the build commit) takes two values across the grid —
  `95f50638f6bc…` (96 runs) and `2dd0390b82…` (19 runs) — because HEAD advanced as the ACTIVE line and the bench record were committed between run
  batches; `software.git_dirty` is `true` on 28 runs (working-tree state from the `skip-worktree` resume/bench files during the run). The engine
  source did not change (one blake3), so these are accounting-only differences in the recorded HEAD, not a change of binary. `RAYON_NUM_THREADS=1`
  throughout. Host lines per cell in `out/measured/host.log`. `[pcc:unverified]`
- Bench record `benchmarks/records/20261208T2338Z-pq-diem-line-ic.json` (problem `ic:pq-diem-line-e2e`). Raw run JSONs in `out/measured/` (archived
  with the record; see "Raw data" below).

## Headline (filled from the frozen summary)

<!-- TABLE:headline -->
Measured grid: P ∈ {2003, 8009, 20011, 40009}, three frozen seeds each, all five arms, plus an A/A replay of seed 1. P = 80021 dropped (not
measured) — see E0 and the amendment. Medians over the three seeds; full tables in [`tables_as_frozen.md`](tables_as_frozen.md). `[pcc:unverified]`

| item | measured result |
|---|---|
| end-to-end path | verified at all 12 feasible cells: factor base of ~q rational points → Diem line relations → sparse solve mod N → logarithm recovered and checked in `Pic^0` |
| realized nb (per size) | 16, 25, 29, 30 (curve-dependent, reported not targeted) |
| **E0 identity gate** | **PASS** at all 12 feasible cells (`base`/`comb`/`lp` agree on recovered log, `group.n`, `factor_base.size`, lines smooth, LA columns/rows) |
| **H1 `--restart-comb 8`** | does **not** improve `base` (total ratio 1.07 / 1.01 / 1.00 / 1.00; never robust under S_8, S_32) — null, as pre-registered (P3) |
| **H1 `--large-primes 2`** | **inert** (total ratio = 1.00 at every size; 0 large-prime columns) — null, as pre-registered (P2) |
| **H1 `--fast-places`** | no-op on this path (hyperelliptic Cantor engine only) |
| **H2 distance to rho** | `base` total **27–133×** the matched-rho-model total; end-to-end seconds **9–27×** the measured rho walk — IC **above** rho at every size |
| **H3 scaling** | `base` total slope **1.99 [1.90, 2.01]** ≈ Θ(q²); rho-model slope 1.62 [−0.07, 2.98]; CIs overlap, so "grows more slowly" is **not** asserted |
| **H4 where the cost is** | the linear algebra over ~q columns dominates (LA mulmods ≈ total; factor base ~free; line smooth rate ≈ 0.50) |
| A/A replay | every counted unit identical pass-1 ↔ pass-2 (all arms, all sizes); seconds vary ±~13 % |
| **improvement over baseline** | **none** from the carried-over levers — a faithfully reported null for this lever set; the distance to rho is the distance remaining |
| next levers | superelliptic-quartic automorphism fold (×m on the LA bottleneck); reduced-base GTTD double-large-prime (route to Θ̃(q^{4/3})) |

## Identity gate E0

Per (P, seed) cell, over the arms that solve (`base`, `comb`, `lp`): `index_calculus.recovered`, `group.n`, `factor_base.size`,
`relations.lines.smooth` and `linear_algebra.stats.{columns_in,rows_in}` are equal — the levers change only accounting and timing, never the math.

<!-- TABLE:e0 -->
**PASS at every feasible cell.** All 12 (P, seed) cells over {2003, 8009, 20011, 40009} × {3432585016, 1601178811, 2774610071} report `equal`
across `base`/`comb`/`lp`. At **P = 80021** all three measured seeds and all three replacement seeds (i=4,5,6) refused before any arm solved, so E0
is `n/a` there and the size is dropped (see the "Seeds in use and dropped sizes" table in `tables_as_frozen.md` and the PREREG amendment). No cell
FAILED E0. `[pcc:unverified]`

## Carry-over of the levers (H1) — measured directions

<!-- TABLE:h1 -->
Medians over the three seeds; an arm "improves on" `base` only if its `total` **and** end-to-end seconds are both lower in the median **and** in ≥2
of 3 seeds (robust only if it also holds for S_8 and S_32). `[pcc:unverified]`

| P | nb | `comb`/`base` total | `comb` improves? | `lp`/`base` total | `lp` improves? |
|--:|--:|--:|:--|--:|:--|
| 2003 | 16 | 1.07 | no (worse) | 1.00 | no (equal) |
| 8009 | 25 | 1.01 | no (worse) | 1.00 | no (equal) |
| 20011 | 29 | 1.00 | no | 1.00 | no (equal) |
| 40009 | 30 | 1.00 | no | 1.00 | no (equal) |

Neither lever improves on `base` at any size, and neither verdict is robust. `comb` is equal-or-worse (its table build adds unamortized group
operations); `lp` is exactly inert (ratio 1.00 — the full base leaves no place "large", 0 large-prime columns). Both match the pre-registered
predictions P2 and P3. This is a **null carry-over result, reported as such** — no improvement over the path's own baseline is worded.
`[pcc:unverified]`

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
Ratios of medians (`base` arm). `rho-model total` = `rho.prediction.expected_group_ops × field_ops.c_j.add_mul`; `rho-model s` =
`rho.prediction.predicted_seconds`; `measured-rho s` = the measured rho walk's seconds on the same planted target. `[pcc:unverified]`

| P | nb | base total / rho-model | S_8 / rho-model | S_32 / rho-model | base s / rho-model s | base s / measured-rho s | outcome |
|--:|--:|--:|--:|--:|--:|--:|:--|
| 2003 | 16 | 49.6 | 67.6 | 122 | 74.1 | 13.6 | IC above rho |
| 8009 | 25 | 26.7 | 30.3 | 41.3 | 14.7 | 9.3 | IC above rho |
| 20011 | 29 | 85.9 | 88.6 | 96.6 | 32.3 | 18.2 | IC above rho |
| 40009 | 30 | 133 | 137 | 149 | 57.0 | 26.6 | IC above rho |

`base` total is above the matched-rho model at **every** size (P4's main claim — IC above rho — holds on every metric: counted units, S_8, S_32,
model seconds and the measured rho walk). The ratio is **not monotone** in P (it dips at 8009): the realized nb jumps 16 → 25 → 29 → 30 across these
random curves and the rho model scales with nb, not with P, so P4's "non-decreasing in P" form is not observed — reported exactly, not smoothed. The
distance to rho is the **distance remaining**, never a pass/fail gate. `[pcc:unverified]`

## Scaling (H3)

<!-- TABLE:h3 -->
OLS slope on `log(q)` over the four feasible sizes, with a seed bootstrap 95 % interval (B = 2000, RNG seeded from the study master
`0x84d43085c1157a6e`). `[pcc:unverified]`

| series | slope | 95 % bootstrap CI |
|---|--:|---|
| `base` total | 1.99 | [1.90, 2.01] |
| `base` end-to-end seconds | 1.57 | [1.53, 1.59] |
| matched-rho model total | 1.62 | [−0.07, 2.98] |

The `base` total slope is tightly ≈ **2.0**, matching the predicted **Θ(q²)** full-base line-IC cost (linear algebra over ~q columns); it lands in
the pre-registered P5 band [1.6, 2.4]. The rho-model slope point estimate (1.62) is in its P5 band [1.3, 1.7], but its bootstrap interval is **wide**
— the per-seed rho model tracks realized nb, which jumps between these random curves, so the slope-on-q is noisy. Because the two intervals
**overlap**, the frozen H3 rule does not let us state that one "grows more slowly" than the other, even though the point estimates (1.99 vs 1.62)
point that way. Reported conservatively. `[pcc:unverified]`

## Where the cost is (H4)

<!-- TABLE:h4 -->
Medians over the three seeds (`base` arm). `[pcc:unverified]`

**Per-seed realized nb spread** (the `nb` column is the median; `#Jac` factorization is curve-dependent, so the largest prime subgroup varies
widely between the three random curves at a fixed P): 2003 → [16, 16, 26], 8009 → [16, 25, 33], 20011 → [25, 29, 31], 40009 → [25, 30, 43]. The H2
ratios are ratios of medians (as stated), so the median base-total and median rho-model can come from different seeds; this is why the distance-to-rho
ratio is not monotone in P, and why the single `nb` per row understates the within-size spread. `[pcc:unverified]`

| P | nb | fb s | fb gops | rel s | rel gops | line smooth rate | LA s | LA mulmods | LA cols (~q) | wall s | outside s | e2e s | total |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 2003 | 16 | ~0 | 0 | 0.17 | 1519 | 0.501 | 0.22 | 7.35e6 | 1954 | 0.43 | 0.90 | 1.33 | 6.22e7 |
| 8009 | 25 | ~0 | 0 | 0.39 | 2418 | 0.501 | 2.38 | 5.26e8 | 7861 | 2.77 | 3.56 | 6.33 | 7.31e8 |
| 20011 | 29 | ~0 | 0 | 0.86 | 2800 | 0.499 | 38.1 | 8.34e9 | 19496 | 39.0 | 9.42 | 48.5 | 8.86e9 |
| 40009 | 30 | ~0 | 0 | 1.43 | 2922 | 0.499 | 111 | 1.78e10 | 39218 | 113 | 19.4 | 131 | 1.88e10 |

The cost is **overwhelmingly the linear algebra**: `LA mulmods` ≈ `total` and `LA seconds` ≈ `wall` ≈ end-to-end seconds at every size, over
`LA columns ≈ q` (1954 → 39218 as q grows 2003 → 40009). The factor base is effectively free (0 counted group operations — pure point
enumeration) and relation collection is cheap (≈1500–2900 group operations, under 1.5 s). The line smooth rate sits at ≈ 0.50 (about half the lines
give a relation), stable across sizes. This is the Θ(q²) mechanism made concrete, and it is why the superelliptic fold (which divides exactly this
LA phase by the automorphism order m) is the next lever. `[pcc:unverified]`

## Verdicts (in the PREREG's wording)

<!-- VERDICTS -->
In the PREREG's wording (outcome table), on the measured ladder {2003, 8009, 20011, 40009}:

1. **E0 holds** at every feasible cell: the levers change only accounting and timing, never the recovered logarithm or the matrix. `[pcc:unverified]`
2. **H1 — no carry-over.** `comb` is equal-or-worse than `base` and `lp` is exactly inert; neither improves, at any size, under any of total, S_8 or
   S_32. Stated exactly as "equal / worse", no improvement worded. The structural reasons (no reduced base → no large primes; line rows do not
   restart; `--fast-places` off-engine) are given above and were confirmed in the feasibility probe. `[pcc:unverified]`
3. **H2 — IC above rho at every size** (49.6×, 26.7×, 85.9×, 133× the matched-rho-model total; 9–27× the measured rho walk). The ratio is above 1
   everywhere but **not monotone in P** (realized nb drives it), so the ratio is reported as the **distance remaining**, with the reduced-base
   double-large-prime named as the next lever. `[pcc:unverified]`
4. **H3 — `base` total scales as ≈ Θ(q²)** (slope 1.99 [1.90, 2.01]); the rho-model slope CI is too wide to assert "grows more slowly", so that claim
   is withheld. `[pcc:unverified]`
5. **Overall: no measured improvement over the path's own index-calculus baseline from the carried-over levers** — a faithfully reported null for
   this lever set. The engine's end-to-end plane-quartic Diem line IC is now isolated, pre-registered and measured, with its distance to its own
   matched rho quantified. The improvement avenues (superelliptic fold; reduced-base GTTD double-large-prime) are named with their own
   pre-registrations as the next levers. `[pcc:unverified]`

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
2. **Process blocker — RESOLVED 2026-12-15; the mandated "ACTIVE-line-and-draft-PR-first" step was blocked for about a week, and the diagnosis
   given for it was wrong twice.** The `benchrec` pre-push hook refuses every `git push` and `gh pr create` while `tools/benchrec.py gate` fails, and
   on this branch it failed with **706 problems across 110 records** (an earlier reading of ~1187 / 108 records was taken on this branch on
   2026-12-08). Both explanations offered for that are withdrawn:
   - *"An invalid `ARTIFACTS_AWS_*` S3 token"* — an inherited inference; the gate names no credential and no storage service.
   - *"Pre-existing problems on `main`"* — wrong: those records were never broken on main. They were the state of records at this branch's
     ~2026-12-08 fork point, which main has since fixed. **Current `origin/main` (`8f2b375f`) gates clean: `OK, 158 record(s)`, exit 0.** The branch
     was stale. A problem count is a property of the tree measured, so figures are quoted with their commit, not just a date.
   **Resolved without `BENCHREC_SKIP` and without any workaround** by merging current `main`: the gate now reports `OK, 160 record(s)`, exit 0.
   Measured: `83da7148` (pre-merge branch) 706 / 110; `8f2b375f` (main) 0 / 158; `86fa68e7` (post-merge) 0 / 160. This study's own record was never
   among the failures and always validated clean. No hook or settings edit and no alternate transport was used at any point. `[pcc:unverified]`

   **A third wrong diagnosis, and the generalisable lesson.** After the merge, the programme orchestrator reported that current `main` still failed
   with 2077 problems across 158 records and warned that any passing gate was an artifact of leftover run outputs. That was also wrong, and it was
   traced: its container is a **sparse checkout** (13,090 of 144,556 tracked files on disk), and `git worktree add` **inherits the sparse
   configuration**, so every "clean worktree" it measured in was equally sparse and simply lacked the files the gate looks for. With
   `git sparse-checkout disable` it reproduces `OK, 158 record(s)`, exit 0. The checkout used for the figures in this study is complete (not sparse,
   not a partial clone; 150,485 of 150,485 tracked files present). So the lesson that generalises past this study: **a gate problem count is a
   property of a commit AND of how completely that commit is checked out** — a partial or sparse checkout inflates it arbitrarily, and such a count
   is not reproducible by anyone else. Quote counts as "N problems across M records, measured on `<sha>` in a complete checkout", and verify
   completeness before drawing a conclusion from a failure. `[pcc:unverified]`

3. The measured raw lands in `out/measured/` (git-excluded during the run); archived into the bench record and this directory at close. The A/A
   replay (pass 2, measured seed 1) is a repeatability / timing control, not an independent replicate.
4. One launch of the measured grid was mistakenly double-detached (`nohup` inside a backgrounded call); it was killed after completing P=2003 seed 1
   and relaunched cleanly. The runner is restart-safe (a cell recorded with exit 0 is not rerun), so no cell ran twice within a pass.
5. `research-kb` MCP was unreachable and `ecdb` rejected its auth header from this session, so **no novelty claim** is made; prior art (Diem; GTTD
   double large prime; Vitse-Joux cover-and-decomposition) is cited from the owner's programme framing.
6. An **independent fact-check** (a separate agent with its own loader, not importing `pq_summary.py`) recomputed every published number straight
   from the 115 raw JSONs: E0, the H1 ratios, the H2 distance-to-rho columns, the H3 point slopes, the realized nb, the A/A determinism and the
   80021 refusals all reproduced to and beyond displayed precision, with **zero discrepancies**. The only figures not reproducible from the raw alone
   are the H3 bootstrap interval widths (they need the summarizer's seeded RNG); the three OLS point slopes were reproduced. `[pcc:unverified]`

9. **Limitation: the engine's own unit tests were not known to be passing while these grids ran — and what a later run does and does not settle.**
   A repository audit (2026-12-12) reported that `cargo test --release` could not build the suite's examples, so `make suite-test` compiled **zero**
   suite tests for roughly three weeks spanning the period in which this lever's measured grids ran. **"The engine's unit tests were passing" is
   therefore NOT among this study's claims**, and nothing below promotes it to one.

   What has since been established, each checked here rather than taken on report:
   - **The build premise no longer holds.** On current `main`, `cargo check --release --example ic_affine_pipeline_probe` and
     `cargo test --release -p cryptanalysis-suite --no-run` both exit 0, producing 45 test binaries. So the targets build; the defect that actually
     stops the suite is that **running** it does not terminate, which a sibling session bounded to exactly two non-`highgenus` tests
     (`sym_techniques::trails::tests::{milp_present_bit_level_reaches_2_rounds_shortfall_vs_published_5, sat_agrees_with_value_engine_on_toyspn}`).
     Those are different defects with different fixes.
   - **The failure set is 28 distinct tests** (a sibling's completed run; 4,517 of 4,519 reported, the 2 missing being exactly those hangs), of which
     11 are in `highgenus`.
   - **Of those 11, only 1 reproduces in this container at the same commit.** Running the lib binary's `highgenus::` subset here: **169 passed, 1
     failed, 5 ignored, terminating in 148.56 s**. The sole failure is
     `plane_trigonal::tests::genus_four_plane_line_rows_feed_a_verified_dlp` (`Option::unwrap()` on `None` at `plane_trigonal.rs:1613`). Confirmed
     targeted: `quartic` 8 passed / 0 failed, `cm_jacobi` 12 passed / 0 failed / 1 ignored, `fpext` 6 passed / 0 failed. `tests/ic_hec.rs` passes
     38 / 38.
   - **The two failures that were on this path both pass here**: `quartic::tests::exceptional_classes_decompose` and
     `quartic::tests::places_decompose_and_lines_hold` — `quartic.rs` being the plane-quartic model these studies measured on, not a neighbouring
     module. The one failure that does reproduce, `plane_trigonal`, is a leaf: crate-wide it appears only in its own `pub mod` declaration in
     `highgenus/mod.rs`.
   - **`cm_jacobi` and `fpext` are off the executed path independently of their test status.** `cm_jacobi` has one call site, on the
     `--source jacobi` path, and all **176** run JSONs here that built an instance record `shape.source = "random"` (the other 35 are refused cells
     that never built one). `fpext` **is** reachable — a direct-reference search misses it, because every `--source random` run calls
     `Fp::new_ext(&p, spec.ext_degree)`, which routes to `fpext::odd_modulus` and the `OddExt` dispatch — but `new_ext` short-circuits with
     `if k == 1 { return Self::new_big(p); }` before `odd_modulus`, and **all 176 built runs report `ext_degree == 1`**, so `Kind::Ext` was never set.

   **What this does not establish, stated so it is not over-read:**
   - These are results for **this commit, in this container, today**. They say nothing about the commits the grids actually ran on.
   - A second container agreeing or disagreeing **narrows** the cause of the other ten failures toward environment- or invocation-dependence; it does
     **not** close it, since both containers share an image and toolchain.
   - The results that carry this study are structurally insulated regardless: E0 is an equality on one engine, and every verdict is a ratio between
     two arms on the **same** instance, so a defect common to both arms cancels. The A/A replay was bit-identical and the independent fact-check
     reproduced every published figure from raw. **Absolute** statements about the curves themselves are not insulated by that argument; none is
     load-bearing here. `[pcc:unverified]`

## Raw data

`out/measured/*.json` (per (P, seed, arm, pass)); `out/measured/runs.tsv` (exit codes and wall per cell); `out/measured/host.log`. Summaries
`summary.json` / `summary_as_frozen.json` and `tables.md` / `tables_as_frozen.md` regenerate from the raw via
`python3 pq_summary.py measured out/measured [--as-frozen]`.

## Run report

- **Models.** Configured `claude-fable-5-2`. Served `claude-opus-4-8` for this study in full — the frozen scaffold, the pilot and the whole measured
  grid (2026-12-08/09). The session owner later switched it to `claude-opus-5` (2026-12-15), after this study's measurement was complete; nothing in
  this study's raw data or tables was produced after the switch.
- **Canonical run hash ID** (`tools/run_hash.py`; covers model name, version and thinking level over the fixed canonical text — nothing session- or
  branch-specific). **Effort level: unresolved — no row is selected.**

  | thinking | claude-opus-4-8 (this study) | claude-opus-5 (later session work) |
  |---|---|---|
  | low | `rh1-8c1593bb4d9fb52f` | `rh1-a88a294688661856` |
  | medium | `rh1-45ae416ff2e21b41` | `rh1-f33478c69ab0e9c4` |
  | high | `rh1-ec4120ac149c78c3` | `rh1-db6e950f2343ae0b` |
  | xhigh | `rh1-8536ebcedccb3112` | `rh1-6057df903b09c044` |
  | max | `rh1-8003eac661b9b5df` | `rh1-5043716fb97b7056` |

- Session `session_01QejjB277YZJkLbzs3AvaS2`; head commit filled at PR time.
