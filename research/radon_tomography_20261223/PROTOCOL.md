# Frozen protocol: sparse Fourier/Radon tomography on the x-line

Status: frozen before experiment outcomes, 2026-12-22. Study ID
`radon-xline-20261223-v1`. Conductor scope: T-953. Branch:
`research/radon-tomography-20261223`.

`docs/ACTIVE.md` was not edited: `conductor check --scope path:docs/ACTIVE.md`
returned `block_conflict` because T-952 holds that path (with warnings for
T-735, T-740, T-741, T-743, T-719 and T-721). T-948 itself is done. This PR and
T-953 are the clean tracking scope.

## Question and hypotheses

For a prime-order toy subgroup with public `G` and coordinate-only target
`Q=[d]G`, sample exactly

`F(a,b) = x([a]G + [b]Q)`, with a distinguished sentinel for infinity,

along frozen affine lines in `(a,b) in Z_r^2`. Can sparse Fourier spectra,
finite Radon projections, or direction-frequency matching recover `d` with
concentrated, d-dependent structure and exact total work below direct generic
references at growing orders?

H1: the x-line has spectral concentration beyond matched random permutations,
and that concentration identifies the hidden direction `d`.
H0: any exact direction recovery is generic permutation alignment, is matched
by random-permutation and wrong-candidate controls, and costs at least linear
`r` work, hence does not yield sub-rho recovery.

This is a public synthetic toy study. It makes no claim about deployed curves.

## Prior art checked before freezing

- Newest repository log: `docs/session-logs/2026-12-19.md` (including entries
  dated 2026-12-20), and `tools/goal_brief.py`.
- Atlas primary files, read directly in `crypto-autoresearcher`:
  `knowledge/leads/ecdlp/exotic/LEAD-EXO-coordinate-statistic-leakage.yaml`
  (structured additive-set statistics unstable and stable coset statistics at
  random level) and
  `knowledge/leads/ecdlp/exotic/LEAD-EXO-dl-character-sum-pseudorandom.yaml`
  (apparent character-sum bias explained by an asymmetric null;
  negation-matched nulls are random-equivalent).
- Primary result: `crypto:research/prime_fourier_flatness_exp7_20261007/RESULT.md`;
  six x-predicates had no adjusted candidate lead, while a log-interval planted
  control was detected. Its full known-log enumeration is not an unknown-log
  extractor; this study charges its coordinate-only extractor separately.
- Atlas `--brief` could not build its summary because the sibling checkout
  lacks `orchestration/research-priority.yaml`; `--match` also lacked the
  `orchestration` Python module. The primary atlas files above were readable.
- Shared KB wrapper `scripts/research-kb status` returned 127: no executable
  was found at its sibling path or on PATH. The local `research-kb` snapshot
  contains only a manifest and no catalog database. Thus no KB `source_id` is
  claimed; this is an availability gap, not evidence of absence.

## Exact instruments

All experiment mathematics is Rust in
`suite/src/cryptanalysis/radon_tomography.rs`, exposed as
`ca-icx radon-tomography`; Python is not used to compute or verify mathematics.

1. **Public x-line.** Enumerate `phi[k]=x([k]G)` for every `k in Z_r` by
   counted successive additions. Charge all `r` setup additions. The solver
   receives only curve parameters, `G`, the coordinates of `Q`, and public
   query scalars; fixture `d` is confined to target generation and final
   outcome scoring.
2. **Line queries.** Use `L=3` lines and `m=12` consecutive samples per line.
   Line `j` has `(u,v,c)=(j,1,1+j*m)`, `t=0..m-1`, hence
   `F(c+u*t,v+t)=phi[c+(u+d*v)*t]`. Compute target points from coordinates of
   `Q` with counted group additions and scalar multiplications. Record unique
   query count and duplicates; charge duplicates even if cached values could
   be reused.
3. **Actual sparse Fourier transform.** Compute the complete length-`m`
   complex DFT of every sampled line with a precomputed root table, then retain
   the largest `k=4` non-DC magnitudes and their frequencies. Report top-4
   energy divided by all non-DC energy, Parseval error, transform complex
   multiplications, and recovered planted tone frequencies. This is an actual
   DFT plus sparse selection, not a correlation plot or a claimed sublinear
   sparse-FFT implementation.
4. **Finite Radon and direction-frequency identity.** On tiny prime grids,
   compute every exact integer line sum over `a+u*t`, `b+v*t` for all frozen
   directions and offsets. Compute the 2D DFT independently and check the
   finite Fourier-slice identity against 1D DFTs of the Radon projections.
   Charge projection additions and transform multiplications. A planted 2D
   single-tone control must return exactly its two planted frequencies and
   satisfy the identity within tolerance `1e-8` absolute plus `1e-10` times
   the largest coefficient magnitude.
5. **Coordinate-only scalar extractor.** For every candidate `e in Z_r`, form
   each predicted reference line `phi[c+(u+e*v)*t]`, compute its actual DFT,
   and score the mean squared complex residual against the target-line DFT.
   Select the minimum; ties are failures. Return the scalar only after an
   independent coordinate replay `[e]G == Q`. Record the best wrong-candidate
   residual, runner-up, true-candidate rank, all ties, candidate DFT operation
   count, and replay cost. The candidate scan is charged in full; it is not
   hidden as preprocessing.
6. **Planted controls.** (a) A synthetic quantized cosine x-line with a known
   nonzero fundamental tone tests sparse-frequency detection and exact
   direction recovery. (b) A synthetic single 2D exponential tests finite
   Radon/Fourier controls. (c) A reference-permutation control composes the
   public x-line with a known permutation and requires exact effective-scalar
   recovery. These controls do not estimate natural curve structure.
7. **Matched random-permutation nulls.** For each curve, use four independent
   frozen shuffles of the complete multiset of `phi` values (including the
   infinity sentinel and exact x multiplicities). Pair each null on identical
   scalar indices, target `d`, query lines, candidate set and sample sizes.
   Generate its target observations from the same permuted oracle. Repeat the
   complete spectral extraction. Null exact recoveries are expected to expose
   generic permutation alignment rather than curve-specific leakage.
8. **Wrong-d nulls.** For every actual and null arm, retain the distribution
   and rankings of all `e != d`, especially the best wrong candidate. Verify
   independently that `[e]G != Q` for the runner-up and every reported wrong
   candidate checked. A statistic that selects every wrong candidate or fits
   null permutations as well as the curve fails H1.
9. **Generic references.** On each identical coordinate-only `Q`, run direct
   counted BSGS and a deterministic counted Pollard-rho walk through scalar
   recovery and `[e]G=Q` replay. Include table construction, walks, restarts,
   sterile collisions and verification. Report group additions, doublings,
   scalar multiplications, table entries, transform operations and query
   counts separately. BSGS/rho use no spectral output.

## Frozen instances and seed use

The complete seed manifest is `seeds.json`; its SHA-256 is recorded in the PR
before outcomes. Rust `rand` 0.8 `StdRng` (ChaCha12) and `SliceRandom::shuffle`
are the only randomized algorithms. Each child stream is derived as the first
8 little-endian bytes of SHA-256 over
`radon-xline-20261223-v1|case|stream`, then supplied to
`StdRng::seed_from_u64`. Curve-generation streams include the bit size. Target
scalars use `gen_range(1..r)`. Null permutations use separate named streams.
There is no wall-clock, process, host or entropy input.

Development/smoke curves (public constants from the EXP7 primary result):
`dev179` (`p=179,a=51,b=41,r=191,G=(108,39)`),
`dev739` (`p=739,a=242,b=567,r=719,G=(559,630)`), and
`dev2749` (`p=2749,a=1936,b=200,r=2749,G=(1388,830)`).

Held-out primary curves: `find_prime_order_curve(bits, derived_curve_seed)` at
`bits=10,12,14,16`, with case IDs `hold10`, `hold12`, `hold14`, `hold16`.
These exact seeds and split were frozen before generation or observation.
`dev10177` (`p=10177,a=3690,b=7829,r=10321,G=(3481,6440)`) is a fixed public
larger-order cross-check, not used to tune any parameter. Every frozen case is
retained; no rerolls or outcome-based exclusions are allowed.

One repeated run of `hold12` is a byte-level replay check (excluding timing
fields), not an independent replicate. Independent evidence comes from the
other frozen curves and four independently seeded nulls per curve.

## Accounting and reproducibility

For every arm report:

- target-independent public-line queries/additions and target-dependent line
  queries/additions/scalar multiplications, unique and total;
- DFT calls, complex multiplications, sparse frequencies, Parseval errors,
  Radon additions where applicable, and candidate-scoring operations;
- candidate count, true rank, ties, best-wrong residual, recovered scalar and
  independent replay outcome/cost;
- BSGS and rho operation counts and verified scalar on the same target;
- protocol, seed manifest, source commit, executable and raw-output SHA-256,
  exact command, Rust toolchain, and hardware/execution manifest.

Timing is diagnostic only on this shared host. The primary comparison uses
counted work. No benchmark leaderboard or index-calculus improvement row is
created. Raw JSON and logs are data artifacts: use the repository artifact
store when required by its size rules; otherwise retain compact per-arm JSON
under this study directory with digests.

## Frozen predictions and decision gates

P1 (instrument validity): all planted Fourier/Radon controls recover their
planted frequencies/directions; Parseval and slice errors meet their
tolerances; every returned scalar replays exactly.
P2 (H0): actual and random-permutation arms both recover `d` exactly because
candidate direction matching works for any permutation, while top-4 spectral
concentration and wrong-candidate residuals overlap.
P3 (cost): exact candidate recovery scales linearly in `r` and exceeds BSGS
and rho at the larger frozen orders.

Escalation requires **all** of E1-E4 on every held-out actual curve:
E1 exact unique recovery and replay;
E2 no random null recovers exactly;
E3 actual top-4 concentration is at least `2x` every matched null maximum and
every wrong-direction median;
E4 both EC group work and spectral/candidate arithmetic are strictly below
`0.5 * min(BSGS group work, rho group work)`, with every setup/query/transform/
verification charge included. Only then may a larger, separately frozen study
be proposed.

Kill H1 and stop this lane if random nulls recover equivalently or actual
concentration fails E3; kill any sub-rho interpretation if E4 fails. If P1
fails, mark the instrument invalid rather than interpreting natural outcomes.
A bounded null is a result for these exact transforms and toy orders, not a
proof of generic ECDLP security.

## Checks and reporting obligations

Before outcomes: commit and push this protocol and seed manifest, open a draft
PR, and publish a resume checkpoint. After implementation but before the main
run: commit the exact Rust implementation and run only unit/planted controls;
record any pre-outcome amendment explicitly.

Final checks: `cargo fmt --check`, strict
`cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`, focused
release library tests, release `ca-icx` build, the frozen CLI run, and replay.
Run `tools/pcc/pcc.py lint-prose` on report/log/PR text. All empirical outcomes
are `[pcc:unverified]`; mint no `PCC-*` claim without the repository's
coordinate evaluator and independent signed verification.

Deliver a source-linked report, an editable explanatory diagram and SVG/PDF
renderings. Review the canonical IC graphs: this study has no graphable score
or verified attack improvement, so record why their canonical panels remain
current. Preserve failures and remaining obligations in the report, PR and
newest session log.
