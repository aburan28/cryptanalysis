# Three relation-finding leads for prime-field ECDLP: frozen protocol

Study id `REL-LEADS-20261202`. Filed 2026-12-02 before any measurement run of
the three leads. Tracking PR isogeny-labs/cryptanalysis#2226. Every number this
study produces is `[pcc:unverified]` until a claim record says otherwise. Toy
and synthetic parameters only (repository "Authorized target scope").

The owner asked to chase three ideas for index calculus (IC) on elliptic
curves over prime fields:

- **L1, principal-divisor relations.** A relation is the divisor of a
  function. f in L(nO) through the target has norm
  N(f) = A(X)^2 - B(X)^2 (X^3 + aX + b), and a relation is a function whose
  norm splits over the factor base.
- **L2, Xedni-style lifting used to find relations.** The ECDLP is not
  solved in one shot.
- **L3, rho-style parallel walks that harvest relations.**

## 0. Prior art read before this protocol

The three lab surveys are summarised in `README.md` §1, with paths. In short:

- **Measured.** Most direct forms of all three leads were measured before:
  - L1: crypto `research/primefield_ic_elliptic_normal_*_20261130`,
    `prime31_rr5_quartic_20261122` and `prime31_rr9_and_closures_20261119`.
  - L2: cryptanalysis `research/xedni_*`, crypto
    `research/exotic_ecdlp_20261021/xedni_*` and the L4-lifting proof.
  - L3: crypto `RESEARCH_RESIDUAL_WALKS.md`, the fp31 large-prime graphs,
    multi-log rho and precomputed rho.
- **Yield.** The yield identity holds for every factor base: E[decompositions
  of a uniform target] = #m-multisets / |G| (crypto
  `research/lever2_closure_20261031`). So a principal-divisor or algebraic
  base can only lower the *search* cost, never raise the yield.
- **Untested pieces.** Three pieces were never measured, and this study
  targets them:
  1. **L1:** a Riemann–Roch / norm parametrisation used as a *presentation of
     the PKM tower system*. The sym presentation (workspace
     `docs/notes/pkm-sym-presentation-20261127`) beat raw 1.5–3.2× on
     `max_cols` but is unsupported at m >= 5, because S~_{m+1} cannot be
     built. The crypto `remainder_ideal` arm (006) never finished.
  2. **L2:** relations among *fixed factor-base points only*, harvested
     across many lifts. Theorem X remark (b) in crypto
     `research/prime_leads_chase_20261113/L4-lifting/PROOF.md` covers only
     relations that involve a masked point.
  3. **L3:** a walk whose steps are factor-base points of *unknown* logarithm,
     so that each collision is a relation among factor-base logs (literal
     "rho for relations"). The lab's walks step by known-log points.
- **Sources not available.** research-kb (no MCP server in this session) and
  the lead atlas (crypto-autoresearcher not cloned) were unavailable. That is
  recorded as a gap, not as absence of prior art.

## 1. L1: the `rr` presentation of the PKM tower system

**Instrument.** `suite/examples/pkm_tower_pilot.rs` gains
`--tower-presentation raw|sym|det|rr`:

- Default is `raw`. The rows keep `control: "tower"` and add
  `presentation`.
- `--controls rr` runs it as a separate control.

**The `rr` system:**

- **Variables.**
  - E^(j)_k, the elementary symmetric functions of the m values at tower
    level j, exactly as in `sym`.
  - u_1 .. u_{m-1}, the free coefficients of
    f = phi_top + sum u_j phi_j + a_0 in L((m+1)O) with f(Q) = 0.
- **Equations.**
  - scale^k E^(0)_k = (-1)^k g_{m-k}(u) for k = 1..m, where
    G = +-N(f)/(X - x_R). These are m quadrics in u, replacing the single
    S~_{m+1}(e; x_R) of degree 2^{m-1}.
  - The symmetrised level equations, the same as `sym`.
- **Size.** n = mt + m - 1 variables and mt + m equations; every
  parametrisation equation has degree <= 2.

**Exactness (unit tests, run before this protocol, all pass):**

- planted solution satisfies every equation: Kummer, Dickson, degree-2 Velu;
  t = 2, 3; m = 2..5; 3 targets each;
- E^(0) equals e(y) of the planted abscissae: p in {7681, 786433}, m = 2..5;
- on 12 small cells (Kummer and Dickson; p in {137, 4073}; (t, m) in
  {(2,2), (2,3), (3,3)}), the F_p solution set projected to abscissa multisets
  equals sym's on the comparison domain (distinct abscissae, on the curve,
  none equal to x_R), and contains the planted multiset;
- the `--tower-presentation` flag routes the tower control and labels the row.

**Hypothesis H-L1.** On the frozen lead-sweep registry
(workspace `docs/lead-testing/registry.json`), the `rr` presentation:

- needs a narrower widest F4 matrix (`max_cols`) than the raw presentation
  on the same engine (`f4_fp`), with the same p, m, t and targets;
- completes cells at m >= 5, where sym cannot be built.

**Prediction.**

- **Phase-1 gate: PASS.** The lower 95% bound of the paired geometric-mean
  ratio raw/rr is above 1 at m = 2, and no cell is lost.
- **Ratios.** raw/rr is above 1 at m = 2, 3, 4. Against sym on the same
  cells (descriptive), rr is within a factor 2 of sym's `max_cols` at m = 2..4.
- **Largest N.** rr completes a larger N than raw at some m >= 4.

Reasoning for the prediction: rr's Macaulay bound, sum(d_i - 1) + 1, is
m + mt + 1. That is below raw's 3(m - 1) + mt + 1 for m >= 2, and below
sym's 2^{m-1} - 1 + mt + 1 for m >= 4. Against that, rr carries m - 1 more
variables than sym. Confidence in a phase-1 PASS: moderate. The prediction
about sym is weak.

**Falsification.** The frozen gate (`PROTOCOL.md` §6 of the lead-testing
protocol) decides:

- FAIL if no m beats raw, or if rr loses a cell that raw completed;
- INCOMPLETE on resource limits;
- INVALID on a missed planted solution.

**Runs.**

- **The lead.** `python3 tools/lead_sweep.py run <spec> --phase auto --jobs 2`
  on the trunk, with the lead spec
  `l1_rr_presentation/lead-rr-presentation.json` (pkm args
  `--tower-presentation rr`, `m_max` 9).
- **The sym reference** (descriptive, not a gate):
  `l1_rr_presentation/lead-sym-reference.json`, args
  `--tower-presentation sym`, `m_max` 4, as in the earlier sym lead.
- **Replay.** Its raw baseline arm replays the rr run's raw baseline, and
  `max_cols` must agree exactly (the arm is deterministic).
- **Order.** The rr sweep runs first and the sym reference second. Promotion
  to phases 2 and 3 follows the gate.

**Seeds.** These are the registry's (phase-1 PKM seed 1347112276). The
pilot derives every cell's stream from it by its existing frozen schedule,
`seed ^ kind<<40 ^ m<<32 ^ t<<16 ^ g`. Building `rr` and `sym` systems draws
nothing from the stream, so the arms see identical towers, curves and targets.

## 2. L2: harvesting factor-base relations across many lifts

**Setting.**

- **Curve.** E/F_p of prime order q, with A and B drawn from the seed stream
  until #E is prime (PARI `ellcard`).
- **Factor base.** F = {(x, +-y) in E(F_p) : x integer in [0, B_fb)}, with
  B_fb = ceil(sqrt p).
- **Lift.** Each lift is a Weierstrass two-point lift:
  - pick two distinct factor-base abscissae x_a, x_b and integer lifts
    Y_a ≡ +-y_a, Y_b ≡ +-y_b (mod p) with |Y| < p (each sign and
    representative from the stream);
  - set A~ = ((Y_a^2 - x_a^3) - (Y_b^2 - x_b^3))/(x_a - x_b) and
    B~ = Y_a^2 - x_a^3 - A~ x_a. These are rational, p-integral, and
    A~ ≡ a, B~ ≡ b (mod p), which the script checks.
- **Harvest.** T = every rational point of E~ with integral abscissa
  x in [0, B_fb). These are exactly the small-abscissa points that reduce
  into F. Each abscissa is tested by an exact rational square test; the two
  forced points are always in T.
- **Relations.**
  - For |T| >= 3, integer relations sum n_i T_i = O are searched with
    |n_i| <= 4 by the canonical-height Gram matrix (PARI `ellheightmatrix`).
  - Every candidate is verified exactly over Q (`elladd`/`ellmul`), then
    reduced and verified again in E(F_p).
  - Each relation is classified as `collinear` (three points with
    n = +-1 on one line over Q, which is visible mod p as a line relation),
    or `other`.
  - The independent rank mod q of all relations among F columns is tracked.

**Panel.** p is the first prime >= 2^b + c (c from the stream) for
b in {10, 12, 14, 16, 18, 20}. There are 2,000 lifts per p, all drawn
before any is evaluated.

**Hypothesis H-L2.** Lifts contribute factor-base relations beyond what
line relations mod p already give.

**Prediction.**

- **Harvest.** P(|T| >= 3) is at most a few per cent at b = 10 and falls
  with p.
- **Relations.** The `other` relations found are 0 at every b >= 12. The
  95% upper bound is 3/2000 = 1.5e-3 per lift.
- **Rate.** The relation rate per lift is O(1/p), consistent with the lab's
  measured 1.2/p (`xedni_lift_success_20261112`).

**Falsification of the negative.** H-L2 survives if `other` relations
appear at a per-lift rate that does not fall with p (slope >= -0.5 in
log p over b = 10..20, at least 5 relations at b >= 16).

**Companion statement (paper, `README.md` §L2).** This is Theorem X′. Over
every lift with height ratio <= rho_0 and rank <= S, the F_q-span of
factor-base relations lies in the span of the short relations
(|m|_inf <= (gamma_S rho_0)^{S/2}) that already hold in G_q. Its expected
dimension is <= |M_r(C,S)|/q, whatever the number of lifts.

## 3. L3: factor-base-step walks (rho that harvests relations)

**Setting.**

- **Curve.** E/F_p of prime order q, with q in
  {2^20, 2^22, 2^24, 2^26} ± stream offsets.
- **Steps.** The walk W_{i+1} = W_i + S_{h(W_i)} uses a step set of 32
  points:
  - r of them are factor-base points F_j (fixed points with small abscissa,
    whose logs the walk never uses);
  - the other 32 - r are random known combinations c P + d Q.
- **Bookkeeping.** Walk starts are random a P + b Q. A point is
  distinguished at 1 in 2^{floor(log2(q)/4)}. There are 16 interleaved
  walkers (the parallel van Oorschot–Wiener schedule simulated in one
  process).
- **Relations.** A collision between two distinguished points gives one
  relation: Δa + k Δb + Σ Δc_j u_j ≡ 0 (mod q). The colliding walker
  restarts from a fresh start.
- **Stop.** Run until the relation rows determine k. That needs r + 1
  independent rows, by Gaussian elimination mod q. The recovered k is
  checked by scalar multiplication.
- **Arms.** r in {0, 1, 3, 7, 15, 31}. r = 0 is plain rho with an r-adding
  walk and no negation map, which is the matched reference inside the same
  code. There are 24 targets per (q, r), with shared targets across arms.

**Hypothesis H-L3.** Harvesting factor-base relations by collisions costs
less per solved logarithm than rho.

**Prediction.** Counted group operations per solve grow as
sqrt(r + 1): cost(r)/cost(0) ≈ sqrt(r + 1) within ±30%, from the birthday
bound (c collisions among n points need n ≈ sqrt(2 c q)). No arm with r >= 1
is cheaper than r = 0.

**Falsification.** H-L3 survives if some r >= 1 has mean cost below
r = 0's at every q (paired over the 24 targets, bootstrap 95% CI of the
ratio below 1).

## 4. Seeds, replay and evidence

`seed_manifest.json` (policy `isogeny-labs/experiment-seeds/v1`):

- **Master seed** `0x52454c4c45414453` ("RELLEADS").
- **Stream seed** = the first 8 bytes (big-endian) of
  SHA-256("<master>|REL-LEADS-20261202|<replicate>|<instance>|<phase>|<stream>"),
  fed to Python `random.Random`.
- **Shared streams.** L2 and L3 inputs (curves, lifts, targets, step sets)
  are shared across arms. Walk starts are paired by target index.

Replay:

- **L1.** The duplicate raw baseline arm in the sym reference sweep.
- **L2 and L3.** One representative case per arm is rerun from the manifest,
  and its outputs are compared exactly.

Raw outputs go under each lead's directory, with SHA256SUMS. No speed claim
is made. The L3 costs are counted group operations, not wall time.

## 5. Stop and success

- **Success** for the study is each hypothesis decided at its frozen gate,
  with the obstruction named where it fails (`problems/` per AGENTS.md "Name
  the obstruction").
- **Improvement.** A PASS of H-L1 is a presentation-stage improvement on
  the PKM baseline only. It is not an IC pipeline or rho claim.

## Amendment A1 (2026-12-02, before any measurement run)

**What happened.** After the protocol above was committed (ed9241bf4), one
plumbing smoke test ran. It was a single Kummer cell, m = 5, t = 3,
p = 786433, budget 30 s, 1 planted and 1 random target, and it went to
scratch, not into the evidence. Both arms timed out:

- raw reached degree 8 at 45,523 columns;
- rr reached degree 6 at 90,867 columns.

So rr's width comes partly from its m redundant variables E^(0), which its
own quadrics define.

**The amendment.** Before any measurement, a variant `rrsub` is added with
E^(0) substituted away:

- the first level's map is applied to e^(0)(u), so those m equations have
  degree 4 in u;
- n = m(t - 1) + m - 1 variables, mt equations.

It has its own lead spec, `l1_rr_presentation/lead-rrsub-presentation.json`
(args `--tower-presentation rrsub`, m_max 9). It runs under the same frozen
gate, after the rr sweep, and before the sym reference.

**What does not change.** The rr hypothesis, prediction and gate are
unchanged. The smoke test is disclosed here because it motivated the
variant: rrsub's verdict is a pre-registered gate outcome, but the choice
to test it was informed by one timed-out cell.

**Exactness.** rrsub's planted solutions satisfy every equation (the same
panel as rr), and its F_p solutions, mapped back to E^(0) through u, equal
sym's on the same 12 small cells. Row labels: the raw tower system now
reports `presentation: "raw"`.

## Amendment A2 (2026-12-03, after the phase-1 results, before any rerun)

**What happened.**
- **How phase 1 ran.** The phase-1 sweeps of 2026-12-02 ran with
  `--jobs 2` on a 4-vCPU host: two cells side by side, each with half the
  memory ceiling (5.985, 5.83 and 5.935 GiB per job for rr, rrsub and sym).
- **What the validator found.** An independent validator checked those runs
  after the results were published, when the owner asked whether they were
  real. rr lost 3 rows, the m = 3 isogeny t = 4 random rows, and they timed
  out at 60.1–60.4 s. Run alone, they finish in 29.8–30.3 s at 24,915
  columns (raw: 13,249). That single-row measurement is post-hoc and not a
  gate input. [pcc:unverified]
- **The skipped step.** The lead-testing protocol (workspace
  `docs/lead-testing/PROTOCOL.md`, "Cells side by side") says a cell near
  its wall budget can time out under contention, and requires a `--jobs 1`
  rerun before a `timeout` is read as a limit. That rerun was not done
  before the verdicts were reported.

**The amendment.**
- **Which arms rerun.** Phase 1 of rr and rrsub is rerun at `--jobs 1`, the
  runner's default. The two arms run one after the other, with no other
  heavy work on the host.
- **What is held fixed:**
  - the lead specs (sha256 `82add863…` and `7230977e…`);
  - the registry (`e840213a…`), p, seed 1347112276 and targets;
  - the 60 s row budget and the gate;
  - the pilot source (blob `7607c13c`, commit 0323b22c7) and the pilot
    binary (sha256 `755926f1…`, the binary all three 2026-12-02 runs
    used);
  - the runner (workspace `tools/lead_sweep.py`, blob `1ad9d794`).
- **Why main's build is not used.** cryptanalysis `main` has since changed
  the pilot (3 commits) and `f4_fp`. The rerun therefore runs from a
  worktree at 0323b22c7 that holds that binary.
- **What `--jobs 1` changes.** Each cell runs alone, so CPU contention goes
  away. Each cell also gets the whole memory ceiling (the runner's
  `min(ceiling, 0.8 × available)`, about 12 GiB), roughly twice the
  per-job share of the first runs. The rerun removes both confounds at
  once, so it cannot attribute a changed verdict to either one alone. Each
  lost or recovered row is reported with its status (timeout or memory
  kill).
- **Replay check.** Each rerun's raw baseline arm must reproduce the
  phase-1 raw `max_cols`, `n_vars` and `solving_degree_max` exactly, on
  every row both runs completed.
- **How the verdicts are reported:**
  - the 2026-12-02 FAIL verdicts stay on record, unedited;
  - the rerun verdicts are reported as the runner gives them;
  - where the two differ, both are shown, and the rerun is the one that
    follows the lead-testing protocol.
- **Promotion.** A lead that passes phase 1 at `--jobs 1` goes to phase 2
  under the same conditions, as the lead-testing protocol promotes.
- **sym.** sym, the reference, is not rerun now. Paired raw/x and sym/x
  `max_cols` ratios use only rows both arms completed, and `max_cols` does
  not depend on the host. Which rows complete does depend on it. So no
  reach comparison is made between a `--jobs 1` arm and sym's
  `--jobs 2` run. If a rerun changes rr's or rrsub's reach, sym is rerun at
  `--jobs 1` before any reach comparison is reported.

**Disclosure.**
- This amendment is made after seeing the data and the validator's
  finding.
- The step it adds is the lead-testing protocol's own required check, not
  a new analysis choice.
- The rerun was prompted by a finding that, if it holds for the whole
  sweep, reverses rr's verdict.

### A2 addendum (2026-12-03, before any rerun verdict)

- **Two lost launches.** The first rr launch (05:57:49Z) was killed by the
  operator after about 16 s because it ran under a background shell capped
  at 2 h. The second (05:58:20Z) died with the session's container; its last
  cell write was 08:13:02Z, and it wrote no verdict. Both run directories,
  logs and bench records are kept (`ABORTED.md` in each; records closed as
  invalid and censored). Neither can give a verdict, so rr restarts from
  scratch. The restart is forced by the loss, not chosen on the data,
  though the operator had seen the partial rows (pkm-m2 both arms;
  pkm-m3 raw arm timed out at 3600 s).
- **Launcher hardened** (owner's review of cryptanalysis #2254): it hashes
  the runner file that executes, checks registry, spec, pilot binary,
  instrument commit and interpreter against pinned values, refuses
  `LEAD_SWEEP_*` overrides and a busy host, writes a launch receipt before
  each sweep, and stops on any failure. Nothing the sweep runs changes:
  same specs, registry, binary, runner, seeds, budgets and gate.
- **Analysis changed, before any rerun verdict** (same review):
  - every lead is paired only with the raw arm of its own run;
  - rows are read through `custody.py` (duplicate, field, metric and input
    digest checks; planned, failed, timed-out, not-attempted and censored
    rows counted; terminal status required);
  - a raw-arm replay mismatch stops the analysis;
  - a lead without a `--jobs 1` run is "pending", never filled from its
    `--jobs 2` run;
  - sym appears only as a labelled historical reference;
  - no cross-run comparison is made between runs at different `--jobs`
    settings (stricter than the A2 text above, which allowed completed-row
    sym/x ratios);
  - the 2026-12-02 analysis stays reproducible as
    `analyze_v1_20261202.py`. Its union pairing (D7) affected none of its
    582 pooled pairs.
