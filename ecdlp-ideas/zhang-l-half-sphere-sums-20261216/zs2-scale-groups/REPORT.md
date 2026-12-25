# ZS-2: does the scale-group product of Zhang's (9.3) concentrate?

*Experiment ZS-2, preregistered in [`PROTOCOL.md`](PROTOCOL.md) with
[`seeds.json`](seeds.json), run 2026-12-16/17 on the Rust instrument
`suite/src/cryptanalysis/zhang_scale_groups.rs`. Documentation arithmetic and
toy lattice sums over a published preprint's own cost model: no curve, no
group, no key, no measurement of any implementation. Every claim below is
`[pcc:unverified]` unless it carries a claim id.*

**Verdict.** On the preregistered family (`s = d`, independent coordinates)
the scale-group product does **not** concentrate: an oracle that keeps the
largest-magnitude groups still needs `J^gamma` of them with
`gamma = 1.127, 2.221, 3.298` at `d = 1, 2, 3`, against `d` under the
preprint's own bound (H0) and `d/2` under what `c = sqrt6` would need (H1).
H0 is confirmed; **H1 and H2 are refuted on this family**. Read back through
the constant map of PR #2970 the measured exponents give `nu = 1.78..1.82`
and `c = 3.63..3.68` - no better than the preprint's `sqrt12 = 3.4641`, let
alone the `sqrt6 = 2.4495` that was the target. The second family (`s = 2`,
correlated forms, amendment A3) is **void by the protocol's own
positive-control rule**, for a reason diagnosed in §7.

---

## 1. Why this one number decides the goal

The goal is the constant `c` of Zhang's `L_q[1/2, c]` sphere-sum ECDLP
algorithm (preprint of 16 Dec 2026), and the target is strictly below
`sqrt6 = 2.4495`. PR #2970 derived the exact map from the preprint's schedule
to that constant and implemented it in `suite/src/cryptanalysis/zhang_constant.rs`:
with

```
T <= D* (Y^{e_out} + Y^{e_node} n^{d/nu}),   log2 Y = n / (kappa d),
```

the normalised cost at `d ~ alpha sqrt(n / log2 n)` is
`max(e_out/(kappa alpha), e_node/(kappa alpha) + alpha/nu)`, and when the
outer term is slack - which it is, `e_out = 10 <= 2 e_node = 12` - the
optimum is

```
c = 2 sqrt(e_node / (kappa nu)).
```

The preprint is `e_node = 6`, `kappa = 1`, `nu = 2`, so `c = sqrt12 = 3.4641`.
Reaching `sqrt6` needs `kappa nu = 4`. PR #2970 ruled `kappa > 1` out: the
covering conditions force `d log2 Y >= a log2 B > n`, so `kappa <= 1`. That
leaves `nu = 4`: the local factor must fall from `n^{d/2}` to `n^{d/4}`.
In the 72-cell option lattice of PR #2970 that axis is `smooth-cutoffs`, it
is the only single axis that reaches `sqrt6` at all (it lands exactly on it),
and **every** two-axis route below `sqrt6` contains it.

Where `n^{d/2}` comes from is not a bound the preprint waves at - it is a
counted product. Section 9.2 smooths each of the `d` interval restrictions
into a telescope of Gaussian differences,

```
E_sigma(u) = Phi((u - beta)/sigma) - Phi((u - beta - L)/sigma),
E_{sigma_0} + sum_{j=1..J} (E_{sigma_j} - E_{2 sigma_j}),   sigma_j = L / 2^j,
```

which is `1 + 2J_i` terms for interval `i` with `J_i = ceil(log2(2 A_0 L_i))`.
Multiplying the `d` telescopes out gives `N_G = prod_i (1 + 2 J_i)` scale
groups, and the preprint's own line - "there are at most `d` intervals and
`log2(2L) = O(X_n)`" - makes that `(1 + X_n)^d`, which is `n^{d/2}` up to
`log log` factors because `log2 X_n ~ (1/2) log2 n`. So:

> `nu = 4` holds **iff** an error budget can be met by `X_n^{d/2}` of the
> `X_n^d` scale groups, i.e. iff the number of groups actually needed grows
> like `J^gamma` with `gamma <= d/2`.

That is the quantity ZS-2 measures. It is one number, it is measurable on
toy instances, and it decides a whole branch of the option lattice.

## 2. What was preregistered

[`PROTOCOL.md`](PROTOCOL.md) fixes, before any result: the three hypotheses
(H0 `gamma = d`, the preprint tight; H1 `gamma <= d/2`, what `sqrt6` needs;
H2 `gamma ~ 0`, simplex concentration), four predictions P1-P4 with their
falsification criteria, the instance family, the grid
(`d in {1,2,3}`, `L in {1,2,4,8,16}`, `R = 24`, `N = 96`, 3 instances,
`eps in {2^-10, 2^-20}`), the positive control, and a `2^-30` precision floor.
[`seeds.json`](seeds.json) fixes five independent splitmix64 streams
(`phase_quadratic`, `phase_linear`, `interval_offsets`, `control_partition`,
`form_coefficients`), per the lab's `isogeny-labs/experiment-seeds/v1` policy.

Four amendments, each written and committed before the run it affects:

| # | when | what |
|---|---|---|
| A1 | before any result | the positive control is **equal-mass renormalisation** (an equal-width partition is degenerate at `L = 1`) |
| A2 | after the instrument's first self-test | `A_0 = 3` (the preprint's bound at `A_0 = 4` is `1e-22`, below f64 round-off); P1 tolerance `max(paper bound, 8x measured round-off)` |
| A3 | after the `s = d` run | **ZS-2b**: repeat on correlated forms `p_i(z) = sum_k a_ik z_k` with `s = 2`, `d in {3,4}` full sweep, `d = 5` at `L in {1,2}` |
| A4 | after ZS-2b's first run | a **planted witness** so the restricted set is non-empty, and the preregistered floor applied to the fits (the runner had omitted it) |

The instrument is `suite/src/cryptanalysis/zhang_scale_groups.rs`
(10 unit tests: `Phi` against numerical integration, the exact telescope
identity, the term count `1 + 2J`, the group sums against the direct sum,
P1 on a tiny cell, the fitter against a planted slope, the control, and the
same two sum checks for correlated forms) driven by the frozen runner
`suite/examples/zhang_scale_groups_run.rs`.

## 3. The measurement is calibrated

Two preregistered checks say whether the pipeline can be believed at all.

**P1 - the smoothed sum equals the sharp one.** The telescope must reproduce
the sharp indicator sum to within the preprint's own smoothing bound. It does,
in **45 of 45 cells**: the largest deviation anywhere on the grid is
`3.553e-14` against a tolerance of `4.359e-8`, and on the smallest cells
`5.7e-16` against `2.5e-11`. The instrument is summing what the preprint says
it is summing.

**The positive control - the pipeline can see "no concentration".** Replace
the telescope by `1 + 2J` terms renormalised to equal mass (A1) and the same
pipeline reports, over all 45 cells at `eps = 2^-20`:

| quantity | control | what "no concentration" predicts |
|---|---|---|
| needed groups / `N_G` | **1.000 in every cell** | 1 |
| `gamma` (`d = 1, 2, 3`) | **0.900, 1.799, 2.699** (`R^2 = 1.000`) | `0.900 d` |
| `kappa` (shell decay) | **-0.90 .. +0.15** | 0 |
| simplex radius `A` vs `J` | slope **1.000, 2.000, 3.000** | `d` |

`0.900 d`, not `d`, is exactly right: fitting `(1 + 2J)^d` against `J^gamma`
over the grid's range `J in {3..7}` has least-squares slope `0.8998 d`. The
control reads "every group is needed" to three decimals. A pipeline that can
report no concentration where there is none can be trusted to report
concentration where there is some.

## 4. Result: `gamma ~ d`. H0 confirmed, H1 and H2 refuted

**P2.** The least `k` such that the `k` largest-magnitude groups reproduce the
full sum to relative `eps`, fitted as `k ~ J^gamma` over the `L` sweep with
three instances pooled:

| `d` | `gamma` at `eps = 2^-20` | `R^2` | `gamma` at `eps = 2^-10` | control | H0: `d` | H1: `d/2` |
|---|---|---|---|---|---|---|
| 1 | **1.127** | 1.000 | 1.026 | 0.900 | 1 | 0.5 |
| 2 | **2.221** | 0.999 | 1.931 | 1.799 | 2 | 1.0 |
| 3 | **3.298** | 0.998 | 3.665 | 2.699 | 3 | 1.5 |

Every fitted `gamma` is at or slightly above `d`, and all six are more than
twice `d/2`. H1 is refuted on this family. H2 (`gamma ~ 0`) is not close.

The telescope *does* prune groups at a fixed `J` - at `d = 3, eps = 2^-20` an
oracle needs 36% of the groups at `J = 3` - but **the pruned fraction shrinks
as `J` grows**: 0.364, 0.457, 0.527, 0.592, 0.591 at `J = 3..7` (mean of the
three instances). A fraction
that rises toward the control's 1.000 is precisely a `gamma` at or above the
control's, which is what the fits report. This is the whole result in one
sentence: the smoothing concentrates by a constant factor, not by an exponent.

**P3 - why.** The mass does decay geometrically in the shell index
`m = sum_i j_i`: the fitted `kappa` is positive in every telescope cell
(`1.36 .. 6.79`, against `-0.90 .. +0.15` for the control), so the
preregistered "no geometric decay" falsification (slope `> -0.25`) does not
fire, and P3's own `kappa >= 1` holds in every cell. But `kappa` **falls as
`J` grows** - at `d = 3`: `4.26, 2.86, 2.08, 1.60, 1.38` at `J = 3..7`, so
`kappa J` only falls from 12.8 to 9.7 while `J` more than doubles - while the
number of groups in shell `m` grows combinatorially. At `d = 3, L = 16` the
largest `|C_g|` falls from `7.0` in shell 0 to `1.3e-3` in shell 15 and
`2.5e-20` in shell 21, while the shell population rises to 336 at shell 11.
The budget is set by `kappa J`, not by `kappa`, and `kappa J` does not grow.

**P4 - the preregistered falsification of H2 fires.** H2 required the simplex
radius `A` meeting `eps` to be set by `eps` alone. It is not: `A` grows with
`J`, with slope `1.000, 1.933, 2.767` for `d = 1, 2, 3` (control: `1, 2, 3`).

## 5. Read back into the constant

A measured `gamma` *is* a schedule: if an error budget needs `J^gamma` groups,
the local factor is `n^{gamma/2}` and the schedule's `nu` is `2d/gamma`.
Evaluated by the PR #2970 tool
(`cargo run --release --example zhang_constant_table -- --gamma <label>:<d>:<gamma>`):

```
                family    d    gamma       nu        c    alpha*   crossover
     H0 (the preprint)    3    3.000    2.000   3.4641    3.4641         423
 H1 (what sqrt6 needs)    3    1.500    4.000   2.4495    4.8990         185
          measured s=d    1    1.127    1.775   3.6775    3.2631         488
          measured s=d    2    2.221    1.801   3.6505    3.2872         479
          measured s=d    3    3.298    1.819   3.6321    3.3039         474
   measured s=2 (void)    3    2.742    2.188   3.3118    3.6234         381
   measured s=2 (void)    4    3.230    2.477   3.1129    3.8550         329
   measured s=2 (void)    5    3.961    2.525   3.0832    3.8920         321
```

The measured `s = d` rows sit slightly *worse* than the preprint's own
schedule (`c = 3.63..3.68` against `3.4641`), because the pre-asymptotic fits
come out a little above `d`. The honest reading is `gamma = d` within this
grid's reach, with **no room at all** underneath it. For scale: H1 in full
would have moved the crossover against Pollard rho from 423 bits to 185 bits.

## 6. Figure

![ZS-2](figures/zs2-concentration.svg)

**(a)** the fraction of groups an oracle needs, against `J`, telescope
(solid) and control (dashed, pinned at 1.000); **(b)** the shell profile at
`d = 3, L = 16` - `max |C_g|` falling (left, log) against the shell
population rising (right, grey), with the simplex radius the budget needs;
**(c)** the verdict: every fitted `gamma` against `d`, with H0 (`gamma = d`),
the control line (`0.9 d`) and H1 (`gamma <= d/2`).

## 7. ZS-2b (correlated forms) is void, and why

Amendment A3 repeated the measurement with the `d` interval restrictions
imposed on linear forms `p_i(z) = sum_k a_ik z_k` over an `s = 2` lattice -
the case that actually occurs in the preprint, where `d` conditions are
imposed on a lower-dimensional sphere-sum variable and the groups are
therefore correlated. P1 passes in all 36 cells (largest `2.296e-15` against
`3.027e-9`), and the telescope fits are
`gamma = 2.742, 3.230, 3.961` at `d = 3, 4, 5` (`R^2 >= 0.980`), i.e.
`nu = 2.19, 2.48, 2.53` and `c = 3.31, 3.11, 3.08` in the table above.

**That run is void by §4 of the protocol**, which says the equal-mass control
must report `gamma ~ d`, `kappa ~ 0` and `k ~ N_G`, "if it does not, the
pipeline cannot certify concentration anywhere and the run is void". On this
family the control reports `gamma = 2.100, 2.325, 2.232` at `d = 3, 4, 5` and
its needed fraction falls from `1.000` at `J = 3` to `0.58 .. 0.60`
(`d = 3`) and `0.32 .. 0.37` (`d = 4`) at `J = 7`. The control fails, so the family's numbers are an observation, not
evidence.

The diagnosis is A1's construction, not the preprint: equal-mass
renormalisation equalises each term's mass **over the ambient lattice**, and
when `d > s` the sum runs over an `s`-dimensional slice on which those
renormalised terms are no longer equal-mass. The control therefore
"concentrates" for a reason that has nothing to do with the telescope. Fixing
it means renormalising over the restricted set - the first item of ZS-3.

Two things are worth recording about the void run, neither of them a result:
its `gamma` is **above** its own control's `gamma` and above `d/2` in every
cell, so the void is not hiding a success for H1; and `nu` rises with `d`
(2.19, 2.48, 2.53), which is the one direction in this whole experiment that
points toward a larger `nu`, on three points, on a void run, with the `d = 5`
row fitted from two `J` values. It is a reason to run ZS-3, not a result.

## 8. What this closes, and what it does not

**Closes.** On uncorrelated instances, `smooth-cutoffs` - "the error budget
needs only `X_n^{d/2}` of the scale groups" - is false, and with it every
two-axis route below `sqrt6` that PR #2970 found, since all three of them
(`+tuple-pruning`, `+fewer-levels`, `+linear-degree-weight`) contain it.

**Leaves open.** The three-axis routes that avoid `smooth-cutoffs`
(cheapest: `c = 2.121`, crossover 131 bits in PR #2970's lattice); whether
`nu` behaves differently on correlated instances, which ZS-2b could not
settle; and the preprint's `e_node = 6` itself, which the constant map shows
is the other factor of `c = 2 sqrt(e_node / (kappa nu))`.

**Does not establish anything about the worst case.** These are toy lattice
sums with sampled phases, `d <= 5`, `J <= 7`, in double precision. They are
not a proof, not an implementation of the preprint's Sections 5-10, and not a
measurement of any curve. `X_n` at 256 bits is about 60, where this grid
reaches 7.

## 9. What went wrong

1. **P1 failed on the instrument's first self-test** (`2.22e-16` against a
   paper bound of `2.9e-20`). The cause was arithmetic, not the preprint: at
   `A_0 = 4` the bound is below the f64 round-off floor of the sums it bounds.
   Amendment A2 moved the grid to `A_0 = 3`, added a measured round-off floor
   (forward against backward summation) to the tolerance, and a unit test
   pins `J` unchanged between `A_0 = 3` and `A_0 = 4` on this grid.
2. **ZS-2b's first run reported `gamma = 10.8` and `25.5`.** 23 of its 36
   telescope cells had `|S_smooth|` below `2^-30` times the absolute mass,
   most of them exactly zero: with `d > s` and independent interval offsets
   the `d` conditions are jointly unsatisfiable on the `s`-dimensional
   lattice, so the restricted sum is empty and the fit is reading noise. The
   preregistered floor would have caught it, and the runner had not applied
   it. Amendment A4 planted a witness `z*` and set `a_i = p_i(z*) - off`, and
   applied the floor to every fit; in the present run all 36 cells are above
   the floor.
3. **The control failure of §7** was found by the control doing its job.

## 10. Reproduce

```
cd suite && cargo test --release --lib cryptanalysis::zhang_scale_groups   # 10 tests
./build.sh    # rebuilds tables.raw, results.jsonl, gammas.tsv, figures, REPORT.pdf
```

`tables.raw` is the runner's own output, and [`TABLES.md`](TABLES.md) quotes
it verbatim. Every number in this report is in it.

`results.jsonl` (449 records) and `figures/*.png` are regenerable and are
**not committed**. The lab's artifact policy sends a data-suffixed file over
64 KiB to the S3 store, and that store is not reachable from this runtime:
the AWS CLI was missing (installed here with `pip install awscli`), and the
credentials this environment carries are rejected by the bucket -
`aws s3 cp` to `s3://setec-astronomy-artifacts/store/` answers
`InvalidAccessKeyId: The AWS Access Key Id you provided does not exist in our
records`, and `head-object` answers 403. **Blocker, not a choice**: the two
files' SHA-256 sums are recorded in [`build.log`](build.log) instead, and
`./build.sh` regenerates both from the pinned seeds. Run time: 1m47s
single-threaded.

`./build.sh` was re-run end to end after the records were written:
`tables.raw`, `results.jsonl`, `gammas.tsv` and the figure PNG come back
**byte-identical**; the SVG does not, because matplotlib stamps a generation
date and random element ids into it, and its drawing is unchanged.

## 11. Sources checked

The preprint itself (`kzoacn/math`, `paper.pdf`, 16 Dec 2026): §9.2 and (9.3)
for the telescope and the term count `1 + 2J`, (10.2) for
`2^{O(sqrt n + d log log(n+4))} (1 + X_n)^d n^{O(1)} <= D* n^{d/2}`, (10.5)
for the schedule, and line 38 for `n`, `X_n` and `L_q[1/2, c]`. Lab prior art:
PR #2970 (`../constant-map/REPORT.md`) for the constant map, the 72-cell
option lattice and the `kappa <= 1` covering argument; `docs/ACTIVE.md` and
the sibling `workspace:docs/decompositions/zhang-sphere-sum/FRONTIER.md` for
the goal. The shared `research-kb` MCP server was not reachable from this
runtime (`scripts/research-kb`: "no executable found; set RESEARCH_KB_BIN or
put research-kb on PATH"), so no corpus query backs the novelty of the
*mechanism* claimed here; the claim this report actually makes is a negative
one about a specific preprint's own counted product, checked against that
preprint's text.
