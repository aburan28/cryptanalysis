# ZS-5 red-team review: Gaussian-sum prefactor instrument (Appendix A.4 recursion, Lemma 9.2 box schedule)

Reviewer: red-team agent (Sonnet 5.5 session), 2026-12-22. Every statement in this file is a challenge or an
observation of the reviewer and is [pcc:unverified]. Nothing here changes a status or declares a result supported
or refuted; the Coordinator and Validator decide.

## Scope, inputs, limits

Reviewed (all under `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs5-gaussian-sum/` unless absolute):
`PROTOCOL.md` (sha256 `a0c57ec0...`, includes both post-outcome amendments), `seeds.json`
(`e33d8d23...`, matches RESULT.md), `results.jsonl` (`48e5a1c0...`, 42 rows, matches RESULT.md),
`replay-s2-e2-rep0.jsonl`, `RESULT.md`, `figures/make_figures.py`;
`/home/user/cryptanalysis/suite/src/cryptanalysis/zhang_gaussian_sum.rs`,
`/home/user/cryptanalysis/suite/examples/zhang_gaussian_sum.rs`; bench records
`/home/user/cryptanalysis/benchmarks/records/20261221T2330Z-zhang-zs5-gaussian-sum.json` and
`...20261222T0041Z-zhang-zs5-gaussian-sum-s4-stretch.json`; paper text
`/tmp/claude-0/s/596847034717/scratchpad/paper/paper.txt` (Theorem 9.1, Lemma 9.2, Appendix A.1-A.4, read as data);
model `/home/user/workspace/docs/decompositions/zhang-sphere-sum/model.json` (option
`nodes.gaussian-sum.appendix-a-recursion`, regime `prefactor-toy`); `docs/ACTIVE.md` ZS-5 lines in both checkouts;
rules `/home/user/crypto/AGENTS.md` ("The rule: boundary, table, ratio" l.1315, 5a l.1458, "Beat the fastest external [pcc:unverified]
tool" l.358, "Model tiers" l.1090) and `/home/user/cryptanalysis/AGENTS.md` ("Name the obstruction", "Preserve scope
and report evidence"; the cryptanalysis AGENTS.md carries no "boundary, table, ratio" section, the crypto one does).

What I ran (read-only on evidence; probes wrote only to the scratchpad `.../scratchpad/redteam/`):
* `cargo test --release --lib zhang_gaussian_sum` in `suite/`: 8 passed, 0 failed (7.8 s).
* Recomputed OLS, lack-of-fit and sub-fits from `results.jsonl` with `python3 -I` (numbers below).
* Probes with a copy of the current example binary (`zgs_current`, sha256 `47a1ff44...`, the 00:53 rebuild): P sweep,
  eps sweep, guard-bit sweep (commands in C5 and C10). These are outside the frozen design and are not evidence for
  or against the frozen cells; they test sensitivity of the claims.

Limits of this review (stated, not silently dropped):
* I ran no git command (forbidden by the dispatch), so I cannot attest that the artifact set is committed. Every
  `results.jsonl` row carries `commit = a2540a3...+dirty`, and the bench records say `commit_dirty: true`; the
  instrument that produced the rows was therefore not a committed state (see C6). Per the red-team contract this
  means the durable-evidence requirement is unconfirmed, not met.
* No research-kb or lead-atlas query was run; I make no novelty claim. The lessons ledger was not touched (dispatch).
* No external theta implementation (FLINT/Arb `acb_theta`, PARI, Sage, mpmath) is installed here, so C2's external
  comparator is a recommendation, not a measurement.

## What reproduces (so the findings below are read against it)

* The fit: `log2(ring_ops/levels) = 11.325 + 6.177 s`, slope half-width 0.0748 (t = 2.120, 16 df), n = 18, and
  `log2(ring_ops/tcalls) = 10.881 + 2.008 r`, half-width 0.0305: identical to RESULT.md. [pcc:unverified]
* `tcalls = levels * 2^s (2^(s+1) - 1)` holds in all 18 rows. [pcc:unverified]
* Slope is stable under the normalisations I tried: total ring ops (no division by levels) 6.209 +- 0.109; eps = 2^-2
  only 6.166, eps = 2^-4 only 6.188; fixed-point multiplications alone 6.187; surviving doubling terms per level
  only 5.351 +- 0.067. [pcc:unverified]
* Replay: the s = 2, eps = 2^-2, rep 0 counters in `replay-s2-e2-rep0.jsonl` equal the frozen row field by field;
  my own run of that cell with `zgs_current` also gave ring_ops 1.757e8, tcalls 336, depth 12. [pcc:unverified]
* The registered kill (lower end of the slope interval >= 2) is met by a margin of 4.1 bits per unit s under every
  variant above; none of the findings below moves the lower end near 2. [pcc:unverified]

## Answers to the five attack questions, in one place

1. Fair charge? The counts are a faithful tally of the paper's own A.1/A.4 organisation (T calls per level and 4^r
   pair terms per doubling step are literally in A.4 and (A.2)); the substitutions listed in PROTOCOL change the
   constant, not the s-exponent, at s <= 3 (table in "Q1" below). The risk is not inflation of the kill but (a) the
   unit is not comparable to the incumbent (C2) and (b) the regime mapping (C3).
2. Three points: enough for "c is not <= 2" (the paper's own counts give c >= 4.1, C4), not enough for the
   extrapolations in RESULT.md (C3). The `levels` division hides nothing in the slope (C12).
3. Hidden assumptions and amendments: C7, C8, C11.
4. Kill criterion vs model.json: they differ (C1).
5. Cheapest falsifications: section "Cheapest tests" at the end.

### Q1 table: implementation choice versus the s-exponent [pcc:unverified]

| choice (PROTOCOL deviation or counting rule) | direction | size at s = 1..3 | evidence |
|:--|:--|:--|:--|
| Fincke-Pohst instead of Voronoi lists | inflates constant if anything; no slope effect seen | cvp nodes are 0.15, 0.08, 0.04 percent of ring ops at s = 1, 2, 3; rational ops 1.7, 1.2, 0.8 percent at s = 1, 2, 3; nodes per level slope 5.29 < ring slope 6.18 | `results.jsonl`, recomputed |
| `R` from lcm of denominators | deflates `J` (polynomial in s, not an exponent) | `J` multiplies steps linearly | `zhang_gaussian_sum.rs` l.624-643 vs paper A.3 (`J = max(6, 2 ceil(log2 B0))`, `v = r + 3u + 12`) |
| working precision `p_G + 32 + J(r+2)/2` | slope-neutral, absolute counts not | s = 1 to 2 slope per level 6.34, 6.35, 6.39, 6.38, 6.42 at P = 16, 32, 48, 96, 160; absolute per-level ring ops grow 1.7x to 1.8x from P = 16 to 160 | my probe, C10 |
| ring op = one fixed-point or rational operation at any width | deflates the bit cost slope (p grows with s through `J(r+2)/2`, 330 to 460 bits) | not measured | caveat 2 of RESULT.md |
| f64 threshold scan not counted | deflates, about 2J 4^r comparisons per call, same 4^r growth as the counted work | about 3 percent of the count, in cheap comparisons | derived from `t_call` l.714-717 |
| exact rational operations inside the weight loop (`e = d + d - d`, `e * 2^(jj+1)`, `from_rat`) not counted | deflates by a constant | roughly 4 operations per surviving term against 44 to 142 counted | `t_call` l.719-723 |
| weights recomputed per (h, a, b, step), no sharing of the h = 0 half across the 2*4^s calls of a level | inflates constant (at most 2x), not slope | RESULT caveat 3 | `t_call` l.656-690 |
| benign instance family: `A_0 = eps (I + diag(k/8) + offdiag(+-k/16))`, power-of-two denominators, eps = 2^-2, 2^-4 | direction unknown; see C11 | ring ops per surviving term 44.5, 88.8, 142.3 (growth 2.0x then 1.6x) | C11 |

## Findings, ordered by severity

### C1. The registered kill is not the model's kill; the model-level kill was decided afterwards by a local-slope comparison

Severity: weakens (it blocks reading the result as the model option's kill as worded; it does not block the
registered kill). Class: unsupported. [pcc:unverified]

Evidence:
* `model.json`, option `appendix-a-recursion`: acceptance "fitted prefactor 2^(c s) with c <= 2 and interval excluding
  the (s+1)^(s+1) curve on the ladder s = 2..12"; kill "growth consistent with (s+1)^(s+1) or [the comparative of fast, as in the model text] on the ladder" [pcc:unverified].
  `PROTOCOL.md` HA: acceptance "upper end <= 2" (second conjunct dropped), kill "lower end >= 2", presented as
  equivalent to growth above `2^(2s)`. The incumbent curve is "reported beside the fit" with no decision rule. The two
  kill rules are not equivalent: a fitted c of 2.5 fires the registered rule and does not match the model's wording
  (local incumbent slope is about 3), and a c below 2 with upward curvature could match the model's wording. [pcc:unverified]
* `RESULT.md` "Reading for the model" concludes the model's kill "is met on s = 1..3 (6.18 bits per s against about 3)".
  That compares a three-point fitted slope with the local slope of a formula over s = 1..3; the model's ladder is
  s = 2..12. The incumbent slope is `log2(s+1) + 1.44` per unit s and passes 6.18 near s = 26; the fitted line
  `11.325 + 6.177 s` falls below `(s+1)^(s+1)` only beyond s of about 75 (my arithmetic: at s = 74 the fit is 468.4
  bits against 467.2, at s = 80 it is 505.5 against 513.5), so "twice as steep" is a statement about the measured window, not about the two families.
  [pcc:unverified]
* Three x-values cannot separate an exponential from a `(s+1)^(s+1)` shape directly. The sign of the observed
  curvature (per-level increments 6.37 then 5.96 to 6.00, `RESULT.md` table; eps-split in my recomputation: 6.371,
  5.962 at eps = 2^-2 and 6.372, 6.004 at eps = 2^-4) is the exponential-like sign, but nobody tested it.
  [pcc:unverified]
* The paper's Theorem A.1 claims `2^{O(s)}`; a measured `2^{6.2 s}` is an instance of that claim with a large
  constant, so the measurement refutes the owner's target `c <= 2`, not the paper's asymptotic form. The text in
  `RESULT.md` title and `ACTIVE.md` ("kill met") does not say which. [pcc:unverified]

Fix: state two separate outcomes. (i) Registered: c >= 2 at 95 percent on s = 1..3 for this implementation
(met). (ii) Model-wording kill on the ladder s = 2..12: not decided by this run; record the ladder shortfall as
partial. If (ii) is wanted from this data, pre-state a rule that compares the fitted curve with `(s+1)^(s+1)` at
named s values with the interval propagated, and mark the ladder as extrapolated beyond s = 3. Cheapest test: none
beyond C4's derived bound; the incumbent comparison also needs C2.

### C2. The incumbent arm is an unpriced formula in an unstated unit, and the reference arms that are available were not priced

Severity: weakens (blocks any ratio to "the incumbent" being cited). Class: unpriced. [pcc:unverified]

Evidence:
* `PROTOCOL.md` "Note on the incumbent": the string `(d+1)^(d+1)` does not occur in the paper text; the model
  carries it as an owner figure ("nothing measured yet", `model.json` regime `prefactor-toy`, `standing_note`).
  The candidate is in counted ring operations (fixed-point and rational operations at 330 to 460 bit width, plus the
  polynomial factor in `N + P`: intercept 11.3 bits and about 3.6 bits for 11 to 13 levels); the incumbent is a
  bare dimension factor with no unit and no polynomial factor. `crypto/AGENTS.md` "The rule: boundary, table,
  ratio" requires candidate and reference in the same unit, one table, a ratio column, the reference named before
  measuring; none of that exists here. [pcc:unverified]
* The instrument already measures a naive arm on the same instances: `direct_count` is 18 to 20, 32 to 34, 289 to 342,
  1056 to 1088, 6120 to 6460, 40320 to 47915 points for (s, eps) = (1,2), (1,4), (2,2), (2,4), (3,2), (3,4). Mean
  ring ops divided by direct points are 1.06e5, 7.3e4, 5.4e5, 1.8e5, 1.7e6, 3.0e5 (my recomputation). The log2 direct
  point count grows 4.1 to 4.3 bits per s at eps = 2^-2 and 5.0 to 5.3 bits per s at eps = 2^-4, i.e. within
  roughly 1 to 2 bits of the recursion's 6.18, so against this arm the recursion is far more expensive in absolute
  terms and not "twice as steep". RESULT.md prints `direct points` as a column and never uses it as a comparator.
  [pcc:unverified]
* AGENTS "Beat the fastest external tool" (crypto l.358) asks for the fastest external implementation on the same
  inputs. The summed object is a Riemann theta value: `sum_z exp(-pi (z-a)^T A (z-a)) e(z^T C z + beta.z + gamma)
  = theta(w, tau)` with `tau = 2C + iA` (`Im tau = A` positive definite) and a complex `w = beta/2 - iAa` (my
  derivation). The paper itself names Elkies-Kieffer for this object (A, first paragraph). No external theta
  evaluator was timed on the 18 instances. [pcc:unverified]
* Section 5a of the crypto AGENTS.md (band at 0, 0.1, 1 GAE per unpriced operation on every arm, references included)
  is not applied; the gap is 35 bits at the extrapolated point so the order would survive any band, but the
  incumbent arm still has no operation count to price. [pcc:unverified]

Fix: add rows for (a) direct enumeration with the same counters (fixed-point `exp`, `cis`, one multiply-add per
term), (b) an external theta evaluator on the same 18 instances, (c) the formula incumbent labelled "formula, unit
undefined"; one table with ratio columns. Cheapest test: (a) is a few lines in Rust and seconds of CPU; (b) is minutes
once `acb_theta` or PARI is installed.

### C3. The extrapolations (2^73 at s = 10, 35 and 53 bits, 12 hours at s = 4) rest on three x-values, ignore lack of fit, and use a regime mapping the paper does not give

Severity: weakens. Class: unsupported (extrapolations), wrong (mapping `s = d`). [pcc:unverified]

Evidence:
* Only s = 1, 2, 3 were fitted (six cells each); the s = 4 cell was censored. `crypto/AGENTS.md` section 5: "Fit empirical
  exponents over at least four sizes ... distinguish a derived bound from a fitted exponent." Four sizes were not
  reached and the text does not label the fitted 6.18 against a derived value (C4). [pcc:unverified]
* The quoted half-width 0.075 is a within-model interval. A lack-of-fit test against the six-cell means at
  s = 1, 2, 3 gives F(1, 15) = 25.5 (t_15 = 5.05, two-sided p about 1.4e-4): the straight line does not describe the
  three means (SSLOF 0.150 of SSE 0.239; pure error SSPE 0.089, which alone would give a half-width 0.047). The
  interval says nothing about the slope at s = 10; the observed curvature is negative (increments 6.37 then 5.96).
  [pcc:unverified]
* `RESULT.md` "Extrapolated" and the abstract take `d = 10` with `s = d`. The paper does not run Appendix A at
  `s = d`. Section 9.4 (paper l.1526-1527): "The extra 2d variables ... Lemma 9.2 applies"; Lemma 9.2 proof (l.1400):
  "the unrestricted routine on `s + m + 2m l` variables". With `m = 2d` the routine's lattice dimension is
  `s + 2d(1 + 2l)`, at least `s + 22 d` for the schedule's own `l = 5..7` (the Layer B table, `vars` column: 11 to 90
  already at `m = 1..6`). At `d = 10` that is a rank-2s Gaussian sum with `s_eff >= 230`. RESULT.md itself quotes
  `2^79` and `2^568` for `vars = 11` and `90` but the "Reading for the model" paragraph and the PR/ACTIVE summaries
  use `s = 10`. The mapping `s = O(d)` of the model is then not "s = d", and the kill is stronger than reported
  while the quoted exceedance (35, 53 bits) is not the cost of anything in the paper's pipeline. [pcc:unverified]
* The 12 hour estimate for s = 4 is an extrapolation from the s = 3 throughput (2.1e7 counted ops per second, a
  4-thread aggregate on a shared machine, `isolation: unstated` in the bench record); a timeout is not a measured
  cost (AGENTS "Name the obstruction": a bounded failed run does not establish impossibility). [pcc:unverified]

Fix: delete or relabel the s = 10 numbers as "fit extrapolated outside the data, mapping unspecified"; report
`s_eff = s + 2d(1 + 2l)` where the paper's pipeline is meant; replace by the derived bound in C4 for any statement
at s = 10. Cheapest test: C-test 2 below (sampled-call ladder, s = 4 and 5).

### C4. The preregistered acceptance was unattainable by construction; the paper's own counts give a floor of 4.16 bits per unit s that the report does not state

Severity: weakens (it reframes what the measurement adds; the kill stands more firmly). Class: unsupported (claim
of necessity), unpriced (floor missing from the table). [pcc:unverified]

Evidence:
* A.4 (paper l.2127): at most `2 J0` Gram entries per level, each an average of `J0 = 2^s` rank-2s calls, i.e.
  `2^s (2^(s+1) - 1)` T calls per level (the instrument: 6, 28, 120, confirmed by the identity in all 18 rows).
  A.1/A.2 (paper l.1901-1936, l.2002): each call tabulates `S_{h,a}` for `h in {0, c}`, `a in {0,1}^r`, i.e.
  `2^(r+1) = 2^(2s+1)` translates, each needing a closest-vector query. One operation per translate gives a floor
  of `2^s (2^(s+1) - 1) * 2^(2s+1)` per level: 5.58, 9.81, 13.91 bits at s = 1, 2, 3 (slope 4.16 bits per s) and
  41.9993 bits at s = 10 (45.6 bits for 12 levels). This floor exceeds `(d+1)^(d+1) = 2^38` and `2^20` at s = 10
  without fitting anything, and `c >= 4.1 > 2` for the algorithm as written. [pcc:unverified]
* So the registered acceptance "c <= 2" could not have been met by A.4 as written, and the report presents a fitted
  6.18 where a derived 4.16 plus a measured excess of 2.0 bits (surviving terms about `2^(1.6 r)` plus ring ops per
  term growth) is the accurate decomposition. `crypto/AGENTS.md` "boundary, table, ratio" asks for a lower bound
  that informs the comparison to be included alongside the reference. [pcc:unverified]
* RESULT.md caveat 3 says that reaching `c <= 2` "would have to remove both the 4^r scan and the 4^s Gram count".
  That is a statement about A.4 as written; no argument is given that no reorganisation (for instance sharing the
  h = 0 tables across a level, or restructuring the rho average) reaches `c <= 2`. It is untested, and the sentence
  in the "Reading for the model" paragraph that leaves it untested is the supported one. [pcc:unverified]

Fix: add the floor line and the derivation to RESULT.md; classify the fitted c as "measured constant above a derived
floor"; keep the necessity claim scoped to A.4 as written. Cheapest test: zero CPU.

### C5. The instrument returns silent wrong values outside the frozen eps range, and the control cannot see precision

Severity: weakens (validity domain of "implementation of Appendix A"; the 18 frozen cells are each checked).
Class: wrong (outside the tested region), unsupported (generality). [pcc:unverified]

Evidence (probes, `zgs_current`, P = 48 unless stated, output files under the scratchpad `redteam/`):
* `a --s 1 --eps-exp 12 --reps 1`: depth 1, tcalls 4, `rel_err = 1.00e0` (value returned as zero). The same with
  `--guard-extra 100, 400, 1000`: `rel_err = 1.00e0` each time, so more working bits do not repair it.
* `a --s 1 --eps-exp 11 --reps 3`: rel_err 1.00e0, 6.69e-8, 4.71e-6; `--eps-exp 13`: 1.00e0, 7.9e-16, 1.00e0;
  `--eps-exp 14`: 1.00e0, 1.00e0, 9.2e-16; `--eps-exp 16`: 1.00e0, 1.00e0, 6.3e-16.
* `a --s 2 --eps-exp 12`: depth 17, rel_err 5.57e-1. Valid at eps = 2^-8 (s = 2: 1.1e-14) and 2^-10 (s = 1: 5.9e-16).
  [pcc:unverified]
* The branch is plausibly `rec` l.923-925 (`diag[star].re <= thr` returns zero) after a wrong T value; cause not
  diagnosed here, and not a precision shortage (guard sweep). [pcc:unverified]
* The frozen design uses only eps = 2^-2 and 2^-4, where direct enumeration is trivial (at most 47,915 points) and the
  recursion has no reason to be used; the regime Appendix A is for (wide Gaussians, tiny `A`) is exactly where the
  instrument fails, and `evaluate` has no internal self-check that would flag it. [pcc:unverified]
* The correctness control compares with an `f64` direct sum; the observed error is identical at P = 16 and P = 160
  (s = 1: 1.17e-16; s = 2: 3.20e-16, my P sweep), i.e. it is the reference's own rounding floor. The gate (2^-40) is
  256 times looser than the claimed tolerance P = 48 (2^-48 = 3.6e-15) and the worst absolute error among the 18 cells
  is 1.45e-14, which is not below 2^-48. So the control confirms values to about 1e-14 and cannot test that the
  precision schedule is sufficient or necessary. [pcc:unverified]

Fix: add a failing-regime row to RESULT.md (limitation, not hidden); diagnose with the printed `diag[star]` at depth 0;
raise the reference to fixed-point direct summation at the same P for s <= 3; add an assertion or flag in `evaluate`
for a zero value at depth 1 with a non-trivial direct sum. Cheapest test: under 5 minutes (C-test 4).

### C6. Instrument identity: dirty tree, no source or binary hash, source edited while the frozen run was in flight

Severity: weakens. Class: unsupported. [pcc:unverified]

Evidence:
* Rows: `commit = a2540a3...+dirty`; bench records: `commit_dirty: true`, no source or binary digest in `raw`.
* Timeline from the filesystem (stat, not git): module source mtime 2026-12-21 23:41:37; frozen Layer A started
  23:30:18 (s = 1, 2) and 23:30:59 (s = 3, ended about 00:33); the example binary in `suite/target/release/examples/` was
  rebuilt 00:53 (sha256 `47a1ff44...`), while the s = 4 stretch ran a scratchpad copy `zgs_frozen`
  (sha256 `95caa98e...`, not durable, not in the bench record). The edit between run start and run end is described as
  "lint-only" in RESULT.md; only one cell (s = 2, eps = 2^-2, rep 0) was replayed against the rebuilt binary.
  `PROTOCOL.md` has no digest in RESULT.md or the bench record. [pcc:unverified]

Fix: record the SHA-256 of the source at run time and of the binary that wrote `results.jsonl`; replay all twelve
s <= 2 cells (about 45 seconds in the frozen run) and all six s = 3 cells if affordable with the final binary and
diff the counters. Cheapest test: C-test 3.

### C7. Post-outcome amendments to the protocol, and exposure before the freeze

Severity: weakens (cosmetic for the verdict, material for audit). Class: unsupported (cannot be checked from the
artifact set). [pcc:unverified]

Evidence:
* "Amendment 2026-12-22 (wording only, made after the Layer A and B outcomes were known)" changes the reading rule
  from a "standard-error interval" to a "two-sided 95 percent Student interval": these are different intervals
  (about 1 versus 2.12 standard errors); the hypothesis block already said 95 percent, so the reading rule was
  inconsistent, but the amendment is not wording only. Immaterial here: the lower end exceeds 6.0 under either.
* The same amendment adds that the ring-ops total "additionally excludes the `f64` threshold scan"; a counting rule
  stated after the outcome (the pre-run counter list says "doubling terms with non-negligible weight" but says
  nothing about the scan cost). Direction: lowers counts; about 3 percent by my estimate (Q1 table).
* "Editorial amendment ... reworded the comparative verb phrase before `2^(2s)` ... to satisfy `lint-prose`":
  an edit of the registered kill sentence after the outcome. The pre-amendment text and its digest are not preserved
  in the directory, so "wording only" is an assertion.
* Development runs at the frozen seeds before the freeze: `A:s=1` (reps 0, 1), `A:s=2` (rep 0) disclosed in PROTOCOL;
  an exploratory `A:s=3:eps=2^-2` rep 0 timing probe disclosed only in RESULT caveat 6. The choice to stop the
  ladder at s = 3 ("the paper's ladder s = 2..12 is infeasible for the constants measured here", PROTOCOL
  "Not done") was therefore made with timing knowledge of the frozen instances. [pcc:unverified]

Fix: add the digest of the PROTOCOL at freeze (from VCS history) and the diff of each amendment to the directory;
move the s = 3 probe disclosure into PROTOCOL.

### C8. The requested ladder was substituted and the obstruction has no problem record; the shortfall is framed as a finding

Severity: weakens. Class: unsupported (framing), process gap. [pcc:unverified]

Evidence:
* Model and workspace ACTIVE.md: ladder s = 2..12; cryptanalysis ACTIVE.md: s = 2..10; run: s = 1..3 with one
  censored s = 4 attempt. RESULT.md: "the ladder s = 4..12 is therefore out of reach of this implementation, which
  is itself the measured shape of the result". That is a resource limit of a particular implementation and host
  (4 shared cores, unstated isolation), not a measured cost and not a mathematical obstruction.
* `grep -rli "zhang\|gaussian-sum\|zs-5\|zs5" /home/user/cryptanalysis/problems` returns nothing: no `problems/`
  record names the ladder shortfall, as "Name the obstruction" requires (what is blocked, parameters, what would
  unblock it, the next discriminating experiment). [pcc:unverified]

Fix: add `problems/zhang-gaussian-sum-ladder-s4-plus.md` with the blocked requirement (s = 2..12 prefactor fit),
the observed limit (s = 4 not finished in 3600 s on 4 shared threads), and unblock criteria (sampled-call ladder of
C-test 2; shared h = 0 tables; a measured single-level s = 4 at about 2^36 operations); keep the model requirement
open, not closed.

### C9. Layer B headline overstates what a closed-form count shows

Severity: weakens (title and ACTIVE wording), cosmetic for the verdict. Class: unsupported. [pcc:unverified]

Evidence:
* The RESULT.md title says Lemma 9.2's "enumerated paths already exceed 2^20 at one box variable". The number is the
  paper's own closed form (`2^m 3^{ml} #u`, with `2 * 3^5 * 7606 = 3.7e6 = 2^21.8` at `m = 1`, `log2(2B0) = 8`)
  under norm-ball pruning only; the protocol and caveat 4 say a feasibility-pruned count is not measured, and the
  paper (l.1376-1378) enumerates "by residual squared radius, since every feasible prefix extends by zeros", i.e.
  with prefix pruning. The count is an upper count of candidate (term, u) pairs, not an enumerated path count.
* H1 (`<= 2^20`, kill "any cell above 2^20, so m = 1 decides") was decidable by hand before the run
  (`2 * 3^5 * 7606`); H0's band `[-5m, 0]` is satisfied by arithmetic (at m = 1 the ratio is exactly `1/24 = 2^-4.585`,
  rows 1-4 of `results.jsonl`). Neither is an experiment; both are evaluations of the paper's formulas, and the
  2^20 yardstick is the Gaussian-sum prefactor target applied to the outer path enumeration, a different quantity.
* In the application `m = 2d` (C3), so `m <= 6` does not cover `d = 10`; `box_schedule_small` asserts paths <= `N_p`,
  which is the same arithmetic.

Fix: retitle the Layer B sentence as "paper's closed-form candidate count exceeds 2^20 at m = 1 (no feasibility
pruning measured)"; mark H0 and H1 as formula checks.

### C10. "Counts depend on precision only through J" is wrong as stated (slope-neutral)

Severity: cosmetic for the slope, weakens the absolute extrapolation. Class: wrong. [pcc:unverified]

Evidence: PROTOCOL deviation 3 and RESULT caveat 2. In `exp_neg` and `cis` the number of Taylor terms and squarings is
charged per operation (`fx_mul += 2` per term), and both are called per surviving term. My sweep
(`a --s 1,2 --eps-exp 2 --reps 1 --p {16,32,48,96,160}`) gives ring ops per level (s = 1): 1.51e5, 1.63e5, 1.74e5,
2.13e5, 2.58e5; (s = 2): 1.217e7, 1.324e7, 1.464e7, 1.778e7, 2.198e7. Levels move with P (11 to 13). Surviving terms
per call move only 10 to 13 percent over the same range. Slope s = 1 to 2 per level: 6.34, 6.35, 6.39, 6.38, 6.42.
So the s-exponent is robust to P; absolute counts and the intercept are not (a factor 1.7 to 1.8). [pcc:unverified]

Fix: correct the sentence; label the intercept and any whole-evaluation figure with P = 48.

### C11. Instance family: the local slope may not be the asymptotic slope (ring ops per surviving term)

Severity: weakens. Class: unsupported (direction unknown). [pcc:unverified]

Evidence: surviving terms per call 652, 5799, 52765 (growth 8.9x, 9.1x, i.e. `2^(1.58 r)`), but ring ops per
surviving term 44.5, 88.8, 142.3 (growth 2.0x, 1.6x, decelerating). Per surviving term the code charges about 14
counted operations when the excess `e` is exactly zero (weight 1, `t_call` l.720-721) and about 44 to 200 more when an
`exp_neg` series is run. My reading (hypothesis): the family `eps (I + noise)` with denominators 2^k and `D = 4C` with
entries `k/4` has many exact ties at small `r`, so the fraction of terms needing the series rises with s and will
saturate; if so the asymptotic per-level slope is nearer the term-count slope (5.35) than 6.18, still well above 2.
No hard instance (large condition number, large denominators, realistic `G` with dynamic range) was run.
[pcc:unverified]

Fix: count `e = 0` terms separately in `Stats`; run at least one family with dense random rational `A` and
denominators not powers of two at s = 1, 2.

### C12. The per-level normalisation hides nothing in the slope, only in the intercept and the depth

Severity: cosmetic. Class: (answer to question 2). [pcc:unverified]

Evidence: total-ops slope 6.209 +- 0.109 versus per-level 6.177 +- 0.075 (my recomputation); depth is 11 to 13 for all
s, set by `stops` (`2^(2k-h) >= 64 (s+m+1)^2` with `m = P + (s+6)k`), not by the paper's worst-case depth `k = 4 H0`;
depth moves with P (11 to 13 over P = 16..160, my sweep). The whole-evaluation figure "+3.6 bits for 11 to 13
levels" is therefore P = 48 specific. [pcc:unverified]

Fix: none needed for the slope; label intercept and depth as P = 48.

### C13. What the unit tests do and do not test

Severity: cosmetic. Class: scope of evidence. [pcc:unverified]

Evidence: `recursion_matches_direct_s1` (s = 1, eps = 2^-2, reps 0 and 1) and `recursion_matches_direct_s2` (s = 2,
eps = 2^-2, rep 0) assert `rel_err < 2^-40` against the `f64` direct sum. They test value agreement on three small
instances in the easy regime. They do not assert any counter identity (`tcalls`, `levels`), do not exercise eps >= 2^-8
where the instrument fails (C5), contain no negative control (a precision-starved run that must fail), and cover
neither s = 3 nor eps = 2^-4 (those are covered only by the frozen run). `box_schedule_small` asserts
`paths <= N_p`, a restatement of the formula. The claim under test (the growth law) is therefore supported by the frozen
run and the T-call identity I checked, not by the unit tests. [pcc:unverified]

Fix: add a counter-identity test and a P-sensitivity test; keep them in the module.

## Things I looked for and did not find a problem with

* Figure script reads `results.jsonl` and plots the fitted constants; no hard-coded data besides the printed fit.
  [pcc:unverified]
* Layer B schedule against the paper: `l` rule, `A` least even `>= W^(1/5)`, `T = A^2 + 1`,
  `H_T = floor(4 m T^2 / 3)`, `W' = ceil(40 W^(3/5))` by integer fifth roots, frequency periods `8h(m_i + 1)`: I
  find them consistent with Lemma 9.2 and (8.3) as quoted. [pcc:unverified]
* The extrapolation arithmetic inside RESULT.md (2^72.3 to 2^73.8, 2^55.6 against 2^36.0, 2^36.0 per level and 2^39.7
  total at s = 4, 4.4e4 s) is internally consistent with the fit. [pcc:unverified]
* Scope: toy synthetic instances, no curve, no key material; the m = 83 rule for ECC2K-130 IC evidence and ICV1
  curve naming are not engaged. [pcc:unverified]

## Cheapest tests (CPU in minutes; none run by me unless stated)

1. Zero CPU: put the derived floor `2^s(2^(s+1)-1) * 2^(2s+1)` beside the fit (4.16 bits per s; 42.0 bits at s = 10) and
   the surviving-term slope 5.35; decides whether anything outside C4 is needed for "c is not <= 2".
2. About 7 minutes on 4 threads: a sampled-call ladder. Run N random (pair, rho) T calls of the first level at s = 4
   (about 8e7 counted ops each, 16 calls) and s = 5 (about 8e8 each, 8 calls), multiply the mean by the exact
   `2^s(2^(s+1)-1)`; per-level cost at five sizes, tests curvature (C3, C11) and the "at least four sizes" rule.
   Needs a small new example target; outcome changes: mean per-call below the fit's `2^(10.88 + 2.008 r)` extrapolation
   by more than 1 bit at r = 8 or 10 means the 6.18 is a small-s artefact (state c as at most 6); on the line, the
   fit survives.
3. About 1 minute: replay all twelve s <= 2 cells with the final binary and diff every counter; add source and binary
   SHA-256 to the record (C6).
4. About 5 minutes: print `diag[star]` at depth 0 for `--s 1 --eps-exp 12 --reps 1` and a fixed-point direct
   reference for s = 1, 2 (C5).
5. Minutes after installing an external tool (not done: none installed): time FLINT `acb_theta` or PARI on the 18
   instances (`tau = 2C + iA`) and add the row to the table (C2).
6. Seconds: add the naive direct arm with the same counters (C2); count `e = 0` terms (C11).

## Verdict

**Kill holds with corrections.** [pcc:unverified]

The registered kill (lower end of the slope interval at least 2) is met with a margin of about 4 bits per unit s, and
every variant I tried (total instead of per-level, per eps, per P, multiplications only, surviving terms only) keeps
the slope between 5.3 and 6.4; the paper's own T-call and table counts give a floor of 4.16 bits per unit s without
any fit. The corrections to apply before the result is cited:

1. State the outcome as "c >= 2 for A.4 as written, at s = 1..3, constant about 6.2 over a derived floor of 4.16"
   and stop short of the model option's own kill wording until a decision rule against `(s+1)^(s+1)` on s = 2..12 is
   applied or the ladder is marked partial (C1, C8).
2. Remove or relabel the s = 10 extrapolations (2^73, 35 and 53 bits, 12 hours) and replace them by the derived floor;
   do not map `d` to `s = d` (C3, C4).
3. Price the incumbent arm: add the direct arm (same counters) and one external theta evaluator; label the formula
   incumbent as "unit undefined" (C2).
4. Record the instrument digests, the PROTOCOL digest and the amendment diffs; replay all s <= 2 cells (C6, C7).
5. Record the failing regime eps <= 2^-11 as a limitation and open a `problems/` record for the ladder and the failure
   (C5, C8).
6. Retitle the Layer B sentence and fix the "precision only through J" sentence (C9, C10).
