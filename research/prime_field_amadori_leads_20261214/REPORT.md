# New prime-field ECDLP leads: Amadori-esque and adjacent mechanisms

**Date:** 2026-12-14
**Base:** cryptanalysis `41fbaa0a3` (upstream `main`, 2026-12-14)
**Kind:** source-linked desk assessment. No new experiment, Rust implementation, measurement, theorem, benchmark record, or PCC claim is made here. Every locally added statement is an unverified assertion tagged `[pcc:unverified]`; external literature statements are attributed to their sources.

## 1. Executive assessment

The request is to identify **new leads for prime-field ECDLP**, including
**Amadori-esque** techniques: the Amadori–Pintore–Sala (APS) random labeled
factor base with known `(u_i, v_i)` labels `R_i = [u_i]P + [v_i]Q` and a single
signed zero-sum relation (`A P + B Q = O`, then `d = -A/B mod r`). The sibling
`crypto` repository already carries bounded native APS correctness studies,
several label/encoding extensions, a replay verifier, a measurement
instrument, and an open complete-cost protocol. The point of this note is not
to re-propose APS itself or repeat its already-measured extensions; it is to
name six delta mechanisms that are absent from the current ECDLP lead atlas
snapshot and have a cheap falsifier.

The common discipline from the December 10 lead review stands
(`research/prime_field_pdp_relations_20261210/REPORT.md`): changing a
presentation does not by itself change mean decomposition supply or lower the cost below rho [pcc:unverified].
A useful lead must reduce search, witness extraction, independent-rank yield,
or complete cold pipeline cost, with all construction/retry work charged.
All six leads below are therefore written with a mechanism, a delta from
prior art, a prediction frozen before a test, a kill condition, and a cheapest
discriminating Rust-first test. None authorizes an exponent, sub-rho, or
security claim.

### Ranked lead table

| ID | Lead | Family | Primary new delta | Expected value / decision |
|---|---|---|---|---|
| **L2** | Riemann–Roch divisor APS (`L(mO)` norm polynomial divides `F_V`) | Amadori-esque algebraic | Generalises the implemented cubic/line divisor to a degree-`m` norm-divisor membership system with `m-1` parameters, recovering APS's `m^m/m!` partition loss | **Highest algebraic upside.** First test exact m=4 quartic/parabola root-set parity and charged cost against Split4/Expanded4 on three toy cells |
| **L4** | APS m=4 split-`S_3` pair-root hash join | Amadori-esque solver/baseline | Exact `S_4 = Res_Y(S_3(x1,x2,Y), S_3(x3,x4,Y))` relation finder via quadratic roots and Y-collisions; no F4 | **Best executable baseline.** Expected `Θ(p^{1/2})` (rho exponent) but can reach 24–32-bit fixtures where APS F4 stops near 22 bits; settles APS m=4 solver cost |
| **L3** | Additive-closure labeled factor base | Amadori-esque relation source | Close known-labeled APS points under addition/sumsets, then quotient trivial construction identities and test non-alias informative yield | **Crisp negative-or-new-source test.** Expect all excess to be identity/alias span; any surviving excess is a new relation-supply mechanism |
| **L1** | Anchored-target APS (one fixed target/anchor summand) | Amadori-esque algebraic | Fix one summand to `Q` (or `[k]P`) and solve in `m-1` coordinates; target coefficient `(B+1)` directly controls recovery | **Cheapest Amadori falsifier.** Expected dominated by m=3 Semaev/rho; quantifies the variable/factor-base size trade cleanly |
| **L5** | Deterministic affine-interval factor-base sumset coverage audit | Adjacent, 2026 ePrint | Isolate and test the coverage ingredient of Liu–Zhang–Ren ePrint 2026/3020 and Saroha's 2026/3145 parameter fix independent of OpenAI contraction | **Topical audit.** Likely confirms the parameter defect; no BTN dependency needed for the coverage test |
| **L6** | Explicit-index Boolean tensor network for APS | Adjacent, BTN representation | Replace hashed-base membership with explicit known-labeled factor-base index selection/membership in a BTN; new representation regime for the exhausted hashed-BTN lead | **Low-probability reopen candidate.** Predict graph size/admission fails below astronomical b; a compact selection circuit would be the only positive |

## 2. Prior-art boundary: what this note does not reopen

**Existing APS work in the sibling repository** (all `[pcc:unverified]` lab
records unless externally established):

- `crypto:research/aps_extensions_20261026/README.md` — native random-labeled
  single-relation baseline, fixed informative labels (APS-E1), unordered cubic
  divisor and two-pair block selections (APS-E2), j=0 automorphism/orbit bases
  (APS-E3), triple cover (APS-E4), expanded/joined/hybrid solver presentations
  (APS-E5), and exact point/oracle correctness fixtures.
- `crypto:research/aps_followup_20261028/README.md` — early-informative stop,
  membership-aware roots, two-parameter line divisor for m=3, certified
  orbit-pruned line presentation.
- `crypto:research/aps_partition_structural_20261115/README.md`,
  `crypto:research/aps_production_bridge_20261116/README.md`,
  `crypto:research/aps_quartic_cells_20261116/README.md`,
  `crypto:research/aps_quartic_encodings_20261117/README.md`,
  `crypto:research/aps_four_leads_20261117/README.md` — explicit partition
  cells, quartic Expanded4 versus Split4 correctness, label law comparisons,
  quotient reduction, pairing selection, constrained auxiliary supports.
- `crypto:research/aps_replay_20261029/README.md`,
  `crypto:research/aps_independent_replay_20261029/README.md`,
  `crypto:research/aps_measurement_20261029/README.md`,
  `crypto:research/aps_export_20261104/README.md` — bounded independent
  arithmetic replay, timing instrument, export/audit boundary.
- `crypto:research/aps_leads_20261105/README.md`,
  `crypto:research/aps_cost_leads_20261106/README.md` — nonhorizontal line
  chart, F4 trace reuse, incremental factor-base frontiers, unequal partition
  profiles; implemented as bounded components, performance admission open.
- `crypto:research/aps_prime_field_exponent_20261117/GOAL.md`,
  `crypto:research/aps_parallel_equal_core_20261124/PROTOCOL.md`,
  `crypto:problems/aps-single-relation-complete-cost.md` — open goal,
  complete-cost panel, and equal-core APS-versus-rho comparison. These are
  existing obligations, not new leads; this note does not duplicate them.

**Atlas snapshot checked:** `/Volumes/SSD990-2/crypto-autoresearcher-gluing-leads-20261213`
at commit `7c4f0fd480` (knowledge/leads/ecdlp plus `tools/lead_atlas.py`).
Matched queries and top hits are recorded in `PRIOR_ART.md`; relevant nearest
rows include:

- `LEAD-ICP-pkm-tower-algebraic-oracle` (PKM/APS partitioned factor bases
  in algebraic solving; open_blocked, PKM m=10 closeout [pcc:unverified].
- `LEAD-ICP-algebraic-membership-factor-base` (low-degree algebraic factor
  bases; exhausted_at_scale).
- `LEAD-ICP-shared-coefficient-membership` (shared divisor-coefficient
  circuits for high-degree implicit membership; open_unexamined, different
  five-point norm/shared-tower question).
- `LEAD-ICP-coppersmith-smallroot-semaev`, `LEAD-ICP-digit-presentation-solving-degree`,
  `LEAD-ICP-xline-symmetry-special-j` (closed/exhausted solver or base
  analogues).
- `LEAD-EXO-hashed-factor-base-tensor-ecdl` (Bochum/Akshima hashed-BTN;
  exhausted_at_scale with a named reopen condition for a compact charged
  constructor or a new representation regime).
- `LEAD-ICP-split-graph-secant-presentation` (a different graph presentation,
  open_next_step), `LEAD-ICP-algebraic-membership-factor-base`,
  `LEAD-EXO-ksum-conjecture-s5-oracle`, and
  `LEAD-ICP-representation-subset-sum` (generic subset-sum/representation
  obstruction).

**Screened out, not re-proposed:** generic pair-table/large-prime graph
walks; low-degree membership/subgroup/Dickson/rational-map factor bases;
Xedni global lifts and surface sections; isogeny-transport yield gains;
selected generalized-Jacobian sections; residual partial relations;
ePrint 2026/3187 hashed-base BTN itself; and McGuire–Mueller's published
Gröbner-free evaluation algorithm (known result, reported slower than rho in
`KR-IC-401ebf`). The six leads below name a different delta in each case.

## 3. Lead cards

### L2 — Riemann–Roch divisor APS (`L(mO)` norm polynomial divides `F_V`)

**Objective.** Replace the `m`-coordinate partitioned summation system
`S_m(X_1,…,X_m)=0`, `f_i(X_i)=0` with a degree-`m`, `m-1`-parameter divisor
membership system for the same random labeled factor base.

**Mechanism.** A signed zero-sum of `m` distinct points is the zero divisor of
a function `f = A(x) + B(x) y` in the Riemann–Roch space `L(mO)`, modulo
scaling, where `x,y` are Weierstrass coordinates on `y²=x³+ax+b`. Its norm

```
N_f(X) = A(X)^2 - B(X)^2 (X^3 + aX + b)
```

has degree `m` (in the chart `B≠0`; vertical `B=0` cases are separate) and its
roots are the abscissae of those `m` points. Parameterise `f` up to scaling by
`m-1` parameters and require the divisor polynomial

```
N_f(X) | F_V(X) = ∏_{v∈V} (X - v)
```

in `F_p[X]`. The remainder of `F_V` modulo `N_f` is a polynomial of degree
`< m`; its `m` coefficient equations are the relation system. Checked
specialisations:

- `m=3`: `f = y - (tX + c)` (or sign), giving
  `H_{t,c}(X) = X^3 - t^2 X^2 + (a - 2tc)X + b - c^2`, exactly the two-
  parameter line divisor already present in `crypto:research/aps_followup_20261028`.
- `m=4`: the new affine chart `f = y - (αX² + sX + t)` gives the quartic
  parabola divisor
  `H_{α,s,t}(X) = (αX² + sX + t)^2 - (X^3 + aX + b)` with three parameters
  `(α,s,t)` (plus the `B=0` vertical chart `α?`/two-pair case).
- `m=5`: `f = A(X) + (uX+v) y` with `deg A ≤ 2`, four parameters, degree-5
  norm polynomial.

**Delta.** Existing native APS work has the `m=3` line/cubic divisor
(APS-E2 and follow-up), two-pair `Split4`, partitioned `Expanded4`, and
four-coordinate cells; it does not implement general `L(mO)` norm-divisor
membership for `m ≥ 4`. `LEAD-ICP-shared-coefficient-membership` is a
different object (a five-point relation via `L(6O)` and a shared quotient/
Graeffe coefficient tower for implicit high-degree membership), not the APS
random-labeled base single-relation decoder. This lead recovers a divisor
representation of the unordered `m`-subset, which is the prize of removing
the APS partition loss `m^m/m!` while lowering the solver variable count
from `m` to `m-1` (at the cost of the divisibility/remainder equations and
higher polynomial degree).

**Frozen prediction.** On three fixed public toy cells (`p` around 101, 211,
1009; prime-order cofactor-one curves; one known-answer target each) and
three seeds, the `m=4` parabola-divisor system produces exactly the same
complete coordinate and informative-recovery set as the affine oracle and
the Split4/Expanded4 arms (zero omitted/extra roots). Its complete charged
field-operation cost (constructing `N_f`/`F_V`, remainder, solve, root
extraction, sign/B check, recovery, retries) is at most `1.05×` the best
existing APS quartic arm on every cell, and strictly below `0.90×` on at
least one cell. If instead the remainder equations raise solving degree/width
enough that cost exceeds the partitioned arms, the lead is a clean negative.

**Kill condition.** Any complete-root mismatch or omitted root on a control
cell; or complete charged cost `≥ 1.10×` the best existing APS quartic arm on
three consecutive sizes; or cost above matched rho on all cells; or omitting
the `B=0`/vertical/singular/ordinate-zero charts or charging setup/shears
unevenly. A positive gate requires a fresh held-out fourth size and exact
scalar replay; no exponent claim follows from toy cells.

**Cheapest discriminating test.** Rust-first under
`suite/src/cryptanalysis/` (or the existing sibling APS module if the lead
is kept in `crypto`): implement the `m=4` parabola-divisor builder and
remainder equations; freeze the three public fixtures and seeds; compare
complete root sets to the affine oracle and Split4/Expanded4; count field
additions/multiplications/inversions and group verification operations; run
the frozen `aps_replay_20261029` style independent replayer. Desk derivation
of the `m=4` formula and exceptional-chart list is <1 CPU-hour; the first
toy measurement is minutes locally.

**Claim limits.** No asymptotic or exponent claim; yield conservation
(`EV-FBG-001`, `KN-FIND-007`) still applies. Only the membership/solver
presentation changes.

### L4 — APS `m=4` split-`S_3` pair-root hash join

**Objective.** Provide an exact non-F4 relation finder for the APS `m=4`
partitioned system and measure its complete cold cost and exponent against
matched rho up to sizes where F4 currently censors.

**Mechanism.** Use the APS §3.4 identity
`S_4(x_1,x_2,x_3,x_4) = Res_Y(S_3(x_1,x_2,Y), S_3(x_3,x_4,Y))`.
On a four-part random labeled base `V_1,…,V_4`, for every pair
`(x_1,x_2) ∈ V_1×V_2` compute the quadratic `S_3(x_1,x_2,Y)=a_2Y²+a_1Y+a_0`,
solve it for its roots `Y` in `F_p`/`F_{p²}`, and hash `(Y, x_1, x_2)`.
Do the same for `V_3×V_4`, intersect the root keys, and verify the signed
four-point zero sum and recovery `d=-A/B`. This avoids building `S_4` or
calling F4. For balanced partitions of total base size `s ≈ p^{1/4}` each
pair list has `Θ((s/4)²) = Θ(p^{1/2}/16)` entries, so the expected cost and
memory are `Θ(p^{1/2})` before constants, matching the generic rho exponent.

**Delta.** APS §3.4 already introduces the split-`S_3` system and the
repository tests Expanded4/Split4 correctness, and McGuire–Mueller
(`ePrint 2017/1262`, Algorithm/§5) evaluate `S_m` directly without Gröbner
bases; the explicit pair-root Y-collision join using quadratic root tables
and complete charged comparison at 24–32-bit prime fields is not in the
existing repo records. This is an executable solver/baseline lead, not a
new relation source: its value is to settle what APS m=4 actually costs
once the 22-bit F4 wall is removed, and to test whether any partition-size
profile lowers the cost below the `p^{1/2}` term.

**Frozen prediction.** Complete root/informative sets equal Split4 and the
affine oracle on all controls; complete cold cost slope in `p` has exponent
at least `0.50` within uncertainty and does not fall below matched rho on any
of three sizes (16, 20, 24 bits; pair tables are ≤2^12 entries each).
At least one of the two quadratic-root/join arms (balanced versus unequal
profile) should not have cold cost ratio below `1.0×` against matched rho. Any slope `<0.5` on
fresh sizes would be a surprising structural gain and must be independently
replayed before belief.

**Kill condition.** Any root mismatch; a charged cold cost ratio `<1.0` to
the strongest matched negation-folded rho on three consecutive sizes without
an independent replay; hidden F_{p²} root handling (when discriminants are
non-residues) or missing signs; or memory beyond the declared cap. A failure
to complete the three tiny sizes is an implementation defect, not a
mathematical obstruction.

**Cheapest discriminating test.** Implement the pair-root join in Rust with
an exact memory/time ledger; fixtures at `p ≈ 2^16, 2^20, 2^24` on
ordinary `j ≠ 0,1728` prime-order curves; compare Split4 path, direct enum
controls, and matched negation rho on identical public targets; include
`S_3` quadratic formula over F_{p²}, conjugate-root dedup, distinct-x,
`B≠0` and scalar replay. Freeze before measurement; no timing claim until
the full ledger is attested.

**Claim limits.** No sub-rho/exponent claim predicted; only a baseline and
a possible constant factor. Generic pair-table lower-bound context remains
(`LEAD-EXO-ksum`, `KR-RHO`).

### L3 — Additive-closure labeled factor base

**Objective.** Test whether Amadori's known labels plus cheap additive
closure can create non-trivial useful relations beyond a size-matched random
labeled base.

**Mechanism.** Let `A={A_j}` be `a` random labeled points
`A_j=[a_j]P+[b_j]Q`. Build a factor base `F` closed under a few group sums,
e.g. `F = A ∪ (A+A) ∪ (A+A+A)` (each new point's label `(u,v)` is the
corresponding sum of seed labels, known for free). Additive structure creates
many high-multiplicity signed `m`-sums and trivial aliases (e.g.
`A_i + A_j - (A_i+A_j)=0`). Define the **alias row space** as the span of all
relations generated by formal cancellation/addition identities among the
construction tree; quotient raw relation rows by it and count only
independent **informative** signed relations (`B ≠ 0 mod r`, nonzero row
outside the alias span). Compare to a size-matched random labeled APS base
with the same `F` size, arity `m`, number of targets/seeds, and complete
construction/solver cost.

**Delta.** Lead atlas has `LEAD-ICP-coincidence-harvest-structured-base`
(exhausted for geometric window/log-GAP bases and mean-yield conservation),
`LEAD-EXO-dl-character-sum-pseudorandom` (character biases),
`LEAD-ICP-representation-subset-sum` (closed generic subset-sum), and
`LEAD-EXO-ksum-conjecture-s5-oracle`; none tests an **additively closed
known-labeled factor base with an alias-span quotient**. Existing
`crypto:research/aps-coefficient-generation-20261123/README.md` reports a
shared walk producing only trivial relations and recommends independent
block-local walks; it does not perform closure-under-addition or an exact
alias-rank quotient. This is a genuinely different Amadori-style question:
use the labels to *manufacture* relation-rich factor bases, then ask whether
any informative relation survives the known identity span.

**Frozen prediction.** Raw unsigned/signed zero-sum counts increase markedly
with closure depth (positive control), but after quotienting by the exact
alias row space and requiring `B≠0`, the informative relation yield per
charged work is within `[0.95,1.05]` of a size-matched random labeled base at
all three sizes, with slope in `N` no larger than the random base's. In
other words, the expected outcome is that additive closure is alias-only and
does not change the relation source; a measured non-alias excess above the
null CI that grows across sizes is the only positive.

**Kill condition.** Non-alias informative yield excess `≤1.05×` over the
random labeled control on three consecutive sizes (with planted alias and
planted non-alias positive controls passing), or construction cost/rejection
overhead consumes any excess. A too-small toy experiment where alias rank
cannot be computed exactly is a budget failure, not a result. Also kill if
the closure uses relations from a fixed shared walk without independent
block seeds (the existing trivial cross-block construction).

**Cheapest discriminating test.** On `p=101,211,1009` (orders 107/227/1009
if available, or the existing APS fixtures) build closure sizes up to
`s≈p^{1/3}` and `m=3`; enumerate all signed triples via a pair table or
exact enumeration, construct the alias relation matrix over `Z_r` from the
seed-addition expression tree, compute its rank and quotient the informative
rows, compare with 30 random labeled bases per size and seeds. Exact affine
replay for every accepted relation; charge seed additions, hash/table work,
rank, and target verification. Minutes to hours locally; no S3/cloud.

**Claim limits.** Does not assert additive combinatorics gives no value in
general; only tests the exact alias-quotient mechanism and this closure
family. Any positive needs a new held-out size and growth law before
exponent language.

### L1 — Anchored-target APS (fixed target/anchor summand)

**Objective.** Remove one variable from the APS one-relation system by making
the public target `Q` (or a known-log anchor `[k]P`) one fixed summand, and
measure the resulting variable-count versus factor-base-size trade.

**Mechanism.** Take `m-1` random labeled factor base points
`R_i=[u_i]P+[v_i]Q` (partitioned into `m-1` sets `V_i` of sizes about
`s/(m-1)`) and set the final summand to `Q` itself. Solve

```
S_m(X_1,…,X_{m-1}, x(Q)) = 0,    X_i ∈ V_i.
```

A signed solution with `ε_i=±1`, `ε_m=±1` (fix global `ε_m=1` using
negation symmetry) gives `A P + (B+1)Q = O`; if `B+1 ≠ 0 mod r`, then
`d = -A/(B+1)`. A chosen anchor `[k]P` similarly replaces `B+1` by `B+k`
and shifts the additive constant in `A`. The factor-base size needed for
constant relation probability scales as `s^{m-1}≈p`, not `s^m≈p`, so
`m=3` anchored has two variables with partition degrees about `p^{1/2}/2`
and `m=4` has three variables with degrees about `p^{1/3}/3`.

**Delta.** APS §3.2 samples all `m` factor-base points randomly (`u_i,v_i`
both random); none of the APS repo extensions fix a target or anchor summand
and reduce the variable count. The nearest atlas rows are the APS/PKM
algebraic-oracle row and algebraic-membership/base rows; standard homogeneous
`m=2` Semaev index calculus is closed negative (`KR-IC-401ebf`). This is a
new target-anchored variant with a direct tradeoff that can be falsified
cheaply, even though the `m=3` case is expected to reduce to a two-summand
quadratic/Semaev-like `p^{1/2}` cost.

**Frozen prediction.** For `m=3`, any exact solver or pair-root join of the
anchored system has expected charged cost `Ω(p^{1/2})` and complete cold cost
`≥1.0×` matched negation rho at `p≈2^16,2^20,2^24`; it loses on charged
complete cost to standard APS `m=3` at the same `p` despite using one fewer
variable. For `m=4`, the anchored `3`-variable system either stays dominated
by standard APS `m=4` / rho, or at most gives a constant-factor component
result not an exponent reduction. A measured sub-`p^{1/2}` complete-cost
slope on three fresh sizes is the only promotion signal.

**Kill condition.** Anchored `m=3` complete cost `<1.0×` matched rho on
three sizes (unexpected, requires independent affine replay and fresh size),
or no charged comparison after requiring all construction/labels/retries/
root recovery/informative `B` checks; or any omission of the degenerate
`B+1=0` branch. A loss to APS m=3/rho kills the lead as an optimization.

**Cheapest discriminating test.** Extend the existing native APS builder
with an anchored mode (`m=3` first): fixed `x(Q)`, two partition polynomials
`f_i`, exact-domain roots; compare complete roots and informative recovery
against affine oracle and standard APS m=3 on F101/F211/F1009; count total
field ops and group checks from supplied public `(E,P,Q)` only. For `m=4`,
only run after `m=3` is instrumented; reuse the same ledger and matched rho.
No extra setup if the APS replay/measurement code can host the mode.

**Claim limits.** No assertion that anchoring is worthless for all `m`; the
`m=4+` and multi-anchor variants remain open until measured. Standard m=2
Semaev closure limits apply to the two-variable case.

### L5 — Deterministic affine-interval factor-base sumset coverage audit

**Objective.** Isolate and test the combinatorial coverage ingredient of the
December 2026 deterministic subexponential ECDLP claims without relying on
the OpenAI Boolean tensor contraction theorem.

**Mechanism.** Liu–Zhang–Ren (`ePrint 2026/3020`, received 2026-11-24,
revised 2026-12-03) claim a deterministic conditional-expectation
construction of small affine-interval factor bases whose `2m`-fold sumsets
cover the whole prime-order elliptic curve group, used with a
terminal-preserving partial contraction under an assumed Cauchy–Hermite
Boolean tensor contraction construction. Saroha (`ePrint 2026/3145`,
approved 2026-12-04) identifies a parameter defect (`ε=2^{-17}`, `ρ` growth)
making the specified algorithm slower than exhaustive search below an
astronomical prime size, and gives corrected ranges/extension to every
elliptic curve. The coverage construction itself is a finite group/field
combinatorial statement: for a prime `p`, subgroup order `r`, and interval
bound `L`, build the specified factor base `F` of size `O(b)` and measure
exact `2m`-fold sumset coverage, representation counts, and the cost of
constructing/certifying it. This does not require the contraction backend or
any quantum assumption.

**Delta.** No atlas lead row names this mechanism or paper; lane reports
`research/prime_field_relation_execution_20261210/lanes/lane8/REPORT.md` and
`lanes/lane9b/REPORT.md` cite the papers only as adjacent BTN/interval-base
literature, and `research/prime_field_relation_next_20261211/cheon_lifting/REPORT.md`
cites them for no-lift scope. `LEAD-ICP-algebraic-membership-factor-base`
(exhausted) concerns low-degree algebraic loci/subgroups/Dickson/rational
maps and exclusions, not this deterministic affine-interval sumset coverage
construction; `LEAD-ICP-coppersmith-smallroot-semaev` concerns lattice
window/AP factor bases for Semaev decomposition and is closed for that
different mechanism. `LEAD-EXO-hashed-factor-base-tensor-ecdl` covers the
hashed/BTN route, not this deterministic coverage lemma.

**Frozen prediction.** Exact toy verification of the interval construction
finds the claimed coverage relation holds in its stated finite regime, but
at practical 8–24-bit subgroup sizes the interval/base size required for
full `2m`-fold coverage exceeds the bound compatible with the paper's
admitted contraction parameter; the corrected parameter from Saroha keeps
the first admissible size far beyond deployed curves. In particular, no
tested size below 32 bits shows a charged coverage/construction cost below
matched rho, and representation counts do not give an exploitable excess
over random interval supports. Any correction to the claimed interval size
law or a smaller exact covering base would reopen the lead.

**Kill condition.** The exact construction cannot be reproduced from the
published description (source-read gap, not negative); or at all three toy
sizes the required interval size/coverage certificate exceeds the declared
`O(b)` bound / rho budget; or a constant-size interval base fails to cover
the group for `m` in the tested regime. A positive result requires a
non-galactic size with independently repeated exact coverage and full
charged construction.

**Cheapest discriminating test.** First read §§3–4 of ePrint 2026/3020 and
2026/3145 (desk, under an hour; full PDFs were not yet read here) and extract
the exact interval-base definition, parameter conditions, and coverage
statement. Then implement a small exact bit/group-sumset coverage checker in
Rust (`suite/src/cryptanalysis/`) for cyclic groups/prime-field curves
`r≈2^{12},2^{16},2^{20}`: construct the deterministic intervals, enumerate
`2m`-fold sumsets with bitset convolution where valid and exact group
operations to verify boundary, count representation multiplicity and
construction work; compare with random sets of equal size as null. No BTN
run, no OpenAI dependency, no benchmark claim.

**Claim limits.** This is primarily a source audit/falsifier; it does not
audit the external contraction theorem or assert the paper's conditional
theorem false outside the parameter analysis already in 2026/3145. Full
paper reading is prerequisite; abstract-only facts are labelled as such.

### L6 — Explicit-index Boolean tensor network for APS

**Objective.** Test whether replacing the hashed factor base in the Bochum
BTN encoding with an explicit known-labeled APS factor base gives a smaller
admissible Boolean tensor network.

**Mechanism.** In the hashed-base BTN (`ePrint 2026/3187`; `crypto:research`
`LEAD-EXO-hashed-factor-base-tensor-ecdl`), membership in a random factor
base is encoded by a low-degree hash predicate on point coordinates. For an
explicit APS factor base `V_i = {v_{i,1},…,v_{i,d}}` with known labels, a
relation-tuple search can instead use `m` binary index variables selecting
one value from each `V_i` via binary multiplexer/table lookup, then a
constant-degree Boolean arithmetic circuit checks the group-sum identity
(with the known labels giving `A,B`). The resulting graph is a Boolean tensor
network whose edges/degrees are counted exactly; the D.1 contraction time
requires the graph admitted by the external theorem. Compare edge count,
max degree, treewidth proxies and toy forced contraction size against the
hashed-base encoding and the direct APS join/F4 baselines.

**Delta.** This is a new representation regime under the explicit reopen
condition of `LEAD-EXO-hashed-factor-base-tensor-ecdl` ("compact charged
constructor or a new parameter/representation regime"): explicit
labeled base plus index selection/membership instead of random hashed
membership. It does not re-run the exhausted hashed-base panel and makes no
assumption that D.1 gives discounts for lookup/multiplexer vertices
(`KR-IC-9278b9` notes no linear/low-rank discount and no q-ary form).
`LEAD-EXO-holant-decomposition-count-network` is closed dominated for a
different digit tensor-train factorization; this graph is a Boolean
multiplexer/arithmetic circuit and is compared to Bochum's encoding only.

**Frozen prediction.** For fixed arity `m` and explicit base size
`s≈p^{1/m}`, the binary index/mux network has `Ω(m s log s)` vertices/edges
before the arithmetic circuit; even at small `b`, its edge count is larger
than the hashed-base encoding at matched relation length, and no graph is
D.1-admitted below astronomical `b` for any `m≥3`. Therefore the explicit
index version is not competitive; a compact selection circuit or a
structured base whose membership relation has sublinear Boolean circuit
size would be required to change the verdict. It fails the toy forced
contraction budget or yields charged cost above direct join/rho on all
three sizes.

**Kill condition.** No D.1 admission on the tested sizes (expected); edge
count larger than hashed encoding at matched `m,b`; forced small contraction
cost above direct join/rho or above enumeration; or any hidden table
lookup treated as free. A positive gate requires a compact charged
constructor reducing the graph edge count below the hashed encoding with
independent audit—not merely a smaller constant.

**Cheapest discriminating test.** Desk derivation of the exact Boolean
selection/membership circuit sizes for `m=3,4` at `b=16,24,32`; generate the
graph incidence lists in Rust/Python (no contraction run) and compare edge
counts/max degree/treewidth proxy to the hashed-base encoding pins in
`research/prime_field_relation_execution_20261210/lanes/lane8/REPORT.md`.
If desk shows edge count exceeds rho-cost by a large factor, stop without
native execution and record the negative; only if the mux graph is
surprisingly compact run a small forced contraction parity control.

**Claim limits.** Does not reopen the external D.1 theorem or claim
subexponential ECDLP; no prime-field break, no coefficient class claim. The
graph-size comparison is a cost-model observation only.

## 4. Recommended execution order

1. **L2 RR-divisor APS:** desk formulas for m=4 (parabola) and vertical
   charts, then exact toy root-set/charged comparison against Split4/Expanded4;
   highest algebraic upside and directly extends the worked APS line-divisor
   example.
2. **L4 APS m=4 pair-root join:** implement and measure complete cold cost at
   16–24 bits; cheap, gives an executable baseline and removes the F4 22-bit
   wall for future APS tests.
3. **L3 additive-closure labeled base:** exact alias-quotient relation test
   on toy APS fixtures; likely negative but could reveal a new relation
   source; needs careful alias-rank construction.
4. **L1 anchored-target APS:** quick falsifier of the variable-count trade;
   use the same APS instrument/replay.
5. **L5 deterministic interval coverage audit:** source-read first, then
   bitset/exact coverage checker on toy groups; no contraction dependency.
6. **L6 explicit-index BTN:** desk edge-count comparison first; stop early if
   graph is not compact; only then a bounded forced parity control.

All experiments should follow the repository's Rust-first rule, frozen seed
manifest, paired controls, exact affine replay, complete charged ledger and
no speed/security claim without the required protocol.

## 5. Sources and prior-art check

**Knowledge base / atlas.** `scripts/research-kb` had no executable or
catalog in this session (KB unavailable; blocker recorded, as in prior lead
notes). Prior-art matching was done against the local ECDLP lead atlas
snapshot `/Volumes/SSD990-2/crypto-autoresearcher-gluing-leads-20261213`
(commit `7c4f0fd480`) using `python3 tools/lead_atlas.py --match`; top hits
and queries are preserved in [PRIOR_ART.md](PRIOR_ART.md). Atlas disposition
was used to reject already-closed or heavily measured mechanisms; matching
scores are advisory, not proof of absence.

**Primary literature read this session.**

- **Amadori, Pintore, Sala**, *On the discrete logarithm problem for
  prime-field elliptic curves*, Finite Fields Appl. 51 (2018) 168–182,
  DOI [10.1016/j.ffa.2018.01.009](https://doi.org/10.1016/j.ffa.2018.01.009),
  ePrint [2017/609](https://eprint.iacr.org/2017/609). Full accepted
  manuscript retrieved from TU/e (`pure.tue.nl/ws/files/91158650/609.pdf`,
  SHA-256 `65c07751ecd15d64255f928c3a60f905d1ee0c7918765a952e23c337fdfcf9a8`)
  and read §§3–4; §3.2 leaves solver cost unresolved and does not claim
  advantage over rho.
- **McGuire, Mueller**, *A new index calculus algorithm for the ECDLP and
  summation polynomial evaluation*, ePrint
  [2017/1262](https://eprint.iacr.org/2017/1262) (2018-08). Abstract/ePrint
  record and Caen 2018 author slides read; full PDF retrieval returned 403
  in this session, so detailed algorithm claims are marked partial. Known
  negative context: `KR-IC-401ebf` reports the Gröbner-free variant slower
  than rho.
- **Petit, Kosters, Messeng**, *Algebraic approaches for the ECDLP over
  prime fields*, PKC 2016, DOI
  [10.1007/978-3-662-49387-8_1](https://doi.org/10.1007/978-3-662-49387-8_1);
  abstract and prior repo summaries read.
- **Kudo, Yokota, Takahashi, Yasuda**, *Acceleration of Index Calculus for
  Solving ECDLP over Prime Fields and Its Limitation*, CANS 2018, DOI
  [10.1007/978-3-030-00434-7_19](https://doi.org/10.1007/978-3-030-00434-7_19);
  abstract only (full text gap, as recorded in sibling APS sources).
- **Liu, Zhang, Ren**, *A Deterministic Subexponential-time Algorithm for
  the Discrete Logarithm Problem*, ePrint
  [2026/3020](https://eprint.iacr.org/2026/3020) (received 2026-11-24,
  revised 2026-12-03); abstract page read, full paper/Lean proof not yet
  read.
- **Saroha**, *The Deterministic Discrete-Logarithm Algorithm of Liu, Zhang
  and Ren Is Slower than Exhaustive Search below ...*, ePrint
  [2026/3145](https://eprint.iacr.org/2026/3145) (approved 2026-12-04);
  abstract page read.
- **Akshima, Bacho, Huang, Kiltz, Nishaburi, Nooripoor, Tittelbach,
  Wiedijk**, *A Subexponential Time Algorithm for Elliptic Curve Discrete
  Logarithm*, ePrint [2026/3187](https://eprint.iacr.org/2026/3187)
  (approved 2026-12-09); abstract page read; adjacent lane8/lane9b records
  cite it.

**Repository records checked.**

- `research/prime_field_pdp_relations_20261210/REPORT.md` — cost/yield
  diagnostic and ranked missing primitives; all six leads obey its common
  charging boundary.
- `research/prime_field_relation_execution_20261210/INTEGRATED_REPORT.md`,
  `lanes/lane8/REPORT.md`, `lanes/lane9b/REPORT.md` — BTN/fixed-m audit and
  hashed-base external-theorem boundary.
- `research/prime_field_relation_next_20261211/cheon_lifting/REPORT.md`
  — literature map mentioning 3020/3145/3187 in the lifting context.
- Sibling `crypto` APS records: `aps_extensions_20261026`,
  `aps_followup_20261028`, `aps_replay_20261029`,
  `aps_independent_replay_20261029`, `aps_measurement_20261029`,
  `aps_export_20261104`, `aps_leads_20261105`, `aps_cost_leads_20261106`,
  `aps_partition_structural_20261115`, `aps_production_bridge_20261116`,
  `aps_quartic_cells_20261116`, `aps_quartic_encodings_20261117`,
  `aps_four_leads_20261117`, `aps_prime_field_exponent_20261117/GOAL.md`,
  `aps_parallel_equal_core_20261124/PROTOCOL.md`,
  `aps-coefficient-generation-20261123/README.md`,
  `problems/aps-single-relation-complete-cost.md`.
- Atlas rows listed in §2 and `PRIOR_ART.md`.

**Canonical graphs.** No new measurement or measured finding is produced, so
no canonical ECDLP graph, leaderboard, `VALIDATION.json`, or curve catalog is
updated. Checked sources that remain current: `docs/ACTIVE.md`,
`research/prime_field_pdp_relations_20261210/REPORT.md`, and the sibling APS
study indexes; this note is a lead-assessment proposal only.
