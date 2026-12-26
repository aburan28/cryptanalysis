# Curated experiment protocols for the local mythos lead corpus.
# Content is transcribed/adapted from:
#   mythos-run-rho/LEADS.md, GOALS.md, goals.json, CLOSURE.md, LEDGER.md,
#   TRANCHE-A.md, LEAD-A2-COST.md, LEAD-B5-RESULT.md, LEAD-S4-RESULT.md,
#   g3/PLAN.md, rho_gate.py, wall_report.py, aa_repl.py, aa_null.py.
# Each experiment must carry the corpus's four fields: claim / test / falsifier / status.

CURATED = {}

CURATED["A1-radix3-scaleup-2p18"] = """\
# A1 — radix-vs-levels discriminator at |V| = 2^18 (reopen cell)

**Lead**: A1 / G3.3 (barrier map §6.1; `LEADS.md` §Tier A; `goals.json` G3.3 `blocked`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `blocked` (hardware scale) — reopen path kept live by `CLOSURE.md` reopen item 4

## Claim (pre-registered upstream)

D is governed by bits (k-SUM), not tower levels: `D_radix3 >= D_radix2 + 1` at equal `|V|`.
The first matched cell held at |V| = 64/81 (D 6 vs 5, muladds 63.8M vs 65.1M, p = 1,073,089,
m = 2), so the prediction was confirmed, not falsified.

## Cheapest discriminating test

A radix-3 cell at **|V| = 2^18** with a memory-lean reducer: the point where the prediction
could actually falsify the k-SUM model. Falsifier: `D_radix3 = D_radix2` with multiply-adds
>= 2x lower at |V| = 2^18.

## Pre-registered falsifier

`D_radix3 = D_radix2` with muladds >= 2x lower at |V| = 2^18.

## Cost and hardware

The |V| = 2^6 cell cost 6.5e7 muladds; 2^18 is ~2^12x more work and the |V| = 256 cell was
already censored on the radix-2 arm. Not runnable on this box (91 GB RAM, 44 GB compute cap);
needs isolab/EKS or a memory-lean reducer first.

## Launch

1. Build the round-2 systems per `g3/PLAN.md` (this directory copies that plan):
   `exp build -- cargo build --release --lib` in the crypto crate.
2. Run the three-arm cell (radix 2 / radix 3 / mixed) at m = 2, |V| in {2^6, 2^12, 2^18}
   via `f4_radix` (`src/cryptanalysis/f4_fp_tower_radix.rs`) and report
   `solving_degree_max` and `muladds` per arm.
3. Apply the pre-registered decision.

## Artifacts and evidence

- `g3/PLAN.md` (copied into this directory) — API facts, arm definitions, task card.
- `mythos-run-rho/g3/` — first cell RESULT (out.json, raw.out).
- Evidence: `mythos-run-rho/CLOSURE.md` rows G3.1–G3.4; commit `crypto 89c7bb7c59`.
"""

CURATED["A2-cm-small-d-131bit"] = """\
# A2 — CM small-D search for the mu_B splitter at 131 bits (the one opening)

**Lead**: A2 / G2 / `IDEA-20261109-61a2cf` (`LEADS.md` §A2; `LEAD-A2-COST.md`; `goals.json` G2)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` (conditionally) — closed negative at 256 bits as a cost lead; the 131-bit
CM route was left "about a coin flip" (expected successes ~0.535, `LEAD-A2-COST.md`)

## Claim

A cyclic B-isogeny splitter (B | #E'(F_p), B = p^{1/3}) makes the mu_B tower run on primes
where p-1 has no suitable divisor. Splitting is **verified** (`a2_isogeny.py`, safe primes).
Closed negative at 256 bits because the build costs p^{1/3} curve orderings (or an unproven
CM coincidence, expected hits ~2^-109 there).

## Cheapest discriminating test

At the ECCp-131 prime (p = 0x4_8e1d43f293469e33_194c43186b3abc0b, `pf64.h` of
`certicom131_rho_parity_20261023`), search every candidate trace
`t = p + 1 - k*B` (B = largest prime below p^{1/3}, |t| <= 2 sqrt(p)) for a representation
`4p - t^2 = D f^2` with squarefree D <= 10^6. `LEAD-A2-COST.md` estimates ~0.535 expected
successes; the search decides whether the construction alone is affordable at 131 bits.

## Pre-registered falsifier

No candidate t has `4p - t^2 = D f^2` with squarefree D <= 10^6 => A2 stays closed at every
size. A hit => the build is affordable, the tower cost (29-94x rho at w=0) becomes the
binding constraint again, and A2 reopens as a cost lead at 131 bits.

## Cost and hardware

~1.3e7 candidate traces; inverted enumeration (per squarefree D <= 10^6, solve
`(kB - (p+1))^2 = 4p (mod D)` by Tonelli-Shanks + Hensel + CRT, then test each candidate)
runs in minutes single-core Python. Launch via `exp compute`.

## Launch

```sh
cd <this dir>
exp compute -- python3 search_cm131.py            # full Dmax = 10^6 search
# naive reference at toy sizes (already run during TRANCHE-A):
python3 a2_cm.py 10007 23 2000
```

## Artifacts and evidence

- `search_cm131.py` (this directory) — the decisive search, inverted-enumeration method.
- `a2_cm.py`, `a2_isogeny.py`, `LEAD-A2-COST.md` (copied from `mythos-run-rho/`).
- Prior evidence: TRANCHE-A §A2 (splitting verified, p=10,007 B=23 and p=100,043 B=47);
  PR crypto#8067 (build-cost pricing, conductor T-666); `goals.json` G2.1–G2.3 `done`.
"""

CURATED["A3-d83-pkm-tower"] = """\
# A3 — D(8,3) at the PKM tower (CH-L1)

**Lead**: A3 / `CH-L1` / `LEAD-ICP-pkm-tower-algebraic-oracle`
(`LEADS.md` §A3; heatmap record verdict `blocked`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open`, decisive cells blocked on memory

## Claim

The solving degree D(8,3) of the PKM Kummer tower at m >= 8 decides whether the exponent
E ~ 0.43 (beats rho's 0.5) or E >= 0.65 (does not). The D table is 6,6,7,7 (m = 3, N = 9..18);
slope undecided.

## Cheapest discriminating test

The decisive cells (N = 21 and beyond) need 130-380 GB. **Coordination required**: another
session is already running PKM/N21 in `wt-cuberoot-goal3` — do not duplicate the N = 21 cell.
Cheapest first step on this box: finish the N = 18 cell under the 44 GB cap and confirm the
slope direction before committing EKS memory.

## Pre-registered falsifier

From `CH-L1`'s recorded disposition: "m <= 7 not viable; m = 8 inconclusive, leaning closure";
the cell either lands E < 0.5 with setup charged or confirms the closure lean.

## Cost and hardware

Decisive cells 130-380 GB (box: 91 GB, 44 GB cap). Blocked; needs isolab/EKS admission.

## Launch

1. Check `wt-cuberoot-goal3` state first (avoid N = 21 duplication).
2. N = 18 cell on this box under 44 GB; N >= 21 on EKS with a bench.record + admission.

## Artifacts and evidence

- Heatmap record `LEAD-ICP-pkm-tower-algebraic-oracle` (imported copy in `../imported/`).
- `mythos-run-rho/LEADS.md` §A3; `goals.json` G1.2 context.
"""

CURATED["A4-slope-t45"] = """\
# A4 — ENC-0.1 fall-degree slope at t ~ 45 (G1.2 + G1.3)

**Lead**: A4 / G1 / `ENC-0.1` (`LEADS.md` §A4; `goals.json` G1; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `blocked` (decisive cell 130-380 GB; box 91 GB, 44 GB cap)

## Claim

The solving-degree slope stays at ~0.125/bit, above the 0.017-0.066 band, so the
Kummer-coset family cannot reach rho parity. Recorded staircase (m = 2, t = 1..11):
D = 3,4,4,4,4,5,5,5,5,6,6 -> 0.2636 deg/level (SE 0.030); band needs the same three
increments over ~45 levels (0.066) or ~176 (0.017); observed max run without increment = 4.

## Cheapest discriminating test

G1.2: obtain the decisive t~45 cell on isolab/EKS (130-380 GB).
G1.3: alternatively, a memory-lean elimination computing D at t~45 under 44 GB.
Falsifier for G1.3 as stated: no such reduction exists in the reviewed literature.

## Pre-registered falsifier

A measured D table out to t~45 whose run lengths reach ~15, giving slope <= 0.066.

## Cost and hardware

130-380 GB per cell. Blocked on this box.

## Launch

1. Re-run the statistical bound first (free): `python3 a4_slope.py` (copied here).
2. G1.2: EKS admission with a bench.record; G1.3: literature review + prototype under 44 GB.

## Artifacts and evidence

- `a4_slope.py` (copied from `mythos-run-rho/`).
- Evidence: TRANCHE-A §A4 [derived]; `goals.json` G1.1 `done` (artifact `a4_slope.py`).
"""

CURATED["A5-enc02-nonzero-weight"] = """\
# A5 — ENC-0.2 non-degenerate tower pushed to w > 0

**Lead**: A5 / `ENC-0.2` (`LEADS.md` §A5; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open`

## Claim

V = x(R' + <Q>) via a Vélu 2-isogeny chain is the only tower non-degenerate at infinity and
defined for every prime (P-192 shape). Measured: 29-94x rho at w = 0 for priced 20-24-bit arms.

## Cheapest discriminating test

Push **one** cell to w > 0 (non-zero DP weight) and see whether the ratio moves under 1.0.

## Pre-registered falsifier

The gap is invariant: the ratio stays > 1.0 at w > 0, falsifying the hope that weights close
the 29-94x gap.

## Cost and hardware

One cell at the existing priced sizes (20-24-bit arms); cheap relative to A3/A4.

## Launch

Reuse the ENC-0.2 tower machinery from the crypto crate (`p192_isogeny_tower` artifact
format, `two_sylow_search::{build_tower, tower_eval}`); run one cell with weights on.

## Artifacts and evidence

- `mythos-run-rho/LEADS.md` §A5; heatmap record `ENC-0.2` (imported copy in `../imported/`).
- B5 result file documents the ENC-0.2 membership construction needed for matched arms.
"""

CURATED["B1-rigidity-lean-gaps"] = """\
# B1 — SUBEXP-1 rigidity: close the recorded Lean gaps

**Lead**: B1 / `SUBEXP-1` (`LEADS.md` §B1; `LEDGER.md` §B1; heatmap record `unexamined` ->
resolved by mythos)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `proved + formalized` for the main statement; **open** for the recorded gaps

## Claim

"If a morphism E x E -> G over a finite field vanishes on all F_p-points and its degree is
below a bound, it is zero." Proved (desk note crypto#8052) and the counting engine formalized
in `CryptoLean.Polynomial.VanishingMorphism` (crypto-lean#56, commit 299e5d2df0): 11 theorems,
0 failing, 0 trusted, standard axioms only.

## Cheapest discriminating test

Close the three recorded Lean gaps:
1. the `modByMonic` division step;
2. the Theorem 2 anomaly assembly;
3. the sharp statement (line bundles / theorem of the cube / zero schemes / Hasse — absent
   from the pinned Mathlib).
Then: Conjecture A' (straight-line programs) remains open.

## Pre-registered falsifier

None (proof work): a gap that cannot be closed without new axioms or a new hypothesis is the
negative resolution; record it as such.

## Cost and hardware

Desk/Lean work. `lake build CryptoLean` + `lake env lean --run tools/AuditAxioms.lean
CryptoLean.Polynomial.VanishingMorphism` after each change.

## Launch

Work on branch `research/subexp-vanishing-morphism-lean-20261213` of crypto-lean (PR #56),
one gap per commit, audit after each.

## Artifacts and evidence

- `mythos-run-rho/LEDGER.md` §B1 (statement, audit command, recorded gaps §9 of the note).
- `crypto:research/subexp_vanishing_morphism_20261213/README.md` (crypto#8052).
"""

CURATED["B4-lowdeg-t2-equidistribution"] = """\
# B4 — low-degree query bound: extend H1' to t >= 2 joint equidistribution

**Lead**: B4 / `LEAD-EXO-low-degree-query-lower-bound` (`LEADS.md` §B4; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open_next_step` (desk attempt complete 2026-12-13, negative resolution, gap named)

## Claim

A lower bound for algorithms restricted to low-degree algebraic queries would convert the
program's empirical negatives into a theorem. Desk result: the DL-charged bound is false at
c = 1 (test `x_1...x_s`: up to 2s zeros vs charge s+1) and trivial at c ~ N; only local-work
charging captures the full-rank attack, and that is blocked on t >= 2 joint equidistribution
(Kohel-Shparlinski covers t = 1 only).

## Cheapest discriminating test

Extend H1' to t >= 2 joint equidistribution. Optional exact-rank test (full rank at
t ~ N^{1/D}, D >= 3) needs the LOWDEG-RANK instrument recovered from the vault (KEY, G4.2)
or restated as a fresh protocol.

## Pre-registered falsifier

If H1' does not extend to t >= 2, the in-scope coordinate-statistic census stays empirical
and the lead closes negative as a theorem-shaped lead; record the obstruction.

## Cost and hardware

Desk work; the optional instrument test needs the vault KEY (see G4.2 experiment).

## Launch

1. Desk: attempt the t >= 2 extension; cite Kohel-Shparlinski coverage precisely.
2. If the instrument is needed: coordinate with the G4.2 atlas-sweep experiment for KEY access.

## Artifacts and evidence

- `crypto:research/b4_low_degree_query_bound_20261213/README.md` (PR crypto#8098, conductor
  T-677); vault-encrypted atlas record recovered via KB.
"""

CURATED["B5-velu-kernel-characterisation"] = """\
# B5 — Vélu isogeny tower: characterise ker(phi_6) and run the matched |V| = 64 comparison

**Lead**: B5 / `LEAD-SYN-S2` (`LEADS.md` §B5; `LEAD-B5-RESULT.md`; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` — steps 1-3 run; blocker precisely named

## Claim

The Vélu 2-isogeny chain tower is a `SquareRule` tower (reducible leading form), but its
F_p alphabet collapses (4 vs Kummer's 64 at p = 1,000,193), so no weight-matched LFD
comparison exists without the torsion-coset membership encoding. The orbit-scan and
pullback-recursion characterisations of ker(phi_6) agree at k = 2 and diverge from k = 3;
the order-64 subgroup found is not the chain's kernel.

## Cheapest discriminating test

Characterise `ker(phi_6) ∩ E(F_p)` against a reference. Two options recorded in
`LEAD-B5-RESULT.md`:
1. implement the isogeny with explicit y-maps and verify phi_6(P) = O point by point on a
   small prime, then read off the kernel;
2. use the repo's `two_sylow_search` tower machinery (auxiliary curve + `build_tower`),
   which already produces V = x(R' + <Q>) without a hand-rolled chain — **shorter path,
   matches how ENC-0.2 is actually built**.
Then the same S_3 system on both arms at equal |V| = 64.

## Pre-registered falsifier

If no curve's chain kernel splits completely over F_p within a feasible search, the matched
|V| = 64 comparison stays impossible without the membership encoding; record the search
criterion and its negative scope.

## Cost and hardware

Small-prime compute (Python/Rust); the kernel search criterion ("require 32 kernel x-values")
is a scan over prime curves, cheap.

## Launch

1. Option 2: `exp build -- cargo build --release` the crypto crate if not built, then drive
   `two_sylow_search::build_tower` on the p = 131,713 curve (A0 = 3, B0 = 5394) and compare
   the kernel against the orbit scan.
2. Option 1 fallback: explicit y-maps, point-by-point phi_6(P) = O check.

## Artifacts and evidence

- `b5_kernel_search.py`, `b5_velu_representable.py`, `LEAD-B5-RESULT.md` (copied here).
- Correction log in `LEAD-B5-RESULT.md` (two bugs fixed: point counter, chain recursion order).
"""

CURATED["C1-lifting-height-gap"] = """\
# Tier C — lifting/xedni height gap (three linked records)

**Lead**: `LEAD-TRF-global-lift-small-height` + `CL-A8` + `LEAD-EXO-global-lift-height`
(`LEADS.md` §Tier C; all three heatmap records `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` — a real open mathematical gap, not a compute question

## Claim

The height theorem excludes only from b >= 265,842,1773,3134,5015 bits for r >= 2..6, so it
is vacuous at real sizes; naive Q-lifts need B50 ~ p^1.7. CH-L4 adds: per-trial success
<= |M|/q independent of lift construction; growing-rank lifting stays blocked until an
explicit public small-height lift selector exists.

## Cheapest discriminating test

Desk: close (or name the obstruction to) the gap between the height theorem's vacuous range
and the naive-lift cost. The continuation protocol table (chase README L4) is the reference.

## Pre-registered falsifier

A counterexample height (a lift with a relation below the theorem's bound) refutes the
theorem's scope; otherwise the gap stays named and open.

## Cost and hardware

Desk work.

## Launch

Read `crypto:research/prime_leads_chase_20261113/{README.md,L4-check/CHECK.md,L4-lifting/PROOF.md,CONTINUATION_PROTOCOL.md}`
and work the continuation protocol table.

## Artifacts and evidence

- Heatmap records (imported copies in `../imported/`): all three carry the chase-note sources.
"""

CURATED["C2-char0-lifting-smoothness"] = """\
# Tier C — char0 xedni lift smoothness (desk only)

**Lead**: `LEAD-ICP-char0-lifting-xedni-smoothness` (`LEADS.md` §Tier C; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` — desk only, no cost model

## Claim

Lift x-coordinates and hope for smoothness. No cost model recorded.

## Cheapest discriminating test

Desk: build the cost model first (what smoothness rate would the lift need, at what cost).
Without a cost model the lead cannot be falsified, only narrowed.

## Pre-registered falsifier

A smoothness-rate/cost computation showing the required rate is infeasible at real sizes.

## Cost and hardware

Desk work.

## Launch

Desk note against the xedni lift machinery in the crypto crate.

## Artifacts and evidence

- Heatmap record (imported copy in `../imported/`).
"""

CURATED["C3-torsor-deck-period"] = """\
# Tier C — torsor/deck period (unexamined)

**Lead**: `LEAD-EXO-torsor-deck-period` (`LEADS.md` §Tier C; heatmap record `unexamined`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `unexamined` — no evidence, no cheap test recorded

## Claim

"Only 2-descent bit" recorded. Nothing examined.

## Cheapest discriminating test

**Must be designed before the first run** (corpus rule: claim / test / falsifier). First
task: read the record's mechanism and propose the cheapest discriminating test + a
pre-registered falsifier, then file them here before any compute.

## Pre-registered falsifier

TBD at triage.

## Cost and hardware

Unknown until triaged.

## Launch

Triage desk note first; no compute until a test is specified.

## Artifacts and evidence

- Heatmap record (imported copy in `../imported/`).
"""

CURATED["C4-subexp3-correlated-la"] = """\
# Tier C — SUBEXP-3: correlated targets for sub-quadratic linear algebra

**Lead**: `SUBEXP-3` (`LEADS.md` §Tier C; heatmap record `unexamined`,
disposition "[proposed; toy compute] probe 3; expected closure")
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `unexamined`

## Claim

Correlated targets could give sub-quadratic linear algebra. Recorded: probe 3, expected
closure, prior 0.0005, kill: all cells within [0.8, 1.25] x null with controls detected.

## Cheapest discriminating test

The recorded toy-compute probe: build correlated target systems, measure the LA cost ratio
against the null band, with controls.

## Pre-registered falsifier

"kill: all cells within [0.8, 1.25] x null with controls detected" (recorded prior 0.0005).

## Cost and hardware

Toy compute; cheap.

## Launch

Toy panel per the recorded probe; report ratio bands against the null.

## Artifacts and evidence

- Heatmap record (imported copy in `../imported/`).
"""

CURATED["C5-moon2-macaulay-cdcl"] = """\
# Tier C — MOON-2: Macaulay span as CDCL propagator

**Lead**: `MOON-2` (`LEADS.md` §Tier C; heatmap record `unexamined`,
disposition "prior 0.005; kill: e lower CI >= 0.7 or >= 100x enumeration field ops per triple")
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `unexamined`

## Claim

Macaulay span used as a CDCL propagator for Gauss mod p. Recorded: prior 0.005.

## Cheapest discriminating test

The recorded kill screen: e lower CI >= 0.7, or >= 100x enumeration field ops per triple.

## Pre-registered falsifier

"kill: e lower CI >= 0.7 or >= 100x enumeration field ops per triple" (prior 0.005).

## Cost and hardware

Toy compute; cheap.

## Launch

Run the recorded kill screen before any larger commitment.

## Artifacts and evidence

- Heatmap record (imported copy in `../imported/`).
"""

CURATED["G42-atlas-key-sweep"] = """\
# G4.2 — unlock the lead atlas (KEY) and sweep the 93 atlas leads

**Lead**: G4.2 hygiene node (`goals.json` G4.2 `open`; `CLOSURE.md` reopen item 3)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` (hygiene) — blocks the real 93-lead sweep

## Claim

The lead atlas (`crypto-autoresearcher:knowledge/leads/ecdlp/**`) is AES-256-SIV ciphertext
in this worktree; `KEY` is not available, so `tools/lead_atlas.py` cannot run and the 93
atlas leads were re-derived from decrypted copies instead of read.

## Cheapest discriminating test

Obtain KEY (owner), run `tools/lead_atlas.py`, diff the 93 atlas leads against this batch's
inventory; every atlas lead not covered here gets its own experiment directory.

## Pre-registered falsifier

None (hygiene): the sweep either happens or the KEY is recorded unavailable and the batch
inventory is declared complete-with-caveat.

## Cost and hardware

None beyond KEY access.

## Launch

1. Locate KEY (owner / vault); verify `tools/lead_atlas.py` runs.
2. Sweep and diff against `../INDEX.md`.

## Artifacts and evidence

- `mythos-run-rho/LEADS.md` preamble (atlas lock note); `goals.json` G4.2.
"""

CURATED["L1-fp40-aa-rootcause"] = """\
# LEDGER open item — fp40 A/A: isolate the systematic rho per-copy effect

**Lead**: `LEDGER.md` Open items, first bullet (`mythos-run-rho/LEDGER.md` §R4 + Open items)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` — root cause unresolved; fp40 cold row stays unresolved

## Claim

The rho A/A panel re-runs the same seed, so per-pair work is identical by construction
(64/64 identical-work pairs in each session), yet the second invocation is consistently
faster (pooled ratio 0.9255, permutation p = 0.004). Session-dependent magnitude with a
consistent direction is the signature of warm-up state (allocator/page-cache reuse or
frequency ramp), not an implementation asymmetry. Mechanism not certified.

## Cheapest discriminating test

Isolate the candidate factors in turn (allocation/pre-touch, frequency, DP storage), then
run the admission path pinned. Same-host replicates are NOT the fix: they tighten
within-session estimates without identifying the factor.

## Pre-registered falsifier

If the effect persists under pinned frequency governor + pre-touched allocations, the
warm-up hypothesis is wrong and the implementation-asymmetry branch reopens.

## Cost and hardware

One host; the admission path needs the IsoLab EKS admission protocol (frozen
blocked-bsgs-rho-wall/v1, fp24 cell: one cold target, full table charged).

## Launch

1. Reproduce the A/A receipt: `mythos-run-rho/aa_repl.py fp40` and `aa_null.py fp40`
   (verifiers copied reference: `mythos-run-rho/`).
2. Factor-isolation panel: pre-touch vs not, pinned vs unpinned, governor noted.
3. Admission session per PROTOCOL.md section 7.

## Artifacts and evidence

- `mythos-run-rho/LEDGER.md` §R4 (full correction history); §Environment notes.
- Raw: `research/blocked_bsgs_rho_wall_20261126/raw/{cold,aa}.jsonl` (+ session 1-4 files).
- Verifiers: `mythos-run-rho/{rho_gate.py,wall_report.py,aa_repl.py,aa_null.py}`.
"""

CURATED["L2-hornerquad-paired-report"] = """\
# LEDGER open item — paired HornerQuad/QuotDiv report + cube-root threshold

**Lead**: `LEDGER.md` Open items, second bullet (IC side)
(`mythos-run-rho/LEDGER.md` §Open items)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open`

## Claim

The missing item is an independently checked paired HornerQuad/QuotDiv report on the same
preserved inputs with equal projected base-field outputs and explicit exceptional-case scope
(`prime_field_evidence_status_20261211`). The cube-root threshold stays unverified.

## Cheapest discriminating test

Produce the paired report: same preserved inputs, equal projected base-field outputs,
exceptional cases explicit; independent checker (not the producing session).

## Pre-registered falsifier

None stated upstream; a pair that fails equality of projected outputs under the checker is
the refutation. Report verdict pass/fail per pair.

## Cost and hardware

Small; desk + native checks.

## Launch

Locate the preserved inputs under `prime_field_evidence_status_20261211` in the crypto repo;
build the paired harness; run an independent verifier over it.

## Artifacts and evidence

- `mythos-run-rho/LEDGER.md` §Open items; referenced status note
  `crypto:research/prime_field_evidence_status_20261211`.
"""

# Heatmap record ids already covered by curated experiments (do not import twice).
CURATED_RECORD_IDS = {
    "IDEA-20261109-61a2cf",   # A2
    "CH-L1",                  # A3
    "LEAD-ICP-pkm-tower-algebraic-oracle",  # A3
    "ENC-0.1",                # A4
    "ENC-0.2",                # A5
    "SUBEXP-1",               # B1
    "IDEA-20261109-e512b8",   # B2 (resolved: tested, premise rejected; see INDEX)
    "IDEA-20261109-fec899",   # B3 (resolved: measured; see INDEX)
    "LEAD-EXO-low-degree-query-lower-bound",  # B4
    "LEAD-SYN-S2",            # B5
    "LEAD-TRF-global-lift-small-height",     # C1
    "CL-A8",                                 # C1
    "LEAD-EXO-global-lift-height",           # C1
    "LEAD-ICP-char0-lifting-xedni-smoothness",  # C2
    "LEAD-EXO-torsor-deck-period",              # C3
    "SUBEXP-3",                                 # C4
    "MOON-2",                                   # C5
}

# Resolved-by-mythos records that get an INDEX row but no experiment (closed with evidence).
RESOLVED_RECORD_IDS = {
    "IDEA-20261109-e512b8": "B2: tested, premise rejected at toy scale (LEAD-S4-RESULT.md, run-s4 proof_verified)",
    "IDEA-20261109-fec899": "B3: measured 2026-12-13, CDCL stays engineering baseline (crypto:research/b3_cdcl_scaling_20261213, PR crypto#8111)",
}