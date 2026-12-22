# Mythos rho-parity leads — experiment batch, 2026-12-20

Every live lead in the local mythos corpus is now an experiment directory. Sources read:
`mythos-run-rho/{LEADS.md, GOALS.md, goals.json, CLOSURE.md, LEDGER.md, TRANCHE-A.md,
LEAD-A2-COST.md, LEAD-B5-RESULT.md, LEAD-S4-RESULT.md, g3/PLAN.md}` and the upstream
heatmap corpus `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(304 records: 178 refuted, 69 out-of-scope, 21 unexamined, 13 engineering, 13 open,
10 blocked — the refuted and out-of-scope sets stay dead per LEADS.md; nothing there is
re-opened).

Batch root: `cryptanalysis-make-install/experiments/mythos-rho-leads-20261220/`

## Curated experiments (mythos-run-rho leads with claim/test/falsifier already on file)

| experiment | lead |
|---|---|
| `A1-radix3-scaleup-2p18/` | A1 — radix-vs-levels discriminator at |V| = 2^18 (reopen cell) |
| `A2-cm-small-d-131bit/` | A2 — CM small-D search for the mu_B splitter at 131 bits (the one opening) |
| `A3-d83-pkm-tower/` | A3 — D(8,3) at the PKM tower (CH-L1) |
| `A4-slope-t45/` | A4 — ENC-0.1 fall-degree slope at t ~ 45 (G1.2 + G1.3) |
| `A5-enc02-nonzero-weight/` | A5 — ENC-0.2 non-degenerate tower pushed to w > 0 |
| `B1-rigidity-lean-gaps/` | B1 — SUBEXP-1 rigidity: close the recorded Lean gaps |
| `B4-lowdeg-t2-equidistribution/` | B4 — low-degree query bound: extend H1' to t >= 2 joint equidistribution |
| `B5-velu-kernel-characterisation/` | B5 — Vélu isogeny tower: characterise ker(phi_6) and run the matched |V| = 64 comparison |
| `C1-lifting-height-gap/` | Tier C — lifting/xedni height gap (three linked records) |
| `C2-char0-lifting-smoothness/` | Tier C — char0 xedni lift smoothness (desk only) |
| `C3-torsor-deck-period/` | Tier C — torsor/deck period (triaged 2026-12-22; real object deferred to descent machinery) |
| `C4-subexp3-correlated-la/` | Tier C — SUBEXP-3: correlated targets for sub-quadratic linear algebra |
| `C5-moon2-macaulay-cdcl/` | Tier C — MOON-2: Macaulay span as CDCL propagator |
| `G42-atlas-key-sweep/` | G4.2 — unlock the lead atlas (KEY) and sweep the 93 atlas leads |
| `L1-fp40-aa-rootcause/` | LEDGER open item — fp40 A/A: isolate the systematic rho per-copy effect |
| `L2-hornerquad-paired-report/` | LEDGER open item — paired HornerQuad/QuotDiv report + cube-root threshold |

Plus two ledger open-item experiments (`L1-fp40-aa-rootcause/`,
`L2-hornerquad-paired-report/`) and the hygiene node `G42-atlas-key-sweep/`.

## Imported live records (heatmap verdict `open` / `unexamined`, not covered above)

Each carries the atlas record verbatim plus the corpus rule: register exact claim,
cheapest discriminating test and pre-registered falsifier before the first run.

| experiment | id | label | verdict |
|---|---|---|---|
| `imported/lead-icp-shared-coefficient-membership/` | LEAD-ICP-shared-coefficient-membership | shared-coefficient membership circuit | unexamined |
| `imported/lead-icp-construction-normal-form/` | LEAD-ICP-construction-normal-form | construction normal form / instruments | unexamined |
| `imported/lead-icp-xedni-function-field-sections/` | LEAD-ICP-xedni-function-field-sections | function-field xedni sections | open |
| `imported/lead-trf-function-field-xedni-lift/` | LEAD-TRF-function-field-xedni-lift | function-field xedni: alpha=3 linear | open |
| `imported/lead-exo-weak-class-instrument-calibration/` | LEAD-EXO-weak-class-instrument-calibration | weak-class: instruments blind | open |
| `imported/idea-20261109-d448ce/` | IDEA-20261109-d448ce | Phantom points of Sha[2] | unexamined |
| `imported/idea-20261109-65e19e/` | IDEA-20261109-65e19e | Quasi-quadratic p-adic height (EDS) | unexamined |
| `imported/idea-20261109-d9715b/` | IDEA-20261109-d9715b | Root number of lift as bit of k | unexamined |
| `imported/idea-20261109-6a9a3d/` | IDEA-20261109-6a9a3d | Gowers U3 of log image of x<p^b | unexamined |
| `imported/idea-20261109-c6732a/` | IDEA-20261109-c6732a | Sherali-Adams level / MILP nodes | unexamined |
| `imported/idea-20261109-0b50ea/` | IDEA-20261109-0b50ea | 0b50ea Cartier defect vs zeta | unexamined |
| `imported/idea-20261109-b43920/` | IDEA-20261109-b43920 | b43920 Bilinear section presentation | unexamined |
| `imported/idea-20261109-42f44f/` | IDEA-20261109-42f44f | 42f44f Chained x-doubling base | unexamined |
| `imported/idea-20261109-e2592b/` | IDEA-20261109-e2592b | e2592b Coleman = E^nat coord | unexamined |
| `imported/cl-a7/` | CL-A7 | A7 equation-budget-A attempt | unexamined |
| `imported/ch-l4/` | CH-L4 | L4 lifting with growing rank | open |
| `imported/lead-syn-s3/` | LEAD-SYN-S3 | S3 no-wrap closedness screen | unexamined |
| `imported/moon-8/` | MOON-8 | F1 unsupervised U2 character learning | unexamined |

## Adjacent tier (heatmap verdict `blocked` / `engineering`)

Not part of the mythos live set (LEADS.md counts live = open + unexamined); converted
anyway so the whole non-dead corpus has a home.

| experiment | id | label | verdict |
|---|---|---|---|
| `imported/lead-icp-split-graph-secant-presentation/` | LEAD-ICP-split-graph-secant-presentation | split-graph / secant presentation | engineering |
| `imported/lead-icp-prime-ic-constant-engineering/` | LEAD-ICP-prime-ic-constant-engineering | IC constant-factor engineering | engineering |
| `imported/lead-icp-full-width-arity-grid/` | LEAD-ICP-full-width-arity-grid | 50-63 bit arity grid m=2..8 | blocked |
| `imported/lead-ice-rootfind-pairtable-oracle/` | LEAD-ICE-rootfind-pairtable-oracle | Root-find / pair-table oracle | engineering |
| `imported/lead-ice-gag-contraction-planner/` | LEAD-ICE-gag-contraction-planner | GAG contraction-order planner | engineering |
| `imported/lead-ice-relation-graph-rank-large-prime/` | LEAD-ICE-relation-graph-rank-large-prime | Large-prime / 2LP rank accounting | engineering |
| `imported/lead-str-class-representative-ic-selection/` | LEAD-STR-class-representative-ic-selection | Isogenous model with cheapest IC | engineering |
| `imported/lead-str-special-j-ic-semaev/` | LEAD-STR-special-j-ic-semaev | Special j in Semaev / IC | engineering |
| `imported/lead-str-automorphism-quotient-rho/` | LEAD-STR-automorphism-quotient-rho | Rho on E/Aut | engineering |
| `imported/lead-str-curve-generation-provenance-seeds/` | LEAD-STR-curve-generation-provenance-seeds | Curve generation provenance / seeds | blocked |
| `imported/lead-exo-lange-winterhof-interpolation/` | LEAD-EXO-lange-winterhof-interpolation | Lange-Winterhof: paper unread | blocked |
| `imported/lead-exo-four-list-ktree-join/` | LEAD-EXO-four-list-ktree-join | four-list join: O2 kernel unseen | blocked |
| `imported/lead-exo-invertible-hint-subset/` | LEAD-EXO-invertible-hint-subset | invertible hint subset: paper unread | blocked |
| `imported/lead-exo-ideas-corpus-algebraic-transforms/` | LEAD-EXO-ideas-corpus-algebraic-transforms | idea-corpus: constructors missing | blocked |
| `imported/lead-exo-lossy-object-propagation/` | LEAD-EXO-lossy-object-propagation | lossy objects: signal fades by 2^20 | blocked |
| `imported/idea-20261109-58a146/` | IDEA-20261109-58a146 | Eisenstein-multiplier free relations | engineering |
| `imported/cl-b1/` | CL-B1 | B1 CM-orbit base j=0/1728 | engineering |
| `imported/cl-b2/` | CL-B2 | B2 paired translate x(R+-T) | engineering |
| `imported/cl-b13/` | CL-B13 | B13 batched affine normalisation | engineering |
| `imported/lead-p-p1/` | LEAD-P-P1 | P1 Kummer penultimate quotient law | blocked |
| `imported/lead-p-p2/` | LEAD-P-P2 | P2 Kummer free-extension lift k=15-18 | blocked |
| `imported/lead-p-p3/` | LEAD-P-P3 | P3 Kummer radix-2^rho presentation | engineering |

## Resolved during the mythos program (no experiment; evidence on file)

| heatmap id | resolution |
|---|---|
| IDEA-20261109-e512b8 | B2: tested, premise rejected at toy scale (LEAD-S4-RESULT.md, run-s4 proof_verified) |
| IDEA-20261109-fec899 | B3: measured 2026-12-13, CDCL stays engineering baseline (crypto:research/b3_cdcl_scaling_20261213, PR crypto#8111) |

## Status snapshot (updated 2026-12-21 as experiments ran)

- **A2 executed 2026-12-20: NO HIT** — no CM representation `4p - t^2 = D f^2` with
  squarefree D <= 10^6 (or D = 1) at the ECCp-131 prime; A2 closes at every size and
  the "coin flip" estimate in LEAD-A2-COST.md is refuted. Receipt and correction
  history: `A2-cm-small-d-131bit/RESULT.md` (two implementations agree; the first run
  was invalid and is preserved as such).
- **B5 executed 2026-12-21: blocker resolved** — 919 fully-split Vélu chain kernels
  found at p=131713 (1376 candidates verified; power-of-two sanity gate 0 violations);
  the matched |V|=64 comparison is unblocked, named next step in `B5-velu-kernel-
  characterisation/RESULT.md`. First run invalid (composite prime 131137), preserved.
- **C5 executed 2026-12-21: gate closed** — MOON-2 stays a design note; the F4
  replication shows no sub-generic warm cost. `C5-moon2-macaulay-cdcl/RESULT.md`.
- **G42 executed 2026-12-21: atlas unlocked without KEY** — 206 plaintext atlas leads
  swept; 93 covered by the heatmap corpus (the "93-lead" figure of goals.json G4.2),
  113 atlas-only (77 open_*), documented in `G42-atlas-key-sweep/ATLAS_SWEEP.md`.
- **C4 killed 2026-12-22: relation matrix is Erdős–Rényi-like, no sub-quadratic LA** —
  the regenerated 16-24-bit relation matrices (n=17/19/23) were driven through
  structured-Gaussian elimination and Wiedemann (the repo's own factory engines)
  against a shape-matched random null; all six real cells landed in [0.8, 1.25] ×
  null with both engines solving real and null to full rank, and a decoupled
  structured control was detected outside the band on every rung — the
  pre-registered falsifier is met. `C4-subexp3-correlated-la/RESULT.md`.
- **C3 triaged 2026-12-22: real object deferred to descent machinery** — the
  torsor/deck-period lead's cheap selector screen is already on file (only the
  2-descent character leaks, giving DL mod 2); the real object (non-Galois cover,
  cubical/biextension, isogeny) needs the descent/character-orbit machinery, so it
  is deferred to the two ledger proposals already filed against it.
  `C3-torsor-deck-period/PROTOCOL.md`.
- **L2 executed 2026-12-21**: paired HornerQuad/QuotDiv report under identical
  conditions; verdict/nsol/qdim agreement on all completed cells (see its RESULT.md).
- **C1 desk-verified 2026-12-21: obstruction named** — the lifting/xedni height gap
  has no small-height lift selector in the recovered protocol; next experiment is the
  r=7..9 height panel. `C1-lifting-height-gap/RESULT.md`.
- **C2 desk-verified 2026-12-21: smoothness leg measured dead** — cost model built
  from existing measurements; the smoothness leg is dead at R=1.002, the dependency
  leg is the cost. `C2-char0-lifting-smoothness/RESULT.md`.
- **B4 desk-verified 2026-12-21: verified complete/negative** — the LOWDEG-RANK vault
  caveat is stale (instrument recovered, frozen verdict HOLDS); the gap stays t >= 2
  joint equidistribution. `B4-lowdeg-t2-equidistribution/RESULT.md`.
- G0 closed negative for the documented lead family (2026-12-13, `CLOSURE.md`); reopen
  paths are experiments A1 (|V|=2^18 cell), A3/A4 (memory-blocked cells),
  G42 (atlas KEY — now resolved). A2's CM route is now measured closed at 131 bits too.
- Immediately runnable on this box: C4/C5 recorded kill screens (C5 closed; C4 killed),
  L2, C1, C2, B4 (all executed/desk-verified above). B1's Lean division-step gap
  (recorded gap 1) is closed in crypto-lean — `normalForm_division_step` +
  `curveIdeal_monic`, crypto-lean PR #56, audited 13 theorems / 0 failing / 0 trusted;
  B1's remaining §9 obligations stay open.
- Blocked on hardware: A1 (2^18), A3 (130-380 GB), A4 (t~45), L1 admission path (EKS).

## Lead PRs on GitHub (registered 2026-12-21)

This batch itself is PR #3183 (branch `mythos-rho-leads-experiments-20261220`,
auto-merge armed). The next-wave leads — Mythos M1-M6 and Cross-Math L1-L8 from
the leadmix corpus (generated in PR #3167) — each now have an open PR in
`isogeny-labs/cryptanalysis`. Every PR head is fetched locally as
`refs/remotes/pull/<N>/head` in `cryptanalysis-make-install`, so the local mythos
dirs carry the PR content alongside this batch:

| PR | branch | lead / content |
|---|---|---|
| #3167 | `research/crossmath-leadmix-20261220` | lead generation: Mythos + Astra 6.3 consultation + batch |
| #3194 | `research/prime-l3-stride-calculus-20261221` | L3-STRIDE-CALCULUS: Paley difference-set expander vs AP/random/hybrid strides, m=3 |
| #3195 | `research/prime-m3-epsilon-parity-20261221` | Mythos M3: global-lift root numbers, 2-descent parity vs hardcore bits of k + Lean 4 EpsilonParity |
| #3197 | `research/prime-m5-molien-slope-20261221` | M5-MOLIEN-SLOPE: Semaev F4 slope spectroscopy (generic, j=0, j=1728, full-E[2]) + Lean 4 MolienInvariance |
| #3202 | `research/prime-l1m1-quenched-sidon-20261221` | Wave 8A: Cross-Math L1 + Mythos M1 quenched census & Sidon B_m ceiling |
| #3204 | `research/prime-l5-cubic-inverse-20261221` | Wave 8B: L5 Gowers U^3 norm & quadratic-phase inverse extractor + Lean 4 GowersU3 |
| #3205 | `research/prime-m4-cubic-pencil-nogo-20261221` | Wave 8E: Mythos M4 Shioda-Tate plane-cubic pencil theorem + Lean 4 PencilSpecialization |
| #3206 | `research/prime-m2-serre-tate-audit-20261221` | Mythos M2: M2-SERRE-TATE-SPLIT-AUDIT, local p-adic lift invariants mod p^4, four trace strata |
| #3209 | `codex/prime-m6-lowbit-strata-20261221` | M6 probe: low-bit strata screen for six-summand decomposition |
| #3210 | `research/prime-l8-tropical-theta-20261221` | L8: tropical theta parallelogram certificate refuted on 11 genus-4 kernels |
| #3212 | `research/prime-l7-volcano-router-20261221` | L7-VOLCANO-ROUTER: priced isogeny-volcano Semaev descent study |
| #3213 | `research/prime-l4c4-diffusive-la-20261221` | L4-C4: driven-diffusion optimal stopping & correlated-target LA + Lean 4 DiffusiveStopping |
| #3215 | `research/prime-l6-orbit-propagator-20261221` | L6-ORBIT-PROPAGATOR: equivariant Macaulay orbit propagator & Lean shift obstruction |
| #3216 | `codex/prime-m6-character-screen-20261221` | M6 probe: quadratic-character six-summand relation filter |
| #3217 | `codex/prime-m6-cauchy-displacement-20261221` | M6 probe: rule out explicit homogeneous Cauchy membership filter |
| #3219 | `codex/prime-m6-displacement-rank-20261221` | M6 probe: rule out two displacement operators for decomposition membership |

These Wave 8 leads are distinct from this batch's A/B/C/G/L ledger items; the PRs
are their record of work on GitHub. Local mirror of the corpus: `mythos-run-rho/`
(see its `GITHUB_PRS.md` for the same mapping).

## Provenance

- Compiled from: `mythos-run-rho/` (read in full), heatmap `leads.json` (304 records),
  `certicom131_rho_parity_20261023/pf64.h` (ECCp-131 prime), `goals.json` node states.
- Conversion rule applied: one experiment per live lead; corpus four fields
  (claim/test/falsifier/status) preserved verbatim where they existed; imported records
  keep the atlas fields unaltered and mark triage as pending.
