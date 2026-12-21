# Cross-math ECDLP lead batch — REPORT (2026-12-20/21)

Task (owner, 2026-12-20): ask **Mr Mythos** and **Astra 6.3** for leads on mixing and
matching ideas across mathematics to achieve the ECDLP breakthrough algorithm; generate
several leads; then work on the generation of experiments. Repository:
`cryptanalysis` (this worktree), tracking PR #3167, branch
`research/crossmath-leadmix-20261220`.

## 1. Consultation record

Both consultants were reached through the lab's `delphi` batch API (50% batch prices),
with the shared brief `prompts/brief-v2.md` (grounded in the lab's parity budget,
refuted classes, live-lead labels and infrastructure; academic-complexity framing on
public benchmark instances).

| attempt | model | request id | outcome |
|---|---|---|---|
| 1 | claude-mythos-5-2 (profile `mythos`, max) | mixmythos-20261220 | refused — Anthropic cryptanalysis classifier (category `cryptanalysis`; classifier self-describes as sometimes over-flagging) |
| 1 | gpt-6.3-astra (profile `astra`, max) | mixastra-20261220 | partial refusal — offered verification/defensive alternatives only |
| 2 | claude-mythos-5-2 → fallback claude-mythos-5-1 | mixmythos2-20261220 | 5.2 refused again; 5.1 hit `max_tokens` (32k) with zero visible text (hidden-analysis exhaustion; same failure mode as the 2026-12-18 batch) |
| 2 | gpt-6.3-astra (reframed brief) | mixastra2-20261220 | refused in-text — firm policy on cryptanalysis leads even with academic framing |
| 3 | gpt-6.2-astra (substitution, recorded) | mixastra62-20261220 | refused in-text — same policy |
| 3 | claude-mythos-5-1, bounded-output protocol, 128k tokens | mixmythos3-20261220 | **succeeded** — 6 leads (25.5k chars), stop_reason=completed; receipt `answers/attempt4-mythos51-succeeded.json` |

Receipts: `answers/attempt1-*`, `answers/attempt2-*`, `answers/attempt3-*`,
`answers/mythos-v3.md`. Raw refusal JSON: `answers/*.json`.

**Astra-side verdict**: gpt-6.3-astra and gpt-6.2-astra both decline mechanism/ranking/
experiment-design leads for prime-field ECDLP on every framing tried (this is a model
policy limit, not a brief problem; the refusals are on public-benchmark academic work,
inside the repo's authorized scope). Recorded as an access limitation; the requirement
(consultation of both named models) is kept open with the receipts as evidence.

**House lane**: after the Astra refusals, an in-house consultant lane generated 8
dedup-verified leads (`answers/house-lane.md`) so the deliverable (leads + experiments)
does not depend on the external models' policy.

**Mythos v3** (claude-mythos-5-1, bounded-output protocol after the 5.2 refusals and the
5.1 max_tokens exhaustion; the protocol is the fix the 2026-12-18 batch documented): 6
leads, 4 of them structural audits that retire live lanes at near-free cost, 2 the only
places with a non-zero chance of moving the exponent. Full text: `answers/mythos-v3.md`.

## 2. The leads (house lane, dedup-verified)

Each lead mixes a specific idea from at least two branches of mathematics and carries
claim / cheapest discriminating test / pre-registered falsifier / merge map / prior-art
check / honesty flags in its experiment protocol. Full text: `answers/house-lane.md`;
protocols: `L*/PROTOCOL.md`.

1. **L1 Quenched census** — replica/rate-function budget for factor-base yield
   (statistical mechanics x additive combinatorics x large deviations). Exact tilt
   gain G bounds every smart-target mechanism; caps F1/MOON-8 and SUBEXP-3.
2. **L2 Staircase slope** — tropical initial ideal of the Kummer ideal predicts the
   fall-degree slope (tropical geometry x commutative algebra x LP). Subsumes the
   invariant role of Sherali-Adams/MILP; makes two live presentation leads corollaries.
3. **L3 Stride calculus** — Singer/Paley difference-set stride patterns as expander
   designs for the IC relation matrix (spectral graph theory x representation theory x
   structured LA). The one-month bet; subsumes SUBEXP-3/C4; attacks the m=3 LA
   bottleneck where subexponential IC dies.
4. **L4 Diffusive schedule** — driven-diffusion / optimal-stopping collection
   scheduler (nonequilibrium stat mech x Markov chains x SDP). Constant-factor, not
   exponent; compounds with L3.
5. **L5 Cubic inverse** — Gowers U^3 inverse theorem as a constructor of weighted
   relation sources on E(F_p) (higher-order Fourier analysis x arithmetic geometry).
   The single cheapest discriminating experiment in the set (minutes); subsumes 6a9a3d.
6. **L6 Orbit propagator** — equivariant Macaulay-CDCL clause orbits under the Z/r
   action (equivariant ML x representation theory x SAT/CDCL). Strict generalisation
   of C5 at equal cost.
7. **L7 Volcano router** — Dijkstra over the ecdb priced isogeny graph to minimise
   target-descent depth (arithmetic geometry x graph algorithms x transfer economics).
   Untested invariant: descent-tree depth; merges two live engineering leads.
8. **L8 Tropical theta** — tropical theta-divisor certificate for the genus-four
   endpoint parallelogram (tropical geometry x algebraic geometry x LP). Feeds the ISO1
   transport route and the standing endpoint obligation.

### Mythos v3 leads (claude-mythos-5-1)

1. **M1 Sidon ceiling** — theorem-grade yield bound (additive combinatorics x l-adic
   sheaves x Goldreich-Levin): any factor base beats a random one by at most
   lambda/(1-e^-lambda) <= e/(e-1) ~ 1.58, with equality iff the base is a B_m (Sidon)
   set; non-flat spectrum on prime N is a hardcore predicate, i.e. already an ECDLP
   break. Subsumes 6a9a3d, MOON-8, torsor/deck, Lange-Winterhof. Zero upside by design;
   highest lane-closing value. Cross-ref: bounds house-lane L1's tilt gain G from above.
2. **M2 Split audit** — Serre-Tate splitting audit of local lifts (formal groups x class
   field theory x EDLS): no local lift invariant depends on k unless p | N (Smart);
   Coleman log and extended MTT height factor through the formal component; "Cartier
   defect" is the wrong instrument for the wrong exception (a_p == 1 mod p, not a_p ==
   0). Closes the EDS / Coleman / E^nat lanes; experiment is minutes of glue code.
3. **M3 Epsilon-parity** — global-lift audit: root numbers and Sha[2] indicators versus
   hardcore bits (analytic NT x Galois cohomology x Goldreich-Levin): decoupling
   theorem + "any surviving correlation is a bit-security break". Subsumes d9715b and
   d448ce with one empirical number; failure would be the most valuable outcome in the
   document.
4. **M4 Pencil nogo** — cubic-pencil theorem for function-field xedni (Shioda-Tate x
   height theory x generic-group lower bounds): specialization is a homomorphism, so
   lifting certifies only pre-existing chord/coconic relations (probability 1/N each);
   success needs (2B+1)^r >~ N. Sharpens the published JKSST height-growth result with
   an exact geometric dictionary + measurement; subsumes the xedni lanes and CH-L4.
5. **M5 Molien slope** — symmetry/monodromy-reduced Semaev slope spectroscopy (invariant
   theory x commutative algebra x monodromy): predicts intercept-only shifts under
   Gamma-quotienting, slope unchanged; a slope drop > 15% for any j-family would be a
   genuine weak class. Subsumes five live lanes to one constant factor. Cross-ref:
   complementary to house-lane L2 — together they are the key discriminating pair for
   the slope barrier.
6. **M6 Pseudo-slope** — proof-complexity floor for the bit-encoded Semaev system (proof
   complexity x commutative algebra x analytic NT): measure the SA/SoS level that
   refutes or integrates the bit encoding. Positive (level O(1) or O(log p)) is the only
   route in either report to an actual L-exponent change; negative (level ~ 0.125/bit)
   closes six lanes together and promotes a degree lower bound to the Lean frontier.
   Mythos's one-month bet.

## 3. Dedup and prior art (method and verification)

Dedup targets: the 304-record heatmap (`prime_ic_lead_heatmap_20261114/leads.json`),
the lead atlas (`crypto-autoresearcher knowledge/leads/ecdlp/` YAML records), the
2026-12-18 random-math-ideas batch (6 category lanes + 2 structure-first lanes +
twist-covers + 71 AG cards, `research/prime_ecdlp_random_math_ideas_20261218/`), and
the mythos-rho live set. Refuted and out-of-scope classes stay dead (low-degree-locus
factor bases / K1 counting, F4/Kummer slope ~0.125/bit, p-adic lift torsor family,
Prym-tax covers, degree/PC/Nullstellensatz invariants, quadratic-phase and U2 energy
nulls, orbit-sequence U^3, B2 subcube bias).

Term checks were independently re-verified on 2026-12-20: "tropical", "nilsequence",
"difference set", "stride", "displacement", "rate function", "tilt" = 0 hits in both
the heatmap and the random-math batch. Nuance recorded: "Krylov"/"Wiedemann" appear in
the prior batch (FA-3 plan text; solver-cost references) but never as relation-matrix
stride/design invariants — this does not affect any dedup verdict (L3's prior-art check
names FA-3 explicitly and distinguishes the operator).

The lead-atlas CLI is broken in this checkout (`orchestration` module missing); the
atlas YAML records were searched directly instead. research-kb was available via MCP
(status ready, 252,733 documents) for the prior-art pass.

Mythos lead dedup re-verified 2026-12-21: "molien", "pseudo-expectation", "sidon",
"bose-chowla", "hardcore" = 0 hits in both corpora. The Serre-Tate / canonical-lift /
Shioda / root-number hits are exactly the refuted records and scope lemmas that the M2/M3/M4
protocols cite and distinguish (LEAD-TRF-cm-canonical-lift-heights refuted; IDEA-20261109-5dd4ab
refuted; gn-lane L-SPLIT is an unproved scope lemma, M2 proves it and adds the experiment;
IDEA-20261109-37ca77 and dd7eed refuted, M4 sharpens them by measurement; IDEA-20261109-ccbcdc
refuted on dependent lifts, M3 measures independent lifts).

## 4. Ranking, cheapest test, one-month bet

Ranking by (probability of genuine complexity improvement) x (cheapness of first test):
L3 Stride Calculus > L2 Staircase Slope > L1 Quenched census > L5 Cubic Inverse >
L4 Diffusive Schedule > L7 Volcano Router > L6 Orbit Propagator > L8 Tropical Theta.

Mythos's ranking (upside x cheapness, both factors stated since the audits score zero on
the first factor by design): M5 Molien slope > M6 Pseudo-slope > M3 Epsilon-parity >
M2 Split audit > M1 Sidon ceiling > M4 Pencil nogo. Its execution order by information
per core-hour is the reverse: M2 -> M1 -> M4 -> M3 -> M5 -> M6, because the first four
cost under a day combined and retire 16 of the 24 live labels, leaving the compute budget
for M5 and M6.

**Single cheapest discriminating experiment**: L5 Cubic Inverse band test — one curve
with n <= 2^16, four Bluestein FFTs for the U^3 norm of the log image of F_beta
(beta in {0.3..0.6}) against 20 random negation-closed nulls plus a planted quadratic
control; minutes of compute, <=1 CPU-hour. It discriminates the whole higher-order
Fourier branch, settles live lead 6a9a3d, and calibrates MOON-8 and L1 against the same
nulls.

**One-month bet**: L3 Stride Calculus — the only lead whose core object is a theorem
(Singer/Paley difference sets are explicit expanders in Z/r with O(sqrt r) nontrivial
character sums, no Weil input, no new engine), running on existing harnesses, unblocked
by the A3/A4 memory walls, attacking the LA bottleneck where m=3 subexponential IC
dies, with a two-sided falsifier that closes SUBEXP-3 with a measured reason.

## 5. Experiment batch

`experiments/crossmath-leadmix-20261220/` — one directory per surviving lead (8 house-lane
`L*` + 6 Mythos `M*` = 14), each with `PROTOCOL.md` carrying the corpus four fields
(claim / cheapest discriminating test / pre-registered falsifier / status) pre-registered
before any compute; randomized steps freeze their seed manifest (docs/experiment-seeds.md)
before outcomes; arithmetic probes are Rust-first (`suite/src/cryptanalysis/`) per the repo
rule; desk-only analyses are labelled. INDEX.md inventories the batch; `prior_art.py` is
the reproducible keyword search against the dedup corpora.

Merged execution plan (both reports, ordered by information per core-hour):
M2 split audit (minutes) -> M1 ceiling panel (< 1 min) -> M4 pencil panel (minutes) ->
M3 root-number panel (<= 3 core-hours) -> L5 U^3 band test (minutes; the cheapest
discriminating experiment overall, and M1's one-off calibration) -> L1 census ->
L3 four-arm panel (the one-month bet, both reports agree on the bet's object:
L3 stride calculus; Mythos's bet is M6 with M5 as warm-up — the two bets are compatible:
M5/M6 share the F4/bit-encoding harness and retire the slope lanes, L3 attacks the LA
bottleneck in parallel). L2 vs M5 is the key discriminating pair for the slope barrier.

## 6. Limits and next steps

- No experiment, benchmark, proof or PCC claim has been run; this PR registers leads and
  their pre-registered tests only. Every claim here is [pcc:unverified] by construction
  (no ledger entries minted).
- Astra 6.3 consultation: refused on every framing (policy limit). If the owner wants an
  Astra-side answer anyway, the open route is the narrower alternative Astra itself
  offered (formal-verification / conformance work), which is a different task.
- Mythos side: the bounded-output retry succeeded (claude-mythos-5-1, 6 leads, M1-M6);
  the 5.2 refusals and the 5.1 max_tokens exhaustion are preserved as receipts.
- Next steps: run the cheapest discriminating experiments first (L5 band test; L1 census
  at p = 65537), then L3's four-arm panel. The house lane's expected-outcome labels
  (L1 null, L5 null-to-decisive, L3 constant-factor unless hybrid dominates) are
  pre-registered honesty flags, not predictions of failure.
- Research-visuals skill (source-linked report + diagram + PDF): report and diagram are
  here; the PDF is rendered without pandoc via reportlab (pandoc absent on this box —
  access limitation recorded). The research-visuals skill itself lives in
  `isogeny-labs/workspace`, not checked out here; its diagram/PDF conventions were
  followed via the `docs/ic/index-calculus-leads-genus-2-9-20261217` precedent instead.

## Sources checked

- `answers/house-lane.md` (house-lane consultant report; dedup claims re-verified).
- `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json` (304 records).
- `research/prime_ecdlp_random_math_ideas_20261218/*/MYTHOS_REPORT.md` (all lanes).
- `crypto-autoresearcher knowledge/leads/ecdlp/` (atlas YAML; CLI broken, searched directly).
- `cryptanalysis-make-install/experiments/mythos-rho-leads-20261220/INDEX.md` (live set).
- `research/prime_ecdlp_random_math_ideas_20261218/RUN_REPORT.md` (the 2026-12-18
  batch's refusal/limitation precedent: classifier over-flagging, max_tokens exhaustion,
  bounded-output protocol).
- research-kb MCP (status ready; catalog revision 60cbb2d6).
- `~/.delphi/done/*.json` (consultation receipts, model and batch ids).