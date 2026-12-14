# Prior-art check record

**Atlas snapshot:** `/Volumes/SSD990-2/crypto-autoresearcher-gluing-leads-20261213`
(commit `7c4f0fd480`). Tool: `python3 tools/lead_atlas.py --match "<query>"`.
The shared `research-kb` executable/catalog was unavailable in this session;
matching uses the local atlas snapshot and repository records.

## Matched queries and nearest rows

```
=== Amadori random factor base one relation
   17  LEAD-ICP-isogeny-transported-relation-yield  exhausted_at_scale
   14  LEAD-ICB-frobenius-orbit-factor-base         closed_obstructed
   14  LEAD-ICP-split-graph-secant-presentation     open_next_step
   13  LEAD-ICB-factor-base-subspace-choice         exhausted_at_scale
=== APS partitioned summation polynomial single relation
   10  LEAD-ICP-pkm-tower-algebraic-oracle          open_blocked
    9  KR-IC-5a43e5                                 known_result (Semaev summation polynomials)
    8  KR-IC-1fcdbc                                 known_result (char-2 slower)
=== unordered divisor general m squarefree coefficient variables APS
    6  LEAD-EXO-split-jacobian-projection           open_next_step
    5  LEAD-ICP-pkm-tower-algebraic-oracle          open_blocked
    4  LEAD-ICP-shared-coefficient-membership       open_unexamined
=== sumset closed labeled factor base additive energy APS
   15  LEAD-EXO-ksum-conjecture-s5-oracle           exhausted_at_scale
   14  LEAD-EXO-dl-character-sum-pseudorandom       exhausted_at_scale
   12  LEAD-EXO-augmented-oracle-ggm                closed_obstructed
=== fixed anchor target anchored reduced variable APS
    5  LEAD-ICP-hecke-cm-class-point-rank-completion closed_obstructed
    4  LEAD-EXO-torsor-deck-period                  closed_obstructed
=== APS m4 split S3 pair root join
    7  LEAD-ICP-split-graph-secant-presentation     open_next_step
    6  LEAD-EXO-split-jacobian-projection           open_next_step
    6  LEAD-ICB-generic-table-oracle                closed_obstructed
    5  LEAD-ICE-rootfind-pairtable-oracle           open_blocked
=== deterministic interval factor base ECDLP 3020 3145
   12  LEAD-EXO-augmented-oracle-ggm                closed_obstructed
   12  LEAD-ICB-cofactor-projected-ladder-base      open_next_step
   10  LEAD-ICB-frobenius-orbit-factor-base         closed_obstructed
=== explicit index Boolean tensor network APS
   14  LEAD-EXO-holant-decomposition-count-network  closed_dominated
   12  KR-IC-404dfe                                 known_result (D.1 threshold)
   10  KR-IC-f66b30                                 known_result (target amortisation)
    9  LEAD-EXO-hashed-factor-base-tensor-ecdl      exhausted_at_scale
    9  KR-IC-ecebb6                                 known_result (ladder floor)
```

## Relevant existing records and why each lead is a delta

- **APS baseline and extensions (sibling repo):** `crypto:research/aps_extensions_20261026/README.md`
  (E1–E5), `aps_followup_20261028/README.md` (line divisor m=3, early stop,
  membership roots, orbit pruning), `aps_four_leads_20261117/README.md`
  (auxiliary domains, label laws, quotient reduction, pairing selection),
  `aps_partition_structural_20261115`, `aps_production_bridge_20261116`,
  `aps_quartic_cells_20261116`, `aps_quartic_encodings_20261117`,
  `aps_leads_20261105`, `aps_cost_leads_20261106`,
  `aps_measurement_20261029`, `aps_replay_20261029`,
  `aps_independent_replay_20261029`, `aps_export_20261104`,
  `aps_prime_field_exponent_20261117/GOAL.md`,
  `aps_parallel_equal_core_20261124/PROTOCOL.md`,
  `aps-coefficient-generation-20261123/README.md`,
  `problems/aps-single-relation-complete-cost.md`.

  All existing APS work above is bounded correctness, replay, instrument,
  complete-cost protocol, or small-field component work. It does not include
  L2 general `L(mO)` norm-divisor membership, L4 pair-root hash join at
  16–24 bits, L3 additive-closure alias quotient, or L1 anchored target.

- **`LEAD-ICP-pkm-tower-algebraic-oracle`** — PKM tower and APS partitioned
  factor bases in algebraic solving; open_blocked (PKM stopped after m=10) [pcc:unverified].
  The obstruction targets PKM/tower solving-degree growth and missing host
  custody; it does not prove no alternative APS divisor presentation/exact
  join exists. L2/L4 change the presentation/solver, not PKM towers.
- **`LEAD-ICP-algebraic-membership-factor-base`** — exhausted at scale for
  low-degree algebraic membership over `F_p` (subgroups/cosets/Dickson/
  rational-map images). None of L1–L6 proposes a low-degree algebraic locus
  as a factor base; L3 uses additive closure of labeled points and quotients
  its alias span; L5 uses the deterministic interval coverage construction
  from a different paper.
- **`LEAD-ICP-shared-coefficient-membership`** — open_unexamined; about a
  five-point norm `A^2-B^2f=(X-r)U` from `L(6O)` and shared quotient/Graeffe
  circuits for implicit high-degree membership. L2 is a different APS
  presentation (degree-`m` norm polynomial divisor of `F_V` for randomized
  known-labeled points), not a shared coefficient tower; overlap noted
  explicitly for the reviewer.
- **`LEAD-EXO-hashed-factor-base-tensor-ecdl`** — exhausted_at_scale for the
  Bochum/Akshima hashed factor base BTN, with reopen condition for a compact
  charged constructor or a new parameter/representation regime. L6 is
  explicitly a new explicit-index representation test, not a repetition of
  the hashed panel, and expects negative graph-size/admission.
- **`LEAD-ICP-coppersmith-smallroot-semaev`** / **`LEAD-ICP-digit-presentation-solving-degree`**
  / **`LEAD-ICP-xline-symmetry-special-j`** — closed/exhausted for different
  lattice/AP/window/digit/special-j presentations. L2/L4/L1 do not introduce
  those presentations or special-j restrictions.
- **`LEAD-ICP-split-graph-secant-presentation`** (open_next_step) — split-graph
  and Boolean-offset secant presentations for prime-field relation finding;
  different secant presentations, not a random-labeled APS one-relation
  solver. L4 is a direct pair-root join for the APS sum-relation system.
- **`KR-IC-401ebf`** — known heuristic negative for naive Semaev prime-field
  IC, including reports that APS/PKM/KY work only at small parameters and
  McGuire–Mueller's Gröbner-free variant remains slower than rho. This frames
  expectations for L1/L4/L5; it is not a general impossibility theorem.
- **`KR-IC-404dfe`**, **`KR-IC-9278b9`**, **`KR-IC-f66b30`**, **`KR-IC-ecebb6`**
  — BTN/D.1 cost-model/known results; L6 uses them as the stated boundary,
  not as a discount.

## Primary literature status

- APS ePrint 2017/609: full accepted manuscript read (SHA-256
  `65c07751ecd15d64255f928c3a60f905d1ee0c7918765a952e23c337fdfcf9a8`).
- McGuire–Mueller ePrint 2017/1262: abstract, ePrint record and Caen 2018
  slide deck read; full PDF fetch returned 403 (partial-access gap recorded).
- Liu–Zhang–Ren ePrint 2026/3020 and Saroha ePrint 2026/3145: abstract/ePrint
  records read; full proofs not read.
- Akshima et al. ePrint 2026/3187: abstract/ePrint record read; repo lane8
  report records the external theorem and audit boundary.
- Kudo–Yokota CANS 2018: abstract only; full text gap unchanged.

No result here is evidence of literature absence; the atlas match is a
prior-art screen, not proof of novelty.
