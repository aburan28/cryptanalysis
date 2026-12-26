#set page(paper: "a4", margin: 1.9cm)
#set text(size: 9.3pt, lang: "en")
#set par(leading: 0.62em)
#show heading: it => block(above: 0.9em, below: 0.5em, it)

= Leads from Doran–Jones–Pichon–Pharabod–Thompson, arXiv:2611.41585

*Source.* C. F. Doran, J. M. Jones, E. Pichon-Pharabod, A. Thompson,
\*Computational Tools for Families of Elliptic Surfaces: Néron–Severi and Mirror
Symmetry\*, arXiv:2611.41585v1 \[math.AG\], 30 Nov 2026. Read in full (complete
text supplied to the working session on 2026-12-09). Section and proposition
references below are to that paper. The paper's SageMath worksheets are at
\[PP26\], Zenodo, doi:10.5281/zenodo.24372948.

*What this is.* A desk evaluation and lead-integration note written against
the paper and against what this lab has already measured or closed. It makes no
claim: every number quoted from the paper is the paper's own, every number
quoted from this lab is cited by path, and nothing here was run. Standing of
every locally-added statement below is `[pcc:unverified]`. The paper's own
results are attributed to it and were not re-verified here. The next step for
each lead is a frozen protocol and Rust instrumentation under
`suite/src/cryptanalysis/` (AGENTS.md, "Rust first"); no lead below authorizes
a speedup, exponent, or scoreboard claim.

*Why this paper, for prime-field IC.* The paper contains no ECDLP content, no
finite-field results, and no speedup. Its value to this lab is as (i) a
certification methodology for lattice identities in families, (ii) explicit
families of elliptic surfaces with certified Mordell–Weil/Néron–Severi data,
and (iii) a certified monodromy toolchain — each mapped below onto open
obligations in the prime-field index-calculus record, with the missing bridges
named. This is the same posture as
`crypto:research/notes/ecdlp-general/RESEARCH_LATTICE_ECDLP_ROUTES.md`
("direction assessment … declines to open a campaign").

*Knowledge base.* `research-kb` was queried this session (queries and source
ids in §6). *Lead atlas.* `tools/lead_atlas.py` is not executable from a
sparse clone of `crypto-autoresearcher` on this host: the checked-out file (and
`knowledge/leads/ecdlp/README.md`, `ic-prime/*.yaml`) are corrupt binary blobs
(magic `VLT1`), so `--match` could not run. Atlas entries were matched by
reading their KB-indexed copies instead (source ids in §6). The atlas itself is
untouched; the tooling failure is recorded here so the next session does not
repeat the clone attempt blindly.

== 1. What the paper provides (as cited)

1. *Certified Néron–Severi lattices for very general family members.*
   - Prop 2.3: for a family satisfying Assumption 2.1 (holomorphic Weierstrass
     coefficients, a rational-coefficient member, unramified singular-fibre-type
     loci), if the Mordell–Weil group is torsion for very general members then
     `NS(Y_t)` equals the saturation of the trivial lattice
     `Trv = H_π ⊕ R_π` in `H²(Y_t; Z)`.
   - Prop 2.6: with a rank sandwich `ρ_min ≤ rank NS(Y_t) ≤ ρ_max`, the gap
     condition `ρ_min + ρ_max < rank H² + rank Trv`, and an irreducible
     monodromy subrepresentation `V ⊂ Trv^⊥ ⊗ Q` of dimension
     `rank H² − ρ_min`, the candidate kernel is forced: `V = NS^⊥ ⊗ Q` and
     `NS = V^⊥ ∩ H²`, so `rank NS = ρ_min`. The certification is a dimension
     count plus irreducibility — no enumeration of candidate lattices.
   - Prop 2.8: the same forcing restricted to subfamilies, enabling an
     inductive approach as the Mordell–Weil rank jumps by 1 per step. For K3
     (`rank H² = 22`, `rank NS ≤ 20`) this needs no upper bound at all when the
     expected MW rank of the starting family is 1 and each jump is 1 (§2.2).
2. *Certified numerics with exact algebraic closure.* The tardigrade
   Feynman-integral K3 family (§2.4) is certified to Picard rank exactly 11:
   a lower bound from 11 explicit algebraic classes (hyperplane section, six
   exceptional curves, three conic components, one extra `I₂` component), an
   upper bound from the certified precision of a period-map rank computation
   (`n = 11`, \[PP25, §3.3\]), and the lattice itself pinned as `V^⊥ ∩ H²` from
   an 11-dimensional irreducible piece of the 13-dimensional monodromy
   representation on `Trv^⊥` (Trv rank 9 from the second fibration `2I₄ + I₂`).
   When the Picard–Fuchs system was too large to integrate with
   state-of-the-art software, monodromy was certified by the braid route
   (\[DW06, DK23\]; braids certifiably computed by the Rust implementation of
   \[GL26\]). Example 2.12 does the certified-integration route
   (Picard–Fuchs via \[Kou10\], integration with certified precision bounds via
   \[Mez16\], paths via \[LPPV23, §3.5.3\]) for the `D8D8⟨−4⟩` family.
3. *Explicit families with certified structure data.* Tables A.1–A.3:
   Weierstrass families for elliptic fibrations on M-, M1- (`H⊕E₈²⊕A₁`), and
   M2- (`H⊕E₈²⊕⟨−4⟩`)-quasipolarized K3 surfaces, each row giving singular
   fibre types, `a_t(u)`, `b_t(u)`, a rational Q-point, and the Mordell–Weil
   group of a very general member (e.g. `E8E8A1`: `2II* I₂ 2I₁`, MW trivial;
   `A17`: `I₁₈ 6I₁`, MW `Z/3`; `D16⟨−4⟩`: `I*₁₂ 6I₁`, MW `Z × Z/2`; `D17`:
   `I*₁₃ 5I₁`, MW `Z`). Enhancement loci are explicit (Eq. (2) for the M2
   cases; `t₁³ = (t₂ ± 1)²` for the M1 cases, §2.3/Example 2.11).
4. *Mirror symmetry, verified.* Classification of very general Tyurin
   degenerations for `⟨2⟩`-, `⟨4⟩`-, and H-polarized K3 surfaces (Prop 3.20,
   with wall-and-chamber analysis of effective lifted polarizations), and the
   first explicit verification of \[GT24, Conjecture 5.10\] in the literature
   (Thm 3.22 = Thm 1.1), by matching splitting data (Table B.1) against
   degeneration data (Table B.2) with brute-force isometry searches between
   the explicit negative-definite sublattices. Coupling-group corollaries
   3.24–3.26 (Q depends on the birational model/splitting loop; `MW → Q(Γ)`
   surjective without rank equality; torsion-vs-torsion can still differ).

== 2. Where this lab already stands (the record this note maps onto)

- *Prime-field IC status.* No candidate has beaten rho. Cold one-target
  anchor-compressed pair-graph (24×24): median ratio 2.40 to same-point Brent
  rho at 31 bits, 0/20 below 1; best base changes with field size in the
  34-bit panel; all ratios \> 1
  (`crypto:research/prime_field_leads_20261207/README.md`). The ecdb IC
  leaderboard states in its own caution: "Below 1 would be faster than rho; no
  row of tables A–C is" (family B prime regime toy ratios 5.5–8.3 on the
  10–20-bit ladder). Negative-results package with the GL dimension obstruction
  (`ord_n(p) ≤ d` for associative bilinear laws) at
  `crypto:research/prime_field_ic_lab_20261205/` (`README.md`,
  `GL_OBSTRUCTION.md`); the 2026 subexponential literature claims (Akshima et
  al. v1.0 2 Dec 2026; Liu–Zhang–Ren ePrint 2026/3020) rest on hashed factor
  bases + BTN tensor networks with crossover "far beyond" deployed curves
  (`SUBEXP_STATUS.md`).
- *Closures that stand* (`crypto:research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_LEADS_20261031.md` §5):
  C1 (the torsion copy of `E(F_p)` in every good lift; splitting argument),
  C2 (CM-panel volcano solve costs, null), C3 (self-reducibility ceiling on
  heavy-tail mechanisms), C4 (interval predicate pseudo-generic: additive
  energy ratio 0.993–1.013 against a negation-closed random null), C5 (special
  prime shapes); L2a slopes (e ≈ 1.97 group MITM, 2.19 S₄ root finding at
  m = 3; threshold to beat rho is e \< 0.5, "does not reopen"); L2b
  (`d_reg` trajectory null, maximal degree N + 8); L1 (two conditional lower
  bounds with four named gaps).
- \*\*Surface leads (atlas, family `ic-prime`).\*\*
  `LEAD-ICP-xedni-function-field-sections` — MW sections of rational elliptic
  surfaces over `F_p(t)` as a relation source; *open\_next\_step*; best
  measured `P_lift ~ p^(−3/2)` exactly (α = 3) against a needed decay slower
  than `p^(−1/2)`, and `max|coeff| = 1` at p ∈ {7, 13, 19, 31} across four
  families, recorded as a \*forced value\* (KB source
  `18b2daced88bd39fa73dad115aae2da4`).
  `LEAD-ICP-char0-lifting-xedni-smoothness` — *open\_next\_step* (KB source
  `93777f878ea9578e31b951b83b110fb7`). `LEAD-ICP-lattice-ic-relation-construction`
  — *open\_blocked* (KB source `131da8c82641e5d9dd066c865972d3f6`).
  `LEAD-ICP-extension-field-embedding` — *open\_next\_step* (KB source
  `a72c3e22133bbec0e82a5f9c3cc5b59e`).
- *XEDN hypotheses.* H-XEDN-906489 (KB source
  `ede4715f06d05ee8ae3d58e9c0a531ec`): scope is rational elliptic surfaces
  `y² = x³ + a(t)x + b(t)` over `F_p(t)`, deg a ≤ 4, deg b ≤ 6, squarefree
  discriminant, p ∈ {7, 13, 19, 31}; free-x integral sections; the E₈ MW root
  dichotomy; the `max|coeff|` constancy is "a consequence of root-system
  algebra and carries no information about p"; claim tier toy, no attack.
  H-XEDN-2945b2 (KB source `352511be1b0d9f15f04461f046c15c2e`): fibre-point
  M/N distribution tests on good fibres `E_{t₀}(F_p)` with a matched uniformly
  random point set as null arm and index calculus over `F_p^*` as the
  sanity arm.
- *Open certification obligation.* `crypto:research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md`:
  obligation 3, "Mordell–Weil packing data for the selected lifts: finite
  generation, positive-definite height, separation, torsion fibres" — marked
  *open interface*. The Xedni-calculus literature side was skeptically
  Lean-audited at `crypto:research/jksst_xedni_audit_20261101/` ("conditional
  theorem repaired, several overbroad inferences refuted, algorithm-specific
  bridges still open").
- *Semaev monodromy context.* The KB-indexed summary of \*Conservation and
  Specialization in Semaev-Based Index Calculus over Prime Fields\*
  (research-pdfs `SUMMARIES/RPAPER-semaev-conservation-specialization.md`,
  KB source `7b2082ae27957440496e5ff7e2ed48ca`) records: the splitting field is
  identified with the function field of `E^{m−1}/⟨−1⟩`, "making geometric and
  arithmetic monodromy coincide", and an exact factorization law over finite
  fields is derived. `KN-OPEN-001` (KB source
  `74bfb956f9327db4c81e8101a562da49`) records that no subexponential method is
  known over prime fields.

== 3. Leads

Each lead: what the paper adds, what already exists here, the missing bridge
(the obstruction, named), and the next discriminating step with acceptance
criteria. Nothing below is measured; every step is a proposal.

=== S1. Certified lattice forcing as a certification engine for open lattice obligations

- *Mechanism (the paper's, Prop 2.6/2.8 abstracted).* To certify
  `K = L` for a candidate invariant lattice `K` inside a lattice `L` with a
  group action: (a) lower-bound `rank K` by explicit witnesses; (b) upper-bound
  `rank K` by a certified numerical computation (period rank, here); (c) exhibit
  an irreducible subrepresentation `V` of the complement's action with
  `dim V = rank L − rank_min`; (d) a dimension count forces `K` to meet `V`
  nontrivially, irreducibility + invariance force `V ⊆ K`, and the sandwich
  forces `V = K`. The numerical candidate is never trusted alone; symmetry
  finishes the proof.
- *What this lab has in the same shape.* Three open obligations are exactly
  "certify this lattice/rank" problems:
  1. lifting obligation 3 (`crypto:research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md`):
     separation and torsion-fibre parts of the MW packing data for selected
     lifts are certified-lattice statements about specialized section lattices;
  2. the XEDN forced-value-vs-information distinction: H-XEDN-906489 shows a
     measured statistic (`max|coeff| = 1`) is \*algebraically forced\* by the
     E₈ root system; the paper's method is a template for stating, per
     statistic, whether it is forced by representation theory or carries
     arithmetic information, and Prop 2.3 is a certified saturation theorem
     ("NS = saturation of Trv") in the torsion case;
  3. certified relation-matrix rank in the IC pipeline (`LAbw`/`LAgauss`
     stages): rank claims currently rest on exact linear algebra over `F_p`
     (already certified by construction) — the forcing pattern would matter
     only where a \*numerical\* candidate plus a symmetry argument could replace
     exhaustive work at scale.
- *Honest instantiation analysis.* For a single generic prime-field instance
  there is no large symmetry to force with: negation gives `Z/2`, special-j
  automorphism groups give at most order 12 (`LEAD-ICP-xline-symmetry-special-j`,
  KB), and C4's pseudo-genericity result plus the GL obstruction both point
  the same way — genericity kills the symmetry hypothesis. The forcing pattern
  therefore only applies where a \*family\* or an explicitly computable finite
  group acts: the natural candidates are (i) XEDN-type section lattices, where
  the Weyl group of the realised E₈ root subsystem acts on the MW lattice and
  section coordinates are explicit integer polynomials, so invariance under the
  (computed) Weyl/orbit action is checkable linear algebra rather than
  monodromy; (ii) the paper's own setting (monodromy of a family over C).
  At XEDN toy scale the enumeration is already exhaustive (EXP-XEDN-005/007),
  so forcing buys nothing there; it would matter only at a scale where
  enumeration is infeasible and a numerical candidate + rank sandwich exists —
  which no current lead has yet. \*\*This is the lead's main obstruction: the
  forcing methodology is real, but no open obligation in this lab currently
  has the three-sided shape (numerical candidate + rank sandwich + large
  invariant group) it needs.\*\* It becomes live if the lifting program grows a
  non-toy instance with a certified numerical rank bound.
- *Next step (proof obligation, Lean-first).* State the abstract forcing
  lemma (invariant subspace meeting an irreducible submodule ⇒ containment;
  dimension count ⇒ equality) as a Lean 4 theorem with the paper's Prop 2.6 as
  the instantiation, following the `crypto:research/jksst_xedni_audit_20261101/lean/`
  pattern. The lemma is elementary module/representation theory, feasible per
  the standing Lean instruction; this note states it only as an obligation and
  proves nothing new. Acceptance: `#print axioms` clean, hypotheses matching
  Prop 2.6 exactly, and one instantiation against an existing lab claim (if
  none matches, record that — it is the obstruction above, confirmed).

=== S2. Certified torsion-MW families as structured null arms and certified fibre configurations

- *Mechanism.* Reduce the paper's Table A.1/A.2 families at their Q-points
  modulo good primes p. Assumption 2.1(3) (unramified singular-fibre-type
  covers) becomes, over Q, an explicit condition on p (p not dividing the
  relevant discriminants/resultants of `a_t(u)`, `b_t(u)`, `4a_t³ + 27b_t²`),
  and it is computable. Where it holds, the reduced surface over `F_p` has the
  certified Kodaira fibre configuration, and the certified MW group of a very
  general member (trivial for `E8E8`/`E8E8A1`; `Z/2`, `Z/3` for others) gives
  certified torsion sections. Candidate families for a first pass: `E8E8A1`
  (`2II* I₂ 2I₁`, MW trivial — the cleanest Prop 2.3 case), `D16A1`
  (`I*₁₂ I₂ 4I₁`, MW `Z/2`), `E7D10` (`III* I*₆ 3I₁`, MW `Z/2`); Q-points are
  in the table rows.
- *What this lab has in the same shape.* H-XEDN-2945b2 asks for matched null
  arms for fibre-point distribution tests on `E_{t₀}(F_p)`; C4 closed the
  interval-predicate route at the level of the predicate (additive energy
  pseudo-generic). A family reduction supplies points on fibres with
  \*certified provenance\* (specializations of certified sections/torsion),
  i.e. a structured arm that is neither uniformly random nor adversarial —
  exactly what a distribution test needs to discriminate "section
  specialization signal" from "generic point behaviour". The certified fibre
  configurations also give controlled curve diversity (known torsion, known
  singular-reduction loci) for the prime IC ladder, complementing the CM j=0
  generator used in `crypto:research/prime_field_ic_lab_20261205/src/main.rs`.
- *Missing bridges (named, not hidden).*
  1. The paper certifies over C (periods, complex monodromy). Transferring
     certification to `F_p` needs specialization lemmas: injectivity of the
     NS/MW specialization map at good reduction of the surface, and preservation
     of torsion order. These are standard in the literature but are \*not stated
     or proved in the paper for this reduction\*, and must be checked per family
     before any "certified over F\_p" wording is used. Until then the reduced
     objects are "family reductions with certified-over-C structure data",
     strictly weaker.
  2. Scope mismatch: the paper's tables are elliptic *K3* fibrations; the
     XEDN scope is *rational* elliptic surfaces over `F_p(t)`. The K3-specific
     numerics of Prop 2.6/2.8 (§2.2: `rank H² = 22`, `rank NS ≤ 20`, the
     inductive rank-jump argument) do *not* carry over (a rational elliptic
     surface has `rank H² = 10`). The methodology transfers; the constants do
     not. Any forcing claim at XEDN scope needs its own bounds.
  3. The base coordinate of the paper's fibration (`u`) plays the role of the
     XEDN parameter (`t`); the paper's family parameter (`t`) plays the role of
     the XEDN coefficient pair `(a, b)`. Mixing these up invalidates every
     statement; the protocol must fix the dictionary in writing first.
- *Next step (frozen protocol, toy scale, Rust first).* Pick two families
  (one trivial-MW, one `Z/2`); compute the good-prime condition for p ≤ 2³¹
  (Rust, `suite/src/cryptanalysis/`); verify the fibre configuration survives
  reduction by factoring the reduced discriminant over `F_p(u)` and reading
  Kodaira symbols (Sage via the checked launcher for this auxiliary check
  only); specialize sections at several good fibre points; compare the
  resulting `E_{t₀}(F_p)` point statistics against (a) the matched uniform
  random null and (b) the interval base of C4, with stated error bars; report
  at claim tier toy with no attack wording. Acceptance: certified fibre-type
  match on both families, a written specialization-dictionary section, and a
  distribution table with null controls; a null result (statistics match the
  random arm) is a valid outcome that closes the "section-specialization
  signal" question at toy scale and feeds back into
  `LEAD-ICP-xedni-function-field-sections`.

=== S3. Certified monodromy toolchain for Semaev-family factorization laws

- *Mechanism.* The paper demonstrates certified monodromy of a family at a
  scale where Picard–Fuchs integration was infeasible with current software:
  braid-group certification (\[GL26\], Rust; \[DW06, DK23\]) yielding a certified
  13-dimensional representation on `Trv^⊥` (§2.4), and the complementary
  certified-integration route (PF via \[Kou10\], integration with certified
  precision via \[Mez16\], path system via \[LPPV23, §3.5.3\]; Example 2.12).
- *What this lab has in the same shape.* The semaev
  conservation/specialization record (KB source `7b2082ae27957440496e5ff7e2ed48ca`)
  derives an exact factorization law over finite fields from a geometric =
  arithmetic monodromy coincidence; L2b measured `d_reg` trajectories of
  constrained prime-field Semaev systems (null confirmed). Certification of
  factorization/Galois claims behind such laws currently rests on algebraic
  derivation; certified monodromy computation of the underlying families is the
  same tool class the paper demonstrates. ecdb already stores Semaev `S₂`,
  `S₃` polynomials (`ecdb_polynomials`), so the family side is catalogued.
- *Missing bridge.* The paper's machinery targets families of \*elliptic
  surfaces\* (PF equations of elliptic fibrations, braid monodromy of fibre
  configurations). Summation-polynomial/Weil-restriction families are different
  varieties with much less studied monodromy; whether the GL26 braid
  certification applies to them is an open feasibility question, not a
  transfer. Do not assume it.
- *Next step (feasibility check before any commitment).* Desk pass: for one
  concrete family behind a published factorization law (the RPAPER law is the
  candidate), does a Picard–Fuchs system exist in the literature or by
  holonomic-function computation (\[Kou10\]-class tools), and does the braid
  route of \[GL26\] have an entry point for non-elliptic-surface families?
  Acceptance: a written yes/no with citations; only a "yes" proceeds to a toy
  certification experiment under a frozen protocol. A "no" closes S3 as a
  transfer failure and is recorded as such.

=== S4. Structured test-curve fixtures with certified group data

- *Mechanism.* The Table A.1–A.3 rows (Weierstrass parameters + Q-points +
  MW + fibre types) are a source of explicit curve families whose reductions at
  Q-points carry certified structural data (torsion sections, automorphism
  loci, enhancement loci Eq. (2)). Reduced fibres at good `u₀ ∈ F_p` give
  `E/F_p` fixtures with known certified torsion and controlled j/reduction
  behaviour — diversity beyond the CM j=0 generator, for pipeline correctness
  tests (torsion-aware folding, orbit checks, replay fixtures).
- *Limits.* Fixtures only: nothing here changes DLP difficulty, no security
  statement follows, and the same specialization bridges as S2 apply before any
  "certified over F\_p" wording. The Q-point reductions are explicit and cheap
  to verify (point counts, torsion orders, `[r]G = O`), so this lead is
  low-risk and can ride along with S2's protocol as a byproduct rather than
  standing alone.
- *Next step.* Fold into S2's frozen protocol as a fixture-generation step;
  acceptance: each fixture curve shipped as an exact EC1-style field+curve
  record per `experiments/ic-candidate-catalog/curves.yaml` rules, with the
  reduction-verification receipts.

=== S5. (Speculative, flagged) Coupling and splitting invariants as a transfer-loss dictionary

- *Observation.* The paper's coupling groups `Q(L) = L/⟨L₁, L₂⟩` and
  balanced splitting invariants `(e(Y₁) − 12, e(Y₂) − 12)` quantify how a
  global lattice interacts with a splitting; mirror symmetry exchanges Tyurin
  degenerations with fibration splittings (Thm 3.22). ecdb prices DLP transfer
  routes (`ghs_weil_descent`, `cover_descent`, `subgroup_factor`, …) as
  formula estimates. A "coupling"-style invariant for transfer routes — how
  much of the source structure survives a descent/transfer — would be the same
  kind of object.
- *Status.* Speculative. No dictionary exists between the two settings; the
  invariants are not obviously the same kind of thing (lattice polarizations of
  K3 surfaces vs subgroup orders under isogeny/cover maps). Recorded here so
  the analogy is not rediscovered without grounding, and \*\*no experiment is
  proposed\*\* until a precise mapping is written and survives a desk review.
  Per the lattice-routes note's posture, this note declines to open a campaign.

== 4. What the paper does not provide; closures it does not disturb

- No ECDLP content, no finite-field results, no complexity claims about
  discrete logarithms. Nothing in the paper moves any IC/rho ratio, the L2a
  slopes, the GL obstruction, or the SUBEXP\_STATUS picture (Akshima et al. and
  Liu–Zhang–Ren are unrelated constructions).
- *C1 stands untouched*: the paper says nothing about p-adic lifts of ordinary
  curves or torsion copies of `E(F_p)` in lifts. Do not cite this paper as
  bearing on the lifting closure.
- C2–C5, the L1 conditional theorems and their four named gaps, and the
  jksst Xedni audit conclusions are all unaffected.
- The paper's certified Picard rank (tardigrade, 11) is a different kind of
  "certified rank" from an IC relation-matrix rank; conflating them in any
  write-up would be an error.
- The mirror-symmetry verification (Thm 3.22) is noted only as a methodology
  template (conjecture → finite explicit data → brute-force isometry search
  between negative-definite sublattices); it carries no cryptanalytic content.

== 5. Requirement tracking (this note)

#table(
  columns: (auto, auto),
  align: left,
  stroke: 0.4pt + rgb("#9ca3af"),
  inset: 5pt,
  [*Requirement*], [*Status*],
  [Integrate the paper's ideas for ECDLP IC over prime fields], [Done as desk evaluation §3 (S1–S5); no experiments run, as scoped],
  [Check what was already tried (lead atlas)], [Done via KB copies; `lead_atlas.py` corrupt on this host (recorded above)],
  [Knowledge base first], [Done; queries and source ids in §6],
  [Conductor claim before edits], [Done (T-74, fencing epoch 1, scopes claimed)],
  [ACTIVE.md line + draft PR first], [Done (PR \#2546, line in `docs/ACTIVE.md`)],
  [Research-visuals deliverables (report + diagram + PDF)], [Report here; diagram `mapping.svg`; PDF `REPORT.pdf`; the skill itself is not loadable in this runtime — its stated deliverables followed as documented in `crypto:research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_LEADS_20261031.md` §4],
  [pcc claims], [None minted (no result claimed); all local statements `[pcc:unverified]`],
  [Lean], [No new theorem proved here; S1 names the abstract forcing lemma as the first proof obligation],
)

== 6. Sources checked

*Paper.* arXiv:2611.41585v1, full text read in session (§§1–3, App. A–B
referenced by section/proposition/table as cited above).

*research-kb queries (2026-12-09):* "Neron-Severi elliptic surface";
"Mordell-Weil lattice index calculus"; "mirror symmetry K3 degeneration";
"monodromy irreducible certified lattice"; "index calculus prime field";
"lead atlas ecdlp"; "LEAD-ICP-xedni-function-field-sections";
"squarefree mordell weil collisions"; "function field mirror ic-prime";
"XEDN surface fiber F\_p sections". Hits read (source ids):
`18b2daced88bd39fa73dad115aae2da4` (LEAD-ICP-xedni-function-field-sections),
`93777f878ea9578e31b951b83b110fb7` (LEAD-ICP-char0-lifting-xedni-smoothness),
`131da8c82641e5d9dd066c865972d3f6` (LEAD-ICP-lattice-ic-relation-construction),
`a72c3e22133bbec0e82a5f9c3cc5b59e` (LEAD-ICP-extension-field-embedding),
`816d3ba914e4ed297bedc9f73568f8bc` (LEAD-ICP-xline-symmetry-special-j),
`ede4715f06d05ee8ae3d58e9c0a531ec` (H-XEDN-906489),
`352511be1b0d9f15f04461f046c15c2e` (H-XEDN-2945b2),
`7b2082ae27957440496e5ff7e2ed48ca` (RPAPER semaev conservation/specialization),
`74bfb956f9327db4c81e8101a562da49` (KN-OPEN-001),
`b8a0363e69a4818c7367109a291154b3` (RESEARCH\_PRIME\_FIELD\_LEADS\_20261031),
`6cf4fb0f198fdfd45f225136a54beb74` (RESEARCH\_ALGEBRAIC\_IC\_LOWER\_BOUND),
`bc450fb7502156de0c9a8372f291c3f6` (RESEARCH\_LATTICE\_ECDLP\_ROUTES),
`001ce72910bb6f8d30c08150d89719f5` (atlas README). The paper itself is not in
the KB index as of this session (searched; no hit for the title or authors).
`LEAD-ICP-squarefree-mordell-weil-collisions` and `LEAD-ICP-function-field-mirror`
exist in the atlas directory listing but their KB excerpts could not be
retrieved with the queries used; not cited here.

*Repository records read (paths):*
`crypto:research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_LEADS_20261031.md`
(§§1–6), `crypto:research/notes/ecdlp-general/RESEARCH_LATTICE_ECDLP_ROUTES.md`
(TL;DR), `crypto:research/prime_field_ic_lab_20261205/{README,GL_OBSTRUCTION,SUBEXP_STATUS}.md`,
`crypto:research/prime_field_leads_20261207/README.md`,
`crypto:research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md`
(obligation 3), `crypto:research/jksst_xedni_audit_20261101/README.md`,
`cryptanalysis:research/fppr2012-leads-20261206/README.md` (pattern),
`cryptanalysis:research/ecdlp_surfaces_n83_20261012/PROTOCOL.md` (surface-lane
context).

*ecdb.* Schema and IC leaderboard queried this session (families A/B/C;
leaderboard caution quoted in §2); `ecdb_transfers` route kinds listed for S5;
no ecdb curve is cited as evidence by this note.

== 7. Visuals

`mapping.svg` (editable) and `REPORT.pdf` map the paper's five contributions
onto this lab's records with the named bridges as edge labels; dashed edges are
the speculative S5 mapping. Generated 2026-12-09 by `make_visuals.py` in this
directory (matplotlib; no typst/pandoc on this host — recorded per the
retain-reports rule). The diagram shows derivations and mappings only; it
encodes no measurement.


#pagebreak()
= Mapping diagram

#image("mapping.svg", width: 100%)
