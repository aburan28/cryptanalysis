# In-regime coset-typed Semaev yield conservation — Stage-2 reconstruction

**Lead:** `LEAD-ICE-semaev-yield-model-coset-typing`
(`crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-semaev-yield-model-coset-typing.yaml`,
reviewed 2026-11-02). **Contract:** `EXP-SEMBIN-d830d5` / `H-SEMBIN-558848`
(frozen 2026-10-02). **PR:** cryptanalysis #2763. **Date:** 2026-12-13.
**Runtime:** OpenCode. **Status:** [FILLED AFTER RUN]
Every number `[pcc:unverified]`.

## Question

Does additive coset typing of the Semaev factor base (Galbraith–Gebregiyorgis
2014/806 §4.2: `F_i = {P : x(P) ∈ V + v_i}`) conserve its combinatorial gain
as lower complete cost per verified independent relation inside HEUR-YT's
declared regime — or is the gain exchanged into solver degree, Macaulay
growth, or lower relation rank? The frozen criteria: C1 median typed
image-over-cap ≥ 0.9 on ≥2/3 cells; C2 ≥20% complete-cost-per-verified-
independent-relation reduction vs matched untyped with no rank loss; exactly
one O-* label.

## Contract state and why this is a reconstruction

Stage 0-1 are admitted (EV-SEMBIN-36f27d: S0-FREEZE-OK + SMOKE_PASS; the
Stage 0-1 analysis re-derived and verified the cap identity
`2^{mk}·∏_{j=1}^{m−1}(1+j/2^k) = m!·C(2^k+m−1,m)` on all four candidate
cells). Stage 2 ran once (RUN-SEMBIN-a1bd6e, 2026-10-03) and reported
O-IMPEDIMENT: the exhaustive image was measurable on 1 of 2 rescoped cells
under the 2,500,000 domain cap — (36,8,4) was `domain_exceeds_cap`. Decision
DEC-20261003-67bf9d: *refine* — amend the Stage-2 image instrument (raise
cap / sampling estimator / replace cell), then /run Stage 2 only.

The 2.5M cap was a pure-Python speed cap. This run's Rust backend lifts it:
the (36,8,4) transversal domain is enumerated exhaustively in minutes under
hash-partitioned exact distinct-value counting — the image-instrument
refinement, proposed here as the vault amendment.

The frozen runner (`implementation/run.py`), trial plan v2, the October
artifacts and the predecessor's GF(2) closure modules live in the
`crypto-autoresearcher` research vault, whose AES-256-SIV objects are
unreadable on this host (no `KEY` env, no `~/.cavault-key`, no rc export;
invalid AWS profile for the KB-side routes). The frozen spec, the Stage 0-1
analysis, the hypothesis packet, the predecessor spec (arm-D semantics) and
Semaev 2015 are readable via research-kb; under the Rust-first rule the
measurement is re-implemented in Rust per that contract. **This is measured
evidence for this repository, not the official vault package** — the O-*
headline belongs to the Coordinator's review of the vault run, and the
fidelity cross-check against the frozen runner is owed (blocked on the
vault key, like the atlas-row update for the previous lead).

Declared reconstruction choices (frozen before any run, full list in the
module docs): cells (30,7,3) and (36,8,4); seeds {2026091805, 2026091806,
2026091807}; curve A=1, B=1 primary / seeded random B secondary; first
irreducible pentanomial per degree; V = span{1,z,…,z^{k−1}} (the predecessor's
low_degree_polynomial variant); image semantics over resolved points with the
smaller-y Artin–Schreier convention (the predecessor's raw-x-tuple domain is
2^{mk} while the resolved-point domain is ≈2^{m(k−1)} — recorded, and C1 is
scored under both cap readings); relations order-independent (canonical
point-set dedup); 64 random targets + 1 planted target per instance; arms
untyped / additive-coset-typed / degenerate-typed / randomized-typed-null;
cost phases [setup, search, verify, rank] charged here, [solver, extract, LA]
recorded as O-IMPEDIMENT (vault chained-Boolean closure inaccessible).

## Hardware, revisions, commands

- Host: AMD Ryzen Threadripper PRO 9975WX (32 cores reported by the model
  string), runs confined by the `experiments-compute` slice (CPUs 4–31,36–63,
  56 GB cap) via `exp compute`. Kernel `Linux 7.0.0-48-generic`. rustc/cargo
  1.100.1.
- Revision: instrument at commit [FILLED] (worktree
  `~/work/wt-sembin-stage2-20261213`, branch
  `research/sembin-coset-typing-stage2-20261213`).
- Commands:
  - controls: `cd suite && cargo test --release --lib sembin_coset_typing`
  - measurement: `cargo run --release --example sembin_coset_typing_measure`
    (primary B=1) / `… -- --b-random` (secondary B)
  - irreducible polynomials found by the module's deterministic scan and
    recorded in the JSON.

## Cap identity (re-verified in this run)

[FILLED — the module re-verifies 2^k·∏(2^k+j) = m!·C(2^k+m−1,m) in integer
arithmetic per cell; Stage 0-1 verified the same identity on the same cells.]

## Measurements

[FILLED AFTER RUN — per cell × seed × arm: domain size, image size, both cap
readings and ratios, verified relations per target (random and planted),
independent rank, phase costs; degenerate and planted controls; held-out
split.]

## Controls

- Degenerate-typing control: the degenerate arm (m copies of V, transversal
  enumeration) must reproduce the untyped arm's (multiset enumeration)
  verified relation counts per target exactly — two different enumeration
  paths agreeing order-independently. [FILLED]
- Planted control: the planted target must verify ≥1 relation in the planting
  arm. [FILLED]
- Independent group-law verifier: every counted relation is re-summed with
  the opposite association order plus curve-membership checks before it is
  counted. [FILLED]
- Unit controls: cap identity on frozen + small cells; irreducibility test on
  known polynomials; resolve convention; subspace closure; coset distinctness;
  small-cell image vs brute-force recount; GF(2) rank vs hand computation.
  **10/10 pass** (release, 2026-12-14):
  `cargo test --release --lib sembin_coset_typing` —
  `test result: ok. 10 passed; 0 failed`. Two implementation bugs were found
  and fixed by these controls before any measurement: the bit-vector GCD used
  an off-by-one shift (Euclidean loop could not terminate), and the
  pentanomial scan excluded the constant term — impossible for an irreducible
  polynomial of degree ≥ 2, so the scan could never return one.

## Interpretation and limits

[FILLED AFTER RUN — C1/C2 status under the declared readings; the
domain-convention caveat; the solver/extract/LA impediment; what the vault
cross-check would settle.]

## Next action

[FILLED]
