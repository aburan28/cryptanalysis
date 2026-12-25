# Research notes: Cheon dependency-screen prime-set study

Date: 2026-12-15. Thread: `prime_field_relation_next_20261211` (lane 9a
cost-polish successor), cryptanalysis repo, conductor T-855/T-860
(records closed; the progress endpoint works, only the attach path 500s),
branch `research/cheon-screen-set-20261215`.

## Lead and provenance

The certification-screen study (`CHEON-CERT-SCREEN-20261215`, PR #2953)
closed P4 with an exact mechanism: the frozen dependency screen passes a
cell at the first prime that finds a relation-box witness (or when
reduction is bad), so rejection requires *every* prime in the set to
have good reduction and no witness. The P4 data showed the third prime
1019 turning 20/24/12/0 would-be rejections into passes at p=43/101/103/107.

Two theorems of the frozen `screen_cell` logic follow, and they are the
lead of this study:

1. **Subset monotonicity.** For `S ⊆ T`: rejection by `T` requires good
   reduction and no witness at every prime of `T`, hence also at every
   prime of `S`; so `rejections(S) ⊇ rejections(T)` — a smaller set
   rejects at least as many cells.
2. **Losslessness for any set.** A cell with a rational relation `(a,b)`
   in the box passes every set: at each prime, either reduction is bad
   (pass unconditionally) or the relation reduces to a witness in the
   screen's box convention (`b != 0`, `gcd(a,|b|)=1`).

So the P4 direction was backwards, and the REPORT named the fix: a
*single* dependency prime maximizes rejections among all sets containing
that prime. This study freezes that experiment: arms A (frozen pair
{1009,1013}, continuity control), D ({1009}), E ({1013} — the
data-driven choice between singletons is measured, not assumed), and F
({1009} + the certification screen at 1009, the full cost-polish stack).
Targets on A and F.

P2 is theorem-backed (subset monotonicity is a proof about the frozen
screen logic, not an empirical bet); a violation would be an
implementation bug, never a mathematical result. P3/P4 measure the tail
consequence.

Knowledge-base prior art checked (research-kb, 2026-12-15, snapshot
2026-11-20 — predates the whole Cheon thread): negative-form queries
("screen not lossless prime set rejection", "Mazur torsion certification
mod prime", "rational tail fixed cost skip certification") return no
prior art on screen prime-set selection, Mazur-mod-prime certification or
certification-cost skipping; hits are unrelated (SAT engines, CNF,
ML-KEM). The lead-atlas matcher is VLT1 ciphertext in this checkout and
not runnable (disclosed, as in every predecessor study).

## Design

Corpus: the frozen tail-screen panel (p=31/43 dev controls, p=59..109
held-out), bound 8, cell domain carried over unchanged. All four arms
run the full selector pipeline on identical inputs; the only difference
is the dependency-screen prime set (and, for F, the merged
certification screen behind it).

Implementation: the driver composes the existing frozen instruments —
`evaluate_cell_selector` with each prime set (arms A/D/E) and
`evaluate_cell_cert_screen` with the singleton set (arm F, whose
dev-phase rational re-certification control carries over). No change to
the screen or certification code is needed; the study is a composition
of merged, byte-regressed instruments, and the frozen-panel regressions
pin the underlying paths.

Predictions (frozen): P1 continuity + losslessness, P2 subset
monotonicity (theorem-backed), P3 tail reduction per arm, P4 the stack
beats the frozen pair wherever there is screen activity, P5 target
equality.

## Expected economics (design-time estimate, not a prediction)

From the certification-screen run, the dependency screen rejected 116/208
(p=43), 144/242 (p=101), 38/86 (p=103), 26/50 (p=107) cells with the
frozen pair. The singleton {1009} should reject at least those counts
(P2) — the extra rejections are exactly the cells the second prime
1013 passed. Each rejected cell saves its certification (~100 charged
rational ops, measured exactly) plus its dependency search. Arm F adds
the certification screen behind the singleton: its firing rate was
95.7-100% on the pair's survivor set; the singleton's survivor set is a
subset, so the firing count should be at or below the pair's, and the
combined tail cut should stack (singleton rejections first, then
certification skips). The p=101 skip count (4 bad-reduction cells at
ell_c=1009) may shift slightly if the singleton's survivor set changes,
but the skip mechanism is per-cell and unchanged.

## Open questions

- Does arm E ({1013}) reject at least as much as arm A everywhere
  (P2's second half), or does 1013's witness pattern make the singleton
  comparison interesting?
- Do the singleton tails stack strictly with the certification screen on
  every active prime (P4)?
- Is the measured cost model (100 rational ops per certified cell) stable
  under the changed survivor sets?

## Sources checked

- research-kb `search_knowledge` 2026-12-15 (three negative-form
  queries): no prior art on screen prime-set selection; snapshot predates
  the Cheon thread (last refresh 2026-11-20).
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed).
- Frozen predecessor evidence (read-only): `cheon_tail_screen_20261214/
  results.json` (SHA-256 `186a3c97...75ed`), `cheon_cert_screen_20261215/
  REPORT.md` (P4 mechanism), widening-regime REPORT.
