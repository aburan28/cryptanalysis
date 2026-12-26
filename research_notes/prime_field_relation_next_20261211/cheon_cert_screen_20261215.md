# Research notes: Cheon certification screen (mod-prime Mazur + third prime)

Date: 2026-12-15. Thread: `prime_field_relation_next_20261211` (lane 9a
successor), cryptanalysis repo, conductor T-855/T-860 (attach path
internal 500 throughout; records closed), branch
`research/cheon-cert-screen-20261215`.

## Lead and provenance

The merged cost line left two named successors (tail-screen REPORT
section 5 and the widening-regime REPORT): a uniform rejection cut
(the frozen two-prime screen missed 50% at p=103) and cheaper
pre-certification screening (the named "height-ratio screening before
certification"). The height-ratio idea needs error-term bounds (the
naive height is only approximately quadratic under multiplication);
this study supersedes it with an **exact** screen of the same goal: the
Mazur torsion orders checked in `E(F_ell)`.

The soundness argument is two lines and exact: reduction modulo a good
prime is a group homomorphism on the integer lift points, so a rational
torsion point of order `n` reduces to a point of order dividing `n`.
Mazur's finite list caps rational torsion orders at 12. Therefore, if
`[k]P_bar != O` for every `k` in `{2,...,10,12}`, `P` is non-torsion —
no rational computation, no error terms, no height machinery. The same
reduction serves the dependency screen (same prime 1009), so the
marginal cost per cell is ~11 iterated additions per point.

Knowledge-base prior art checked (research-kb, 2026-12-15): thread hits
(RQ-XEDN-3bfe2e, LEAD-ICP-char0-lifting-xedni-smoothness, KN-LIT-4866);
no supersession; nothing in the kb performs Mazur-order checks mod a
small prime as a certification screen for lifted rational points. The
lead-atlas matcher is VLT1 ciphertext in this checkout and not runnable
(disclosed, as in every predecessor study).

## Design

Corpus: the frozen tail-screen panel (p=31/43 dev controls, p=59..109
held-out), bound 8, cell domain carried over unchanged. Arms: A = the
frozen tail-screen configuration (control, must equal the frozen
reference row-for-row), B = + certification screen at ell_c=1009, C =
third dependency prime {1009,1013,1019}. Targets at bound 8 on arms A
and B.

The certification screen sits after the dependency screen (rejected
cells never reach certification) and before the rational certification
and the `|a|,|b|<=8` search. Implication-certified cells record
`certification_path: "mod_prime_mazur"` in their relation rows; the
frozen schema is unchanged when the screen is disabled (byte regression
pins the frozen path). `find_dependencies` gains a `pre_certified`
parameter; the frozen call site passes `false` and is pinned byte-
identical by the frozen-panel regressions.

Predictions (frozen): P1 continuity + losslessness, P2 firing rate
>= 90%, P3 tail strictly reduced where the screen fired, P4 third-prime
rejection >= arm A everywhere and >= 60% at p=103, P5 target equality.

## Expected economics (design-time estimate, not a prediction)

A random point of `E(F_1009)` has order <= 12 with probability roughly
(sum of phi(m) for m <= 12) / |E| ~ 36/1010 ~ 3.6%, so the screen should
fire on ~96% of dependency-screen survivors; each firing saves the
rational certification (~140-280 rational operations) for ~25
small-field additions. At p=101 the certification share of the bound-8
tail is roughly 26%, so a 96% firing rate predicts roughly a 23-25%
tail reduction on cells where the screen ran. The third prime's value
is measured, not assumed: per-prime pass rates are correlated, so the
p=103 uniform cut may or may not reach 60%.

## Open questions

- Does the firing rate hold at every prime (P2's >= 90% floor)?
- Does the third prime reach >= 60% at p=103 (P4), or do the
  correlations keep the cut below the frozen bet?
- Do implication-certified rows stay byte-identical to rational-
  certified rows (P1's losslessness at row level)?

## Sources checked

- research-kb `search_knowledge` 2026-12-15: thread hits above; no
  supersession; no prior Mazur-mod-prime certification screen for
  lifted rational points.
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed).
- Frozen predecessor evidence (read-only): `cheon_tail_screen_
  20261214/results.json` (SHA-256 `186a3c97...75ed`), PROTOCOL and
  REPORT of the tail-screen study; widening-regime REPORT.