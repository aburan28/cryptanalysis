# Research notes: Cheon widening regime (larger subgroups, wider relation boxes)

Date: 2026-12-15. Thread: `prime_field_relation_next_20261211` (lane 9a
successor), cryptanalysis repo, conductor T-855/T-860 (the attach path
returned internal 500 throughout; T-860 closed the record with the
tail-screen evidence), branch `research/cheon-widening-regime-20261215`.

## Lead and provenance

The merged cost line left the family's verdict consistent: constructive
positive as a mechanism, alias-only as a relation source at the frozen
sizes (non-alias rank zero on every cell of three frozen panels). The
owner's direction 2026-12-15: run the scientific successor (widening
regime) first, then cost polish, then environment housekeeping. The
yield evidence motivating the regime change: certified relations appear
exactly when the source-scalar condition `a*(i+1) + b*(j+1) = 0 (mod r)`
has box solutions — 16 at r=5 (p=43), 4 at r=7 (p=103/107), 1 at r=11
(p=101), 2 at r=3 (p=59), 0 at r=3 (p=83). The congruence's solution
count in the box grows with the box width and shrinks with r, so the
frozen `|a|,|b|<=8` box starves at larger subgroups.

Knowledge-base prior art checked (research-kb, 2026-12-14/15): the
thread's hits (RQ-XEDN-3bfe2e, LEAD-ICP-char0-lifting-xedni-smoothness,
KN-LIT-4866) carry no supersession; the historical Cheon example at
p=353 ("two historical prescribed pairs independent modulo torsion under
the signed-square lemma", per the LEAD-ICP record) is included as a panel
prime to reconnect the regime study with the family's origin. The
lead-atlas matcher is VLT1 ciphertext in this checkout and not runnable
(disclosed, as in the predecessor studies).

## Design

Panel: six primes (old p=43 r=5, p=101 r=11; new p=131 r=17, p=353
r=43, p=461 r=59, p=563 r=71) crossed with relation-box arms
`|a|,|b|<=B`, `B in {8, 16, 32}`. The design separates the two effects:
old primes at widened boxes isolate the box-width effect at fixed small
r; new primes at the frozen box isolate the subgroup-size effect. The
bound-8 arm on the old primes is a continuity control: its rows must
equal the frozen selector+screen panel's rows (16 at p=43, 1 at p=101),
compared by the committed validation script.

r = largest prime point order = largest prime divisor of #E(F_p) (Lagrange
plus Sylow: a point of prime order q exists iff q | #E), verified by
design-time computation: #E = 40, 88, 136, 344, 472, 568 for the six
primes. Generators: G(131)=(28,1), G(353)=(9,63), G(461)=(5,203),
G(563)=(28,60). On all four new primes every fixed-base abscissa is a
quadratic residue — the squareclass pattern now observed on twelve
primes — so on p=131/563 (3 mod 4) only the `(+,+)` arm is eligible and
on p=353/461 (1 mod 4) all four arms are (the `(-1)` arm is eligible for
every QR abscissa when -1 is a residue). Representative density falls
with p (t <= 64 covers ~128 of p residues): p=131 ~98%, p=353 ~36%,
p=461 ~28%, p=563 ~23% of abscissae carry a representative, so the cell
panel shrinks at the larger primes by construction.

Instruments: the composed merged instruments run as-is, with the screen's
relation box widened to the arm's bound (the screen must search the
study's box or it would become lossy for wider arms — the bound is
parameterized through `screen_cell`). The box arm (bound 8) is the
paired reference for losslessness and target equivalence on all six
primes. Targets run at bound 8 only on both arms (the recovery question
is about the relation box; widened target runs would multiply cost
without answering the regime question — disclosed scope limit).

## Predictions (frozen)

P1 continuity + losslessness at bound 8 (identical ordered rows and
target sets on both arms; frozen-data equality on the old primes).
P2 monotonicity of relation counts in the bound, strict somewhere.
P3 the bet: non-alias rank >= 1 on at least one (prime, bound >= 16)
cell. P4 target correctness on both arms. P5 starvation: at most 4
bound-8 relations total across the four new primes, at least one with
none.

## Open questions

- Does any widened cell escape the degree-through-three span, and if so
  what does its row look like (support, coefficients, source replay)?
- Does the starvation pattern (P5) hold across r = 17..71, and does the
  widened box recover yield at large r, or does the alias span simply
  cover everything?
- Cost: the B=32 arm's screen box is ~16x the B=8 box; the screen's
  small-field cost grows with the bound while the rational tail grows
  faster — the regime study also re-measures where the composed
  instruments stay ahead.

## Sources checked

- research-kb `search_knowledge` 2026-12-14/15: thread hits above; no
  supersession; the p=353 historical example from LEAD-ICP-char0-lifting-
  xedni-smoothness.
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed).
- Frozen predecessor evidence (read-only): `cheon_lifting/results.json`,
  `cheon_silent_selector_20261214/results.json` (SHA-256
  `f59ef8d4...860a8`), `cheon_tail_screen_20261214/results.json`
  (SHA-256 `186a3c97...75ed`), all PROTOCOLs and REPORTs.