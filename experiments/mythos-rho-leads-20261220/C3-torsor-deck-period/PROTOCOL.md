# Tier C — torsor/deck period (unexamined)

**Lead**: `LEAD-EXO-torsor-deck-period` (`LEADS.md` §Tier C; heatmap record `unexamined`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `triaged 2026-12-22` — mechanism read from the record; a cheap selector screen is already on file and the real object is deferred pending the descent/character-orbit machinery (Triage below). No compute run at triage.

## Claim

"Only 2-descent bit" recorded. Nothing examined.

## Cheapest discriminating test

The real object is the deck period of a non-Galois torsor cover
`G -> G/<T>` with cubical/biextension structure and an isogeny; the selector toy
below did not touch it. The cheapest discriminating test is the statistical
screen already proposed against this lead in the idea ledger:

- **`IDEA-20261109-00e2fd`** (PR #3247, open): autocorrelation of the
  quadratic-character orbit sequence at multipliers of small multiplicative
  order — the cheapest detector for a deck period, run on a panel at
  p ~ 2^16-2^20.

The structural companion is **`IDEA-20261109-d881c1`** (PR #3191, merged): a
shadow theorem for descent on a prime-order curve (Selmer/Sha classes of period
prime to N). Neither is a "toy compute" run on the current cheap-screen harness;
both need the descent/character-orbit machinery, so this lead is deferred to
that work rather than executed here.

## Pre-registered falsifier

If the autocorrelation screen (`IDEA-20261109-00e2fd`) shows **no period
structure above the null beyond the known 2-descent parity bit** on a panel of
curves at p ~ 2^16-2^20 — with the parity-bit positive control (`Legendre(x-x0)`
strong in N ≡ 2 mod 4 cells) and an A/A control both passing — then the
deck-period route is obstructed at the character level and the lead closes as
"no cheap leverage beyond DL mod 2."

## Cost and hardware

Beyond the 45 s / p ~ 2^13-2^14 selector toy already on file (below). The
autocorrelation screen needs the quadratic-character orbit machinery at larger
p — a descent-machinery run, not a cheap-screen run. Deferred to the
descent-machinery work carried by the two ledger PRs above; no this-box compute.

## Launch

Triage desk note first; no compute until a test is specified.

## Artifacts and evidence

- Heatmap record (imported copy in `../imported/`).
- Prior selector screen: `crypto:research/lead_sweep_20261110/LEAD-EXO-torsor-deck-period/RESULT.md`.
- Atlas disposition: `crypto:research/prime_ic_lead_heatmap_20261114/ATLAS_DELTA.md` (`LEAD-EXO-torsor-deck-period`, `open_unexamined`).

## Triage desk note (2026-12-22)

**Mechanism (read from the record).** `LEAD-EXO-torsor-deck-period` asks whether
the deck period of a non-Galois torsor cover `G -> G/<T>` — with cubical/
biextension structure and an isogeny — gives any leverage toward sub-sqrt(p)
ECDLP. The corpus claim was the fragment "Only 2-descent bit," i.e. the only
known homomorphic section is the 2-descent character.

**What is already on file (not re-run).** A cheap selector screen on
2026-11-10 — `crypto:research/lead_sweep_20261110/LEAD-EXO-torsor-deck-period/RESULT.md`
(seed 20261110, 3000 pairs/cell, |z|>5, p ~ 2^13-2^14) — tested five hand-picked
coordinate selectors on 20 curves. All five (y/x parity, high bits, Legendre(y))
showed 0 strong cells; the only homomorphic section is `Legendre(x-x0)`, the
2-descent character, strong 20/20 only in the N ≡ 2 mod 4 class, giving exactly
the known DL parity bit (max |z| 54.8). Null, positive-oracle and A/A controls
passed; verdict `consistent_with_prediction`. The RESULT.md is explicit that the
toy "is not the lead's real object (no cubical/biextension structure, no
non-Galois cover, no isogeny)." The atlas disposition
(`crypto:research/prime_ic_lead_heatmap_20261114/ATLAS_DELTA.md`) is therefore
`open_unexamined`: the real object is untouched.

**Triage outcome.** The real object needs the descent/character-orbit machinery
the toy did not build. The two ledger proposals already filed against this lead
(`IDEA-20261109-00e2fd` autocorrelation screen; `IDEA-20261109-d881c1` shadow
descent theorem) are the concrete next tests. They are not cheap-screen runs, so
the lead is deferred to that machinery rather than executed on this box. No
pcc claim; `[pcc:unverified]`.
