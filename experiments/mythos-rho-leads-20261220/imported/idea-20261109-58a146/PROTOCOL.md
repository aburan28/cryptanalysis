# IDEA-20261109-58a146 — Eisenstein-multiplier free relations

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: status=proposed; class=relations; novelty=adaptation; recommended_priority=low; lead_delta.kind=advances_next_action; linked lead LEAD-ICB-cofactor-projected-ladder-base atlas disposition=open_next_step (crypto:research/lead_sweep_20261110/leads.json))
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: FB · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W5 ·
**PR**: 3246 (OPEN)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

On j=0 prime-order curves, relations P_i=theta P_j with Nm theta<=K inside the small-x factor base are free (one GLV multiplication, no Semaev solve), with Poisson mean 2B^2 n_K/N, supplying about 0.6 sqrt(K) times more multipliers than integers at equal degree.

## Why this verdict (as recorded)

The Poisson prediction holds: pooled over 7 j=0 curves at p about 65000-80000 (beta=1/2) hits/mu = 1.121, 1.031, 0.918, 0.975, 0.985 at K=10,30,100,300,1000, inside the record's [0.8,1.25], with the random-subset control at 0.90-1.00. The supply is a constant-factor gain in relation count (about B^2 K/N, exponent unchanged), the same GLV mu_6 effect already recorded as KR-RHO-0528e7; it is not a measured improvement of the IC baseline until charged against matched rho.

## Cheapest next test (as recorded)

Charge the free-relation supply inside an actual prime-field IC pipeline (ecbench ic.pipeline, j=0 curve, 20-28 bits) against matched rho under the section 5a band to see whether it is an improvement at all; EKS x86 spot job.

## Exponent delta / distance to rho (as recorded)

0 (self-declared); constant factor only / not quantified (incumbent context in notes)

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-58a146.yaml
- ideas-corpus:ideas/fable2-20261109-torsion.md
- ideas-corpus:idea_index.json
- ideas-corpus:pr-triage-20261110.md
- crypto:docs/session-logs/2026-11-1{0..4}.md and research/ grep for IDEA-20261109-58a146: no hit
- note: research-kb MCP and ecdb unavailable in this container; grep only
- /tmp/claude-0/-home-user/c2970330-965d-56e2-8425-0faf587c0f40/scratchpad/w5/t8_eis.py
- /tmp/claude-0/-home-user/c2970330-965d-56e2-8425-0faf587c0f40/scratchpad/w5/t8b.py
- /tmp/claude-0/-home-user/c2970330-965d-56e2-8425-0faf587c0f40/scratchpad/w5/out/t8b.txt
- crypto:research/prime_field_ic_closure_20261112/chase-synthesis.md
- crypto:research/lead_sweep_20261110/LEAD-ICB-cofactor-projected-ladder-base/RESULT.md

## Notes (as recorded)

Counted over all theta (6 n_K elements) rather than classes mod units; +-theta share the same x, so counts have about twice the Poisson variance (small-K ratios are noisy). Not an improvement claim: CM relation supply is known and unpriced. Incumbent context (not specific to this record): crypto:research/prime_field_ic_closure_20261112/chase-synthesis.md gives hybrid IC toys at 4.56x/5.94x/6.84x rho-neg (20/22/24 bit, w=0) and a derived projection 6.0x -> 25.7x (20 -> 32 bit, w=0); crypto:research/lead_sweep_20261110/LEAD-ICE-charged-toy-ic-exponent-vs-rho/RESULT.md measured IC/rho 5.23..24.48 at w=1 over 16..32 bits.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
