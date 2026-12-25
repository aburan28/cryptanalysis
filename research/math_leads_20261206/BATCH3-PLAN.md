# math_leads — batch 3 experiment queue

Runnable next experiments, ordered by the reassessment and the v2 dev rows.
Exploratory; single runs; [pcc:unverified].

| # | Source | Experiment | Gate |
|---|--------|------------|------|
| Y1 | REASSESSMENT #9 (raised) | NS(E x E): verify rank 4 and the graph-of-omega class degree ~2.4e8 | class present with predicted degree -> the extra divisor-class structure is real |
| Y2 | REASSESSMENT (torsor) | build the full 11596-curve crater via horizontal 3-isogenies (Velu), verify the Z/11596 torsor structure and step cost | torsor materializes in minutes; record ns/step |
| Y3 | REASSESSMENT #11 | Cl-character DFT of the in-base indicator over a 64-class subset of the crater | non-uniform spectrum -> structured orbit factor base |
| Y4 | sq-sat-smt-m51-4 (score 5) | multiplicative-subgroup factor base x^3171 = 1: density and additive closure vs the pair-sum baseline | density/closure beats 1.1e-3 with cheaper membership |
| Y5 | REASSESSMENT #2/#3 (enabler) | factor-base logs by BSGS (PARI elllog, 1536 targets at 31 bits) — unlocks the additive-energy, Katz-convolution and sixth-moment leads | all 1536 logs recovered and cross-checked |
| Y6 | br-bruin-hyperelliptic-m51-3 (score 5) | Bruin hyperplane sections: build the Q1Q3=Q2^2 cover attached to the curve family and measure section-based relation yield on a surrogate | sections give relations at lower cost than pair probes |

Y1-Y4, Y5, Y6 are Sage/PARI-runnable now; Y3 depends on Y2; the leads needing
pipeline fixtures stay queued behind Y5.