# negmap cycle-avoidance arm — is the restart penalty recoverable?

Follow-up to PR #3099's tier-2 reviews, which asked whether a 2–3-step
lookahead cycle-avoidance rule recovers the negation arm's fruitless-cycle
restart penalty. Three arms of single-walk full-table Pollard rho on generic
prime-order curves (`residual_walk::negation_rho_ops_opt`, r=32), 1024
instances/size over 16–22 bits, every solve recovering the planted `d`:

- `base` — fold off
- `neg` — negation fold on (restart on a sterile `(a,b)` collision)
- `avoid` — negation fold on + escape a 2-/4-back fruitless cycle before it
  becomes a sterile collision. The look-ahead additions are **counted** (the
  cost of avoidance is not hidden).

## Verdict

Cycle-avoidance **cuts restarts by ~90%** (55→6, 95→4, 201→14, 431→24) but
gives **no statistically significant change in op cost**: pooled paired
avoid-vs-neg ratio `neg_ops/avoid_ops` = **1.0046 [0.9983, 1.0109]** (n=4096;
1.0 = identical cost), and every per-size CI straddles 1.0.

This **confirms** the #3099 conclusion that restarts are not the cost
mechanism. Removing almost all of them barely moves the walk, because each
restart discards only ~√n of a √n-scale walk and restarts are rare per
instance; the look-ahead additions the avoid arm spends roughly offset the
progress the neg arm loses to restarts. So the restart count is a red herring
for cost at these sizes — there is no meaningful penalty to recover.

Both arms still realise ~98% of √2 vs base (neg geomean 1.385, avoid 1.392,
CIs overlap).

## Scope & provenance

Toy-tier 16–22-bit **walk-kernel** measurement: group additions only (step
table built before `reset_ops()`, so excluded), not wall time, generic random
curves (not M31), warm walk (not cold rho). `[pcc:unverified]`. Each
`data/raw.jsonl` row carries `fp` (curve+target fingerprint) and all three
arms' solver-returned logs; censored (`MAX_OPS`) cases are written and counted
(this run: 0). `render.py` does the statistics; it needs `reportlab` only for
`report.pdf`.
