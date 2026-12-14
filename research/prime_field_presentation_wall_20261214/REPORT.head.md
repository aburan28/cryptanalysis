# Matched-|V| presentation sweep of the prime-field F4 wall

Study `PRIME-FIELD-PRESENTATION-WALL-20261214` · branch
`research/prime-presentation-sweep-20261214` · PR #2827 · Conductor `T-736`.
Protocol frozen before measurement: [`PROTOCOL.md`](PROTOCOL.md).
Seeds: [`SEEDS.json`](SEEDS.json).

**Standing.** Public synthetic toy fixtures only. Every number below is an
unverified assertion tagged `[pcc:unverified]`; no `PCC-*` identifier is minted,
because this branch carries no coordinate-input evaluator `f(E, G, x(Q), y(Q))`
(AGENTS.md, "Coordinate-Input Gate"). A difference in solving degree is a stage
diagnostic: it is not a speedup, not an end-to-end gain, and not an ECDLP result.

## 1. The question

A factor base is two separable things: the **set** `V` of abscissae, and the
**presentation** — the polynomial system that expresses `x in V`. At matched
`|V| = N` and matched arity `m`, does the F4 wall (solving degree, Macaulay
width, msolve cost) of the `m`-summand decomposition system depend on the
algebraic structure of `V`, or only on `(N, m)` and the presentation?

## 2. Prior art, and what is new here

`crypto:docs/ic/factor-base-encyclopedia/README.md` §0.1 records that for
`V = mu_N` a *dense* degree-`N` membership equation gives `D = 2^t + 2` where
the Petit–Kosters–Messeng *tower* gives `D = 5` at the same `N` — 66 against 5
at `N = 12` — and that a shape-matched null tower and the split Dickson tower
give the same `D`, width and step count as the Kummer tower. The programme's
write-up (`crypto:papers/ecdlp-index-calculus-program/sections/prime.tex`) adds
that the tower degree is *not* bounded: at `m = 2` it is 5 through `N = 18` and
6 at `N = 20, 22`.

Those comparisons vary the set and the presentation together. This study
separates them, which is what makes it distinct from the adjacent sibling lead
`isogeny-labs/crypto#8125` (Riemann–Roch rational-graph bases via Miller-divisor
trees, same-sign `m = 3` quotient-Horner, the `S_7` 3|3 bond rank and the
Miller-cocycle closure); none of its leads are re-implemented here.

The mechanism this study introduces is the **quotient-ring squaring chain**
(`qrs`). Write `f_V(X) = prod_{v in V} (X - v) = X^N + sum_{k<N} c_k X^k`. Then
membership of summand `i` can be presented as

```
y_1 = x_i^2,   y_2 = y_1^2,   ...,   y_{t-1} = y_{t-2}^2,
y_{t-1}^2 + sum_{k<N} c_k * prod_{j in bits(k)} z_j = 0        (z_0 = x_i, z_j = y_j)
```

— `t - 1` auxiliary variables and `t` equations per summand, every equation of
total degree at most `max(t, 2)`. This is faithful for **every** `V`, not only
for a Kummer base; and when `V = mu_N` we have `c_0 = -1` and `c_k = 0` for
`0 < k < N`, so the closing equation collapses to `y_{t-1}^2 - 1 = 0` and `qrs`
*is* the PKM tower. The tower is therefore a special case of a presentation
available to any set, and the decisive contrast is `random-qrs` against
`kummer-qrs` at matched `(N, m)`. That also makes `kummer-qrs` a built-in A/A
control.

**Sources checked** (`research-kb`, 2026-12-14; `ecdb-local` was unreachable all
session, ECONNREFUSED, so no ecdb curve fact was used):

| source_id | repo:path |
| --- | --- |
| `source:601058f8defc3b0c82b523447ce8819c` | `crypto:docs/ic/factor-base-encyclopedia/README.md` |
| `source:0ac2e5271a2e8868d253203f0f6976ab` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-pkm-tower-algebraic-oracle.yaml` |
| `source:c966bcfca1442a6d9f79f8e48e69b181` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-digit-presentation-solving-degree.yaml` |
| `source:13c233fff93bab742d135ed6c12bb7b6` | `crypto:research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md` |
| `source:bd62ec4bc276ee37594ec3a299600b09` | `crypto:papers/ecdlp-index-calculus-program/sections/prime.tex` |
| `source:519ade06afb63637fe1b578cedd7d96b` | `crypto-autoresearcher:ledger/questions/RQ-EQIC-8cb959.yaml` |
| `source:26e3dcc1ae1841714f9e6554bcbcd544` | `crypto-autoresearcher:ledger/hypotheses/H-ECDLP-30a2a1.yaml` |
| `source:db42901ddbb9199ca4c3b9b128f1c2f0` | `crypto:docs/status/IC_STATUS_REPORT_20261031.md` |
| `source:45eeea39e7a2cc440858b659d93c8c76` | `crypto-autoresearcher:knowledge/open-problems/KN-OPEN-8f3d27.md` |
| `source:abae5c25dda31ef721a7d9e56490c7c3` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-split-graph-secant-presentation.yaml` |

`IC_STATUS_REPORT_20261031` §3.1 records the coset / low-x / low-digit / random
base comparison (A13) as "Sage/Python/C; native rerun required". This Rust
instrument is that native rerun, crossed with the presentation axis.

## 3. Hypotheses, frozen before measurement

* **H0 (presentational).** The wall is a function of the presentation and of
  `(N, m)` only, not of the algebraic structure of `V`. Prediction:
  `random-qrs` reproduces `kummer-qrs` cell for cell.
* **H1 (structural).** The tower's low degree needs `mu_N`'s algebra.
  Prediction: `random-qrs` sits strictly above `kummer-qrs`.

Falsifiers are stated in `PROTOCOL.md` §9 and are reproduced with the verdict in
§7 below.

## 4. Exact inputs and source hashes
