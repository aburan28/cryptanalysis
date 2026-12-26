# Negative-results ledger: one-pin modular-power lattice

| Mechanism | Exact failure term | Scope and evidence |
| --- | --- | --- |
| Simultaneous five-variable `S_6` modular-power lattice with shifts in `(p,S_6)^m`, after one signed factor-base pin | For any specialized degree `d` in a free abscissa and bound `X`, every nonzero shift polynomial has scaled coefficient norm at least `p^m` whenever `X^d>=p`. Generic sampled sections have `d=16` and `X=Theta(r^(1/6))`, so `X^16/p=Theta(r^(5/3))`; the standard Howgrave-Graham short-vector certificate cannot hold. Explicit five-sum fallback setup and space are `Theta(N^5)=Theta(r^(5/6))`. | [Proof and cost report](REPORT.md), [frozen candidate](candidate.json.gz), [exact resultant check](symbolic.json), [independent audit](audit.json). This does not bound auxiliary-polynomial lattices, exceptional lower-degree sections, implicit algebraic circuits or other root finders. [pcc:unverified] |

The general ordinary prime-field cold single-target cube-root goal remains open. [pcc:unverified]
