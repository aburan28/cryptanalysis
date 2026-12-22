# Negative-results ledger: fixed-six tensor fallback

| Mechanism | Exact failure term | Scope and evidence |
| --- | --- | --- |
| Exact functional leaf that materializes every canonical six-point factor-base sum before lookup | `C(N,6)=Theta(N^6)=Theta(r)` cold candidate visits at `N=Theta(r^(1/6))`; measured field operations are larger. The per-target diagnostic `(cost_per_trial/p_rel)*N` is `Theta(N^7/p_rel)=Omega(r^(7/6))`. With reusable setup and free target probes, the stronger cold floor is `C(N,6)+N/p_rel`; do not add the two costs. Memory for the materialized support is `Omega(|6B|)` keys. | Scoped negative for exhaustive leaf; [protocol](PROTOCOL.md), [run](results.json), [independent audit](audit.json). Repeats prior flat-chain conclusion through the tensor fallback lens, with no claim against nonenumerative contractors. [pcc:unverified] |
| Native recursive contraction admission in this implementation | `u=floor(lambda/131072)=0` for `lambda <= usize::BITS=64`, so `Setup::parameters` returns `None` for every representable graph on this host. | Exact source-level implementation boundary at pinned main `459465ca8c1dd735a13c7f9df54fceaf3057d513`; not a mathematical lower bound on the manuscript's recursion or a hypothetical big-integer graph representation. [pcc:unverified] |

The full cold single-target general ordinary prime-field ECDLP goal remains open. A CI or resource failure would be censored; none occurred in this bounded component run. [pcc:unverified]
