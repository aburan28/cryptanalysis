# Negative-results ledger: coordinate p-adic section

| Mechanism | Exact failure term | Evidence and scope |
| --- | --- | --- |
| Keep only six-distinct full-point relations whose canonical coordinate Hensel lifts sum to the canonical lift of the source, then use an explicit balanced 3+3 table to find them. | The specified table and complete scan retain and probe `C(N,3)=Theta(N³)` triple entries. At the proposed `N=Theta(r^(1/3))`, cold setup, per-source complete scan and retained-entry space are `Theta(r)`, already above `r^(1/3+o(1))`; all root, inversion, failed-trial, rank, descent and verification work adds to this. This is an architecture bound, not a universal ECDLP lower bound. | Exact four-rung natural-source census: certified lifted source support 7, 3, 4, 2, and generous censored upper support 187, 29, 12, 4. The two largest rungs have at most 14 and 4 possible lifted words versus 28 and 30 base columns. Independent Sage checks representative regular/censored words and the homomorphic torsion control. The observed support collapse is toy-only; a `1/p` survival law is heuristic and is not asserted as an asymptotic theorem. [pcc:unverified] |

The prime-to-p torsion section is homomorphic, so it cannot provide an extra relation-selective bucket; it only adds lift and scalar costs. Implicit algebraic decomposition and adaptive samplers remain open. [pcc:unverified]
