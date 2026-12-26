# Negative-results ledger: rank-one source schedules

| Variant | Exact failure term | Scope and evidence |
| --- | --- | --- |
| Origin-anchored Korobov source coefficients `(a_i,b_i)=(i,zi mod r)` with nontrap `H=G+[z]Q` | Every factor-base-cancelling dependency has `B=zA` and `[A]H=O`, hence `A=B=0`. Target-log-bearing dependency probability is exactly zero, so `(cost_per_trial/p_useful)*N_relations` is infinite even if geometric six-sum `p_rel` is positive. | Exact algebra in [report](REPORT.md); four toy support/walk diagnostics in [candidate output](candidate.json.gz) and [independent audit](audit.json). Does not rule out an affine offset or nonlinear adaptive source schedule. [pcc:unverified] |
| Trap search `H(z)=O` over nonzero z | A unique z exists for nonzero Q. Uniform random z succeeds with probability `1/(r-1)`; the recurrence `H(z+1)=H(z)+Q` still takes `Theta(r)` expected group additions to find it, above the `r^(1/2)` relation ceiling. | Algebraic exception, independently replayed after target-log reveal in [audit.json](audit.json). No planting or target scalar enters the candidate. [pcc:unverified] |
| Explicit six-subset support table used for the microbenchmark | Cold setup visits `C(N,6)=Theta(N^6)=Theta(r)` terminal tuples at `N=Theta(r^(1/6))`, with `Omega(|6B|)` stored full-point keys. | This is a lower bound for this materialized table architecture only, not for an implicit oracle. The [frozen protocol](PROTOCOL.md) and [raw panel](candidate.json.gz) charge setup and failed candidates. [pcc:unverified] |

The target's cold general ordinary prime-field O(r^(1/3+o(1))) ECDLP objective remains open. The affine-offset identity is a standard stride walk and was not falsified as a full relation method by this origin-anchored proof. [pcc:unverified]
