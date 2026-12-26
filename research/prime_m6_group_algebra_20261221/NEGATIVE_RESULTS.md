# Persistent negative-results ledger

| Mechanism | Exact failure and scope | Evidence |
| --- | --- | --- |
| Explicit cyclic indexing plus dense sixfold group-algebra FFT | The routine materializes all `r` distinct `[k]G` labels and a length-r coefficient array, so cold time and space are `Ω(r)` even if FFT and witness extraction were free. Its point-to-index dictionary returns `log_G Q` on an arbitrary coordinate-only target, making the proposed decomposition routine circular as an ECDLP algorithm. The tested explicit tuple fallback has `p_rel=1/r` for uniform Q and costs `Ω(Nr)=Ω(r^(7/6))` for `6N` hits at `N=Θ(r^(1/6))`; that fallback is not a lower bound on implicit solvers. | Frozen protocol/seed, four-rung counted-Fp microbenchmark, full numerical convolution, eight fresh matched cold log controls with disclosed rho amendments, independent exact Sage convolution/table/witness and rho-path replay and [report](REPORT.md). |

Do not revive this explicit dense index as an untested `r^(1/3)` lead. A successor must supply a coordinate-only spectral representation that avoids both the complete log table and the `r` materialized coefficients, and must return witnessed, usable relation rows within the full cold boundary. [pcc:unverified]
