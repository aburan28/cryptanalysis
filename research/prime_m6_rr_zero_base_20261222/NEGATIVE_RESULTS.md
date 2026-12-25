# Persistent negative-results ledger

## 2026-12-22: uniform growing-degree RR zero-divisor factor base

- **Sampling law:** nonzero uniform `f∈L((B+1)O)`, `B=ceil(r^(1/6))`, ordinary full-prime-order `E(F_p)`; accept when `f` has at least `B` distinct rational affine zeros. [pcc:unverified]
- **Exact failure term:** `Pr(accept) <= binom(r-1,B)(p-1)/(p^(B+1)-1)=(1+o(1))/B!`; expected independent trials `Omega(B!)=exp(Omega(r^(1/6) log r))`, already beyond `r^(1/2)` and `r^(1/3+o(1))` under a one-Fp-op-per-trial lower bound. [pcc:unverified]
- **Measured panel:** 256 draws at each of four ordinary prime-order curves, usable bases `3,1,0,0`; favorable measured root-operation floors per base `31,567; 307,556; 2,636,854; 28,774,048` Fp primitive ops. The last curve was an untouched holdout. All 16 coordinate-only target logs were recovered cold by same-Q BSGS and negation-aware rho, not by this candidate. [pcc:unverified]
- **Scope:** disproves the uniform independent function-draw mechanism, not a deterministic, structured, target-aware or adaptive divisor construction. Toy measurements do not establish a security exponent; the exact moment gives the asymptotic conclusion for this law. [pcc:unverified]
- **Reuse guard:** do not repeat uniform `L((B+1)O)` sampling without a changed distribution plus a proven rational-zero yield and complete charged construction cost. See [REPORT.md](REPORT.md), [PROTOCOL.md](PROTOCOL.md), and frozen raw JSON. [pcc:unverified]
