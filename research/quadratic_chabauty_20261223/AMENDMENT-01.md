# Amendment 01 — exact inverse model transformation

Date: 2026-12-22. Pre-outcome correction after the first development build/test and before any frozen panel.

Protocol V1 initially wrote the inverse transformation from the short LMFDB model to `y^2+y=x^3-x` with factors
4 and 8. Exact development evaluation rejected that map at the generator. The correct inverse is

`(x_original,y_original) = (x_short/4, y_short/8 - 1/2)`,

so `(0,4)` maps to `(0,0)`. The protocol and Rust certificate are corrected together. No frozen input, target,
seed, rank certificate, acceptance gate, or quadratic-Chabauty admission rule changes. No experiment outcome or
recovery is claimed from the failed development test. `[pcc:unverified]`
