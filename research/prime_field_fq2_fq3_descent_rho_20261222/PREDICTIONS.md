# Predictions: FQ2-FQ3-DESCENT-VS-RHO-20261222

Frozen prior to implementation and measurement.

## P1: `F_{q^2}` Weil Descent vs Native `S_3`
- `weil_descent_fq2` will beat `native_s3_fq2` in cold total `FPM` across all 6 primes `q in {31, 61, 101, 151, 251, 331}` by replacing the `O(q)` `x_1`-scan with exact `O(log q)` degree-4 univariate root finding over `F_q`.

## P2: `F_{q^2}` Weil Descent vs `cyclefree_pollard_rho`
- Because `F_{q^2}` Weil descent is `O(q log q) = O(r^{1/2} log r)` and Pollard rho is `O(r^{1/2})`, `weil_descent_fq2` will show a competitive constant factor at moderate `q`, while its OLS exponent `beta` upper 95% CI is predicted to be `>= 0.50` (around `0.50–0.65`).

## P3: `F_{q^3}` Fast 2-Torsion Routing Cost
- Replacing the `O(q^3)` exhaustive point scan with exact `O(log q)` 2-division polynomial root finding (`x^3 + a x + b = 0`) + Vélu 2-isogeny will keep total routing `FPM` strictly below `500` `FPM` (target `< 200` `FPM` for the root-finding step) at `q = 31..47`, orders of magnitude below PR `#3230`'s `~13.7M` scan.

## P4: `F_{q^3}` Fast-Routed Descent vs Native `S_3` and `cyclefree_pollard_rho`
- At `q in {11, 17, 23, 31, 41, 47}` (`r` up to `~17` bits), `ciani_fast_route_fq3` will match or beat `native_s3_fq3` on cold total `FPM` (removing the `O(q^3)` scan penalty), while its comparison against `cyclefree_pollard_rho` will directly test whether the `O(r^{4/9})` asymptotic advantage overcomes its constant-factor overhead below 17 bits.

## P5: Exact Recovery & Controls
- 100% of runs across both arms and all 3 methods will recover the exact blind scalar `x_secret (mod r)` with `[x_recovered]G == Q`.
- A/A replicate controls will match bit-for-bit on deterministic solvers (`FPM` and `x_recovered`).
- Planted positive controls (`x_secret = 7`, Vélu homomorphism checks) will pass 100%.
