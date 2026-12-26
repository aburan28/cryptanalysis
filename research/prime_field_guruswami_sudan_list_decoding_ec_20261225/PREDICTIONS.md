# Predictions — Sudan & Guruswami–Sudan List Decoding vs Prime-Field `E(F_p)` Johnson-Radius Collapse & AG-Code Wall

Frozen before code or execution: 2026-12-25. Study `PRIME-GURUSWAMI-SUDAN-LIST-DECODING-JOHNSON-EC-WALL-20261225` (`EXP-PGRS-001`, Wave 90B).
All predictions and falsification thresholds carry `[pcc:unverified]`.

## Panel 1 — Positive Control A: Beyond-Unique Sudan & Guruswami–Sudan RS List Decoding

- **P1 (Unique-Regime Parity & Exact `1`-Element List `[pcc:unverified]`):**
  Across all `48` low-rate RS instances (`12..18b`, `n in {24, 32, 40}`, `k in {2, 3, 4}`) at unique-regime error count `t = floor((n - k)/2) - 1`, Berlekamp–Welch, Sudan (`m = 1`), and Guruswami–Sudan (`m = 2`) each achieve `48/48` (`100.0%`) exact planted polynomial recovery with list size `|L| = 1`.
  *Falsifier:* Any recovery rate `< 100.0%` or `|L| != 1` in the unique regime indicates a decoder implementation defect `[pcc:unverified]`.

- **P2 (Beyond-Unique Johnson Breakthrough Past `(n - k)/2` `[pcc:unverified]`):**
  In the beyond-unique Johnson regime (`62.5%..78.1%` arbitrary corruption, strictly exceeding `(n - k)/2` on all `48` instances and strictly exceeding Sudan `m = 1` on `32/48` instances), exact Guruswami–Sudan (`m = 2`) recovers `48/48` (`100.0%`) planted polynomials with tiny list size `|L| in [1, 4]` and OLS field-op scaling slope vs `p` `< 0.15 << 0.50`, whereas Berlekamp–Welch fails `0/48` (`0.0%`).
  *Falsifier:* GS `m = 2` recovery `< 100.0%`, BW recovery `> 0%` at `t_GS2`, or GS field-op scaling slope `>= 0.15` `[pcc:unverified]`.

## Panel 2 — Positive Control B: Noisy `F_p^+` Additive DLP & Quadratic Oracle at `65.6%` Corruption

- **P3 (`100.0%` Polynomial-Time Recovery at `65.6%` Noise `[pcc:unverified]`):**
  Across `24` primes (`12..18b`) with `n = 32` queries (`21` corrupted, `11` valid), live Guruswami–Sudan (`m = 2`) achieves `24/24` (`100.0%`) exact secret recovery on both `F_p^+` additive DLP (`k = 2`) and quadratic secret maps (`k = 3`) with OLS field-op slope vs `p` `< 0.12 << 0.50`, while Berlekamp–Welch recovers `0/24` (`0.0%`).
  *Falsifier:* GS `m = 2` recovery `< 24/24` on either oracle or OLS slope `>= 0.12` `[pcc:unverified]`.

## Panel 3 — Core Cold Prime-Field `E(F_p)` Johnson-Radius Collapse & Beyond-Johnson Syndrome Audit

- **P4 (Rate-`1` Johnson-Radius Collapse on Exhaustive `E(F_p)` `P_{DLP}(x)` `[pcc:unverified]`):**
  Across the rate sweep `R in {0.10, 0.25, 0.50, 0.75, 0.90, 0.99}`, `1 - sqrt(R)` drops monotonically `0.684 -> 0.500 -> 0.293 -> 0.134 -> 0.051 -> 0.005`. On `16/16` exhaustive prime-order `E(F_p)` curves (`8..10b`), exact Lagrange interpolation over all `M = (N - 1)/2` canonical `x`-coordinates satisfies `deg(P_{DLP}) >= M - 2`, collapsing the exact Johnson list-decoding tolerance `floor(M - sqrt(M * (deg(P_{DLP}) + 1)))` identically to `0` (`16/16` curves have `0` error tolerance).
  *Falsifier:* Any exhaustive prime-order `E(F_p)` curve exhibiting `deg(P_{DLP}) < M - 2` or Johnson error tolerance `>= 1` `[pcc:unverified]`.

- **P5 (Zero Generalizing List Members on Live Cold `E(F_p)` Sudan/GS Probes `[pcc:unverified]`):**
  Across `28` cold prime-order `E(F_p)` curves (`12..18b`) x `10` trials (`280` runs, `n = 32`, `k in {2, 3, 4}`), neither Sudan (`m = 1`) nor Guruswami–Sudan (`m = 2`) recovers a single generalizing low-degree list member (`0/280` hits with `> k` agreements), and out-of-sample held-out evaluation (`56,000` points) yields accuracy `~ 1/p`, `AUC in [0.493, 0.507]`, and `MI_bc <= 0.0002` bits.
  *Falsifier:* Any cold `E(F_p)` run yielding a generalizing degree-`< k` list member (`> k` agreements) or pooled `AUC` outside `[0.493, 0.507]` or `MI_bc > 0.0002` bits `[pcc:unverified]`.

- **P6 (Elliptic AG-Code `w`-Split Beyond-Johnson Wall `[pcc:unverified]`):**
  Across `28/28` cold prime-order curves (`12..18b`) and `w in {2, 3}`, planted `w`-split relations exhibit `100%` exact Abel–Jacobi rank drop at `m_pole = w + 1` and `0%` orthogonality at `m_pole = w + 2`, while the asymptotic Guruswami–Sudan Johnson radius `n_code - sqrt(n_code * (n_code - (w + 1)))` remains strictly below the `w`-split syndrome weight `w + 1` on `28/28` curves (`0/28` enter the Johnson decoding regime).
  *Falsifier:* Any curve or split weight `w in {2, 3}` whose asymptotic Johnson radius reaches or exceeds `w + 1` `[pcc:unverified]`.

## Panel 4 — End-to-End Cold EC Benchmark vs Controls

- **P7 (`W = 16` Negation-Map Pollard Rho Wins All Cold EC Arms `[pcc:unverified]`):**
  Across `28` cold prime-order `E(F_p)` curves (`12..18b`) x `4` seeds (`112/112` exact `[k]G == Q` recoveries), `W = 16` negation-map Pollard rho scales at `OLS in [0.44, 0.56]` (theoretical `0.50`) with `O(1)` RAM, while `cold_ec_gs_list_decode_probe` achieves `0/28` cold recoveries — contrasting sharply with `48/48` (`OLS < 0.15`) on beyond-unique RS controls and `24/24` (`OLS < 0.12`) on noisy `F_p^+` controls.
  *Falsifier:* Any cold `E(F_p)` list-decoding probe recovering scalars or achieving sub-rho scaling below `0.44` `[pcc:unverified]`.
