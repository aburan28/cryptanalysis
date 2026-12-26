# Pre-Registered Predictions (`PRIME-GALOIS-COHOMOLOGY-WEIL-CHATELET-TWIST-20261225`)

All thresholds and expected bands below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Exact `H^1(G_{F_p}, Aut(E))` Twist Order Laws & Live Active Smooth-Twist Sub-Rho Attack):**
  - Across all `36` primes $p \equiv 1 \pmod{12}$, twist-order sum laws hold `36/36` (`100%`) for Generic (`2(p+1)`), Quartic `j=1728` (`4(p+1)`, `4` distinct orders), and Sextic `j=0` (`6(p+1)`, `6` distinct orders) (`[pcc:unverified]`).
  - Across all `24` smooth-twist prime-order curves (`12b..22b`, `lpf(#E^{(d)}) <= 73`), live `active_smooth_twist_oracle_ph` recovers `24/24` verified `[k_rec]G == Q` keys with OLS `ops30` scaling slope `< 0.25` (expected `[0.04, 0.20]`, decisively sub-`0.50`) versus `[0.45, 0.56]` for matched `W=16` `<-1>`-rho (`96/96` verified), beating matched `W=16` `<-1>`-rho by `10x..100x+` at `18b..22b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any twist sum discrepancy, any failed `[k_rec]G == Q`, or active PH OLS slope `>= 0.25` `[pcc:unverified]`.

- **P2 (Panel 2 — Exact `F_{p^2}` Twist Isomorphism `psi` & Constructive Lang Exact Sequence):**
  - Across `28` prime-order curves (`12b..18b`, `3,360` random pairs `> 2,800`), $\psi(x, y) = (d x, d u y)$ verifies `100.0%` exact homomorphism `psi(P+Q) == psi(P)+psi(Q)`, `100.0%` exact anti-rationality `Frob_p(psi(P)) == -psi(P)`, and `100.0%` disjointness `psi(E(F_p)) intersect E^{(d)}(F_p) == {O}` (`[pcc:unverified]`).
  - Across `12` small prime-order curves (`5b..7b`, exhaustive $E(\mathbb{F}_{p^2})$ enumeration), `#E(F_{p^2}) == N * N'`, `ker(Frob_p - id) == E(F_p)`, `im(Frob_p - id) == E(F_{p^2})^-`, and `ker intersect im == {O}` hold `12/12` (`100.0%`) (`[pcc:unverified]`).

- **P3 (Panel 3 — Cold Cohort Coprimality, Zero Twist Leakage & `S_3` Density Parity):**
  - Exact coprimality `gcd(N, #E^{(d)}) == 1` holds on `28/28` Cohort S and `28/28` Cohort H curves (`56/56`, `100.0%`) (`[pcc:unverified]`).
  - Across `28,000` cold targets (`14,000` Cohort S + `14,000` Cohort H), every non-constant twist-derived observable yields ROC `AUC in [0.493, 0.507]` and bias-corrected `MI_bc <= 0.0002` bits (`0` leakage), while curve RHS Legendre symbol is `+1` on `28,000/28,000` targets (`[pcc:unverified]`).
  - Cohort S vs Cohort H `m = 2` Semaev `S_3` smoothness density ratio falls in `[0.97, 1.03]` (`~1.00`, zero smooth-twist boost) with `100%` algebraic `S_3 == 0` hit verification (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* Any twist observable with `|AUC - 0.5| > 0.015` and `MI_bc > 0.001` bits, or Cohort S `S_3` density exceeding Cohort H by `> 5%` (`Z > 3.5`) `[pcc:unverified]`.

- **P4 (Panel 4 — End-to-End Cold Rho Parity & `F_{p^2}` Twist-Lift Overhead, `12b..18b`):**
  - On Cohort S (`28` curves), `active_smooth_twist_oracle_ph` recovers `28/28` keys with OLS `ops30` slope `< 0.25` (`[pcc:unverified]`).
  - Cold `W=16` `<-1>`-rho recovers `112/112` Cohort S and `112/112` Cohort H keys with statistically indistinguishable OLS `ops30` slopes in `[0.45, 0.56]` and Cohort S / Cohort H cost ratio in `[0.90, 1.12]` (`~1.00x`, Welch `|Z| < 2.0`) (`[pcc:unverified]`).
  - `twist_lift_fp2_rho_w16` recovers `112/112` Cohort S keys with exact `1.0000x` group-op parity (`ec_ops` ratio `== 1.0000`) and strict `F_{p^2}` `fmul` overhead `>= 3.0x` (expected `3.2x..5.5x` for exact Karatsuba `F_{p^2}` arithmetic) (`[pcc:unverified]`).

- **P5 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):**
  - `lean/GaloisCohomologyTwistInvariance.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, `0` custom axioms, and `0 native_decide` (`[pcc:unverified]`).
