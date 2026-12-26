# Preregistered Predictions: `PRIME-ELLIPTIC-CURVE-PAIRING-FREE-ZERO-KNOWLEDGE-SCHNORR-FORK-20261225`

Frozen in Commit 1 prior to running any code or generating empirical outputs. All quantitative expectations carry `[pcc:unverified]`.

## Panel 1 — Positive Control A: `O(1)` Pointcheval–Stern Forking & `O(b)` Interactive `ROS` Forgery

- **P1.1 (Exact `O(1)` nonce-reuse & affine-nonce extraction):** Across `24` prime-order curves (`12..22b`), `2,400/2,400` (`100.0%`) nonce-reuse trials and `2,400/2,400` (`100.0%`) affine-nonce (`r_2 = a*r_1 + b mod N`) trials recover exact `k_rec == k` with `[k_rec]G == Q` in `O(1)` scalar ops (`OLS` slope of `ln(ops)` vs `ln(N)` equal to `0.0000 <= 0.05 << 0.50`) [pcc:unverified].
- **P1.2 (Live `O(b)` concurrent `ROS` forgery):** Across all `24/24` (`100.0%`) curves (`12..22b`), opening `ell = ceil(log2 N)` concurrent sessions with binary-basis challenges `c_{j, 1} - c_{j, 0} == 2^j mod N` forges a valid `(ell + 1)`-th Schnorr signature `(R^*, c^*, s^*)` satisfying `[s^*]G == R^* + [c^*]Q` with `c^*` fresh (`c^* != c_{j, b_j}` for all `j`), with `OLS` slope of `ln(ops)` vs `ln(N)` in `[0.04, 0.16]` (centered near `0.08 << 0.50`) [pcc:unverified].

## Panel 2 — Positive Control B: Live Biased-Nonce Schnorr `LLL` / `HNP` Recovery

- **P2.1 (`100%` biased-nonce `HNP` key recovery beating Pollard rho):** Across `24` prime-order curves (`14..22b`), leaking the top `t = 4` MSBs (`r_i < N / 16`) across `d = 12` Schnorr signatures enables exact Kannan-embedding `LLL` recovery of `k_rec == k` on `24/24` (`100.0%`) curves with `OLS` slope of `ln(lll_steps)` vs `ln(N)` `< 0.25 << 0.50`, beating matched `W = 16` negation Pollard rho (`48/48` verified solves, `OLS in [0.44, 0.56]`) by `> 10x` in operation steps and wall time at `22b` [pcc:unverified].

## Panel 3A — Cold `E(F_p)` Perfect-`HVZK` Indistinguishability & Zero-Leakage Wall

- **P3A.1 (`100%` Schnorr verification & exact `HVZK` indistinguishability):** Across `28` cold prime-order curves (`12..18b`), `28,000/28,000` (`100.0%`) real unbiased Schnorr transcripts and `28,000/28,000` (`100.0%`) `k`-free `HVZK`-simulated transcripts satisfy `[s]G == R + [c]Q`; comparing real vs `HVZK`-simulated distributions across `(x(R), y(R), c, s)` yields pooled mean `AUC(real vs sim) in [0.49, 0.51]` and `0/28` curves distinguished at `|Z| > 3.5` [pcc:unverified].
- **P3A.2 (Zero transcript-to-`k` leakage):** Across all `28,000` real unbiased transcripts (`28` curves), transcript observables `(x(R), y(R), c, s)` exhibit zero mutual information with `k` (pooled mean `MI_bc <= 0.005` bits, pooled mean `AUC(transcript -> k_msb) in [0.49, 0.51]`, and `0/28` curves breaching `|Z| > 4.0`) [pcc:unverified].

## Panel 3B — Cold `E(F_p)` Passive Transcript / `ROS`-Without-Oracle / Unbiased-HNP Wall

- **P3B.1 (Zero cold key recoveries across all three probes):** On the `28` cold curves (`12..18b`), unbiased-nonce `LLL` (`r_i` uniform in `[0, N-1]`) recovers `0/28` keys, passive non-repeating Schnorr transcript algebra recovers `0/28` keys (`0/3,360` pairwise Pointcheval–Stern quotients, exact algebraic impossibility when `r_i != r_j`), and `HVZK`-self-simulated `ROS` linear combinations recover `0/28` cold keys (and forge `0/28` independent target hashes `H(R^*, m^*)`) [pcc:unverified].

## Panel 4 — E2E Head-to-Head Benchmarks

- **P4.1 (`W = 16` negation Pollard rho vs Schnorr attack arms):** `W = 16` negation Pollard rho solves `112/112` (`100.0%`) cold targets (`4` per curve across `28` curves `12..18b`) with verified `[k_rec]G == Q`, `O(1)` walk memory (`W = 16` points), and `OLS` ops scaling slope in `[0.44, 0.56]` (theoretical `0.50`), whereas Pointcheval–Stern (`24/24` control), interactive `ROS` (`24/24` forgery control), and `LLL` HNP (`24/24` biased control) each achieve `0/28` cold single-target key recoveries [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 formalization):** `lean/SchnorrZeroKnowledgeForkingRosEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, and standard axioms `[propext, Quot.sound]` only [pcc:unverified].
