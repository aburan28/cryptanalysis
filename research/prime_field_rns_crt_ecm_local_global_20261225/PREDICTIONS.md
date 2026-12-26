# Pre-Registered Predictions (`PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Live Lenstra `ECM` Factorization over `Z/MZ`):** Across all `24` composite moduli `M = q_1 * q_2` (`24b..44b`, `12` balanced semiprimes and `12` smooth-factor targets), zero-dep stage-1 Lenstra `ECM` achieves **`24/24` (`100.0%`)** exact nontrivial factorizations (`1 < q_1 < M`, `q_1 * q_2 == M`) with empirical OLS log-log group-step scaling slope strictly **`< 0.35 << 0.50`** in $\log_2(M)$, decisively below matched odd trial division (`~0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Fewer than `24/24` exact factorizations, any wall hang, or `ECM` OLS slope `>= 0.35` `[pcc:unverified]`.

- **P2 (Positive Control B — Live Multi-Prime `E(Z/MZ)` CRT-Split DLP Collapse):** Across all `24` multi-prime composite curves $E(\mathbb{Z}/M\mathbb{Z})$ ($M = q_1 q_2 q_3$, `21b..33b`), both `crt_split_ezmz_control` and `unsplit_ezmz_rho` verify **`24/24` (`100.0%`)** exact `[k_rec]G == Q mod M`. `crt_split_ezmz_control` achieves OLS group-op slope **`< 0.25 << 0.50`** in $\log_2(M)$ (theoretical `~1/6 = 0.167`) vs `~0.50` for `unsplit_ezmz_rho`, delivering **`10x..500x+`** live speedups across `21b..33b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Fewer than `24/24` verified solves or CRT-split OLS slope `>= 0.25` `[pcc:unverified]`.

- **P3 (Panel 3A — Prime-Field Zero-Divisor Rigidity):** Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`, `> 100,000` `ECM`-style `[B!]P mod p` group steps), the count of nontrivial $\gcd(\text{denom}, p)$ splits is **identically `0`** (`100.0%` $\gcd \in \{1, p\}$), contrasting sharply with `24/24` (`100.0%`) zero-divisor factor extractions over composite $\mathbb{Z}/M\mathbb{Z}$ (`[pcc:unverified]`).

- **P4 (Panel 3B — Auxiliary-Modulus `q != p` Wrap-Around Non-Commutativity & Zero Leakage):** Across all `280` `(curve, q)` pairs ($q \in \{11, 13, 17, 19, 23, 29, 31, 37, 41, 43\}$):
  - Naive integer reduction `(x(Q) mod q, y(Q) mod q)` violates the Weierstrass curve equation on **`> 90%`** (`~95.6%`, matching $1 - \text{mean}(1/q)$) of `28,000` cold points (`[pcc:unverified]`).
  - Exact CRT-repaired curve lifts (`28,000` valid local discrete logs $k_q$ on $E_{\text{lift}}(\mathbb{F}_q)$) exhibit zero correlation with $k \bmod N$: **`AUC in [0.493, 0.507]`**, bias-corrected **`MI_bc <= 0.0002` bits**, and **`0/28`** multi-prime CRT reconstructions recover $k$ (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If `AUC` falls outside `[0.485, 0.515]` with `MI_bc > 0.001` bits or `>= 1/28` cold CRT lift reconstructions recover $k$ `[pcc:unverified]`.

- **P5 (Panel 4 — Exact `RNS` Representation vs Native `F_p` Rho):** Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves $\times$ `4` seeds (`112` solves), both `pollard_rho_w16_neg_fp` and `rns_arith_rho_w16_fp` (`4`-prime Garner RNS basis `{1009, 1013, 1019, 1021}`) achieve **`112/112` (`100.0%`)** verified `[k_rec]G == Q` solves with **`1.0000x` exact group-op parity** on every solve and identical OLS slope **`~0.50`** (`[0.45, 0.55]`), while `rns_arith_rho_w16_fp` incurs a strict **`> 3x`** `fmul`/basis-extension overhead, and `rns_crt_local_lift_probe` achieves **`0/28`** cold recoveries (`[pcc:unverified]`).

- **P6 (Panel 5 — Core Lean 4 Formalization):** `lean/RnsCrtEcmLocalGlobalWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 105`** public constructive theorems, **`0 sorry`**, zero external dependencies, and standard axioms only, certifying CRT ring splitting, prime-field zero-divisor impossibility, $\bmod p$ wrap-around non-commutativity, CRT-split vs prime-field complexity dichotomy, and `RNS` representation invariance (`[pcc:unverified]`).
