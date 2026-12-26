# Preregistered Predictions — Wave 97C (`EXP-PPW1-001`)

**Study ID:** `PRIME-POLLARD-PM1-WILLIAMS-PP1-DUAL-SMOOTHNESS-EC-WALL-20261225`
**Date:** 2026-12-25 (preregistered prior to code execution)

Every quantitative prediction and threshold below is tagged `[pcc:unverified]`.

## Predictions

1. **P1 (Panel 1 — Live Pollard $p - 1$ & Williams $p + 1$ RSA Factoring + $\mathbb{F}_p^*$ / $T_2(\mathbb{F}_p)$ Pohlig–Hellman Positive Control A):**
   - On `16` $19$-smooth-$(p - 1)$ primes (`14b..26b`), Pollard $p - 1$ recovers `16/16` (`100.0%`) exact semiprime factors $M = p \cdot q$ (`28b..52b`), and $\mathbb{F}_p^*$ Pohlig–Hellman verifies `1,600/1,600` (`100.0%`) discrete logs with log-log OLS ops slope in `[0.00, 0.15]` ($\ll 0.50$) `[pcc:unverified]`.
   - On `16` $19$-smooth-$(p + 1)$ primes (`14b..26b`), Williams $p + 1$ (Lucas $V_m$ ladder) recovers `16/16` (`100.0%`) exact semiprime factors $M = p \cdot q$ (`28b..52b`), and $T_2(\mathbb{F}_p)$ Pohlig–Hellman verifies `1,600/1,600` (`100.0%`) discrete logs (plus Lucas trace parity) with log-log OLS ops slope in `[0.00, 0.15]` ($\ll 0.50$) `[pcc:unverified]`.

2. **P2 (Panel 2 — Live Smooth-$\#E$ $E(\mathbb{F}_p)$ Pohlig–Hellman Positive Control B):**
   - On `16` cyclic $19$-smooth-order elliptic curves $E(\mathbb{F}_p)$ (`14b..24b`), EC Pohlig–Hellman verifies `16/16` curves (`800/800` targets, `100.0%`) with log-log OLS ops slope in `[0.00, 0.15]` ($\ll 0.50$) `[pcc:unverified]`.

3. **P3 (Panel 3A — Unconditional Hasse Dual-Coprimality Wall):**
   - Across `48` prime-order curves (`16` $19$-smooth-$(p-1)$ + `16` $19$-smooth-$(p+1)$ + `16` generic-$p$, `12b..18b`), `48/48` (`100.0%`) satisfy $p \ge 17$, $N > (p + 1)/2$, $\gcd(N, p - 1) = 1$, and $\gcd(N, p + 1) = 1$, and `0/48` have embedding degree $k \in \{1, 2\}$ `[pcc:unverified]`.

4. **P4 (Panel 3B & 4 — Exact $O(\log p)$ $\mathbb{F}_p^*$ / $T_2(\mathbb{F}_p)$ Coordinate-Oracle Zero-Leakage Audit):**
   - On the `16` $19$-smooth-$(p-1)$ prime-order curves (`16,000` targets), exact $\mathbb{F}_p^*$ Pohlig–Hellman verifies `16,000/16,000` (`100.0%`) coordinate discrete logs $L_x = \operatorname{dlog}_{\mathbb{F}_p^*}(x([k]G))$ `[pcc:unverified]`.
   - On the `16` $19$-smooth-$(p+1)$ prime-order curves (`16,000` targets), exact $T_2(\mathbb{F}_p)$ Pohlig–Hellman verifies `16,000/16,000` (`100.0%`) Cayley-embedded coordinate discrete logs $L_{T_2} = \operatorname{dlog}_{T_2}(\phi_{\text{Cayley}}(x([k]G)))$ `[pcc:unverified]`.
   - Across all `32` smooth-prime prime-order curves, `0/32` exceed preregistered leakage thresholds ($|\text{AUC} - 0.5| > 0.070$, residue $\text{MI}_{\text{bc}}(L \bmod m; \text{LSB}(k)) > 0.025$ bits for $m \in \{2,3,5,7\}$, or $8 \times 8$ binned $\text{MI}_{\text{bc}} > 0.050$ bits), with pooled mean AUC in `[0.49, 0.51]`, pooled residue $\text{MI}_{\text{bc}} < 0.005$ bits, and `0/32` cold-probe recoveries `[pcc:unverified]`.

5. **P5 (Panel 3C & 4 — 3-Cohort Matched Pollard-Rho Difficulty Invariance):**
   - Across all `48` prime-order curves (`4` seeds/curve = `192` solves), $W = 16$ negation Pollard rho verifies `192/192` (`100.0%`) exact recoveries `[k_rec]G == Q` with peak RAM `< 2,048 B` (`O(1)`), per-cohort OLS ops slopes in `[0.44, 0.56]`, and `|Welch Z| < 2.0` across all `3` pairwise cohort comparisons (`smooth_(p-1)` vs `generic_p`, `smooth_(p+1)` vs `generic_p`, `smooth_(p-1)` vs `smooth_(p+1)`) `[pcc:unverified]`.

6. **P6 (Panel 5 — Zero-Dep Core Lean 4 Formalization):**
   - `lean/PollardPm1WilliamsPp1SmoothnessWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, no `axiom` or `native_decide`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.

## Falsification Criteria

The independence wall hypothesis is falsified if ANY of the following occur under valid execution:
- Any prime-order $E(\mathbb{F}_p)$ curve with $p \ge 17$ violates $\gcd(N, p - 1) = 1$ or $\gcd(N, p + 1) = 1$ `[pcc:unverified]`.
- Any smooth-prime curve exhibits statistically significant leakage above preregistered Bonferroni thresholds or non-zero cold-solve recovery rate above random chance `[pcc:unverified]`.
- Either smooth-prime cohort shifts matched $W = 16$ negation Pollard rho difficulty away from `generic_p` with `|Welch Z| >= 2.0` or OLS slope `< 0.44` `[pcc:unverified]`.
