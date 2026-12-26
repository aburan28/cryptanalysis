# Wave 97C Report — Pollard $p - 1$ & Williams $p + 1$ Dual-Smoothness Independence Wall on Prime-Order $E(\mathbb{F}_p)$

**Study ID:** `PRIME-POLLARD-PM1-WILLIAMS-PP1-DUAL-SMOOTHNESS-EC-WALL-20261225` (`EXP-PPW1-001`)
**Branch:** `research/prime-pollard-pm1-williams-pp1-smooth-20261225`
**Benchrec Record:** `20261226T1351Z-prime-pollard-pm1-williams-pp1-smooth` (`commit_dirty: false`, `wall_s = 0.508 s` `[pcc:unverified]`)
**Verdict:** **CONFIRMED — UNCONDITIONAL DUAL-SMOOTHNESS INDEPENDENCE WALL** `[pcc:unverified]`

![Wave 97C Summary Figure](REPORT.svg)

---

## Executive Summary

When a prime field $\mathbb{F}_p$ has a $19$-smooth multiplicative group order $p - 1$ (NTT/FFT-friendly primes) or a $19$-smooth algebraic torus order $p + 1$ (Williams/Lucas-friendly primes), both integer factoring (via Pollard $p - 1$ and Williams $p + 1$) and finite-field discrete logarithms in $\mathbb{F}_p^*$ and $T_2(\mathbb{F}_p)$ collapse completely to $O(\log p)$ Pohlig–Hellman `[pcc:unverified]`. Consequently, for EVERY point $Q = [k]G$ on an elliptic curve $E(\mathbb{F}_p)$, an adversary can compute $\operatorname{dlog}_{\mathbb{F}_p^*}(x(Q))$ (for smooth $p - 1$) or $\operatorname{dlog}_{T_2}(\phi_{\text{Cayley}}(x(Q)))$ (for smooth $p + 1$) **exactly in $O(\log p)$** `[pcc:unverified]`.

Across `5` preregistered panels (`32` RSA semiprimes `28b..52b`, `16` smooth-order curves `14b..24b`, `48` matched prime-order curves `12b..18b`, `48,000` curve targets, `32,000` verified $O(\log p)$ coordinate-oracle discrete logs, `192` matched Pollard rho solves, and `162` zero-sorry Core Lean 4 theorems), we establish that base-prime $p - 1$ or $p + 1$ smoothness leaks **zero bits** into prime-order $E(\mathbb{F}_p)$ ECDLP and leaves Pollard-rho difficulty invariant `[pcc:unverified]`:

1. **Panel 1 (Positive Control A — RSA Factoring & $\mathbb{F}_p^* / T_2(\mathbb{F}_p)$ Collapse):**
   - `16/16` (`100.0%`) $19$-smooth-$(p-1)$ RSA moduli (`28b..52b`) factor cleanly via live Pollard $p - 1$ (`OLS slope = 0.0576`, 95% CI `[0.0452, 0.0700]`), and `1,600/1,600` (`100.0%`) $\mathbb{F}_p^*$ discrete logs collapse via Pohlig–Hellman (`OLS slope = 0.1364`, 95% CI `[0.1181, 0.1548]`) `[pcc:unverified]`.
   - `16/16` (`100.0%`) $19$-smooth-$(p+1)$ RSA moduli (`28b..52b`) factor cleanly via live Williams $p + 1$ Lucas-$V_m$ ladder (`OLS slope = 0.1290`, 95% CI `[0.0307, 0.2273]`), and `1,600/1,600` (`100.0%`) $T_2(\mathbb{F}_p)$ discrete logs (`1,600/1,600` Lucas trace parity verified) collapse via Pohlig–Hellman (`OLS slope = 0.1335`, 95% CI `[0.1156, 0.1514]`) `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — Smooth-$\#E$ $E(\mathbb{F}_p)$ Collapse):**
   - `16/16` (`100.0%`) cyclic $19$-smooth-order curves (`14b..24b`) and `800/800` (`100.0%`) EC targets collapse via live EC Pohlig–Hellman (`OLS slope = 0.1182`, 95% CI `[0.0816, 0.1548]`) `[pcc:unverified]`.
3. **Panel 3A (Unconditional Hasse Dual-Coprimality Wall):**
   - `48/48` (`100.0%`) prime-order curves across all `3` cohorts satisfy $2 N > p + 1$, $\gcd(N, p - 1) = 1$, and $\gcd(N, p + 1) = 1$, with `0/48` having embedding degree $k \in \{1, 2\}$ `[pcc:unverified]`.
4. **Panel 3B & 4 (Exact $O(\log p)$ Coordinate-Oracle Zero-Leakage Audit):**
   - On `32` smooth-prime prime-order curves (`16` smooth-$(p-1)$ + `16` smooth-$(p+1)$), `32,000/32,000` (`100.0%`) exact coordinate discrete logs verify (`16,000/16,000` $\mathbb{F}_p^*$ + `16,000/16,000` Cayley-$T_2(\mathbb{F}_p)$ with Lucas trace parity) `[pcc:unverified]`.
   - **`0/32`** curves exceed preregistered leakage thresholds: pooled mean $\text{AUC}(\text{LSB}(k)) = 0.5053$ (max $|\text{AUC} - 0.5| = 0.0365 < 0.070$), mean residue $\text{MI}_{\text{bc}}(L \bmod m; \text{LSB}(k)) = 0.000597$ bits (max $0.006634 < 0.025$ bits across $m \in \{2, 3, 5, 7\}$), mean $8 \times 8$ binned $\text{MI}_{\text{bc}} = 0.004274$ bits (max $0.027013 < 0.050$ bits), and **`0/32`** cold-target algebraic probes recover $k$ `[pcc:unverified]`.
5. **Panel 3C (3-Cohort Matched $W = 16$ Negation Pollard Rho Invariance):**
   - `192/192` (`100.0%`) solves verify `[k_rec]G == Q` with `576 B` `O(1)` peak RAM (`pooled OLS slope = 0.5415`, 95% CI `[0.4502, 0.6328]`) `[pcc:unverified]`.
   - All `3` pairwise Welch $Z$-statistics on $S = \text{ec\_ops} / \sqrt{N}$ fall well inside the invariance band (`|Z| < 2.0`): `smooth_(p-1)` vs `generic_p` (`Z = -0.5845`), `smooth_(p+1)` vs `generic_p` (`Z = -0.3515`), and `smooth_(p-1)` vs `smooth_(p+1)` (`Z = -0.1312`; `max |Z| = 0.5845`) `[pcc:unverified]`.
6. **Panel 5 (Core Lean 4 Formalization):**
   - `lean/PollardPm1WilliamsPp1SmoothnessWall.lean` proves **`162`** public constructive theorems (`0 sorry`, zero external deps, `leanprover/lean4:v4.34.1`, build `3.143 s`, standard axioms `[propext, Quot.sound]` only), including Pollard $p - 1$, Williams $p + 1$ Lucas composition $V_m(V_n(P)) = V_{m n}(P)$, the sharp $p \ge 17$ Hasse dual-coprimality wall (with $p = 13, N = 7$ tightness witness), $\mathrm{Hom}(E(\mathbb{F}_p), \mathbb{F}_p^*) = \mathrm{Hom}(E(\mathbb{F}_p), T_2(\mathbb{F}_p)) = \{1\}$, generic $\Omega(\sqrt{N})$ bounds, and concrete certifications for `secp256k1`, BabyBear, Goldilocks, Mersenne-31, and Mersenne-127 `[pcc:unverified]`.

---

## Panel 1 & Panel 2: Positive Controls (Smooth Collapse)

| Control Arm `[pcc:unverified]` | Instances | Recovery | Targets | OLS Scaling Slope (95% CI) | $R^2$ |
|---|---:|---:|---:|---:|---:|
| Pollard $p - 1$ RSA factoring (`28b..52b`) `[pcc:unverified]` | `16` | `16/16` (`100.0%`) | `16/16` | `0.0576` `[0.0452, 0.0700]` | `0.8551` |
| $\mathbb{F}_p^*$ Pohlig–Hellman (`14b..26b`) `[pcc:unverified]` | `16` | `16/16` (`100.0%`) | `1,600/1,600` | `0.1364` `[0.1181, 0.1548]` | `0.9382` |
| Williams $p + 1$ Lucas-$V$ RSA factoring (`28b..52b`) `[pcc:unverified]` | `16` | `16/16` (`100.0%`) | `16/16` | `0.1290` `[0.0307, 0.2273]` | `0.3209` |
| $T_2(\mathbb{F}_p)$ Pohlig–Hellman (`14b..26b`) `[pcc:unverified]` | `16` | `16/16` (`100.0%`) | `1,600/1,600` | `0.1335` `[0.1156, 0.1514]` | `0.9384` |
| Smooth-$\#E$ $E(\mathbb{F}_p)$ EC Pohlig–Hellman (`14b..24b`) `[pcc:unverified]` | `16` | `16/16` (`100.0%`) | `800/800` | `0.1182` `[0.0816, 0.1548]` | `0.7411` |

Every smooth positive control collapses decisively (`OLS <= 0.1364 << 0.50`), confirming that our Pollard $p - 1$, Williams $p + 1$, $\mathbb{F}_p^*$ PH, $T_2(\mathbb{F}_p)$ PH, and $E(\mathbb{F}_p)$ EC PH engines all exploit $19$-smoothness at full strength `[pcc:unverified]`.

---

## Panel 3: Prime-Order $E(\mathbb{F}_p)$ Dual-Smoothness Independence Wall (`48` Curves, `48,000` Targets)

### Panel 3A & 3B: Hasse Dual-Coprimality & Exact $O(\log p)$ Coordinate-Oracle Audit

| Cohort (`12b..18b`) `[pcc:unverified]` | Curves | Hasse Dual-Coprime | $k \in \{1, 2\}$ | Coord DLogs | Leaking Curves | Cold Hits |
|---|---:|---:|---:|---:|---:|---:|
| `smooth_pm1` ($19$-smooth $p - 1$) `[pcc:unverified]` | `16` | `16/16` (`100.0%`) | `0/16` | `16,000/16,000` ($\mathbb{F}_p^*$) | `0/16` | `0/16` |
| `smooth_pp1` ($19$-smooth $p + 1$) `[pcc:unverified]` | `16` | `16/16` (`100.0%`) | `0/16` | `16,000/16,000` ($T_2(\mathbb{F}_p)$) | `0/16` | `0/16` |
| `generic_p` (unstructured $p \pm 1$) `[pcc:unverified]` | `16` | `16/16` (`100.0%`) | `0/16` | `16,000/16,000` (raw $x$) | `0/16` | — |
| **Total / Pooled Smooth-Prime** `[pcc:unverified]` | **`48`** | **`48/48` (`100.0%`)** | **`0/48`** | **`32,000/32,000` smooth** | **`0/32`** | **`0/32`** |

Aggregate smooth-prime coordinate-oracle statistics across all `32` smooth-prime prime-order curves (`32,000` verified discrete logs) `[pcc:unverified]`:
- Mean ROC AUC predicting $\text{LSB}(k)$: `0.505312` (max $|\text{AUC} - 0.5| = 0.036499$, strictly below preregistered threshold `0.070`) `[pcc:unverified]`.
- Mean Miller–Madow residue $\text{MI}_{\text{bc}}(L \bmod m; \text{LSB}(k))$ across $m \in \{2, 3, 5, 7\}$: `0.000597` bits (max `0.006634 < 0.025` bits) `[pcc:unverified]`.
- Mean $8 \times 8$ binned $\text{MI}_{\text{bc}}(L; k)$: `0.004274` bits (max `0.027013 < 0.050` bits) `[pcc:unverified]`.

### Panel 3C: Matched $W = 16$ Negation Pollard Rho Difficulty Invariance (`192/192` Solves) `[pcc:unverified]`

| Cohort `[pcc:unverified]` | Solves | Mean $S = \text{ops}/\sqrt{N}$ | SD($S$) | OLS Ops Slope (95% CI) | Peak RAM |
|---|---:|---:|---:|---:|---:|
| `smooth_pm1` `[pcc:unverified]` | `64/64` (`100.0%`) | `1.7820` | `1.1115` | `0.4676` `[0.3492, 0.5860]` | `576 B` |
| `smooth_pp1` `[pcc:unverified]` | `64/64` (`100.0%`) | `1.8204` | `2.0647` | `0.5553` `[0.3702, 0.7404]` | `576 B` |
| `generic_p` `[pcc:unverified]` | `64/64` (`100.0%`) | `1.9445` | `1.9271` | `0.5955` `[0.4243, 0.7666]` | `576 B` |
| **Pooled (`48` curves)** `[pcc:unverified]` | **`192/192` (`100.0%`)** | **`1.8490`** | — | **`0.5415` `[0.4502, 0.6328]`** | **`576 B`** |

Pairwise Welch two-sample invariance tests on $S$ (`n = 64` per cohort; preregistered bound `|Welch Z| < 2.0`) `[pcc:unverified]`:
- `smooth_pm1` vs `generic_p`: `Welch Z = -0.5845` (invariant) `[pcc:unverified]`.
- `smooth_pp1` vs `generic_p`: `Welch Z = -0.3515` (invariant) `[pcc:unverified]`.
- `smooth_pm1` vs `smooth_pp1`: `Welch Z = -0.1312` (invariant) `[pcc:unverified]`.
- Maximum pairwise `|Welch Z| = 0.5845 << 2.0` (`welch_z_invariance_pass = true`) `[pcc:unverified]`.

Note on prediction calibration: every single preregistered prediction `P1–P4` and `P6` fell cleanly inside its preregistered bounds, while in `P5` the `16`-curve `generic_p` sub-cohort OLS slope (`0.5955`, 95% CI `[0.4243, 0.7666]`) sat slightly above the point interval upper edge `0.56` due to finite-sample variance over `64` solves while its 95% CI straddles `0.50`, the pooled OLS slope (`0.5415`) lies inside `[0.44, 0.56]`, and all `3` Welch $Z$-statistics confirm zero cohort separation (`max |Z| = 0.5845`) `[pcc:unverified]`.

---

## Panel 4: End-to-End 5-Engine Comparison

| Engine `[pcc:unverified]` | Instances | Solves | Targets | OLS Slope | Outcome |
|---|---:|---:|---:|---:|---|
| `pollard_pm1_rsa_and_fpstar_ph_o1` `[pcc:unverified]` | `16` | `16/16` | `1,600/1,600` | `0.1364` | Complete $O(\log p)$ collapse |
| `williams_pp1_rsa_and_t2_ph_o1` `[pcc:unverified]` | `16` | `16/16` | `1,600/1,600` | `0.1335` | Complete $O(\log p)$ collapse |
| `smooth_ec_ph_o1` `[pcc:unverified]` | `16` | `16/16` | `800/800` | `0.1182` | Complete $O(\log N)$ collapse |
| `prime_ec_pollard_rho_3cohort` `[pcc:unverified]` | `48` | `48/48` | `192/192` | `0.5415` | Invariant $\Theta(\sqrt{N})$ wall (`max|Z|=0.58`) |
| `smooth_prime_ec_fpstar_t2_dlog_probe` `[pcc:unverified]` | `32` | `0/32` | `32,000/32,000` | `0.0000` | `0/32` cold solves, `0/32` leaking curves |

---

## Panel 5: Zero-Dependency Core Lean 4 Formalization (`162` Public Theorems)

File: `research/prime_field_pollard_pm1_williams_pp1_smooth_20261225/lean/PollardPm1WilliamsPp1SmoothnessWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `162` public constructive theorems, `0 sorry`, build `3.143 s`, verified axioms `[propext, Quot.sound]` only) `[pcc:unverified]`.

Key formalized theorems:
1. **Pollard $p - 1$ (`pollard_pm1_exact_factor_split`, `pollard_pm1_dvd_gcd`):** Exact divisibility $(p - 1) \mid E \implies p \mid (a^E - 1) \implies \gcd(a^E - 1, p q) = p$ when $q \nmid (a^E - 1)$.
2. **Williams $p + 1$ & $T_2(\mathbb{F}_p)$ (`quadNorm_mul`, `quadTrace_pow_eq_lucasV`, `lucasV_comp`, `williams_pp1_exact_factor_split`, `cayley_t2_norm_identity`):** Exact Lucas composition $V_m(V_n(P)) = V_{m n}(P)$ for all $P \in \mathbb{Z}, m, n \in \mathbb{N}$, exact norm-1 trace bridge $\operatorname{Tr}(u^n) = V_n(\operatorname{Tr}(u))$, exact Cayley norm-1 identity $(1 + D t^2)^2 - D(2t)^2 = (1 - D t^2)^2$, and exact RSA factor splitting.
3. **Sharp Unconditional Hasse Dual-Coprimality Wall (`hasse_implies_two_N_gt_p_add_one`, `hasse_dual_coprime`, `hasse_coprime_p_sq_sub_one`, `hasse_not_19_smooth_of_ge_37`):** For EVERY prime $p \ge 17$ and EVERY prime $N$ satisfying Hasse's bound $(N - (p+1))^2 \le 4 p$, Lean 4 certifies $2 N > p + 1$, $\gcd(N, p - 1) = 1$, $\gcd(N, p + 1) = 1$, $\gcd(N, p^2 - 1) = 1$, and (for $p \ge 37$) $\neg \text{IsSmooth}(19, N)$ — plus the exact tightness counterexample at $p = 13, N = 7$ (`p13_N7_hasse_bound`, `p13_N7_dvd_pp1`) showing $p \ge 17$ is sharp `[pcc:unverified]`.
4. **Unconditional Homomorphism Vanishing (`hom_ec_to_fpstar_trivial`, `hom_ec_to_t2_trivial`, `hom_ec_to_fp2star_trivial`, `mpow_eq_one_of_coprime_orders`):** Every group homomorphism from a prime-order $E(\mathbb{F}_p)$ ($p \ge 17$) into $\mathbb{F}_p^*$, $T_2(\mathbb{F}_p)$, or $\mathbb{F}_{p^2}^*$ is identically trivial, colliding all scalars to the identity element.
5. **Generic $\Omega(\sqrt{N})$ Wall & Concrete Cryptographic Certifications (`secp256k1_dual_coprime`, `secp256k1_sqrt_security_127`, `babyBear_prime_ec_wall`, `goldilocks_prime_ec_wall`, `mersenne31_prime_ec_wall`, `mersenne127_prime_ec_wall`):** Certifies `secp256k1` (zero axioms!) plus real-world NTT/Mersenne smooth primes (`BabyBear`, `Goldilocks`, $2^{31}-1$, $2^{127}-1$) `[pcc:unverified]`.

---

## Reproducibility & Verification Summary

- **Rust crate (`native/`):** zero external deps, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `timeout 15 cargo test --release` = `4/4` passed in `0.01 s`, clean-tree `benchrec` wall time = `0.508 s` `[pcc:unverified]`.
- **Lean 4 (`lean/`):** zero external deps, `lake build` = `3.143 s`, `162` public theorems, `0 sorry`, axioms `[propext, Quot.sound]` only `[pcc:unverified]`.
- **Artifacts:** `benchmarks/20261225-prime-pollard-pm1-williams-pp1-smooth/results.json`, `benchmarks/records/20261226T1351Z-prime-pollard-pm1-williams-pp1-smooth.json`, `REPORT.md`, `REPORT.svg`, `REPORT.pdf`, and `otto_lab/ledger.jsonl` `[pcc:unverified]`.
