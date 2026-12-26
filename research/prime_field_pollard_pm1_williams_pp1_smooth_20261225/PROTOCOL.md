# Preregistered Experimental Protocol — Wave 97C (`EXP-PPW1-001`)

**Study ID:** `PRIME-POLLARD-PM1-WILLIAMS-PP1-DUAL-SMOOTHNESS-EC-WALL-20261225`
**Date:** 2026-12-25
**Branch:** `research/prime-pollard-pm1-williams-pp1-smooth-20261225`

All quantitative parameters, sample counts, and expected scaling bounds in this protocol carry `[pcc:unverified]`.

## 1. Research Question

When a prime field $\mathbb{F}_p$ has a $19$-smooth multiplicative group order $p - 1$ (an NTT/FFT-friendly prime) or a $19$-smooth algebraic torus order $p + 1$ (a Williams/Lucas-friendly prime):
1. RSA moduli $M = p \cdot q$ factor in $O(B \log M)$ via Pollard's $p - 1$ algorithm or Williams's $p + 1$ algorithm `[pcc:unverified]`.
2. Discrete logarithms in $\mathbb{F}_p^*$ ($\# = p - 1$) or $T_2(\mathbb{F}_p)$ ($\# = p + 1$) collapse to $O(\log p)$ via Pohlig–Hellman, granting an **exact $O(\log p)$ discrete-log oracle** applicable directly to the affine $x$-coordinate $x([k]G)$ of EVERY point on an elliptic curve $E(\mathbb{F}_p)$ `[pcc:unverified]`.

We test whether base-prime smoothness of $p - 1$ or $p + 1$ leaks ANY bit of the secret scalar $k$ into prime-order $E(\mathbb{F}_p)$ ECDLP, or whether Hasse's unconditional dual-coprimality wall ($\gcd(N, p - 1) = \gcd(N, p + 1) = 1$ for every prime $p \ge 17$) completely decouples prime-order $E(\mathbb{F}_p)$ from both $\mathbb{F}_p^*$ and $T_2(\mathbb{F}_p)$ `[pcc:unverified]`.

## 2. Five-Panel Experimental Architecture

All random instances are generated deterministically from the immutable manifest `SEEDS.json` (`splitmix64-v1`, master seed `202612259703`). Smoothness bound is fixed at $B = 19$ (primes $\{2, 3, 5, 7, 11, 13, 17, 19\}$) `[pcc:unverified]`.

### Panel 1: Live Pollard $p - 1$ & Williams $p + 1$ RSA Factoring + $\mathbb{F}_p^*$ / $T_2(\mathbb{F}_p)$ Pohlig–Hellman Positive Control A
- **Cohort 1A (`16` $19$-smooth-$(p-1)$ primes, `14b..26b`):**
  - Pair each smooth-$(p-1)$ prime $p$ with a same-bitlength prime $q$ whose $q - 1$ has a prime factor $> \sqrt{q}$ to form $M = p \cdot q$ (`28b..52b`) `[pcc:unverified]`.
  - Run live Pollard $p - 1$ (iterative powering by $r^{e_r} \le 2^{\text{bits}}$ for $r \le 19$, checking $\gcd(a^E - 1, M)$) and verify `16/16` exact factor recovery $p \cdot q = M$ `[pcc:unverified]`.
  - Find an exact primitive root $g \in \mathbb{F}_p^*$ and solve `100` random targets per prime (`1,600` targets total) using exact Pohlig–Hellman; verify `1,600/1,600` satisfy $g^{x_{\text{rec}}} \equiv h \pmod p$ and $x_{\text{rec}} = x$, and compute the log-log OLS slope of field multiplications vs $\log_2 p$ `[pcc:unverified]`.
- **Cohort 1B (`16` $19$-smooth-$(p+1)$ primes, `14b..26b`):**
  - Pair each smooth-$(p+1)$ prime $p$ with a same-bitlength prime $q$ whose $q + 1$ has a prime factor $> \sqrt{q}$ to form $M = p \cdot q$ (`28b..52b`) `[pcc:unverified]`.
  - Run live Williams $p + 1$ (Montgomery Lucas-$V_m$ ladder with prime powers $r^{e_r} \le 2^{\text{bits}}$ for $r \le 19$, scanning small initial seeds $P \ge 3$ and checking $\gcd(V_E(P) - 2, M)$) and verify `16/16` exact factor recovery `[pcc:unverified]`.
  - Construct $\mathbb{F}_{p^2} = \mathbb{F}_p[\sqrt{\delta}]$ for a non-residue $\delta$, find an exact generator $\gamma \in T_2(\mathbb{F}_p)$ of order $p + 1$, and solve `100` random targets per prime (`1,600` targets total) via exact $T_2(\mathbb{F}_p)$ Pohlig–Hellman; verify `1,600/1,600` satisfy $\gamma^{x_{\text{rec}}} = h$ and Lucas trace identity $\operatorname{Tr}(\gamma^{x_{\text{rec}}}) \equiv V_{x_{\text{rec}}}(\operatorname{Tr}(\gamma)) \pmod p$, and compute OLS ops slope `[pcc:unverified]`.

### Panel 2: Live Smooth-$\#E$ $E(\mathbb{F}_p)$ Pohlig–Hellman Positive Control B
- Construct `16` cyclic $19$-smooth-order elliptic curves $E_{a,b}(\mathbb{F}_p)$ across `14b..24b` with provable exact group order $N = \#E(\mathbb{F}_p)$ (certified via generator $G$ of exact order $N > 4\sqrt{p}$ in the Hasse interval) `[pcc:unverified]`.
- Run live elliptic-curve Pohlig–Hellman on `50` targets per curve (`800` targets total); verify `800/800` exact recoveries $[k_{\text{rec}}]G = Q$ and $k_{\text{rec}} = k$, and compute OLS EC-ops slope vs $\log_2 N$ `[pcc:unverified]`.

### Panel 3: Core Prime-Field Dual-Smoothness Independence Wall (`48` Prime-Order Curves, `48,000` Targets)
Generate `3` bitlength-matched cohorts across `12b..18b` (`16` curves per cohort = `48` prime-order curves total, each with $b$ a quadratic non-residue mod $p$ so $x(Q) \neq 0$ for every affine point $Q \in E(\mathbb{F}_p)$) `[pcc:unverified]`:
1. `smooth_pm1`: $p - 1$ is $19$-smooth, $\#E(\mathbb{F}_p) = N$ prime.
2. `smooth_pp1`: $p + 1$ is $19$-smooth, $\#E(\mathbb{F}_p) = N$ prime.
3. `generic_p`: both $p - 1$ and $p + 1$ have a prime factor $> \sqrt{p}$, $\#E(\mathbb{F}_p) = N$ prime.

- **Panel 3A (Hasse Dual-Coprimality Audit):** Verify $p \ge 17$, $N$ prime, $2N > p + 1$, $\gcd(N, p - 1) = 1$, $\gcd(N, p + 1) = 1$, and $N \nmid (p^2 - 1)$ (embedding degree $k \notin \{1, 2\}$) on all `48/48` curves `[pcc:unverified]`.
- **Panel 3B (Exact $O(\log p)$ $\mathbb{F}_p^*$ & $T_2(\mathbb{F}_p)$ Coordinate-Oracle Zero-Leakage Audit):**
  - Draw `1,000` deterministic uniform secrets $k_i \in [1, N-1]$ per curve (`48,000` targets total; `32,000` on smooth-prime curves) `[pcc:unverified]`.
  - On `smooth_pm1` (`16,000` targets): compute exact $L_i = \operatorname{dlog}_{\mathbb{F}_p^*}(x([k_i]G)) \in [0, p-2]$ in $O(\log p)$ via PH and verify $g^{L_i} \equiv x([k_i]G) \pmod p$ (`16,000/16,000`) `[pcc:unverified]`.
  - On `smooth_pp1` (`16,000` targets): embed $x([k_i]G)$ bijectively into $T_2(\mathbb{F}_p) \setminus \{-1\}$ via the Cayley map $\phi_{\text{Cayley}}(x) = \frac{1 + x\sqrt{\delta}}{1 - x\sqrt{\delta}}$, compute exact $L_i = \operatorname{dlog}_{T_2}(\phi_{\text{Cayley}}(x([k_i]G))) \in [0, p]$ in $O(\log p)$ via PH, and verify $\gamma^{L_i} = \phi_{\text{Cayley}}(x([k_i]G))$ and Lucas trace parity (`16,000/16,000`) `[pcc:unverified]`.
  - On `generic_p` (`16,000` targets): compute identical leakage metrics on raw coordinate $x([k_i]G)$ as a matched control `[pcc:unverified]`.
  - Measure on every curve: exact Mann–Whitney ROC AUC predicting $\text{LSB}(k_i)$ from $L_i$, Miller–Madow bias-corrected mutual information $\text{MI}_{\text{bc}}(L_i \bmod m; \text{LSB}(k_i))$ for $m \in \{2, 3, 5, 7\}$, $8 \times 8$ binned $\text{MI}_{\text{bc}}(L_i; k_i)$, and Pearson $|r(L_i, k_i)|$ `[pcc:unverified]`.
- **Panel 3C (3-Cohort Matched Pollard-Rho Difficulty Invariance):**
  - Run matched $W = 16$ negation Pollard rho (`4` seeds/curve = `64` solves/cohort = `192` solves total) with exact verification $[k_{\text{rec}}]G = Q$ and $k_{\text{rec}} = k$ `[pcc:unverified]`.
  - Compute per-cohort OLS slope of $\log_2(\text{ec\_ops})$ vs $\log_2 N$, normalized cost $S = \text{ec\_ops} / \sqrt{N}$, peak memory bytes, and all `3` pairwise Welch $Z$-statistics on $S$ `[pcc:unverified]`.

### Panel 4: End-to-End Live Comparison & Cold Coordinate-Oracle Probe
- Compare all `5` live engines side-by-side (`pollard_pm1_rsa_and_fpstar_ph_o1`, `williams_pp1_rsa_and_t2_ph_o1`, `smooth_ec_ph_o1`, `prime_ec_pollard_rho_3cohort`, `smooth_prime_ec_fpstar_t2_dlog_probe`) `[pcc:unverified]`.
- On each of the `32` smooth-prime prime-order curves, run a cold-target direct-map probe checking whether linear/affine combinations of exact $L_Q = \operatorname{dlog}(x(Q))$ and $L_G = \operatorname{dlog}(x(G))$ modulo $N$ (including $L_Q$, $-L_Q$, $L_Q \cdot L_G^{-1}$, $L_Q - L_G$) recover $k$ `[pcc:unverified]`.

### Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 120` Public Theorems)
Formalize in `lean/PollardPm1WilliamsPp1SmoothnessWall.lean` (`leanprover/lean4:v4.34.1`, zero external packages, `0 sorry`, `[propext, Quot.sound]` only):
1. Pollard $p - 1$ divisibility and non-trivial RSA factor extraction.
2. Williams $p + 1$ Lucas $V_n$ recurrence, quadratic norm-1 ring $\mathbb{Z}[\sqrt{D}]$, exact composition law $V_m(V_n(P)) = V_{m n}(P)$, Cayley norm-1 identity, and RSA factor extraction.
3. Sharp unconditional Hasse dual-coprimality theorem for EVERY prime $p \ge 17$: $2 N > p + 1$, $\gcd(N, p - 1) = 1$, $\gcd(N, p + 1) = 1$, $\gcd(N, p^2 - 1) = 1$, plus explicit tightness witness at $p = 13, N = 7$.
4. Unconditional homomorphism vanishing $\mathrm{Hom}(E(\mathbb{F}_p), \mathbb{F}_p^*) = \{1\}$, $\mathrm{Hom}(E(\mathbb{F}_p), T_2(\mathbb{F}_p)) = \{1\}$, and $\mathrm{Hom}(E(\mathbb{F}_p), \mathbb{F}_{p^2}^*) = \{1\}$.
5. Generic $\Omega(\sqrt{N})$ collision lower bound vs $B$-smooth Pohlig–Hellman cost, plus concrete certifications for `secp256k1`, BabyBear, Goldilocks, and Mersenne primes `[pcc:unverified]`.

## 3. Implementation & Gate Discipline

- **Rust crate (`native/`):** zero external dependencies, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `timeout 15 cargo test --release` `< 2 s`, `timeout 30` binary wall time `< 5 s` (strictly `< 20 s`) `[pcc:unverified]`.
- **Lean 4 (`lean/`):** zero external dependencies, `lake build` `< 15 s`, `>= 120` public constructive theorems, `0 sorry`, axioms `[propext, Quot.sound]` only `[pcc:unverified]`.
- **Three-commit hygiene:** Commit 1 (protocol/predictions/seeds/spec/ACTIVE `[ ]`), Commit 2 (Rust + Lean verified), Commit 3 (clean-tree `benchrec` `commit_dirty: false`, Otto `verify` + `audit --reverify` + `lint-prose`, `REPORT.{md,svg,pdf}` `< 64 KiB`, `ACTIVE.md` `[x]`, clean build dirs, `prepush_research_gate.py` `STATUS: OK`) `[pcc:unverified]`.
