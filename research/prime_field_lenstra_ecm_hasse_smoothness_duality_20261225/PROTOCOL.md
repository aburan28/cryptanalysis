# Study Protocol: Wave 71D — Lenstra's ECM vs Hasse-Interval Smoothness & Tate Isogeny-Class Rigidity Duality (`PRIME-LENSTRA-ECM-HASSE-SMOOTHNESS-DUALITY-20261225`)

- **Study ID:** `PRIME-LENSTRA-ECM-HASSE-SMOOTHNESS-DUALITY-20261225`
- **Spec ID:** `EXP-PLEH-001`
- **Branch:** `research/prime-lenstra-ecm-hasse-smoothness-duality-20261225`
- **Preregistered Seeds:** `SEEDS.json` (`splitmix64-v1`, master seed `202612257104`)
- **Evidence Hygiene:** All empirical quantities, scaling exponents, ratios, and findings are tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Core Scientific Question

**Lenstra's Elliptic Curve Method (`ECM`)** exploits elliptic curves over $\mathbb{Z}/M\mathbb{Z}$ to factor composite integers $M = q_1 q_2$ in subexponential $L_q[1/2, \sqrt{2}]$ time—decisively beating $O(\sqrt{q})$ Brent Pollard-$\rho$ factoring—by repeatedly randomizing the curve $E_a$ until the hidden group order $\#E_a(\mathbb{F}_q)$ lands on a $B$-smooth integer inside the Hasse interval $[q + 1 - 2\sqrt{q}, q + 1 + 2\sqrt{q}]$.

Why does this **exact same elliptic-curve smoothness engine** deliver subexponential $L_q[1/2]$ integer factoring (and polynomial/sub-$\sqrt{p}$ discrete-log solves on $B$-smooth curves $E_{\text{smooth}}(\mathbb{F}_p)$ over the same prime field $\mathbb{F}_p$), yet yield **zero** sub-$O(\sqrt{N})$ speedup for fixed prime-order $E(\mathbb{F}_p)$ ECDLP?

We measure both sides live over identical prime fields $\mathbb{F}_p$ in zero-dependency `#![forbid(unsafe_code)]` Rust and formally certify the **Curve-Randomization vs Tate Isogeny-Class Rigidity Duality** in zero-dependency core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`).

## 2. Experimental Panels & Frozen Parameters

All random choices are deterministically generated from `SEEDS.json` using `splitmix64-v1`.

### Panel 1 — Positive Control: Live Stage-1 + Stage-2 Montgomery Lenstra `ECM` vs Brent Pollard-Rho & Pollard `p - 1` (`24..44b`)

1. **Balanced Semiprime Scaling Panel (`44` instances):**
   - Bit lengths `24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44` (`4` balanced semiprimes per bit length; $q_1, q_2$ are $12..22\text{b}$ distinct primes with $q_{\min}/\sqrt{M} \in [0.72, 0.98]$).
   - **Solvers (exact modular-op accounting `ops = mod_muls + gcd_calls`):**
     - `ecm_stage12`: Projective Montgomery $x$-only (`xDBL`/`xADD`) Suyama torsion-12 curve family with Stage-1 prime-power ladder up to $B_1(b_M)$ and Stage-2 baby-step/giant-step prime-difference continuation up to $B_2(b_M)$ (with batch normalization / projective cross-difference accumulation and single Stage-2 `gcd`). The $(B_1, B_2, D)$ schedule in `SEEDS.json` depends strictly on $\text{bits}(M)$, never on hidden factors $q_1, q_2$.
     - `pollard_rho_brent`: Brent's cycle-finding Pollard-$\rho$ factoring ($f(x) = x^2 + c \bmod M$, batched product `gcd` every `32` steps with exact fallback recovery).
   - **Verification:** `100.0%` (`44/44`) exact non-trivial factor recovery ($1 < f < M$ and $M \bmod f = 0$) for both solvers, plus `3` timing repeats per instance.
2. **`p - 1`-Smooth vs Safe-Prime Control Panel (`12` instances, `32, 36, 40b`):**
   - `6` `$p - 1$`-smooth semiprimes ($q_1 - 1$ is $97$-smooth) and `6` safe-prime semiprimes (both $q_1 = 2r_1 + 1$ and $q_2 = 2r_2 + 1$ with $r_1, r_2$ prime, so neither $q_i - 1$ is smooth).
   - Run `pollard_pm1` (Stage 1 + Stage 2 with $B_1 = 120, B_2 = 600$) alongside `ecm_stage12` and `pollard_rho_brent`.
   - Verify `pollard_pm1` recovers `6/6` `$p - 1$`-smooth semiprimes in $O(B_1)$ ops, stalls (`0/6`) on safe-prime semiprimes due to fixed multiplicative group order $\#\mathbb{F}_q^* = q - 1$, whereas `ecm_stage12` recovers `6/6` safe-prime semiprimes via curve randomization.

### Panel 2 — Hasse-Interval Smooth-Curve Density (`ECM` Engine) vs Tate Isogeny-Class Rigidity & `Hom(E, E_smooth) = {0}` (`14..24b`)

Across **`16`** prime fields $\mathbb{F}_p$ spanning `14..24b` (`[14, 14, 16, 16, 18, 18, 19, 20, 20, 21, 22, 22, 23, 23, 24, 24]`):
1. **Hasse-Interval $B$-Smoothness Census (`u in {2, 3, 4}`, $B = \lceil p^{1/u} \rceil$):**
   - Sample `1,000` random nonsingular short-Weierstrass curves $E_{a,b}: y^2 = x^3 + ax + b$ over each $\mathbb{F}_p$ (`16,000` curves total).
   - Compute exact $\#E_{a,b}(\mathbb{F}_p)$ via verified Shanks–Mestre BSGS on $(E, E^t)$ (unit-tested against exact Legendre-symbol enumeration on small primes).
   - Measure exact empirical $B$-smoothness fraction at $u \in \{2, 3, 4\}$ and compare against Dickman's function $\rho(2) = 0.306853$, $\rho(3) = 0.048608$, $\rho(4) = 0.004911$, and verify scale invariance across $\log_2 p \in [14, 24]$.
2. **Tate Isogeny-Class Rigidity via Explicit Kohel–Vélu $\ell$-Isogenies ($\ell \in \{3, 5, 7\}$):**
   - For each $\mathbb{F}_p$, select a prime-order curve $E(\mathbb{F}_p)$ ($\#E(\mathbb{F}_p) = N$ prime) with at least one Elkies-split prime $\ell \in \{3, 5, 7\}$.
   - Factor the exact $\ell$-th division polynomial $\psi_\ell(x) \in \mathbb{F}_p[x]$ via zero-dep Cantor–Zassenhaus, extract every $\mathbb{F}_p$-rational degree-$(\ell-1)/2$ kernel polynomial $h(x)$, construct the explicit codomain curve $E'(\mathbb{F}_p)$ and rational map $\phi: E \to E'$ via Kohel–Vélu formulas over $\mathbb{F}_p$.
   - Verify on `100.0%` of constructed $\ell$-isogenies: (a) $\phi(P) \in E'(\mathbb{F}_p)$ and $\phi(P_1 + P_2) = \phi(P_1) + \phi(P_2)$ on `4` random test points, (b) independent Mestre point count $\#E'(\mathbb{F}_p) = \#E(\mathbb{F}_p) = N$, and (c) **`0`** smooth-order curves reachable in the isogeny class.
3. **Non-Transferability to Smooth Curves Over the Same $\mathbb{F}_p$:**
   - Pair each fixed prime-order curve $E(\mathbb{F}_p)$ with up to `32` $u=3$-smooth curves $E_{\text{smooth}}(\mathbb{F}_p)$ discovered live over the exact same $\mathbb{F}_p$.
   - Verify on `100.0%` of pairs: $\gcd(N, \#E_{\text{smooth}}) = 1$, $[B!]G \neq \mathcal{O}$ on $E(\mathbb{F}_p)$ for every $B \in \{\lceil p^{1/4}\rceil, \lceil p^{1/3}\rceil, \lceil p^{1/2}\rceil\}$ (all $B < N$), while $E_{\text{smooth}}$ is annihilated by its $B$-smooth exponent, and `0` non-trivial group homomorphisms $E(\mathbb{F}_p) \to E_{\text{smooth}}(\mathbb{F}_p)$ exist.

### Panel 3 — Live Smooth-Curve Pohlig–Hellman DLP ($O(\sqrt{B})$) vs Fixed Prime-Order $E(\mathbb{F}_p)$ Cold $W = 16$ Pollard Rho (`14..24b`)

Over the **exact same `16` prime fields $\mathbb{F}_p$ (`14..24b`)**:
1. **Smooth-Curve Pohlig–Hellman (`64` solves):** On the smoothest curve $E_{\text{smooth}}(\mathbb{F}_p)$ discovered in Panel 2's Hasse census (with verified full cyclic generator $G$ of order $\ge \#E_{\text{smooth}}/4$), solve `4` independent targets $Q = [k]G$ per prime via exact prime-power Pohlig–Hellman + BSGS + CRT (`64/64` verified $[k_{\text{rec}}]G = Q$).
2. **Matched Fixed Prime-Order $E(\mathbb{F}_p)$ Cold $W = 16$ Pollard Rho (`64` solves):** On the prime-order curve $E(\mathbb{F}_p)$ over the same $\mathbb{F}_p$, solve `4` independent targets $Q = [k]G$ per prime via Teske $W = 16$ $r$-adding walk with Floyd cycle detection (`64/64` verified $[k_{\text{rec}}]G = Q$, $O(1)$ working memory `< 2 KiB`).
3. Compare exact EC group operations (`ec_ops`), OLS log-log scaling slopes against $\log_2(\text{ord})$, and `24b` speedup ratios.

## 3. Formal Certification (Zero-Dep Core Lean 4 `v4.34.1`)

`lean/LenstraEcmHasseSmoothnessDuality.lean` proves `>= 65` constructive theorems (`0 sorry`, `0` custom axioms, `0 native_decide`, `lake build < 15 s`) certifying:
1. Exact ECM Stage-1 & Stage-2 Factor-Splitting Theorems (`q | M` & `r | M` & `q | Z` & `r \nmid Z => q | gcd(Z, M) < M`, and exact semiprime equality `gcd(Z, q*r) = q`);
2. Prime-Order Factorial Immunity (`N` prime & `B < N => N \nmid B!`, hence `[B!]G != O` for all `B < N`) and Safe-Prime Pollard `p - 1` Obstruction;
3. Tate Isogeny-Class Rigidity (isogeny-chain cardinality invariance preserves primality and blocks $B$-smooth escape);
4. Coprime Hom-Vanishing (`gcd(N, M_smooth) = 1 => Hom(Z/NZ, Z/M_smooth Z) = {0}` and `B < N` implies every $B$-smooth order is coprime to prime $N$);
5. Pohlig–Hellman smooth-order sub-$\sqrt{N}$ upper bound vs fixed prime-order AM-GM $\Omega(\sqrt{N})$ floor and unified duality theorem.

## 4. Quality Gates & Execution Hygiene

- Strict 3-commit protocol: (1) preregistration, (2) zero-dep Rust (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings`, `cargo test --release < 2 s`) + zero-dep core Lean 4 (`v4.34.1`, `lake build < 15 s`), (3) clean-tree `benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`), `otto audit --reverify` (exit `0`, `status: accept`), `otto lint-prose REPORT.md` (exit `0`), `REPORT.svg`/`REPORT.pdf` (`< 64 KiB` each), `docs/ACTIVE.md` `[x]`, `native/target/` and `lean/.lake/` removed, and `prepush_research_gate.py --base origin/main` (`STATUS: OK`).
