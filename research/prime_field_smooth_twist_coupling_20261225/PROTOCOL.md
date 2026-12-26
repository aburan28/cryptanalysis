# Protocol: Smooth Quadratic-Twist $E^d(\mathbb{F}_p)$ Coupling & Shared-$x$-Only ($S_m, L_2, \psi_\ell$) Orthogonality Audit on Prime-Order $E(\mathbb{F}_p)$ (`PRIME-SMOOTH-TWIST-COUPLING-20261225`)

- **Study ID:** `PRIME-SMOOTH-TWIST-COUPLING-20261225`
- **Expspec ID:** `EXP-PSTC-001`
- **Branch:** `research/prime-smooth-twist-coupling-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

On a prime-order target curve $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ ($\#E(\mathbb{F}_p) = N$ prime), its quadratic twist $E^d(\mathbb{F}_p): d y'^2 = x^3 + A x + B$ ($\#E^d(\mathbb{F}_p) = M = 2p + 2 - N$, with $\left(\frac{d}{p}\right) = -1$) can be **arbitrarily $B$-smooth** (trivially solved in $< 1\text{ ms}$ by Pohlig--Hellman `[pcc:unverified]`) while sharing the **exact same $x$-only Semaev summation polynomials $S_m(x_1, \dots, x_m)$, doubling Lattès map $L_2(x)$, and division polynomials $\psi_\ell(x)$** over $\mathbb{F}_p$.

We rigorously audit whether a completely solved $101$-smooth quadratic twist $E^d(\mathbb{F}_p)$ can leak **any** sub-$\rho$ advantage into cold coordinate-only ECDLP on prime-order $E(\mathbb{F}_p)$ across three concrete channels:

- **Q1 (Smooth-Twist Construction, Shared-$x$ Invariance & Frobenius Orthogonality):** On `32` public synthetic prime-order curves $E(\mathbb{F}_p)$ (`14..22b`) whose cyclic quadratic twists $E^d(\mathbb{F}_p)$ are $101$-smooth (`largest_prime_factor(M) <= 101`, `100%` solved by live Pohlig--Hellman + BSGS in `< 1 ms`), do $S_3$, $L_2$, and $\psi_\ell$ hold identically on both $E(\mathbb{F}_p)$ and $E^d(\mathbb{F}_p)$ (`10,000+` triples), and does Frobenius $\pi(x, y) = (x^p, y^p)$ in $E(\mathbb{F}_{p^2})$ split $E(\mathbb{F}_p)$ and $E^d(\mathbb{F}_p)$ orthogonally with $\gcd(N, M) = 1$ (`[pcc:unverified]`)?
- **Q2 (Active Positive Control vs Cold Attack Channels):**
  - **(2A) Active Twist-Fault Positive Control:** Does feeding a twist generator $x(R_d)$ into an unguarded $x$-only scalar-multiplication ladder oracle $x([k]R_d)$ yield `32/32` (`100.0%`) exact Pohlig--Hellman recovery of $k \bmod M$ and full secret $k \in [1, N-1]$ in `< 1 ms` (`[pcc:unverified]`)?
  - **(2B) Cold Shared-$S_3$, Mixed $E(\mathbb{F}_{p^2})$ Relation Harvesting, `msolve 0.11.0` F4, and Matched Pollard $\rho$:** Without an active oracle, can knowing the full $E^d(\mathbb{F}_p)$ discrete-log table yield (i) any $\mathbb{F}_p$-rational root $x_u \in x(E(\mathbb{F}_p))$ of $S_3(x_Q, x_t, x_u) = 0$ for $x_t \in x(E^d(\mathbb{F}_p))$ across `100,000+` probes, (ii) any induced $E(\mathbb{F}_p)$ relation or nonzero mutual information from mixed $E(\mathbb{F}_{p^2})$ relations across `32,000+` mixed points, or (iii) any speedup in `msolve 0.11.0` F4 Gröbner-basis `S_3` solving (`d_F4`, peak matrix cells) or matched $W = 16$ cycle-free Pollard $\rho$ (`128` verified solves) relative to bit-length-matched twist-secure prime-order controls (`[pcc:unverified]`)?
- **Q3 (Core Lean 4 Formalization):** Can Frobenius $\pm 1$ eigenspace splitting, mixed-sum exclusion ($P \in E^+, R \in E^- \setminus \{0\} \implies P + R \notin E^+$), the exact polynomial discriminant identity $\Delta_u(S_3(x_1, x_2, u)) = 16 f(x_1) f(x_2)$ ruling out $\mathbb{F}_p$-roots of mixed $S_3$, linear-relation decoupling, $\gcd(N, M) = 1$, and $\operatorname{Hom}(E^d, E) = \{0\}$ be formally proved in zero-dependency Lean 4 (`v4.34.1`, `>= 35` theorems, `0 sorry`, standard axioms only, `< 5 s` build) (`[pcc:unverified]`)?

## 2. Panel 1: Smooth-Twist Construction, Shared-$x$ Invariance & Frobenius Splitting (`14..22b`)

### 2.1 Smooth-Twist Prime-Order Corpus (`32` Curves)
Deterministic selection from `SEEDS.json` (`panel1_smooth_twist_curve_gen`) across bit-lengths $b \in \{14, \dots, 22\}$ (`4` curves each at `14..20b`, `2` each at `21b, 22b`, total `32` curves `[pcc:unverified]`):
- Prime $p$ of bit-length $b$ (`p > 3`, deterministic candidate scan per stream), short Weierstrass $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ ($\Delta \not\equiv 0 \pmod p$), smallest quadratic non-residue $d \in \mathbb{F}_p^*$ ($\left(\frac{d}{p}\right) = -1$).
- Exact curve order $N = \#E(\mathbb{F}_p)$ checked **strictly prime** via BSGS in the Hasse interval $[p+1-2\sqrt{p}, p+1+2\sqrt{p}]$ (unit-tested against exhaustive Legendre point counting on `14..16b` `[pcc:unverified]`).
- Quadratic twist order $M = \#E^d(\mathbb{F}_p) = 2p + 2 - N$ (necessarily odd since $N$ is an odd prime) required to be:
  1. **$101$-smooth:** $\operatorname{lpf}(M) \le 101$, and
  2. **Cyclic:** explicit twist generator $R_d \in E^d(\mathbb{F}_p)$ checked to satisfy $[M]R_d = \mathcal{O}$ and $[M/q]R_d \ne \mathcal{O}$ for every prime $q \mid M$ (`[pcc:unverified]`).
- Live Pohlig--Hellman + BSGS solver executed on $E^d(\mathbb{F}_p)$ for deterministic random targets on every curve, verifying `100.0%` exact discrete-log recovery in `< 1 ms` per curve (`[pcc:unverified]`).

### 2.2 Shared-$x$-Only Polynomial Invariance (`11,200` Triples per Curve Family)
On each of the `32` smooth-twist curves, verify on `350` deterministic pairs $(P_1, P_2)$ on $E(\mathbb{F}_p)$ and `350` deterministic pairs $(R_1, R_2)$ on $E^d(\mathbb{F}_p)$ (`11,200` triples on $E$ and `11,200` triples on $E^d$, `22,400` total `[pcc:unverified]`):
1. **Semaev $S_3$:** $S_3(x(P_1), x(P_2), x(P_1 + P_2)) \equiv 0 \pmod p$ identically on both $E(\mathbb{F}_p)$ and $E^d(\mathbb{F}_p)$, where
   $$S_3(x_1, x_2, x_3) = (x_1 - x_2)^2 x_3^2 - 2\big((x_1 + x_2)(x_1 x_2 + A) + 2B\big)x_3 + \big((x_1 x_2 - A)^2 - 4B(x_1 + x_2)\big).$$
2. **Doubling Lattès Map $L_2$:** $L_2(x(P)) \equiv x([2]P) \pmod p$ identically on both $E(\mathbb{F}_p)$ and $E^d(\mathbb{F}_p)$, where
   $$L_2(x) = \frac{x^4 - 2 A x^2 - 8 B x + A^2}{4(x^3 + A x + B)}.$$
3. **Division Polynomials $\psi_\ell$ ($\ell \in \{2, 3, 5, 7\}$):** Verify the exact same reduced $x$-only division-polynomial map $x([\ell]P) = x - \frac{\psi_{\ell-1}\psi_{\ell+1}}{\psi_\ell^2}$ holds identically on both $E(\mathbb{F}_p)$ and $E^d(\mathbb{F}_p)$ (`[pcc:unverified]`), and verify that for small odd primes $\ell \in \{3, 5, 7\}$ dividing $M$, $\ell$-torsion points of $E^d(\mathbb{F}_p)$ are roots of $\psi_\ell(x) = 0$ in $\mathbb{F}_p$ while $E(\mathbb{F}_p)$ has zero $\ell$-torsion roots.

### 2.3 Exact Frobenius Eigenspace Splitting in $E(\mathbb{F}_{p^2})$
Represent $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - d)$ with Frobenius $\pi(a + b u) = a - b u$. Embed $P = (x_P, y_P) \in E(\mathbb{F}_p)$ as $(x_P + 0 u, y_P + 0 u)$ and $R = (x_R, y'_R) \in E^d(\mathbb{F}_p)$ as $(x_R + 0 u, 0 + y'_R u)$.
Across `350` deterministic pairs $(P, R)$ per curve (`11,200` mixed sums total `[pcc:unverified]`):
- Verify $\pi(P) = +P$, $\pi(R) = -R$, and $S = P + R \in E(\mathbb{F}_{p^2})$ satisfies:
  $$\pi(S) + S = [2]P \quad \text{and} \quad S - \pi(S) = [2]R$$
  with `0` mixing, `x(P + R) in F_{p^2} \ F_p` (`100.0%` nonzero $\sqrt{d}$-component), and $\gcd(N, M) = 1$ on all `32/32` curves (`[pcc:unverified]`).

## 3. Panel 2: Three Attack Channels Attempting Smooth-Twist $\to$ Prime-Order Leakage (`14..22b`)

### 3.1 Channel 2A — Positive Control (Active Twist-Fault Oracle)
On all `32` smooth-twist curves (`14..22b`):
- Choose secret $k \in [1, N-1]$ (`panel2a_oracle_scalars`) and public $Q = [k]G \in E(\mathbb{F}_p)$.
- Execute an unguarded $x$-only Montgomery/Weierstrass differential ladder (identical code path for $E$ and $E^d$, using only $(x, A, B)$ without curve-membership checks) on input $x(R_d)$ to obtain $x_{\text{out}} = x([k]R_d)$.
- Solve the $101$-smooth twist ECDLP via Pohlig--Hellman + BSGS to recover $\pm k \bmod M$, then lift to full $k \in [1, N-1]$ by testing at most `4` candidates against $[k_{\text{cand}}]G == Q$ (since $N < 2M$).
- Measure exact recovery rate (`32/32 = 100.0%`), bit-recovery fraction, and wall time (`< 1 ms` per curve) (`[pcc:unverified]`).

### 3.2 Channel 2B(i) — Cold Shared-$S_3$ Twist-Evaluated Coordinate Attack
On all `32` smooth-twist curves, draw `3,200` deterministic pairs $(P \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\},\; R \in E^d(\mathbb{F}_p) \setminus \{\mathcal{O}\})$ per curve (`102,400` total probes `[pcc:unverified]`):
- Form the quadratic polynomial $u \mapsto S_3(x_P, x_R, u) \in \mathbb{F}_p[u]$ and test whether it has ANY root $u \in \mathbb{F}_p$ (in particular any root $u \in x(E(\mathbb{F}_p))$).
- Simultaneously verify the exact algebraic discriminant $\Delta_u(S_3(x_P, x_R, \cdot)) \equiv 16 f(x_P) f(x_R) \pmod p$ has Legendre symbol $-1$ on `100.0%` (`102,400 / 102,400`) of probes, confirming `0 / 102,400` $\mathbb{F}_p$-roots (`[pcc:unverified]`).

### 3.3 Channel 2B(ii) — Mixed $E(\mathbb{F}_{p^2})$ Relation Harvesting & Mutual Information Audit
On all `32` smooth-twist curves:
1. **$\pi$-Symmetrization Decoupling Verification:** Construct `200` genuine mixed relations $\sum_{j=1}^3 c_j S_j = \mathcal{O}$ in $E(\mathbb{F}_{p^2})$ per curve (`6,400` total) and verify `100.0%` split via $\pi$-symmetrization into independent $\sum c_j P_j = \mathcal{O}$ in $E(\mathbb{F}_p)$ AND $\sum c_j R_j = \mathcal{O}$ in $E^d(\mathbb{F}_p)$ (`[pcc:unverified]`).
2. **Exact & Empirical Mutual Information across `32,768` Mixed Points:**
   - **Exact product grid (`32 x 32 = 1,024` mixed points per curve, `32,768` total):** Form $S_{a,b} = P_a + R_b \in E(\mathbb{F}_{p^2})$, project via $(\pi_+(S), \pi_-(S)) = (\frac{1}{2}(S + \pi(S)), \frac{1}{2}(S - \pi(S)))$, and compute exact Shannon mutual information $I(\text{dlog}_{E^d}(\pi_-(S));\; \text{dlog}_E(\pi_+(S)))$ (`0.000000` bits `[pcc:unverified]`).
   - **Independent random sample (`1,024` mixed points per curve, `32,768` total):** Harvest `1,000` twist-only relations $\sum_{j=1}^3 c_j R_{i_j} = \mathcal{O}$ per curve (`32,000` total) using the complete $E^d(\mathbb{F}_p)$ discrete-log table and check how many induce $\sum_{j=1}^3 c_j P_{i_j} = \mathcal{O}$ in $E(\mathbb{F}_p)$, comparing against the independent $1/N$ chance baseline; also measure Miller--Madow bias-corrected MI between $E^d$ relation indicators and $E$ relation indicators (`[pcc:unverified]`).

### 3.4 Channel 2B(iii) — `msolve 0.11.0` F4 / `S_3` & Matched `W = 16` Pollard $\rho$ Parity Audit
Select `16` smooth-twist curves (`2` each at `14..20b`, `1` at `21b`, `1` at `22b`) and `16` bit-length-matched **twist-secure** prime-order controls (both $N = \#E(\mathbb{F}_p)$ and $M = \#E^d(\mathbb{F}_p)$ strictly prime! `panel2b_twist_secure_curve_gen`) (`[pcc:unverified]`):
1. **`msolve 0.11.0` F4 Gröbner-Basis `S_3` Solving (`64` runs):** On every curve (`16` smooth-twist + `16` twist-secure), run `msolve -v 2 -g 2` on:
   - System A (`curve_s3_triangle`): `S_3(x_1, x_2, c_1) = 0, S_3(x_2, x_3, c_2) = 0, S_3(x_3, x_1, c_3) = 0` with $c_1, c_2, c_3 \in x(E(\mathbb{F}_p))$.
   - System B (`twist_injected_s3_triangle`): `S_3(x_1, x_2, c_1) = 0, S_3(x_2, x_3, t_2) = 0, S_3(x_3, x_1, t_3) = 0` with $c_1 \in x(E(\mathbb{F}_p))$ and $t_2, t_3 \in x(E^d(\mathbb{F}_p))$.
   Parse `d_F4` (max F4 degree), `peak_rows`, `peak_cols`, `peak_cells = peak_rows * peak_cols`, `gb_size`, `pairs_reduced`, and `zero_reductions`; verify `1.00x` smooth-twist vs twist-secure parity (`[pcc:unverified]`).
2. **Matched `W = 16` Cycle-Free Pollard $\rho$ (`128` verified solves):** Across all `32` matched curves (`16` smooth-twist + `16` twist-secure) with `4` scalar-blind targets per curve (`64 + 64 = 128` instances), run Teske $W = 16$-adding walk with Brent cycle detection and deterministic restart on degenerate collisions, verifying `[k_rec]G == Q` on `128/128` (`100.0%`) solves and testing `S_rho_smooth / S_rho_secure` (`|Z| < 2.0`) (`[pcc:unverified]`).

## 4. Panel 3: Zero-Dependency Lean 4 Formalization

File: `lean/SmoothTwistCoupling.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`#print axioms` verified), `< 5 s` `lake build` (`[pcc:unverified]`). Proves `>= 35` constructive/algebraic theorems covering Frobenius $\pm 1$ eigenspace splitting, $E^+ \cap E^- = \{0\}$ for 2-torsion-free (odd-order) groups, mixed-sum exclusion ($P + R \notin E^+$), the exact polynomial identity $\Delta_u(S_3(x_1, x_2, u)) = 16 f(x_1) f(x_2)$ and quadratic-non-residue root impossibility over $\mathbb{F}_p$, `List` linear-relation decoupling, $\gcd(N, M) = 1$, $\operatorname{Hom}(E^d, E) = \{0\}$, and shared Lattès $L_2$ numerator invariance (`[pcc:unverified]`).

## 5. Invalidating & Censoring Conditions
- Any failure of $S_3$, $L_2$, or $\psi_\ell$ shared-$x$ invariance on either $E(\mathbb{F}_p)$ or $E^d(\mathbb{F}_p)$ invalidates Panel 1.
- Any failure of the active twist-fault positive control (Panel 2A) to recover `32/32` (`100.0%`) exact keys in `< 1 ms` per curve invalidates the smooth-twist Pohlig--Hellman oracle pipeline.
- Any non-zero exit code or unparsed matrix statistic from `msolve 0.11.0`, or any unverified Pollard $\rho$ solve (`[k_rec]G != Q`), invalidates Panel 2B.
- Any `sorry`, custom axiom, or `lake build` failure invalidates Panel 3.
