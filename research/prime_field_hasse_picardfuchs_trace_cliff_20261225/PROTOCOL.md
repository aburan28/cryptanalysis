# Protocol: Prime-Field `E(F_p)` Deuring–Igusa Hasse Polynomial `H_p(lambda)`, Picard–Fuchs `2F1` Differential Equation, Dwork Unit-Root Formula & the Exact Trace Cliff `t_E in {0, 1, 2}` vs `|t_E - 1| >= 2` (`PRIME-HASSE-PICARDFUCHS-TRACE-CLIFF-20261225`)

- **Study ID:** `PRIME-HASSE-PICARDFUCHS-TRACE-CLIFF-20261225`
- **Expspec ID:** `EXP-PHPT-001`
- **Branch:** `research/prime-hasse-picardfuchs-trace-cliff-20261225`
- **Base Commit:** `e02d4cd259`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`), public synthetic curves only.

## 1. Scientific Mission & Research Questions

The supersingular locus $H_p(\lambda) = 0$ ($t_E = 0$, embedding degree $k = 2$ via MOV pairing transfer into $\mathbb{F}_{p^2}^*$) and the anomalous/trace-$2$ loci ($t_E = 1$, Smart $\mathbb{Z}/p^2\mathbb{Z}$ $O(1)$ lift; $t_E = 2$, $r \mid (p - 1)$, $k = 1$ direct Tate pairing into $\mathbb{F}_p^*$) are governed by the Deuring–Igusa Hasse polynomial $H_p(\lambda)$, the Picard–Fuchs ${}_2F_1(1/2, 1/2; 1; \lambda)$ differential equation, and Dwork's $p$-adic hypergeometric unit-root formula. We test rigorously whether **proximity** to these weak loci—either via tiny Frobenius trace $|t_E| \in \{3, 4, 5, 6\}$ / $t_E \in \{-4, -3, -2, -1, 3, 4, 5, 6\}$ or via minimal distance $|j(E) - j_{\text{ss}}|$ on the $j$-line—induces ANY small embedding degree, $m = 2$ smoothness enrichment, coordinate pseudorandomness defect, or discrete-log leakage on prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Controls — Deuring–Igusa `H_p`, Picard–Fuchs ODE, Dwork Unit Root & Weak Trace Trio):** Do our zero-dependency Rust engines verify (1A) `100.0%` Picard–Fuchs ODE annihilation of $H_p(\lambda)$ across `24` primes (`p in [29..1009]`) and `100.0%` congruence $H_p(\lambda) \equiv (-1)^{(p-1)/2} t(E_\lambda) \pmod p$ & supersingular root correspondence across `>= 2,000` Legendre curves, (1B) `100.0%` exact Dwork $p$-adic unit-root recovery $u_p + p/u_p \equiv t(E_\lambda) \pmod{p^2}$ across `14` primes (`p in [29..251]`, `168` ordinary curves), and (1C) `100.0%` live solves across all `36` weak-trace curves (`12` each for $t_E = 0$ MOV in $\mathbb{F}_{p^2}^*$, $t_E = 1$ Smart $\mathbb{Z}/p^2\mathbb{Z}$, and $t_E = 2$ direct Tate pairing in $\mathbb{F}_p^*$) `[pcc:unverified]`?
- **Q2 (Instantaneous Trace Cliff `t_E in {-4, -3, -2, -1, 3, 4, 5, 6}`):** Across `128` curves (`16` per trace, `14..22b` prime subgroup order $r$ with cofactor $h = 1$ for odd $t_E$ and minimal parity cofactor $h = 2$ for even $t_E$ since $p + 1 - t_E$ is strictly even for odd $p$), does the exact embedding degree $k = \text{ord}_r(p) = \text{ord}_r(t_E - 1)$ jump instantaneously from $k \in \{1, 2\}$ at $t_E \in \{0, 2\}$ to satisfy $c^k \ge r - 1$ (`100.0%`) with `median k / (r - 1) ~ 0.50`, `OLS log_2(k)` vs `log_2(r) ~ 1.00`, and `0` curves having $k \le 20$ above `16b` `[pcc:unverified]`?
- **Q3 (Near-Weak vs Generic Coordinate Pseudorandomness, `m = 2` Yield & Cold Pollard $\rho$ Parity):** Comparing `32` near-weak curves (`8` each of $t_E = -1$, $t_E = 3$, $t_E = 4$, and $|j(E) - 1728| \le 32$ on $p \equiv 3 \pmod 4$) against `32` bit-length-matched generic mid-Hasse prime-order curves (`|t_E| > sqrt(p)/2`, `14..18b`), is there ZERO statistical separation (`max |Z| < 2.0`) across `m = 2` small-$x$ relation yield (`16,384` trials/curve), coordinate Pearson/MI/FWHT (`200`-perm null), and `128/128` verified cold $W = 16$ Pollard $\rho$ solves (`S / sqrt(pi r / 4)` ratio `~ 1.00x`) `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):** Can we prove the exact trace-cliff trichotomy ($t \in \{0, 1, 2\}$ vs $|t - 1| = c \ge 2$ deterministic exclusion of every $k$ with $c^k + 1 < N$), the Picard–Fuchs coefficient recurrence & mod-$p$ ODE annihilation of $H_p(\lambda)$, Dwork unit-root quadratic congruence & supersingular obstruction, and $j$-line continuity failure / $\Omega(\sqrt{N})$ generic hardness preservation in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1: Positive Controls — Hasse Polynomial, Picard–Fuchs ODE, Dwork Unit Root & Weak Trace Trio

### 2.1 Control 1A — Exact Deuring–Igusa `H_p(lambda)` & Picard–Fuchs `2F1` ODE (`24` Primes `p in [29..1009]`)
For each of the `24` primes in `SEEDS.json` (`panel1a_primes`):
1. Compute $m = (p - 1)/2$ and exact coefficients $c_i = \binom{m}{i}^2 \bmod p$ for $i = 0, \dots, m$, forming $H_p(\lambda) = \sum_{i=0}^m c_i \lambda^i \in \mathbb{F}_p[\lambda]$.
2. Compute the formal derivatives $H_p'(\lambda)$ and $H_p''(\lambda)$ in $\mathbb{F}_p[\lambda]$ and evaluate the full Picard–Fuchs differential polynomial:
   $$R_p(\lambda) = \lambda(1 - \lambda) H_p''(\lambda) + (1 - 2\lambda) H_p'(\lambda) - 4^{-1} H_p(\lambda) \in \mathbb{F}_p[\lambda].$$
   Verify every coefficient of $R_p(\lambda)$ is identically `0 mod p` (`24/24`).
3. Evaluate $H_p(\lambda)$ across Legendre curves $E_\lambda: y^2 = x(x - 1)(x - \lambda)$ for $\lambda \in \mathbb{F}_p \setminus \{0, 1\}$: test all $\lambda$ when $p - 2 \le 120$, and when $p - 2 > 120$ include ALL supersingular roots of $H_p(\lambda) \equiv 0 \pmod p$ plus deterministic samples up to `120` curves/prime (`>= 2,200` total curves).
4. Compute exact $\#E_\lambda(\mathbb{F}_p)$ and $t(E_\lambda) = p + 1 - \#E_\lambda(\mathbb{F}_p)$, verifying `100.0%` exact congruence $H_p(\lambda) \equiv (-1)^m t(E_\lambda) \pmod p$ and `100.0%` exact supersingular root equivalence $H_p(\lambda) \equiv 0 \pmod p \iff t(E_\lambda) = 0$.

### 2.2 Control 1B — Exact Dwork `p`-Adic Hypergeometric Unit-Root Formula (`14` Primes `p in [29..251]`)
For each of the `14` primes in `SEEDS.json` (`panel1b_primes`), sample `12` ordinary Legendre curves ($\lambda \in \mathbb{F}_p \setminus \{0, 1\}$, $H_p(\lambda) \not\equiv 0 \pmod p$, `168` total curves):
1. Precompute $a_i = \left(\binom{2i}{i} / 4^i\right)^2 \bmod p^2$ for all $i = i_0 + i_1 p$ with $0 \le i_0, i_1 \le m$ (note for $i_0 > m$ or $i_1 > m$, Kummer's theorem forces $p \mid \binom{2i}{i}$ hence $a_i \equiv 0 \pmod{p^2}$) via $p$-valuation-stripped factorial tables over $\mathbb{Z}/p^2\mathbb{Z}$.
2. Compute the Teichmüller lift $\hat{\lambda} = \lambda^p \bmod p^2$ (satisfying $\hat{\lambda}^p \equiv \hat{\lambda} \pmod{p^2}$), evaluate $F_1(\hat{\lambda}^p) = \sum_{i_0=0}^m a_{i_0} (\hat{\lambda}^p)^{i_0} \bmod p^2$ and $F_2(\hat{\lambda}) = \sum_{i_0=0}^m \sum_{i_1=0}^m a_{i_0 + i_1 p} \hat{\lambda}^{i_0 + i_1 p} \bmod p^2$, and form the exact unit root:
   $$u_p(\lambda) = (-1)^{(p-1)/2} F_2(\hat{\lambda}) \cdot F_1(\hat{\lambda}^p)^{-1} \bmod p^2.$$
3. Verify `100.0%` exact Frobenius trace recovery $u_p(\lambda) + p \cdot u_p(\lambda)^{-1} \equiv t(E_\lambda) \pmod{p^2}$ across all `168` ordinary curves.

### 2.3 Control 1C — Weak Trace Trio `t_E in {0, 1, 2}` Live Solves (`36` Curves, `12`/Class, `14..20b`)
Across subgroup prime bit-lengths `[14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 20]`:
- **`t_E = 0` (Supersingular, `k = 2`):** Construct $p \equiv 3 \pmod 4$ with prime $r = (p + 1)/4$ (`14..20b`) on $E: y^2 = x^3 + x$ ($j = 1728$, $\#E(\mathbb{F}_p) = p + 1 = 4r$). Verify $k = \text{ord}_r(p) = 2$. For generator $P \in E(\mathbb{F}_p)[r]$ and target $Q = [s]P$, compute the modified Tate pairing $\alpha = \hat{e}_r(P, \phi(P))$ and $\beta = \hat{e}_r(Q, \phi(P))$ in $\mu_r \subset \mathbb{F}_{p^2}^*$ via Miller's algorithm with distortion map $\phi(x, y) = (-x, i y)$, verify $\alpha \ne 1$, solve $\alpha^{s_{\text{rec}}} = \beta$ inside $\mathbb{F}_{p^2}^*$, and verify $[s_{\text{rec}}] P == Q$ (`12/12`).
- **`t_E = 1` (Anomalous, `N = p`):** Construct prime $p = (1 + |D| v^2)/4$ via class-number-1 CM ($D \in \{-11, -19, -43, -67\}$) with `#E(F_p) = p` prime (`14..20b`). Lift $E$ and $P, Q = [s]P$ to non-canonical $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$, compute projective $[p]\tilde{P}$ and $[p]\tilde{Q}$ over $\mathbb{Z}/p^2\mathbb{Z}$, extract formal-group logarithms $\ell(P), \ell(Q) \in \mathbb{F}_p^\times$, recover $s_{\text{rec}} = \ell(Q)\ell(P)^{-1} \bmod p$ in $O(\log p)$ group ops, and verify $[s_{\text{rec}}]P == Q$ (`12/12`).
- **`t_E = 2` (`k = 1`, Direct $\mathbb{F}_p^*$ Tate Pairing):** Construct safe prime $p = 2r + 1$ with prime $r$ (`14..20b`) and curve $E/\mathbb{F}_p$ with $\#E(\mathbb{F}_p) = p - 1 = 2r$ ($t_E = 2$). Verify $k = \text{ord}_r(p) = 1$. For generator $P \in E(\mathbb{F}_p)[r]$, target $Q = [s]P$, and $R \in E(\mathbb{F}_p) \setminus r E(\mathbb{F}_p)$, compute the reduced Tate pairing $\alpha = e_r(P, R)$ and $\beta = e_r(Q, R)$ DIRECTLY in $\mu_r \subset \mathbb{F}_p^*$ (degree-1 field, zero extension!), verify $\alpha \ne 1$, solve $\alpha^{s_{\text{rec}}} = \beta$ in $\mathbb{F}_p^*$, and verify $[s_{\text{rec}}]P == Q$ (`12/12`).

## 3. Panel 2: Exact Trace Cliff `t_E in {-4, -3, -2, -1, 3, 4, 5, 6}` Embedding-Degree Explosion (`128` Curves `14..22b`)

For every trace $t_E \in \{-4, -3, -2, -1, 3, 4, 5, 6\}$ and each of the `16` target subgroup prime bit-lengths `[14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 22]` (`128` curves total):
- For odd $t_E \in \{-3, -1, 3, 5\}$: construct $p$ prime and strictly prime order $r = \#E(\mathbb{F}_p) = p + 1 - t_E$ ($h = 1$).
- For even $t_E \in \{-4, -2, 4, 6\}$: since $p + 1 - t_E$ is necessarily even for every odd prime $p$, construct $p$ prime with minimal parity cofactor $h = 2$ and prime subgroup order $r = (p + 1 - t_E)/2$.
- In every curve, verify exact group order $\#E(\mathbb{F}_p) = h \cdot r$ (point order check + Hasse-bound uniqueness) and verify $p \equiv t_E - 1 \pmod r$.
- Factor $r - 1$ exactly and compute the exact multiplicative order $k = \text{ord}_r(p) = \text{ord}_r(t_E - 1)$.
- Check the deterministic lower bound $k \ge \lceil \log_c(r - 1) \rceil$ ($c = |t_E - 1| \in \{2, 3, 4, 5\}$) on `128/128` curves, measure `median k / (r - 1)`, fit OLS $\log_2(k) = \hat{\alpha}\log_2(r) + \hat{\beta}$ with `95%` CI, and count curves with $k \le 20$ at $> 16\text{b}$.

## 4. Panel 3: Near-Weak vs Matched Generic Prime-Order Curves (`64` Curves `14..18b`)

Construct `32` near-weak curves across subgroup prime bit-lengths `[14, 14, 15, 15, 16, 16, 17, 18]` $\times 4$ sub-families (`8` each):
1. `trace_m1`: $t_E = -1$, strictly prime order $r = p + 2$ ($h = 1$).
2. `trace_p3`: $t_E = 3$, strictly prime order $r = p - 2$ ($h = 1$).
3. `trace_p4`: $t_E = 4$, minimal parity cofactor $h = 2$, prime subgroup $r = (p - 3)/2$.
4. `near_j_1728`: $p \equiv 3 \pmod 4$ (where $j_{\text{ss}} = 1728$ is supersingular), strictly prime order $r = \#E(\mathbb{F}_p)$ ($h = 1$), with minimal $j$-line distance $1 \le |j(E) - 1728| \le 32$.

Match 1-to-1 on subgroup prime bit-length with `32` generic mid-Hasse strictly prime-order curves (`|t_E| > sqrt(p)/2`, $h = 1$). On every curve (`64` total):
1. **`m = 2` Small-`x` Relation Yield (`16,384` trials/curve):** Build the small-$x$ factor base $F = \{P \in \langle G \rangle \setminus \{\mathcal{O}\} : x(P) < \lfloor p/16 \rfloor\}$. Sample `16,384` random pairs $(P_1, P_2) \in F \times F$ ($P_1 \ne \pm P_2$), compute $P_3 = P_1 + P_2$, and record the fraction of genuine 3-point ($m = 2$) small-$x$ relations $x(P_3) < \lfloor p/16 \rfloor$ (expected $\approx 1/16 = 0.0625$).
2. **Coordinate Pseudorandomness (`L = 2048` scalars $k = 1 \dots 2048$, `200`-perm null):** Compute `x_vals[k] = x([k]G)`. Measure (a) Pearson correlation $(k, x([k]G))$, (b) $16 \times 16$-bin Mutual Information $I(K; X)$ in bits calibrated against `200` random permutations (`mi_z`), and (c) exact radix-2 FWHT $\max_{w > 0} |\hat{f}(w)|/\sqrt{L}$ on $\text{MSB}(x([k]G)) \in \{\pm 1\}$ calibrated against `200` random permutations (`fwht_z`).
3. **Cold `W = 16` Pollard $\rho$ Parity (`128/128` verified solves):** Solve `2` independent cold targets $Q_1, Q_2$ per curve (`64` near-weak + `64` generic = `128` solves) with a Teske $W = 16$ adding walk and Brent cycle detection, verifying `[k_rec] G == Q` on `128/128` solves, recording normalized steps $S / \sqrt{\pi r / 4}$, and computing two-sample Welch $Z$-scores (near-weak vs generic) across all five metrics (`m2_yield`, `pearson_abs`, `mi_z`, `fwht_z`, `rho_norm`).

## 5. Panel 4: Constructive Lean 4 (`v4.34.1`) Formal Verification

- File: `lean/HassePicardFuchsTraceCliff.lean` (zero external dependencies, `leanprover/lean4:v4.34.1`, `lake build < 15 s`, `>= 55` proved theorems, `0 sorry`, standard axioms only).
- Formalizes and proves:
  1. **Exact Trace-Cliff Trichotomy:** For prime $N \mid (p + 1 - t)$, $t = 0 \implies p^2 \equiv 1 \pmod N$, $t = 1 \land N = p \implies p \mid N$, $t = 2 \implies p \equiv 1 \pmod N$, and $|t - 1| = c \ge 2 \land c^k + 1 < N \implies p^k \not\equiv \pm 1 \pmod N$ (plus sharper $c^k < N \land N > c + 1 \implies p^k \not\equiv 1 \pmod N$ via odd-power divisibility $(c+1) \mid (c^k + 1)$).
  2. **Exact Deuring–Igusa Hasse Polynomial & Picard–Fuchs Recurrence:** Binomial recurrence $(i+1)\binom{m}{i+1} = (m-i)\binom{m}{i}$, squared recurrence $(i+1)^2 c_{i+1} = (m-i)^2 c_i$, central-binomial ${}_2F_1$ recurrence $(i+1)^2 \binom{2i+2}{i+1}^2 = 4(2i+1)^2 \binom{2i}{i}^2$, and exact mod-$p$ Picard–Fuchs differential operator vanishing $[\lambda^i](4\lambda(1-\lambda)H_p'' + 4(1-2\lambda)H_p' - H_p) \equiv 0 \pmod p$ for all $i \in \mathbb{N}$.
  3. **Dwork Unit-Root Quadratic Congruence & Supersingular Obstruction:** Exact Hensel root $u^2 - tu + p \equiv 0 \pmod{p^2}$ and non-existence of unit roots when $p \mid t$.
  4. **$j$-Line Continuity Failure & $\Omega(\sqrt{N})$ Generic Hardness Preservation:** Coupling the trace-cliff exclusion theorem with Shoup-style birthday/collision counting bounds to certify $\Omega(\sqrt{N})$ hardness preservation for every $t_E \notin \{0, 1, 2\}$.

## 6. Invalidating & Censoring Conditions
- Any Panel 1A Picard–Fuchs ODE nonzero residue, Hasse trace congruence mismatch, or supersingular root mismatch invalidates Panel 1A.
- Any Panel 1B Dwork unit-root trace mismatch mod $p^2$ invalidates Panel 1B.
- Any Panel 1C pairing bilinearity failure, trivial pairing $\alpha = 1$, or failed `[s_rec]P == Q` verification invalidates Panel 1C.
- Any Panel 2 curve failing exact group order verification or violating $c^k \ge r - 1$ invalidates Panel 2.
- Any Panel 3 Pollard $\rho$ solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 4.
