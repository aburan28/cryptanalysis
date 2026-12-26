# Protocol: Classical Modular Polynomials `Phi_2`/`Phi_3`, Kohel Isogeny Volcano Navigation, Supersingular Ramanujan Contrast, & Tate Invariance on Cold Prime-Order `E(F_p)` (`PRIME-ISOGENY-VOLCANO-MODULAR-POLY-PHI-ELL-20261225`)

- **Study ID:** `PRIME-ISOGENY-VOLCANO-MODULAR-POLY-PHI-ELL-20261225`
- **Expspec ID:** `EXP-PMPV-001`
- **Branch:** `research/prime-isogeny-volcano-modular-poly-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` public theorems, `0 sorry`), public synthetic curves only.

## 1. Research Questions

Classical modular polynomials $\Phi_2(X, Y)$ (degree `3` in each variable) and $\Phi_3(X, Y)$ (degree `4` in each variable) parametrize cyclic $2$- and $3$-isogenies between elliptic curves via their $j$-invariants. On ordinary curves with $\ell \mid v$ (conductor-divisible discriminant $t^2 - 4p = v^2 D_0$), $\Phi_\ell$ organizes the isogeny class into multi-level Kohel volcanoes whose floor/interior/crater degrees reveal $v_\ell(v)$; on supersingular curves over $\mathbb{F}_{p^2}$, $\Phi_2$ generates a connected $3$-regular Ramanujan expander graph supporting rapid meet-in-the-middle claw finding. We test rigorously why the exact same modular-polynomial machinery fails to assist cold prime-order $E(\mathbb{F}_p)$ ECDLP:

- **Q1 (Panel 1 — Positive Control A: Exact `Phi_2`/`Phi_3` vs Vélu & Multi-Level Kohel Volcanoes):** Do our exact zero-dependency classical modular polynomials $\Phi_2(X, Y)$ and $\Phi_3(X, Y)$ match live Vélu $2$-isogenies (`120/120`, `100.0%`) and Vélu $3$-isogenies (`120/120`, `100.0%`) with zero discrepancies, and do `21` explicitly constructed multi-level Kohel volcanoes (`12` $2$-isogeny volcanoes across heights $h \in \{1, 2, 3, 4\}$ and Kronecker types $\left(\frac{D_0}{2}\right) \in \{-1, 0, +1\}$ plus `9` $3$-isogeny volcanoes across heights $h \in \{1, 2, 3\}$ and Kronecker types $\left(\frac{D_0}{3}\right) \in \{-1, 0, +1\}$) satisfy `100.0%` exact Kohel degree laws and `100.0%` exact shortest-path-to-floor recovery of the $\ell$-adic conductor valuation $v_\ell(v)$ `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B: Supersingular `F_{p^2}` `Phi_2` Ramanujan Expander & Claw-Finding):** Across `12` supersingular primes $p \equiv 3 \pmod 4$ (`9b..13b`, `#SS ~ p/12`), does exact $\mathbb{F}_{p^2}$ root finding of $\Phi_2(j, Y) = 0$ enumerate the full Eichler–Deuring supersingular component with `100.0%` algebraic `3`-regularity (`0` floor vertices, logarithmic diameter `O(log p)`), and recover `60/60` (`100.0%`) live BFS / meet-in-the-middle claw-finding $\Phi_2$-verified paths from arbitrary supersingular $j$-invariants to $j = 1728$ `[pcc:unverified]`?
- **Q3 (Panel 3 — Core Cold Prime-Order `E(F_p)` `Phi_2`/`Phi_3` Isolation, Tate Invariance, & Zero Feature Leakage):** Across `32` cold prime-order $E(\mathbb{F}_p)$ curves (`28` core `12..18b` + `4` `20b`), do:
  - **(3A)** `32/32` (`100.0%`) satisfy $t^2 - 4p \equiv 5 \pmod 8$ and exhibit **exact `0` $\mathbb{F}_p$-roots of $\Phi_2(j(E), Y) = 0 \pmod p$** (complete isolation in the $\mathbb{F}_p$ $2$-isogeny graph),
  - **(3B)** `100.0%` of $\Phi_3$ volcano walks up to depth $L = 12$ (activated precisely on curves with $p \equiv 1, t \equiv 1 \pmod 3$, i.e., twist $3$-torsion $3 \mid N'$) preserve exact group order `#E'(F_p) == N`, exact embedding degree `ord_N(p)`, `0` smooth/anomalous/small-`k` (`k <= 20`) neighbors, and `100.0%` exact Vélu pushforward $\phi([k]G) = [k]\phi(G)$, and
  - **(3C)** volcano features ($\Phi_3$-root count, $v_3(t^2 - 4p)$, normalized $j$-invariant) exhibit zero correlation with cold Pollard-rho hardness (`|r| < 0.25`, bias-corrected `max MI_bc <= 0.0002` bits) `[pcc:unverified]`?
- **Q4 (Panel 4 — End-to-End Live Benchmarks on `28` Core `12..18b` Cold Prime-Order Curves):** On `28` cold prime-order curves (`12..18b`, `4` targets/curve = `112` solves), how do (1) `pollard_rho_w16_neg` (`W=16` negation-aware cycle-free walk, `O(1)` RAM), (2) `phi3_volcano_walk_pushforward_rho` (walking $\Phi_3$ + Vélu pushforward then solving via rho), and (3) `volcano_weak_neighbor_search` (depth `<= 12` $\Phi_2$/$\Phi_3$ weak-neighbor search) compare in verification rate (`112/112` vs `0/28`), OLS `ops30` scaling exponent (`~0.50`), and end-to-end overhead (`> 1.5x`) `[pcc:unverified]`?
- **Q5 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):** Can `lean/IsogenyVolcanoModularPolyWall.lean` certify `>= 105` public constructive theorems under `leanprover/lean4:v4.34.1` with `0 sorry`, standard axioms only, and `< 15 s` build time covering exact $\Phi_2$/$\Phi_3$ symmetry & CM special evaluations, Odd-Order $2$-Isogeny Isolation ($t^2 - 4p \equiv 5 \pmod 8$), Mod-3 Twist-Torsion Dichotomy, Kohel volcano degree & shortest-path-to-floor valuation recovery laws, Tate isogeny-chain order & embedding-degree invariance, and coprime isogeny-chain DLP bijection `[pcc:unverified]`?

## 2. Exact Classical Modular Polynomials & Arithmetic Model

- **$\Phi_2(X, Y) \in \mathbb{Z}[X, Y]$ (degree 3 in each variable):**
  $$\Phi_2(X, Y) = X^3 + Y^3 - X^2 Y^2 + 1488 X Y (X + Y) - 162000 (X^2 + Y^2) + 40773375 X Y + 8748000000 (X + Y) - 157464000000000.$$
- **$\Phi_3(X, Y) \in \mathbb{Z}[X, Y]$ (degree 4 in each variable):**
  $$\Phi_3(X, Y) = X^4 + Y^4 - X^3 Y^3 + 2232 (X^3 Y^2 + X^2 Y^3) - 1069956 (X^3 Y + X Y^3) + 36864000 (X^3 + Y^3) + 2587918086 X^2 Y^2 + 8900222976000 (X^2 Y + X Y^2) + 452984832000000 (X^2 + Y^2) - 770845966336000000 X Y + 1855425871872000000000 (X + Y).$$
- **Root finding:** Exact Cantor–Zassenhaus univariate polynomial factorization over $\mathbb{F}_p$ (Panel 1, 3, 4) and $\mathbb{F}_{p^2} = \mathbb{F}_p[i]$ with $i^2 = -1$ for $p \equiv 3 \pmod 4$ (Panel 2), using $\gcd(f(Y), Y^q - Y)$ for rational roots and exact repeated division for algebraic multiplicity.
- **Cost model:** Every $\mathbb{F}_p$ operation is counted explicitly (`fmul`, `finv`, `ops30 = fmul + 30 * finv`, wall time `wall_ms`, and peak working-set memory `peak_bytes`).

## 3. Panel Specifications

### 3.1 Panel 1 — Positive Control A (Vélu Parity & Multi-Level Kohel Volcanoes)
- **Vélu vs $\Phi_2$ & $\Phi_3$ parity:** Sample `120` explicit $2$-isogenies (via rational roots $x_0$ of $x^3 + A x + B = 0 \pmod p$) and `120` explicit $3$-isogenies (via rational roots $x_0$ of $\psi_3(x) = 3x^4 + 6Ax^2 + 12Bx - A^2 = 0 \pmod p$) on ordinary curves over synthetic primes (`11..15b`), compute codomain $E' = E/\langle P\rangle$ by Vélu's formulas, and verify `Phi_ell(j(E), j(E')) == 0 mod p` and `j(E') in roots_Fp(Phi_ell(j(E), Y))` on `100.0%` of cases.
- **Explicit multi-level volcanoes (`21` total):**
  - `12` $2$-isogeny volcanoes: heights $h \in \{1, 2, 3, 4\} \times$ Kronecker classes $D_0 \in \{-11\text{ (inert)}, -8\text{ (ramified)}, -7\text{ (split)}\}$ with integer crater $j_0 \in \{-32768, 8000, -3375\}$ (all $|\text{Aut}| = 2$). Find primes $p = (t^2 + |D_0| \cdot (2^h u)^2)/4$ with $2 \nmid u$ and $p > 2^{11}$ so $v_2(v) = h$ exactly.
  - `9` $3$-isogeny volcanoes: heights $h \in \{1, 2, 3\} \times$ Kronecker classes $D_{\text{crater}} \in \{-7\text{ (inert)}, -12\text{ (ramified)}, -11\text{ (split)}\}$ with integer crater $j_0 \in \{-3375, 54000, -32768\}$ (all $|\text{Aut}| = 2$, $v_3(\text{crater conductor}) = 0$). Find primes $p = (t^2 + |D_{\text{crater}}| \cdot (3^h u)^2)/4$ with $3 \nmid u$ and $p > 2^{11}$ so $v_3(v) = h$ exactly.
  - Enumerate the full $\Phi_\ell$-connected volcano component by BFS from $j_0 \bmod p$, verifying exact level sizes, exact Kohel degree laws (crater horizontal degree $1 + (D_0/\ell) \in \{0, 1, 2\}$, crater & interior total algebraic degree $\ell + 1$, floor total degree $1$), and exact recovery of $v_\ell(v)$ on every vertex via shortest path length to the floor (`level = h - dist_to_floor` vs ground-truth BFS depth from crater).

### 3.2 Panel 2 — Positive Control B (Supersingular `F_{p^2}` `Phi_2` Ramanujan Expander)
- Sample `12` primes $p \equiv 3 \pmod 4$ across bit-lengths `[9, 9, 10, 10, 10, 11, 11, 11, 12, 12, 13, 13]`.
- Starting from supersingular $j = 1728 \in \mathbb{F}_{p^2}$, BFS over all $\mathbb{F}_{p^2}$-roots of $\Phi_2(j, Y) = 0$ (counted with algebraic multiplicity).
- Verify exact Eichler–Deuring vertex count $\#SS(p) = \lfloor p/12 \rfloor + \epsilon_p$, `100.0%` algebraic out-degree `= 3` (`0` floor vertices), simple-graph diameter $O(\log_2 p)$, and live meet-in-the-middle claw-finding + BFS shortest paths from `5` deterministic supersingular vertices per prime (`60` total targets) to $j = 1728$ (`100.0%` exact $\Phi_2(j_i, j_{i+1}) = 0$ path verification).

### 3.3 Panel 3 — Core Cold Prime-Order `E(F_p)` Audit (`32` Curves `12b..20b`)
- Deterministic corpus of `32` cold prime-order curves $E: y^2 = x^3 + A x + B$ (`4` curves each at `[12, 13, 14, 15, 16, 17, 18]` = `28` core curves + `4` curves at `20b`), with `j(E) notin {0, 1728}`, strictly prime order $N = \#E(\mathbb{F}_p) \ne p$, embedding degree $k = \text{ord}_N(p) > 20$, balanced across $p \equiv 1 \pmod 3$ and $p \equiv 2 \pmod 3$ (`>= 12` curves with $p \equiv 1, t \equiv 1 \pmod 3$ so $\Phi_3$ walks are richly exercised).
- **3A:** Exact Cantor–Zassenhaus $\mathbb{F}_p$-roots of $\Phi_2(j(E), Y) = 0 \pmod p$ and discriminant congruence $t^2 - 4p \bmod 8$.
- **3B:** Full $\Phi_3(j, Y) = 0 \pmod p$ BFS walk up to depth $L = 12$ from each curve; for every reached $j$-invariant (and concrete Vélu $3$-isogenous curve $E'$), verify `#E'(F_p) == N`, `ord_N(p)` invariance, `0` smooth/anomalous/small-$k$ neighbors, and live Vélu pushforward $\phi([k]G) = [k]\phi(G)$ along every step.
- **3C:** Across all `32` curves (`64` deterministic `pollard_rho_w16_neg` targets per curve = `2,048` verified cold solves for low-variance curve hardness estimation), compute Pearson correlation $r$ between (`phi3_root_count`, `v3_discriminant`, `j / p`) and curve-mean normalized Pollard-rho work `steps / sqrt(N)`, plus Miller–Madow bias-corrected mutual information `MI_bc = max(0, I_hat - (|X|-1)(|Y|-1)/(2 n ln 2))` on binary above/below-median contingency tables across the `2,048` solves.

### 3.4 Panel 4 — End-to-End Live Benchmarks (`28` Core `12b..18b` Curves)
- Evaluated on the `28` core curves (`12..18b`, `4` targets/curve = `112` solves):
  1. `pollard_rho_w16_neg`: `W=16` negation-aware cycle-free Pollard rho (`O(1)` working memory `< 2 KiB`), `112/112` verified `[k_rec]G == Q`, OLS `ops30` slope with `95%` CI.
  2. `phi3_volcano_walk_pushforward_rho`: performs the $\Phi_2/\Phi_3$ root-finding probe and walks up to `L = 12` Vélu $3$-isogeny pushforward steps `(E_0, G_0, Q_0) -> ... -> (E_s, G_s, Q_s)` when $\Phi_3$-roots exist (verifying `phi([k]G) == [k]phi(G)` on the pushed curve), then solves `(E_s, G_s, Q_s)` via identical `pollard_rho_w16_neg`: `112/112` verified, OLS `ops30` slope and ratio vs direct `pollard_rho_w16_neg`.
  3. `volcano_weak_neighbor_search`: explores all $\Phi_2$ and $\Phi_3$ $\mathbb{F}_p$-isogeny walks of depth `<= 12` seeking any curve with composite/smooth order, anomalous `#E' == p`, or embedding degree `k <= 20`, verifying `0/28` weak neighbors reached.

### 3.5 Panel 5 — Core Lean 4 Formalization
- File: `lean/IsogenyVolcanoModularPolyWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `>= 105` public theorems, `0 sorry`, standard axioms only).
- Formalizes exact $\Phi_2$/$\Phi_3$ symmetry & CM special evaluations (`rfl` / `decide`), Odd-Order $2$-Isogeny Isolation ($t^2 - 4p \equiv 5 \pmod 8$, $h_2 = 0$, $2 \nmid N$), Mod-3 Twist-Torsion Dichotomy, Kohel volcano degree & shortest-path-to-floor valuation recovery laws, Tate isogeny-chain order/primality/non-anomalousness/embedding-degree invariance over arbitrary walk length $L$, and coprime isogeny-chain DLP bijection.

## 4. Invalidating & Censoring Conditions
- Any Panel 1 Vélu vs $\Phi_2$/$\Phi_3$ discrepancy, Kohel degree mismatch, or $v_\ell(v)$ recovery error invalidates Panel 1.
- Any Panel 2 non-`3`-regular supersingular vertex, Eichler–Deuring count mismatch, or failed $\Phi_2$ claw-finding path invalidates Panel 2.
- Any Panel 3/4 ECDLP verification failure `[k_rec]G != Q`, Vélu pushforward failure, or Tate order mismatch invalidates Panels 3–4.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding timeout is recorded censored and never silently dropped.
