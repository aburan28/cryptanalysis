# Protocol: Wave 96C — Prime-Field `E(F_p)` Deuring–Lubin–Serre–Tate Canonical Lift, Mestre `2`-Adic `AGM`, & Teichmüller `p`-Adic Formal-Logarithm Wall

- **Study ID:** `PRIME-CANONICAL-LIFT-SATOH-AGM-TEICHMULLER-EC-WALL-20261225`
- **Experiment Spec ID:** `EXP-PAGM-001`
- **Status:** Frozen prior to implementation and measurement (Commit 1).
- **Scope:** Public synthetic ordinary binary curves `E(F_{2^n})` (`n in {5..12}`), synthetic anomalous prime-field curves (`#E(F_p) = p`, `12b..18b`), synthetic small-`|D|` ordinary CM curves (`D in {-7, -8, -11, -19, -43, -67, -163}`, `12b..18b`), and cold prime-order ordinary curves `E(F_p)` (`12b..18b`). Zero claims of breaking real cryptographic targets; `secp256k1` appears solely as a certified `gcd(N, p) = 1` formal theorem target in Core Lean 4. Every empirical number/ratio/exponent is tagged `[pcc:unverified]`.

## 1. Research Question

For any ordinary elliptic curve $E / \mathbb{F}_p$, the **Deuring–Lubin–Serre–Tate Canonical Lift $E^\uparrow / \mathbb{Z}_p$** is the unique characteristic-$0$ $p$-adic lift preserving the full endomorphism ring $\mathrm{End}(E^\uparrow) \cong \mathrm{End}(E)$ (characterized by $H_{D_\pi}(j^\uparrow) = 0$ in $\mathbb{Z}_p$, and powering Satoh's and Mestre's $O(n^{2+\varepsilon})$ $2$-adic `AGM` point-counting algorithms). Unlike generic LLL/Xedni lifts over $\mathbb{Q}$, the canonical lift carries exact algebraic structure without naive height explosion in $\mathbb{Z}_p$.

**Core question:** *Does lifting an ordinary prime-order $E(\mathbb{F}_p)$ ($\gcd(N, p) = 1$) to its algebraically structured Deuring–Serre–Tate Canonical Lift $E^\uparrow / \mathbb{Z}_p$ — or applying $p$-adic formal logarithms and Teichmüller $N$-torsion lifting — yield ANY sub-$\rho$ advantage for prime-field $E(\mathbb{F}_p)$ ECDLP?*

We test five tightly coupled panels to separate:
1. Why canonical lifting + `AGM` **succeeds** in polynomial time for **point counting** (Panel 1),
2. Why $p$-adic formal logarithms **succeed** in $O(\log p)$ time for **anomalous curves** $\#E(\mathbb{F}_p) = p$ on **non-canonical** lifts while collapsing to $0$ on the anomalous canonical lift (Panel 2A),
3. Why exact Newton–Hensel Deuring canonical lifts $E^\uparrow / (\mathbb{Z}/p^4\mathbb{Z})$ exist constructively on small-$|D|$ CM curves yet **identically annihilate** the $p$-adic formal logarithm on Teichmüller $N$-torsion lifts (Panel 2B),
4. Why cold ordinary prime-order $E(\mathbb{F}_p)$ ($\gcd(N, p) = 1$) hits a **double obstruction** — orthogonal splitting / Teichmüller $\log_E \equiv 0$ + one-time-pad noise on arbitrary lifts (Panel 3A) AND exponential Hilbert class-polynomial degree $h(D_\pi) = \Theta(\sqrt{p})$ / $\Omega(p)$ bit representation (Panel 3B) — losing unconditionally to $O(\sqrt{N})$ `W = 16` Pollard $\rho$ (Panel 4), and
5. A constructive zero-dependency Core Lean 4 formalization (`>= 120` public theorems, `0 sorry`) sealing the algebraic obstruction for all $r \ge 0$ and certifying `secp256k1` (Panel 5).

## 2. Exact Five-Panel Design

### Panel 1: Live Mestre `2`-Adic `AGM` Canonical-Lift Point-Counting Positive Control A
- **Dataset:** `16` distinct non-isomorphic ordinary binary curves $E_c(\mathbb{F}_{2^n}): y^2 + xy = x^3 + c$ across $n \in \{5, 6, 7, 8, 9, 10, 11, 12\}$ (`2` distinct Frobenius traces per $n$), frozen in `SEEDS.json`.
- **Method:** Zero-dependency exact unramified $2$-adic ring arithmetic in $R_M = (\mathbb{Z}/2^M\mathbb{Z})[t]/(f(t))$ ($M = 28$, monic lift of irreducible degree-$n$ polynomial $f$). Initialize $x_0 = b_0 / a_0 = 1 + 8\tilde{u}$ with $u^2 \equiv c \pmod 2$, iterate Mestre's $2$-adic AGM $a_{k+1} = (a_k + b_k)/2$, $b_{k+1} = \sqrt{a_k b_k}$ (normalized $x_{k+1} = 2\sqrt{x_k}/(1 + x_k)$ with exact Newton $2$-adic square root and inversion). Compute the exact $2$-adic norm $\alpha = N_{\mathbb{Z}_q/\mathbb{Z}_2}(a_k / a_{k+1}) \bmod 2^m$ ($m = n + 4$) and recover the exact Frobenius trace $t = \alpha + 2^n \alpha^{-1} \bmod 2^m$ (signed representative).
- **Additional check:** Verify exact univariate $2$-adic AGM quadratic convergence $v_2(a_{k+1} - b_{k+1}) = 2 v_2(a_k - b_k) - 3$ (`4 -> 5 -> 7 -> 11 -> 19 -> 35`).
- **Verification:** `16/16` (`100.0%`) exact match against brute-force point count $\#E_c(\mathbb{F}_{2^n}) = 2^n + 1 - t$ with polynomial $O(\mathrm{poly}(n))$ ring-operation scaling.

### Panel 2: Anomalous Smart Control (2A) & Exact Small-`|D|` Deuring Canonical Lift `E^up / (Z/p^4 Z)` (2B)
- **Panel 2A (Anomalous `#E(F_p) = p` Positive Control & Canonical-Lift Vanishing):**
  - `16` anomalous prime-field curves (`#E(F_p) = p`, `4` each at `12b, 14b, 16b, 18b`) frozen in `SEEDS.json`.
  - On a generic non-canonical lift $\tilde{E} / (\mathbb{Z}/p^2\mathbb{Z})$, execute exact Smart $p$-adic formal-logarithm recovery $k = \psi(\tilde{Q}) \psi(\tilde{G})^{-1} \bmod p$ using complete Renes–Costello–Batina projective addition over $\mathbb{Z}/p^2\mathbb{Z}$. Verify `16/16` (`100.0%`) exact `[k]G == Q` recovery in $O(\log p)$ group ops (`OLS` slope of $\log_2(\text{ops})$ vs $\log_2 p \approx 0.00 \ll 0.50$).
  - Construct the exact mod-$p^2$ canonical lift $E^{\mathrm{can}} / (\mathbb{Z}/p^2\mathbb{Z})$ by solving the linear shift $\psi_{\tilde{E}(\tilde{b} + p\Delta b)}(\tilde{G}) \equiv 0 \pmod p$, and verify `16/16` (`100.0%`) exact canonical-lift vanishing: $[p]\tilde{G} \equiv \mathcal{O} \pmod{p^2}$ and $\psi_{E^{\mathrm{can}}}(\tilde{G}) \equiv 0 \pmod p$.
- **Panel 2B (Exact Deuring Canonical Lift `E^up / (Z/p^4 Z)` on `16` Small-`|D|` Ordinary CM Curves):**
  - `16` ordinary CM curves with $D \in \{-7, -8, -11, -19, -43, -67, -163\}$ (`12b..18b`, prime odd-order subgroup $N$ with $\gcd(N, p) = 1$) frozen in `SEEDS.json`.
  - Use exact $p$-adic Newton–Hensel lifting over $\mathbb{Z}/p^4\mathbb{Z}$ (exact 4-limb base-$p$ arithmetic) on the exact Hilbert class polynomial $H_D(J) \equiv 0 \pmod{p^4}$ to obtain $j^\uparrow \in \mathbb{Z}/p^4\mathbb{Z}$ and construct $E^\uparrow: y^2 = x^3 + a^\uparrow x + b^\uparrow \pmod{p^4}$ matching $E(\mathbb{F}_p)$ modulo $p$.
  - Verify `16/16` (`100.0%`) exact $H_D(j(E^\uparrow)) \equiv 0 \pmod{p^4}$.
  - Across `1,000` deterministic targets per curve (`16,000` targets total), compute exact Teichmüller $N$-torsion lifts $P^\uparrow = [p^3 (p^{-3} \bmod N)] P_0 \in E^\uparrow(\mathbb{Z}/p^4\mathbb{Z})$ and verify `16,000/16,000` (`100.0%`) exact $[N]P^\uparrow \equiv \mathcal{O} \pmod{p^4}$ AND $\log_E(P^\uparrow) \equiv 0 \pmod{p^4}$ (exact formal-log kernel vanishing).

### Panel 3: Core Prime-Field Cold Ordinary `E(F_p)` Canonical-Lift Double Obstruction
- **Dataset:** `28` cold prime-order ordinary curves $E(\mathbb{F}_p)$ (`4` per bit-length across `12b..18b`, prime $N = \#E(\mathbb{F}_p) \ne p$, $\gcd(N, p) = 1$, fundamental discriminant $D_\pi = t^2 - 4p$ so $\mathrm{End}(E) = \mathbb{Z}[\pi] = \mathcal{O}_{D_\pi}$ unambiguously) frozen in `SEEDS.json`.
- **Panel 3A (Orthogonal Splitting & Teichmüller `log_E == 0` Collapse + Arbitrary-Lift OTP Audit — `28,000` Cold Targets):**
  - For `1,000` targets `(G, Q_i = [k_i]G)` per curve (`28,000` total):
    1. Compute fresh random Hensel lift $Q_{0,i} \in E^\uparrow(\mathbb{Z}/p^4\mathbb{Z})$ and exact Teichmüller projection $Q_i^\uparrow = [p^3 (p^{-3} \bmod N)] Q_{0,i}$.
    2. Verify `28,000/28,000` (`100.0%`) exact $[N]Q_i^\uparrow \equiv \mathcal{O} \pmod{p^4}$ and **`0/28,000`** non-zero formal-logarithm values ($\log_E(Q_i^\uparrow) \equiv 0 \pmod{p^4}$ identically).
    3. Decompose $Q_{0,i} = Q_i^\uparrow + K_i$ with $K_i \in E_1(\mathbb{Z}/p^4\mathbb{Z})$ and verify `28,000/28,000` exact equality $\log_E(Q_{0,i}) \equiv \log_E(K_i) \pmod{p^4}$.
    4. Measure exact Mann–Whitney ROC-AUC predicting the MSB of $k_i$ from $\log_E(Q_{0,i})/p \bmod p$, exact Miller–Madow bias-corrected mutual information $\mathrm{MI}_{\mathrm{bc}}$ (`16 x 16` bins, in bits) between $k_i / N$ and $(\log_E(Q_{0,i})/p) / p^3$, and Smart-ratio recovery rate across all `28` curves (`0/28` curves solve ECDLP).
- **Panel 3B (Exponential Class-Number `h(D_pi) = deg(H_{D_pi}) ~ Theta(sqrt(p))` Floor):**
  - Across all `28` cold curves, compute exact $|D_\pi| = 4p - t^2$, exact reduced primitive binary quadratic form class number $h(D_\pi) = \deg(H_{D_\pi}(J))$, exact OLS exponent of $\log_2 h(D_\pi)$ vs $\log_2 p$, and exact coefficient-height estimate $\Omega(p)$ bits to represent $H_{D_\pi}(J) \in \mathbb{Z}[J]$.

### Panel 4: End-to-End Live Benchmarks
- Compare five live measured arms in a single reproducible zero-dep Rust binary:
  1. `mestre_2adic_agm_point_count_control` (`16/16` verified binary curves, $O(\mathrm{poly}(n))$)
  2. `anomalous_smart_padic_log_control` (`16/16` verified anomalous solves + `16/16` canonical-lift vanishings, $O(\log p)$, OLS $\approx 0.00$)
  3. `cold_ec_pollard_rho_w16_neg` (`28 x 4 = 112/112` verified cold prime-order solves via `W = 16` negation Pollard $\rho$, $O(\sqrt{N})$, OLS $\approx 0.50$, $O(1)$ RAM)
  4. `cold_ec_canonical_teichmuller_log_probe` (`0/28` cold curve solves, `0/28,000` non-zero $\log_E(P^\uparrow)$, `AUC ~ 0.50`, `MI_bc ~ 0.000` bits)
  5. `cold_ec_canonical_hilbert_degree_floor` (`28/28` exact $h(D_\pi)$, OLS $\approx 0.45..0.55$, $\Omega(p)$ representation bits)

### Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 120` Public Theorems)
- Formalize in `lean/CanonicalLiftSatohAgmTeichmullerWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`):
  1. Inductive coprimality $\gcd(N, p) = 1 \implies \forall r,\, \gcd(N, p^r) = 1$.
  2. Constructive Orthogonal `p`-Adic Splitting & Homomorphism Vanishing Theorem: every additive homomorphism $\phi : \mathbb{Z}/N\mathbb{Z} \to \mathbb{Z}/p^r\mathbb{Z}$ is identically zero when $\gcd(N, p) = 1$, contrasted with non-zero identity homomorphism when $N = p$ (anomalous).
  3. Constructive Teichmüller Idempotent Projector Theorem (`[u]` with $p^r \mid u$ and $u \equiv 1 \pmod N$ annihilates $E_1$, fixes $E(\mathbb{F}_p)$ pointwise, is idempotent, and forces arbitrary-lift one-time-pad invariance).
  4. Exact `2`-adic AGM quadratic convergence identity $(a+b)^2 - 4ab = (a-b)^2$, valuation recurrence $v_2(a_{k+1} - b_{k+1}) \ge 2 v_2(a_k - b_k) - 3$, closed-form quadratic doubling $k_n = 2^n + 3$, and Mestre fixed point $2 \cdot 3 - 3 = 3$.
  5. Discriminant / reduced-form bounds, $\Omega(\sqrt{N})$ generic square-root birthday wall, and constructive $2^{256}$ `secp256k1` certification ($\gcd(N_{\mathrm{secp256k1}}, p_{\mathrm{secp256k1}}) = 1 \implies \forall r,\, \phi = 0$).

## 3. Falsification Criteria & Invalidation Rules

- **Falsifier (`FALSIFIER-CANONICAL-LIFT-SUB-RHO`):** Triggered if ANY of the following holds:
  1. Any of the `28,000` cold prime-order Teichmüller lifts exhibits $\log_E(P^\uparrow) \not\equiv 0 \pmod{p^4}$; OR
  2. Arbitrary Hensel lifts `P_0 = P^up + K` on cold curves exhibit `|AUC - 0.5| >= 0.03` OR `MI_bc >= 0.02` bits OR systematically recover $k$ on $\ge 1/28$ curves; OR
  3. Cold curve Hilbert class-polynomial degree $h(D_\pi)$ exhibits sub-polynomial / sub-$\sqrt{p}$ scaling (`OLS < 0.30`).
- **Invalidation Rules (any violation voids the run):**
  - Panel 1 Mestre AGM recovers $< 16/16$ exact traces vs brute force.
  - Panel 2A Smart attack recovers $< 16/16$ anomalous discrete logs OR $< 16/16$ canonical-lift vanishings.
  - Panel 2B fails $H_D(j^\uparrow) \equiv 0 \pmod{p^4}$ on any of `16` CM curves OR fails $[N]P^\uparrow \equiv \mathcal{O} \pmod{p^4}$ / $\log_E(P^\uparrow) \equiv 0 \pmod{p^4}$ on any of `16,000` targets.
  - Panel 4 Pollard $\rho$ verifies $< 112/112$ cold solves.
  - Panel 5 Lean 4 has $< 120$ public theorems, any `sorry`, any non-standard axiom, or `lake build >= 15 s`.
  - Rust clippy emits any warning, `cargo test --release` takes $\ge 15\,\text{s}$, or `benchrec` wall time $\ge 20\,\text{s}$.
