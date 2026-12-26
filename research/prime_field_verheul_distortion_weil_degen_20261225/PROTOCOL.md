# Protocol: `PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225` (`EXP-PWPD-001`)

**Wave:** 94C (Permanent Prime-Field `E(F_p)` ECDLP Research Campaign)
**Study ID:** `PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225`
**Experiment Spec:** `EXP-PWPD-001` (`EXP-PWPD-001.yaml` / `experiment.yaml`)
**Status:** Preregistered (Commit 1, frozen before implementation and measurement) `[pcc:unverified]`

---

## 1. Scientific Question

On supersingular $k = 2$ elliptic curves $E: y^2 = x^3 + a x$ over $\mathbb{F}_p$ ($p \equiv 3 \pmod 4$, trace $t = 0$, $\#E(\mathbb{F}_p) = p + 1 = 4N$), the non-$\mathbb{F}_p$-rational distortion map $\psi(x, y) = (-x, i y)$ over $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$ anti-commutes with $p$-Frobenius $\pi$:
$$\pi(\psi(P)) = (-\!x, -i y) = -\psi(P) \neq \psi(\pi(P)) = \psi(P)$$
for $P \in G_1 = E(\mathbb{F}_p)[N]$. Because $\psi(G)$ escapes the $\pi = 1$ eigenspace $G_1$ into the orthogonal $\pi = -1$ eigenspace $G_2 = E(\mathbb{F}_{p^2})[N] \cap \ker(\mathrm{Tr})$, the Type-1 symmetric Weil pairing $e_N(G, \psi(G)) \in \mu_N \subset T_2(\mathbb{F}_p) \subset \mathbb{F}_{p^2}^*$ has exact order $N$ ($e_N(G, \psi(G)) \neq 1$), enabling live sub-$\rho$ MOV transfer into $T_2(\mathbb{F}_p)$ $\mathbb{Z}[i]$ index calculus `[pcc:unverified]`.

On **ordinary** prime-order curves $E(\mathbb{F}_p)$ ($t \neq 0$) — including $j = 0$ (`secp256k1` family, $p \equiv 1 \pmod 3$) and $j = 1728$ ($p \equiv 1 \pmod 4$) curves carrying nontrivial GLV endomorphisms $\phi(x, y) = (\beta x, y)$ and $\psi(x, y) = (-x, i_p y)$, and even ordinary pairing-friendly $k = 3$ curves! — **Verheul's Theorem (2001)** forces every endomorphism $\phi \in \mathrm{End}(E)$ to commute with Frobenius $\pi$ ($\pi \circ \phi = \phi \circ \pi$), preserving the $\pi = 1$ eigenspace $G_1 = E(\mathbb{F}_p)[N] = \langle G \rangle$ and collapsing all self-pairings $e_N(P, \phi(P)) = 1$ identically. Furthermore, for any ordinary prime-order curve with $N > 2\sqrt{p}$ (all $p \ge 17$), embedding degree $k = 2$ is algebraically impossible (`N | (p + 1)` and `N | (p + 1 - t)` forces `N | t`, hence `t = 0`), and on cold prime-order ordinary curves $k = \mathrm{ord}_N(p) = \Theta(N)$ grows exponentially in $\log N$ `[pcc:unverified]`.

We test this exact **Type-1 vs Type-3 / Verheul non-existence wall** empirically across 5 panels and constructively in zero-dependency core Lean 4 (`v4.34.1`) `[pcc:unverified]`.

---

## 2. Five-Panel Experimental Architecture

### Panel 1 — Live Supersingular `k = 2` Type-1 Distortion-Map Weil/Tate Self-Pairing & Sub-Rho MOV Control A
- **Curve family:** `16` supersingular $k = 2$ curves $E: y^2 = x^3 + x$ over $\mathbb{F}_p$ with $p \equiv 3 \pmod 4$, $p = 4N - 1$ both prime, $N \in [2^{11}, 2^{20})$ (`12b..20b`, two curves per bit size at `12, 13, 14, 15, 16, 17, 18, 20` bits; exact bit schedule frozen in `SEEDS.json`) `[pcc:unverified]`.
- **Exact Miller's algorithm:** Implement shifted Weil pairing
  $$e_N(P, Q) = \frac{g_{P, R}(Q + S) / g_{P, R}(S)}{g_{Q, S}(P + R) / g_{Q, S}(R)}, \qquad g_{P, R}(X) = f_{N, P}(X)\,\Bigl(\frac{v_{P+R}(X)}{\ell_{P, R}(X)}\Bigr)^N,$$
  and reduced Tate pairing
  $$t_N(P, Q) = \Bigl(\frac{f_{N, P}(Q + S)}{f_{N, P}(S)}\Bigr)^{(p^2 - 1)/N}$$
  over $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$ with zero external crates.
- **Checks (`16` curves, `100` points per curve = `1,600` points):**
  1. Weil alternation: $e_N(P, P) = 1$ and $e_N(P, [k]P) = 1$ (`1,600/1,600`) `[pcc:unverified]`.
  2. Frobenius anti-commutation: $\pi(\psi(P)) = -\psi(P) \neq \psi(P)$ (`1,600/1,600`) `[pcc:unverified]`.
  3. Distortion non-degeneracy: $e_N(G, \psi(G)) \neq 1$, $e_N(G, \psi(G))^N = 1$, $t_N(G, \psi(G)) \neq 1$, $t_N(G, \psi(G))^N = 1$ (`16/16` curves) `[pcc:unverified]`.
  4. Bilinearity: $e_N(G, \psi([k]G)) = e_N(G, \psi(G))^k$ and $t_N(G, \psi([k]G)) = t_N(G, \psi(G))^k$ (`1,600/1,600`) `[pcc:unverified]`.
- **Live sub-$\rho$ $T_2(\mathbb{F}_p)$ $\mathbb{Z}[i]$ Index Calculus (`16` curves, `4` targets/curve = `64` solves):**
  - Transfer $g = e_N(G, \psi(G))$ and $h = e_N(Q, \psi(G)) = g^k$ into $T_2(\mathbb{F}_p)[N]$.
  - Use Cayley parameterization $w = (1 + t i)/(1 - t i)$ + 2D Lagrange–Gauss reduction on $\{(a, b) \in \mathbb{Z}^2 : b \equiv t a \pmod p\}$ to obtain $w = (a + b i)/(a - b i)$ with $a^2 + b^2 = O(p)$, factor $a^2 + b^2$ over Gaussian split primes $q \le B$, $q \equiv 1 \pmod 4$, eliminate modulo $N$, recover $k \bmod N$, and verify $[k]G = Q$.
  - Benchmark ops against matched `W = 16` negation Pollard $\rho$ on the same `64` targets; require sub-$\rho$ OLS slope $< 0.35 \ll 0.50$ `[pcc:unverified]`.

### Panel 2 — Live Ordinary `k = 3` Type-3 Pairing + Verheul Self-Pairing Collapse Control B
- **Curve family (`12` genuine ordinary $k = 3$ curves, $t \neq 0$, $N \mid (p^2 + p + 1)$, $\gcd(N, p^2 - 1) = 1$):**
  - `6` prime-order MNT $k = 3$ curves: $p = 12\ell^2 - 1$, $t = -1 \pm 6\ell$, $N = p + 1 - t$ prime (`6b..12b`, exact $h = 1$) `[pcc:unverified]`.
  - `6` $j = 0$ ordinary $k = 3$ curves ($y^2 = x^3 + b$, $p \equiv 1 \pmod 3$, $4p = t^2 + 3y^2$, $N \mid (p + 1 - t)$, $N \mid (p^2 + p + 1)$) carrying the explicit nontrivial GLV cube-root-of-unity endomorphism $\phi(x, y) = (\beta x, y)$ (`7b..10b` prime subgroup $N$) `[pcc:unverified]`.
- **Arithmetic over $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c_1 u - c_0)$:**
  - Construct genuine trace-zero $G_2 \in E(\mathbb{F}_{p^3})[N] \cap \ker(\mathrm{Tr})$ with $\pi(G_2) = [p]G_2 \neq G_2$.
  - Verify `12/12` curves and `1,200/1,200` targets (`100` per curve):
    1. **Type-3 Pairing Non-Degeneracy:** $e_N(G_1, G_2) \neq 1$, $e_N(G_1, G_2)^N = 1$, and exact bilinearity $e_N([k]G_1, G_2) = e_N(G_1, G_2)^k$ (`1,200/1,200`) `[pcc:unverified]`.
    2. **Verheul's Theorem Live:** For every curve — including all `6` $j = 0$ curves with nontrivial GLV $\phi(x, y) = (\beta x, y)$ — verify $\pi(\phi(G_1)) = \phi(\pi(G_1)) = \phi(G_1)$, $\phi(G_1) = [\lambda]G_1 \in G_1$, and $e_N(G_1, \phi(G_1)) = 1$ identically (`1,200/1,200`, `100.0%` self-pairing collapse despite $k = 3$ pairing-friendliness!) `[pcc:unverified]`.

### Panel 3 — Core Prime-Field Cold Ordinary `E(F_p)` Double Pairing Obstruction (`28` Cold Curves `12b..18b`)
- **Curve family (`28` cold ordinary curves `12b..18b`):**
  - `10` cold $j = 0$ prime-order curves ($y^2 = x^3 + b$, $p \equiv 1 \pmod 3$, $h = 1$, explicit GLV $\phi(x, y) = (\beta x, y)$) `[pcc:unverified]`.
  - `10` cold $j = 1728$ minimal-cofactor ($h = 2$, $\#E(\mathbb{F}_p) = 2N$, $N$ prime, $p \equiv 1 \pmod 4$) curves ($y^2 = x^3 + a x$, explicit GLV $\psi(x, y) = (-x, i_p y)$ with $i_p \in \mathbb{F}_p$ — same algebraic formula as Panel 1's distortion map, now $\mathbb{F}_p$-rational!) `[pcc:unverified]`.
  - `8` cold generic prime-order curves ($y^2 = x^3 + a x + b$, $j \notin \{0, 1728\}$, $h = 1$) `[pcc:unverified]`.
- **Sub-panel 3A (Exact $k = 2$ Impossibility + Exponential Embedding Degree $k = \mathrm{ord}_N(p)$):**
  - Verify `28/28` have $t \neq 0$, $\gcd(N, p + 1) = 1$ (`0/28` have $k = 2$), $\gcd(N, p^2 + p + 1) = 1$ (`0/28` have $k = 3$), and exact $k = \mathrm{ord}_N(p)$ scales as $\Theta(N)$ (OLS slope $\sim 1.0$, median $k/N \sim 0.50$) `[pcc:unverified]`.
- **Sub-panel 3B (Verheul Commutativity, Self-Pairing Collapse & Unreduced Miller Leakage on `28,000` Cold Points):**
  - Across `1,000` cold points per curve (`28,000` total):
    1. Exact Frobenius commutation $\pi(\phi(P)) = \phi(\pi(P))$ (`28,000/28,000`) `[pcc:unverified]`.
    2. Exact Weil self-pairing collapse $e_N(G, [k]G) = 1$ and $e_N(G, \phi(G)) = 1$ (`28,000/28,000`) `[pcc:unverified]`.
    3. Unreduced Miller intermediate leakage audit on $m(Q) = f_{N, G}(Q + S) / f_{N, G}(S) \in \mathbb{F}_{p^2}^*$: ROC-AUC predicting $\mathrm{LSB}(k)$ and $k > N/2$ in $[0.47, 0.53]$, Miller–Madow bias-corrected mutual information $\mathrm{MI}_{\mathrm{bc}} \le 0.010$ bits `[pcc:unverified]`.
- **Sub-panel 3C (Exact Non-Existence of $\mathbb{F}_{p^2}$ Distortion Maps):**
  - Exhaustively check all $\mathbb{F}_{p^2}$ Weierstrass automorphisms $(x, y) \mapsto (u^2 x, u^3 y)$ (`u^6 = 1` for $j = 0$, `u^4 = 1` for $j = 1728$, `u^2 = 1` for generic) AND verify $v_N(\#E(\mathbb{F}_{p^2})) = 1$ ($E(\mathbb{F}_{p^2})[N] = E(\mathbb{F}_p)[N]$) on `28/28` cold ordinary curves (`0/28` admit an $\mathbb{F}_{p^2}$ distortion map vs `16/16` supersingular $k = 2$ curves) `[pcc:unverified]`.

### Panel 4 — End-to-End Live Benchmarks & Live `secp256k1` Verification
Compare live:
1. `supersingular_k2_distortion_weil_subrho`: `16/16` curves (`64/64` verified solves), strictly sub-$\rho$ OLS slope $< 0.35 \ll 0.50$ vs matched `W = 16` Pollard $\rho$ `[pcc:unverified]`.
2. `ordinary_k3_type3_weil_pairing_verify`: `12/12` curves (`1,200/1,200` Type-3 non-degenerate $e_N(G_1, G_2) \neq 1$ vs `1,200/1,200` Verheul $e_N(G_1, \phi(G_1)) = 1$) `[pcc:unverified]`.
3. `cold_ec_pollard_rho_w16_neg`: `28` cold curves $\times 4$ seeds = `112/112` verified solves, $O(\sqrt{N})$ (`OLS ~ 0.50`), $O(1)$ RAM `[pcc:unverified]`.
4. `cold_ec_weil_self_pairing_probe`: `0/28` cold solves (`100.0%` degenerate $e_N = 1$) `[pcc:unverified]`.
5. `cold_ec_distortion_search_probe`: `0/28` cold solves (`0/28` distortion maps; Verheul non-existence) `[pcc:unverified]`.
6. Live `secp256k1` 256-bit arithmetic verification: $t \neq 0$, $\gcd(N, p + 1) = 1$, $\gcd(N, p^2 + p + 1) = 1$, $p^k \not\equiv 1 \pmod N$ for all $1 \le k \le 1000$, and exact $[\lambda]G = \phi(G) = (\beta G_x, G_y) \in G_1$ `[pcc:unverified]`.

### Panel 5 — Zero-Dependency Core Lean 4 Formalization (`>= 120` Public Theorems)
Formalize in `lean/VerheulDistortionWeilDegenEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `0 sorry`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`):
1. Exact **Bilinear Alternation Theorem** (`e(P, P) = 1 => e(P, [k]P) = 1` for all `k : Nat`, and `phi(P) = [lambda]P => e(P, phi(P)) = 1`).
2. Exact **Verheul Eigenspace Commutation Theorem** (`pi o phi = phi o pi` preserves `G_1 = Fix(pi)`, forcing `e(G, phi(G)) = 1` on cyclic `G_1`, plus contrapositive that distortion requires non-commutation, plus explicit supersingular anti-commutation vs ordinary `j = 0` / `j = 1728` commutation models).
3. Exact **Ordinary `k = 2` Impossibility Theorem** (`N = p + 1 - t`, `N | (p + 1)`, `|t| < N` implies `t = 0`; Hasse threshold for all `p >= 17`; `E(F_{p^2})[N] = E(F_p)[N]` rank-1 wall; exact MNT `k = 3` algebraic identity).
4. Exact **$\Omega(\sqrt{N})$ Square-Root Wall & `secp256k1` `2^{256}` Certification** (`t != 0`, `k != 1, 2, 3, 4, 6`, GLV `beta`/`lambda` identities, `6 * (2^{126})^2 < secp256k1_N`).

---

## 3. Invalidation, Safety & Reproducibility Controls
- Every discrete logarithm recovery is verified by exact curve scalar multiplication `[k_rec]G == Q`.
- Zero external crates (`Cargo.toml` empty `[dependencies]`), `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings.
- Every test and benchmark run is bounded by explicit timeouts (`timeout 15 cargo test --release`, `timeout 30 <binary>`), targeting `< 2 s` tests and `< 5 s` total benchmark wall time.
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`) and pinned `otto` certificate verification (`otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md`).
- Zero `PCC-*` IDs minted; every empirical figure carries `[pcc:unverified]`.
