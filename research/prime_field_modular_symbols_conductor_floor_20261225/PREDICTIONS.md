# Pre-registered Predictions: PRIME-MODULAR-SYMBOLS-CONDUCTOR-FLOOR-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — Positive Control: Live Manin Symbols $M_2(\Gamma_0(N))$ & Exact Eichler–Shimura (`9` levels, `10` curves):**
   - Exact rational Manin-symbol reduction will yield $\dim S_2^+(\Gamma_0(N)) = g(X_0(N))$ (`1, 1, 1, 1, 1, 1, 1, 1, 2`) on `9/9` (`100%`) levels $N \in \{11, 14, 15, 17, 19, 20, 21, 32, 37\}$.
   - Exact Heilbronn–Merel Hecke eigenvalues of $T_\ell$ ($\ell \in \{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31\}$, $\ell \nmid N$) will match Frobenius traces $a_\ell(E) = \ell + 1 - \#E(\mathbb{F}_\ell)$ on `100%` of `(curve, ell)` pairs across all `10` curves (`11a1`, `14a1`, `15a1`, `17a1`, `19a1`, `20a1`, `21a1`, `32a1`, `37a1`, `37b1`).
   - Exact projective-line size $|\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})| = \psi(N) = N \prod_{q \mid N}(1 + 1/q) \ge N + 1$ will hold on `9/9` levels, confirming linear $\Omega(N)$ scaling of the Manin-symbol presentation in the conductor $N$.

2. **Panel 2 — Cryptographic `E(F_p)` Global Lift Conductor & Naive-Height Floor (`H <= 108,000,000`, `30` primes `8..17b`, `480` target curves):**
   - Exhausting $H(A, B) = \max(4|A|^3, 27 B^2) \le 108{,}000{,}000$ ($|A| \le 300, |B| \le 2000$) will yield `> 500,000` (well above `100,000`) distinct rational $j$-invariants over $\mathbb{Q}$.
   - Across `30` primes (`8..17b`), exact $j$-invariant coverage of $\mathbb{F}_p$ will follow $1 - \exp(-c_J H^{5/6}/p)$, with OLS slope of $\log H_{50}(p)$ vs $\log p$ lying in `[1.12, 1.28]` (matching theoretical **`6/5 = 1.20`**).
   - Across `480` random prime-order target curves $E_0 / \mathbb{F}_p$, both the minimum-height discriminant $|\Delta_{\min}|$ and the minimum-radical modular-symbol dimension $\psi(\mathrm{rad}_{\min})$ across ALL box hits will grow super-linearly ($\Omega(p^{1.0})$ to $\Omega(p^{1.2})$), with $\psi(\mathrm{rad}_{\min}) / \sqrt{p}$ diverging as $\Omega(p^{0.5\text{--}0.7})$ strictly worse than Pollard $\rho$.

3. **Panel 3 — Best-Case Oracle Control: Planted Small-Conductor Rank-1 & Rank-2 `E(Q)` Curves (`37a1`, `43a1`, `53a1`, `61a1`, `389a1`, `14..22b`):**
   - **Control 3A:** `100%` of exact `BigInt` rational multiples $[m]P_0$ ($m = 1 \dots 30$) across all `35` prime-order reductions (`14..22b`) will satisfy $([m]P_0) \bmod p = [m](P_0 \bmod p)$ with zero discrepancies; naive height $h_{\mathrm{naive}}(x([m]P_0))$ will grow quadratically ($m^2$, OLS log-log slope in `[1.85, 2.15]`), with denominator decimal digits exceeding `100` digits (already `> 100` digits by $m = 15$ on `389a1` $P_2$ and by $m \le 30$ across the family).
   - **Target 3B:** All `120/120` (`100%`) planted small-scalar controls ($k \in \{2, 3, 4, 5\}$) will be recovered by bounded-$d$ search and 2D Gauss/LLL rational reconstruction. Across `120` cold targets $\times$ `64` shifts (`7,680` shift probes, `14..20b`), cold lift hits will stay within generic Mordell–Weil ball density $O(M_{\mathrm{ball}}(D_{\max}) / N)$ (`z < 3.0`, `0` sub-$\rho$ cold solves on `b >= 16`). Matched `W = 16` cycle-free Pollard $\rho$ will solve `120/120` (`100%`) cold targets with `0` A/A drift and $S_\rho \in [1.0, 2.8]$, strictly outperforming the lift-attack expected work $S_{\mathrm{lift}}$ on every bit-length `14..20b` by a factor growing as $\Omega(\sqrt{N} / (\log N)^{r/2})$.

4. **Panel 4 — Constructive Lean 4 Formalization (`lean/ModularSymbolsConductorFloor.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will finish in `< 15 s` with `>= 55` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-PMSCF` will NOT trigger (`falsifier_triggered = false`), and full end-to-end Rust execution will finish in `< 45 s`.
