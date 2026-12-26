# Pre-Registered Predictions (`PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Exact Modular Form Hecke Eigenforms & Supersingular Brandt Matrices):**
  - Panel 1A (`12` Cremona curves `11a1..37a1`, primes $p \le 97$, $q$-expansion $n \le 60$) achieves `100.0%` exact Hecke eigenform identity $T_\ell(f_E) = a_\ell(E) f_E$, `100.0%` exact commutativity $T_{\ell_1} T_{\ell_2}(f_E) = T_{\ell_2} T_{\ell_1}(f_E)$, and `100.0%` Ramanujan–Petersson bound $a_p^2 \le 4p$ on all good primes `[pcc:unverified]`.
  - Panel 1B (`12` primes `37..107`) achieves `12/12` (`100.0%`) exact Eichler–Deuring mass $\sum_i 1/|\operatorname{Aut}(E_i)| = (p-1)/24$, `100.0%` exact row-sums (`3` for $B(2)$, `4` for $B(3)$), `100.0%` detailed-balance symmetry, and `12/12` (`100.0%`) exact Brandt commutativity $B(2) B(3) = B(3) B(2)$ `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed Hecke/Brandt identity invalidates Panel 1 `[pcc:unverified]`.

- **P2 (Panel 2 — Geometric Vélu $\hat{\phi}\circ\phi = [\ell]$ & CM 6-Orbit Constant-Factor Speedup):**
  - Panel 2A (`24` ordinary curves `12..18b`, $\ell \in \{2, 3, 5\}$, `2,400` points) achieves `2,400/2,400` exact group homomorphism, `2,400/2,400` exact dual $\hat{\phi}(\phi(P)) = [\ell]P$, and `24/24` exact order preservation `#E'(F_p) = #E(F_p)` `[pcc:unverified]`.
  - Panel 2B (`12` prime-order $j = 0$ curves `12..18b`, `1,200` checks, `96` live solves per rho mode) achieves `1,200/1,200` exact $\psi([k]G) = [\lambda k]G$, `96/96` exact solves per mode, constant-factor step speedup in `[1.45, 2.05]` over negation-only rho (theory $\sqrt{3} \approx 1.732$) and `[2.05, 2.95]` over raw rho (theory $\sqrt{6} \approx 2.449$), with OLS log-log step slope in `[0.44, 0.56]` for all three modes (strictly $O(1)$ speedup, never sub-rho) `[pcc:unverified]`.

- **P3 (Panel 3A — Cold Prime-Order `E(F_p)` Geometric Hecke Scalar-Commutativity & Zero-Information Wall):**
  - Across `28` cold prime-order curves (`12..18b`, `28,000` targets), rational Elkies Vélu isogenies achieve `28,000/28,000` exact $\phi([k]G) = [k]\phi(G)$, `28,000/28,000` exact $\hat{\phi}(\phi(P)) = [\ell]P$ and $T_\ell^{\mathrm{rat}}(P) = [c_\ell \ell]P$, and `28/28` exact order preservation (`0/28` lose prime order) `[pcc:unverified]`.
  - Coordinate/trace probes on $x(\phi(Q))$ and $x(T_\ell^{\mathrm{rat}}(Q))$ show `0/28` leaking curves (`ROC-AUC(LSB(k))` mean in `[0.49, 0.51]`, `MI_bc` mean `< 0.005` bits, `max |Z| < 3.5` across all `28` curves) and `0/28` sub-rho Hecke solves `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* If any cold curve achieved `|Z| >= 3.5` (Bonferroni-significant across `28` curves) on `ROC-AUC(LSB(k))` or `MI_bc` or achieved a sub-rho Hecke solve `[pcc:unverified]`.

- **P4 (Panel 3B — Multi-Hop 3-Hop Isogeny-Chain Smoothness & Coordinate Invariance):**
  - Across `28` cold curves (`84` hops, `28,000` targets), `3`-hop rational isogeny chains verify `28,000/28,000` exact $\Phi_3([k]G) = [k]\Phi_3(G)$ and `84/84` exact order preservation, while $B$-smoothness fraction of $x(\Phi_3(Q))$ vs $x(Q)$ and `LSB(k)` `ROC-AUC` on $E_3$ vs $E_0$ show `|Welch Z| < 3.0` and `0/28` enriched/leaking curves `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* If multi-hop isogeny transport achieved `|Welch Z| >= 3.0` smoothness enrichment or `LSB(k)` predictability `[pcc:unverified]`.

- **P5 (Panel 4 — E2E Head-to-Head `W = 16` Negation Pollard $\rho$ on $E_0$ vs $E_1$):**
  - Across `112` targets (`28` curves $\times$ `4` targets), `W = 16` negation Pollard $\rho$ verifies `112/112` exact solves on $E_0$ and `112/112` exact matching solves on $E_1$, uses `< 1 KiB` (`< 1024 B`) working memory, exhibits OLS log-log step slope in `[0.44, 0.56]` on both $E_0$ and $E_1$, and shows statistically indistinguishable step counts (`|Welch Z| < 2.5`) vs `0/28` cold Hecke solves `[pcc:unverified]`.

- **P6 (Panel 5 — Pure Core Lean 4 Formalization):**
  - `lean/HeckeOperatorsModularCorrespondenceEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 165` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, and `#print axioms` strictly within `[propext, Quot.sound]` `[pcc:unverified]`.
