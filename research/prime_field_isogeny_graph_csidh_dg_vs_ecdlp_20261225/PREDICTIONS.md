# Pre-Registered Predictions (`PRIME-ISOGENY-GRAPH-CSIDH-DELFS-GALBRAITH-VS-ECDLP-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Exact `G_2(F_{p^2})` Eichler–Deuring Count, Ramanujan Bound, & `|V(F_p)|` Scaling):** Across all `18` deterministic primes $p \equiv 3 \pmod 4$ (`10..15b`), complete `G_2(F_{p^2})` construction verifies `18/18` (`100.0%`) exact Eichler–Deuring vertex counts $|V(G_2)| = \lfloor p/12 \rfloor + \varepsilon_p$, `18/18` (`100.0%`) exact Lanczos Ramanujan spectral gap $|\lambda_2| \le 2\sqrt{2} \approx 2.8284$ (with top eigenvalue $\lambda_1 = 3.0000$), and exact $\mathbb{F}_p$-rational supersingular vertex count $|V(\mathbb{F}_p)|$ scaling with OLS slope in `[0.40, 0.60]` (consistent with $\Theta(p^{1/2})$) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any Eichler–Deuring count mismatch, any $|\lambda_2| > 2\sqrt{2} + 10^{-6}$, or `|V(F_p)|` OLS slope outside `[0.35, 0.65]` `[pcc:unverified]`.

- **P2 (Panel 1 — Live Delfs–Galbraith `F_p`-Spine MITM `O(p^{1/4})` vs Full `G_2(F_{p^2})` MITM `O(p^{1/2})`):** Across `288` verified pairs each (`16` pairs/prime across `18` primes, `10..15b`), Delfs–Galbraith $\mathbb{F}_p$-spine MITM recovers `288/288` exact verified $\mathbb{F}_p$-isogeny chains with OLS `nodes_visited` slope in `[0.18, 0.34]` (consistent with $O(p^{1/4})$ and strictly `< 0.40`), whereas full `G_2(F_{p^2})` MITM recovers `288/288` exact verified $\Phi_2$-chains with OLS `nodes_visited` slope in `[0.42, 0.58]` (consistent with $O(p^{1/2})$) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any unverified path, Delfs–Galbraith slope `>= 0.40`, or full `G_2` slope `<= 0.38` `[pcc:unverified]`.

- **P3 (Panel 2 — Live `CSIDH` Commutativity & `O(p^{1/4})` Vectorization, `12..18b`):** Across all `14` exact `CSIDH` primes $p = 4\prod \ell_i - 1$ (`12..18b`), zero-dep Montgomery $x$-only Vélu evaluation achieves `448/448` (`100.0%`) exact $\text{Cl}(\mathcal{O}_K)$ Abelian commutativity and `224/224` (`100.0%`) verified `[e_rec] * E_0 == E_target` MITM vectorizations with OLS `steps` slope in `[0.19, 0.32]` (consistent with $O(\sqrt{h(-4p)}) = O(p^{1/4})$) and cardinality-normalized `steps / sqrt(h(-4p))` flat (`|slope| < 0.08`) `[pcc:unverified]`.

- **P4 (Panel 2 — Ordinary Prime-Order `E(F_p)` Cardinality & Closed-Cycle Rank-Invariance):** Over the exact same `14` primes (`12..18b`), matched ordinary prime-order curves $E(\mathbb{F}_p)$ satisfy $|E(\mathbb{F}_p)| = p + 1 - t$ with OLS slope in `[0.97, 1.03]` ($\Theta(p)$, vs `~ 0.50` for $h(-4p)$), and live exact Kohel–Vélu closed $\mathbb{F}_p$-isogeny cycles $E \to E_1 \to \dots \to E$ verify `100.0%` (`224/224` random points + `14/14` targets) exact scalar collapse $\psi(R) = [\lambda]R$ contributing `0` new independent rank $\bmod N$ (`det == 0 mod N` on `14/14` curves) `[pcc:unverified]`.

- **P5 (Panel 3 — Unified 3-Problem Head-to-Head Over Matched Primes `10..20b`):** Across `16` matched primes (`10..20b`, `128/128` verified solves per solver = `384/384` total):
  1. `F_p`-Supersingular `CSIDH`/Delfs–Galbraith MITM exhibits OLS `steps` slope in `[0.19, 0.32]` ($O(p^{1/4})$),
  2. Full `G_2(F_{p^2})` `2`-isogeny MITM exhibits OLS `nodes_visited` slope in `[0.43, 0.57]` ($O(p^{1/2})$),
  3. Cold ordinary prime-order `E(F_p)` `W = 16` Pollard $\rho$ (`< 2 KiB` RAM) exhibits OLS `steps` slope in `[0.43, 0.57]` ($O(p^{1/2})$),
  4. Both separation ratios `G_2 / CSIDH` and `Rho / CSIDH` grow with OLS slope in `[0.17, 0.33]` ($\Theta(p^{1/4})$), while `steps / sqrt(|StateSpace|)` collapses flat (`|slope| < 0.08`) for all three solvers `[pcc:unverified]`.

- **P6 (Lean 4 Formalization):** `lean/IsogenyGraphCsidhDgVsEcdlp.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 65` constructive proved theorems, `0 sorry`, and standard axioms only (`propext`, `Quot.sound`, `Classical.choice` at most) `[pcc:unverified]`.
