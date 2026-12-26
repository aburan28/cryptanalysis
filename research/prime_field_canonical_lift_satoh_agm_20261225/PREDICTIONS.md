# Pre-Registered Predictions: Wave 96C (`PRIME-CANONICAL-LIFT-SATOH-AGM-TEICHMULLER-EC-WALL-20261225`, `EXP-PAGM-001`)

Frozen prior to implementation and measurement (Commit 1). Every empirical prediction is evaluated against the zero-dependency Rust harness output and audited via `otto`. All empirical numbers, ratios, and exponents carry `[pcc:unverified]`.

- **P1 (Panel 1 — Live Mestre `2`-Adic `AGM` Point-Counting Positive Control A, confidence 0.99):**
  Exact unramified $2$-adic ring arithmetic in $(\mathbb{Z}/2^M\mathbb{Z})[t]/(f(t))$ with Mestre's `2`-adic AGM recovers **`16/16` (`100.0%`)** exact Frobenius traces $t$ matching brute-force $\#E_c(\mathbb{F}_{2^n}) = 2^n + 1 - t$ across $n \in \{5..12\}$ in polynomial time ($O(\mathrm{poly}(n))$ ring operations), and univariate $2$-adic AGM verifies exact quadratic precision doubling $v_2(a_k - b_k) \in \{4, 5, 7, 11, 19, 35\}$ `[pcc:unverified]`.

- **P2 (Panel 2A — Anomalous Smart Positive Control & Canonical-Lift Exception, confidence 0.99):**
  Across `16` anomalous prime-field curves (`#E(F_p) = p`, `12b..18b`), Smart's $p$-adic formal-logarithm attack on non-canonical lifts recovers **`16/16` (`100.0%`)** exact discrete logarithms in $O(\log p)$ group operations (`OLS` slope of $\log_2(\text{ops})$ vs $\log_2 p \in [-0.05, 0.15] \ll 0.50$), AND on the exact mod-$p^2$ canonical lift $E^{\mathrm{can}}$, **`16/16` (`100.0%`)** curves satisfy $[p]\tilde{G} \equiv \mathcal{O} \pmod{p^2}$ with $\psi_{E^{\mathrm{can}}}(\tilde{G}) \equiv 0 \pmod p$ identically `[pcc:unverified]`.

- **P3 (Panel 2B — Exact Small-`|D|` Deuring Canonical Lift `E^up / (Z/p^4 Z)` & Teichmüller Kernel Vanishing, confidence 0.99):**
  Across `16` small-$|D|$ ordinary CM curves ($D \in \{-7, -8, -11, -19, -43, -67, -163\}$, `12b..18b`), exact $p$-adic Newton–Hensel lifting achieves **`16/16` (`100.0%`)** exact $H_D(j(E^\uparrow)) \equiv 0 \pmod{p^4}$, and across `16,000` targets (`1,000`/curve), exact Teichmüller $N$-torsion lifting $P^\uparrow = [p^3 (p^{-3} \bmod N)] P_0$ achieves **`16,000/16,000` (`100.0%`)** exact $[N]P^\uparrow \equiv \mathcal{O} \pmod{p^4}$ AND **`16,000/16,000` (`100.0%`)** exact formal-log kernel vanishing $\log_E(P^\uparrow) \equiv 0 \pmod{p^4}$ `[pcc:unverified]`.

- **P4 (Panel 3A & 3B — Cold Prime-Field Double Obstruction, confidence 0.99):**
  Across `28` cold prime-order ordinary curves (`12b..18b`, `28,000` targets):
  1. **`28,000/28,000` (`100.0%`)** exact Teichmüller lifts satisfy $[N]Q^\uparrow \equiv \mathcal{O} \pmod{p^4}$ with **`0/28,000`** non-zero formal logarithms ($\log_E(Q^\uparrow) \equiv 0 \pmod{p^4}$ identically).
  2. **`28,000/28,000` (`100.0%`)** arbitrary Hensel lifts $Q_0 = Q^\uparrow + K$ satisfy $\log_E(Q_0) \equiv \log_E(K) \pmod{p^4}$ (pure one-time pad independent of $k$), yielding ROC-AUC $\in [0.485, 0.515]$, bias-corrected mutual information $\mathrm{MI}_{\mathrm{bc}} < 0.005$ bits, and **`0/28`** curves recovering $k$ via Smart formal-log ratios.
  3. Exact reduced-quadratic-form class number $h(D_\pi) = \deg(H_{D_\pi}(J))$ scales as $\Theta(\sqrt{p})$ with OLS slope $\in [0.45, 0.55]$ ($\Omega(p)$ representation bits for $H_{D_\pi}(J)$ over $\mathbb{Z}$) `[pcc:unverified]`.

- **P5 (Panel 4 & Panel 5 — Live Benchmarks & Zero-Dep Core Lean 4 Formalization, confidence 0.99):**
  Matched `W = 16` negation Pollard $\rho$ verifies **`112/112` (`100.0%`)** cold prime-order solves (`OLS` slope $\approx 0.50$, $O(1)$ RAM) while canonical-lift Teichmüller formal-log probes achieve **`0/28`** cold solves; total `benchrec` wall time is $< 5\,\text{s}$ (`< 20 s` budget). `lean/CanonicalLiftSatohAgmTeichmullerWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in $< 15\,\text{s}$ with **$\ge 120$ public constructive theorems**, `0 sorry`, zero external dependencies, and standard axioms `[propext, Quot.sound]` only — sealing the orthogonal splitting / homomorphism vanishing theorem, Teichmüller idempotence, $2$-adic AGM quadratic convergence, and $2^{256}$ `secp256k1` certification `[pcc:unverified]`.
