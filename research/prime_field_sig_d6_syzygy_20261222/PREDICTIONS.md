# SIG-D6-SYZYGY-CASCADE-20261222 — Pre-registered Predictions

Frozen prior to implementation and measurement (Commit 1).

| ID | Metric / Test | Predicted Outcome | Kill / Falsification Criterion |
|---|---|---|---|
| **P1 (Unit-slope positive control)** | `planted_syzygy_control` excess $\Delta N_{\mathrm{syz}}$ vs planted multiplicity $c \in \{0, 1, 2, 3\}$ at leading planted degree $D = d_{\mathrm{syz}}$ | Exact linear slope $+1.000000$ (`1_000_000` ppm), residual $0$ | Any slope $\ne +1.000000$ invalidates the trivial-syzygy subtractor (infrastructure stop). |
| **P2 (Trivial-syzygy soundness)** | Every Koszul generator $m(f_j e_i + f_i e_j)$ and idempotent generator $m(f_j + 1) e_j$ lies in $\ker(\Phi_D)$, and $N_{\mathrm{syz}}(D) \ge 0$ | Zero soundness violations across all $(n, D)$ cells and arms | Any generator with nonzero image under $\Phi_D$ or negative $N_{\mathrm{syz}}(D)$ invalidates the run. |
| **P3 (Chained $S_3$ vs shape-matched null: syzygy excess)** | $\Delta N_{\mathrm{syz}}(n, D) = N_{\mathrm{syz}}^{\mathrm{S3}}(n, D) - N_{\mathrm{syz}}^{\mathrm{null}}(n, D)$ for $n \in \{6, 9, 12, 15\}, D \in \{2, 3, 4, 5, 6\}$ | Null hypothesis: no monotonic growth with $n$ exceeding $2\times$ null variance at $n = 15$ | Falsified if monotonic growth in $n$ and $\ge 2\times$ null variance at $n = 15$. |
| **P4 (Effective $d_{\mathrm{reg}}(n)$ deficit)** | $d_{\mathrm{reg}}^{\mathrm{null}}(n) - d_{\mathrm{reg}}^{\mathrm{S3}}(n)$ across $n \in \{6, 9, 12, 15\}$ | Null hypothesis: deficit $< 1$ at $n = 15$ | Falsified if deficit $\ge 1$ persisting through $n = 15$. |
| **P5 (A/A target-point stability)** | Independent `chained_s3` target sets (`aa_a` vs `aa_b`) | Near-zero mean difference in $N_{\mathrm{syz}}(D)$ and $\operatorname{rk}(M_D)$ | Large systematic shift indicates seed/target leakage or RNG bias. |
