# Preregistered Predictions (`PRIME-HARD-WEAK-GLUING-20261225`)

Frozen in Commit 1 prior to implementation and measurement. All numeric thresholds are preregistered predictions `[pcc:unverified]`.

- **P1 (Gluing Exactness & Anomalous 2-Torsion Obstruction):**
  - Across all `28` constructed pairs (`14` Hard $\times$ Supersingular $k=2$ and `14` Prime-Order Hard $\times$ Anomalous, `12..18b`), `100.0%` of smooth genus-2 curves $C / \mathbb{F}_p$ pass $\operatorname{disc}(f_6) \ne 0$, `100.0%` of `2,800+` tested pairs satisfy $\Phi(P_1 + P_2, R_1 + R_2) = \Phi(P_1, R_1) + \Phi(P_2, R_2)$ and $\widehat{\Phi}(\Phi(P, R)) = ([2]P, [2]R)$ with `0` discrepancies, and `100.0%` of cofactor-$4$ Hard $\times$ Anomalous pairs exhibit the Frobenius $2$-torsion mismatch over $\mathbb{F}_p$ resolved over $\mathbb{F}_{p^3}$. [pcc:unverified]

- **P2 (Channel 1 — Positive Control on $E_{\mathrm{aux}}$):**
  - On all `1,400` Hard $\times$ Anomalous instances (`14` curves $\times$ `100` random $(k_{\mathrm{hard}}, k_{\mathrm{aux}})$), the $\omega_1$-component $\ell_1$ of the $\mathbb{Z}/p^2\mathbb{Z}$ genus-2 formal-group logarithm on $[p N_{\mathrm{hard}}]\tilde{D}$ recovers $k_{\mathrm{aux}}$ in `1` query with `100.0%` accuracy (`1,400 / 1,400`). [pcc:unverified]

- **P3 (Channel 1 — Exact Hard-Factor Differential Decoupling):**
  - On the same `1,400` instances, the $\omega_2$-component $\ell_2$ vanishes identically (`0 mod p`) on `100.0%` (`1,400 / 1,400`) of trials; every linear combination $c_1 \ell_1 + c_2 \ell_2$ exhibits `0.000` bits of conditional mutual information with $k_{\mathrm{hard}}$ given $k_{\mathrm{aux}}$; and direct $[N_{\mathrm{hard}}]\tilde{P}$ formal-group residues across `32` independent $\mathbb{Z}/p^2\mathbb{Z}$ lifts cover distinct uniform residues in $\mathbb{F}_p$ with zero deterministic recovery of $k_{\mathrm{hard}}$. [pcc:unverified]

- **P4 (Channel 2 — Positive Control & Pairing Orthogonality on Hard $\times$ Supersingular $k=2$):**
  - Across all `14` Hard $\times$ Supersingular $k=2$ curves (`2,800` pairing tests), the genus-2 Miller Tate pairing $e_{\ell_{\mathrm{aux}}}$ is non-degenerate and solves $k_{\mathrm{aux}}$ in $\mathbb{F}_{p^2}^*$ on `100.0%` of positive-control targets, while simultaneously satisfying $e_{\ell_{\mathrm{aux}}}(\Phi(O, R_1), \Phi(Q_{\mathrm{hard}}, O)) = 1$ on `100.0%` (`2,800 / 2,800`) of trials and exact product invariance $e_{\ell_{\mathrm{aux}}}(\Phi(O, R_1), \Phi(Q_{\mathrm{hard}}, R_2)) = e_{E_{\mathrm{aux}}, \ell_{\mathrm{aux}}}(R_1, R_2)^2$ on `100.0%` (`2,800 / 2,800`) of trials (`0` bits leakage of $k_{\mathrm{hard}}$). [pcc:unverified]

- **P5 (Channel 3 — Free-$R_{\mathrm{aux}}$ Coset Conservation):**
  - Across `100,000+` enumerated smooth degree-$2$ divisors on both families, `100.0%` of free-$R_{\mathrm{aux}}$ smooth hits $D(R_{\mathrm{aux}}) = (A_1) + (A_2) - D_\infty$ satisfy $\pi_1(A_1) + \pi_1(A_2) = [2]Q_{\mathrm{hard}}$; on Prime-Order Hard $\times$ Anomalous, two-way set equivalence holds on `100.0%` of divisors (hit-rate ratio `1.000`); on Cofactor-$4$ Hard $\times$ Supersingular, the free-$R_{\mathrm{aux}}$ hit-rate ratio relative to direct $E_{\mathrm{hard}}$ $2$-SUM is $\le 1.000$ (specifically $\approx 0.25$ due to index-$4$ $\operatorname{im}(\Phi)$). [pcc:unverified]

- **P6 (Channel 3 — Matched E2E Scaling vs $W = 16$ Pollard Rho, `12..18b`):**
  - Both $W = 16$ cycle-free Pollard rho and the glued free-$R_{\mathrm{aux}}$ coset even-cycle graph solver achieve `100.0%` exact DLP recovery (`224 / 224` solves each), with both exhibiting square-root scaling exponent $\alpha \in [0.46, 0.56]$ in `log(ops)` vs `log(N)`. The glued coset solver uses strictly more field multiplications (`fmuls` ratio $> 3.0\times$) and higher wall time than matched Pollard rho at every bit size `12..18b`, confirming no sub-rho advantage. [pcc:unverified]

- **P7 (Formalization):**
  - `lean/HardWeakGluing.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with `0 sorry`, standard axioms only (`propext`, `Classical.choice`, `Quot.sound` or fewer), zero external dependencies, and $\ge 32$ proved theorems formalizing all three decoupling / conservation obstructions. [pcc:unverified]
