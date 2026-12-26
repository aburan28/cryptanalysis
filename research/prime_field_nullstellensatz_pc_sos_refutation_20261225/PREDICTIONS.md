# Pre-Registered Predictions (`PRIME-NULLSTELLENSATZ-PC-SOS-REFUTATION-DEGREE-20261225`)

All thresholds and expected ranges below are frozen before implementation and execution (`[pcc:unverified]`).

- **P1 (Live Positive Control A — Exact `d_NS` & `d_PC` on Linear, `PHP`, & `F_{p^3}` Weil-Descent):**
  - **P1a (Linear/Affine):** `12/12` (`100%`) unsatisfiable linear systems yield exact `d_NS = 1`, `d_PC = 1`, and verified $\sum a_i f_i == 1$ (`[pcc:unverified]`).
  - **P1b (`PHP_n^{n+1}`, $n = 2, 3, 4$):** All `3` instances (`n = 2, 3, 4`) yield exact `100%` verified full polynomial certificates $\sum a_i f_i == 1$ with strictly growing $d_{\mathrm{NS}} = n + 1 \in \{3, 4, 5\}$ and $d_{\mathrm{PC}} \ge \lceil n/2 \rceil + 1$ (specifically `d_PC = 2, 3, 3` or `2, 3, 4`, strictly satisfying $d_{\mathrm{PC}} \le d_{\mathrm{NS}}$ and Razborov's lower bound) (`[pcc:unverified]`).
  - **P1c (`F_{p^3}` Weil-Descent `S_3`):** `24/24` (`100%`) unsatisfiable `F_{p^3}` Weil-descent `S_3` ideals across $p \in \{19, 31, 37, 43, 61, 67\}$ yield exact verified $\sum a_i f_i == 1$ with **constant** $d_{\mathrm{NS}} \le 4$ and $d_{\mathrm{PC}} \le 3$ (or $\le 4$ in 3-var lift) independent of $p$ (`OLS slope vs p` in `[-0.01, 0.01]`, identically `0.000`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed certificate identity $\sum a_i f_i \ne 1$, any $d_{\mathrm{PC}} > d_{\mathrm{NS}}$, or any `F_{p^3}` ideal requiring $d_{\mathrm{NS}} > 4$ (`[pcc:unverified]`).

- **P2 (Live Positive Control B — `Sherali–Adams` / `SoS` on Planted Controls vs Cold `E(F_p)`):**
  - **P2a (Planted Controls):** `32/32` (`100%`) planted linear modular constraints (`12b..18b`) and `64/64` (`100%`) planted `2`-bit and `3`-bit constrained ECDLP instances achieve exact `100%` bit and scalar recovery in $O(1)$ algebraic steps (`[pcc:unverified]`).
  - **P2b (Cold `12b..18b` `E(F_p)`):** Across all `32` cold prime-order curves (`12b..18b`), degree-2 SoS spectrahedron pseudo-marginals cluster tightly around `0.500` (`mean in [0.47, 0.53]`), rounding bit accuracy shows zero statistically significant lift over `50%` random guessing (`max |Z| < 2.0`), exact $k^*$ recovery is `0/32` (`0%`), and degree-2 Walsh energy ratio $W_{\le 2}/W_{\text{total}}$ decays exponentially as $(b + \binom{b}{2}) / (2^b - 1)$ (`[pcc:unverified]`).
  - *Falsification / positive lead:* If degree-2 SoS rounding on cold `12b..18b` curves achieves bit accuracy with $|Z| \ge 3.0$ or recovers `>= 2/32` exact keys (`[pcc:unverified]`).

- **P3 (Core Cold Prime-Field `E(F_p)` Audit — Linear Growth `d_NS = Omega(|B|)` & `d_PC = Omega(|B|)`):**
  - Across `32` cold prime-order `E(F_p)` curves (`12b..20b`) and `|B| = 3..12` (`320` direct $(x_1, x_2)$ + `320` symmetric $(e_1, e_2)$ ideals = `640` instances), `100%` (`640/640`) certificates verify $\sum a_i f_i == 1$ and `100%` (`640/640`) PC derivation traces replay cleanly (`[pcc:unverified]`).
  - On `100%` of direct $(x_1, x_2)$ instances: $d_{\mathrm{NS}}(Q, B) \ge |B| + 1$ (expected $2|B| + 2$ generically, OLS slope vs $|B|$ in `[1.80, 2.10]`), $d_{\mathrm{PC}}(Q, B) \ge |B|$ (OLS slope vs $|B|$ in `[0.95, 2.05]`), and **ZERO** $O(1)$-degree refutations occur for $|B| \ge 5$ (`[pcc:unverified]`).
  - On `100%` of symmetric $(e_1, e_2)$ instances: $d_{\mathrm{NS}}^{\mathrm{sym}}(Q, B) \ge |B|$ and $d_{\mathrm{PC}}^{\mathrm{sym}}(Q, B) \ge |B| - 1$, both growing strictly linearly with $|B|$ (`OLS slope >= 0.90`), forcing Macaulay dimension $\Omega(|B|^2)$ and per-trial `fmul` scaling as $\Omega(|B|^{2..6})$ (`[pcc:unverified]`).
  - *Falsification / positive lead:* If `>= 1%` of unsatisfiable cold prime-field ideals at $|B| \ge 8$ admit a refutation of degree $d_{\mathrm{PC}} \le 4$ or if OLS slope of $d_{\mathrm{PC}}(|B|)$ is `< 0.50` (`[pcc:unverified]`).

- **P4 (End-to-End Live ECDLP Benchmarks, `12b..18b`, `100%` Verified `[k_rec]G == Q`):**
  - All `16` prime-field curves (`64/64` `pollard_rho_w16`, `16/16` `direct_s3_eval_fp_ic`, `16/16` `ns_refute_s3_fp_ic`) and `12` composite-extension `E(F_{p^3})` curves (`12/12` `ns_weil_descent_fp3_control`) verify `[k_rec]G == Q` `100%` (`[pcc:unverified]`).
  - `pollard_rho_w16` scales at OLS `fmul` slope in `[0.44, 0.56]` ($\approx 0.50$); `direct_s3_eval_fp_ic` scales strictly worse (`slope >= 0.65`, losing on `16/16` curves at `14..18b`); `ns_refute_s3_fp_ic` suffers catastrophic refutation blowup (`slope >= 1.10`, losing by `> 100x` at `18b`) (`[pcc:unverified]`).
  - Live `ns_weil_descent_fp3_control` exhibits constant $d_{\mathrm{NS}} \le 4$ per trial and **strictly sub-rho** single-target $S_3$ descent scaling (`OLS fmul slope in [0.25, 0.42]`, `< 0.50`), alongside `100%` verified cold full-ECDLP solves (`[pcc:unverified]`).

- **P5 (Zero-Dependency Core Lean 4 Formalization):**
  - `lean/NullstellensatzPcSosRefutation.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 80` constructive `0-sorry` theorems, zero external dependencies, zero `native_decide`, and standard axioms only (`[pcc:unverified]`).
