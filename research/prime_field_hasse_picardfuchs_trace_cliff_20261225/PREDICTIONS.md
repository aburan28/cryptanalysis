# Pre-Registered Predictions (`PRIME-HASSE-PICARDFUCHS-TRACE-CLIFF-20261225`)

All quantitative predictions and falsification thresholds below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Control 1A — Exact Deuring–Igusa `H_p(lambda)` & Picard–Fuchs `2F1` ODE):** Across all `24` primes `p in [29..1009]`, the Picard–Fuchs differential operator $\lambda(1-\lambda)H_p''(\lambda) + (1-2\lambda)H_p'(\lambda) - \frac{1}{4}H_p(\lambda)$ vanishes identically mod $p$ on `24/24` (`100.0%`) primes; across all `>= 2,000` sampled Legendre curves $E_\lambda$, the congruence $H_p(\lambda) \equiv (-1)^{(p-1)/2} t(E_\lambda) \pmod p$ holds on `100.0%` of curves and the supersingular root equivalence $H_p(\lambda) \equiv 0 \pmod p \iff t(E_\lambda) = 0$ holds on `100.0%` of curves (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any nonzero Picard–Fuchs coefficient mod $p$ or any single trace/supersingular mismatch `[pcc:unverified]`.

- **P2 (Control 1B — Exact Dwork `p`-Adic Hypergeometric Unit-Root Formula):** Across all `14` primes `p in [29..251]` and all `168` ordinary Legendre curves (`12`/prime, $H_p(\lambda) \not\equiv 0 \pmod p$), the Dwork ratio $u_p(\lambda) = (-1)^{(p-1)/2} F_2(\hat{\lambda}) / F_1(\hat{\lambda}^p) \bmod p^2$ at the Teichmüller lift $\hat{\lambda} = \lambda^p \bmod p^2$ recovers the exact Frobenius trace $u_p + p/u_p \equiv t(E_\lambda) \pmod{p^2}$ on `168/168` (`100.0%`) curves (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any single mismatch mod $p^2$ `[pcc:unverified]`.

- **P3 (Control 1C — Weak Trace Trio `t_E in {0, 1, 2}` Live Solves):** Across all `36` weak-trace curves (`12` each at `14..20b`):
  - `t_E = 0` (`12/12`): exact embedding degree $k = 2$, `100%` non-trivial modified Tate pairings in $\mathbb{F}_{p^2}^*$ and verified `[s_rec]P == Q` MOV transfer solves;
  - `t_E = 1` (`12/12`): exact anomalous `#E(F_p) = p`, `100%` live Smart $\mathbb{Z}/p^2\mathbb{Z}$ $O(\log p)$ solves verifying `[s_rec]P == Q`;
  - `t_E = 2` (`12/12`): exact embedding degree $k = 1$, `100%` non-trivial reduced Tate pairings DIRECTLY in $\mathbb{F}_p^*$ and verified `[s_rec]P == Q` solves (`[pcc:unverified]`).

- **P4 (Panel 2 — Instantaneous Trace Cliff `t_E in {-4, -3, -2, -1, 3, 4, 5, 6}`):** Across all `128` curves (`16` per trace, `14..22b` prime subgroup order $r$):
  - `128/128` (`100.0%`) satisfy the deterministic lower bound $k = \text{ord}_r(p) = \text{ord}_r(t_E - 1) \ge \lceil \log_{|t_E - 1|}(r - 1) \rceil$;
  - `0/80` curves above `16b` (and `0/128` curves overall at `14..22b`, unless a tiny Fermat/Mersenne $r$ occurs below `16b`) exhibit $k \le 20$; specifically `0` curves above `16b` have $k \le 20$;
  - Median normalized embedding degree `median k / (r - 1)` lands in `[0.35, 0.70]` (near `0.50`), and the OLS log-log slope of $\log_2(k)$ vs $\log_2(r)$ lands in `[0.85, 1.15]` (consistent with `1.00`, linear in $r$) (`[pcc:unverified]`).
  - *Falsification of cliff / positive lead:* If `>= 5` curves above `16b` exhibited $k \le 20$ or OLS slope `< 0.75` `[pcc:unverified]`.

- **P5 (Panel 3 — Near-Weak vs Matched Generic Parity & $j$-Line Continuity Failure):** Across `32` near-weak curves (`8` each of $t_E = -1$, $t_E = 3$, $t_E = 4$, and $|j - 1728| \le 32$ on $p \equiv 3 \pmod 4$) vs `32` matched generic mid-Hasse prime-order curves (`14..18b`):
  - `128/128` (`100.0%`) cold $W = 16$ Pollard $\rho$ solves verify `[k_rec]G == Q`;
  - Near-weak vs generic ratios stay near `1.00x` (`m = 2` yield ratio in `[0.95, 1.05]`, Pollard $\rho$ normalized step ratio in `[0.85, 1.15]`), and ALL five Welch two-sample separation statistics (`m2_yield`, `pearson_abs`, `mi_z`, `fwht_z`, `rho_norm`) satisfy `max |Z| < 2.0` (`0` statistical separation);
  - Moreover, the `8` $j$-adjacent curves ($|j(E) - 1728| \le 32$) exhibit generic-sized traces (median $|t_E| > 0.2 \sqrt{p}$), confirming complete $j$-line discontinuity (`[pcc:unverified]`).
  - *Falsification / positive lead:* Any metric showing `|Z| >= 3.0` separation favoring attack on near-weak curves (`m = 2` yield enrichment, coordinate bias, or Pollard $\rho$ speedup) `[pcc:unverified]`.

- **P6 (Panel 4 — Zero-Dependency Core Lean 4 Formalization):** `lean/HassePicardFuchsTraceCliff.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` constructive proved theorems, `0 sorry`, and standard axioms only (`propext`, `Quot.sound`, `Classical.choice` at most) (`[pcc:unverified]`).
