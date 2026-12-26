# Pre-Registered Predictions (`PRIME-MODULAR-FORM-HECKE-SATO-TATE-BSD-RANK-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Positive Control A: Exact Modularity & Hecke Algebra on `11a1`):** Expanding $f_{11}(q) = q \prod_{m \ge 1} (1 - q^m)^2 (1 - q^{11m})^2$ up to $n = 1,000$ matches $p + 1 - \#E_{11a1}(\mathbb{F}_p)$ on **`100.0%`** (`165/165`) of all good primes $p \le 1,000$ ($p \notin \{2, 3, 11\}$), with `100.0%` exact Hecke multiplicativity $a_{mn} = a_m a_n$ for all coprime pairs $m n \le 1,000$ and `100.0%` exact prime-power identity $a_{p^2} = a_p^2 - p$ across all good primes $p^2 \le 1,000$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any single modularity or Hecke discrepancy (`[pcc:unverified]`).

- **P2 (Panel 1 — Sato–Tate Semicircle vs CM Dichotomy across `p <= 3,000`):** Across all `425+` good primes $p \le 3,000$, all four non-CM curves (`11a1 r=0`, `37a1 r=1`, `389a1 r=2`, `5077a1 r=3`) match the Sato–Tate semicircle CDF with `KS < 0.08`, empirical second moment $\mathbb{E}[x_p^2] \in [0.21, 0.29]$ (theory `0.25`), and fourth moment $\mathbb{E}[x_p^4] \in [0.09, 0.16]$ (theory `0.125`), whereas both CM curves (`32a1: y^2 = x^3 - x` and CM `j = 0: y^2 = x^3 + 1`) exhibit the `~50%` supersingular $a_p = 0$ spike (`Pr[a_p = 0] in [0.45, 0.55]`), `KS > 0.40`, and `> 15 sigma` separation from non-CM curves (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any non-CM curve with `KS >= 0.10` or any CM curve with `KS <= 0.35` or separation `<= 15 sigma` (`[pcc:unverified]`).

- **P3 (Panel 2 — Positive Control B: Planted Small-Height Rational Lift & Quadratic Néron–Tate Height Explosion):**
  - On `37a1` ($r = 1$, $P_0 = (0, 0)$), the naive logarithmic height $h(k) = \log_2 \max(|u_k|, |v_k|)$ over $k = 1..16$ follows exact quadratic growth $h(k) \approx c k^2 + d$ with OLS $R^2 > 0.99$ (`[pcc:unverified]`).
  - On planted tiny-height targets ($h([k]P_0) < 0.45 \log_2 p$) across `37a1`, `389a1`, and `5077a1` at `16b..24b`, Euclidean Rational Reconstruction recovers the exact global rational lift with **`100.0%`** accuracy in $O(\log p)$ field ops, beating matched $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ by **`10x..500x+`** (`[pcc:unverified]`).
  - Once $k > \sqrt{\log_2(p)/(2c)}$ (already by $k \ge 6..9$ at `16b..24b` on `37a1`), rational reconstruction fails abruptly (`0%` recovery past the cliff) (`[pcc:unverified]`).

- **P4 (Panel 3 — Cold Prime-Field `E(F_p)` Zero Lift & Zero Observable Leakage across `r = 0..3`):**
  - Across `8,000` cold random targets (`100`/curve across `80` prime-order curves `12b..18b` spanning `11a1`, `37a1`, `389a1`, `5077a1`, `cold_random`), Euclidean Rational Reconstruction yields **`~0.0%`** (`< 0.10%`) valid $\mathbb{Q}$-rational lifts, matching the trivial $O(1/p)$ coincidence rate (`[pcc:unverified]`).
  - Across `16,000` cold targets (`200`/curve), global rank $r$, normalized trace $x_p$, $|x_p|$, and rational-reconstruction minimum convergent bit-length all yield `AUC in [0.493, 0.507]` and `MI_bc <= 0.0002` bits (`[pcc:unverified]`).
  - *Falsification / positive lead:* If any rank `r >= 1` cohort yielded cold rational-lift rate `>= 1.0%` or any global modular/rank observable achieved `AUC >= 0.52` or `MI_bc >= 0.005` bits (`[pcc:unverified]`).

- **P5 (Panel 4 — Live ECDLP Rank Invariance across `80` Curves `12b..18b`):**
  - All `320/320` $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ solves (`4` seeds/curve) and `80/80` $m = 2$ $S_3$ IC solves verify `[k_rec]G == Q` (`100.0%`) (`[pcc:unverified]`).
  - All `5` families (`r = 0, 1, 2, 3`, `cold_random`) exhibit OLS Pollard-$\rho$ `gae` exponents in `[0.45, 0.55]` (`0.50` inside every `95%` CI), normalized group-op ratios `~1.00x`, and pairwise Welch $|Z| < 2.0$ across every rank pair (`r = 3` vs `r = 0` vs `cold_random`) (`[pcc:unverified]`).
  - $W = 16$ $\langle -1 \rangle$-rho beats $m = 2$ $S_3$ IC in `ops30` on **`100.0%`** (`80/80`) of curves regardless of BSD rank $r$ (`[pcc:unverified]`).
  - *Falsification / positive lead:* If high rank `r = 3` (`5077a1`) yielded OLS rho exponent `< 0.44` or beat `r = 0` / `cold_random` by `> 15%` with `|Z| > 3.0` (`[pcc:unverified]`).

- **P6 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):** `lean/ModularHeckeSatoTateBsd.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, and standard axioms only (`[pcc:unverified]`).
