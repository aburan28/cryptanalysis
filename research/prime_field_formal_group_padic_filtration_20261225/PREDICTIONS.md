# Pre-Registered Predictions (`PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Formal Group Additivity & Anomalous `O(log p)` Collapse):**
  - Across `24` genuine prime-field anomalous curves (`#E(F_p) = p`, `12b..26b`), our exact $\mathbb{Z}/p^4\mathbb{Z}$ projective arithmetic and invariant-differential formal logarithm achieve **`2,400/2,400` (`100.0%`)** exact additivity $\log_{\hat{E}'}(P'_1 + P'_2) \equiv \log_{\hat{E}'}(P'_1) + \log_{\hat{E}'}(P'_2) \pmod{p^4}$ (while naive uniformizer $z'$ fails additivity on `>99%` of pairs due to nonzero $a_1, a_2$ terms) `[pcc:unverified]`.
  - Live `anomalous_formal_log_smart` verifies **`24/24` (`100.0%`)** exact `[k_rec]G == Q` recovery with OLS `ops` scaling slope **`< 0.10`** (`<< 0.50`), **`240/240` (`100.0%`)** exact invariance across `10` random Hensel lifts per curve, and beats matched $W=16$ $\langle -1\rangle$-Pollard rho decisively (`> 50x` at `24..26b`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed formal-log additivity check, any failed anomalous recovery, any lift variance, or OLS slope `>= 0.15` `[pcc:unverified]`.

- **P2 (Positive Control B — Planted Zero-Offset Ordinary Recovery):**
  - On `28` cold ordinary prime-order curves (`#E = N != p`, `12b..18b`), given the consistent zero-offset lift $\tilde{Q} = [k]\tilde{G} \bmod p^4$ ($U = \mathcal{O}$), `planted_zero_offset_padic_log` recovers exact `[k_rec]G == Q` on **`28/28` (`100.0%`)** curves with OLS `ops` scaling slope **`< 0.10`** (`<< 0.50`) and control `AUC = 1.0000`, `MI_bc = 1.0000` bits `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed zero-offset recovery or OLS slope `>= 0.15` `[pcc:unverified]`.

- **P3 (Core Cold Ordinary $p$-Adic One-Time-Pad & Higher-Precision Underdetermination):**
  - On the same `28` cold ordinary curves (`gcd(N, p) = 1`), `cold_padic_formal_log_probe` recovers **`0/28`** targets at precisions `p^2`, `p^3`, and `p^4` (and `0/28` under `20`-lift averaging) `[pcc:unverified]`.
  - Perturbing $x(\tilde{Q}) \mapsto x(\tilde{Q}) + c \cdot p$ ($c = 0..19$) yields **`560/560` (`100.0%`)** exact affine-shifted residues with **`20/20`** distinct residues on all `28/28` curves `[pcc:unverified]`.
  - Across **`28,000`** canonically lifted cold targets (`1,000`/curve), ROC `AUC` falls in **`[0.493, 0.507]`** and Miller–Madow bias-corrected `MI_bc` is **`<= 0.0002` bits** (vs `1.0000` on anomalous and zero-offset controls), with higher `p^2, p^3` digits also showing null `AUC in [0.485, 0.515]` and `MI_bc <= 0.0005` bits `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* If `cold_padic_formal_log_probe` achieved `>= 2/28` cold recoveries, or `|AUC - 0.5| > 0.015`, or `MI_bc > 0.002` bits `[pcc:unverified]`.

- **P4 (End-to-End Live Benchmarks & `p`-Adic Lifted Rho Overhead):**
  - Both `cold_pollard_rho_w16_neg` (`112/112` verified, $O(1)$ RAM) and `padic_lifted_rho_w16` (`112/112` verified, stepping in $E(\mathbb{Z}/p^2\mathbb{Z})$) exhibit OLS `ops` scaling slopes in **`[0.44, 0.58]`** (consistent with $\Theta(N^{1/2})$), while `padic_lifted_rho_w16` incurs a strict **`> 4x`** arithmetic overhead over `cold_pollard_rho_w16_neg` on all `28/28` curves `[pcc:unverified]`.

- **P5 (Zero-Dependency Core Lean 4 Formalization):**
  - `lean/FormalGroupPadicFiltrationWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 105`** public theorems, `0 sorry`, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound` at most) `[pcc:unverified]`.
