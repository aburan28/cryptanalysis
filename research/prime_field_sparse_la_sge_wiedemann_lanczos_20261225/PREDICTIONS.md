# Preregistered Predictions: PRIME-SPARSE-LA-SGE-WIEDEMANN-LANCZOS-FLOOR-20261225

Frozen in Commit 1 before code implementation or measurement execution (`EXP-PSLA-001`). Every quantitative prediction below is tagged `[pcc:unverified]`.

## P1 — Panel 1: 5-Solver Exact Parity & $O(d^2)$ vs $O(d^3)$ Speedup over $\mathbb{F}_N$
- **P1a (Exactness):** All `5` solvers (`dense_gauss`, `sge_peel`, `scalar_wiedemann`, `block_wiedemann_4`, `lanczos_mod_n`) recover exact nonzero right-kernel vectors (`A * v == 0 mod N`, `v != 0`) with `100.0%` (`60/60`) verification and `100.0%` normalized kernel-vector parity across all `12` synthetic matrices ($d \in \{64, 128, 256, 512\}$) `[pcc:unverified]`.
- **P1b (Asymptotic scaling):** OLS log-log `mul_mod_N` slope vs $d$ lands in `[2.80, 3.15]` for `dense_gauss` and in `[1.85, 2.20]` for `scalar_wiedemann`, `block_wiedemann_4`, and `lanczos_mod_n` `[pcc:unverified]`.
- **P1c (Live speedup at $d = 256..512$):** At $d = 512$, `lanczos_mod_n`, `scalar_wiedemann`, and `block_wiedemann_4` beat `dense_gauss` by `>= 10x` in `mul_mod_N` (and `lanczos_mod_n` by `>= 25x` in `mul_mod_N` and `>= 10x` in wall time) `[pcc:unverified]`.
- **P1d (Block depth & Lanczos matvecs):** `block_wiedemann_4` cuts sequential Krylov depth by `~3.5x..4.0x` relative to `scalar_wiedemann` at $d = 512$, while `lanczos_mod_n` uses `~2.0x..3.2x` fewer matvecs than `scalar_wiedemann` with $O(d)$ peak working memory (`< 64 KiB` at $d = 512$) `[pcc:unverified]`.

## P2 — Panel 2: $\mathbb{F}_p^*$ Power-Law Skew vs $E(\mathbb{F}_p)$ Uniform Weight-2 / Weight-3 Contrast
- **P2a ($\mathbb{F}_p^*$ smooth DLP control):** Across all `10` real safe-prime $\mathbb{F}_p^*$ instances (`20b..28b`), all `5` solvers verify `100.0%` (`50/50`) exact DLP recovery $g^{x_{\text{rec}}} \equiv h \pmod p$ `[pcc:unverified]`.
- **P2b ($\mathbb{F}_p^*$ heavy skew & `SGE` win):** On the real $\mathbb{F}_p^*$ smooth matrices, top-prime column frequency exceeds `20%` (`0.20..0.55`), column-degree `CV > 1.5`, `SGE` compresses active core dimension by `>= 2.0x` (targeting `2.0x..6.0x`), and `SGE + sparse` cuts LA ops by `>= 5.0x` relative to `dense_gauss` `[pcc:unverified]`.
- **P2c ($E(\mathbb{F}_p)$ uniform contrast & 3-XORSAT $2$-core stall):** On cold prime-field $E(\mathbb{F}_p)$ matrices (`12b..18b`), column-degree `CV` stays uniform (`< 0.85`, near Poisson $1/\sqrt{\overline{\deg}}$) with zero heavy-column skew; weight-2 ($m = 2$) matrices collapse under `SGE` to core dimension `<= 2` (exact $O(|B|)$ spanning-forest + cycle solve), whereas weight-3 ($m = 3$) matrices above the $c_3 = 0.818$ threshold retain a rigid $2$-core of `>= 60%` (`65%..90%`) of active columns `[pcc:unverified]`.

## P3 — Panel 3: Cold Prime-Field $E(\mathbb{F}_p)$ Impossible-$O(|B|)$-LA Harvest Floor (`24` Curves, `12b..18b`)
- **P3a (Exact verification):** `100.0%` verified `[k_rec]G == Q` across all `24` curves for `pollard_rho_w16` (`24/24`), `pollard_rho_w16_aa` (`24/24`), `ec_ic_m2` across all `5` solvers (`120/120`), and `ec_ic_m3` across all `5` solvers (`120/120`) — `288/288` total verified cold ECDLP solves `[pcc:unverified]`.
- **P3b (LA speedup is real):** Replacing `dense_gauss` with `sge_peel` / `lanczos_mod_n` / `block_wiedemann_4` cuts the LA stage by `>= 5x..50x` at `16b..18b` `[pcc:unverified]`.
- **P3c (Zero-LA counterfactual still loses `24/24`):** Even with `la_ops = 0` (literally free linear algebra!):
  - Honest `ec_ic_m2` (`harvest_ops`, OLS slope `~0.95..1.05`) and `ec_ic_m3` (`harvest_ops`, OLS slope `~0.62..0.72`) strictly lose to cold `W = 16` `<-1>`-rho (OLS slope `[0.44, 0.56]`, `O(1)` RAM `< 2 KiB`, neutral A/A parity) on `24/24` (`100%`) curves `[pcc:unverified]`.
  - Even the impossible **free-$S_3$-oracle + `la_ops = 0`** counterfactual (`|B| + harvest_trials >= 2 sqrt(2p)`) stays strictly above cold `W = 16` `<-1>`-rho on median rung cost across all rungs `12b..18b` (`ratio > 2.0x` at `18b`) `[pcc:unverified]`.

## P4 — Panel 4: Zero-Dep Core Lean 4 Formalization (`v4.34.1`)
- `lean/SparseLaHarvestFloor.lean` compiles cleanly via `lake build` in `< 15 s` with `>= 80` constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, and zero external dependencies `[pcc:unverified]`.

## Falsification Criteria
Any of the following triggers `falsifier_triggered = true`:
1. Any solver parity mismatch or unverified `[k_rec]G != Q` / `A v != 0` across Panels 1–3 `[pcc:unverified]`.
2. Failure of `lanczos_mod_n` or `block_wiedemann_4` to beat `dense_gauss` by `>= 10x` in `mul_mod_N` at $d = 512$ `[pcc:unverified]`.
3. Failure of `SGE` to compress real $\mathbb{F}_p^*$ smooth matrices by `>= 2.0x` in dimension `[pcc:unverified]`.
4. Any prime-field $E(\mathbb{F}_p)$ IC mode (`m = 2` or `m = 3`, even with `la_ops = 0`) beating cold `W = 16` `<-1>`-rho in median ops at `18b` or achieving OLS exponent `< 0.55` (honest) `[pcc:unverified]`.
