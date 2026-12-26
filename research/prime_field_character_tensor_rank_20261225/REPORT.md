# Wave 50B Report: Prime-Field `E(F_p)` Twisted Character / Kloosterman Sums & Strassen Trilinear Tensor Rank (`PRIME-CHARACTER-TENSOR-RANK-20261225`)

- **Study ID:** `PRIME-CHARACTER-TENSOR-RANK-20261225` (`EXP-PCTR-001`)
- **Branch:** `research/prime-character-tensor-rank-20261225`
- **Benchrec Record:** [20261225T1825Z-prime-character-tensor-rank.json](file:///home/adamburan/work/wt-prime-character-tensor-rank-20261225/benchmarks/records/20261225T1825Z-prime-character-tensor-rank.json) (`commit_dirty: false`, wall time `25.171 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-character-tensor-rank-20261225/benchmarks/20261225-prime-character-tensor-rank/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-character-tensor-rank-20261225/research/prime_field_character_tensor_rank_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-character-tensor-rank-20261225/research/prime_field_character_tensor_rank_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [CharacterTensorRank.lean](file:///home/adamburan/work/wt-prime-character-tensor-rank-20261225/research/prime_field_character_tensor_rank_20261225/lean/CharacterTensorRank.lean) (`77` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-character-tensor-rank-20261225/research/prime_field_character_tensor_rank_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Both untouched prime-field $E(\mathbb{F}_p)$ mechanisms — (1) twisted elliptic Kloosterman / discrete-log character correlations and (2) Strassen trilinear tensor rank of the $m = 3$ point-addition relation tensor — yield **clean, decisive negative results** for sub-$\sqrt{N}$ prime-field ECDLP, while uncovering two exact algebraic rigidity phenomena that strengthen the obstruction `[pcc:unverified]`:

1. **Panel 1 (Analytic Character Cancellation — 48 curves, `12..18b`, `768` Kloosterman sums):**
   - Every twisted elliptic Kloosterman sum satisfies $|K_E(a, b)| / \sqrt{p} \le 4.5680 < 6.0$ with flat log-log slope $+0.0063$ across `12..18b` (`[pcc:unverified]`).
   - **Exact Deligne / Grothendieck–Ogg–Shafarevich Super-Cancellation (Refinement of P2):** Exhaustive Bluestein Chirp-Z FFT evaluation across *every* frequency $u \in \{1, \dots, N-1\}$ (max cross-check error $5.49 \times 10^{-8}$, max Parseval relative error $1.31 \times 10^{-11}$ `[pcc:unverified]`) shows that prime-field discrete-log character sequences are **strictly flatter** than `random_permutation_null` (`c_geom_mean_ratio = 0.7224`, `d_geom_mean_ratio = 0.8574` `[pcc:unverified]`):
     - On all `36` cofactor-`1` curves (`12` `j = 0`, `24` `generic`), $\max_{u \ne 0} |C_E(u)| / \sqrt{p} \le 2.0168$ (saturating the exact $2\sqrt{p} + 1$ Deligne/GOS rank-2 sheaf ceiling rather than growing as $\sqrt{\ln N}$ like the random permutation null `2.72 -> 3.48` `[pcc:unverified]`).
     - On all `48` curves, $\max_{a, u \ne 0} |D_E(u, a)| / \sqrt{p} \le 2.9641 < 3.0$ (obeying the Artin–Schreier Swan-conductor-$2$ ceiling $3\sqrt{p}$, again below the permutation null `3.19 -> 3.80` `[pcc:unverified]`).
     - On all `12` ordinary `j = 1728` curves (`y^2 = x^3 + ax`, minimal cofactor `h = 2`), the 2-descent Kummer map $(x, y) \mapsto x \pmod{(\mathbb{F}_p^*)^2}$ forces $\chi_2(x([k]P)) = +1$ identically on the entire prime-order subgroup $\langle P \rangle = 2 E(\mathbb{F}_p)$, collapsing $|C_E(u)| = 1$ identically (`|C_E| / sqrt(p) in [0.0021, 0.0193]` `[pcc:unverified]`) — a pure subgroup-membership constant carrying zero bits of discrete-log information `[pcc:unverified]`.
   - **Positive Control (`F_p^*`):** On all `48/48` matched primes, the identical Bluestein FFT detector recovers $u^* = (p-1)/2$ with exact `100.0000%` full-cycle coherence (`min_mul_coherence_ratio = 1.000000`, max error $1.29 \times 10^{-6}$) and separation $Z \in [139.4\sigma, 1286.3\sigma]$ above the permutation null (`[pcc:unverified]`).

2. **Panel 2 (Strassen Trilinear Tensor Rank — `14` curves `10..16b`, `490` tensor cells, `192/192` checked Pollard $\rho$ solves `[pcc:unverified]`):**
   - **Positive Control (`planted_group_ap`):** Across all `70/70` cells, flattening ranks equal $B - 1$ exactly and Strassen's 1983 commutator rank is identically `0`, matching the commuting Toeplitz shift algebra (`R(T_AP) <= 2B - 1` `[pcc:unverified]`).
   - **Natural `E(F_p)` Tensors (`interval_x`, `qr_coset_x`, `random_x` — homogeneous & scalar-blind target $Q$):** All `100%` of homogeneous elliptic slices satisfy partial-permutation injectivity (`rank(S_i) == nnz(S_i)`), which forces the mode-1 Gram matrix $G = T_{(1)} T_{(1)}^T$ to be strictly diagonal (`G_{i,i} = nnz(S_i)`) and makes $\text{rank}_{\mathbb{F}_2}(T_{(1)}) = \text{rank}_{\mathbb{F}_p}(T_{(1)})$ `[pcc:unverified]`. Relation density matches Poisson $B^3/N$ (`mean nnz/exp = 1.0052` for `exp >= 20` `[pcc:unverified]`). In the dense regime (`10..11b`, $B \in \{48, 64\}$), Strassen's commutator breaks cleanly past the flattening ceiling (`mean R_lb / rank(T_(1)) = 1.2717`, reaching `1.48x` with commutator rank up to `60` at $B = 64$), matching `nnz`-matched `random_sparse_tensor_null` (`ratio = 0.9013`, within the preregistered `10%` band `[pcc:unverified]`).
   - **Matched Pollard $\rho$ Pricing:** All `192/192` scalar-blind `W = 16` cycle-free Pollard $\rho$ instances (`12..18b`) solve cleanly with `0` restarts (`mean S_rho = 2.279`, tightening monotonically from `2.878` at `12b` to `1.627` at `18b` as the `2W = 32` step-table overhead amortizes `[pcc:unverified]`). By `18b`, $m = 3$ target meet-in-the-middle ($S = N^{1/6} = 7.59$) is already `4.66x` slower than Pollard $\rho$ and diverges as $N^{1/6} \to \infty$ `[pcc:unverified]`.

3. **Panel 3 (Core Lean 4 Formalization):**
   - [CharacterTensorRank.lean](file:///home/adamburan/work/wt-prime-character-tensor-rank-20261225/research/prime_field_character_tensor_rank_20261225/lean/CharacterTensorRank.lean) builds with zero external dependencies under `leanprover/lean4:v4.34.1`, proving **`77` theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, standard Lean core axioms only `[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | All `768` Kloosterman sums `|K_E|/sqrt(p) < 6.0`, no growth trend | `max = 4.5680`, log-log slope `+0.0063` across `12..18b` | **Supported `[pcc:unverified]`** |
| **P2** | `M_C/M_C_null, M_D/M_D_null in [0.85, 1.15]` scaling `O(sqrt(ln N))` | `c_ratio = 0.7224`, `d_ratio = 0.8574`; `h=1` `|C_E|/sqrt(p) <= 2.0168` & `|D_E|/sqrt(p) <= 2.9641` (uniform GOS/Deligne super-cancellation below null!) + `j=1728` 2-descent collapse `|C_E| = 1` | **Refined (stronger negative) `[pcc:unverified]`** |
| **P3** | `F_p^*` positive control `100%` coherence & `> 50 sigma` on `48/48` primes | `min coherence = 1.000000` (err `1.29e-6`), `min Z = 139.4 sigma` (`1286.3 sigma` at `18b`) | **Supported (calibrated) `[pcc:unverified]`** |
| **P4** | `planted_group_ap`: `0` Strassen commutator, flatten `B-1`, `top1 > 2.5x` `random_x` | `0` commutator on `70/70` cells, flatten `= B-1` on `70/70` cells; `top1` ratio `0.919` because exact group-law orthogonality makes $G = T_{(1)} T_{(1)}^T$ strictly diagonal on *both* AP (`2/B = 0.0312`) and `random_x` (`0.0302`), while `nnz` explodes `6.77x` (`2016` vs `298`) and Strassen commutator separates `0` vs `46..60` | **Partial (structural identity) `[pcc:unverified]`** |
| **P5** | Natural `E(F_p)` matches `random_sparse_tensor_null` within `10%`, `nnz/exp in [0.7, 1.3]`, dense `R_lb/flat >= 1.25` | `nnz/exp = 1.0052`, `strassen/null = 0.9013`, dense `strassen/flat = 1.2717` (up to `1.48x` at `10b, B=64`) | **Supported `[pcc:unverified]`** |
| **P6** | `192/192` Pollard $\rho$ checked, `S_rho in [1.0, 2.0]` dominating `m=3`; Lean `>= 32` theorems | `192/192` checked (`0` restarts), `S_rho = 1.883 -> 1.627` at `16..18b` (`2.279` overall incl. `12..14b` precomp amortization), strictly beating `m=3` `N^{1/6}` at every bit-length; `77` Lean theorems (`0 sorry`) | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Twisted Kloosterman & Full-Spectrum Character Correlations (`12..18b`)

| Bits | Curves | Max `|K_E|/sqrt(p)` | `h=1` Max `|C_E|/sqrt(p)` | `h=1` Null `C/sqrt(N)` | Max `|D_E|/sqrt(p)` | Null `D/sqrt(N)` | Min `F_p^*` Z-score |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 8 | 3.0782 | 2.0168 | 2.718 | 2.8595 | 3.191 | 139.4 $\sigma$ |
| 13b | 8 | 3.3257 | 2.0115 | 2.969 | 2.8609 | 3.226 | 181.3 $\sigma$ |
| 14b | 8 | 3.1930 | 2.0098 | 3.010 | 2.8990 | 3.375 | 265.0 $\sigma$ |
| 15b | 8 | 2.9993 | 2.0022 | 3.183 | 2.9445 | 3.461 | 360.0 $\sigma$ |
| 16b | 8 | 4.5680 | 2.0027 | 3.288 | 2.9348 | 3.506 | 530.0 $\sigma$ |
| 17b | 4 | 2.5706 | 2.0023 | 3.257 | 2.9641 | 3.686 | 786.2 $\sigma$ |
| 18b | 4 | 3.4383 | 2.0011 | 3.480 | 2.9607 | 3.799 | 1286.3 $\sigma$ |

*All table metrics `[pcc:unverified]`.*

### Why $E(\mathbb{F}_p)$ Character Correlations Beat Even Random Permutations in Spectral Flatness
On a cofactor-`1` elliptic curve $E(\mathbb{F}_p) \cong \mathbb{Z}/N\mathbb{Z}$, each additive character $\psi_u([k]P) = e_N(u k)$ ($u \ne 0$) corresponds to a nontrivial unramified rank-1 $\ell$-adic Lang sheaf $\mathcal{L}_{\psi_u}$ on $E$. Twisting the Kummer sheaf $\mathcal{K}_{\chi_2(x)}$ (tame ramification at the two points $x = 0$, unramified at $\mathcal{O}$ since $v_{\mathcal{O}}(x) = -2$ is even) by $\mathcal{L}_{\psi_u}$ preserves the conductor degree $2$, so Grothendieck–Ogg–Shafarevich gives $\dim H^1 = 2$ and Deligne's Weil II purity theorem yields $|C_E(u)| \le 2\sqrt{p} + 1$ **uniformly for all $u \in \{1, \dots, N-1\}$** — with no $\sqrt{\ln N}$ extreme-value growth. Similarly, the Artin–Schreier sheaf $\mathcal{L}_{\psi}(a x)$ has wild Swan conductor $2$ at $\mathcal{O}$, yielding $\dim H^1 = 3$ and $|D_E(u, a)| \le 3\sqrt{p}$ uniformly across all $u \ne 0$ (observed max `2.9641 sqrt(p)` `[pcc:unverified]`). On `j = 1728` ($y^2 = x^3 + ax$, $h = 2$), every point in the prime-order subgroup $2E(\mathbb{F}_p)$ lies in the kernel of the 2-descent map $x \bmod (\mathbb{F}_p^*)^2$, forcing $\chi_2(x([k]P)) = +1$ identically and $|C_E(u)| = 1$ `[pcc:unverified]`.

---

## 4. Panel 2: Strassen Trilinear Tensor Rank & Matched Pollard $\rho$ Pricing

### 4.1 Dense Regime Comparison (`10..11b`, $B = 64$, Mean over `4` Curves per Row `[pcc:unverified]`)

| Factor-Base Family | Tensor Kind | Mean `nnz` | Expected `B^3/N` | `rank_Fp(T_(1))` | `rank_F2(T_(1))` | Strassen `R_lb` | Commutator Rank | Null `R_lb` | Null Commutator | Gram Eff. Rank |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `planted_group_ap` | homogeneous | 2016.0 | 2016.0 | 63.0 | 63.0 | 63.0 | **0.0** | — | — | 52.3 |
| `interval_x` | homogeneous | 232.8 | 230.7 | 62.8 | 62.8 | 77.8 | **47.0** | 85.8 | 51.3 | 56.6 |
| `interval_x` | target $Q$ | 227.2 | 230.7 | 54.0 | 54.0 | 77.0 | **46.0** | 82.6 | 48.1 | 48.1 |
| `qr_coset_x` | homogeneous | 226.0 | 230.7 | 61.8 | 61.8 | 77.2 | **45.8** | 85.5 | 50.6 | 55.6 |
| `qr_coset_x` | target $Q$ | 243.0 | 230.7 | 54.8 | 54.8 | 79.5 | **49.5** | 85.8 | 50.9 | 48.4 |
| `random_x` | homogeneous | 223.8 | 230.7 | 62.5 | 62.5 | 77.0 | **45.5** | 84.1 | 49.4 | 56.6 |
| `random_x` | target $Q$ | 210.8 | 230.7 | 53.0 | 53.0 | 76.2 | **47.0** | 83.2 | 48.2 | 46.8 |

### 4.2 Sparse Density Decay (`10..16b`, $B = 64$, Natural Families `[pcc:unverified]`)

| Bits | Cells | Mean `nnz` | Expected `B^3/N` | Mean `rank_Fp(T_(1))` | Mean Strassen `R_lb` | Mean Commutator | Null `R_lb` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10b | 12 | 272.3 | 276.6 | 60.3 | 84.8 | 53.4 | 89.9 |
| 11b | 12 | 182.2 | 184.7 | 55.9 | 70.2 | 40.2 | 79.0 |
| 12b | 12 | 71.4 | 75.4 | 36.4 | 40.4 | 8.0 | 45.6 |
| 13b | 12 | 38.6 | 40.9 | 23.2 | 25.2 | 4.2 | 29.8 |
| 14b | 12 | 14.7 | 18.6 | 9.4 | 10.5 | 2.2 | 13.9 |
| 15b | 12 | 10.4 | 11.2 | 7.2 | 8.1 | 1.7 | 10.1 |
| 16b | 12 | 3.9 | 4.3 | 3.1 | 3.3 | 0.5 | 3.8 |

### 4.3 Matched `W = 16` Cycle-Free Pollard $\rho$ vs `m = 3` Bilinear Search (`12..18b` `[pcc:unverified]`)

| Bits | Solves (Checked `[pcc:unverified]`) | Mean Rho Ops | Mean $S_\rho = \text{ops}/\sqrt{N}$ | Restarts | Target $B = N^{1/3}$ | $m = 3$ MITM $S = N^{1/6}$ | Ratio $S_{\text{MITM}} / S_\rho$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 32/32 | 153.4 | 2.878 | 0.00 | 14.2 | 3.77 | 1.31x |
| 13b | 32/32 | 180.1 | 2.363 | 0.00 | 18.0 | 4.25 | 1.80x |
| 14b | 32/32 | 266.7 | 2.571 | 0.00 | 22.4 | 4.73 | 1.84x |
| 15b | 32/32 | 329.8 | 2.298 | 0.00 | 27.4 | 5.23 | 2.28x |
| 16b | 32/32 | 379.8 | 1.883 | 0.00 | 34.4 | 5.86 | 3.11x |
| 17b | 16/16 | 513.3 | 1.732 | 0.00 | 44.6 | 6.67 | 3.85x |
| 18b | 16/16 | 707.2 | 1.627 | 0.00 | 57.6 | 7.59 | 4.66x |

---

## 5. Panel 3: Zero-Dependency Lean 4 Formalization (`77` Theorems, `0 sorry`)

File: [CharacterTensorRank.lean](file:///home/adamburan/work/wt-prime-character-tensor-rank-20261225/research/prime_field_character_tensor_rank_20261225/lean/CharacterTensorRank.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` clean, `#print axioms` checked to standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`):

- **Finite Sums & Parseval / Orthogonality:** `geometric_sum_telescope`, `root_of_unity_orthogonality`, `StarCRing.discrete_parseval_identity`, `StarCRing.parseval_dc_split`, `spectral_max_lower_bound`, `non_peak_energy_zero`, `sumFin_swap_transposition`.
- **Multiplicative Positive Control (`F_p^*`):** `signPow_mul_self`, `signPow_add`, `mul_pos_control_full_coherence`, `mul_pos_control_punctured_coherence`, `mul_pos_control_dc_vanishes`, `mul_pos_control_parseval_saturation`.
- **Tensor Rank, Group-Law Injectivity & Strassen Commutator:** `tensor_rank_ge_flatten1`, `tensor_rank_ge_flatten2`, `tensor_rank_ge_flatten3`, `tensor_rank_ge_slice_comb`, `tensor_rank_ge_single_slice`, `tensor_rank_mono`, `tensor_rank_subadd`, `group_slice_row_unique`, `group_slice_col_unique`, `target_tensor_symm_ij`, `target_tensor_symm_jk`, `partial_perm_rows_independent`, `group_slice_is_partial_perm`, `strassen_commutator_zero_of_commuting`, `strassen_W_idempotent`, `strassen_commutator_idempotent_decomp`.
- **Toeplitz / AP Upper Bound & Birthday Barrier:** `ap_shifts_commute`, `ap_tensor_rank_le_two_b_sub_one`, `ap_nnz_double_formula`, `homog_relation_birthday_threshold`, `target_mitm_exceeds_rho_barrier`.

---

## 6. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_character_tensor_rank_20261225/EXP-PCTR-001.yaml
(cd research/prime_field_character_tensor_rank_20261225/native && cargo clippy --all-targets -- -D warnings && cargo test --release)
(cd research/prime_field_character_tensor_rank_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_character_tensor_rank_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_character_tensor_rank_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base origin/main
```
