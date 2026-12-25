# Unified Matched `|V| = 64` Vélu / Chained-`xDBL` F4 Wall & `ENC-0.2` `w > 0` Distinguished-Point Collector — Report

- **Study:** `B5-A5-VELU-V64-AND-CHAINED-XDBL-20261221` (`research/prime_field_b5_velu_v64_20261221/`)
- **Branch:** `research/prime-b5-velu-v64-20261221` · **Benchrec:** `20261221T1816Z-prime-b5-velu-v64` (`commit_dirty: false` at `bed4606d39`) [pcc:unverified]
- **Frozen Pre-Outcome Artifacts:** [`PROTOCOL.md`](PROTOCOL.md) · [`PREDICTIONS.md`](PREDICTIONS.md) · [`SEEDS.json`](SEEDS.json) (Commit 1: `7b2624a90e`) [pcc:unverified]

**Standing.** Public synthetic prime-field fixtures only. Every empirical number, ratio, slope, count, or verdict in this report is an unverified assertion tagged `[pcc:unverified]`. Zero `PCC-*` ledger identifiers are minted on this branch.

---

## 1. Executive Verdict: Pre-Registered Falsifier Refuted ($H_0$ Obstruction Confirmed)

**Decision: NEGATIVE FOR SUB-RHO / FALSIFIER REFUTED ($H_0$ obstruction stands) [pcc:unverified].** Neither pre-registered falsifier fired:

1. **Arm 1 (`F1_F4_SLOPE = false`):** Across `1,400` primary single-threaded `msolve -g 2 -v 2 -t 1` runs (`1,360` completed within `60 s`, `40` `squaring_chain` timeouts at `S_4, k=5`) plus `60` parametrization `degree of ideal` cross-checks on `p_1 = 131713` and `p_2 = 65537`, `velu_chain`, `xdbl_chain`, and `flat_kernel_poly` achieved `280 / 280` (`100%`) SAT/UNSAT bijection and `60 / 60` (`100%`) closure-degree parity with the independent Rust oracle [pcc:unverified]. While `velu_chain` caps first-GB solving degree at `D_wall = 6` on `S_3` (`k = 3..6`) and `D_wall = 7..8` on `S_4` (`k = 3..5`) versus `D_wall = 2^k + 3` (`11..67`) and `2^k + 4` (`12..36`) for eliminated univariate polynomials, its $\log_2(\text{max\_f4\_cols})$ slope in $k$ is `1.0648` on `S_3` (`+3.69%` steeper than `random_split_poly`'s `1.0268`) and `1.8776` on `S_4` (`-8.88%` vs `squaring_chain`'s `2.0605`), while `xdbl_chain` measures `0.9585` on `S_3` (`-6.66%` vs `random_split_poly`, short of the `> 15%` gate) and `2.2486` on `S_4` (`+9.13%` steeper than `squaring_chain` and `-7.46%` vs `random_split_poly`) [pcc:unverified]. Moreover, `flat_kernel_poly` on the structured Vélu coset $V$ and `random_split_poly` on uniform random $V_{\text{rand}}$ produce identical `D_wall` and identical `max_f4_cols` (`45, 93, 189, 381`) at every `S_3` size on both primes [pcc:unverified].
2. **Arm 2 (`F2_A5_SUB_RHO = false`):** Across `96 / 96` (`100%`) blind coordinate-input `[x_secret]G = Q` ECDLP recoveries (`3` prime-order curves at `20`, `22`, and `24` bits $\times$ `4` DP bit-weights $w \in \{0, 2, 4, 6\}$ $\times$ `8` targets, plus `24 / 24` disjoint-seed A/A controls), pushing `ENC-0.2` to $w > 0$ never approaches `1.0x` matched DP Pollard $\rho$: median `ENC-0.2 / rho` priced $\mathbb{F}_p$-op ratios span `4.85x–11.66x` at `20` bits, `14.51x–30.86x` at `22` bits, and `32.57x–63.32x` at `24` bits [pcc:unverified]. Walk step counts and projective Vélu filter evaluations stay invariant of $w$ (`234,240–262,970` steps across $w = 0..6$ at `24` bits) because the $(1 / 2^w)$ DP flush rate cancels the $2^w$ multi-lane batch width, whereas naive `dp_thinned` subsampling degrades monotonically to `446.55x` $\rho$ at `24` bits, $w = 6$ [pcc:unverified].

---

## 2. Arm 1 Results — Matched 5-Presentation F4 Wall (`|V| in {8, 16, 32, 64}`)

All `70` `(prime, arity, k, presentation)` cells (`20` targets per cell: `10` planted SAT $+$ `10` shared uniform random UNSAT) ran single-threaded via `~/.local/bin/msolve -g 2 -v 2 -t 1` (`60 s` wall cap, `3.5 GB` `ulimit -v`) [pcc:unverified]. Across `p_1 = 131713` (`y^2 = x^3 + 6x + 131706`, `#E = 131776`) and `p_2 = 65537` (`y^2 = x^3 + 61594x + 34758`, `#E = 65344`), first-GB degrees and median Macaulay widths agree to within `0–1` column across primes [pcc:unverified]:

| Semaev (`m`) | `k` (`\|V\|`) | Presentation | `D_wall` (`p_1` / `p_2`) | Median `max_f4_cols` (`p_1` / `p_2`) | Planted / Random `cols` (`p_1`) | Median `msolve` s (`p_1`) | Build `F_p` ops / F4 row-col proxy (`p_1`) |
| --- | ---: | --- | :---: | ---: | ---: | ---: | ---: |
| `S_3` (`2`) | `3` (`8`) | `velu_chain` | `6 / 6` | `123 / 123` | `123 / 123` | `0.04` | `59 / 3.05e4` [pcc:unverified] |
| `S_3` (`2`) | `3` (`8`) | `xdbl_chain` | `8 / 8` | `87 / 87` | `87 / 87` | `0.03` | `104 / 1.90e4` [pcc:unverified] |
| `S_3` (`2`) | `3` (`8`) | `squaring_chain` | `6 / 6` | `127 / 127` | `127 / 127` | `0.03` | `41 / 3.62e4` [pcc:unverified] |
| `S_3` (`2`) | `3` (`8`) | `flat_kernel_poly` | `11 / 11` | `45 / 45` | `45 / 45` | `0.03` | `103 / 5.13e3` [pcc:unverified] |
| `S_3` (`2`) | `3` (`8`) | `random_split_poly` | `11 / 11` | `45 / 45` | `45 / 45` | `0.03` | `103 / 5.13e3` [pcc:unverified] |
| `S_3` (`2`) | `4` (`16`) | `velu_chain` | `6 / 6` | `297 / 297` | `297 / 297` | `0.04` | `65 / 1.89e5` [pcc:unverified] |
| `S_3` (`2`) | `4` (`16`) | `xdbl_chain` | `8 / 8` | `121 / 121` | `121 / 121` | `0.03` | `119 / 1.96e4` [pcc:unverified] |
| `S_3` (`2`) | `4` (`16`) | `squaring_chain` | `6 / 6` | `282 / 282` | `282 / 282` | `0.04` | `44 / 2.70e5` [pcc:unverified] |
| `S_3` (`2`) | `4` (`16`) | `flat_kernel_poly` | `19 / 19` | `93 / 93` | `93 / 93` | `0.03` | `303 / 2.25e4` [pcc:unverified] |
| `S_3` (`2`) | `4` (`16`) | `random_split_poly` | `19 / 19` | `93 / 93` | `93 / 93` | `0.03` | `303 / 2.25e4` [pcc:unverified] |
| `S_3` (`2`) | `5` (`32`) | `velu_chain` | `6 / 6` | `643 / 643` | `576 / 643` | `0.03` | `71 / 7.75e5` [pcc:unverified] |
| `S_3` (`2`) | `5` (`32`) | `xdbl_chain` | `8 / 8` | `247 / 247` | `254 / 247` | `0.03` | `135 / 8.15e4` [pcc:unverified] |
| `S_3` (`2`) | `5` (`32`) | `squaring_chain` | `6 / 6` | `597 / 597` | `597 / 597` | `0.04` | `47 / 1.30e6` [pcc:unverified] |
| `S_3` (`2`) | `5` (`32`) | `flat_kernel_poly` | `35 / 35` | `189 / 189` | `189 / 189` | `0.04` | `1087 / 9.41e4` [pcc:unverified] |
| `S_3` (`2`) | `5` (`32`) | `random_split_poly` | `35 / 35` | `189 / 189` | `189 / 189` | `0.03` | `1087 / 9.41e4` [pcc:unverified] |
| `S_3` (`2`) | `6` (`64`) | `velu_chain` | `6 / 6` | `1113 / 1113` | `1113 / 1113` | `0.04` | `77 / 2.05e6` [pcc:unverified] |
| `S_3` (`2`) | `6` (`64`) | `xdbl_chain` | `8 / 8` | `628 / 628` | `628 / 628` | `0.03` | `150 / 3.30e5` [pcc:unverified] |
| `S_3` (`2`) | `6` (`64`) | `squaring_chain` | `6 / 6` | `2005 / 2005` | `2005 / 2005` | `0.05` | `50 / 8.91e6` [pcc:unverified] |
| `S_3` (`2`) | `6` (`64`) | `flat_kernel_poly` | `67 / 67` | `381 / 381` | `381 / 381` | `0.04` | `4191 / 3.85e5` [pcc:unverified] |
| `S_3` (`2`) | `6` (`64`) | `random_split_poly` | `67 / 67` | `381 / 381` | `381 / 381` | `0.03` | `4191 / 3.85e5` [pcc:unverified] |
| `S_4` (`3`) | `3` (`8`) | `velu_chain` | `7 / 7` | `2713 / 2713` | `2964 / 2713` | `0.06` | `104 / 1.15e7` [pcc:unverified] |
| `S_4` (`3`) | `3` (`8`) | `xdbl_chain` | `8 / 8` | `1706 / 1706` | `1964 / 1706` | `0.06` | `158 / 5.28e6` [pcc:unverified] |
| `S_4` (`3`) | `3` (`8`) | `squaring_chain` | `7 / 7` | `3075 / 3075` | `3075 / 3075` | `0.11` | `75 / 1.45e7` [pcc:unverified] |
| `S_4` (`3`) | `3` (`8`) | `flat_kernel_poly` | `12 / 12` | `912 / 912` | `960 / 912` | `0.05` | `134 / 1.47e6` [pcc:unverified] |
| `S_4` (`3`) | `3` (`8`) | `random_split_poly` | `12 / 12` | `912 / 912` | `912 / 912` | `0.05` | `134 / 1.67e6` [pcc:unverified] |
| `S_4` (`3`) | `4` (`16`) | `velu_chain` | `8 / 8` | `13306 / 13306` | `13050 / 13306` | `1.71` | `113 / 3.80e8` [pcc:unverified] |
| `S_4` (`3`) | `4` (`16`) | `xdbl_chain` | `8 / 8` | `4591 / 4591` | `5084 / 4591` | `0.24` | `180 / 4.20e7` [pcc:unverified] |
| `S_4` (`3`) | `4` (`16`) | `squaring_chain` | `8 / 8` | `12827 / 12827` | `12827 / 12827` | `2.29` | `79 / 3.36e8` [pcc:unverified] |
| `S_4` (`3`) | `4` (`16`) | `flat_kernel_poly` | `20 / 20` | `4549 / 4549` | `6387 / 4549` | `0.31` | `334 / 3.16e7` [pcc:unverified] |
| `S_4` (`3`) | `4` (`16`) | `random_split_poly` | `20 / 20` | `4549 / 4549` | `4549 / 4549` | `0.31` | `334 / 3.32e7` [pcc:unverified] |
| `S_4` (`3`) | `5` (`32`) | `velu_chain` | `8 / 8` | `36632 / 36633` | `81405 / 33088` | `10.83` | `122 / 2.20e9` [pcc:unverified] |
| `S_4` (`3`) | `5` (`32`) | `xdbl_chain` | `9 / 9` | `38527 / 38528` | `42336 / 38212` | `8.00` | `204 / 1.61e9` [pcc:unverified] |
| `S_4` (`3`) | `5` (`32`) | `squaring_chain` | `TO / TO` | `censored (>60s)` | `20/20 TO` | `60.06` | `83 / censored` [pcc:unverified] |
| `S_4` (`3`) | `5` (`32`) | `flat_kernel_poly` | `36 / 36` | `36902 / 36902` | `52626 / 26482` | `7.16` | `1118 / 9.27e8` [pcc:unverified] |
| `S_4` (`3`) | `5` (`32`) | `random_split_poly` | `36 / 36` | `26482 / 26482` | `26482 / 26482` | `6.71` | `1118 / 7.38e8` [pcc:unverified] |

### OLS Log-Column Growth Slopes ($\text{slope}_k \log_2(\text{median max\_f4\_cols})$)

| Presentation | `S_3` Slope (`p_1 = 131713`) | `S_3` Slope (`p_2 = 65537`) | `S_4` Slope (`p_1 = 131713`) | `S_4` Slope (`p_2 = 65537`) | Clears `> 15%` Gate on `S_3` & `S_4`? |
| --- | ---: | ---: | ---: | ---: | :---: |
| `velu_chain` | `1.064753` | `1.064753` | `1.877572` | `1.877591` | No (`+3.69%` vs `S_3` random; `-8.88%` vs `S_4` squaring) [pcc:unverified] |
| `xdbl_chain` | `0.958454` | `0.958454` | `2.248590` | `2.248609` | No (`-6.66%` vs `S_3` random; `+9.13%` vs `S_4` squaring) [pcc:unverified] |
| `squaring_chain` | `1.302414` | `1.302414` | `2.060525` (`k=3..4`) | `2.060525` (`k=3..4`) | Baseline (`40` runs censored at `S_4, k=5`) [pcc:unverified] |
| `flat_kernel_poly` | `1.026847` | `1.026847` | `2.669261` | `2.669261` | Eliminated Vélu kernel baseline [pcc:unverified] |
| `random_split_poly` | `1.026847` | `1.026847` | `2.429917` | `2.429917` | Unstructured random split baseline [pcc:unverified] |

**Structural Mechanism (`B5` + `IDEA-20261109-42f44f`).** Because two steps of the shifted Vélu chain satisfy $\hat{\phi}_0 \circ \phi_0 = [2]_E$ ($u_{2s} = 4^s (z_s - x_0)$), `xdbl_chain` halves the auxiliary variable count relative to `velu_chain` at the price of degree-`4` step equations (`D_wall = 8..9` vs `6..8`), yielding narrower matrices at moderate depth (`628` vs `1,113` cols at `S_3, |V|=64`; `4,591` vs `13,306` cols at `S_4, |V|=16`) before rejoining `velu_chain` at `S_4, |V|=32` (`38,527` vs `36,632` cols) [pcc:unverified]. Crucially, neither chain beats eliminated `random_split_poly` in column count (`26,482` cols and `6.71 s` at `S_4, |V|=32`) or lowers log-column growth slope by `> 15%` across `S_3` and `S_4` [pcc:unverified].

---

## 3. Arm 2 Results — `A5` (`ENC-0.2` DP Bit-Weight `w in {0, 2, 4, 6}` vs Matched Pollard Rho)

Each row below summarizes `8` paired blind coordinate-input ECDLP challenges (`Q = [x_secret]G`, `8 / 8` exact blind recoveries in every cell for both `ENC-0.2` Sparse Wiedemann and matched DP negation-map Pollard $\rho$; `96 / 96` total paired solves in `2.13 s`) [pcc:unverified]:

| Instance (`bits`, `r`, `\|F\|`) | DP `w` | `ENC-0.2` Median Priced `F_p` Ops | Matched DP Rho Median Ops | Ratio `ENC-0.2 / Rho` | Naive `dp_thinned / Rho` | `ENC-0.2` Walk Steps | Stage Breakdown (`setup / walk / velu / oracle / wiedemann`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `A5_20BIT` (`20`, `785333`, `35`) | `0` | `1,534,790` | `160,381` | `9.5696x` | `9.5696x` | `16,394` | `33.8k / 726.9k / 459.0k / 256.7k / 37.8k` (`A/A 1.0602`) [pcc:unverified] |
| `A5_20BIT` (`20`, `785333`, `35`) | `2` | `1,093,817` | `93,775` | `11.6643x` | `22.2825x` | `16,940` | `33.8k / 325.0k / 474.3k / 233.3k / 38.1k` [pcc:unverified] |
| `A5_20BIT` (`20`, `785333`, `35`) | `4` | `1,028,397` | `117,651` | `8.7411x` | `38.9101x` | `16,272` | `33.8k / 236.6k / 455.6k / 266.0k / 37.8k` [pcc:unverified] |
| `A5_20BIT` (`20`, `785333`, `35`) | `6` | `1,073,479` | `221,378` | `4.8491x` | `93.8464x` | `16,064` | `33.8k / 312.7k / 449.8k / 242.3k / 38.0k` [pcc:unverified] |
| `A5_22BIT` (`22`, `3146041`, `32`) | `0` | `4,669,779` | `152,368` | `30.6480x` | `30.6480x` | `69,477` | `30.2k / 2.43M / 1.95M / 216.2k / 32.4k` (`A/A 1.0527`) [pcc:unverified] |
| `A5_22BIT` (`22`, `3146041`, `32`) | `2` | `3,443,201` | `111,579` | `30.8589x` | `59.1631x` | `75,160` | `30.2k / 1.05M / 2.10M / 211.8k / 32.3k` [pcc:unverified] |
| `A5_22BIT` (`22`, `3146041`, `32`) | `4` | `3,056,603` | `116,167` | `26.3121x` | `114.1258x` | `74,784` | `30.2k / 679.4k / 2.09M / 223.6k / 32.4k` [pcc:unverified] |
| `A5_22BIT` (`22`, `3146041`, `32`) | `6` | `3,251,885` | `224,063` | `14.5133x` | `216.3760x` | `80,640` | `30.2k / 717.9k / 2.26M / 220.1k / 32.4k` [pcc:unverified] |
| `A5_24BIT` (`24`, `12580571`, `35`) | `0` | `16,956,946` | `362,629` | `46.7611x` | `46.7611x` | `262,970` | `33.3k / 9.28M / 7.36M / 232.8k / 37.5k` (`A/A 0.8928`) [pcc:unverified] |
| `A5_24BIT` (`24`, `12580571`, `35`) | `2` | `10,424,436` | `174,165` | `59.8538x` | `116.9610x` | `243,744` | `33.3k / 3.32M / 6.82M / 259.9k / 37.4k` [pcc:unverified] |
| `A5_24BIT` (`24`, `12580571`, `35`) | `4` | `9,319,269` | `147,167` | `63.3244x` | `273.3418x` | `249,312` | `33.3k / 2.06M / 6.98M / 240.6k / 37.2k` [pcc:unverified] |
| `A5_24BIT` (`24`, `12580571`, `35`) | `6` | `8,612,642` | `264,464` | `32.5664x` | `446.5532x` | `234,240` | `33.3k / 1.74M / 6.56M / 244.3k / 37.4k` [pcc:unverified] |

**Why $w > 0$ Cannot Close the Gap (`P4` Confirmed).** Montgomery batch inversion across $2^w$ lanes lowers `ENC-0.2`'s walk-stage cost by `1.88x` at `24` bits (`9.28M -> 1.74M` walk ops, `16.96M -> 8.61M` total ops), **but** matched DP Pollard $\rho$ enjoys the identical batch-inversion speedup (`362.6k -> 147.2k` at $w = 4$; at $w = 6$, $64$-lane tail overhang slightly inflates $\rho$ to `264.5k`), while the irreducible `6.56M–7.36M` projective Vélu filter operations and $\Theta(r / |F|^2)$ relation-probe count remain strictly invariant of $w$ [pcc:unverified]. Consequently, the gap grows with $\sqrt{r}$ from `8.74x` (`20` bits, $w=4$) to `26.31x` (`22` bits, $w=4$) to `63.32x` (`24` bits, $w=4$) [pcc:unverified].

---

## 4. Formal Lean 4 Proofs, Otto Audit & Provenance Receipts

- **Core Lean 4 Package ([`lean/VeluChainTower.lean`](lean/VeluChainTower.lean), `leanprover/lean4:v4.34.1`, zero Mathlib, `67` audited declarations, `0` `sorry`, standard axioms only):**
  1. `veluElimPolyZ_deg`, `veluElimPolyZ_deg_double`, `veluElimPolyZ_deg_six`: proves the projective homogenized shifted Vélu recursion $(U_{j+1}, Z_{j+1}) = (U_j^2 + A_j U_j Z_j + B_j Z_j^2, U_j Z_j)$ produces a monic univariate kernel polynomial $P_k(u) = U_k(u) - c_k Z_k(u)$ satisfying $\deg(P_{k+1}) = 2 \cdot \deg(P_k)$ and $\deg(P_6) = 64$ [pcc:unverified].
  2. `veluStep_denom_nonzero`, `velu_chain_zero_set_iff_elim_poly`, `velu_raw_ideal_iff_elim_poly`: proves over any `CommField F` that $B_j \ne 0$ forces $u_j \ne 0$ on every chain solution and establishes exact zero-set equivalence between the $k$-step auxiliary ideal and $P_k(u_0) = 0$ whenever $Z_k(u_0) \ne 0$ [pcc:unverified].
  3. `dp_sampling_times_batch_eq_one`, `dp_collision_to_relation_ratio_invariant`, `dp_thinned_probe_count_invariant`: proves $(1 / 2^w) \cdot 2^w = 1$ cancels identically in the per-step collision-to-relation ratio for all $w \in \mathbb{N}$ [pcc:unverified].
- **Otto Auto-Research Audit ([`otto_lab/ledger.jsonl`](otto_lab/ledger.jsonl)):** `50` hash-chained entries (`head sha256:8bd5f22db033...`, `root sha256:1dd13920904c...`); sub-rho hypothesis `651ef64a9408` judged `refuted`; held-out `>= 10x` gap hypothesis `72c7d9a75c1e` judged `supported` and `corroborated` via `18`-run independent replay (`0` mismatches); `V0-certificate` isolated `lake build` claim `8150939baed5` `accepted`; `V1-lean` theorem claim `d20b285ab2c4` `accepted`; `otto audit --reverify` exits `0` [pcc:unverified].
- **Next Discriminating Step:** Closes `LEAD-SYN-S2`/`B5`, `IDEA-20261109-42f44f`, and `A5` (`ENC-0.2` $w > 0$) under fixed-$|V|$ degree-$2$ / `xDBL` auxiliary chains; any viable prime-field relation collector must increase smoothness density faster than $|V|^m / p$ without introducing $O(m \log |V|)$ Gröbner variables [pcc:unverified].
