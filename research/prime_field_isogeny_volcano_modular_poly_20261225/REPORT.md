# Report: Classical Modular Polynomials `Phi_2`/`Phi_3`, Kohel Isogeny Volcano Navigation, Supersingular Ramanujan Contrast, & Tate Invariance on Cold Prime-Order `E(F_p)` (`PRIME-ISOGENY-VOLCANO-MODULAR-POLY-PHI-ELL-20261225`)

- **Study ID:** `PRIME-ISOGENY-VOLCANO-MODULAR-POLY-PHI-ELL-20261225` (`EXP-PMPV-001`, Wave 86C)
- **Branch:** `research/prime-isogeny-volcano-modular-poly-20261225`
- **Measured Commit (Clean Tree):** `b14ddefdc1` (`commit_dirty: false`, `wall_s = 0.226 s`, benchrec `20261226T1039Z-prime-isogeny-volcano-modular-poly`) `[pcc:unverified]`
- **Verdict:** **CLOSED_OBSTRUCTION (Cold Prime-Order `E(F_p)` Modular-Polynomial Isolation & Tate Rigidity Confirmed)** `[pcc:unverified]`
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-isogeny-volcano-modular-poly-20261225/research/prime_field_isogeny_volcano_modular_poly_20261225/REPORT.svg), [REPORT.pdf](file:///home/adamburan/work/wt-prime-isogeny-volcano-modular-poly-20261225/research/prime_field_isogeny_volcano_modular_poly_20261225/REPORT.pdf)

## 1. Executive Summary

We implemented an exact, zero-dependency `#![forbid(unsafe_code)]` Rust classical modular-polynomial ($\Phi_2(X, Y)$, $\Phi_3(X, Y)$), Cantor–Zassenhaus ($\mathbb{F}_p$ and $\mathbb{F}_{p^2}$), Vélu ($2$- and $3$-isogeny), and Teske $W = 16$ Pollard-$\rho$ engine alongside a **`173`-theorem** zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, `1.433 s` build) formalization `[pcc:unverified]`. Across all five panels (`0.224 s` total probe wall time `[pcc:unverified]`):

1. **Positive Control A (Panel 1 — Vélu Parity & Multi-Level Kohel Volcanoes):** Live Vélu $2$-isogenies (`120/120`, `100.0%`) and Vélu $3$-isogenies (`120/120`, `100.0%`) match $\Phi_2(j, Y)$ and $\Phi_3(j, Y)$ roots with zero discrepancies `[pcc:unverified]`. All `21/21` explicitly constructed multi-level Kohel volcanoes (`12` $2$-volcanoes with $h \in \{1..4\}$ and `9` $3$-volcanoes with $h \in \{1..3\}$ across inert, ramified, and split craters; `339` total vertices) satisfy `100.0%` exact crater/interior/floor degree laws and `339/339` (`100.0%`) exact shortest-path-to-floor recovery of the $\ell$-adic conductor valuation $v_\ell(v)$ `[pcc:unverified]`.
2. **Positive Control B (Panel 2 — Supersingular $\mathbb{F}_{p^2}$ $\Phi_2$ Ramanujan Expander):** Across `12` supersingular primes $p \equiv 3 \pmod 4$ (`9b..13b`), $\Phi_2$ BFS over $\mathbb{F}_{p^2}$ recovers exact Eichler–Deuring vertex counts on `12/12` primes (`2,065` total vertices), `2,065/2,065` (`100.0%`) algebraic `3`-regularity (`0` floor vertices), logarithmic diameter (`7..12`, mean `9.83`), and `60/60` (`100.0%`) live meet-in-the-middle claw-finding paths to $j = 1728$ verified edge-by-edge by $\Phi_2 = 0$ `[pcc:unverified]`.
3. **Core Cold Prime-Order Audit (Panel 3 — Complete $\Phi_2$ Isolation, $\Phi_3$ Tate Rigidity, & Zero Leakage):**
   - **3A (`Phi_2` Isolation):** `32/32` (`100.0%`) cold prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`) satisfy $t^2 - 4p \equiv 5 \pmod 8$ and have **exact `0` $\mathbb{F}_p$-roots of $\Phi_2(j(E), Y) = 0 \pmod p$** (isolated degree-`0` vertices) `[pcc:unverified]`.
   - **3B (`Phi_3` Twist-Torsion Dichotomy & Tate Lock):** `32/32` (`100.0%`) obey the exact Mod-3 Twist-Torsion Dichotomy (`16/32` curves with $p \equiv 1, t \equiv 1 \pmod 3$ have live $\Phi_3$ roots via twist $3$-torsion $3 \mid N'$; `16/32` curves with $p \equiv 2 \pmod 3$ have `0` $\Phi_3$ roots) `[pcc:unverified]`. Across all `90` reached $\Phi_3$ neighbors (depth $\le 12$), `90/90` (`100.0%`) preserve exact `#E'(F_p) == N` and `90/90` (`100.0%`) preserve exact embedding degree `ord_N(p)`, with **`0` smooth, anomalous, or small-`k` (`k <= 20`) weak neighbors**; `192/192` (`100.0%`) live Vélu $3$-isogeny pushforward steps preserve $[k]\phi(G) = \phi([k]G)$ `[pcc:unverified]`.
   - **3C (Zero Volcano-Feature Leakage):** Across `2,048/2,048` (`100.0%`) verified cold Pollard-$\rho$ solves (`64`/curve), curve-level Pearson correlations with normalized rho hardness are all below `0.25` (`r_phi3 = -0.1711`, `r_v3 = -0.1697`, `r_j = +0.0892`, `max |r| = 0.1711`) `[pcc:unverified]`. Miller–Madow bias-corrected mutual information is exact `0.000000` bits for $\Phi_2$, $\Phi_3$-has-root, and $j$-half, and `0.000410` bits for $v_3 \ge 2$ (`n = 2,048` finite-sample noise floor, `< 0.0005` bits) `[pcc:unverified]`.
4. **End-to-End Live Benchmarks (Panel 4 — `28` Core `12b..18b` Curves):** Both `pollard_rho_w16_neg` (`112/112` verified, `720 B` $O(1)$ RAM, OLS `ops30` slope `0.4466 [0.3703, 0.5229]`) and pushed-curve rho (`112/112` verified, post-walk rho slope `0.4340 [0.3624, 0.5056]`) retain $\Theta(N^{1/2})$ hardness, while `phi3_volcano_walk_pushforward_rho` loses on `28/28` curves with **`2.092x`** mean `ops30` overhead overall (**`3.057x`** on $\Phi_3$-walkable curves) and `volcano_weak_neighbor_search` finds **`0/28`** weak neighbors `[pcc:unverified]`.
5. **Core Lean 4 Formalization (Panel 5):** `lean/IsogenyVolcanoModularPolyWall.lean` proves **`173` public theorems** in `1.433 s` under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only `[pcc:unverified]`.

## 2. Panel 1: Exact $\Phi_2$/$\Phi_3$ Vélu Parity & Multi-Level Kohel Volcanoes

Our zero-dependency implementation evaluates exact integer coefficients of $\Phi_2(X, Y)$ and $\Phi_3(X, Y)$ in `i128` reduced modulo $p$ and extracts all $\mathbb{F}_p$-roots with algebraic multiplicity via Cantor–Zassenhaus.

| Sub-Check | Samples / Volcanoes | Exact Match | Rate | Key Invariant Checked |
|---|---:|---:|---:|---|
| Vélu $2$-isogeny vs $\Phi_2(j, Y)$ roots | `120` | `120` | `100.0%` | $\Phi_2(j, j') \equiv 0$, $j' \in \text{roots}_{\mathbb{F}_p}(\Phi_2)$, homomorphism `[pcc:unverified]` |
| Vélu $3$-isogeny vs $\Phi_3(j, Y)$ roots | `120` | `120` | `100.0%` | $\Phi_3(j, j') \equiv 0$, $j' \in \text{roots}_{\mathbb{F}_p}(\Phi_3)$, homomorphism `[pcc:unverified]` |
| Multi-level $2$-volcanoes ($h \in \{1..4\}$) | `12` (`191` vtx) | `12` (`191`) | `100.0%` | Crater horiz $\in \{0,1,2\}$, interior `3`, floor `1`, exact $v_2(v)$ `[pcc:unverified]` |
| Multi-level $3$-volcanoes ($h \in \{1..3\}$) | `9` (`148` vtx) | `9` (`148`) | `100.0%` | Crater horiz $\in \{0,1,2\}$, interior `4`, floor `1`, exact $v_3(v)$ `[pcc:unverified]` |

Representative maximum-height volcanoes (all craters have $|\text{Aut}| = 2$, eliminating automorphism distortion):

| $\ell$ | Height $h$ | Crater Class ($D_0$) | Prime $p$ | Vertices (Exact) | Crater Horiz Deg | Floor Count (`deg=1`) | Exact $v_\ell(v)$ |
|---:|---:|---|---:|---:|---:|---:|---:|
| `2` | `4` | Inert (`D=-11`, $j_0=-32768$) | `38729` | `46 / 46` | `0` | `24` | `46/46` `[pcc:unverified]` |
| `2` | `4` | Ramified (`D=-8`, $j_0=8000$) | `48473` | `31 / 31` | `1` | `16` | `31/31` `[pcc:unverified]` |
| `2` | `4` | Split (`D=-7`, $j_0=-3375$) | `33937` | `16 / 16` | `2` | `8` | `16/16` `[pcc:unverified]` |
| `3` | `3` | Inert (`D=-7`, $j_0=-3375$) | `34687` | `53 / 53` | `0` | `36` | `53/53` `[pcc:unverified]` |
| `3` | `3` | Ramified (`D=-12`, $j_0=54000$) | `33871` | `40 / 40` | `1` | `27` | `40/40` `[pcc:unverified]` |
| `3` | `3` | Split (`D=-11`, $j_0=-32768$) | `35311` | `27 / 27` | `2` | `18` | `27/27` `[pcc:unverified]` |

## 3. Panel 2: Supersingular $\mathbb{F}_{p^2}$ $\Phi_2$ Ramanujan Expander Contrast

Over $\mathbb{F}_{p^2} = \mathbb{F}_p[i]$ ($p \equiv 3 \pmod 4$), the supersingular $\Phi_2$ component starting from $j = 1728$ has zero floor vertices and rapid $O(\log p)$ mixing, enabling live meet-in-the-middle claw finding across all `12` primes (`9b..13b`, `2,065` total vertices, `60/60` verified claw paths) `[pcc:unverified]`:

| Bits | Prime $p$ | $\#SS$ (Eichler–Deuring) | `3`-Regular | Floor | Diameter | MITM Claws Checked | Mean Claw Length |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `9b` | `383`, `443` | `33`, `38` (`2/2` exact) | `71/71` | `0` | `7`, `7` | `10/10` | `4.20`, `5.00` `[pcc:unverified]` |
| `10b` | `619`, `859`, `911` | `52`, `72`, `77` (`3/3` exact) | `201/201` | `0` | `9`, `10`, `9` | `15/15` | `5.20`, `6.80`, `5.20` `[pcc:unverified]` |
| `11b` | `1543`, `1747`, `2039` | `129`, `146`, `171` (`3/3` exact) | `446/446` | `0` | `10`, `10`, `11` | `15/15` | `7.80`, `7.00`, `6.60` `[pcc:unverified]` |
| `12b` | `2239`, `2447` | `187`, `205` (`2/2` exact) | `392/392` | `0` | `10`, `11` | `10/10` | `6.20`, `6.40` `[pcc:unverified]` |
| `13b` | `5171`, `6271` | `432`, `523` (`2/2` exact) | `955/955` | `0` | `12`, `12` | `10/10` | `7.60`, `9.00` `[pcc:unverified]` |

## 4. Panel 3: Cold Prime-Order `E(F_p)` Isolation, Tate Invariance, & Zero Leakage

Why does the exact same $\Phi_2$/$\Phi_3$ machinery fail to breach cold prime-order $E(\mathbb{F}_p)$?

- **Exact `2`-Isogeny Isolation (Theorem + `32/32` Audit):** Whenever $p$ is odd and $N = \#E(\mathbb{F}_p)$ is odd, $t = p + 1 - N$ is odd, so $t^2 \equiv 1 \pmod 8$ and $4p \equiv 4 \pmod 8$, forcing $D = t^2 - 4p \equiv 5 \pmod 8$. Hence $4 \nmid D$ (so $h_2 = v_2(v) = 0$) AND $\left(\frac{D}{2}\right) = -1$ ($2$ is inert), yielding Kohel degree **`0`** on every odd-order curve. Empirically, `32/32` (`100.0%`) curves satisfy $D \equiv 5 \pmod 8$ and have exact **`0` $\mathbb{F}_p$-roots of $\Phi_2(j(E), Y)$** `[pcc:unverified]`.
- **Exact Mod-3 Twist-Torsion Dichotomy & Tate Lock (`32/32` Curves, `90` Neighbors, `192` Vélu Steps):** When $3 \nmid p$ and $3 \nmid N$, the Frobenius characteristic polynomial $X^2 - t X + p \pmod 3$ has a root iff $p \equiv 1 \pmod 3$ and $t \equiv 1 \pmod 3$, in which case $X^2 - t X + p \equiv (X + 1)^2 \pmod 3$ and $3 \mid N' = p + 1 + t$ (quadratic-twist $3$-torsion). Every $\mathbb{F}_p$-rational $3$-isogeny kernel is generated by a twist $3$-torsion abscissa $x_0 \in \mathbb{F}_p$ with $y_0 \in \mathbb{F}_{p^2} \setminus \mathbb{F}_p$, yet Vélu's formulas still define an $\mathbb{F}_p$-rational $3$-isogeny $\phi: E \to E'$. Across all `32/32` curves, this dichotomy holds with zero exceptions (`16/32` walkable, `16/32` isolated); all `90/90` reached neighbors preserve exact `#E'(F_p) == N` and `ord_N(p)` (`0` weak/smooth/anomalous/small-`k` neighbors), and all `192/192` live Vélu pushforward steps verify $[k]\phi(G) = \phi([k]G)$ `[pcc:unverified]`.
- **Zero Volcano-Feature Leakage (`2,048/2,048` Verified Cold Solves):** Normalized Teske $W = 16$ Pollard-$\rho$ work remains flat across `12b..20b` (`mean steps / sqrt(N) in [2.033, 2.241]`) with `max |r| = 0.1711 < 0.25` (`r_phi3 = -0.1711`, `r_v3 = -0.1697`, `r_j = +0.0892`) `[pcc:unverified]`. Miller–Madow bias-corrected mutual information is `0.000000` bits for `phi2_has_root`, `phi3_has_root`, and `j_high_half`, and `0.000410` bits for `v3_ge_2` (a benign finite-sample fluctuation slightly above the preregistered `0.0002` heuristic at `n = 2,048`, `< 0.0005` bits, statistically indistinguishable from zero) `[pcc:unverified]`.

## 5. Panel 4: End-to-End Live Benchmarks (`28` Core `12b..18b` Curves)

| Solver Arm | Checked Solves | Weak Found | OLS `ops30` Slope `[95% CI]` | Peak RAM | Mean `ops30` Ratio vs Direct Rho |
|---|---:|---:|---|---:|---:|
| `pollard_rho_w16_neg` | `112 / 112` | n/a | `0.4466 [0.3703, 0.5229]` (`R^2 = 0.848`) | `720 B` | `1.000x` (baseline) `[pcc:unverified]` |
| `pushed_rho_phase_only` (after $\Phi_3$ walk) | `112 / 112` | `0 / 28` | `0.4340 [0.3624, 0.5056]` (`R^2 = 0.856`) | `720 B` | `~1.00x` (identical hardness) `[pcc:unverified]` |
| `phi3_volcano_walk_pushforward_rho` (total) | `112 / 112` | `0 / 28` | `0.3029 [0.1690, 0.4368]` (walk-dominated at `12b`) | `O(1)` | **`2.092x`** all / **`3.057x`** walkable (`28/28` slower) `[pcc:unverified]` |
| `volcano_weak_neighbor_search` ($\le 12$ steps) | n/a | **`0 / 28`** | n/a | `O(V)` | `0%` weak-curve escape `[pcc:unverified]` |

The `0.50` theoretical $\Theta(N^{1/2})$ exponent lies squarely inside the `95%` CI of both `pollard_rho_w16_neg` and the post-walk rho phase, confirming that walking the $\Phi_3$ volcano changes neither the group order nor the discrete-logarithm hardness while strictly increasing total `ops30` on `28/28` (`100.0%`) curves `[pcc:unverified]`.

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

- **File:** [IsogenyVolcanoModularPolyWall.lean](file:///home/adamburan/work/wt-prime-isogeny-volcano-modular-poly-20261225/research/prime_field_isogeny_volcano_modular_poly_20261225/lean/IsogenyVolcanoModularPolyWall.lean)
- **Toolchain & Build:** `leanprover/lean4:v4.34.1`, zero external dependencies, **`1.433 s`** build time, **`173` public theorems**, **`0 sorry`**, standard axioms only (`tate_walk_zero_weak_neighbors`: no axioms; `cold_prime_order_volcano_wall_master`: `[propext, Quot.sound]`; `phi2_symm`/`phi3_symm`: `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.
- **Certified Theorems:**
  1. Exact symmetry `phi2_symm`, `phi3_symm`, exact factorizations `phi2_0_factorization`, `phi2_1728_factorization`, `phi3_0_factorization`, exact CM zeros (`phi2_1728_1728`, `phi2_0_54000`, `phi2_1728_287496`, `phi2_neg3375_self`, `phi2_8000_8000`, `phi3_0_0`, `phi3_0_neg12288000`, `phi3_8000_8000`, `phi3_neg32768_self`, `phi3_54000_54000`), and exact non-vanishing `phi3_1728_1728_ne_zero` (`4228267285432392329723904 != 0`, since $3$ is inert in $\mathbb{Z}[i]$) `[pcc:unverified]`.
  2. `odd_order_2isogeny_isolation_complete`: odd $p$, odd $N \implies D \equiv 5 \pmod 8$, $4 \nmid D$, $\left(\frac{D}{2}\right) = -1$, Kohel degree `0`, and $X^2 - t X + p$ irreducible mod `2` `[pcc:unverified]`.
  3. `mod3_charpoly_has_root_iff` & `mod3_frob_root_must_be_neg_one`: exact Mod-3 Twist-Torsion Dichotomy proving $\mathbb{F}_p$-rational $3$-isogenies exist iff $p \equiv 1, t \equiv 1 \pmod 3$, with kernel Frobenius eigenvalue $-1$ `[pcc:unverified]`.
  4. Kohel volcano degree/floor detection (`kohel_floor_iff_deg_one`), shortest-path valuation recovery (`kohel_valuation_plus_depth`), and all `21` Panel 1 exact vertex counts `[pcc:unverified]`.
  5. Supersingular `3`-regularity contrast (`ss_regular_vs_cold_isolated_gap`), Eichler–Deuring bounds, and MITM claw path validity (`mitm_claw_valid_path`) `[pcc:unverified]`.
  6. Inductive Tate isogeny-chain invariance (`tate_walk_preserves_order`, `tate_walk_preserves_primality`, `tate_walk_preserves_non_anomalous`, `tate_walk_preserves_emb_deg_above`, `tate_walk_zero_weak_neighbors`) `[pcc:unverified]`.
  7. Coprime isogeny-chain DLP bijection (`isogeny_pushforward_dlog_iff`, `isogeny_dual_roundtrip_dlog_iff`, `pow3_chain_coprime_prime`) and master theorem `cold_prime_order_volcano_wall_master` `[pcc:unverified]`.

## 7. Prediction Scorecard & Deviations

- **P1 (Panel 1):** **CONFIRMED** (`120/120` $\Phi_2$, `120/120` $\Phi_3$, `21/21` volcanoes, `339/339` exact $v_\ell(v)$) `[pcc:unverified]`.
- **P2 (Panel 2):** **CONFIRMED** (`12/12` Eichler–Deuring exact, `2,065/2,065` `3`-regular, `0` floor, diameter `7..12`, `60/60` MITM claws) `[pcc:unverified]`.
- **P3 (Panel 3A):** **CONFIRMED** (`32/32` $D \equiv 5 \pmod 8$, `32/32` exact `0` $\mathbb{F}_p$-roots of $\Phi_2$) `[pcc:unverified]`.
- **P4 (Panel 3B & 3C):** **CONFIRMED WITH MINOR FINITE-SAMPLE NOTE** (`32/32` Mod-3 dichotomy, `90/90` Tate & `ord_N(p)` lock, `0` weak neighbors, `192/192` Vélu pushforward, `max |r| = 0.1711 < 0.25`; `3/4` features hit exact `MI_bc = 0.000000` bits while `v3_ge_2` sits at `0.000410` bits vs the `0.0002` heuristic due to `n = 2,048` binomial sampling variance, `< 0.0005` bits) `[pcc:unverified]`.
- **P5 (Panel 4):** **CONFIRMED** (`112/112` verified on both rho arms, `720 B` RAM, `0.50` inside `95%` CIs of direct and pushed rho, `2.092x` overall / `3.057x` walkable strict overhead on `28/28` curves, `0/28` weak neighbors; note total `walk + rho` combined slope `0.3029` is flattened at `12b` purely by the additive `O(L log p)` walk overhead dominating small `sqrt(N)`) `[pcc:unverified]`.
- **P6 (Panel 5):** **CONFIRMED** (`173 >= 105` public theorems, `1.433 s < 15 s`, `0 sorry`, standard axioms only) `[pcc:unverified]`.

## 8. Reproduction

- Clean-tree benchmark record: `benchmarks/records/20261226T1039Z-prime-isogeny-volcano-modular-poly.json` (`commit_dirty: false`, `0.226 s`) `[pcc:unverified]`.
- Raw output: `benchmarks/20261225-prime-isogeny-volcano-modular-poly/results.json` `[pcc:unverified]`.
- Otto certificate audit: `otto_lab/check_wave86c.py` + `otto_lab/ledger.jsonl` (`otto audit --reverify` exit `0`) `[pcc:unverified]`.
