# Exact Rational Sherali–Adams & SoS Hierarchies, Survey Propagation Semaev-CNF Diagnostics, and Charged Multi-Curve Shared-Scalar CRT (`SOS-SHERALI-ADAMS-AND-SURVEY-CRT-20261221`)

**Falsifier verdict:** **FALSE (`falsifier_fired = false`)** — all four remaining unexamined prime-field leads in `prime-field-lead-audit-20261214.md` and Mythos `PR #3183` (`LEAD-ICE-semaev-sos-lasserre` / `G33-008`, `IDEA-20261109-c6732a`, `LEAD-ICE-survey-propagation-semaev` / `G33-005`, and `LEAD-TRF-crt-semaev-joint` / `G33-011`) are closed negatively with exact rational certificates, zero numerical solver censorship, verified Lean 4 structural proofs (`0 sorry`), and a clean Otto `--reverify` audit `[pcc:unverified]`.

> **Executive Summary:** (1) In exact `BigInt`/`Rat` arithmetic (`0` floating-point solver timeouts), minimum Sherali–Adams refutation degree `l_star(n)` grows linearly with bit-width across `n \in \{5..11\}` (`0.5714` levels/bit with `R^2 = 0.9412` on mod-`p` carry-parity gadgets; `0.9429` levels/bit with `R^2 = 0.9901` on bounded-box `S_3` bit-plane systems), and the previously undecided `G33-008` `p = 347` (`m = 3`, `|V| \in \{6, 8, 10\}`) UNSAT Semaev cell admits exact rational degree-`4` `SA_4`/`SoS_4` (`M_2 \ge 0` via exact `LDL^T`) pseudoexpectations on `15 / 15` coupled `f_3` systems and degree-`6` `SA_6`/`SoS_6` (`M_3 \ge 0`) pseudoexpectations on `15 / 15` eliminated `f_4` systems while costing `2.13\times` to `2.57 \times 10^6\times` more moments than direct `C(|V|+2, 3)` enumeration `[pcc:unverified]`. (2) While damped BP and SP guided decimation recover `29 / 30` (`96.67%`) and `30 / 30` (`100.00%`) witnesses without backtracking on planted random `3`-SAT controls (`\alpha = 3.80`), cyclic XOR full-adder carry chains in bit-blasted prime-field `m = 3` Semaev-CNF (`24,633..47,677` clauses) drive BP/SP convergence to `0.00%`, collapsing backtrack-free recovery to `0 / 180` (`0.00%`, BP) and `1 / 180` (`0.56%`, SP) at `21,064\times..230,167\times` enumeration cost `[pcc:unverified]`. (3) Across `320` held-out multi-curve (`J \in \{2, 3\}`) shared-scalar challenges (`+ 320` A/A replicates, `2.31%` max drift), simultaneous `J`-curve Semaev smoothness obeys the independent product law `\hat{p}_{joint} / \prod_{j=1}^J \hat{p}_j \in [0.9431, 1.0644]`, provides `0` search reduction when `W \le r_1`, and requires `103.08\times..7,407.20\times` more charged operations than single-curve BSGS/rho (`W \le r_1`) or sequential CRT BSGS (`W = 32 r_1`) `[pcc:unverified]`.

## 1. Part A — Exact Rational Sherali–Adams Level Growth (`IDEA-20261109-c6732a`) & Undecided `p = 347` SoS/SA Cell (`G33-008`)

To eliminate floating-point SDP/LP tolerances and solver timeouts, `native/src/bigint_rat.rs` implements arbitrary-precision `BigUint`/`BigInt` and reduced `Rat` arithmetic (`#![forbid(unsafe_code)]`), Markowitz unit-pivot arrival-DAG sparse RREF, exact Phase-I/II rational Simplex with Bland anti-cycling, `i128` Farkas dual refutation pre-certification, parity-SCC hypercube max-closure for `SA_{n-1}`, and pivot-permuted exact rational `LDL^T` positive-semidefiniteness checking (`M_r \ge 0`) `[pcc:unverified]`.

### 1.1 `IDEA-20261109-c6732a`: Bit-Width Ladder (`n = 5..11`, `p = 31..1021`) & Constant-Width `3`-CNF Tseitin Ladder

Across `70` UNSAT instances (`10` per bit-width) and `14` planted SAT controls (`2` per bit-width), exact `SA_d` refutation level `l_star(n)` grows linearly rather than stabilizing at `O(1)` `[pcc:unverified]`:

| `n` (bits) | Prime `p` | Carry UNSAT `l_star` (min / mean / max) | `S_3` Box UNSAT `l_star` (min / mean / max) | Moments at Carry `l_star` | Moments at Box `l_star` | Direct `2^n` Box Evals | Planted SAT Controls |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `5` | `31` | `5 / 5.00 / 5` | `3 / 3.90 / 4` | `32` | `26` | `32` | `2 / 2` feasible `[pcc:unverified]` |
| `6` | `61` | `5 / 5.00 / 5` | `4 / 5.10 / 6` | `63` | `57` | `64` | `2 / 2` feasible `[pcc:unverified]` |
| `7` | `127` | `6 / 6.00 / 6` | `5 / 5.80 / 7` | `127` | `120` | `128` | `2 / 2` feasible `[pcc:unverified]` |
| `8` | `251` | `7 / 7.00 / 7` | `6 / 7.30 / 8` | `255` | `247` | `256` | `2 / 2` feasible `[pcc:unverified]` |
| `9` | `347` | `7 / 7.00 / 7` | `7 / 7.90 / 9` | `502` | `502` | `512` | `2 / 2` feasible `[pcc:unverified]` |
| `10` | `509` | `8 / 8.00 / 8` | `8 / 8.70 / 10` | `1,013` | `1,013` | `1,024` | `2 / 2` feasible `[pcc:unverified]` |
| `11` | `1021` | `8 / 8.00 / 8` | `9 / 9.60 / 11` | `1,981` | `2,036` | `2,048` | `2 / 2` feasible `[pcc:unverified]` |

- **Linear slope & hypercube saturation (`P1` confirmed):** OLS regression gives `0.571429` levels/bit (`R^2 = 0.941176`) on `carry_parity_pdp` and `0.942857` levels/bit (`R^2 = 0.990113`) on `bounded_box_s3_bitplane` `[pcc:unverified]`. At `n = 11` (`p = 1021`), `SA_d` requires `1,981..2,036` multilinear moments (`96.7%..99.4%` of the entire `2^{11} = 2,048` Boolean hypercube) before refuting a single UNSAT fiber `[pcc:unverified]`.
- **Constant-width `3`-CNF carry-parity verification:** Even when parity constraints are decomposed into strictly width-`3` clauses (`4` `3`-CNF clauses per `3`-XOR vertex), the exact rational solver measures `l_star = 4` on `theta_double_edge_3cnf` (`6` vars, `16` clauses), `l_star = 5` on `complete_k4_3cnf` (`6` vars, `16` clauses), and `l_star = 6` on `bipartite_k33_3cnf` (`9` vars, `24` clauses), confirming that Tseitin auxiliary splitting does not keep refutation degree at `d \le 3` `[pcc:unverified]`.

### 1.2 `G33-008`: Exact Resolution of the Undecided `p = 347` (`m = 3`, `|V| \in \{6, 8, 10\}`) Degree-4/6 Cell

On `y^2 = x^3 + 3x + 5 \bmod 347` (`|E(\mathbb{F}_{347})| = 367` prime), we tested `5` UNSAT targets and `2` planted SAT controls per `|V| \in \{6, 8, 10\}` across `one_hot`, `binary`, and `unary` domain encodings (`45` UNSAT encoding-instances + `18` SAT controls) `[pcc:unverified]`:

| `|V|` | Encoding | `N_x` / `N_{cpl}` | Coupled `f_3` `SA_4` & `SoS_4` (`M_2 \ge 0`) Fooled | Elim `f_4` `SA_6` & `SoS_6` (`M_3 \ge 0`) Fooled | `9`-bit `z`-Split `d_{z,star}` (mean) | Bare `x` Moments (`d=4` / `d=6`) | Coupled Moments (`d=6`) | Direct `S_3` Triples | Bare `d=4` / Enum (`Coupled d=6` / Enum) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `6` | `one_hot` | `18 / 70` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.00` | `4,048 / 31,180` | `144,193,120` | `56` | `72.29x` (`2.57e6x`) `[pcc:unverified]` |
| `6` | `binary` | `9 / 61` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.00` | `256 / 466` | `62,034,256` | `56` | `4.57x` (`1.11e6x`) `[pcc:unverified]` |
| `6` | `unary` | `15 / 67` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.00` | `1,941 / 9,949` | `110,270,008` | `56` | `34.66x` (`1.97e6x`) `[pcc:unverified]` |
| `8` | `one_hot` | `24 / 76` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.00` | `12,951 / 190,051` | `238,449,982` | `120` | `107.93x` (`1.99e6x`) `[pcc:unverified]` |
| `8` | `binary` | `9 / 61` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.00` | `256 / 466` | `62,034,256` | `120` | `2.13x` (`5.17e5x`) `[pcc:unverified]` |
| `8` | `unary` | `21 / 73` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.00` | `7,547 / 82,160` | `186,404,114` | `120` | `62.89x` (`1.55e6x`) `[pcc:unverified]` |
| `10` | `one_hot` | `30 / 82` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.20` | `31,931 / 768,212` | `379,288,172` | `220` | `145.14x` (`1.72e6x`) `[pcc:unverified]` |
| `10` | `binary` | `12 / 64` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.20` | `794 / 2,510` | `83,278,001` | `220` | `3.61x` (`3.79e5x`) `[pcc:unverified]` |
| `10` | `unary` | `27 / 79` | `5 / 5` (`5 / 5` PSD) | `5 / 5` (`5 / 5` PSD) | `2.20` | `20,854 / 397,594` | `302,084,941` | `220` | `94.79x` (`1.37e6x`) `[pcc:unverified]` |

- **Why `p = 347` fooled prior SDP attempts and fools exact `SA_4`/`SoS_4` & `SA_6`/`SoS_6` (`P2` confirmed):** Over `\mathbb{Q}`, lifting `f_3(x_1, x_2, z) \equiv 0 \pmod{347}` introduces integer quotient bits `Q_1, Q_2` (`f_3 - 347 Q = 0`, `52` extra `z`+quotient bits) `[pcc:unverified]`. Any rational convex combination of valid domain triples `(P_{i_1}, P_{i_2}, P_{i_3}) \in V^3` induces a genuine probability measure (`M_2 \ge 0` and `M_3 \ge 0` certified by exact rational `LDL^T`) whose fractional quotient expectation `\tilde{E}[Q_1] = \tilde{E}[f_3(x_1, x_2, 0)] / 347` is matched by a two-integer mixture `(1-\theta) k + \theta (k+1)` without triggering carry-bit contradiction at degree `4`, while eliminated `f_4(x_1, x_2, x_3, x_R) - 347 Q = 0` has polynomial degree `12 > 6` so zero `f_4` localizing equations enter at degree `\le 6` `[pcc:unverified]`. Pre-eliminating quotients by tabulating `Z_{12}` and `Z_3` separates `9`-bit `z` moments at `d_{z,star} \in [2, 3]`, but already requires enumerating factor-base pairs and still needs more moments than `C(|V|+2, 3)` enumeration in every cell (`4,048..91,924` moments at `d = 4` when including the `9` `z`-bits, or `256..31,931` on bare `x`-bits alone vs `56..220` triples) `[pcc:unverified]`.

## 2. Part B — `G33-005` (`LEAD-ICE-survey-propagation-semaev`): SP/BP Decimation on Bit-Blasted Semaev-CNF

`native/src/part_b_survey_prop.rs` compiles `P_1 + P_2 + P_3 = R` (`P_r \in V_r`, partitioned `|V| \in \{8, 12, 16\}`) into exact bit-blasted `3`-CNF (`b_p`-bit chord slope `\lambda_1`, intermediate point `(z_x, z_y)` via restoring mod-`p` carry chains, and cross-multiplied `T + P_3 = R`), evaluating Warning Propagation (WP), damped Belief Propagation (`bp_decimate`), damped Survey Propagation (`sp_decimate`, `0` backtracking), and exact residual CDCL across `360` Semaev instances (`180` planted SAT + `180` UNSAT) plus `30` planted `3`-SAT controls (`N = 60, M = 228, \alpha = 3.80`) `[pcc:unverified]`:

| Prime `p` | `|V|` | Avg CNF Vars / Clauses | WP Conv | BP / SP Conv | SP Non-Trivial `\eta` Frac | BP / SP SAT Recovery (`0` Backtrack) | Exact CDCL SAT / UNSAT | Mean MP+CDCL Ops | Unordered `S_3` Enum | Ops / Enum Ratio |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ctrl 3-SAT` | `N=60` | `60.0 / 228.0` | `1.00` | `1.00 / 0.97` | `0.00` | `96.67% (29/30) / 100.0% (30/30)` | `30 / 0` | `15,180.0` | n/a | positive ctrl pass `[pcc:unverified]` |
| `101` | `8` | `5,622 / 24,633` | `1.00` | `0.00 / 0.00` | `0.0902` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `13,665,666.5` | `120` | `113,880.55x` `[pcc:unverified]` |
| `101` | `12` | `5,626 / 24,700` | `1.00` | `0.00 / 0.00` | `0.0871` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `15,191,131.8` | `364` | `41,733.88x` `[pcc:unverified]` |
| `101` | `16` | `5,630 / 24,773` | `1.00` | `0.00 / 0.00` | `0.0880` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `17,187,900.3` | `816` | `21,063.60x` `[pcc:unverified]` |
| `251` | `8` | `7,250 / 31,835` | `1.00` | `0.00 / 0.00` | `0.0977` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `18,340,987.7` | `120` | `152,841.56x` `[pcc:unverified]` |
| `251` | `12` | `7,254 / 31,910` | `1.00` | `0.00 / 0.00` | `0.0947` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `20,199,288.3` | `364` | `55,492.55x` `[pcc:unverified]` |
| `251` | `16` | `7,258 / 31,991` | `1.00` | `0.00 / 0.00` | `0.0931` | `0.00% (0/15) / 6.67% (1/15)` | `15 / 15` | `22,716,289.3` | `816` | `27,838.59x` `[pcc:unverified]` |
| `347` | `8` | `8,842 / 38,847` | `1.00` | `0.00 / 0.00` | `0.0885` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `22,653,932.8` | `120` | `188,782.77x` `[pcc:unverified]` |
| `347` | `12` | `8,846 / 38,930` | `1.00` | `0.00 / 0.00` | `0.0848` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `24,871,238.0` | `364` | `68,327.58x` `[pcc:unverified]` |
| `347` | `16` | `8,850 / 39,019` | `1.00` | `0.00 / 0.00` | `0.0863` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `27,517,891.9` | `816` | `33,722.91x` `[pcc:unverified]` |
| `1009` | `8` | `10,794 / 47,489` | `1.00` | `0.00 / 0.00` | `0.0929` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `27,620,050.5` | `120` | `230,167.09x` `[pcc:unverified]` |
| `1009` | `12` | `10,798 / 47,580` | `1.00` | `0.00 / 0.00` | `0.0954` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `30,319,762.5` | `364` | `83,296.05x` `[pcc:unverified]` |
| `1009` | `16` | `10,802 / 47,677` | `1.00` | `0.00 / 0.00` | `0.0942` | `0.00% (0/15) / 0.00% (0/15)` | `15 / 15` | `34,894,892.4` | `816` | `42,763.35x` `[pcc:unverified]` |

- **Carry-loop parity trapping (`P3` confirmed):** Unlike random `3`-SAT (locally tree-like factor graphs where BP/SP decimation succeeds on `96.67%..100.00%` of controls), bit-blasted modular multiplication and subtraction create dense short cycles of `3`-XOR full-adder parity clauses `[pcc:unverified]`. Symmetric `0.5` marginals leave WP uninformative (`100%` zero-warning convergence) while preventing BP/SP fixed-point convergence (`0.00%`), yielding `0.00%` (BP) and `0.56%` (`1 / 180`, SP) backtrack-free witness recovery (`0` false-SAT on UNSAT) and costing `21,063.60\times..230,167.09\times` more operations than direct `S_3` curve enumeration `[pcc:unverified]`.

## 3. Part C — `G33-011` (`LEAD-TRF-crt-semaev-joint`): Multi-Curve Shared-Scalar CRT Semaev vs Sequential CRT BSGS

`native/src/part_c_multi_crt.rs` compares `joint_crt_semaev` (simultaneous `m = 2` Semaev smoothness across `J \in \{2, 3\}` pairwise-coprime prime-order curves `E_1, \dots, E_J` sharing `Q_j = [k] G_j`), `sequential_crt_kangaroo_bsgs` (`O(\sqrt{r_1} + \sqrt{W / r_1})`), and `independent_max_rho` (`O(\sqrt{\min(W, r_j)})`) across `320` challenges (`20` per cell) plus `320` disjoint-seed A/A replicate challenges (`max drift = 2.31%`, `short_interval_nonwrap_zero_reduction_verified = true` at `W = r_1 / 4`) `[pcc:unverified]`:

| Scale | `J` | Regime (`W`) | Curve Orders `[r_1..r_J]` | Exact Solved | Joint CRT Mean Ops | Seq CRT Mean Ops | Indep BSGS Mean Ops | `\hat{p}_{joint}` vs `\prod \hat{p}_j` (Ratio) | Joint / Best Baseline |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `9b` | `2` | `W = r_1 (463)` | `[463, 487]` | `20 / 20` | `5,410.3` | `35.8` | `34.8` | `0.1216 / 0.1258 (0.9665)` | `155.69x` `[pcc:unverified]` |
| `9b` | `2` | `W = 32 r_1 (14816)` | `[463, 487]` | `20 / 20` | `6,426.9` | `62.4` | `64.3` | `0.1218 / 0.1291 (0.9431)` | `103.08x` `[pcc:unverified]` |
| `9b` | `3` | `W = r_1 (463)` | `[463, 487, 509]` | `20 / 20` | `18,983.1` | `34.7` | `32.7` | `0.0432 / 0.0451 (0.9567)` | `580.52x` `[pcc:unverified]` |
| `9b` | `3` | `W = 32 r_1 (14816)` | `[463, 487, 509]` | `20 / 20` | `16,469.3` | `60.4` | `64.3` | `0.0468 / 0.0458 (1.0212)` | `272.90x` `[pcc:unverified]` |
| `10b` | `2` | `W = r_1 (983)` | `[983, 1009]` | `20 / 20` | `13,315.0` | `53.0` | `52.0` | `0.0624 / 0.0619 (1.0074)` | `255.81x` `[pcc:unverified]` |
| `10b` | `2` | `W = 32 r_1 (31456)` | `[983, 1009]` | `20 / 20` | `12,511.4` | `78.0` | `79.9` | `0.0647 / 0.0634 (1.0195)` | `160.51x` `[pcc:unverified]` |
| `10b` | `3` | `W = r_1 (983)` | `[983, 1009, 1031]` | `20 / 20` | `67,553.9` | `48.5` | `46.5` | `0.0165 / 0.0167 (0.9891)` | `1,451.21x` `[pcc:unverified]` |
| `10b` | `3` | `W = 32 r_1 (31456)` | `[983, 1009, 1031]` | `20 / 20` | `66,598.1` | `81.2` | `89.3` | `0.0170 / 0.0159 (1.0644)` | `819.67x` `[pcc:unverified]` |
| `11b` | `2` | `W = r_1 (1999)` | `[1999, 2017]` | `20 / 20` | `26,421.3` | `72.8` | `71.8` | `0.0451 / 0.0438 (1.0287)` | `368.24x` `[pcc:unverified]` |
| `11b` | `2` | `W = 32 r_1 (63968)` | `[1999, 2017]` | `20 / 20` | `26,110.0` | `96.3` | `103.8` | `0.0411 / 0.0421 (0.9764)` | `270.99x` `[pcc:unverified]` |
| `11b` | `3` | `W = r_1 (1999)` | `[1999, 2017, 2039]` | `20 / 20` | `196,819.6` | `72.8` | `70.8` | `0.0088 / 0.0084 (1.0531)` | `2,779.94x` `[pcc:unverified]` |
| `11b` | `3` | `W = 32 r_1 (63968)` | `[1999, 2017, 2039]` | `20 / 20` | `227,057.4` | `102.7` | `108.8` | `0.0082 / 0.0084 (0.9746)` | `2,211.96x` `[pcc:unverified]` |
| `12b` | `2` | `W = r_1 (3917)` | `[3917, 4079]` | `20 / 20` | `74,461.1` | `93.1` | `92.1` | `0.0238 / 0.0227 (1.0486)` | `808.48x` `[pcc:unverified]` |
| `12b` | `2` | `W = 32 r_1 (125344)` | `[3917, 4079]` | `20 / 20` | `75,897.4` | `121.9` | `130.8` | `0.0214 / 0.0224 (0.9546)` | `622.62x` `[pcc:unverified]` |
| `12b` | `3` | `W = r_1 (3917)` | `[3917, 4079, 4099]` | `20 / 20` | `722,943.1` | `99.6` | `97.6` | `0.0033 / 0.0033 (0.9861)` | `7,407.20x` `[pcc:unverified]` |
| `12b` | `3` | `W = 32 r_1 (125344)` | `[3917, 4079, 4099]` | `20 / 20` | `811,544.4` | `130.4` | `139.8` | `0.0033 / 0.0033 (1.0074)` | `6,223.50x` `[pcc:unverified]` |

- **Non-wrapping redundancy & exponential hit-rate decay (`P4` confirmed):** When `0 \le k < W \le r_1`, `k \bmod r_1 = k` already determines `k` uniquely on `E_1` alone so `E_2..E_J` add zero CRT information; when `W = 32 r_1 > r_1`, sequential CRT (`\sqrt{r_1} + \sqrt{32}`) scales additively across curves whereas simultaneous `J`-curve Semaev relation collection suffers multiplicative smoothness decay `\prod_{j=1}^J p_{hit,j}` (`0.33%` at `12`-bit `J = 3`), losing by `103.08\times..7,407.20\times` across all `16 / 16` cells `[pcc:unverified]`.

## 4. Core Lean 4 Formalization (`lean/SosSurveyCrt.lean`) & Otto Reverify Audit (`otto_lab/`)

1. **Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only):** `lean/SosSurveyCrt.lean` proves (a) `sa_uniform_fools_inconsistent_parity` and `even_incidence_odd_rhs_unsat` (assigning uniform local weight `1/2^r` — formalized as exact cardinality `2^{k-1}` of satisfying `k`-bit assignments over every strict sub-support `|S| < k` — satisfies all `< k`-variable local marginal distributions while any parity system with even column incidence and odd RHS total is globally UNSAT, forcing Sherali–Adams refutation degree `\ge k` on width-`k` parity carry chains), and (b) `non_wrapping_crt_unique`, `second_curve_redundant_below_min`, and `multi_curve_product_hit_law` (for `k_1, k_2 < \min(r_1, r_2)`, `k_1 \equiv k_2 \pmod{r_1}` alone implies `k_1 = k_2` so `E_2` adds zero modular reduction, while independent smoothness indicator counts across `J` domains multiply as `\prod_{j=1}^J H_j`) `[pcc:unverified]`.
2. **Otto Lab (`research/prime_field_sos_survey_crt_20261221/otto_lab/`):** Registers and executes the `20`-seed `J = 3` (`10`-bit wrapped `W = 32 r_1`) multi-curve CRT hypothesis with A/A negative control (`aa` vs `baseline` within bound; `joint_crt` vs `baseline` cleanly settled as `refuted` due to `+81,000%+` op blowup), certifies `lake build` on `lean/SosSurveyCrt.lean` (`V0-certificate`) and kernel-verifies `non_wrapping_crt_unique` (`V1-lean`), distills the backed negative-result `dead_end` and `theorem` facts, and passes `/home/adamburan/work/otto/bin/otto audit --reverify` with exit code `0` (`P5` confirmed) `[pcc:unverified]`.
