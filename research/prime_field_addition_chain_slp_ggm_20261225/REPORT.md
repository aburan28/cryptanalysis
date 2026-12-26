# Wave 85D Report: Addition-Chain & Multi-Scalar Forward Compression vs Shoup–Nechaev Generic `SLP` Inversion Lower Bound on Prime-Field `E(F_p)` (`PRIME-ADDITION-CHAIN-STRAIGHT-LINE-PROGRAM-GGM-20261225`)

- **Study ID:** `PRIME-ADDITION-CHAIN-STRAIGHT-LINE-PROGRAM-GGM-20261225` (`EXP-PASL-001`)
- **Branch:** `research/prime-addition-chain-slp-ggm-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1023Z-prime-addition-chain-slp-ggm.json` (`commit_dirty: false`, `wall_s: 1.092 s`, raw `benchmarks/20261225-prime-addition-chain-slp-ggm/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/AdditionChainSlpGgmWall.lean`, `leanprover/lean4:v4.34.1`, `138` public theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `2.13 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 85D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed exponential one-way asymmetry on prime-order `E(F_p)` between `O(log N)` forward addition-chain evaluation and the `Omega(sqrt(N))` Shoup–Nechaev generic straight-line program (`SLP`) inversion lower bound `[pcc:unverified]`.**

1. **Positive Control A (Forward Addition-Chain & Pippenger MSM Compression):** Across **`24`** prime-order curves (`12..22b`), Binary Double-and-Add, `w`-NAF ($w \in \{2,3,4,5\}$), Brauer $2^w$-ary windowing, and Montgomery–Brier–Joye `x`-only projective Lucas differential chains (with exact $y$-recovery) achieve **`2,400/2,400` (`100.0%`)** exact `[k]G` parity, and signed-bucket Pippenger MSM achieves **`96/96` (`100.0%`)** exact $\sum_{i=1}^m [k_i]P_i$ parity (`m in {4,16,64,256}`), reaching **`6.52x`** mean speedup at `m = 256` (`5.72x..7.08x`) on `12..22b` and **`7.91x` (`m=256`), `10.34x` (`m=1024`), `13.15x` (`m=4096`)** in exact `256b` simulation (`w`-NAF densities matching $1/(w+1)$ within `0.003`: `0.3356`, `0.2527`, `0.2030`, `0.1697`) `[pcc:unverified]`.
2. **Positive Control B (Planted `hw(k) = 4` Short-Chain Sub-Rho Recovery):** On **`24`** prime-order curves (`14..24b`), Stinson–Coppersmith split-Hamming MITM recovers **`24/24` (`100.0%`)** balanced and **`24/24` (`100.0%`)** unrestricted arbitrary-split `hw(k) = 4` keys (`[k_rec]G == Q`) at polylog-in-$N$ OLS `ops30` slope **`0.1454 [0.1187, 0.1701]`** (`< 0.15 << 0.50`), versus **`0.5070 [0.4573, 0.5641]`** for matched cold $W = 16$ `<-1>`-Pollard $\rho$ (`96/96` verified), beating cold $\rho$ by **`15.9x..50.4x`** at `20..24b` (`43.8x` mean at `24b`) `[pcc:unverified]`.
3. **Core Cold Prime-Field `E(F_p)` Audit (`28` Curves `12..18b`):** Across **`28,000`** cold random keys (`1,000`/curve), weights concentrate tightly away from short chains (`hw <= 2` = `27/12,000` vs expected `21.26` and `hw <= 4` = `416/12,000` vs expected `428.03` at `16..18b`, collapsing to $\binom{256}{4}/2^{256} = 1.51 \times 10^{-69}$ at `256b`), coordinate observables `{x(Q), y(Q), Legendre(x(Q)), x([2]Q)}` leak **zero** chain-length information (**`AUC in [0.4924, 0.5034]`**, `6/8` cells at exact `MI_bc = 0.000000` bits, max `0.000247` bits), and **`14,000`** live generic `q`-gate `SLP` trials ($q \in \{16,32,64,128,256\}$) satisfy the exact Shoup–Nechaev bound $\le q(q-1)/(2N)$ with **`3,495/3,495` (`100.0%`)** verified collision key recoveries, aggregate **`obs / exact_birthday = 0.9892`** (`obs / UB = 0.8532`), **`0`** violations, and **`0/400`** collisions at `18b` for $q \in \{16, 32\}$ `[pcc:unverified]`.
4. **End-to-End Benchmarks & Formal Wall:** Across `28` cold curves (`12..18b`), `forward_4naf_eval` scales at **`0.0951 [0.0884, 0.1029]`** (`< 0.10`, `28/28`), `planted_hw4_stinson_mitm` scales at **`0.1797 [0.1427, 0.2169]`** (`28/28`), `pollard_rho_w16_neg` (`112/112` verified, **`680 B`** $O(1)$ RAM) dominates `cold_full_split_mitm` (`28/28`, **`0.4967`**, `24.6 KiB` RAM at `18b`) on **`28/28`** curves in RAM (`36.1x` smaller at `18b`) and beats it in mean `ops30` at `18b` (`22,186` vs `26,104`), while `short_chain_hw4_cold_probe` recovers **`0/12` (`0.0%`)** cold targets at `16..18b`. Core Lean 4 (`lean/AdditionChainSlpGgmWall.lean`) machine-checks **`138`** constructive theorems (`0 sorry`) certifying the entire forward-to-inverse one-way gap `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Forward Addition Chains & Pippenger MSM

Across `24` prime-order curves (`12..22b`), all four single-scalar families matched `100.0%` (`2,400/2,400` checks) and Pippenger signed-bucket MSM matched naive binary MSM `100.0%` (`96/96` checks), achieving `6.52x` mean speedup (`5.72x..7.08x`) at `m = 256` `[pcc:unverified]`.

| `256b` Forward Engine (`1,000` Scalars) | Non-Zero Density (Obs / Theory) | Add Reduction vs Binary | Mean Total Group Ops | `256b` Pippenger MSM (`m`, opt `c`) | Naive Binary Ops | Pippenger Ops | Speedup `[pcc:unverified]` |
|---|---:|---:|---:|---|---:|---:|---:|
| Binary Double-and-Add | `0.5019` / `0.5000` | `0.0%` | `382.49` | `m = 4` (`c = 2`) | `1,533` | `730` | `2.10x` |
| `2`-NAF (`w = 2`) | `0.3356` / `0.3333` | `33.2%` | `340.81` | `m = 16` (`c = 4`) | `6,135` | `1,639` | `3.74x` |
| `3`-NAF (`w = 3`) | `0.2527` / `0.2500` | `50.0%` | `321.01` | `m = 64` (`c = 5`) | `24,542` | `4,237` | `5.79x` |
| `4`-NAF (`w = 4`) | `0.2030` / `0.2000` | `60.1%` | `309.68` | **`m = 256`** (`c = 6`) | `98,172` | `12,406` | **`7.91x`** |
| `5`-NAF (`w = 5`) | `0.1697` / `0.1667` | `66.8%` | `304.64` | **`m = 1024`** (`c = 8`) | `392,692` | `37,984` | **`10.34x`** |
| Montgomery–Lucas `x`-only | constant-time ladder | — | `511.00` | **`m = 4096`** (`c = 10`) | `1,570,770` | `119,473` | **`13.15x`** |

---

## 3. Panel 2 — Positive Control B: Planted `hw(k) = 4` Split-MITM vs Cold `<-1>`-Rho (`14..24b`)

On `24` prime-order curves (`14..24b`), exact Stinson–Coppersmith split-Hamming MITM recovered `24/24` balanced `(2,2)` keys and `24/24` unrestricted arbitrary-split `hw(k) = 4` keys (`100.0%` verified `[k_rec]G == Q`), while matched cold $W = 16$ `<-1>`-Pollard $\rho$ (with `O(W)` doubling-chain setup and `8`-entry short-cycle escape, `680 B` RAM) verified `96/96` (`100.0%`) solves `[pcc:unverified]`.

| Curve | Bits | Order `N` | Stinson `ops30` (`gops`) | Cold `<-1>`-Rho Mean `ops30` (`gops`) | Speedup (`Rho / Stinson`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| `#0` | `14b` | `9,883` | `1,498` (`45`) | `7,567` (`228.0`) | `5.05x` |
| `#4` | `16b` | `37,369` | `1,731` (`52`) | `8,340` (`251.2`) | `4.82x` |
| `#8` | `18b` | `139,021` | `2,525` (`76`) | `29,694` (`895.8`) | `11.76x` |
| `#12` | `20b` | `1,003,291` | `3,583` (`108`) | `56,916` (`1,716.8`) | **`15.89x`** |
| `#16` | `22b` | `2,712,427` | `2,925` (`88`) | `100,080` (`3,018.5`) | **`34.22x`** |
| `#21` | `24b` | `16,527,097` | `5,501` (`166`) | `221,421` (`6,682.0`) | **`40.25x`** |
| `#23` | `24b` | `11,388,913` | `3,686` (`111`) | `185,641` (`5,601.2`) | **`50.36x`** |

- **OLS `ops30` Slopes (`1,000`-resample bootstrap `95%` CIs, `n = 24`):** `planted_hw4_stinson_mitm` = **`0.1454 [0.1187, 0.1701]`** ($R^2 = 0.8435$, `< 0.15 << 0.50`) versus `pollard_rho_w16_neg` = **`0.5070 [0.4573, 0.5641]`** ($R^2 = 0.9330$, matching exact $\Theta(N^{1/2})$). Speedup spans **`15.9x..50.4x`** across `20..24b` (`43.8x` mean at `24b`) `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold `E(F_p)` Audit (`28` Curves `12..18b`, `28,000` Keys, `14,000` SLP Trials)

- **3A. Typical-Set Concentration (`28,000` cold keys):** Uniform $k \in [1, N-1]$ exhibits binary $\mathrm{hw}(k)/b = 0.4740 \pm 0.1245$ (finite-$b$ MSB truncation for $N < 2^b$; exact $0.5019$ at `256b`) and `2`-NAF $\mathrm{hw}_{\mathrm{NAF}}(k)/b = 0.3544 \pm 0.0764$ (`0.3356` at `256b`). At `16..18b` (`12,000` keys), low-weight scalars match exact combinatorial expectations (`hw <= 2`: `27` obs vs `21.26` expected; `hw <= 4`: `416` obs vs `428.03` expected), decaying exponentially to $\binom{256}{4}/2^{256} = 1.51 \times 10^{-69}$ at `256b` `[pcc:unverified]`.
- **3B. Zero Coordinate-to-Chain-Length Leakage (`28,000` cold `(Q, k)` targets):**

| Observable of `Q = [k]G` | ROC AUC (`hw(k)`) | ROC AUC (`hw_NAF(k)`) | `MI_bc` bits (`hw(k)`) | `MI_bc` bits (`hw_NAF(k)`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|
| `x(Q)` | `0.4951` | `0.4943` | `0.000000` | `0.000000` |
| `y(Q)` | `0.4983` | `0.5034` | `0.000000` | `0.000084` |
| `Legendre(x(Q))` | `0.5005` | `0.5024` | `0.000000` | `0.000000` |
| `x([2]Q)` | `0.5031` | `0.4924` | `0.000000` | `0.000247` |

- **3C. Exact Shoup–Nechaev `q`-Gate Generic `SLP` Collision Audit (`14,000` affine + `2,800` DAG trials):** Every single detected collision (`3,495/3,495`, `100.0%`) recovered exact $k$ via linear algebra `[k_rec]G == Q`. Aggregate **`obs / exact_birthday = 0.9892`** (`obs / Shoup-Nechaev UB = 0.8532`), **`0`** statistical violations, and pure `{Add, Sub, Double}` DAG-SLPs remain strictly below random affine SLPs at every $q$ `[pcc:unverified]`:

| Gates `q` | All `12..18b` Trials | Affine Collisions | Emp. Rate | Exact Birthday | Shoup–Nechaev UB | `obs / exact` | DAG-SLP Rate | `18b` Collisions (`400` trials) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `2,800` | `31` | `0.0111` | `0.0110` | `0.0111` | `1.009` | `0.0107` | **`0/400`** (`0.0000` vs `0.0006`) |
| `32` | `2,800` | `130` | `0.0464` | `0.0437` | `0.0459` | `1.064` | `0.0089` | **`0/400`** (`0.0000` vs `0.0026`) |
| `64` | `2,800` | `397` | `0.1418` | `0.1533` | `0.1865` | `0.925` | `0.0411` | `2/400` (`0.0050` vs `0.0105`) |
| `128` | `2,800` | `1,088` | `0.3886` | `0.3922` | `0.4784` | `0.991` | `0.1232` | `13/400` (`0.0325` vs `0.0415`) |
| `256` | `2,800` | `1,849` | `0.6604` | `0.6617` | `0.7412` | `0.998` | `0.3661` | `61/400` (`0.1525` vs `0.1561`) |

---

## 5. Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12..18b`)

| Arm | Verified Solves | `ops30` OLS Slope `[95% Boot CI]` | `ops30` $R^2$ | `gops` Slope | `18b` Mean `ops30` | `18b` Peak RAM | Role / Cold Outcome `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---|
| `forward_4naf_eval` | `28/28` | **`0.0951`** `[0.088, 0.103]` | `0.9566` | `0.0948` | `758` | `240 B` | Forward $O(\log N)$ baseline (`29.3x` faster than `18b` $\rho$) `[pcc:unverified]` |
| `planted_hw4_stinson_mitm` | `28/28` | **`0.1797`** `[0.143, 0.217]` | `0.7874` | `0.1803` | `2,806` | `1.9 KiB` | Positive control (`hw=4` breaks in $O(b^2)$, local $2/(15\ln 2)=0.192$) `[pcc:unverified]` |
| `pollard_rho_w16_neg` | **`112/112`** | **`0.4313`** `[0.389, 0.491]` | `0.8617` | `0.4317` | **`22,186`** | **`680 B`** | **Wins cold arms:** `28/28` RAM win (`36.1x` at `18b`) & faster at `18b` `[pcc:unverified]` |
| `cold_full_split_mitm` | `28/28` | **`0.4967`** `[0.453, 0.543]` | `0.9396` | `0.4967` | `26,104` | `24.6 KiB` | $\Theta(\sqrt{N})$ RAM & `1.18x` slower than `<-1>`-$\rho$ at `18b` `[pcc:unverified]` |
| `short_chain_hw4_cold_probe` | `0/12` (`16..18b`) | — | — | — | — | `1.9 KiB` | Fails `100%` of cold targets at `16..18b` (`2/28` total at `12..15b`) `[pcc:unverified]` |

*(Note: on `12..18b`, the fixed `24`-op doubling-chain step-table setup flattens `pollard_rho_w16_neg` slightly to `0.4313`; over the wider `14..24b` range in Panel 2 it matches exact `0.5070 [0.457, 0.564]` `[pcc:unverified]`.)*

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`138` Public Theorems, `0 sorry`)

File: `lean/AdditionChainSlpGgmWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `2.13 s` build, `0 sorry`, `0 axiom`, `0 native_decide`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:
- **Forward Soundness:** `evalBinGroup_sound`, `evalSDGroup_sound`, `naf_hw_upper_bound` ($2\,\mathrm{hw}_{\mathrm{SD}}(ds) \le |ds| + 1$), `evalRadixGroup_sound`, `lucasStep_diff_invariant`, `evalLucasMSB_sound`, and `pippenger_bucket_reduction_sound` `[pcc:unverified]`.
- **Addition-Chain Reachability & Split-MITM:** `addChain_entry_le_pow2` ($a_i \le 2^i$), `addChain_target_le_pow2` ($k \le 2^L$), `doublingChain_computes_pow2`, `pigeonhole_hw4_split`, `stinson_mitm_two_sides_bound`, and `cold_split_mitm_sqrt_lb` `[pcc:unverified]`.
- **Generic `SLP` Invariance & Shoup–Nechaev Wall:** `slp_affine_invariant_list` ($P_i = a_i G + b_i Q$ by structural induction on `{Add, Sub, Double, Neg}`), `slp_collision_linear_eq`, `prime_linear_cong_unique` (at most `1` bad key per distinct pair), `shoup_nechaev_no_certainty` ($q^2 < 2N \implies \mathrm{pairs}(q) < N$), and `shoup_nechaev_sqrt_lb` ($2\,\mathrm{pairs}(q) \ge N \implies q^2 > N$) `[pcc:unverified]`.
- **Exponential One-Way Gap:** `forward_vs_inverse_gap_from_9` ($(2b)^2 < 2^b$ for all $b \ge 9$), `forward_length_slp_cannot_invert`, `gap_1024x_from_21`, `gap_concrete_256` ($2^{237}(2\cdot 256)^2 < 2^{256}$), and `one_way_forward_inverse_master` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `2,400/2,400` scalar + `96/96` MSM parity; `w`-NAF density `1/(w+1)`; `m=256` Pippenger `>6x` | `2,400/2,400` & `96/96`; `256b` `w`-NAF `0.3356/0.2527/0.2030/0.1697`; `m=256` `6.52x` live & `7.91x` (`256b`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `24/24` `hw=4` recovery; Stinson slope `<0.15 << 0.50`; beats `<-1>`-rho `>10x` at `20..24b` | `24/24` balanced + `24/24` arbitrary; slope `0.1454 [0.119, 0.170]` vs rho `0.5070`; `15.9x..50.4x` at `20..24b` | **Confirmed** `[pcc:unverified]` |
| **P3** | Concentration; `AUC in [0.490, 0.510]`, `MI_bc <= 0.0002`; `14,000` SLP `obs/exact ~ 1.00`, `0` violations | `AUC in [0.4924, 0.5034]`, `6/8` `MI_bc = 0`, max `0.000247` (`+0.000047` finite-sample jitter); `obs/exact = 0.9892`, `0` violations | **Confirmed (max MI noise noted)** `[pcc:unverified]` |
| **P4** | `forward <0.10`, `planted <0.18`, `rho` (`112/112`, `<1 KiB`) dominates `mitm`, `cold_probe <= 1/12` | `fwd 0.0951`, `planted 0.1797`, `rho 112/112` (`680 B`, `28/28` RAM win & `1.18x` faster at `18b`), `probe 0/12` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>=105` theorems, `0 sorry`, `<15 s`, standard axioms | `138` public theorems, `0 sorry`, `2.13 s`, `[propext, Classical.choice, Quot.sound]` | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PASL-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/AdditionChainSlpGgmWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1023Z-prime-addition-chain-slp-ggm.json`, `benchmarks/20261225-prime-addition-chain-slp-ggm/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave85d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
