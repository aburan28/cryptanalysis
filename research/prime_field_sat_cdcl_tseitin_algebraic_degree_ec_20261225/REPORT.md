# Wave 98D Report: Prime-Field `E(F_p)` Boolean SAT / CDCL Tseitin Bit-Blasting & Algebraic-Degree Wall

- **Campaign Slug:** `PRIME-SAT-CDCL-TSEITIN-ALGEBRAIC-DEGREE-EC-SCALARMUL-20261225`
- **Experiment ID:** `EXP-PSAT-001`
- **Benchrec Record:** `benchmarks/records/20261226T1411Z-prime-sat-cdcl-tseitin-ec.json` (`commit_dirty: false`, `wall_s = 9.827 s` `[pcc:unverified]`)
- **Primary Result:** **`CLOSED_OBSTRUCTED`** — Boolean SAT/CDCL Tseitin bit-blasting of $[k]G = Q$ and degree-1/degree-2 Boolean ANF / Walsh–Hadamard bit-clause probes produce **zero** sub-Pollard-$\rho$ ($< O(N^{1/2})$) speedup on cold, coordinate-only, prime-order $E(\mathbb{F}_p)$ ECDLP (`falsifier_triggered = false`, `0/216` root-forced secret bits, `0/28` Bonferroni bit-correlation hits across `28,000` cold targets, `0/28` cold `12..18b` CDCL solves vs `112/112` `W=16` Pollard $\rho$ solves `[pcc:unverified]`).

![Wave 98D Four-Panel Summary](REPORT.svg)

## 1. Executive Summary & Falsifier Audit

| Panel | Experimental Test | Primary Measurement | Preregistered Gate | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| **1A** | `GF(2)` XOR-SAT (`48` full-rank systems, `n in {16,24,32,48}`) | `48/48` exact (`100%`), OLS slope `0.1442` vs `n` (`2.9868` vs `log2 n`, `R^2=0.9984`) `[pcc:unverified]` | `48/48`, slope `< 0.25` vs `n` `[pcc:unverified]` | **PASS (Control)** |
| **1B** | Exact tiny Tseitin EC-DLP (`16` curves, `4..7b`) | `16/16` exact cold CDCL solves + `140/140` exhaustive `4..5b` gate checks `[pcc:unverified]` | `16/16` exact, `100%` parity `[pcc:unverified]` | **PASS (Control)** |
| **2** | Partial-bit leaky-key collapse (`24` curves `8..12b`, `r in {2,3,4}`) | `72/72` exact (`100%`), means `1.25 / 3.17 / 6.83`, flat OLS `0.034 / 0.062 / 0.010` `[pcc:unverified]` | `72/72`, slopes `< 0.15` `[pcc:unverified]` | **PASS (Control)** |
| **3A** | Cold Tseitin CNF size, zero-propagation & CDCL scaling (`4..10b` exact, `11..12b` capped) | `0/216` forced `k`-bits (`0%`), CDCL conflict OLS **`1.0500 [0.6717, 1.4282]`**, `V(b) ~ b^{3.78}` `[pcc:unverified]` | `0` forced `k`, slope `>= 0.70` `[pcc:unverified]` | **WALL CONFIRMED** |
| **3B** | Cold Boolean ANF / Walsh / Deg-2 bit-clause wall (`28` curves `12..18b`, `28,000` targets) | **`0/28`** global Bonferroni hits (`max |Z| = 5.220 < 5.410`, `MI_bc = 0.000048 b`, LSB `|AUC-0.5| = 0.0226`) vs **`28/28`** controls (`Z >= 31.62`, `MI = 0.999 b`, `|AUC-0.5| = 0.500`) `[pcc:unverified]` | `0/28` cold vs `28/28` ctrl `[pcc:unverified]` | **WALL CONFIRMED** |
| **4** | E2E head-to-head (`28` curves `12..18b`): `W=16` Pollard $\rho$ vs Tseitin-CDCL | Rho: **`112/112`** (`0` restarts, OLS **`0.4730 [0.4001, 0.5458]`**, `720 B` RAM); CDCL: **`0/28`** solved, `18b` proj **`172.2x`** conflicts / `2.14e10` clause visits `[pcc:unverified]` | Rho `112/112` `[0.44,0.56]`, CDCL `0/28` `[pcc:unverified]` | **WALL CONFIRMED** |
| **5** | Core Lean 4 `v4.34.1` formalization (`SatCdclTseitinEcWall.lean`) | **`189` public constructive theorems**, `0 sorry`, `[propext, Quot.sound]` only, `5.34 s` build `[pcc:unverified]` | `>= 120` theorems, `< 15 s`, `0 sorry` `[pcc:unverified]` | **CERTIFIED** |

## 2. Panel 1 & Panel 2: Positive Controls (Polynomial `GF(2)` Linearity & Leaky-Bit Collapse)

1. **Control A1 (`GF(2)` Gaussian-XOR Elimination):** Across `48` uniformly random full-rank $\mathbb{F}_2$ linear systems (`n in {16, 24, 32, 48}`, `12` seeds each), our zero-dependency `#![forbid(unsafe_code)]` Rust Gaussian-XOR engine recovers `48/48` (`100%`) exact solutions $Ax = b \pmod 2$ in `< 1 ms` total `[pcc:unverified]`. Bit-operation counts scale as exact $O(n^3)$ (`log2(ops)` vs `log2(n)` OLS slope **`2.9868 [2.9511, 3.0225]`**, `R^2 = 0.9984`), which corresponds to an OLS slope of **`0.1442 [0.1367, 0.1516]`** (`<< 0.50`) against the $2^n$ search space `[pcc:unverified]`.
2. **Control A2 (Exact Tiny-Bitwidth Tseitin EC-DLP Soundness):** Our purely forward-functional windowed-2 mixed projective $\mathbb{F}_p$ scalar-multiplication Tseitin encoder (`1 <= k < N`) passes `140/140` (`100%`) exhaustive gate-by-gate forward evaluation checks across every scalar $k \in \{1, \dots, N-1\}$ on all $b \in \{4, 5\}$ curves, and our 2-watched-literal 1-UIP CDCL solver recovers `16/16` (`100%`) exact cold discrete logarithms on $b \in \{4, 5, 6, 7\}$ (`p in [11, 127]`) verified against $[k_{\text{rec}}]G = Q$ `[pcc:unverified]`.
3. **Control B (Partial-Bit / Leaky-Key Collapse):** Across `24` prime-order curves ($b \in \{8, 9, 10, 11, 12\}$) and $r \in \{2, 3, 4\}$ unknown scalar bits (`72` instances), supplying $(b - r)$ bits of $k$ as root unit clauses yields **`72/72` (`100%`)** exact recoveries `[pcc:unverified]`. Mean conflicts collapse to **`1.25`** (`r = 2`, max `3`), **`3.17`** (`r = 3`, max `7`), and **`6.83`** (`r = 4`, max `17` — `71/72` strictly $\le 2^r$, with one `r = 4` curve taking `17 = 2^4 + 1` conflicts due to an internal carry-wire 1-UIP cut) `[pcc:unverified]`. Crucially, the OLS slopes of $\log_2(\text{conflicts}+1)$ vs $\log_2(N)$ collapse completely flat to **`0.0342`** (`r=2`), **`0.0621`** (`r=3`), and **`0.0097`** (`r=4`) across `8..12b` `[pcc:unverified]`. This proves the Tseitin+CDCL pipeline exploits real bit-level side information immediately whenever it exists.

## 3. Panel 3A: Cold Tseitin CNF Size, Zero-Propagation & Exponential CDCL Conflict Wall

On cold prime-order $E(\mathbb{F}_p)$ targets (`21` exact unconstrained solves on `4..10b` plus `6` deterministic capped probes on `11..12b` at `max_conflicts = 300`):

| Bitwidth `b` | Mean Vars `V(b)` | Mean Clauses `C(b)` | Mean `C/V` | Forced `k`-bits | Mean Conflicts | Mean Decisions | Mean Learned Len |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `4b` (`3` curves) | `891` `[pcc:unverified]` | `4,081` `[pcc:unverified]` | `4.58` `[pcc:unverified]` | `0 / 12` `[pcc:unverified]` | `3.7` `[pcc:unverified]` | `6.3` `[pcc:unverified]` | `6.36` `[pcc:unverified]` |
| `5b` (`3` curves) | `2,778` `[pcc:unverified]` | `13,058` `[pcc:unverified]` | `4.70` `[pcc:unverified]` | `0 / 15` `[pcc:unverified]` | `2.7` `[pcc:unverified]` | `5.0` `[pcc:unverified]` | `9.00` `[pcc:unverified]` |
| `6b` (`3` curves) | `5,292` `[pcc:unverified]` | `24,616` `[pcc:unverified]` | `4.65` `[pcc:unverified]` | `0 / 18` `[pcc:unverified]` | `15.0` `[pcc:unverified]` | `19.7` `[pcc:unverified]` | `60.93` `[pcc:unverified]` |
| `7b` (`3` curves) | `10,134` `[pcc:unverified]` | `47,851` `[pcc:unverified]` | `4.73` `[pcc:unverified]` | `0 / 21` `[pcc:unverified]` | `68.0` `[pcc:unverified]` | `72.3` `[pcc:unverified]` | `108.89` `[pcc:unverified]` |
| `8b` (`3` curves) | `13,665` `[pcc:unverified]` | `64,667` `[pcc:unverified]` | `4.73` `[pcc:unverified]` | `0 / 24` `[pcc:unverified]` | `147.7` `[pcc:unverified]` | `153.0` `[pcc:unverified]` | `197.39` `[pcc:unverified]` |
| `9b` (`3` curves) | `25,759` `[pcc:unverified]` | `121,324` `[pcc:unverified]` | `4.71` `[pcc:unverified]` | `0 / 27` `[pcc:unverified]` | `168.7` `[pcc:unverified]` | `173.7` `[pcc:unverified]` | `237.30` `[pcc:unverified]` |
| `10b` (`3` curves) | `32,887` `[pcc:unverified]` | `154,964` `[pcc:unverified]` | `4.71` `[pcc:unverified]` | `0 / 30` `[pcc:unverified]` | `238.3` `[pcc:unverified]` | `246.7` `[pcc:unverified]` | `235.96` `[pcc:unverified]` |
| `11b` (`3`, cap `300`) | `50,881` `[pcc:unverified]` | `240,281` `[pcc:unverified]` | `4.72` `[pcc:unverified]` | `0 / 33` `[pcc:unverified]` | `1/3` solved (`114`, `2` capped) `[pcc:unverified]` | — | — |
| `12b` (`3`, cap `300`) | `58,961` `[pcc:unverified]` | `279,416` `[pcc:unverified]` | `4.74` `[pcc:unverified]` | `0 / 36` `[pcc:unverified]` | `1/3` solved (`242`, `2` capped) `[pcc:unverified]` | — | — |

Key structural findings from Panel 3A:
- **Zero Root Propagation:** Fixing $(G, Q)$ bits forces **`0 / 216` (`0.00%`)** secret scalar bits $k_i$ at decision level `0` across all `27` cold instances (`4..12b`) `[pcc:unverified]`.
- **Exponential Brute-Force Conflict Scaling:** Across the `21` exact solves (`4..10b`), CDCL conflicts scale with OLS slope **`1.0500 [0.6717, 1.4282]`** (`R^2 = 0.6399`), decisions with **`0.9006 [0.6233, 1.1779]`**, and total clause visits with **`1.6969 [1.3183, 2.0755]`** — all strictly worse than Pollard $\rho$'s `0.50` `[pcc:unverified]`.
- **Learned-Clause Bloat & Steel-Man Verification:** Mean 1-UIP learned clause length inflates from `6.36` literals at `4b` to **`235.96` literals at `10b`**, confirming that CDCL cannot discover short algebraic cut clauses through modular carry chains `[pcc:unverified]`. Moreover, our `KeyFirst` steel-man strictly outperforms unconstrained `PureVsids` on the `4b/5b/6b` cross-check (`1/4/8` conflicts vs `4/7/18` conflicts `[pcc:unverified]`).
- **Cubic-Plus Circuit Size:** Tseitin variables scale as $V(b) \propto b^{3.7812}$ (`[3.6298, 3.9327]`, `R^2 = 0.9906`) and clauses as $C(b) \propto b^{3.8039}$ (`[3.6522, 3.9555]`, `R^2 = 0.9907`, mean `C/V = 4.6895`) across `4..12b` `[pcc:unverified]`.

## 4. Panel 3B: Cold Boolean ANF / Walsh–Hadamard / Degree-2 Bit-Clause Wall

Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `1,000` cold targets/curve = `28,000` targets, `158,928` total degree-1 linear, degree-2 AND `x_i & x_j`, and degree-2 cross-XOR `x_i ^ y_j` hypothesis tests; global Bonferroni $\alpha = 0.01$ threshold `Z_crit = 5.4103` `[pcc:unverified]`):

- **Cold `E(F_p)` Targets (`28` curves, `28,000` targets):** **`0 / 28`** curves trigger a global Bonferroni-significant hit (`cold_max_z_global = 5.2200 < 5.4103`) `[pcc:unverified]`. Miller–Madow bias-corrected mutual information averages **`0.000048` bits** (`max = 0.015356` bits), and 50/50 holdout degree-1+degree-2 predictors yield mean LSB `|AUC - 0.5| = 0.0226` (mean per-curve max over all `b` bits `0.0581`, global max `0.0920` on low-variance MSB splits — consistent with finite-sample $500$-target holdout noise) `[pcc:unverified]`.
- **Positive Control (`28` matched `GF(2)` shift-XOR affine maps, `28,000` targets):** **`28 / 28` (`100%`)** trigger global Bonferroni detection with `min |Z| = 31.6228`, mean `max MI_bc = 0.99925` bits, and holdout `|AUC - 0.5| = 0.5000` (`AUC = 1.0000`) `[pcc:unverified]`.

## 5. Panel 4: E2E Head-to-Head (`W = 16` Negation Pollard $\rho$ vs Tseitin-CDCL)

On the exact same `28` cold curves (`12..18b`):
- **`W = 16` Negation Pollard $\rho$ (`4` targets/curve = `112` targets):** **`112 / 112` (`100%`)** exact verified solves with **`0` restarts**, peak working memory **`720 B`** ($O(1)$ RAM), mean `632.25` steps at `18b`, and OLS step slope **`0.4730 [0.4001, 0.5458]`** (`R^2 = 0.8723`) matching $\Theta(N^{1/2})$ `[pcc:unverified]`.
- **Tseitin-CDCL (`28` curves, budgets `128 / 64 / 32` conflicts):** **`0 / 28`** cold solves (`0` forced `k`-bits) despite `18b` circuits reaching **`234,124` variables** and **`1,109,096` clauses** `[pcc:unverified]`. Extrapolating Panel 3A's exact scaling gives **`108,859` conflicts (`172.2x` Pollard $\rho$ steps)** and **`2.14 x 10^{10}` clause visits** at `18b`, expanding at `secp256k1` (`256b`) to **`2^{32.75}` variables**, **`2^{35.10}` clauses**, and **`2^{266.62}` conflicts** — **`+138.79` bits** (`> 10^{41}x`) worse than `2^{127.83}` Pollard $\rho$ steps (and **`> 2^{171}x`** worse in clause operations) `[pcc:unverified]`.

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

`lean/SatCdclTseitinEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in **`5.34 s`** with **`189` public constructive theorems**, **`0 sorry`**, zero `native_decide`, zero Mathlib, and axioms strictly **`[propext, Quot.sound]`** (`0` `Classical.choice` `[pcc:unverified]`):
1. CNF/Literal/Clause/Assignment semantics (`36` theorems);
2. Unit propagation, resolution soundness, CDCL learned-clause equisatisfiability, and DPLL branching completeness (`26` theorems);
3. Exact Tseitin equisatisfiability and arithmetic soundness for `NOT`, `AND`, `OR`, `XOR`, `MUX`, Half-Adder, and Full-Adder gates (`33` theorems);
4. `GF(2)` XOR abelian structure, dot-product linearity, Gaussian row-operation invariance, and polynomial vs exponential separation (`25` theorems);
5. Non-affinity of `AND`, `OR`, `NAND`, `NOR`, `MUX`, and `FullAdder` carry-out `maj3` over `GF(2)` (`22` theorems);
6. Decision-tree leaf/depth lower bounds, bijection linear-refutation conflict accounting, and partial-bit `2^r` collapse (`23` theorems);
7. Concrete `E(F_p)` Tseitin circuit size lower bounds and `secp256k1` certification (`> 5 x 10^8` vars, `> 1.5 x 10^9` clauses, `> 2^{155}x` clause-op gap above `2^{128}` Pollard $\rho$, `24` theorems).

## 7. Artifact & Reproducibility Manifest

- Protocol / Spec / Seeds: [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [EXP-PSAT-001.yaml](EXP-PSAT-001.yaml), [SEEDS.json](SEEDS.json).
- Zero-dep Rust implementation: [lib.rs](native/src/lib.rs), [main.rs](native/src/main.rs).
- Core Lean 4 proof: [SatCdclTseitinEcWall.lean](lean/SatCdclTseitinEcWall.lean).
- Benchrec record & raw JSON: `benchmarks/records/20261226T1411Z-prime-sat-cdcl-tseitin-ec.json`, `benchmarks/20261225-prime-sat-cdcl-tseitin-ec/results.json`.
- Visual artifacts: [REPORT.svg](REPORT.svg), [REPORT.pdf](REPORT.pdf).
