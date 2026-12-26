# Report: AKSHIMA-BTN-CROSSOVER-AUDIT-20261223 (`LEAD-EXO-hashed-factor-base-tensor-ecdl`)

**Verdict:** `CONCRETE-CROSSOVER-BARRIER-CERTIFIED-OPEN-BLOCKED` — independently certifies the concrete finite-size, Theorem 3 Fourier-gadget, partial-contraction, deployed-curve, and asymptotic crossover audit of hashed-factor-base Boolean Tensor Network (BTN) ECDL (Akshima et al. v0.2/v1.0; ePrint `2026/3020` & `2026/3145`) while preserving `LEAD-EXO-hashed-factor-base-tensor-ecdl` as `open_blocked` regarding the external conditional contraction theorems (`OpenAI Thm D.1` / `Anthropic Cla26`), which are not proved or refuted here (`toy`, `model-bound`, `novelty-unverified`) [pcc:unverified]. Across `30` certified prime-order curves (`10b..18b`) and `6` calibration primes (`4b..5b`), hashed-factor-base index calculus over `Z / N Z` is `100.0%` algebraically sound (`30/30` at `m = 2`, `18/18` at `m = 3`, `0` wrong answers), whereas compiled elliptic-addition BTN min-fill treewidth grows linearly as `tw(b) = 5.90 * b - 10.1` (`R^2 = 0.9924`, `>> 0.85`), causing exact BTN contraction to lag matched `W = 16` cycle-free Pollard `rho` by `2.15e22x` at `16b` and `4.04e25x` at `18b` (`7.02e19x` and `7.04e22x` even for a single relation call) [pcc:unverified].

## 1. Governance, Formal Verification & Calibration Controls

- **3-Commit Freeze Discipline:** Commit 1 (`66e0b04aec`) froze `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and `docs/ACTIVE.md` with zero subsequent edits to frozen files; Commit 2 (`2bd2123ab5`) delivered zero-dependency `#![forbid(unsafe_code)]` Rust (`native/`, `7/7` release tests passing, `0` clippy warnings) and zero-dependency core Lean 4 (`lean/AkshimaBtnCrossover.lean`, `leanprover/lean4:v4.34.1`, `28` proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only); Commit 3 records clean-tree `benchrec.py` execution (`8.513 s` wall clock, `results/measurements.json`, `sha256: 9b11bb63...3ae7e`), Otto ledger (`otto audit --reverify` exit `0`), and this report [pcc:unverified].
- **Exact BTN Calibration & Planted `tw = 2` Positive Control (`P1` Confirmed):** On all `6 / 6` small calibration primes (`p in {7, 11, 13, 17, 19, 23}`), live exact BTN tensor contraction of `S_3(x_1, x_2, x_R) = 0` + affine hash matched independent brute-force counts bit-for-bit (`3, 9, 5, 9, 9, 10`) [pcc:unverified]. On `btn_planted_chain_posctrl`, all `30 / 30` (`100.0%`) bit-chain instances across `10b..18b` contracted live to exact count `1` with induced treewidth `tw = 2` and `O(b)` FLOPs (`114..210` FLOPs) [pcc:unverified].
- **Hashed-FB Algebraic Soundness & Pollard `rho` Calibration:** `hashed_fb_sumset_m2` (`30/30` on `10b..18b`), `hashed_fb_sumset_m3` (`18/18` on `10b..14b`), `cyclefree_pollard_rho` (`30/30`), and `rho_aa_control` (`30/30`) achieved `100.0%` external `[x]P == Q` recovery with `0` wrong answers; pure `rho` walk steps scaled with OLS exponent `alpha_walk = 0.4697` (`R^2 = 0.9781`) and pooled A/A ratio `0.9123` [pcc:unverified].

![Panel 1 BTN treewidth and contraction lag vs Pollard rho, and Panel 3 deployed-curve concrete bit-cost floors](REPORT.svg)

## 2. Panel 1 — Toy Hashed-FB Sumset vs Real Exact BTN Contraction (`10b..18b`) [pcc:unverified]

On identical prime-order curves `E(F_p)` (`6` curves/rung across Streams `A` and `A'`), exact parsimonious BTN compilation (`d_max = 5`, degree-3 equality copy trees) exposes a linear treewidth barrier (`tw_mf(b) = 5.90 * b - 10.1`, `R^2 = 0.9924`) compared to `tw = 2` for the planted chain and `O(N^{1/2})` for `W = 16` cycle-free Pollard `rho` [pcc:unverified]:

| Rung (`N` med) | `btn` Vars / Edges `s(b)` | `tw_md` / `tw_mf` | `log2` FLOPs (`1-call` / `tot`) | `log2 ops30` (`1-call` / `tot`) | Chain `tw=2` FLOPs | `rho` (`W=16`) Ops | Sumset / LA Ops | BTN `ops30` / `rho` (`tot`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` (`833`) | `2,490` / `10,381` | `68.0` / `50.5` | `53.06` / `58.51` | `41.51` / `46.96` | `114` | `114.5` | `3,331` / `145` | `2^{40.13}` (`1.20e12x`) |
| `12b` (`3,166`) | `3,417` / `14,527` | `83.5` / `58.0` | `60.36` / `66.66` | `48.29` / `54.58` | `138` | `184.0` | `9,390` / `334` | `2^{47.06}` (`1.47e14x`) |
| `14b` (`14,649`) | `4,787` / `20,606` | `105.0` / `73.0` | `75.31` / `82.57` | `62.79` / `70.05` | `162` | `313.5` | `32,896` / `319` | `2^{61.76}` (`3.88e18x`) |
| `16b` (`47,476`) | `6,060` / `26,343` | `132.0` / `85.0` | `87.39` / `95.65` | `74.49` / `82.74` | `186` | `376.5` | `105,087` / `1,728` | `2^{74.19}` (`2.15e22x`) |
| `18b` (`217,319`) | `7,609` / `33,369` | `134.0` / `96.0` | `98.65` / `107.81` | `85.40` / `94.57` | `210` | `725.5` | `443,819` / `2,631` | `2^{85.06}` (`4.04e25x`) |

Note: `ops30` normalizes contraction FLOPs generously by `30 * b^2` bit-ops per group operation; even a single contraction call lags the entire `W = 16` Pollard `rho` solve by `7.02e19x` at `16b` and `7.04e22x` at `18b` [pcc:unverified].

## 3. Panel 2 — Theorem 3 Fourier Multiplier Gadget & Partial-Contraction Audit (`P2`) [pcc:unverified]

- **Independent Theorem 3 Two-Stage Fourier/NTT Multiplier BTN (`d in {8, 12, 16, 24, 32}`):** Implemented over exact Fermat rings `Z / (2^J + 1) Z` (`J in {32, 64}`, `k = J/4`, `n = ceil(d/k)`, `L = next_pow2(2n)`), every bit-width satisfies both Bochum Theorem 3 bounds (`E(d) < 1100(d+1)`, `deg(d)^4 < 136^4(d+1)^3`) and `100.0%` exact multiplication parity (`445 / 445` boundary + random pairs vs `u64`/`u128`) [pcc:unverified]:

| `d` | `(J, k, n, L, L_1 x L_2)` | Edges `E(d)` | Bound `1100(d+1)` | Max `deg(d)` | Bound `136(d+1)^{3/4}` | Exact Matches |
|---:|---|---:|---:|---:|---:|---:|
| `8` | `(32, 8, 1, 2, 1x2)` | `560` | `9,900` (PASS) | `132` | `706.7` (PASS) | `89 / 89` |
| `12` | `(32, 8, 2, 4, 2x2)` | `1,112` | `14,300` (PASS) | `132` | `931.1` (PASS) | `89 / 89` |
| `16` | `(64, 16, 1, 2, 1x2)` | `1,104` | `18,700` (PASS) | `260` | `1,138.6` (PASS) | `89 / 89` |
| `24` | `(64, 16, 2, 4, 2x2)` | `2,192` | `27,500` (PASS) | `260` | `1,520.5` (PASS) | `89 / 89` |
| `32` | `(64, 16, 2, 4, 2x2)` | `2,208` | `36,300` (PASS) | `260` | `1,872.5` (PASS) | `89 / 89` |

- **Partial-Contraction / Hybrid Guess-and-Contract Audit (`b in {16, 32, 64, 128, 256, 521}`):** Sweeping all guess budgets `g in [0, b]` and arities `m in [2, 10]` yields **`0 / 6` sub-`rho` configurations** [pcc:unverified]. Minimized bit-cost prefixes (`exact tw` / `unit asymp c=1, C_edge=1` / `Fourier asymp C_edge=1100`) stay strictly above `b/2`: `16b` (`27.84 / 28.31 / 8,695` vs `8.0`), `32b` (`46.84 / 49.13 / 16,836` vs `16.0`), `64b` (`83.04 / 88.38 / 32,666` vs `32.0`), `128b` (`154.44 / 163.51 / 63,494` vs `64.0`), `256b` (`296.24 / 308.67 / 123,611` vs `128.0`), and `521b` (`588.77 / 600.62 / 245,067` vs `260.5`) [pcc:unverified].

## 4. Panel 3 — Deployed-Curve Security & Asymptotic Crossover Audit (`P3`) [pcc:unverified]

Across all five deployed curves (`default m = ceil((log2 b)^{1/4}) = 2`), the published recursion admission guard `u = floor(ceil(log2 s) / 131072)` evaluates to **`0`** (`s << 2^{2^{17}}`), and every concrete relation-call and linear-algebra floor (`omega in {2.0, 2.371552, 3.0}`) stays strictly above Pollard `rho` (`b_r / 2`) — even when minimizing over all `m in [2, 16]` under an optimistic unit `(c = 1, C_edge = 1)` contraction oracle [pcc:unverified]:

| Curve `(b_p, b_r, c)` | `rho` (`b_r/2`) | Bare / Cons. Call Prefix | Sparse LA (`omega=2`) | CW LA (`2.371552`) | Bare / Cons. Dense LA (`omega=3`) | Best over `m` (`omega=2` / `3`) | Guard `u` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Curve25519` `(255, 252, 8)` | `126.0b` | `135.99b` / `153.31b` | `261.98b` | `317.14b` | `396.95b` / `414.95b` | `306.05b` / `342.33b` | `0` |
| `secp256k1` `(256, 256, 1)` | `128.0b` | `138.00b` / `152.32b` | `266.00b` | `321.93b` | `403.00b` / `412.00b` | `308.67b` / `344.57b` | `0` |
| `P-256` `(256, 256, 1)` | `128.0b` | `138.00b` / `152.32b` | `266.00b` | `321.93b` | `403.00b` / `412.00b` | `308.67b` / `344.57b` | `0` |
| `P-384` `(384, 384, 1)` | `192.0b` | `202.59b` / `217.49b` | `394.59b` | `474.88b` | `596.17b` / `605.17b` | `450.65b` / `500.99b` | `0` |
| `P-521` `(521, 521, 1)` | `260.5b` | `271.53b` / `286.87b` | `532.03b` | `638.21b` | `802.55b` / `811.55b` | `600.62b` / `665.70b` | `0` |

- **Exact Asymptotic Crossover `b*` (`log2(C_edge * m * b*) >= 4 * c^2 * C_edge^2 * m^2`):**
  - Published OpenAI D.1 / Bochum recursion admission threshold: requires **`s >= 2^{2^{17}} = 2^{131072}`** edges before any contraction recursion activates (`u >= 1`) [pcc:unverified].
  - Even dropping the recursion guard and assuming optimistic unit constants `(c = 1, C_edge = 1)`: beating `b/2` requires `m >= 3` from bare relation calls (`log2 b* >= 34.42`, `b* > 2^{34}`), `m >= 5` under sparse/CW LA (`log2 b* >= 97.68`, `b* > 2^{97}`), and `m >= 7` under dense LA (`log2 b* >= 193.19`, `b* > 2^{193}`) — all `>> 2^{16}` [pcc:unverified]. At Bochum Fourier edge scale (`C_edge = 1100, m = 5`), `log2 b* >= 1.21e8`; at full elliptic-encoding scale (`C_edge = 12000, m = 5`), `log2 b* >= 1.44e10` [pcc:unverified].
  - Follow-ups `ePrint 2026/3020` (Liu–Zhang–Ren) and `ePrint 2026/3145` (Saroha) rely on the same conditional Cauchy–Hermite contraction premise and inherit the same astronomical recursion onset; their deterministic parameter fixes remain conditional and unverified here [pcc:unverified].

## 5. Core Zero-Dependency Lean 4 Formalization (`P4`) & Honest Scope Limits

`lean/AkshimaBtnCrossover.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` clean, `0 sorry`) formally proves **`28` theorems** audited to standard axioms only (`[propext, Classical.choice, Quot.sound]`) [pcc:unverified]:
- **Part 1 (Thms 1–8):** Arbitrary-dimension (`R` relations, `B` columns) algebraic soundness and uniqueness of hashed-FB `m`-summand index calculus over `Z / N Z` (`hashed_fb_e2e_soundness`, `mod_mul_cancel_of_inv`) [pcc:unverified].
- **Part 2 (Thms 9–15):** Exact rational linear-algebra + coverage floor `omega * beta < 1/2 /\ m * beta >= 1 -> m > 2 * omega`, forcing `m >= 5` (`omega = 2` and `2.371552`), `m >= 7` (`omega = 3`), `m >= 3` (relation calls), and dense LA dominance for `m <= 6` [pcc:unverified].
- **Part 3 (Thms 16–28):** Squared-logarithm crossover `crossover_squared_ineq`, explicit proofs for `b <= 65536` (`m = 3` unit and `m = 2, C_edge >= 2`), `b* > 2^{97}` (`m = 5`) and `b* > 2^{193}` (`m = 7`), recursion guard `u = 0` below `s = 2^{131072}`, concrete `Curve25519` (`>= 149b` call / `>= 412b` dense LA) and `P-256`/`P-384`/`P-521` floors, Theorem 3 degree bounds, partial-contraction invariance `g + (tw - g) >= tw`, and Fourier-scale crossover `121,000,000 > 131,072` [pcc:unverified].

**Honest Scope & Disposition:** This study certifies the toy BTN contraction barrier, Theorem 3 Fourier gadget bounds, partial-contraction non-advantage, deployed-curve security margins, and asymptotic crossover arithmetic without claiming to prove or refute the external OpenAI Theorem D.1 or Anthropic `Cla26` ETH-refutation contraction theorems; `LEAD-EXO-hashed-factor-base-tensor-ecdl` remains `open_blocked` pending independent proof audit of those external contraction manuscripts [pcc:unverified].
