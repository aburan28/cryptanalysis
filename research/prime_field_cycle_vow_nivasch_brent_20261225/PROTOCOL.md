# Protocol: Prime-Field `E(F_p)` Graph Cycle-Finding & Parallel Collision-Search Shootout — Floyd vs Brent vs Nivasch `k`-Stack vs `vOW` Parallel Distinguished-Point Scaling & Work Conservation (`PRIME-CYCLE-VOW-NIVASCH-BRENT-20261225`)

- **Study ID:** `PRIME-CYCLE-VOW-NIVASCH-BRENT-20261225`
- **Expspec ID:** `EXP-PCVN-001`
- **Branch:** `research/prime-cycle-vow-nivasch-brent-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only), synthetic prime-order curves only.

## 1. Research Questions

We benchmark all five classical graph-theoretic cycle/collision-finding algorithms (**Floyd**, **Brent**, **Nivasch `k`-stack**, **Single-Walk Distinguished Points (`DP`)**, and **`M`-Processor Parallel van Oorschot–Wiener (`vOW`)**) on identical prime-order $E(\mathbb{F}_p)$ $r$-adding walks ($r = 32$, $\langle -1 \rangle$-quotiented with canonical `escape_full`), measuring exact step-overhead constants, stack/DP memory footprints, parallel latency scaling, and total-work conservation:

- **Q1 (Panel 1 — Positive Control: Exact Functional-Graph Oracle Verification, `10..14b`):** Across `16` prime-order $E(\mathbb{F}_p)$ curves (`10..14b`, `32` paired starting points/curve = `512` paired starts), when we compute the exact ground-truth rho length $\rho = \lambda + \mu$ via a hash-table first-repeat oracle on `F_32`, do **Floyd**, **Brent**, **Nivasch (`k = 1, 4, 16`)**, and **Single-Walk DP** all achieve `100.0%` (`512/512`) exact cycle detection & verified `[k_rec]G == Q` recovery with empirical step overheads matching the exact analytic constants relative to BOTH $\rho = \lambda + \mu$ and $\sqrt{M_{\mathrm{eff}}}$ (where $M_{\mathrm{eff}} = (N - 1)/2 + 1$ is the $\langle -1 \rangle$-quotient size) `[pcc:unverified]`?
- **Q2 (Panel 2 — Medium-Scale Single-Walk Cycle-Finding Shootout, `16..26b`):** Across `16` prime-order $E(\mathbb{F}_p)$ curves (`16..26b`, `8` targets/curve $\times$ `5` algorithms = `640` verified solves), do the five single-walk algorithms (**Floyd**, **Brent**, **Nivasch `k = 1`**, **Nivasch `k = 8`**, **DP `vOW M = 1`**) obey the strict efficiency hierarchy `DP_vOW <= Nivasch_k8 < Nivasch_k1 < Brent < Floyd` while ALL five remain locked to OLS scaling exponent $\hat{\alpha} \approx 0.500$ ($\Omega(\sqrt{N})$), proving graph cycle-finding improves ONLY the constant factor (`~2.4x` from Floyd to DP/Nivasch) and never the exponent `[pcc:unverified]`?
- **Q3 (Panel 3 — Live `vOW` Parallel Distinguished-Point Scaling, Work Conservation & Golden-Collision Contrast, `16..26b`):** Across `M in {1, 4, 16, 64}` synchronized processors on the same `16` curves (`16..26b`, `8` targets/curve $\times$ `4` processor counts = `512` tuned-$\theta$ solves plus `64` fixed-sparse-$\theta$ ablation solves = `576` verified `[k_rec]G == Q` solves), does parallel `vOW` achieve linear latency speedup ($T_{\mathrm{wall}}(M) \approx \sqrt{\pi N / 4}/M + 1/\theta$, OLS slope vs $\log_2 M$ near `-1.00`) while strictly conserving total work $W_{\mathrm{total}}(M) = M \cdot T_{\mathrm{wall}}(M) \ge \sqrt{\pi N / 4}$ ($W_{\mathrm{total}}(M)/W_{\mathrm{total}}(1) \ge 1.00$, plus exact $+M/\theta$ DP-tail overhead when $\theta$ is fixed sparse), and why is ECDLP any-collision ($\Theta(\sqrt{N})$) strictly easier than hash-function golden-collision search ($\Theta(N^{3/2}/\sqrt{w})$) `[pcc:unverified]`?
- **Q4 (Panel 4 — Constructive Lean 4 Formalization):** Can we prove constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only) the exact **Floyd Termination Theorem**, **Brent Termination Theorem**, **Nivasch Monotonic-Stack Invariant & Detection Theorem**, and **`vOW` Parallel Total-Work Conservation Theorem** (`M * T >= Omega(sqrt(N))` for every `M >= 1`) `[pcc:unverified]`?

## 2. Shared Walk Construction: $\langle -1 \rangle$-Quotiented `r = 32` Adding Walk with Canonical `escape_full`

Every algorithm in Panels 1, 2, and 3 uses the EXACT SAME prime-order short-Weierstrass curve $E: y^2 = x^3 + A x + B \pmod p$ (strictly prime order $N = \#E(\mathbb{F}_p)$ certified by Hasse-interval BSGS + deterministic Miller–Rabin + `[N]G == O`), the $\langle -1 \rangle$-quotient canonicalizer $\operatorname{canon}(x, y) = (x, \min(y, p - y))$ (updating $(a, b) \mapsto (-a, -b) \bmod N$ when flipped), and $r = 32$ deterministic adding branches $R_h = [u_h]G + [v_h]Q$ ($h \in \{0, \dots, 31\}$) selected by a deterministic SplitMix64 mixing hash `branch_idx(P.x) in 0..32`:

1. **Base transition:** Compute `raw = P + R_b` and `(cp, mult) = canon(raw)`.
2. **Stateless 2-cycle escape:** If `(mult == -1 && branch_idx(cp.x) == b) || cp.inf || cp.x == P.x`, deterministically escape via `canon(2 * P)` (updating `(a, b) -> (2a, 2b) * dmult mod N`). Eliminates `100%` of fruitless 2-cycles statelessly.
3. **Canonical-min-$x$ 16-entry ring escape (`escape_full`):** Maintain a 16-entry ring buffer of recent $x$-coordinates. If `cp.x` closes a fruitless short cycle $C$ of length $L \le 16$ (`db == 0` mod $N$), advance deterministically along $C$ to the unique minimum-$x$ vertex $P_{\min} \in C$ and escape via `canon(2 * P_min)`. Because $P_{\min}$ is an intrinsic invariant of $C$, EVERY walk entering $C$ at any vertex escapes to the exact same successor `canon(2 * P_min)`, preserving `100%` walk merging and achieving `0%` short-cycle traps across `10..26b`.

Every step counts exact EC steps, `fmul`, `finv`, and `ops30 = fmul + 30 * finv`, and every solved key is cryptographically verified via independent double-and-add `[k_rec]G == Q`.

## 3. Panel 1: Positive Control — Exact Functional-Graph Oracle Verification (`10..14b`)

- **Corpus:** `16` prime-order $E(\mathbb{F}_p)$ curves across bit-lengths `[10, 10, 10, 11, 11, 11, 12, 12, 12, 13, 13, 13, 14, 14, 14, 14]` (`32` paired starting points $P_0 = [a_0]G + [b_0]Q$ per curve = `512` paired starts).
- **Exact Ground-Truth Oracle:** Traces `F_32` from $P_0$ with a hash map until the first non-degenerate repeat (`P_{t_2} == P_{t_1}` with `b_{t_2} != b_{t_1} mod N`), recording exact tail $\lambda = t_1$, cycle $\mu = t_2 - t_1$, and rho length $\rho = \lambda + \mu$.
- **Algorithms on the EXACT SAME deterministic walk from $P_0$:**
  1. `floyd`: tortoise `1` step + hare `2` steps per iteration (`3` evaluations/iter).
  2. `brent`: power-of-2 tortoise jump (`1` eval/step).
  3. `nivasch_k1`: `1` monotonic stack (key `h_0(P.x)`), recording exact stack peak size (`~ ln(rho)`).
  4. `nivasch_k4`: `4` independent hash-ordered monotonic stacks (`h_0..h_3(P.x)`).
  5. `nivasch_k16`: `16` independent hash-ordered monotonic stacks (`h_0..h_15(P.x)`).
  6. `dp_single`: single-walk distinguished-point detector with $\theta = 2^{-d}$ tuned to $1/\theta \le \sqrt{M_{\mathrm{eff}}}/16$ (and trail-cap restart at $20/\theta$ on rare DP-less cycles, recording both same-cycle conditional ratio and unconditional total-steps ratio).
- **Analytical Reference Constants (Random Functional Graph of size $M_{\mathrm{eff}} = (N-1)/2 + 1$):**
  - `Oracle`: `1.000 * E[rho]` = `1.2533 * sqrt(M_eff)` (`sqrt(pi / 2)`).
  - `Floyd`: `pi^2 / 4 = 2.4674 * E[rho]` = `3.0924 * sqrt(M_eff)`.
  - `Brent`: `1.5820 * E[rho]` = `1.9828 * sqrt(M_eff)`.
  - `Nivasch k = 1`: `1 + 1/4 = 1.2500 * E[rho]` = `1.5666 * sqrt(M_eff)`.
  - `Nivasch k = 4`: `1 + 1/10 = 1.1000 * E[rho]` = `1.3786 * sqrt(M_eff)`.
  - `Nivasch k = 16`: `1 + 1/34 = 1.0294 * E[rho]` = `1.2902 * sqrt(M_eff)`.
  - `DP (theta >= 16 / sqrt(M_eff))`: `~1.03–1.07 * E[rho]` = `~1.29–1.34 * sqrt(M_eff)`.

## 4. Panel 2: Medium-Scale Single-Walk Shootout (`16..26b`)

- **Corpus:** `16` prime-order $E(\mathbb{F}_p)$ curves across bit-lengths `[16, 16, 18, 18, 19, 20, 20, 21, 22, 22, 23, 24, 24, 25, 26, 26]`, `8` deterministic targets $Q = [k_{\mathrm{secret}}]G$ per curve (`128` targets $\times$ `5` algorithms = `640` verified solves).
- **Five Single-Walk Algorithms:** `dp_vow_m1` ($\theta$ tuned so $1/\theta \approx \sqrt{M_{\mathrm{eff}}}/24$), `nivasch_k8`, `nivasch_k1`, `brent`, and `floyd`.
- **Metrics:** Exact EC steps, `ops30`, wall time (`ms`), peak working-set RAM (`bytes`), normalized ratios vs `dp_vow_m1` and vs $\sqrt{M_{\mathrm{eff}}}$, per-curve ordering check, and OLS scaling slope $\hat{\alpha}$ (`log_2(steps)` and `log_2(ops30)` vs `log_2(N)`) with `95%` confidence intervals (`df = 14`, `t = 2.1448`).

## 5. Panel 3: Live `vOW` Parallel Distinguished-Point Collision Search (`16..26b`)

- **Panel 3a (Tuned-$\theta$ Parallel Scaling, `512` Verified Solves):** On the same `16` prime-order curves (`16..26b`), `8` targets/curve $\times$ `4` processor counts $M \in \{1, 4, 16, 64\}$ = `512` solves. All `M` independent processors step in lockstep rounds sharing one central DP table (`HashMap<u32, (u64, u64)>`). Whenever a processor hits a DP (`hash(x) & mask == 0`), it checks for a non-degenerate collision (`b_1 != b_2 mod N`) to recover & verify `[k_rec]G == Q`, or inserts the DP and restarts from a fresh deterministic start point. Tuned $\theta = 2^{-d}$ sets $1/\theta \le 0.12 \cdot \sqrt{\pi N / 4} / M$ (minimum `1`), keeping DP-tail overhead small even at $M = 64$. Measure exact latency $T_{\mathrm{wall}}(M)$ (synchronized rounds), total work $W_{\mathrm{total}}(M) = M \cdot T_{\mathrm{wall}}(M)$, speedup $T_{\mathrm{wall}}(1)/T_{\mathrm{wall}}(M)$, OLS slope of $\log_2(T_{\mathrm{wall}})$ vs $\log_2(M)$, work-conservation ratio $W_{\mathrm{total}}(M)/W_{\mathrm{total}}(1)$, and peak DP table RAM.
- **Panel 3b (Fixed-Sparse-$\theta$ Overhead Ablation, `64` Verified Solves):** On the `4` largest curves (`24, 24, 25, 26b`), `4` targets/curve $\times$ `M in {1, 4, 16, 64}` = `64` solves at FIXED sparse $\theta = 2^{-8}$ ($1/\theta = 256$), directly testing the exact van Oorschot–Wiener tail law $W_{\mathrm{total}}(M) = \sqrt{\pi N / 4} + M/\theta$ and latency saturation as $M/\theta$ overtakes $\sqrt{\pi N / 4}$.
- **Panel 3c (Golden-Collision vs Any-Collision Contrast):** Across `4` domain sizes $b \in \{8, 10, 12, 14\}$ (`16` trials each = `64` paired runs) on live random functional maps with DP tables of size $w = \lceil \sqrt{N} / 4 \rceil$: measure exact steps to **first arbitrary collision** (ECDLP model, $\Theta(\sqrt{N})$) versus **planted golden collision** (hash-function `vOW` model using versioned iteration functions $F_v$, $\Theta(N^{3/2}/\sqrt{w})$), confirming the strict asymptotic separation (`~0.50` vs `~1.25` exponent at $w \propto \sqrt{N}$).

## 6. Panel 4: Zero-Dependency Core Lean 4 Formalization

- File: `lean/CycleVowNivaschBrent.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 55` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`).
- Proves constructively:
  1. Rho-orbit periodicity and finite-domain pigeonhole existence;
  2. **Floyd Cycle-Detection Termination Theorem** (`k = ceil(lambda / mu) * mu <= lambda + mu`, `F^k(x) = F^{2k}(x)`);
  3. **Brent Cycle-Detection Termination Theorem** (`p = 2^j >= max(lambda, mu)`, `F^{p + mu}(x) = F^p(x)`, `p + mu <= 2 * max(lambda, mu) + mu`);
  4. **Nivasch Monotonic-Stack Invariant & Detection Theorem** (`SortedDesc` preservation, cycle-minimum persistence across the full cycle, guaranteed detection within `<= lambda + 2 * mu`, and `k`-stack minimum stopping bound);
  5. **`vOW` Parallel Total-Work Conservation Theorem** (`pair_count (M * T) <= (M * T)^2 / 2` forcing `M * T >= Omega(sqrt(N))` for all `M >= 1`, monotonic work inflation `W_base + M * D >= W_base`, linear latency scaling `T_wall ~ W_base / M`, `<-1>`-quotient constant-factor invariance, golden-vs-any collision separation, and Hasse prime-order uniqueness).

## 7. Invalidating & Censoring Conditions
- Any solve failing independent `[k_rec]G == Q` verification in Panels 1, 2, or 3 invalidates the panel.
- Any Panel 1 algorithm failing to detect a cycle on any of the `512` paired starts or disagreeing with the oracle's rho structure invalidates Panel 1.
- Any `sorry`, custom `axiom`, or `native_decide` in Lean 4 invalidates Panel 4.
- Any wall timeout is recorded censored and never silently dropped.
