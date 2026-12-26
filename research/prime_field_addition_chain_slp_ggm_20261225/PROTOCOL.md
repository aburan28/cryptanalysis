# Protocol: Addition-Chain & Multi-Scalar Forward Compression vs Shoup–Nechaev Generic `SLP` Inversion Lower Bound on Prime-Field `E(F_p)` (`PRIME-ADDITION-CHAIN-STRAIGHT-LINE-PROGRAM-GGM-20261225`)

- **Study ID:** `PRIME-ADDITION-CHAIN-STRAIGHT-LINE-PROGRAM-GGM-20261225`
- **Expspec ID:** `EXP-PASL-001`
- **Wave:** `Wave 85D`
- **Branch:** `research/prime-addition-chain-slp-ggm-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`), public synthetic prime-order curves over $\mathbb{F}_p$ only.

## 1. Core Scientific Question

Why can the forward scalar map $k \mapsto [k]G$ (and $m$-point multi-scalar multiplication $\sum_{i=1}^m [k_i]P_i$) on a prime-order elliptic curve $E(\mathbb{F}_p)$ be evaluated in $O(\log N)$ (and $O(m \log N / \log m)$) group operations via short addition chains (`w`-NAF, Brauer windowing, Montgomery–Lucas differential chains, and Pippenger bucket MSM), and why do planted low-Hamming-weight / short-chain keys ($\mathrm{hw}(k) = t$) break in polylogarithmic $O(b^{t/2})$ time via Stinson–Coppersmith split-MITM, YET inverting a cold prime-order target $Q = [k]G$ via ANY generic $q$-gate straight-line program (`SLP`) requires $\Omega(\sqrt{N})$ gates—yielding an exponential $\sqrt{N} / \log N$ forward-to-inverse one-way gap?

We evaluate this asymmetry across five linked experimental and machine-checked formal panels:

- **Q1 (Panel 1 — Positive Control A: Forward Addition-Chain & Pippenger MSM Compression):** Across `24` prime-order curves (`12..22b`) plus exact `256b` chain-length simulation, do Binary Double-and-Add, `w`-NAF ($w \in \{2,3,4,5\}$), Brauer $2^w$-ary windowing, and Montgomery–Brier–Joye `x`-only Lucas differential chains (with exact $y$-recovery) achieve `100.0%` exact `[k]G` parity (`2,400/2,400` checks), `100.0%` exact Pippenger bucket MSM parity (`96/96` checks for $m \in \{4,16,64,256\}$), exact `w`-NAF non-zero density $1/(w+1)$, and `> 6x..12x` Pippenger MSM speedup at $m = 256$ (and up to `m = 4096` at `256b`) `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B: Planted Low-Weight `hw(k) = 4` Short-Chain Sub-Rho Recovery):** On `24` prime-order curves (`14..24b`) with planted `hw(k) = 4` keys, does exact Stinson–Coppersmith split-Hamming MITM recover `24/24` (`100.0%`) exact keys `[k_rec]G == Q` at polylog-in-$N$ OLS slope (`<< 0.50`), beating matched cold $W = 16$ `<-1>`-Pollard $\rho$ by `10x..500x+` at `20..24b` `[pcc:unverified]`?
- **Q3 (Panel 3 — Core Cold `E(F_p)` Audit: Concentration, Zero Leakage, & Shoup–Nechaev `q`-Gate `SLP` Bound):** Across `28` cold prime-order curves (`12..18b`) and `28,000` cold keys (`1,000`/curve), do cold scalars concentrate tightly at $\mathrm{hw}(k)/b \to 0.500$ and $\mathrm{hw}_{\mathrm{NAF}}(k)/b \to 0.3333$ with zero coordinate-to-weight leakage (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits across `x(Q)`, `y(Q)`, `Legendre(x(Q))`, `x([2]Q)`), while `14,000` live generic `q`-gate `SLP` trials ($q \in \{16,32,64,128,256\}$, `100` trials per `(curve, q)`) obey the exact Shoup–Nechaev collision bound $\le q(q-1)/(2N)$ with `obs / exact_birthday ~ 1.00` and `0` systematic violations `[pcc:unverified]`?
- **Q4 (Panel 4 — End-to-End Live Benchmarks, `28` Cold Curves `12..18b`):** On identical seeded `(E, G, Q)` instances across `28` curves (`12..18b`), how do (1) `forward_4naf_eval` (`O(log N)`), (2) `planted_hw4_stinson_mitm` (planted `hw=4`), (3) `pollard_rho_w16_neg` (`28 x 4 = 112` solves, `O(1)` RAM), (4) `cold_full_split_mitm` (`O(sqrt N)` RAM), and (5) `short_chain_hw4_cold_probe` compare in exact `ops30`, group ops, bootstrap `95%` CI OLS slopes, forward-to-inverse gap ratios, RAM footprints, and cold win rates `[pcc:unverified]`?
- **Q5 (Panel 5 — Core Lean 4 Formalization):** Does `lean/AdditionChainSlpGgmWall.lean` compile cleanly in zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `< 15 s`, `0 sorry`, standard axioms only) with `>= 105` constructive public theorems proving binary/`w`-NAF/Lucas/Pippenger soundness, the addition-chain exponential reachability bound ($k \le 2^L$), the generic `SLP` affine-invariant theorem ($P_i = a_i G + b_i Q$), the Shoup–Nechaev pair-counting lower bound ($q^2 > N$ for hit probability $\ge 1/2$), and the exponential forward-to-inverse gap ($(2b)^2 < 2^b$ for all $b \ge 9$) `[pcc:unverified]`?

## 2. Corpus Construction & Shared Field Cost Model

All primes, curves $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ ($j(E) \notin \{0, 1728\}$, non-singular, strictly prime order $N = \#E(\mathbb{F}_p)$ verified by exact point counting and deterministic Miller–Rabin), generators $G$, and targets $Q = [k]G$ are deterministically derived from `SEEDS.json` via `splitmix64-v1`:
- **Panel 1 Corpus:** `24` prime-order curves across `12..22b` (`[12,12,13,13,14,14,15,15,16,16,17,17,18,18,19,19,20,20,21,21,21,22,22,22]`).
- **Panel 2 Corpus:** `24` prime-order curves across `14..24b` (`[14,14,15,15,16,16,17,17,18,18,19,19,20,20,21,21,22,22,23,23,23,24,24,24]`).
- **Panels 3 & 4 Corpus:** `28` cold prime-order curves across `12..18b` (`4` curves per bit-length $b \in \{12,13,14,15,16,17,18\}$).

Every solver uses identical counted $\mathbb{F}_p$ arithmetic:
- `fmul`: exact count of $\mathbb{F}_p$ multiplications (including squarings).
- `finv`: exact count of $\mathbb{F}_p$ modular inversions.
- `ops30 = fmul + 30 * finv`: standard prime-field $I = 30 M$ cost metric.
- `group_ops`: exact count of elliptic-curve additions and doublings.
- `peak_bytes`: exact live working-set memory footprint (tables / buckets / hash maps).

## 3. Panel Designs

### 3.1 Panel 1 — Exact Forward Addition-Chain & Pippenger MSM
- **Single-Scalar Parity (`2,400` checks):** `100` random scalars per curve across `24` curves (`2,400` checks). On each scalar, evaluate `[k]G` via (a) Binary Double-and-Add, (b) `w`-NAF for $w \in \{2,3,4,5\}$, (c) Brauer $2^w$-ary windowing ($w \in \{2,3,4\}$), and (d) Montgomery–Brier–Joye `x`-only projective Lucas differential chain with exact Okeya–Sakurai / Brier–Joye $y$-coordinate recovery. Verify `100.0%` exact `(x, y)` agreement across all engines.
- **Pippenger Bucket MSM Parity (`96` checks):** For each of the `24` curves and each $m \in \{4, 16, 64, 256\}$ (`24 x 4 = 96` checks), generate $m$ curve points $P_i$ and scalars $k_i$, compute $\sum_{i=1}^m [k_i]P_i$ via both naive independent binary scalar multiplications and signed-bucket Pippenger MSM (optimal window $c$), verify `100.0%` exact point parity, and measure exact group-op speedup.
- **Exact `256b` Chain-Length Simulation:** Across `1,000` random `256`-bit scalars, measure exact non-zero digit densities for `w`-NAF ($w \in \{2,3,4,5\}$) vs theory $1/(w+1)$, exact addition reductions vs binary, and exact `256`-bit Pippenger MSM speedups for $m \in \{4, 16, 64, 256, 1024, 4096\}$.

### 3.2 Panel 2 — Planted `hw(k) = 4` Stinson–Coppersmith Split-MITM vs Cold `<-1>`-Rho
- On each of the `24` curves (`14..24b`), plant a secret key $k < N$ with exact Hamming weight $\mathrm{hw}(k) = 4$ (balanced `(2,2)` split across `[0, b/2)` and `[b/2, b)` for primary control, plus an auxiliary arbitrary-split `hw(k) = 4` verification pass using deterministic Stinson splitting covering all `hw_L in {0..4}, hw_R = 4 - hw_L`!).
- Run exact **Stinson–Coppersmith Split-Hamming MITM** (`b - 1` precomputed doublings $[2^i]G$, splitting `[0, b/2)` and `[b/2, b)` in $O(\binom{b/2}{2}) = O(b^2)$ ops; for unbalanced keys, iterating deterministic Stinson halvings until exact hit). Verify `24/24` (`100.0%`) `[k_rec]G == Q`.
- Run matched cold $W = 16$ `<-1>`-Pollard $\rho$ (with exact Markovian fruitless-2-cycle escape and Brent cycle detection, `4` seeds/curve = `96` solves, `100%` verified `[k_rec]G == Q`) and compare OLS slopes (with `1,000`-resample bootstrap `95%` CIs) and speedup ratios at `20..24b`.

### 3.3 Panel 3 — Cold Prime-Field `E(F_p)` Concentration, Leakage, & Shoup–Nechaev `SLP` Audit
- **3A (Typical-Set Concentration):** `28,000` cold keys (`1,000`/curve across `28` curves `12..18b`). Measure `hw(k) / b` and `hw_NAF(k) / b` mean/std, exact low-weight counts (`hw <= 2`, `hw <= 4`) vs exact combinatorial expectation $\sum_{j \le t}\binom{b}{j}/N$, and `256b` exponential suppression $\binom{256}{4}/2^{256}$.
- **3B (Coordinate-to-Weight Leakage):** On all `28,000` cold `(Q, k)` pairs, compute exact ROC AUC (Mann–Whitney $U$) and Miller–Madow bias-corrected mutual information `MI_bc` (bits, `8` bins) between `{x(Q), y(Q), Legendre(x(Q)), x([2]Q)}` and binary indicators `{hw(k) > median, hw_NAF(k) > median}`.
- **3C (Shoup–Nechaev `q`-Gate `SLP` Collision Audit):** For all `28` curves and $q \in \{16, 32, 64, 128, 256\}$ (`100` trials each = `14,000` trials), generate `q` random generic affine gates $P_i = [a_i]G + [b_i]Q$ with distinct $(a_i, b_i) \in \mathbb{Z}_N^2$ evaluated on $E(\mathbb{F}_p)$ (plus an auxiliary pure `{Add, Sub, Double}` DAG-SLP pass), detect exact affine point collisions $P_i = P_j$, verify exact scalar recovery $[k_{\mathrm{rec}}]G = Q$ on every collision, and compare observed collision rate against both exact birthday $1 - \prod_{t=0}^{q-1}(1 - t/N)$ and Shoup–Nechaev union bound $q(q-1)/(2N)$.

### 3.4 Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12..18b`)
On identical seeded instances across all `28` curves (`12..18b`), run:
1. `forward_4naf_eval` (`28/28` verified `[k]G == Q`),
2. `planted_hw4_stinson_mitm` (`28/28` verified `[k_rec]G == Q`),
3. `pollard_rho_w16_neg` (`28 x 4 = 112/112` verified `[k_rec]G == Q`, `O(1)` RAM),
4. `cold_full_split_mitm` (`k = k_L + 2^{\lfloor b/2 \rfloor} k_R`, `28/28` verified `[k_rec]G == Q`, `O(sqrt N)` RAM),
5. `short_chain_hw4_cold_probe` (running the exact `hw <= 4` Stinson–Coppersmith solver on cold targets).
Report OLS log-log slopes with `1,000`-resample bootstrap `95%` CIs, forward-to-inverse gap ratios, RAM footprints, and win rates.

### 3.5 Panel 5 — Core Lean 4 Formalization
`lean/AdditionChainSlpGgmWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s`, `>= 105` public theorems, `0 sorry`, standard axioms only):
1. Binary, signed-digit (`NAF`), Brauer window, Montgomery–Lucas differential chain, and Pippenger bucket evaluation soundness,
2. Exact addition-chain exponential reachability bound ($a_i \le 2^i \implies k \le 2^L$),
3. Generic `SLP` affine-invariant theorem by structural induction on `{Add, Sub, Double, Neg}`,
4. Shoup–Nechaev pair-counting lower bound ($q(q-1)/2$ pairs; hit prob $\ge 1/2 \implies q^2 > N$),
5. Exponential forward-to-inverse gap ($(2b)^2 < 2^b$ for all $b \ge 9$, plus concrete `256`-bit gap).

## 4. Invalidating & Censoring Conditions
- Any single-scalar parity mismatch (`!= 2,400/2,400`) or Pippenger MSM parity mismatch (`!= 96/96`) invalidates Panel 1.
- Any planted `hw(k) = 4` recovery failure (`!= 24/24` in Panel 2 or `!= 28/28` in Panel 4) or any `pollard_rho_w16_neg` / `cold_full_split_mitm` verification failure (`[k_rec]G != Q`) invalidates Panels 2/4.
- Any `SLP` collision failing exact linear key recovery `[k_rec]G == Q` invalidates Panel 3C.
- Any `sorry`, custom `axiom`, `native_decide`, or build error invalidates Panel 5.
- Any loop exceeding its bound or wall timeout is recorded censored and never silently dropped.
