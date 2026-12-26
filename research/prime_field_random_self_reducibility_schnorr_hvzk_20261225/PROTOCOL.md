# Protocol: Random Self-Reducibility Amplification, Easy-Target Coordinate-Subset Uniformity, & Schnorr Special-Soundness vs HVZK Indistinguishability on Prime-Order `E(F_p)` (`PRIME-RANDOM-SELF-REDUCIBILITY-SCHNORR-HVZK-20261225`)

- **Study ID:** `PRIME-RANDOM-SELF-REDUCIBILITY-SCHNORR-HVZK-20261225`
- **Expspec ID:** `EXP-PRSR-001`
- **Branch:** `research/prime-random-self-reducibility-schnorr-hvzk-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only), public synthetic prime-order curves only.

## 1. Core Scientific Question

Prime-order `E(F_p)` ECDLP is **worst-case-to-average-case random self-reducible**: given ANY target $Q = [k]G \in E(\mathbb{F}_p)$, randomized blinding $Q_t = [a_t]Q + [b_t]G$ with uniform $(a_t, b_t) \in \mathbb{F}_N^* \times \mathbb{F}_N$ maps $k \mapsto k' = (a_t k + b_t) \bmod N$ strictly uniformly over $\mathbb{Z}/N\mathbb{Z}$, and any solution $k'$ recovers the original secret in $O(1)$ via $k = (k' - b_t) a_t^{-1} \bmod N$. Consequently, if ANY candidate "easy coordinate subset" $S \subset E(\mathbb{F}_p)$ of density $\delta = |S|/N$ (tiny $x(Q)$, tiny $y(Q)$, $11$-smooth $x(Q)$, minimum Hamming-weight $x(Q)$, perfect-square $x(Q)$, $S_3$-adjacent to $G$, or minimum slope $y(Q)/x(Q) \bmod p$) could be solved in $o(\delta \sqrt{N})$, random self-reducibility would immediately amplify it into a worst-case sub-$\rho$ break for ALL of $E(\mathbb{F}_p)$.

We test and certify three rigorous panels plus a zero-dependency Lean 4 formalization:

- **Q1 (Panel 1 — Positive Control: Live Blum–Micali / Maurer Random Self-Reducibility Amplification, `16..28b`, `256/256` Verified Worst-Case Targets):** Wrapping exact partial-domain $\delta$-oracles ($\delta \in \{0.25, 0.125, 0.0625, 0.03125\}$) over BOTH a scalar-interval subset $k' \in [0, \lfloor \delta N \rfloor)$ AND a purely geometric coordinate subset $x(Q_t) < \lfloor \delta p \rfloor$ in randomized blinding $Q_t = [a_t]Q + [b_t]G$, does the wrapper recover `100.0%` (`256/256`) adversarial worst-case targets ($k \in \{1, N - 1, \lfloor N/2 \rfloor, \text{cold}\}$) with empirical trial counts matching exact geometric expectation $E[T] = 1/\delta$ (`4, 8, 16, 32`, OLS slope in $\delta \approx -1.00$, $\max |Z| < 2.0$), AND does an $O(1)$ oracle on a shrinking coordinate subset $\delta_N = N^{-0.25}$ amplify to a live verified $O(N^{0.25})$ worst-case sub-$\rho$ solver (`128/128` verified `[k_rec]G == Q`) `[pcc:unverified]`?
- **Q2 (Panel 2 — Easy-Target Coordinate Subset Uniformity Audit on Cold Prime-Order `E(F_p)`, `16` Curves `14..20b`, `8` Coordinate Subsets):** Across `16` cold prime-order curves $E(\mathbb{F}_p)$ (`14..20b`) and `8` target classes (`small_x`, `small_y`, `smooth_x`, `low_hw_x`, `square_x`, `s3_near_G`, `small_slope`, `uniform_cold`; `4` targets/class/curve = `512` targets total), do BOTH `W = 16` `<-1>`-quotient Pollard $\rho$ (`512/512` verified `[k_rec]G == Q`) AND exact `m = 2` Semaev relation hit-rates ($Q = P_1 + P_2$ with $P_1, P_2 \in B_x$, verified via $S_3(x(P_1), x(P_2), x(Q)) \equiv 0 \pmod p$) exhibit `100%` worst-to-average hardness uniformity across all `8` classes (no special coordinate subset beats cold `uniform_cold` or the $\Omega(\sqrt{N})$ floor) `[pcc:unverified]`?
- **Q3 (Panel 3 — Live Schnorr Special-Soundness `O(1)` Forking Extraction vs `HVZK` Transcript Indistinguishability, `16..32b`):**
  - *Control 3A:* Across `24` prime-order curves (`16..32b`), does `2`-transcript special-soundness extraction $k_{\text{rec}} = (z_1 - z_2)(c_1 - c_2)^{-1} \bmod N$ verify `240/240` (`100.0%`) exact `[k_rec]G == Q` recoveries in $O(1)$ scalar ops, beating live verified cold `W = 16` `<-1>`-quotient Pollard $\rho$ (`96/96` verified solves through `32b`) by `>> 10,000x` at `32b` `[pcc:unverified]`?
  - *Panel 3B:* Across `48,000` real transcripts $(R = [r]G, c, z = r + c k \bmod N)$ vs `48,000` simulated transcripts $(R_{\text{sim}} = [z]G - [c]Q, c, z)$ generated strictly without knowing $k$, do `48,000/48,000` real and `48,000/48,000` simulated transcripts pass exact verification `[z]G == R + [c]Q`, while the `7`-statistic two-sample distinguisher battery (`x(R)` mean, `x(R)` variance, `x(R)` LSB, `x(R)` MSB, `x(R)` Legendre symbol, `z` uniformity, `(x(R), z)` correlation) yields `AUC ~ 0.500` and zero statistical separation (confirming `0.000` bits leaked by single-transcript Schnorr) `[pcc:unverified]`?
- **Q4 (Machine-Checked Formalization):** Can exact random self-reducibility bijectivity & uniform preimage count, exact unblinding recovery $k = (k' - b)a^{-1} \bmod N$, the worst-case-to-average-case $\Omega(\delta\sqrt{N})$ impossibility contrapositive and $N^{-1/4}$ sub-$\rho$ amplification corollary, exact Schnorr `2`-transcript special-soundness extraction, and exact `HVZK` bijection proving exact `0` total-variation distance and `0` distinguisher advantage be proved constructively in zero-dep core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1: Positive Control — Live Random Self-Reducibility Amplification (`16..28b`)

### 2.1 Prime-Order Curve Corpus (`8` Curves `16..28b`)
Generated deterministically from `SEEDS.json` (`panel1_curve_gen`) at bit-sizes `[16, 18, 20, 22, 24, 25, 26, 28]`. Each short-Weierstrass curve $E: y^2 = x^3 + A x + B \pmod p$ satisfies:
- $p$ prime (`p >= 2^{b-1}`), non-singular discriminant $4A^3 + 27B^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$,
- Exact prime order $N = \#E(\mathbb{F}_p) \ne p$ certified by Hasse-interval BSGS + deterministic Miller–Rabin primality + generator verification $[N]G = \mathcal{O}$ with $G \ne \mathcal{O}$ (unique in the Hasse interval since $2N > p + 1 + 2\sqrt{p}$ for all $p \ge 37$).

### 2.2 Partial-Domain $\delta$-Oracle Suite (`256` Worst-Case Targets + `128` Sub-$\rho$ Amplification Targets)
- **Fixed-Density Suite (`256` Targets):** `8` curves $\times$ `4` densities $\delta \in \{0.25, 0.125, 0.0625, 0.03125\}$ $\times$ `2` oracle domains $\times$ `4` target classes (`k = 1`, `k = N - 1`, `k = floor(N/2)`, `random_cold`):
  1. `scalar_interval`: sealed oracle returns `Some(k')` iff $k' \in [0, \lfloor \delta N \rfloor)$, else `None`.
  2. `coord_x_prefix`: sealed oracle returns `Some(k')` iff $Q_t \ne \mathcal{O}$ and $x(Q_t) < \lfloor \delta p \rfloor$, else `None`.
  - In every query $t = 1, 2, \dots$, the blinding wrapper samples uniform $a_t \in [1, N-1]$ and $b_t \in [0, N-1]$, forms $Q_t = [a_t]Q + [b_t]G$, queries the sealed oracle, and upon `Some(k')` unblinds $k_{\text{rec}} = (k' - b_t) a_t^{-1} \bmod N$ and verifies $[k_{\text{rec}}]G == Q$.
  - Record exact trial counts $T$, empirical mean vs $1/\delta$, geometric Z-score $Z = (\bar{T} - 1/\delta) / (\sqrt{1-\delta}/(\delta\sqrt{M}))$, and OLS slope of $\log(\bar{T})$ vs $\log(\delta)$ (exact theory: `-1.000`).
- **Shrinking-Density Sub-$\rho$ Amplification (`128` Targets):** Across all `8` curves (`16..28b`), `16` worst-case targets per curve, run the same blinding wrapper against a coordinate $\delta_N$-oracle with $\delta_N = N^{-0.25}$ ($x(Q_t) < \lfloor p \cdot N^{-0.25} \rfloor$). Verify `128/128` (`100.0%`) exact `[k_rec]G == Q` recovery and fit OLS log-log slope of mean trials $\bar{T}(N)$ vs $N$ (exact theory: `0.250`, strictly sub-$\rho$ vs `0.500`).

## 3. Panel 2: Easy-Target Coordinate Subset Uniformity Audit (`16` Curves `14..20b`, `8` Classes)

### 3.1 Curve Corpus & `8` Target Classes (`512` Targets Total)
Generated deterministically from `SEEDS.json` (`panel2_curve_gen`) at bit-sizes `[14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 19, 20, 20, 20]`. For each curve, select `4` distinct real points $Q \in E(\mathbb{F}_p) \setminus \{\mathcal{O}, \pm G\}$ strictly by geometric coordinates (no scalar knowledge!) in each of `8` classes:
1. `small_x`: 4 smallest valid $x(Q) \ge 0$ on $E(\mathbb{F}_p)$.
2. `small_y`: 4 smallest valid $y(Q) \ge 1$ on $E(\mathbb{F}_p)$ (found exactly by solving $x^3 + Ax + (B - y^2) \equiv 0 \pmod p$ for $y = 1, 2, \dots$ via Cantor–Zassenhaus).
3. `smooth_x`: 4 deterministically sampled valid points on $E(\mathbb{F}_p)$ whose integer $x(Q) \ge 2$ is $11$-smooth (all prime factors in $\{2, 3, 5, 7, 11\}$).
4. `low_hw_x`: 4 valid points on $E(\mathbb{F}_p)$ of minimum binary Hamming weight $\operatorname{popcount}(x(Q))$.
5. `square_x`: 4 deterministically sampled valid points on $E(\mathbb{F}_p)$ with $x(Q) = t^2$ a perfect integer square in $[1, p)$.
6. `s3_near_G`: 4 valid points on $E(\mathbb{F}_p)$ with $x(Q)$ closest to $x(G)$ ($x(G) \pm 1, x(G) \pm 2, \dots \bmod p$).
7. `small_slope`: 4 valid points on $E(\mathbb{F}_p)$ with globally minimum modular slope $m = y(Q) \cdot x(Q)^{-1} \bmod p \in \{1, 2, \dots\}$ (found exactly by solving $x^3 - m^2 x^2 + Ax + B \equiv 0 \pmod p$).
8. `uniform_cold`: 4 uniformly random cold points $Q = [k]G$.

### 3.2 Dual Benchmark Suite (`W = 16` `<-1>`-Quotient Pollard $\rho$ + Exact `m = 2` Semaev Relations)
- **`W = 16` `<-1>`-Quotient Pollard $\rho$ (`512/512` Verified Solves):** Run canonical negation-quotient $W = 16$ adding walk on $E(\mathbb{F}_p)/\langle -1 \rangle$ (with canonical representative $\min(y, p-y)$, deterministic 2-cycle doubling escape, and exact first-collision detection with honest step accounting on any rare degenerate collision). Verify `512/512` (`100.0%`) `[k_rec]G == Q`. Compute normalized step ratio $s_i = \text{steps}_i / \sqrt{\pi N / 4}$, per-class mean relative to the uniform baseline / grand mean, and per-class Z-scores.
- **Exact `m = 2` Semaev Relation Hit-Rate (`512` Targets):** Define factor base $B_x = \{ P \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\} : x(P) < B \}$ with $B = \lfloor 5 \sqrt{p} \rfloor$. For every target $Q$, exhaustively count exact unordered factor-base pairs $\{P_1, P_2\} \subset B_x$ with $P_1 + P_2 = Q$, cross-verifying $S_3(x(P_1), x(P_2), x(Q)) \equiv 0 \pmod p$ on every hit, and compare against the exact uniform null expectation $\mu_{\text{exact}} = |B_x|^2 / (2(N - 1))$ across all `8` classes.

## 4. Panel 3: Live Schnorr Special-Soundness Extraction vs `HVZK` Indistinguishability (`16..32b`)

### 4.1 Control 3A: Live `2`-Transcript Special-Soundness `O(1)` Extraction (`24` Curves `16..32b`, `240/240` Verified)
Across `24` prime-order curves spanning `16..32b`, run `10` targets per curve (`240` targets total): produce two valid forked transcripts $(R, c_1, z_1)$ and $(R, c_2, z_2)$ sharing $R = [r]G$ with $c_1 \ne c_2$, verify both pass $[z_i]G == R + [c_i]Q$, extract $k_{\text{rec}} = (z_1 - z_2)(c_1 - c_2)^{-1} \bmod N$ in `O(1)` (`1` modular inverse + `2` field ops), verify `240/240` (`100.0%`) `[k_rec]G == Q`, and compare against live verified cold `W = 16` `<-1>`-quotient Pollard $\rho$ (`4` solves/curve = `96/96` verified solves across `16..32b`, measuring exact speedup at `32b`).

### 4.2 Panel 3B: Exact `HVZK` Transcript Indistinguishability (`48,000` Real vs `48,000` Simulated)
Across the same `24` curves (`2,000` real + `2,000` simulated transcripts per curve = `48,000` real vs `48,000` simulated):
- **Real Prover:** Uniform $r \in \mathbb{Z}_N^*$, uniform $c \in \mathbb{Z}_N$, $R = [r]G$, $z = (r + c k) \bmod N$.
- **Zero-Knowledge Simulator (Zero Knowledge of `k`):** Given ONLY `(E, G, Q)`, sample uniform $c, z \in \mathbb{Z}_N$, set $R_{\text{sim}} = [z]G - [c]Q$ (resampling the $1/N$ event $R_{\text{sim}} = \mathcal{O}$ to match $r \in \mathbb{Z}_N^*$).
- Verify `48,000/48,000` real and `48,000/48,000` simulated transcripts satisfy `[z]G == R + [c]Q`.
- Compute two-sample Welch Z-scores and exact Mann–Whitney AUC across `7` distinguisher statistics:
  1. `x(R)/p` normalized mean,
  2. `(x(R)/p - 0.5)^2` normalized variance,
  3. `x(R) mod 2` LSB parity,
  4. `1[x(R) >= p/2]` MSB indicator,
  5. `(x(R) / p)` Legendre symbol,
  6. `z / N` normalized response uniformity,
  7. `(x(R)/p - 0.5) * (z/N - 0.5)` commitment-response correlation.

## 5. Zero-Dependency Core Lean 4 Formalization

- File: `lean/RandomSelfReducibilitySchnorrHvzk.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `0 native_decide`.

## 6. Invalidating & Censoring Conditions
- Any Panel 1 recovery failing `[k_rec]G == Q` (either in the `256` fixed-$\delta$ runs or `128` $\delta_N = N^{-0.25}$ runs) invalidates Panel 1.
- Any Panel 2 Pollard $\rho$ solve failing `[k_rec]G == Q` or any Semaev hit failing $S_3(x(P_1), x(P_2), x(Q)) \equiv 0 \pmod p$ invalidates Panel 2.
- Any Panel 3A extraction or Pollard $\rho$ solve failing `[k_rec]G == Q`, or any Panel 3B real/simulated transcript failing `[z]G == R + [c]Q`, invalidates Panel 3.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates the Lean 4 formalization.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
