# Protocol: LOSSY-DOUBLING-PROPAGATION-24B-20261223

## 1. Objective & Atlas Lead Context (`LEAD-EXO-lossy-object-propagation`)

Close the open/blocked exotic ECDLP lead **`LEAD-EXO-lossy-object-propagation`** (and resolve the unexplained `max z = 16.91` one-step doubling dependence anomaly at `16` bits from the 2026-11-10 lead sweep) across **`16, 18, 20, 22, 24`-bit** ordinary prime-order Weierstrass elliptic curves $E/\mathbb{F}_p : y^2 = x^3 + a x + b$ ($2^{b-1} < p < 2^b < n$, $n = |E(\mathbb{F}_p)|$ prime, $n \ne p$, $j(E) \notin \{0, 1728\}$) `[pcc:unverified]`:

1. **Multi-Step Disjoint Lossy Projection Panel & 16-Bit `z = 16.9` Anomaly Diagnosis (`L in {1, 2, 3, 4, 6}`, `b in {16, 18, 20, 22, 24}`):**
   Evaluate exact `16 x 16`-binned mutual information $I(h_1(P); h_2([2^L]P))$, Pearson $\chi^2$ $z$-scores, point-relabelling permutation null $z$-scores, and transition-operator second singular values $\sigma_2(M_{h_1 \to h_2}^{(L)})$ across all **`6` lossy 4-bit projections** (`6` self-pairs + `30` disjoint pairs = `36` ordered pairs):
   - `x_msb4(P) = floor(16 * x / p)` (non-algebraic rational interval MSB),
   - `x_lsb4(P) = x & 15` (low 4 bits mod 16),
   - `x_plus_y_msb4(P) = floor(16 * ((x + y) mod p) / p)`,
   - `xy_msb4(P) = floor(16 * ((x * y) mod p) / p)`,
   - `dbl_slope_msb4(P) = floor(16 * lambda_dbl / p)` where $\lambda_{\mathrm{dbl}} = (3 x^2 + a)(2 y)^{-1} \bmod p$,
   - `legendre_tuple(P) = (leg(x) << 3) | (leg(y) << 2) | (leg(3x^2 + a) << 1) | leg(2y)` where $\mathrm{leg}(v) = \mathbf{1}[v^{(p-1)/2} \equiv 1 \pmod p]$.
   Diagnose analytically and verify via controlled 4-arm ablation why the 2026-11-10 one-step sweep observed `max z = 16.91` at 16 bits (`9/9` cells `z > 4`), `1/9` cell at 18 bits (`z = 4.73`), and `0/18` cells at 20–22 bits (`z in [-2.1, +2.1]`):
   - **Mechanism A (With-Replacement Canonical-$y$ Birthday Multiplicity & `{±1}` Kummer Quotient vs Row-Shuffle Null):** Sampling $N = 40{,}000$ points with replacement over $M_{\mathrm{eff}} = (n - 1)/2 \approx p/2$ canonical-$y$ / Kummer `{±1}` orbits inflates $\mathbb{E}[2 N \cdot \mathrm{MI}]$ on *any* deterministic map $P \mapsto f(P)$ against an unstructured $N$-row shuffle by $1 + (N - 1)/M_{\mathrm{eff}}$, giving $\mathbb{E}[z_{\mathrm{row}}] \approx \frac{N}{M_{\mathrm{eff}}}\sqrt{\mathrm{df}/2} = \Theta(N / p)$ (`~10..20` at 16b even for a purely random bijection $\pi$, `~2.5..5` at 18b, `< 0.8` at $\ge 20$b) `[pcc:unverified]`.
   - **Mechanism B (Rational Modular Wrap Dispersion vs $\mathbb{Z}/n\mathbb{Z}$ Bounded-Wrap Contraction):** Whereas additive doubling $k \mapsto 2k \bmod n$ on $\mathbb{Z}/n\mathbb{Z}$ wraps at most once mod $n$ at $L = 1$ ($\mathrm{MI} \approx 2.0$ bits, decaying exponentially as $2^{-L}$ across $L = 1 \to 2 \to 3 \to 4 \to 6$), elliptic-curve doubling $x([2]P) = (\lambda_{\mathrm{dbl}}^2 - 2x) \bmod p = \phi_2(x)/\psi_2(x)^2 \bmod p$ combines modular inversion $(2y)^{-1} \bmod p$ (Kloosterman dispersion) with quadratic squaring $\lambda_{\mathrm{dbl}}^2 \in [0, (p-1)^2]$ wrapping up to $p - 2 = \Theta(p)$ times in a single step ($L = 1$), leaving only $O(p^{-1/2})$ stationary-wrap / Weil exponential-sum discrepancy on distinct Kummer-deduplicated curve points and contracting Markov-propagated belief residuals $(M^{(1)})^L$ exponentially as $\sigma_2(M^{(1)})^L$ `[pcc:unverified]`.

2. **Instance-Reading Scalar Trellis Belief Propagation & Pruned Scalar Search (`KN-FIND-7d098b` Public-Relation vs Secret-Scalar Test):**
   Distinguish the trivially public algebraic relation $(P, [2]P)$ on a known point from **instance-reading scalar information** about an unknown $b$-bit secret scalar $k \in [1, 2^b - 1]$ given only public $(G, Q = [k]G)$:
   - Embed the $b$ uniform binary bits $(k_{b-1}, \dots, k_0) \in \{0, 1\}^b$ of $k$ into the exact $b$-step time-homogeneous double-and-add chain anchored at $S_0 = G$:
     $$S_{t+1} = [2] S_t + k_{b-1-t} G \quad (t = 0, \dots, b - 1), \qquad S_b = [2^b] G + Q \quad (\text{public from } G, Q!).$$
   - Run exact forward–backward HMM **trellis belief propagation** over the $16 \times 16$ transition matrices $M_{\mathrm{bit}}[u, v] = \Pr_P[h([2]P + \mathrm{bit}\cdot G) = v \mid h(P) = u]$ ($\mathrm{bit} \in \{0, 1\}$) from $h(S_0)$ to $h(S_b)$, measuring:
     1. posterior bit prediction accuracy and probability bias $\Pr_{\mathrm{BP}}[k_i = \text{true\_bit}_i] - 0.50$ (`z`-score vs uniform `0.50`) across all bit positions $i = 0 \dots b-1$,
     2. cold ECDLP search cost (`ops30 = mul + sqr + 30 * inv` and wall `ns/solve`) of **BP-ranked MITM split search** (`endpoint_bp_mitm_dlp`) vs `O(1)`-memory `W = 16` Montgomery-batched **`cyclefree_pollard_rho`**, and
     3. **planted leaky side-channel hint control** (`planted_sidechannel_bp_dlp`) where the true intermediate 4-bit tags $y_t = \mathrm{x\_msb4}(S_t)$ ($t = 1 \dots b$) ARE provided, proving exact trellis belief pruning (`2 x 1/16 = 1/8 < 1` subcritical branching) recovers `100%` of secret scalars `[k]G == Q` in `< 1 ms` (`~2.3 b` EC ops) when intermediate states leak vs `0.000` bits when only endpoints `(G, Q)` are known `[pcc:unverified]`.

## 2. Canonical Ordinary Prime-Order Curve Ladder (`2^{b-1} < p < 2^b < n`)

All `5` curves satisfy $p \equiv 3 \pmod 4$ prime, $2^{b-1} < p < 2^b < n$ with $n = |E(\mathbb{F}_p)|$ prime ($n \ne p$, ordinary, $j \notin \{0, 1728\}$), so every $b$-bit scalar $k \in [1, 2^b - 1]$ maps injectively to $Q = [k]G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ without modulo-$n$ wrap and every bit $k_i$ ($i = 0 \dots b-1$) has uniform $50.0\%$ prior `[pcc:unverified]`:

| Curve ID | `bits` | Prime `p` (`< 2^b`) | `a` (`p - 3`) | `b` | Prime Order `n` (`> 2^b`) | `j(E)` | Generator `G = (gx, gy)` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `c16` | `16` | `65519` | `65516` | `134` | `65551` | `43095` | `(2, 62715)` |
| `c18` | `18` | `262139` | `262136` | `27` | `262583` | `165590` | `(1, 5)` |
| `c20` | `20` | `1048571` | `1048568` | `197` | `1049479` | `627359` | `(1, 680886)` |
| `c22` | `22` | `4194287` | `4194284` | `22` | `4194823` | `838843` | `(2, 3268611)` |
| `c24` | `24` | `16777199` | `16777196` | `31` | `16782299` | `3786696` | `(2, 5412647)` |

## 3. Experimental Panels (`Stream A` + `Stream A'`, `< 90 s` Total Compute Budget)

- **Panel 1a — Full `6 x 6 = 36` Disjoint & Self Lossy Projection Panel (`b in {16, 18, 20, 22, 24}`, `L in {1, 2, 3, 4, 6}`):**
  - Sample `N = 32,768` distinct Kummer-orbit curve points $P_m = [s_m]G$ ($s_m \in \{1, \dots, (n-1)/2\}$ drawn without replacement via deterministic Fisher–Yates/Feistel permutation) per `(bits, stream)` (`(n-1)/2 >= 32,775 > 32,768` across all `5` curves, eliminating both duplicate-point draws and trivial `{P, -P}` Kummer $x$-duplication).
  - Compute exact chains $P_m \to [2]P_m \to [4]P_m \to [8]P_m \to [16]P_m \to [64]P_m$ and evaluate all `36` projection pairs $(h_i(P), h_j([2^L]P))$ across `L in {1, 2, 3, 4, 6}` and `2` streams (`1,800` contingency tables of `32,768` transitions each), recording `mi_bits`, `chi2`, `df`, `z_chi2`, `z_perm` (`32` random point-relabelling permutations per `(bits, L, stream)`), empirical transition $\sigma_2(M^{(L)})$, and Markov-chain power contraction $\sigma_2((M^{(1)})^L)$.
- **Panel 1b — Controlled 4-Arm Ablation of the 16-Bit `z = 16.9` Anomaly (`N = 40,000`, `b in {16..24}`, plus exact `p = 39119` replay):**
  - Compare at $L = 1$ (`N = 40,000` samples per `(bits, stream)`): (i) `legacy_with_replacement_ec_dbl` (canonical-$y$ sampling with replacement vs row-shuffle null), (ii) `with_replacement_random_bijection_ctrl` (pure random bijection $\pi$ on the identical $M_{\mathrm{eff}}$ domain sampled with replacement vs row-shuffle null), (iii) `kummer_dedup_point_relabel_ec_dbl` (distinct Kummer orbits vs point-relabelling null), and (iv) `zn_bounded_wrap_pos_ctrl` (`msb4(k)` vs `msb4(2^L k mod n)` across $L \in \{1, 2, 3, 4, 6\}$). Also replay the exact `p = 39119` 2026-11-10 seed cell (`top3x`, `N = 40,000`) confirming `z ~ 16.9` with replacement vs `|z| < 2.5` once deduplicated.
- **Panel 2a — Endpoint-Only `(G, Q)` Trellis Belief Propagation Bit-Bias Audit (`b in {16, 18, 20, 22, 24}`):**
  - `256` random secret $b$-bit scalars $k \in [1, 2^b - 1]$ per `(bits, stream)` (`512` pooled scalars/curve = `2,560` scalar trials, `51,200` bit predictions across all bit positions $i = 0 \dots b-1$), evaluating forward–backward trellis BP posteriors from public $(S_0 = G, S_b = [2^b]G + Q)$ for each of the `6` projections and their 6-projection log-opinion pool (` transition matrices M_0, M_1` calibrated on `N_cal = 32,768` curve transitions). Record bit accuracy, posterior probability bias $\mathbb{E}[\Pr_{\mathrm{BP}}[k_i]] - 0.50$, and binomial $z$-score vs `0.5000`.
- **Panel 2b — Cold Blind ECDLP Search Cost (`endpoint_bp_mitm_dlp` vs `cyclefree_pollard_rho` vs `planted_sidechannel_bp_dlp`):**
  - `48` paired blind targets $Q = [k]G$ per `(bits, stream)` (`96` pooled solves/curve $\times$ `5` curves $\times$ `3` arms = `1,440` solves), charging exact `ops30 = mul + sqr + 30 * inv` (`W = 16` Montgomery batch inversion charges `3*(m - 1)` muls + `1` inv; transition matrices `(M_0, M_1)` granted free `0 ops30` to `endpoint_bp_mitm_dlp` so endpoint BP gets maximum possible advantage) and `wall_ns`, requiring `100%` exact `[k_hat]G == Q` verification across all `1,440 / 1,440` solves.

## 4. Correctness Gates & Frozen Numeric Falsifier

- **Exactness Gates:**
  1. `100%` (`1,440 / 1,440`) of Panel 2b blind ECDLP solves across all 3 arms return $\hat{k}$ satisfying $[\hat{k}]G = Q$ (and `100%` of `planted_sidechannel_bp_dlp` solves complete in `< 1 ms` mean wall time).
  2. `zn_bounded_wrap_pos_ctrl` achieves `z > 100` at $L = 1$ and decays monotonically to `|z| < 3.5` by $L = 6$; `legacy_with_replacement_ec_dbl` and `with_replacement_random_bijection_ctrl` both reproduce `z > 10.0` at `16` bits and decay to `|z| < 3.5` at `22–24` bits.
  3. Zero `sorry` and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`) in `lean/LossyDoublingPropagation.lean`.
- **Frozen Numeric Falsifier:**
  **Any of the 6 lossy projections (or 30 disjoint projection pairs) on pooled Kummer-deduplicated curve points achieves point-relabelling `z_perm > 3.5` (or `z_chi2 > 3.5`) at BOTH `22` bits AND `24` bits for multi-step `L >= 4` (`L in {4, 6}`), OR endpoint-only `(G, Q)` trellis belief propagation achieves `> 3.5 sigma` (`z_bp > 3.5`) bit-prediction accuracy above `50.0%` at any of `20, 22, 24` bits (or beats `cyclefree_pollard_rho` in pooled cold `ops30` and `wall_ns` at `20–24` bits).**

## 5. Governance & Freeze Discipline

Strict 3-commit protocol: Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and top `docs/ACTIVE.md` bullet (`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are never edited after Commit 1); Commit 2 implements `#![forbid(unsafe_code)]` zero-dep Rust in `native/` + zero-dep core Lean 4 (`leanprover/lean4:v4.34.1`) in `lean/`; Commit 3 records `results/measurements.json`, closed `tools/benchrec.py` record, Otto audit (`otto audit --reverify` exit `0`), `REPORT.{md,svg,pdf}` (`< 64 KiB`), and `tools/prepush_research_gate.py` (`STATUS: OK`), tagging every empirical number/claim `[pcc:unverified]` and minting zero `PCC-*` IDs.
