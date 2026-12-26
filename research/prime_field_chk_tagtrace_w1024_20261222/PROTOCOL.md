# Protocol: CHK-TAGTRACE-W1024-SWEEP-20261222

- **Experiment Tag:** `CHK-TAGTRACE-W1024-SWEEP-20261222`
- **Schema ID:** `EXP-CHK-TAGTRACE-W1024-001` (`crypto.experiment/v1`)
- **Date Frozen:** `2026-12-22`
- **Branch:** `research/prime-chk-tagtrace-w1024-20261222`
- **Directory:** `research/prime_field_chk_tagtrace_w1024_20261222/`
- **Target Atlas Lead:** `LEAD-RHO-cheaper-step-primitives` (*"Cheaper step primitives never measured here: tag tracing on EC, point-halving steps on binary curves"*, `KR-RHO-38be82`, `KN-LIT-6767`)

## 1. Scientific Question & Mechanism Under Test

Open generic-rho atlas lead **`LEAD-RHO-cheaper-step-primitives`** (`disposition: open_unexamined`) proposes porting **Cheon–Hong–Kim (CHK) tag tracing** (`KN-LIT-6767`, Asiacrypt 2008) from multiplicative finite-field Pollard rho in $\mathbb{F}_p^*$ to prime-field elliptic-curve Pollard rho on $E(\mathbb{F}_p)$, paired against a plain Montgomery-batched affine $r$-adding walk across **`W in {8, 32, 128, 512, 1024}` walks per inversion**, together with end-to-end `steps / collision` and blind ECDLP recovery with Distinguished-Point (DP) replay on `20, 22, 24`-bit prime-order curves.

Two distinct candidate realizations of "CHK tag tracing / precomputed multi-step jump tables on $E(\mathbb{F}_p)$" must be separated and tested head-to-head:

1. **True CHK MSB Interval Tag Tracing (`chk_msb_tag_trace`):**
   - In multiplicative $\mathbb{F}_p^*$ ($X \mapsto X \cdot M_j \bmod p$ with small sieved multipliers $1 < M_j \le B_{\text{mul}} \ll 2^b$ and $k = 4$-bit MSB partition tag $j = \operatorname{tag}_4(X) \in \{0, \dots, 15\}$), knowing only the **top $b$ MSBs** $u \in \{0, \dots, 2^b - 1\}$ of $X$ restricts the unreduced integer product $X \cdot M_j$ to a narrow contiguous interval $[L_{u,j}, U_{u,j}]$ of width $< 2^{L - b} B_{\text{mul}}$. Whenever $\lfloor L_{u,j} / p \rfloor = \lfloor U_{u,j} / p \rfloor$, $\operatorname{tag}_4(L_{u,j} \bmod p) = \operatorname{tag}_4(U_{u,j} \bmod p) = j_2$, and $L_{u,j} \bmod p$ lies outside the MSB Distinguished-Point window, an $O(1)$ lookup in a $2^b$-entry table uniquely certifies $j_2$ and skips the intermediate full $\mathbb{F}_p$ multiplication via $X \mapsto X \cdot (M_{j_1} M_{j_2} \bmod p) \bmod p$ (`tag_hit`), reproducing the **exact** 1-step trajectory and DP set at $\approx 1 - O(r B_{\text{mul}} / 2^b)$ skip rate.
   - **Algebraic Obstruction on $E(\mathbb{F}_p)$:** Affine curve addition
     $$x(P + S_j) \equiv \left(\frac{y_P - y_{S_j}}{x_P - x_{S_j}}\right)^2 - x_P - x_{S_j} \pmod p$$
     evaluates a modular inversion $(x_P - x_{S_j})^{-1} \bmod p$ composed with the $2$-to-$1$ algebraic branch $y_P = \pm \sqrt{x_P^3 + a x_P + b} \bmod p$. Even at a single fixed $x_P$ ($P_\pm = (x_P, \pm y_P)$), $x(P_+ + S_j) - x(P_- + S_j) \equiv -4 y_P y_{S_j} / (x_P - x_{S_j})^2 \not\equiv 0 \pmod p$; across any $b$-bit MSB interval of width $2^{L - b} \gg 1$, $(x_P - x_{S_j})^{-1} \bmod p$ scrambles across all $r = 16$ tag sectors, driving the sound `unambiguous_skip_rate` to `0%`.

2. **Deterministic Precomputed $\ell$-Step Macro-Jump Tables (`macro_r2_table_walk`, `macro_r3_table_walk`):**
   - To bypass predicting $\operatorname{tag}_4(x(P + S_{j_1}))$, one can define $(j_1, j_2)$ (or $(j_1, j_2, j_3)$) directly from `8` (or `12`) bits of $x(P)$ and add a precomputed $\ell$-step sum $T_{j_1, j_2} = S_{j_1} + S_{j_2}$ ($r^2 = 256$ affine points) or $T_{j_1, j_2, j_3} = S_{j_1} + S_{j_2} + S_{j_3}$ ($r^3 = 4096$ affine points) in **1 EC addition**.
   - **Birthday-Density & Cache-Footprint Obstruction:** Advancing scalar offsets by $a_{j_1} + a_{j_2}$ without computing or recording the intermediate point $P + S_{j_1}$ visits **only `1` collision-eligible group state per EC addition** (`T` visited states test $\binom{T}{2}$ pairs, NOT $\binom{\ell T}{2}$ pairs). Thus collision density per nominal base step drops by $1 / \ell$, `EC_adds / solve` remains $\approx 1.00\times$ (up to Teske's $O(1/r)$ finite-partition factor, offset in cold ECDLP solves by building $r^\ell$ mixed $(G, Q)$ table entries), while random gathers across $256\text{..}4096$ affine points ($16\text{..}256\text{ KiB}$ at 256 bits) degrade L1d/L2 cache locality and raise `ns / step`.

## 2. Frozen Experimental Panels, Matrix & Curve Gates

All randomness derives deterministically from frozen 64-bit `SplitMix64` seeds in `SEEDS.json` across two independent replication streams (`Stream A`, `Stream A'`). Zero real or third-party keys are touched; all points and targets are synthetic public benchmark draws.

### Panel 1 — 256-Bit `secp256k1` `F_p` Per-Step Timing Sweep (`W in {8, 32, 128, 512, 1024}`)
- **Field & Curve:** 256-bit `secp256k1` prime $p = 2^{256} - 2^{32} - 977$, $E : y^2 = x^3 + 7$, base $r = 16$ (`k = 4`-bit MSB tag `(x.limb[3] >> 60) & 0xF`), MSB DP predicate `(x.limb[3] >> 54) == 0` ($2^{-10}$ density).
- **Batch Widths:** `W in {8, 32, 128, 512, 1024}` concurrent walkers sharing 1 Montgomery batch inversion (`3(W - 1)` multiplications + `1` Fermat addition-chain inversion per batch).
- **Arms (`5` arms per `(stream, W)` cell, interleaved across `7` rounds $\times$ `65,536` steps/round):**
  1. `plain_batched_affine`: `r = 16` (`1 KiB` step table), `1` visited state per EC addition.
  2. `plain_batched_affine_aa`: Independent `A/A` duplicate baseline control verifying timing-harness neutrality.
  3. `chk_msb_tag_trace`: `b = 12`-bit MSB prefix (`4096`-entry CHK interval table) + `r^2 = 256` jump table $T_{j_1, j_2}$; executes 2-step jump on certified `tag_hit`, 1-step fallback on `tag_miss`; records `useful_steps = ec_adds + tag_hits`.
  4. `macro_r2_table_walk`: `r^2 = 256` (`16 KiB`) 2-step macro table indexed by top `8` MSB bits of $x(P)$; `1` visited collision-eligible state (`2` nominal scalar steps) per EC addition.
  5. `macro_r3_table_walk`: `r^3 = 4096` (`256 KiB`) 3-step macro table indexed by top `12` MSB bits of $x(P)$; `1` visited collision-eligible state (`3` nominal scalar steps) per EC addition.

### Panel 2 — Planted $\mathbb{F}_p^*$ Multiplicative CHK Control vs $E(\mathbb{F}_p)$ Omniscient Range Oracle
1. **256-Bit $\mathbb{F}_p^*$ CHK Step Control (`p = secp256k1` prime):** $r = 16$ small CHK multipliers $M_j = 3 + 2j \in \{3, 5, \dots, 33\}$, MSB DP `(X.limb[3] >> 56) == 0` ($2^{-8}$), prefix widths $b \in \{10, 12, 14, 16\}$ (`1024..65536` entries). Measures exact `unambiguous_skip_rate`, wall `ns / useful_step` vs plain 1-step 256-bit $\mathbb{F}_p^*$ walk over `262,144` steps per stream, and checks **100% bit-exact trajectory + DP parity** against the 1-step $\mathbb{F}_p^*$ walk.
2. **End-to-End `20, 22, 24`-Bit Safe-Prime $\mathbb{F}_p^*$ Blind DLP Control:** For `Stream A` and `Stream A'` at $B \in \{20, 22, 24\}$ bits, draws safe primes $p = 2q + 1$ ($q$ prime, $2^{B-2} \le q < 2^{B-1}$), generator $g$ of order $q$, and `32` blind targets $h_t = g^{x_t} \bmod p$ per cell (`192` blind $\mathbb{F}_p^*$ DLP solves). Sieves $r = 16$ genuine mixed CHK multipliers $M_j = g^{\alpha_j} h_t^{\beta_j} \bmod p \in [2, 128]$, builds a $b = 14$ (`16,384`-entry) CHK interval table, solves via DP replay, and compares full modular multiplications and `unambiguous_skip_rate` against plain 1-step $\mathbb{F}_p^*$ rho.
3. **Omniscient Exact Curve-Point Range Oracle Census on `20, 22, 24`-Bit $E(\mathbb{F}_p)$:** Across all `6` prime-order curves from Panel 3 and $b \in \{8, 10, 12, 14\}$ (testing both `b`-bit $x$-only prefixes and `(b-1)`-bit $x$ + `1`-bit $y$-parity prefixes), scans **all $n - 1$ non-identity points** $P \in E(\mathbb{F}_p)^*$ to measure the exact information-theoretic upper bound on unambiguous CHK 2-step skip rate on $E(\mathbb{F}_p)$.

### Panel 3 — End-to-End `20, 22, 24`-Bit Blind ECDLP Recovery with DP Replay (`W in {8, 32, 128, 512, 1024}`)
- **Curve Eligibility (`6` distinct ordinary prime-order curves across `B in {20, 22, 24}` $\times$ `{Stream A, Stream A'}`):**
  1. Prime $p \in [3 \cdot 2^{B-2}, 2^B - 1]$, $E_{a,b} : y^2 \equiv x^3 + a x + b \pmod p$ with $\Delta \not\equiv 0 \pmod p$ and $a, b \not\equiv 0 \pmod p$ ($j(E) \notin \{0, 1728\}$).
  2. Prime group order $n = \#E(\mathbb{F}_p) \in [2^{B-1}, 2^B - 1]$, non-anomalous ($n \neq p$), ordinary ($p + 1 - n \not\equiv 0 \pmod p$).
  3. Cross-stream non-isomorphism: $j(E_A) \not\equiv j(E_{A'}) \pmod p$ at every bit-length $B$.
- **Blind Solve Matrix:** `64` blind targets $Q_t = [x_t]G$ per `(B, stream, W)` cell across $B \in \{20, 22, 24\}$, `{Stream A, Stream A'}`, $W \in \{8, 32, 128, 512, 1024\}$, and `4` EC arms (`plain_batched_affine`, `chk_msb_tag_trace`, `macro_r2_table_walk`, `macro_r3_table_walk`) = **`7,680` cold blind ECDLP solves**, interleaved across arms per target.
- **Cold Table Build & DP Replay:** Each blind solve receives only `(E, n, G, Q_t)`, builds its mixed $(G, Q_t)$ step/CHK table cold (`r = 16`, `r^2 = 256`, or `r^3 = 4096`), steps $W$ Montgomery-batched walkers storing only DP hits `(start_seed, step_len, dp_x)` ($d_{\text{DP}} = 5, 6, 7$ for $B = 20, 22, 24$), deterministically **replays** colliding DP segments from their start seeds to locate the exact first colliding state $P_1 = \pm P_2$ and verify the recorded DP endpoint, recovers $x_{\text{rec}} \bmod n$, and checks `[x_rec]G == Q_t`.

## 3. Pre-Registered Numeric Falsifier, Closure Rule & Invalidation Gates

- **Primary Falsifier (`FALSIFIER-CHK-EC-TAGTRACE-SPEEDUP`):** Triggered (`TRUE`) iff **any** EC tag-tracing or precomputed macro-table arm $A \in \{\text{chk\_msb\_tag\_trace},\, \text{macro\_r2\_table\_walk},\, \text{macro\_r3\_table\_walk}\}$ achieves:
  1. **`< 0.95x`** net `ns` per useful collision-eligible step vs `plain_batched_affine` on 256-bit `F_p` at **any** batch width $W \in \{8, 32, 128, 512, 1024\}$ (where $\text{net\_ns\_ratio}(A, W) = \frac{t_{\text{visited}}(A, W)}{t_{\text{visited}}(\text{plain}, W)} \cdot \frac{\overline{\text{EC\_adds}}_{\text{22..24b}}(A, W)}{\overline{\text{EC\_adds}}_{\text{22..24b}}(\text{plain}, W)}$, replicated `< 0.95x` on both `Stream A` and `Stream A'`), **AND**
  2. **`< 0.95x`** pooled cold blind ECDLP wall `ns / solve` vs `plain_batched_affine` averaged across `22–24` bits at that batch width $W$, with `100%` DP-replayed `[x_rec]G == Q`.
- **Atlas Lead Closure Criterion (`LEAD-RHO-cheaper-step-primitives`):** If positive controls pass, `FALSIFIER-CHK-EC-TAGTRACE-SPEEDUP` is **`FALSE`**, and raw 256-bit `ns` per visited step satisfies `>= 1.00x` of `plain_batched_affine` across `W in {8, 32, 128, 512, 1024}` with matching `~1.00x` walk EC additions per collision (`~2.00x` and `~3.00x` nominal scalar steps for `macro_r2` and `macro_r3`), `tag tracing for elliptic-curve rho` closes as **`closed_obstructed (cost_model)`** for affine batched EC walks.
- **Invalidation Gates (void run if violated):**
  1. 256-bit $\mathbb{F}_p^*$ CHK positive control at $b = 12$ fails `unambiguous_skip_rate > 0.70` or diverges on even 1 step/DP out of `262,144` steps per stream.
  2. End-to-end safe-prime $\mathbb{F}_p^*$ blind DLP control fails `< 100%` of `192` solves or fails `unambiguous_skip_rate > 0.70`.
  3. Any blind ECDLP solve fails DP replay endpoint verification or `[x_rec]G == Q` (`< 7,680 / 7,680`), or Panel 1 `A/A` ratio drifts outside `[0.97, 1.03]`.
  4. Total measurement wall time $\ge 90\text{ s}$, or any `sorry` / non-standard axiom in `lean/ChkTagtraceW1024.lean`.
