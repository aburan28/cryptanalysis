# Protocol: Prime-Field `E(F_p)` Algebraic Proof Complexity (`Nullstellensatz` `d_NS`, `Polynomial Calculus` `d_PC`, & `SoS`/`Sherali–Adams` Relaxations) on Semaev `S_3` Relation Ideals (`PRIME-NULLSTELLENSATZ-PC-SOS-REFUTATION-DEGREE-20261225`)

- **Study ID:** `PRIME-NULLSTELLENSATZ-PC-SOS-REFUTATION-DEGREE-20261225` (`EXP-NPSC-001`)
- **Wave:** Wave 77D (Algebraic Proof Complexity Audit)
- **Branch:** `research/prime-nullstellensatz-pc-sos-refutation-20261225`
- **Base Commit:** `origin/main` (`0f676a3436`)
- **Evidence Hygiene:** Every empirical number, ratio, exponent, count, or finding in this study is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Scientific Question & Mechanism Hypothesis

Index-calculus relation harvesting on an elliptic curve $E$ tests random candidate targets $R = a G + b Q$ for $m = 2$ decomposition $R = \pm P_1 \pm P_2$ ($P_1, P_2 \in B$) via the Semaev summation polynomial $S_3(x_1, x_2, x_R) = 0$. Over a prime field $E(\mathbb{F}_p)$ with factor base $B$ ($|B| \ll \sqrt{p}$), a fraction $1 - |B|^2 / (2p) > 99\%$ of candidate targets have **no** $2$-split in $B$, so the relation ideal
$$I(R, B) = \langle S_3(x_1, x_2, x_R),\; P_B(x_1),\; P_B(x_2) \rangle \subset \mathbb{F}_p[x_1, x_2]$$
(and its symmetric reduction $I_{\mathrm{sym}}(R, B) = \langle S_3^{\mathrm{sym}}(e_1, e_2, x_R),\; U_B(e_1, e_2),\; V_B(e_1, e_2) \rangle \subset \mathbb{F}_p[e_1, e_2]$ where $P_B(t) \equiv U_B(e_1, e_2) t + V_B(e_1, e_2) \pmod{t^2 - e_1 t + e_2}$) is **unsatisfiable**.

Consequently, algebraic relation harvesting is dominated by the cost of **refuting unsatisfiable ideals**. This study audits the exact algebraic proof complexity — **Hilbert Nullstellensatz degree $d_{\mathrm{NS}}$**, **Polynomial Calculus degree $d_{\mathrm{PC}}$**, and **degree-2 Sum-of-Squares (`SoS`) / `Sherali–Adams` pseudo-expectation relaxations** — across live positive controls and cold prime-order $E(\mathbb{F}_p)$ instances:

1. **Why composite-extension $E(\mathbb{F}_{p^3})$ Weil-descent works in $O(1)$ algebraic degree:** Using the $\mathbb{F}_p$-subspace factor base $\mathcal{F} = \{P \in E(\mathbb{F}_{p^3}) : x(P) \in \mathbb{F}_p\}$ avoids any high-degree univariate factor-base polynomial $P_B$. Expanding $S_3^{\mathrm{sym}}(e_1, e_2, x_R) = 0$ over $\mathbb{F}_{p^3} = \mathbb{F}_p[t]/(t^3 - \alpha)$ yields $3$ quadratic equations $f_0, f_1, f_2 \in \mathbb{F}_p[e_1, e_2]$ of degree $\le 2$ independent of $p$, so unsatisfiable targets admit exact constant-degree refutations $d_{\mathrm{NS}} \le 4$ and $d_{\mathrm{PC}} \le 3$ independent of $p$, giving $O(1)$ per-trial work and $O(N^{1/3})$ single-target splitting (`[pcc:unverified]`).
2. **Why prime-field $E(\mathbb{F}_p)$ hits the Refutation-Dominated Harvest Barrier:** Over $\mathbb{F}_p$, there is no non-trivial subfield, so factor-base membership requires $P_B(x) = \prod_{\beta \in B}(x - \beta)$ of degree $|B|$ (or $\deg U_B = \deg V_B = |B| - 1$ symmetrically). Because $S_3$ alone is satisfiable over $\overline{\mathbb{F}}_p$, no Polynomial Calculus derivation of degree $< |B|$ (or $< |B| - 1$ symmetrically) can even access $P_B$, forcing $d_{\mathrm{PC}} = \Omega(|B|)$ and $d_{\mathrm{NS}} = \Omega(|B|)$. The bivariate Macaulay matrix has row dimension $\binom{d_{\mathrm{NS}} + 2}{2} = \Omega(|B|^2)$, so even at the information-theoretic linear-time floor $\Omega(|B|^2)$ per trial, multiplying by expected trials $T = N / (2 |B|^2)$ cancels $|B|^2$ completely and forces $\Omega(N) \gg \sqrt{N}$ total work, while actual Macaulay elimination scales as $\Omega(N |B|^{2..4})$ (`[pcc:unverified]`).
3. **Why low-degree `SoS` / `Sherali–Adams` relaxations fail on cold bit-encoded `[k]G = Q`:** While planted linear modular equations ($x \equiv k g \pmod p$) and $2$-bit / $3$-bit constrained ECDLP are solved with `100%` exact recovery by low-degree LP/SoS relaxations, cold $12b..18b$ prime-order `[k]G = Q` coordinate energies concentrate exponentially in high-degree Walsh modes ($W_{\le 2} / W_{\text{total}} = O(b^2 / 2^b)$), leaving degree-2 SoS pseudo-marginals indistinguishable from uniform $0.500$ (`[pcc:unverified]`).

---

## 2. Exact Algorithms & Zero-Dependency Implementation (`native/`)

Implemented in a standalone zero-dependency Rust crate (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` with `0` warnings, `cargo test --release < 2 s`):

1. **Exact Macaulay Nullstellensatz Refutation Oracle (`d_NS`):**
   - Given $F = \{f_1, \dots, f_k\} \subset \mathbb{F}_p[x_1, \dots, x_m]$ and total-degree bound $d$, builds the exact Macaulay matrix $M_d$ whose columns are all $m_j \cdot f_i$ with $\deg(m_j) \le d - \deg(f_i)$ and whose rows are all monomials of total degree $\le d$.
   - Solves $M_d c = e_1$ via exact Gaussian elimination over $\mathbb{F}_p$ (counting every exact field multiplication `fmul`).
   - Searches for the exact minimum $d_{\mathrm{NS}}$ such that $M_{d_{\mathrm{NS}}} c = e_1$ is solvable while $M_{d_{\mathrm{NS}} - 1} c = e_1$ has no solution.
   - **100% Independent Certificate Verification:** Reconstructs explicit polynomials $a_1, \dots, a_k \in \mathbb{F}_p[x_1, \dots, x_m]$, verifies $\max_i \deg(a_i f_i) \le d_{\mathrm{NS}}$, expands $\sum_{i=1}^k a_i f_i$ via exact multivariate polynomial multiplication, and asserts equality to the constant polynomial `1` identically!
2. **Exact Bounded-Degree Polynomial Calculus Closure Engine (`d_PC`):**
   - Orders monomials of degree $\le d$ in **degree-descending** order (highest total degree eliminated first), guaranteeing by the Clegg–Edmonds–Impagliazzo invariant that $V_{\le d - 1}$ is spanned exactly by echelon basis polynomials of degree $< d$.
   - Closes $V$ under $\mathbb{F}_p$-linear combinations and $g \mapsto x_j g$ for every basis vector $g$ with $\deg(g) < d$.
   - Records an explicit derivation trace (`Axiom`, `MulVar`, `LinComb`) and independently **replays and verifies** every step (checking every intermediate polynomial has degree $\le d$ and the final polynomial is identically `1`), certifying both exact minimality (`d_PC - 1` fails) and `d_PC <= d_NS`!
3. **Exact `Sherali–Adams` / Degree-2 `SoS` Spectrahedron Solver:**
   - Planted linear modular constraints ($x \equiv k g \pmod p$): exact degree-1 LP / box-constrained binary recovery.
   - Planted $2$-bit and $3$-bit constrained ECDLP: exact multilinear indicator / energy SoS relaxation over $\{0, 1\}^b$ ($b \in \{2, 3\}$).
   - Cold $12b..18b$ prime-order $E(\mathbb{F}_p)$ bit-encoded `[k]G = Q`: exact incremental group table + exact Fast Walsh–Hadamard Transform (FWHT) extracting exact degree-0, degree-1, and degree-2 Walsh projections $C_Q^{(2)}$ of the coordinate energy, followed by projected-gradient optimization over the $(b+1) \times (b+1)$ spectrahedron $\{M \succeq 0 : \mathrm{diag}(M) = 1\}$ using zero-dependency Jacobi eigendecomposition, plus uniform degree-2 pseudo-expectation consistency audit.

---

## 3. Experimental Panels & Frozen Parameters (`SEEDS.json`)

All random seeds, bit-widths, and sample counts are frozen in `SEEDS.json` (`splitmix64-v1`, master seed `202612257704`):

- **Panel 1 — Live Positive Control A (Exact `d_NS` & `d_PC` Verification):**
  - **1A (Unsatisfiable Linear/Affine Systems):** `12` unsatisfiable linear systems across $m \in \{2, 3, 4\}$ variables and primes $p \in \{101, 257, 1009, 65521\}$. Verify `100%` `d_NS = d_PC = 1` and exact $\sum a_i f_i == 1$.
  - **1B (Unsatisfiable Boolean Pigeonhole Principle `PHP_n^{n+1}`, $n = 2, 3, 4$):** Functional Boolean `PHP_n^{n+1}` ($m = n(n+1) \in \{6, 12, 20\}$ variables over $p = 1009$). Compute exact $d_{\mathrm{NS}}$ and $d_{\mathrm{PC}}$, verify Razborov's lower bound $d_{\mathrm{PC}} \ge \lceil n/2 \rceil + 1$ and $d_{\mathrm{NS}} = n + 1$, lift to the full unreduced polynomial ring $\mathbb{F}_p[x_{0,0}, \dots, x_{n,n-1}]$, and verify `100%` exact $\sum a_i f_i == 1$ identically!
  - **1C (Unsatisfiable Composite-Extension `F_{p^3}` Weil-Descent `S_3` Ideals):** `24` unsatisfiable targets across `6` prime bases $p \in \{19, 31, 37, 43, 61, 67\}$ ($E(\mathbb{F}_{p^3})$ curves with $A, B_E \in \mathbb{F}_{p^3} \setminus \mathbb{F}_p$), testing BOTH the $3$-equation $2$-variable symmetric ideal $\langle f_0, f_1, f_2 \rangle \subset \mathbb{F}_p[e_1, e_2]$ AND the $3$-variable lifted ideal $\langle f_0, f_1, f_2, w - (e_1^2 - 4 e_2) \rangle$ / $(e_1, e_2, w)$ system. Verify `100%` exact $\sum a_i f_i == 1$, constant $d_{\mathrm{NS}} \le 4$ and $d_{\mathrm{PC}} \le 3$ independent of $p$ (`OLS slope = 0.000`).
- **Panel 2 — Live Positive Control B (`Sherali–Adams` / `SoS` Relaxations):**
  - **2A (Planted Linear Modular & `2`-bit / `3`-bit Constrained ECDLP):** `32` planted linear modular instances (`12b..18b`) + `32` planted `2`-bit constrained ECDLP + `32` planted `3`-bit constrained ECDLP. Verify `100%` exact `O(1)` bit and scalar recovery.
  - **2B (Cold `12b..18b` Prime-Order `E(F_p)` Bit-Encoded `[k]G = Q`):** `32` cold prime-order curves (`8` each at `12b, 14b, 16b, 18b`). Measure exact degree-2 Walsh energy ratio $W_{\le 2} / W_{\text{total}}$, uniform degree-2 pseudo-expectation validity, spectrahedron-optimal pseudo-marginals $\tilde{\mathbb{E}}[k_i]$, bit rounding accuracy, Z-score against $50\%$ random guessing, and exact $k^*$ recovery rate.
- **Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (`|B| = 3..12`, `32` Curves `12b..20b`):**
  - `32` cold non-anomalous prime-order $E(\mathbb{F}_p)$ curves across `12b..20b`.
  - For all `10` factor-base sizes $|B| \in \{3, 4, 5, 6, 7, 8, 9, 10, 11, 12\}$ (`320` instances), measure the empirical non-splitting rate on random targets (`200` targets per `(curve, |B|)`), then on an unsatisfiable target $Q$ compute exact `d_NS` & `d_PC` for BOTH direct $(x_1, x_2)$ ideal $I(Q, B)$ and symmetric $(e_1, e_2)$ ideal $I_{\mathrm{sym}}(Q, B)$ (`640` exact NS certificates + `640` exact PC derivations verified `100%`!).
  - Compute exact OLS slopes of `d_NS(|B|)`, `d_PC(|B|)`, Macaulay matrix dimension, and `fmul` vs $|B|$.
- **Panel 4 — End-to-End Live ECDLP Benchmarks (`12b..18b`, `100%` Verified `[k_rec]G == Q`):**
  - `16` cold prime-order $E(\mathbb{F}_p)$ curves (`4` each at `12b, 14b, 16b, 18b`) comparing:
    1. `pollard_rho_w16`: matched cold `<-1>`-rho ($W = 16$, `4` targets/curve = `64` solves),
    2. `direct_s3_eval_fp_ic`: cold known-scalar factor-base $B$ ($|B| \in \{5, 7, 9, 11\}$), direct $S_3$ evaluation per trial,
    3. `ns_refute_s3_fp_ic`: exact same cold factor base $B$, using our exact symmetric Macaulay Nullstellensatz refuter per trial (`100%` verified certificates on every non-splitting trial!),
  - Matched `12` composite-extension $E(\mathbb{F}_{p^3})$ curves (`3` each at `12b, 14b, 16b, 18b`, $p \in \{19, 31, 43, 67\}$) running `ns_weil_descent_fp3_control` with exact $d_{\mathrm{NS}} \le 4$ Macaulay per trial: measuring BOTH single-target $S_3$ descent (`O(N^{1/3})` sub-rho!) AND full cold `[k_rec]G == Q` ECDLP via exact Weil-descent relation collection + modular linear algebra (`100%` verified `[k_rec]G == Q`!).
- **Panel 5 — Zero-Dependency Core Lean 4 `v4.34.1` Formalization (`lean/NullstellensatzPcSosRefutation.lean`):**
  - `>= 80` constructive `0-sorry` theorems (`propext`, `Quot.sound`, `Classical.choice` at most; zero `native_decide`, zero external dependencies, `lake build < 15 s`).

---

## 4. Invalidation & Stopping Rules

- Any certificate failing exact polynomial equality $\sum a_i f_i == 1$ invalidates the run.
- Any PC derivation trace failing step-by-step degree $\le d_{\mathrm{PC}}$ replay or violating $d_{\mathrm{PC}} \le d_{\mathrm{NS}}$ invalidates the run.
- Any ECDLP solve failing `[k_rec]G == Q` invalidates the run.
- Any `sorry`, custom `axiom`, or `native_decide` in Lean 4 invalidates Panel 5.
- Any wall-clock execution exceeding budget is recorded as censored and never silently dropped.
