# Protocol: Matched Strong Koblitz Rho Reference, `W = 32 -> 1024` Batched Step Pricing, Polynomial vs ONB-II Canonicalisation, and Live `ECC2K-130` (`n = 131`) Signed-Frobenius Walk Audit (`BIN-KOBLITZ-RHO-REFERENCE-131-20261225`)

- **Lead / Program Ref:** Directly resolves & closes `LEAD-ICB-koblitz-rho-reference`
- **Experiment ID:** `EXP-BKRR-001`
- **Wave:** Antigravity Wave 62B (2026-12-25)
- **Frozen Seed Manifest:** `SEEDS.json` (immutable after Commit 1)
- **Scope:** Binary Koblitz curves $E_0(\mathbb{F}_{2^n}): y^2 + xy = x^3 + 1$ for $n \in \{23, 29, 37, 43\}$ (Table A matched reference ladder) and `ECC2K-130` ($n = 131$, polynomial basis $\mathbb{F}_2[z]/(z^{131} + z^{13} + z^2 + z + 1)$ and Type-2 Optimal Normal Basis `ONB-II` with $2n + 1 = 263$), plus prime-field $E(\mathbb{F}_p)$ canonical step-pricing parity audit across $b \in \{24, 28, 32, 36\}$.

## 1. Scientific Objective & Research Questions

Directly execute the `next_action` of `LEAD-ICB-koblitz-rho-reference`: run the strong Koblitz rho fixture (equivariant $\langle -1, \tau \rangle$ signed-Frobenius walk) and plain `ParallelRho` on identical seeded Table A Koblitz targets in the same process, price the stronger reference at the canonical batched step (`W = 32` vs `W = 64` vs `W = 1024` Montgomery batching matching IC's `1,024`-lane batched inversion unit), measure Type-2 Optimal Normal Basis (`ONB-II`) vs polynomial-basis signed-Frobenius canonicalisation speedup on `ECC2K-130`, execute and replay-verify a live `131`-bit `ECC2K-130` signed-Frobenius walk, confirm prime-field $E(\mathbb{F}_p)$ batch-pricing parity, and certify the governing algebraic laws in zero-dependency core Lean 4 (`v4.34.1`) `[pcc:unverified]`.

1. **Q1 (Matched Table A Koblitz Rho Reference & `W = 32 -> 1024` Pricing):** On identical seeded targets of $E_0(\mathbb{F}_{2^n})$ ($n \in \{23, 29, 37, 43\}$, `32` targets/size, `512` live solves), does the $\langle -1, \tau \rangle$-equivariant signed-Frobenius walk achieve the exact $\sqrt{2n}$ step reduction relative to unquotiented `plain_parallel_rho` (`~6.8x..9.3x`), and how much does matching IC's `W = 1024` Montgomery batching cut the canonical step price (`fmul/step`) relative to `W = 32` (`10..11 fmul/step -> ~5.17..5.50 fmul/step`)? `[pcc:unverified]`
2. **Q2 (`ECC2K-130` Dual-Basis Isomorphism, `ONB-II` Canonicalisation Speedup, & Live `131`-Bit Walk):** On `ECC2K-130` ($E_0(\mathbb{F}_{2^{131}})$), does Type-2 Optimal Normal Basis (`ONB-II`, $2n + 1 = 263$, bit-rotation squaring `x^2 = rotl_131(x)`) yield an exact ring/curve isomorphism $\Phi: \text{Poly131} \leftrightarrow \text{ONB131}$, accelerate exact signed-Frobenius canonicalisation by `>= 3x..10x`, and support a live `>= 200,000`-step `W = 64` / `W = 1024` signed-Frobenius walk with `100.0%` on-curve, equivariance, and independent DP-trail replay verification? `[pcc:unverified]`
3. **Q3 (Prime-Field $E(\mathbb{F}_p)$ Batch-Pricing Parity):** On `8` prime-order ordinary curves $E(\mathbb{F}_p)$ (`24..36b`, `256` live solves across `W in {16, 32, 64, 1024}`), does the identical `W = 32 -> 1024` Montgomery batching discipline preserve `100.0%` exact `step_count` invariance while lowering `fmul/step` cleanly along $6 + (I_p - 3)/W \to \sim 6$ `fmul/step` and leaving $\Omega(\sqrt{N})$ strictly unchanged? `[pcc:unverified]`
4. **Q4 (Constructive Core Lean 4 Certification):** Can the Montgomery batch-inversion cost identity $C_{\text{bin}}(W) = 5 + (I - 3)/W$ / $C_p(W) = 6 + (I - 3)/W$, exact $2n$-element $\langle -1, \tau \rangle$ orbit size & $\sqrt{2n}$ birthday factor, ONB-II cyclic-rotation Frobenius automorphism soundness, and reference-strengthening IC-to-rho gap monotonicity be proved constructively in zero-dep core Lean 4 (`v4.34.1`) with `>= 55` theorems and `0 sorry`? `[pcc:unverified]`

## 2. Experimental Design

### Panel 1: Same-Process Matched Table A Koblitz Reference (`E_0(F_{2^n})`, `n in {23, 29, 37, 43}`)
- **Curves:** $E_0(\mathbb{F}_{2^n}): y^2 + xy = x^3 + 1$ for $n \in \{23, 29, 37, 43\}$ with irreducible polynomials frozen in `SEEDS.json`, cofactor $h = 4$, cyclic odd-order subgroup $\langle G \rangle$ of order $N = \#E_0(\mathbb{F}_{2^n})/4$, verified at startup for irreducibility, curve membership, exact order $[N]G = \mathcal{O}$, $\gcd(2n, N) = 1$, and exact Frobenius eigenvalue $\tau(G) = [\lambda]G$ with $\lambda^n \equiv 1 \pmod N$.
- **Matched Targets:** `32` pseudorandom seeded targets $Q_t = [k_t]G$ ($k_t \in [1, N-1]$) per field degree $n$ (`128` targets total).
- **4 Matched Arms in the Same Process (`512` Live Verified Solves):**
  1. `plain_parallel_rho`: unquotiented $r = 32$-adding walk, $W = 32$ lanes, Montgomery batch width $W = 32$. Theoretical floor: $\sqrt{\pi N / 2}$.
  2. `negation_only_rho`: $\langle -1 \rangle$-quotient $r = 32$-adding walk with deterministic cycle escape, $W = 32$ lanes, Montgomery batch width $W = 32$. Theoretical floor: $\sqrt{\pi N / 4}$ ($\sqrt{2}$ step reduction).
  3. `signed_frob_strong_rho_w32`: $\langle -1, \tau \rangle$-equivariant signed-Frobenius $r = 32$-adding walk $f_{\text{eq}}(P) = P + s(P)\,\tau^{-j^*(P)}(M_{h(\text{canon}(P))})$ with orbit-invariant DP predicate and deterministic equivariant cycle escape, $W = 32$ lanes, Montgomery batch width $W = 32$. Theoretical floor: $\sqrt{\pi N / (4n)}$ ($\sqrt{2n}$ step reduction).
  4. `signed_frob_strong_rho_w1024`: identical $\langle -1, \tau \rangle$-equivariant signed-Frobenius walk executed with live $W = 1024$ Montgomery batching (`32` targets $\times$ `32` lanes sharing a single live `1024`-lane Montgomery batch inverter, with finished lanes refilled by shadow verification lanes so every batch executes a full `W = 1024` inversion), preserving exact step parity with Arm 3 while amortizing inversion across `1024` lanes.
- **Step-Pricing Ladder (`W in {32, 64, 1024}`):** Dedicated single-threaded steady-state microbenchmark (`131,072` EC steps per `(n, W)` cell) measuring exact instrumented `raw_fmul/step`, `raw_fsqr/step`, `raw_finv/step`, canonical `fmul_eq/step` under EEA/Fermat inversion (`I_bin = 180`: $5 + 177/W \in \{10.531, 7.766, 5.173\}$), `ops30` (`I_bin = 30`: $5 + 27/W \in \{5.844, 5.422, 5.026\}$), Itoh–Tsujii raw multiplication counts, and live single-threaded `ns/step`.
- **Verification & Controls:**
  - `512 / 512` (`100.0%`) exact `[k_rec]G == Q` verification.
  - `512 / 512` (`100.0%`) independent unbatched DP-trail replay certificates from recorded `trail_origin` points confirming identical canonical DP landing, trail lengths, and discrete-log recovery.
  - **A/A Controls:** (a) `64 / 64` exact-seed replay controls (`n in {29, 37}`) confirming `1.000000` step parity; (b) `16`-block alternating single-threaded A/A timing control confirming `<= 1.0%` wall-time drift.

### Panel 2: `ECC2K-130` (`n = 131`) Dual-Basis Canonicalisation & Live `131`-Bit Signed-Frobenius Walk
- **Curve & Fields:** `ECC2K-130` ($E_0: y^2 + xy = x^3 + 1$ over $\mathbb{F}_{2^{131}}$) implemented in BOTH:
  - **Polynomial basis** $\mathbb{F}_2[z]/(z^{131} + z^{13} + z^2 + z + 1)$, and
  - **Type-2 Optimal Normal Basis (`ONB-II`)** with $p = 2 \cdot 131 + 1 = 263$, normal element $\gamma = \zeta + \zeta^{-1} = \text{0x85425218439633925eb07b25668eee8f}$, exact 1-bit rotation squaring `x^2 = rotl_131(x)`, and exact 65-step shift-XOR multiplication.
- **Isomorphism Audit (`512 / 512`):** Construct explicit $\mathbb{F}_2$-linear basis-change matrices $\Phi: \text{Poly131} \to \text{ONB131}$ and $\Phi^{-1}: \text{ONB131} \to \text{Poly131}$ from $\gamma$, and verify on `512` seeded field/curve inputs: exact round-trip $\Phi^{-1}(\Phi(x)) = x$, exact `+`, `*`, `^2 = rotl_131`, and exact preservation of $y^2 + xy = x^3 + 1$.
- **Canonicalisation Benchmark (`canon_poly131` vs `canon_onb131`):** Alternating `12`-block single-threaded benchmark over `8,192` live curve points comparing exact `130`-squaring polynomial canonicalisation (`canon_poly131`) against exact minimal cyclic-rotation `ONB-II` canonicalisation (`canon_onb131`, verified `100.0%` identical to exhaustive 131-rotation scan on `512/512` elements).
- **Live `131`-Bit Signed-Frobenius Walk (`>= 200,000` Live EC Steps):**
  - Execute live `ECC2K-130` $\langle -1, \tau \rangle$-equivariant walks in `ONB-II` at BOTH **`W = 64`** (`4,096` rounds $\times$ `64` lanes = `262,144` live EC steps) and **`W = 1024`** (`256` rounds $\times$ `1,024` lanes = `262,144` live EC steps) with DP density $2^{-14}$ (`524,288` total live `131`-bit EC steps).
  - Verify `100.0%` on-curve final points (`1,088/1,088`), `100.0%` strict $\langle -1, \tau \rangle$-equivariance on `512/512` test points (`step(tau^j(P)) == tau^j(step(P))` and `step(-P) == -step(P)`), and `100.0%` independent unbatched DP-trail replay certificates (verifying `[a]G + [b]Q == P_DP` and exact trail replay) on every emitted DP.
  - Project full `ECC2K-130` solve cost: $\sqrt{\pi r / (4 \cdot 131)} \approx 2^{60.81}$ steps priced at exact measured `W = 32, 64, 1024` canonical `fmul/step` and live `ns/step`.

### Panel 3: Prime-Field $E(\mathbb{F}_p)$ Canonical Step-Pricing Parity Audit (`24..36b`, `W in {16, 32, 64, 1024}`)
- **Curves:** `8` verified ordinary prime-order $E(\mathbb{F}_p)$ curves (`2` per bit size at `24, 28, 32, 36b`), verified at startup via deterministic Miller-Rabin primality of $p$ and $N$, Hasse bound, $j \notin \{0, 1728\}$, $p \ne N$, and $[N]G = \mathcal{O}$.
- **Matched Batched Walk (`256` Verified Solves):** On each curve, `8` seeded targets $\times$ `128` lanes/target = `1,024` lanes in $\mathbb{F}_p$ run synchronously in lockstep across all four Montgomery batch widths `W in {16, 32, 64, 1024}`.
- **Checks:** `256/256` exact `[k_rec]G == Q`, `64/64` (`100.0%`) exact `step_count` invariance (`0` step diffs across `W`), exact instrumented `fmul/step` convergence along $6 + (I_p - 3)/W \to \sim 6$ (`ops30` and `ops80`), live `ns/step` reduction, and OLS log-log scaling slope verifying $\Omega(\sqrt{N})$ invariance.

### Panel 4: Zero-Dependency Core Lean 4 Formalization (`lean/BinKoblitzRhoReference.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 55` constructive proved theorems, `0 sorry`, standard axioms only, `lake build < 15 s`.
- Covers Montgomery batch-inversion cost identity & strict monotonicity, exact $2n$-element $\langle -1, \tau \rangle$ orbit size & $\sqrt{2n}$ birthday factor, ONB-II cyclic-rotation Frobenius soundness & equivariance, and IC-to-rho reference-strengthening monotonicity.

## 3. Invalidation & Censoring Rules
- Any curve failing startup field/curve/order/eigenvalue verification invalidates the run.
- Any single solve failing `[k_rec]G == Q` or any Panel 1/Panel 2 DP failing independent unbatched replay invalidates the run.
- Any Panel 2 isomorphism (`512/512`), equivariance (`512/512`), or final on-curve (`1,088/1,088`) check failure invalidates the run.
- Any Panel 3 step-count discrepancy across `W in {16, 32, 64, 1024}` invalidates Panel 3.
- Any clean-tree `benchrec` wall time exceeding `20 s` or `commit_dirty: true` invalidates Commit 3.
