# Protocol: Prime-Field `E(F_p)` Galois-Cohomology `m`-Descent (`H^1(F_p, E[m])`), Cubic-Extension `2`-Descent, Etale-Algebra `3`-Descent & Lang's Torsor-Triviality Barrier

- **Study ID:** `PRIME-GALOIS-DESCENT-KUMMER-ANNIHILATION-20261225`
- **Experiment Spec:** `EXP-PGDK-001` (`EXP-PGDK-001.yaml` / `experiment.yaml`)
- **Date Frozen:** `2026-12-25`
- **Branch:** `research/prime-galois-descent-kummer-annihilation-20261225`
- **Seeds File:** `SEEDS.json` (immutable after Commit 1)

## 1. Scientific Question

For an elliptic curve $E/\mathbb{F}_p: y^2 = x^3 + Ax + B$ ($p > 3$ prime), the Kummer exact sequence of Galois cohomology gives:
$$0 \longrightarrow E(\mathbb{F}_p)/m E(\mathbb{F}_p) \xrightarrow{\;\delta_m\;} H^1(\mathbb{F}_p, E[m]) \longrightarrow H^1(\mathbb{F}_p, E)[m] \longrightarrow 0.$$
By **Lang's theorem**, $H^1(\mathbb{F}_p, E) = 0$ for every connected algebraic group over a finite field, so $\delta_m: E(\mathbb{F}_p)/m E(\mathbb{F}_p) \xrightarrow{\sim} H^1(\mathbb{F}_p, E[m])$ is an exact isomorphism. When $m \mid \#E(\mathbb{F}_p)$, $\delta_m$ is a live, $O(1)$-computable group homomorphism recovering $k \bmod m$ from $P$ and $Q = [k]P$ without knowing $\#E(\mathbb{F}_p)$.

When $E(\mathbb{F}_p)$ has **odd prime order $N > 3$** ($\gcd(6, N) = 1$), however, $[m]: E(\mathbb{F}_p) \to E(\mathbb{F}_p)$ is a bijection for every $m \in \{2, 3, 6\}$, so $E(\mathbb{F}_p)/m E(\mathbb{F}_p) = 0$ and $H^1(\mathbb{F}_p, E[m]) = 0$. This study tests four tightly coupled questions end-to-end with zero-dependency exact Rust arithmetic and zero-dependency core Lean 4 (`v4.34.1`) proofs:

1. **Panel 1 (Positive Controls, $2 \mid \#E$ and $3 \mid \#E$):** Do explicit finite-field $2$-descent $\delta_2: E(\mathbb{F}_p) \to \{\pm 1\}^2$ (on $16$ full $2$-torsion curves, $14..22\text{b}$) and explicit tangent-line cubic-residue $3$-descent $\delta_3: E(\mathbb{F}_p) \to \mu_3(\mathbb{F}_p)$ (on $16$ rational-$3$-torsion curves with $p \equiv 1 \pmod 3$, $14..22\text{b}$) satisfy exact `100.0%` group homomorphisms across `>= 4,000` pairs each and exact `100.0%` (`>= 640/640`) $O(1)$ recovery of $k \bmod 2$ and $k \bmod 3$ without knowing $\#E$ `[pcc:unverified]`?
2. **Panel 2 (Prime-Order Annihilation, $N$ Odd Prime, $\gcd(6, N) = 1$):** Across $32$ prime-order curves ($12..20\text{b}$):
   - **2A (Cubic-Field $2$-Descent in $L_2 = \mathbb{F}_p[\theta]/(\theta^3 + A\theta + B) \cong \mathbb{F}_{p^3}$):** Across `16,384` points $P = (x, y)$, does $f(x)$ remain irreducible (`32/32`), does $N_{L_2/\mathbb{F}_p}(x - \theta) == y^2$ (`100.0%`), and does the exact cubic-field quadratic character $\chi_{L_2}(x - \theta) = (x - \theta)^{(p^3 - 1)/2}$ vanish identically (`16,384/16,384` equal to $+1$, `0.000000` bits entropy/MI) via the exact norm-character identity $(x - \theta)^{(p^3-1)/2} = (y^2)^{(p-1)/2} = +1$ `[pcc:unverified]`?
   - **2B (Etale-Algebra $3$-Descent via $\psi_3(x) = 3x^4 + 6Ax^2 + 12Bx - A^2$):** Factoring $\psi_3(x)$ exactly over $\mathbb{F}_p[x]$ and evaluating the tangent-line $3$-descent function in every simple field factor of $A_3 = L_3[y]/(y^2 - (\theta^3 + A\theta + B))$ across `8,192` points, does $\delta_{L_3}(P) == 1$ hold on `100.0000%` of points (`0.000000` bits leakage) `[pcc:unverified]`?
3. **Panel 3 (Higher Non-Homomorphic $L_2^*$ Residue Characters, $2$-Covering Quartics & $L_2$-Smoothness / IC Audit):** On the same $32$ prime-order curves ($12..20\text{b}$), every prime $p$ is generated with a small odd norm-$1$ torus prime $r_{\text{tor}} \in \{7, 13, 19\}$ dividing $p^2 + p + 1$ with $\gcd(r_{\text{tor}}, p-1) = 1$ (and $r = 3$ is additionally audited whenever $p \equiv 1 \pmod 3$). Across `16,384` points $[k]G$, we measure:
   - Exact $r$-th power residue character $\chi_r(x - \theta) = (x - \theta)^{(p^3 - 1)/r}$: entropy ($\approx \log_2 r$ bits), homomorphism failure rate ($\approx 1 - 1/r$ across `9,600` pairs vs `0.0000%` in Control 1B), and Pearson / discrete MI / 512-point FWHT correlation with $k \bmod N$ (`max |Z| < 2.0`) `[pcc:unverified]`.
   - Exact $2$-covering quartics: halving quartic $g_{x_0}(u) = 0$ root counts (`100.0%` unique root on prime-order curves vs `{0, 4}` roots on Control 1A curves governed by $\delta_2$) plus explicit non-square-leading-coefficient genus-1 quartics $C_a/\mathbb{F}_p$ with `0` points at infinity yet $\#C_a(\mathbb{F}_p) = N$ (verifying Lang's torsor-triviality barrier directly) `[pcc:unverified]`.
   - Cubic-torus factor base $B_{\text{tor}} = \{P : \chi_{r_{\text{tor}}}(x(P) - \theta) == 1\}$ and $L_2$-norm-smooth factor base $B_{\text{smooth}}$ vs matched random base $B_{\text{rand}}$: `m = 2` relation yield across `16,384` probes (`|Z| < 2.0`), plus `64/64` matched cold ECDLP solves comparing $O(1)$-memory $W = 16$ Pollard $\rho$, $m = 2$ `B_tor` IC, and $m = 2$ `B_rand` IC with full `ops30` accounting (`1` mul/sqr = `1`, `1` inv = `30`) `[pcc:unverified]`.
4. **Panel 4 (Constructive Lean 4 Formal Verification):** Prove `>= 55` theorems in zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) with `0 sorry`, no custom axioms, no `native_decide`, covering Universal $m$-Descent Annihilation, Exact Norm-Character Collapse in $L_2$, Positive-Control $2$- and $3$-Descent Soundness, Lang's Torsor-Triviality Consequence ($H^1(\mathbb{F}_p, E[m]) = 0$), and $\Omega(\sqrt{N})$ Complexity Preservation `[pcc:unverified]`.

## 2. Exact Experimental Specifications

### 2.1 Curve Families (Deterministic from `SEEDS.json`)
- **Control 1A (`16` curves, `[4, 3, 3, 3, 3]` at `[14, 16, 18, 20, 22]` bits):** Random primes $p$ of exact bitlength $b$; distinct $e_1, e_2 \in \mathbb{F}_p$, $e_3 = -(e_1 + e_2) \bmod p$; $A = e_1 e_2 + e_1 e_3 + e_2 e_3$, $B = -e_1 e_2 e_3$, $\Delta \not\equiv 0 \pmod p$. Exact `#E` counted by Shanks BSGS. Basepoint $P \in E(\mathbb{F}_p)$ chosen with $\delta_2(P) \ne (+1, +1)$.
- **Control 1B (`16` curves, `[4, 3, 3, 3, 3]` at `[14, 16, 18, 20, 22]` bits):** Random primes $p \equiv 1 \pmod 3$ of exact bitlength $b$; random $\lambda_T, y_T \in \mathbb{F}_p^*$ with $x_T = \lambda_T^2 / 3 \bmod p$, $A = 2\lambda_T y_T - 3 x_T^2$, $B = y_T^2 - x_T^3 - A x_T$, $\Delta \not\equiv 0 \pmod p$. Exact `#E` counted by Shanks BSGS, verifying $3 \mid \#E$ and $[3]T = \mathcal{O}$. Basepoint $P$ chosen with $\delta_3(P) \ne 1$.
- **Prime-Order Panel (`32` curves, `[8, 6, 6, 6, 6]` at `[12, 14, 16, 18, 20]` bits):** Random primes $p > 3$ of exact bitlength $b$ having a small torus prime $r_{\text{tor}} \in \{7, 13, 19\}$ with $r_{\text{tor}} \mid (p^2 + p + 1)$ and $r_{\text{tor}} \nmid (p - 1)$; random $(A, B)$ with $\Delta \not\equiv 0 \pmod p$ whose exact Shanks-BSGS order $N = \#E(\mathbb{F}_p)$ is an odd prime $> 3$ (`gcd(6, N) = 1`, `N != p`).

### 2.2 Explicit Descent Maps & Cost Model
- **Control 1A $\delta_2(P)$:** $\delta_2(\mathcal{O}) = (+1, +1)$; for affine $P = (x, y)$ with $x \notin \{e_1, e_2, e_3\}$, $\delta_2(P) = (\chi_2(x - e_1), \chi_2(x - e_2))$; at $2$-torsion points $T_i = (e_i, 0)$, the ramified coordinate uses the exact uniformizer identity $x - e_i \equiv (e_i - e_j)(e_i - e_k) \pmod{(\mathbb{F}_p^*)^2}$.
- **Control 1B $\delta_3(P)$:** $\delta_3(\mathcal{O}) = 1$; for $P \notin \{\mathcal{O}, T\}$, $\delta_3(P) = (y - \lambda_T(x - x_T) - y_T)^{(p-1)/3} \in \mu_3(\mathbb{F}_p)$; at $P = T$, $\delta_3(T) = (2 y_T)^{-(p-1)/3}$ via $\ell_T(x, y)(y + \lambda_T(x - x_T) + y_T) = (x - x_T)^3$.
- **Panel 2A $\delta_{L_2}(P)$:** Direct binary exponentiation $(x - \theta)^{(p^3 - 1)/2}$ in $L_2 = \mathbb{F}_p[\theta]/(\theta^3 + A\theta + B)$ using exact `u128` exponent, cross-checked against $N_{L_2/\mathbb{F}_p}(x - \theta) = y^2$.
- **Panel 2B $\delta_{L_3}(P)$:** Exact DDF+EDF factorization of $\psi_3(x) = 3x^4 + 6Ax^2 + 12Bx - A^2$ over $\mathbb{F}_p[x]$; for each irreducible factor $f_i$ of degree $r_i$, form $K_i = \mathbb{F}_p[\theta]/(f_i(\theta))$ and check whether $\alpha_i = \theta^3 + A\theta + B$ is a square in $K_i$ (if yes, Tonelli-Shanks square root $y_i \in K_i$; if no, quadratic extension $M_i = K_i[y]/(y^2 - \alpha_i) \cong \mathbb{F}_{p^{2 r_i}}$). Evaluate $\ell_{T_i}(P)^{(p^{d_i} - 1)/3}$ via exact 256-bit binary exponentiation whenever $3 \mid (p^{d_i} - 1)$.
- **Panel 3 Operations Accounting (`ops30`):** Every $\mathbb{F}_p$ multiplication or squaring counts as `1` op; every $\mathbb{F}_p$ inversion counts as `30` ops. In `B_tor` IC, both the EC group operations AND every $L_2$ cubic-field exponentiation $\chi_{r_{\text{tor}}}$ are charged in full to `ops30`.

## 3. Falsification & Invalidation Criteria

1. **Invalidation:** Any arithmetic mismatch (curve point off-curve, `#E` mismatch, failed `[k_rec]G == Q` verification, failed norm identity $N_{L_2/\mathbb{F}_p}(x - \theta) == y^2$, failed $\psi_3$ factorization check, or any `sorry`/custom axiom/`native_decide` in Lean 4) invalidates the run.
2. **Falsification (Positive Breakthrough):**
   - Any prime-order curve in Panel 2 exhibits $\chi_{L_2}(x - \theta) \ne +1$ or $\delta_{L_3}(P) \ne 1$ in a valid $3$-descent factor.
   - Higher non-homomorphic $L_2^*$ characters $\chi_r$ exhibit pooled Pearson, MI, or FWHT-vs-null $|Z| \ge 3.0$ with $k \bmod N$.
   - `B_tor` or `B_smooth` achieves an `m = 2` relation-yield boost over `B_rand` with pooled $Z \ge 3.0$, or `B_tor` IC achieves OLS `ops30` scaling exponent $< 0.55$ or beats `W = 16` Pollard $\rho$ at `20b`.

## 4. Reproducibility & Audit

- Clean-tree `tools/benchrec.py` recording (`commit_dirty: false`, target wall time `< 20 s`) outputting `benchmarks/20261225-prime-galois-descent-kummer-annihilation/results.json`.
- Pinned Otto certificate verification (`otto audit --reverify`, exit `0`) and prose linting (`otto lint-prose REPORT.md`, exit `0`).
- Zero `PCC-*` claims minted; every empirical figure tagged `[pcc:unverified]`.
