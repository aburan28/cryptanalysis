# Predictions: `LEAD-ICB-composite-degree-c2pnb` (`H-BINSTD-307b43`, `H-BINSTD-e241a8`)

Status: Frozen preregistration (Commit 1). All empirical claims are tagged `[pcc:unverified]`.

## Preregistered Quantitative Predictions

- **P1 (Arm A — Structural Emptiness & Symmetry, `H-BINSTD-307b43`, confidence 0.99):**
  All 5 ANSI X9.62 `c2pnb` rows (`176v1, 208w1, 272w1, 304w1, 368w1`) satisfy exact Weil recursion $\#E(\mathbb{F}_{2^{16k}}) = h \cdot r$ with $h = 2^{16} + 1 - t$, $\gcd(h, r) = 1$, $G \cap E(\mathbb{F}_{2^{16}}) = \{\mathcal{O}\}$ (pure subfield base structurally empty), factor counts $(3, 5, 17, 3, 3)$, $\pi_{16}$-stable $\mathbb{F}_{2^{16}}$-subspace counts $(8, 32, 131072, 8, 8)$, exact rho orbit size $2k$, and matched rho baselines `[78.10, 93.98, 125.78, 141.71, 173.57]` within $\le 0.05$ bit. On the toy control ($k = 5$), $E(\mathbb{F}_{2^4})$ produces `0` relations for targets in $G$ and $> 0$ relations for cofactor targets. `[pcc:unverified]`

- **P2 (Arm B — Characteristic-2 Frobenius-Square Reduction & Exact `c_trial` Measurement, confidence 0.95):**
  1. Clean symmetric $S_5(e_1, e_2, e_3, e_4; x_R, b)$ has exactly `100` monomials, max total degree `8`, and **every monomial has even exponent in $(e_1, e_2, e_3)$**, yielding an exact bijection with $\widetilde{S}_5(u_1, u_2, u_3, e_4; x_R, b)$ where $(u_1, u_2, u_3) = (e_1^2, e_2^2, e_3^2)$.
  2. Native Rust F4 and `msolve 0.11.0` agree identically on:
     - Unreduced $S_5$: $d_{\text{solv}} = 26$, exact quotient dimension $D = 4096 = 2^{12}$ (dense FGLM $c_{\text{trial}} \approx 2^{32.3} > 2^{27}$, sparse-FGLM $c_{\text{trial}} \approx 2^{27.0\text{--}28.0}$).
     - Frobenius-square-reduced $\widetilde{S}_5$: $d_{\text{solv}} = 14$, exact quotient dimension $D_{\text{red}} = 512 = 2^9$ ($8\times$ smaller quotient, $64\times$ smaller per-worker FGLM state $D_{\text{red}}^2 = 2^{18}$), yielding extrapolated $c_{\text{trial}} \in [2^{20.5}, 2^{24.5}]$ rho steps — **strictly below the $2^{27}$ decision gate** under both sparse-FGLM and conservative dense-FGLM even after charging explicit root-finding/eigen-step XOR work!
  3. Across $k \in \{5, 7, 9, 11, 13\}$, empirical decomposition rate $p_{\text{dec}}$ falls within `[1/48, 1/12]` (tracking $1/24 = 0.04167$ after finite-$Q$ correction), 2LP percolation $\kappa \in [0.8, 2.0]$, and complete end-to-end orbit-quotient DLP solves at $k = 5$ (20b) and $k = 7$ (28b) recover exact $d_{\text{rec}}$ matching $|\langle \pi_4, -1 \rangle|$-quotiented Pollard rho (`100%` pass rate). `[pcc:unverified]`

- **P3 (Arm C — `c2tnb` Primitive-Prime Null & Prime-Field Non-Transfer, `H-BINSTD-e241a8`, confidence 0.99):**
  All prime-degree binary rungs $p \in \{19, 23, 29, 31, 37\}$ and deployed `c2tnb` primes $\{191, 239, 359, 431\}$ have `0` proper intermediate subfields ($1 < d < p$) and `0` fixed-$n = 4$ Gaudry–Diem towers; HOLD-N cleanly separates primitive primes $p \in \{19, 29, 37\}$ ($f = 2$) from non-primitive prime $p = 31$ ($\text{ord}_{31}(2) = 5, f = 7$); and `transfers_to_prime_field_fp: false` holds unconditionally on `secp256k1` and `NIST P-256`. `[pcc:unverified]`

- **P4 (Arm D — Three-Metric Verdict on `c2pnb176..368`, confidence 0.95):**
  1. Under **unreduced $S_5$ ($D = 4096$)**, dense FGLM ($c_{\text{trial}} > 2^{27}$) is dominated on every memory-charged metric (`M1`, `M2`, `MM-1`).
  2. Under **Frobenius-square-reduced $\widetilde{S}_5$ ($D_{\text{red}} = 512$, $c_{\text{trial}} \ll 2^{27}$)**, the **`2^{27}` mesh area-time gate PASSES**: `M0` (time-only) wins on all 5 `c2pnb` rows by $+4.5$ to $+31$ bits; `M1` (`mesh-a`) wins on `c2pnb272w1`, `c2pnb304w1`, and `c2pnb368w1` by $+3.0$ to $+7.0$ bits (and `mesh-b` wins on `272w1` under sparse-FGLM); **HOWEVER**, under the program's strict **`M2` (`TxM-p0` vs vOW `6nW`)** and **`MM-1`** metrics, C1 **STILL LOSES ON ALL 5 ROWS** (by $-28$ to $-41$ bits on `TxM-p0` and $-3$ to $-14$ bits on `MM-1`, and loses on all 5 rows under `TxM-b-best` when charging the 2LP graph store). Thus the lane survives ONLY on `M0` (time-only) and `M1` (mesh area-time) for composite-degree `c2pnb`, remains dominated on `M2` (`TxM-p0`, `TxM-b-best`, `MM-1`), and never transfers to `c2tnb` or prime-field `E(F_p)`. `[pcc:unverified]`

- **P5 (Lean 4 Formal Verification, confidence 0.99):**
  `lean/BinC2pnbGaudryN4.lean` builds cleanly under `leanprover/lean4:v4.34.1` with $\ge 28$ theorems, `0 sorry`, zero external dependencies, and standard axioms only. `[pcc:unverified]`
