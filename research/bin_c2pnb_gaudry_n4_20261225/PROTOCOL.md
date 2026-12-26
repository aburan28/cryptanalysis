# Protocol: `LEAD-ICB-composite-degree-c2pnb` (`H-BINSTD-307b43`, `H-BINSTD-e241a8`) — Gaudry–Diem `n = 4` `pi_16` Orbit-Base C1 Toy Ladder vs `c2tnb` Primitive-Prime Null

Status: Frozen preregistration (Commit 1). Every empirical assertion is tagged `[pcc:unverified]`. No `PCC-*` identifiers are minted.

## 1. Research Question & Binary Decision Gate

This study resolves the open decision gate on **`LEAD-ICB-composite-degree-c2pnb`** (`H-BINSTD-307b43`, `H-BINSTD-e241a8`, `EV-BINSTD-f541ea`, `EV-BINSTD-91ea96`):

1. **Primary Gate (`c_trial <= 2^{27}` vs `c_trial > 2^{27}` rho steps):** On the five composite-degree ANSI X9.62 binary curves (`c2pnb176v1`, `c2pnb208w1`, `c2pnb272w1`, `c2pnb304w1`, `c2pnb368w1` over $\mathbb{F}_{2^{16k}} = \mathbb{F}_{Q^4}$ with $Q = 2^{4k}$, $k \in \{11, 13, 17, 19, 23\}$), does fixed-$n = 4$ Gaudry–Diem Weil-descent point decomposition with a $\pi_{16}$-orbit factor base and double large primes (`2LP`) achieve a measured and extrapolated per-trial cost $c_{\text{trial}} \le 2^{27}$ rho steps — keeping the mesh area-time (`M1`: `mesh-a`) win alive at `c2pnb304w1` / `c2pnb368w1` — or $c_{\text{trial}} > 2^{27}$ (dominated on every memory-charged metric)?
2. **Exact Characteristic-2 Representation Separation (`D = 4096` vs `D_red = 512`):** Measure and compare BOTH:
   - **Unreduced symmetric $S_5(e_1, e_2, e_3, e_4; x_R) = 0$** over $\mathbb{F}_Q$ (expected quotient dimension $D = 4096 = 2^{12}$), AND
   - **Frobenius-square-reduced $\widetilde{S}_5(u_1, u_2, u_3, e_4; x_R) = 0$** with $(u_1, u_2, u_3) = (e_1^2, e_2^2, e_3^2)$ (exact bijection over characteristic-2 fields $\mathbb{F}_Q$, reducing quotient dimension $8\times$ to $D_{\text{red}} = 512 = 2^9$ and per-worker FGLM state $64\times$ to $D_{\text{red}}^2 = 2^{18}$ $\mathbb{F}_Q$-elements),
   evaluating both **dense FGLM** ($n D^3$) and **sparse-FGLM / Wiedemann** ($2 D \cdot \text{nnz}(M_v)$) plus F4 linear algebra and univariate root-finding over $\mathbb{F}_Q$ (with explicit eigen-step / root-finding XOR work charged).
3. **Subfield-Base Structural Emptiness & Null Non-Transfer:** Verify `H-BINSTD-307b43` (pure $\mathbb{F}_{2^{16}}$-rational base is structurally empty in prime-order $G$), verify `H-BINSTD-e241a8` (`c2tnb` primitive-prime null ladder $\mathbb{F}_{2^p}$, $p \in \{19, 23, 29, 31\}$ plus $p = 37$ and deployed `c2tnb` primes $\{191, 239, 359, 431\}$ has zero intermediate subfields and zero fixed-$n = 4$ towers), and certify `transfers_to_prime_field_fp: false`.

## 2. Experimental Arms

All executable code is zero-dependency `#![forbid(unsafe_code)]` Rust with strict bounded loop caps and total `benchrec` wall time $< 45\text{ s}$ (target $< 25\text{ s}$), using only public ANSI X9.62 parameters and public synthetic toy curves.

### Arm A — Structural Precondition & Subfield-Base Emptiness (`H-BINSTD-307b43`)
- On all 5 ANSI X9.62 `c2pnb` rows (`c2pnb176v1`, `c2pnb208w1`, `c2pnb272w1`, `c2pnb304w1`, `c2pnb368w1`):
  - Exact arbitrary-precision Weil trace recursion $s_0 = 2, s_1 = t, s_{i+1} = t s_i - 2^{16} s_{i-1}$ reproducing $\#E(\mathbb{F}_{2^{16k}}) = 2^{16k} + 1 - s_k$, exact divisibility by $h = \#E(\mathbb{F}_{2^{16}}) = 2^{16} + 1 - t$, exact match to published prime subgroup order $r = \#E(\mathbb{F}_{2^{16k}}) / h$, and $\gcd(h, r) = 1$.
  - Confirm structural emptiness $G \cap E(\mathbb{F}_{2^{16}}) = \{\mathcal{O}\}$.
  - Compute exact multiplicative orders $\text{ord}_k(2^{16})$, factor counts $f = 1 + (k-1)/\text{ord}_k(2^{16}) = (3, 5, 17, 3, 3)$, and $\pi_{16}$-stable $\mathbb{F}_{2^{16}}$-subspace counts $(8, 32, 131072, 8, 8)$.
  - Verify exact rho automorphism orbit $|\langle \pi_{16}, -1 \rangle| = 2k$ and matched rho costs `[78.10, 93.98, 125.78, 141.71, 173.57]` bits to $\le 0.05$ bit (`EV-BINSTD-f541ea`).
  - Run toy subfield-base positive/negative control on $E / \mathbb{F}_{2^4}$ over $\mathbb{F}_{2^{20}}$: confirm $0$ relations from $E(\mathbb{F}_{2^4})$ for targets in prime-order $G$ and strictly positive relations for targets in cofactor subgroup $E(\mathbb{F}_{2^4})$.

### Arm B — C1 Toy Ladder (`E / F_{2^4}` lifted to `F_{2^{4k}}`, `k in {5, 7, 9, 11, 13}`, 20–52 bits)
- Exact bit-packed $\mathbb{F}_{2^k}$ arithmetic and degree-4 tower $\mathbb{F}_{2^{4k}} = \mathbb{F}_{2^k}[t]/(t^4 + t + 1)$ (irreducible for every odd $k$ since $\gcd(4, k) = 1$).
- Ordinary curves $E / \mathbb{F}_{2^4}: y^2 + xy = x^3 + a x^2 + b$ with prime-order cofactor-cleared subgroup $G$ of size $r$ and $\gcd(h, r) = 1$ at every rung $k \in \{5, 7, 9, 11, 13\}$:
  - $k \in \{5, 7, 11\}$: $a = 0, b = t^3 + 1$ ($t_{\text{tr}} = +5, h = 12$; $r$ prime, $\gcd(h, r) = 1$).
  - $k = 9$: $a = 0, b = t^3$ ($t_{\text{tr}} = -3, h = 20$; prime subgroup $r = \#E(\mathbb{F}_{2^{36}}) / \#E(\mathbb{F}_{2^{12}})$, $\gcd(h_{\text{tot}}, r) = 1$).
  - $k = 13$: $a = t^3, b = 1$ (or exact $t_{\text{tr}} = -1, h = 18$ curve over $\mathbb{F}_{2^4}$; $r$ prime, $\gcd(h, r) = 1$).
- **Live Algebraic $n = 4$ Decomposition & `msolve 0.11.0` Cross-Verification:**
  - Programmatically derive exact 100-term $S_5(e_1, e_2, e_3, e_4; x_R, b)$ and Frobenius-square-reduced $\widetilde{S}_5(u_1, u_2, u_3, e_4; x_R, b)$ in Rust; assert 100% vanishing on planted decompositions.
  - Run native exact Rust F4 (DRL) + Sparse-FGLM (Wiedemann + Berlekamp–Massey) + Cantor–Zassenhaus univariate root-finding over $\mathbb{F}_{2^k}$ on live targets across $k \in \{5, 7, 9, 11, 13\}$, counting exact $\mathbb{F}_Q$ multiplications, $\mathbb{F}_Q$ additions, $\mathbb{F}_2$ bit-ops, peak matrix dimensions, solving degree $d_{\text{solv}}$, quotient dimension $D$, and peak memory bytes.
  - Cross-verify against `msolve 0.11.0` (`-g 2 -v 2`) on matched char-2 quartic-tower instances (both unreduced $S_5$ and Frobenius-reduced $\widetilde{S}_5$), verifying exact agreement on $d_{\text{solv}}$, peak Macaulay dimensions, GB term counts, and exact quotient dimensions ($D = 4096$ vs $D_{\text{red}} = 512$).
  - Measure exact rho-step cost in the same Rust library ($\mathbb{F}_Q$ mults and $\mathbb{F}_2$ bit-ops per point addition on $E(\mathbb{F}_{2^{4k}})$) to convert $\mathbb{F}_Q$ ops to rho-step units $c_{\text{trial}}(k)$ with exact Karatsuba (`45..54`) and schoolbook (`80`) denominators.
  - Fit exact affine/log-log scaling $c_{\text{trial}}(k) = C_{\text{F4+FGLM}} + C_{\text{root}} \cdot \log_2 Q$ across $k \in \{5, 7, 9, 11, 13\}$ and extrapolate to `c2pnb176..368` ($\log_2 Q = 4k \in \{44, 52, 68, 76, 92\}$) with 95% bootstrap CIs (1,000 resamples).
- **H0/H1/H2 Statistical Ladder & End-to-End Toy DLP Solves:**
  - Run $\ge 20{,}000$ total decomposition trials across $k \in \{5, 7, 9\}$ (exact meet-in-the-middle oracle cross-checked 100% against native F4+FGLM on matched instances) plus live F4+FGLM trials at $k \in \{11, 13\}$ to measure empirical $p_{\text{dec}}$ vs $1/24$, orbit-hit uniformity $\chi^2$, and 2LP graph percolation constant $\kappa$ (both live toy edge stream and synthetic $N \in \{10^4, 10^5\}$).
  - Run complete end-to-end synthetic toy DLP solves at $k = 5$ (20b) and $k = 7$ (28b): orbit-quotient relation collection + exact sparse linear algebra modulo $r$ + verified $d_{\text{rec}} \cdot P = Q$, paired against matched $|\langle \pi_4, -1 \rangle|$-quotiented Pollard rho.

### Arm C — `c2tnb` Primitive-Prime Null Ladder (`H-BINSTD-e241a8`) & Prime-Field Non-Transfer
- Evaluate the prime-degree binary null ladder $\mathbb{F}_{2^p}$ for $p \in \{19, 23, 29, 31\}$ (plus HOLD-N primary null $p = 37$ and deployed `c2tnb` primes $\{191, 239, 359, 431\}$):
  - Certify exact $0$ proper intermediate subfields ($1 < d < p$) and $4 \nmid p$ (no fixed-$n = 4$ Gaudry–Diem tower).
  - Compute exact HOLD-N $\text{ord}_p(2)$ and $f = 1 + (p-1)/\text{ord}_p(2)$, distinguishing primitive primes ($p \in \{19, 29, 37\}$, $f = 2$) from non-primitive primes ($p = 23, f = 3$; $p = 31, f = 7$).
  - Certify full-extension $S_3 / S_4$ boolean Weil-descent collapse over $\mathbb{F}_2$ (system size grows linearly with $p$, no fixed-$n$ $O(Q^{2 - 2/n})$ regime).
- Certify `transfers_to_prime_field_fp: false` on `secp256k1` and `NIST P-256` (extension degree $n = 1$, zero intermediate subfields, trivial Frobenius $\text{ord}(\pi_p) = 1$, and absence of characteristic-2 square-variable reduction).

### Arm D — Certified Three-Metric (`M0`, `M1`, `M2`) Cost Table for `c2pnb176..368`
- Reproduce all `c1_model.py` T0 program baselines (5 `c2pnb` rho baselines, 5 vOW `6nW` baselines, HOLD-D floors) to $\le 0.05$ bit in Rust.
- Evaluate all 5 `c2pnb` curves across `M0` (time-only vs matched rho), `M1` (mesh area-time `mesh-a` & `mesh-b`), and `M2` (`TxM-a-p0`, `TxM-b-p0`, `TxM-a-best`, `TxM-b-best` vs vOW `6nW`, plus `MM1-a` / `MM1-b`) for:
  1. Measured unreduced $S_5$ ($D = 4096$, dense & sparse-FGLM, with 95% CIs),
  2. Measured Frobenius-square-reduced $\widetilde{S}_5$ ($D_{\text{red}} = 512$, sparse-FGLM & conservative dense-FGLM, with explicit root-finding/eigen-step XOR accounting and 95% CIs).

### Formal Verification — Zero-Dependency Core Lean 4 (`lean/BinC2pnbGaudryN4.lean`)
- Toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, $\ge 28$ theorems, `0 sorry`, standard axioms only (`#print axioms` verified).

## 3. Invalidation & Stopping Rules
- Any disagreement between native Rust F4 and `msolve 0.11.0` on solving degree $d_{\text{solv}}$ or quotient dimension $D$ invalidates Arm B.
- Any failure of $d_{\text{rec}} \cdot P = Q$ in the end-to-end $k = 5, 7$ toy DLP solves invalidates Arm B.
- Any `c1_model.py` T0 baseline mismatch $> 0.05$ bit invalidates Arm D.
- Any `sorry` or non-standard axiom in `lean/BinC2pnbGaudryN4.lean` invalidates the formal proof claim.
- Total `benchrec` wall time must remain strictly $< 45\text{ s}$.
