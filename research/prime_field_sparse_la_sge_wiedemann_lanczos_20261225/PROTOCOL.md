# Protocol: PRIME-SPARSE-LA-SGE-WIEDEMANN-LANCZOS-FLOOR-20261225

- **Study ID:** `EXP-PSLA-001` (`PRIME-SPARSE-LA-SGE-WIEDEMANN-LANCZOS-FLOOR-20261225`)
- **Wave:** Wave 80C
- **Date:** 2026-12-25
- **Branch:** `research/prime-sparse-la-sge-wiedemann-lanczos-20261225`
- **Status:** Preregistered before implementation and measurement (Commit 1)

## 1. Scientific Question & Scope

Index-calculus attacks on discrete logarithms split into two coupled stages: **relation harvesting** and **sparse linear algebra over $\mathbb{Z}/N\mathbb{Z}$**. In multiplicative groups $\mathbb{F}_p^*$ (and NFS), LaMacchia–Odlyzko Structured Gaussian Elimination (`SGE`), Coppersmith Block Wiedemann, and Symmetric Lanczos reduce linear algebra from $O(|B|^3)$ to $O(w |B|^2)$ (with `SGE` collapsing power-law heavy-tail matrices by $2\times$–$6\times$ in dimension). A recurring question in prime-field elliptic-curve cryptanalysis is whether state-of-the-art sparse linear algebra (`SGE`, Scalar/Block Wiedemann, Lanczos mod $N$) — or even hypothetical free $O(|B|)$ linear algebra (`la_ops = 0`) — can rescue prime-field $E(\mathbb{F}_p)$ index calculus against generic $O(\sqrt{p})$ Pollard $\rho$ `[pcc:unverified]`.

This study executes three coupled empirical panels in zero-dependency Rust (`#![forbid(unsafe_code)]`) plus a zero-dependency core Lean 4 (`v4.34.1`) formalization (`>= 80` constructive `0-sorry` theorems) `[pcc:unverified]`:

### Panel 1 — Live Positive Control A: Exact 5-Solver Linear-Algebra Suite over $\mathbb{F}_N$
- Implement five exact right-kernel solvers (`A v = 0 mod N`, `v != 0`) over a prime modulus $N$ (`N = 2^31 - 1 = 2147483647` on synthetic benchmarks, and exact subgroup prime orders $N$ on live $\mathbb{F}_p^*$ and $E(\mathbb{F}_p)$ systems):
  1. **`dense_gauss`**: $O(d^3)$ exact Gaussian elimination over $\mathbb{F}_N$.
  2. **`sge_peel`**: LaMacchia–Odlyzko (1991) Structured Gaussian Elimination (empty-column detection, singleton leaf peeling, doubleton column merges, low-weight Markowitz elimination + excess-row trimming) followed by sparse/dense core solve and exact back-substitution.
  3. **`scalar_wiedemann`**: $O(w d^2)$ Wiedemann (1986) Krylov projection $s_k = u^T M^k y$ ($M = A^T D A$, $y = M b$) + exact Berlekamp–Massey minimal polynomial + kernel extraction.
  4. **`block_wiedemann_4`**: $b = 4$ Coppersmith Block Wiedemann ($S_k = X^T M^k Y \in \mathbb{F}_N^{4 \times 4}$, sequential Krylov depth $K = \lceil 2d/4 \rceil + 12$) + exact Beckermann–Labahn / matrix-Padé $\Sigma$-basis minimal generator + block kernel extraction.
  5. **`lanczos_mod_n`**: Exact Symmetric Lanczos over $\mathbb{F}_N$ on $M = A^T D A$ with 3-term $M$-orthogonal recurrence (`O(d)` RAM, $\le d$ matvecs).
- **Benchmark matrix:** Synthetic corank-1 sparse matrices ($w = 4$ nonzeros per row) at $d \in \{64, 128, 256, 512\}$ ($3$ matrices per dimension, $12$ matrices total, $60$ exact solver runs) `[pcc:unverified]`.
- **Integrity gate:** `100.0%` exact kernel verification ($A v \equiv 0 \pmod N$, $v \ne 0$) and exact normalized-vector parity across all five solvers; live $O(d^2)$ vs $O(d^3)$ speedup ($\ge 10\times$–$100\times$ in `mul_mod_N` and wall time at $d = 256..512$); Block Wiedemann ($b = 4$) sequential Krylov depth $\approx 4\times$ smaller than Scalar Wiedemann; Lanczos matvec count $\approx 2\times$–$3\times$ smaller than Scalar Wiedemann with $O(d)$ RAM `[pcc:unverified]`.

### Panel 2 — Live Positive Control B: Structural Matrix Contrast ($\mathbb{F}_p^*$ Power-Law vs $E(\mathbb{F}_p)$ Uniform Weight-2 & Weight-3)
- **(i) Live $\mathbb{F}_p^*$ $L[1/2]$ Smooth Relation Matrices (`20b..28b`):**
  - Generate `10` safe-prime multiplicative groups $\mathbb{F}_p^*$ ($2$ primes per rung at $b \in \{20, 22, 24, 26, 28\}$, subgroup prime order $N = (p - 1)/2$).
  - Harvest genuine $B_p$-smooth relations $g^e \bmod p = \prod p_i^{a_i}$ (plus target $h g^e \bmod p$) with factor base sizes chosen so heavy-tail smooth degree skew appears naturally ($p = 2, 3, 5$ in $> 20\%$–$50\%$ of rows, tail primes of column weight $1..2$).
  - Run all five solvers, verify `100.0%` exact DLP recovery $g^{x_{\text{rec}}} \equiv h \pmod p$, and measure column-degree `CV`, top-column frequency, `SGE` dimension compression ratio $d / d_{\text{core}}$, and `SGE` LA op reduction `[pcc:unverified]`.
- **(ii) Cold Prime-Field $E(\mathbb{F}_p)$ Weight-2 ($S_3$) & Weight-3 ($S_4$) Matrices (`12b..18b`):**
  - Measure exact column-degree `CV` ($\approx 1/\sqrt{\overline{\deg}}$, uniform Poisson with zero power-law skew), top-column frequency, exact $2$-core survival fraction (Molloy's random 3-XORSAT threshold $c_3 = 0.81847$), and `SGE` compression on real $m = 2$ and $m = 3$ $E(\mathbb{F}_p)$ relation matrices from Panel 3 `[pcc:unverified]`.
  - Demonstrate the structural trichotomy:
    1. $\mathbb{F}_p^*$ smooth matrices: strong power-law skew (`CV > 1.5`) $\Rightarrow$ `SGE` compresses active core by $\ge 2\times$–$6\times$ and cuts LA ops by $\ge 5\times$–$30\times$ `[pcc:unverified]`.
    2. $E(\mathbb{F}_p)$ weight-2 ($m = 2$): uniform signed gain graph $\Rightarrow$ spanning forest + $1$ cycle solves in $O(|B|)$ (`SGE` collapses active core to $\le 1$) `[pcc:unverified]`.
    3. $E(\mathbb{F}_p)$ weight-3 ($m = 3$): uniform 3-uniform hypergraph above $c_3 = 0.818$ $\Rightarrow$ rigid $2$-core ($\sim 70\%$–$85\%$ survival) where pure $2$-core peeling stalls `[pcc:unverified]`.

### Panel 3 — Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit: The Impossible-$O(|B|)$-LA Harvest Floor (`12b..18b`, `24` Curves)
- Construct `24` deterministic prime-order ordinary curves $E(\mathbb{F}_p)$ across $4$ bit-length rungs $b \in \{12, 14, 16, 18\}$ ($6$ curves per rung) with pseudorandom secret scalars $k^* \in [2, N - 2]$ and $Q = [k^*]G$.
- On every curve (`24/24`), run and verify `[k_rec]G == Q` (`100.0%` exact recovery) for:
  1. **`pollard_rho_w16`**: Cold $W = 16$ negation-map (`<-1>`-rho) Pollard $\rho$ (`O(1)` RAM, `< 2 KiB`), plus independent A/A seed control **`pollard_rho_w16_aa`**.
  2. **`ec_ic_m2`** ($m = 2$, $S_3$): Real prime-field $E(\mathbb{F}_p)$ index calculus at the AM-GM optimal factor base size $|B| = \operatorname{round}(\sqrt{2p})$. Solve the resulting weight-2 system with `dense_gauss`, `sge_peel`, `scalar_wiedemann`, `block_wiedemann_4`, and `lanczos_mod_n`, and separately record:
     - `harvest_ops` (actual EC additions + hash probes),
     - `oracle_harvest_floor_ops = |B| + harvest_trials` (the impossible magic $O(1)$ $S_3$-oracle + `la_ops = 0` counterfactual, lower-bounded by $|B| + 2p/|B| \ge 2\sqrt{2p}$),
     - `la_ops` for each of the 5 solvers.
  3. **`ec_ic_m3`** ($m = 3$, $S_4$): Real prime-field $E(\mathbb{F}_p)$ index calculus with $|B| = \operatorname{round}(1.8 p^{1/3})$ via exact pair-sum MITM table $H_2$, solved with all 5 solvers (`100.0%` verified `[k_rec]G == Q`), recording `harvest_ops` (`|H_2| + probes = \Omega(p^{2/3})`) vs `la_ops` (`dense_gauss` vs sparse solvers vs `la_ops = 0`).
- **Primary scientific claim tested:** Replacing `dense_gauss` with `sge_peel` / `lanczos_mod_n` / `block_wiedemann_4` cuts the **LA stage** by $\ge 5\times$–$50\times$, YET even setting **`la_ops = 0` (literally free $O(|B|)$ linear algebra!)** leaves both $m = 2$ (even with a free $S_3$-oracle: $\ge 2\sqrt{2p}$) and $m = 3$ ($\Omega(p^{2/3})$) strictly slower than cold $W = 16$ `<-1>`-rho ($\alpha \approx 0.50$, $O(1)$ RAM) on `24/24` (`100%`) curves `[pcc:unverified]`.

### Panel 4 — Zero-Dependency Core Lean 4 Formalization (`v4.34.1`, `>= 80` Theorems, `0 sorry`)
- File: `lean/SparseLaHarvestFloor.lean` (zero external dependencies, pure core Lean 4 `Init`, zero `sorry`, zero custom `axiom`, zero `native_decide`, `lake build < 15 s`).
- Formalize constructively:
  1. Modular vector/matrix algebra over $\mathbb{Z}/N\mathbb{Z}$, transpose adjointness, and $A^T D A$ symmetry.
  2. Cayley–Hamilton / Krylov minimal-polynomial recurrence annihilation and Scalar Wiedemann exact kernel soundness + zero-root deflation.
  3. Block Wiedemann ($b = 4$) exact ceiling-division sequential depth reduction ($\lceil 2d/4 \rceil$) and block-Krylov kernel soundness.
  4. Symmetric Lanczos ($M = A^T D A$) exact 3-term $M$-orthogonality, projection soundness, and $M(x - b) = 0$ kernel extraction.
  5. `SGE` elementary row-operation invariance, singleton (degree-1) leaf peeling kernel bijection, and doubleton (degree-2) column-merge kernel preservation.
  6. Exact **Zero-LA-Cost Harvest Floor Theorems**:
     - Integer AM-GM for $m = 2$ free-oracle zero-LA floor: $(B^2 + 2p)^2 \ge 8 p B^2 \implies C^2 \ge 8p$ (strictly exceeding generic and negation Pollard $\rho$ constants for every $p \ge 1$).
     - Honest non-oracle $m = 2$ zero-LA floor: $2p$ probing ops $\gg \sqrt{p}$.
     - Exact weighted AM-GM for $m = 3$ MITM (`4 C^3 >= 27 p^2`) and $m = 4$ MITM (`108 C^5 >= 3125 p^3`).
     - Universal arbitrary-arity $a$-table MITM zero-LA theorem: for EVERY $a \ge 1$, $B \ge 1$, $p \ge 1$, $C \ge \max(B^a, p / B^{a-1}) \implies C^{2a - 1} \ge p^a$, with strict super-$\sqrt{p}$ excess $2a > 2a - 1$.

## 2. Reproducibility, Determinism, & Pre-Registered Gates

- All PRNG seeds, curve parameters, dimensions, and rung counts are frozen in `SEEDS.json` in Commit 1 and never altered afterward.
- Native Rust crate enforces `#![forbid(unsafe_code)]`, zero external crate dependencies, `cargo clippy --all-targets -- -D warnings` (`0` warnings), and `cargo test --release < 2 s`.
- Final measurement runs via clean-tree `tools/benchrec.py` (`commit_dirty: false`, wall time `< 20 s`), verified by `otto audit --reverify` (exit `0`), `otto lint-prose REPORT.md` (exit `0`), and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
- Every empirical quantity is labeled `[pcc:unverified]` and zero `PCC-*` claims are minted.
