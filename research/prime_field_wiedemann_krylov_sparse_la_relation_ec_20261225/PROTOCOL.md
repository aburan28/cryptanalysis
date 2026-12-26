# Pre-Registered Protocol: Wiedemann Krylov Sparse Linear Algebra vs Cold Relation-Finding Bottleneck on Prime-Field `E(F_p)` (`PRIME-WIEDEMANN-KRYLOV-SPARSE-LA-VS-RELATION-BOTTLENECK-EC-20261225`)

**Study ID:** `PRIME-WIEDEMANN-KRYLOV-SPARSE-LA-VS-RELATION-BOTTLENECK-EC-20261225` (`EXP-PWIE-001`, Wave 106A)  
**Target:** Public synthetic prime-order elliptic curves $E(\mathbb{F}_p)$ (`12..18b` main ladder + `p in [101, 509]` full-rank audit) and prime-order multiplicative subgroups of $\mathbb{F}_p^*$ (`14..22b`); zero challenge curves, zero secret data.  
**Implementation Contract:** Zero-dependency `#![forbid(unsafe_code)]` Rust with exact `u128` modular arithmetic, exact sparse CSR Wiedemann Krylov + Berlekamp–Massey solver over $\mathbb{F}_N$, exact dense Gaussian elimination baseline, live $\mathbb{F}_p^*$ index calculus, live cold $E(\mathbb{F}_p)$ `m = 3` and `m = 4` `2+2` MITM relation finding, and live `W = 16` negation Pollard $\rho$ (`cargo test --release < 2 s`, native benchmark `< 3 s`, `benchrec < 20 s`), plus zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 150` constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`).

---

## 1. Scientific Question

In prime-field $E(\mathbb{F}_p)$ index calculus, where does the exact mathematical obstruction lie: **linear algebra** or **relation finding**?

Using **Wiedemann's Krylov + Berlekamp–Massey sparse linear-algebra solver** ($O(w \cdot B^2)$ field multiplications and $O(B)$ RAM vs $O(B^3)$ ops and $O(B^2)$ RAM for dense Gaussian elimination), we test and prove experimentally and formally that:
1. Sparse Wiedemann linear algebra IS ALREADY strictly sub-$\rho$ ($O(w \cdot B^2) = O(N^{2/5}) \ll O(N^{1/2})$) for $m = 4$ factor bases $B = \lceil N^{1/5} \rceil$, and powers a live end-to-end sub-$\rho$ $\mathbb{F}_p^*$ index-calculus solver (`OLS < 0.38 << 0.50`) because $\mathbb{F}_p^*$ rational reconstruction / small-prime smoothness harvests sparse relations cheaply (`[pcc:unverified]`).
2. On **cold prime-order $E(\mathbb{F}_p)$**, **100% of the obstruction lies strictly in the relation-finding step**: even with $O(w \cdot B^2)$ Wiedemann AND optimal $2+2$ MITM shared pair tables ($O(B^2)$ RAM), harvesting $B$ relations of weight $m = 3$ or $m = 4$ costs $B^2 + \Omega(N / B) \ge (27/4)^{1/3} N^{2/3} \gg \Omega(N^{1/2})$ (and $\Omega(N^{4/5})$ if $B$ is forced to $\lceil N^{1/5} \rceil$), completely dominating Wiedemann LA and losing to $O(1)$-RAM Pollard $\rho$ on all `28/28` cold curves (`[pcc:unverified]`).

---

## 2. Five Experimental & Formal Panels

### Panel 1 — Positive Control A: Live Zero-Dep Sparse Wiedemann Krylov + Berlekamp–Massey Mod-`N` Engine vs Dense `O(B^3)` GE

Across `24` singular weight-`4` sparse `B x B` systems over `60`-bit primes $N$ (`B in {16, 32, 48, 64, 96, 128}`, `4` systems per `B`):
- Construct exact rank-`(B - 1)` sparse CSR matrices `M` with `w = 4` nonzeros per row and a planted random nonzero right-nullvector `k_true` (`M * k_true == 0 mod N`).
- Solve each system with BOTH:
  1. **Live Sparse Wiedemann Krylov + Berlekamp–Massey:** Random invertible diagonal preconditioner $D$ ($A = D M$), sparse coordinate projection $u$, random initial vector $v_0$, scalar sequence $t_k = u^T A^{k+1} v_0 \bmod N$ ($k = 0 \dots 2B - 1$), exact $\mathbb{F}_N$ Berlekamp–Massey minimal polynomial $Q(x)$, and Horner evaluation $v_{\text{ker}} = Q(A) v_0$ (with zero-root descent if $Q(0) = 0$ and bounded retry cap `max_retries = 8`), verifying `M * v_ker == 0 mod N` and `v_ker != 0`.
  2. **Exact Dense `O(B^3)` Gaussian Elimination:** Full `B x B` dense matrix mod $N$, tracking exact `fmuls` and exact working memory bytes (`B^2 * 8` bytes vs CSR + Krylov vectors `O(B)` bytes).
- Verify `24/24` (`100.0%`) exact nullvector recovery, Wiedemann `fmuls` OLS slope vs `log2(B)` near `2.0`, dense GE OLS slope near `3.0`, and Wiedemann beating dense GE cleanly at `B = 96, 128` in both `fmuls` and RAM (`[pcc:unverified]`).

### Panel 2 — Positive Control B: Live End-to-End Sub-Rho `F_p^*` Index Calculus Powered by Live Sparse Wiedemann `O(w * B^2)`

Across `16` prime-order quadratic-residue subgroups of $\mathbb{F}_p^*$ (`b in {14, 16, 18, 20, 22}` with `[3, 3, 3, 3, 4]` safe primes $p = 2q + 1$, prime order $q \in (2^{b-1}, 2^b)$):
- Select small-prime factor base $\mathcal{B} = \{p_1, \dots, p_B\}$ scaling slowly with $b$ (`B = 5, 6, 7, 8, 10` for `b = 14, 16, 18, 20, 22`).
- Harvest `B + 1` sparse homogeneous relations via half-GCD rational reconstruction $g^r \equiv \pm u / v \pmod p$ ($|u|, |v| \le \sqrt{p}$), squaring to project into the order-$q$ subgroup $\text{QR}_p$ and eliminate signs, forming a sparse `(B + 1) x (B + 1)` singular matrix `M` over $\mathbb{F}_q$.
- Solve `M * v_ker == 0 mod q` using the **exact live Sparse Wiedemann engine** from Panel 1 to recover all factor-base discrete logs $L_i = \log_g(p_i^2) \bmod q$.
- Solve a cold target $h = g^k \bmod p$ via one smooth rational reconstruction $h \cdot g^s \equiv \pm u / v \pmod p$, verifying $g^{k_{\text{rec}}} \equiv h \pmod p$ on `16/16` (`100.0%`) instances.
- Compare `wiedemann_fmuls`, `ic_total_mod_ops` (`rel_mulmods + wiedemann_fmuls`), and `ic_total_all_ops` against matched `W = 16` Brent Pollard $\rho$ in $\mathbb{F}_p^*$ (`4` targets per subgroup = `64/64` verified solves), verifying `OLS < 0.38 << 0.50` and crossover beating Pollard $\rho$ (`[pcc:unverified]`).

### Panel 3A — Exact Relation-Finding vs Linear-Algebra Bottleneck Separation on Cold Prime-Order `E(F_p)`

Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`b in {12, 13, 14, 15, 16, 17, 18}`, `4` curves per bit-length):
- **Live Wiedemann LA only (`m = 4`, `B = ceil(N^{1/5})`):** Build a weight-`4` sparse singular `B x B` mod-`N` system on each curve, solve live via Wiedemann (`28/28` verified), and verify `OLS_la ~ 0.40 < 0.50` (**sub-$\rho$ linear algebra confirmed**).
- **Live Cold `m = 3` Relation Finding (`P_i ± P_j = ±Q_t`, optimal `B = ceil(N^{1/3})`):** Build the signed pair table `T = {x(P_i ± P_j) : 0 <= i < j < B}` (`B(B-1)` EC ops, `O(B^2)` RAM) and walk random $Q_t = [a_t]G + [b_t]Q$ until `B` genuine curve-verified relations are harvested; verify total EC ops scale with `OLS >= 0.65 >> 0.50` (`Theta(N^{2/3})`).
- **Live Cold `m = 4` `2+2` MITM Relation Finding (`P_1 ± P_2 ± P_3 ± P_4 = ±Q_t`):**
  1. At optimal `B = ceil(N^{1/3})`: build shared pair table `T` (`B(B-1)` EC ops, `O(B^2)` RAM) and probe `Q_t - S in T` until `B` genuine non-degenerate weight-`4` curve-verified relations are harvested; verify `OLS >= 0.65 >> 0.50` (`Theta(N^{2/3})`).
  2. At Wiedemann-optimal `B = ceil(N^{1/5})`: build shared pair table `T` and probe `Q_t - S in T` until `B` genuine weight-`4` relations are harvested; verify `OLS ~ 0.80` (`Omega(N^{4/5})`), blowing up past both Wiedemann LA and Pollard $\rho$.
- Verify on `28/28` (`100.0%`) cold curves that cold relation finding strictly exceeds both Wiedemann LA and `W = 16` negation Pollard $\rho$ (`[pcc:unverified]`).

### Panel 3B — Cold `E(F_p)` Relation-Matrix Full-Rank Audit (`p in [101, 509]`)

Across `16` small prime-order $E(\mathbb{F}_p)$ curves (`p in [101, 509]`):
- Form factor base $\{G, P_1, \dots, P_{B-1}\}$ with `B = ceil(p^{1/3})`.
- Harvest genuine cold `m = 3` curve relations $\pm P_i \pm P_j - [r]G = \mathcal{O}$.
- Audit exact $\mathbb{F}_N$ rank via Gaussian elimination, verifying **`16/16` (`100.0%`)** achieve exact full rank `B - 1` (zero rank collapse, requiring $\ge B - 1$ independent relations).
- Solve the resulting `B x B` sparse relation matrix on each curve with our **LIVE Sparse Wiedemann engine**, verifying exact recovery `[L_i]G == P_i` for every factor-base point on `16/16` (`100.0%`) curves (`[pcc:unverified]`).

### Panel 4 — End-to-End Head-to-Head Benchmarks

Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`):
- Run **`W = 16` negation Pollard $\rho$** (`4` cold targets per curve = `112/112` verified `[k_rec]G == Q` solves, `O(1)` RAM, `OLS ~ 0.50`), head-to-head against:
  - Live Wiedemann-powered $\mathbb{F}_p^*$ IC (`16/16`, `OLS < 0.38`),
  - Hypothetical Wiedemann-LA-only `E(F_p)` `m = 4` (`28/28`, `OLS ~ 0.40`),
  - Live cold `E(F_p)` `m = 3` MITM + Wiedemann IC (`28/28`, `OLS >= 0.65`),
  - Live cold `E(F_p)` `m = 4` `2+2` MITM + Wiedemann IC (`B = N^{1/3}` `OLS >= 0.65`, `B = N^{1/5}` `OLS ~ 0.80`).

### Panel 5 — Zero-Dependency Core Lean 4 Formalization

Formalize in `lean/WiedemannKrylovSparseLaRelationBottleneckEcWall.lean` (`leanprover/lean4:v4.34.1`, NO Mathlib, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`, **`>= 150` public constructive theorems**):
1. Exact Wiedemann nullvector extraction (`wiedemann_nullvec_from_minpoly`), diagonal preconditioning invariance, and sparse $O(w B^2)$ vs dense $O(B^3)$ crossover;
2. Exact oracle-vs-realistic bottleneck dichotomy: idealized $O(1)$-oracle $m = 4$ gives $W^5 \ge N^2$ ($W \sim N^{2/5} < N^{1/2}$), whereas realistic $m = 3$ and $m = 4$ $2+2$ MITM obey exact AM-GM $4 (B^2 + N / B)^3 \ge 27 N^2$ ($W \ge (27/4)^{1/3} N^{2/3} \gg N^{1/2}$ for every $B \ge 1$), and general $(k, m - k)$ MITM splits obey $W^{2k-1} \ge N^k$ (strictly worse than $N^{1/2}$ for every $k \ge 1$);
3. Full-rank necessity (`rank < B - 1` yields nullity $\ge 2$);
4. Concrete `secp256k1` (`N = 2^{256}`) certification: Wiedemann LA alone at $m = 4, B = 2^{52}$ costs $2^{106} < 2^{128}$ (`-22` bits below $\rho$), yet realistic $m = 3/4$ MITM relation finding + Wiedemann costs $> 2^{171}$ (`+43` bits worse than $\rho$, and $\ge 2^{204}$ / `+76` bits worse if forced to $B = 2^{52}$) (`[pcc:unverified]`).

---

## 3. Invalidation & Abort Rules

The study is invalidated if any of the following occurs:
- Any Panel 1 Wiedemann solve fails `M * v_ker == 0 mod N` or returns `v_ker == 0` (`< 24/24`).
- Any Panel 2 $\mathbb{F}_p^*$ IC solve fails `g^{k_rec} == h mod p` (`< 16/16`) or any $\mathbb{F}_p^*$ rho solve fails (`< 64/64`).
- Any Panel 3A curve relation fails exact affine curve-sum verification or Wiedemann LA check (`< 28/28`).
- Any Panel 3B curve fails exact full rank `B - 1` or Wiedemann `[L_i]G == P_i` recovery (`< 16/16`).
- Any Panel 4 `W = 16` negation Pollard $\rho$ solve fails `[k_rec]G == Q` (`< 112/112`).
- Any `sorry`, `axiom`, `native_decide`, or non-standard axiom appears in `lean/WiedemannKrylovSparseLaRelationBottleneckEcWall.lean`, or theorem count is `< 150`.
