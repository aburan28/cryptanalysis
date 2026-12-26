# Protocol: Prime-Field `E(F_p)` Elliptic Divisibility Sequences (`W_n`), Somos-4 / Ward Recurrences & 2D Stange Elliptic Nets `W(a, b) mod p` Barrier (`PRIME-ELLIPTIC-NET-EDS-SOMOS4-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-NET-EDS-SOMOS4-20261225`
- **Spec ID:** `EXP-PENE-001`
- **Wave:** Antigravity Wave 61C
- **Branch:** `research/prime-elliptic-net-eds-somos4-20261225`
- **Status:** Preregistered (Commit 1; `SEEDS.json` immutable thereafter)
- **PCC Hygiene:** Every empirical number, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Scientific Question & Threat Model

Every elliptic curve $E/\mathbb{F}_p: y^2 = x^3 + Ax + B$ equipped with a base point $P$ and target $Q = [k]P$ canonically generates:
1. A **1D Elliptic Divisibility Sequence (EDS)** $W_n = \psi_n(P) \bmod p$ obeying the exact nonlinear Somos-4 / Ward recurrence
   $$W_{m+n} W_{m-n} = W_{m+1} W_{m-1} W_n^2 - W_{n+1} W_{n-1} W_m^2, \qquad W_{n+2} W_{n-2} = W_2^2 W_{n+1} W_{n-1} - W_3 W_n^2,$$
   which recovers $x([n]P) = x(P) - W_{n-1} W_{n+1} / W_n^2 \bmod p$ and vanishes precisely at multiples of the order $N = \operatorname{ord}(P)$.
2. A **2D Stange Elliptic Net** $W(a, b) \bmod p$ generated from the 8 base values $W(1,0), W(2,0), W(3,0), W(4,0), W(0,1), W(1,1), W(2,1), W(-1,1)$ via Stange's exact 4-vector bilinear recurrence
   $$W(\mathbf{p}+\mathbf{q}+\mathbf{s})W(\mathbf{p}-\mathbf{q})W(\mathbf{r}+\mathbf{s})W(\mathbf{r}) + W(\mathbf{q}+\mathbf{r}+\mathbf{s})W(\mathbf{q}-\mathbf{r})W(\mathbf{p}+\mathbf{s})W(\mathbf{p}) + W(\mathbf{r}+\mathbf{p}+\mathbf{s})W(\mathbf{r}-\mathbf{p})W(\mathbf{q}+\mathbf{s})W(\mathbf{q}) = 0,$$
   which vanishes **if and only if** $[a]P + [b]Q = \mathcal{O}$ (i.e. $a + b k \equiv 0 \pmod N$).

In characteristic $0$ (over $E(\mathbb{Q})$), $W_n \in \mathbb{Z}$ satisfies exact divisibility ($m \mid n \implies W_m \mid W_n$) and quadratic canonical height growth ($\log |W_n| \sim \tfrac{1}{2}\hat{h}(P) n^2$), enabling $O(1)$ scalar recovery from $|W_k|$. On linear/degenerate nets $W_{\mathrm{lin}}(a, b) = c(a + kb) \bmod p$, every $r \times r$ matrix has exact rank $2/r$ and leaks $k$ in $O(1)$ via a $3 \times 3$ kernel. On linear-recurrence sequences like Fibonacci/Lucas mod $p$, Berlekamp–Massey collapses linear complexity to $L = 2$.

This preregistered study tests end-to-end whether **any** of these bilinear-recurrence, divisibility, linear-complexity, matrix-rank, or near-zero signals survives reduction to prime-order $E(\mathbb{F}_p)$, or whether prime-field elliptic nets strictly preserve the $\Omega(\sqrt{N})$ generic ECDLP barrier.

## 2. Experimental Design (4 Independent Panels)

All experimental code is implemented in a single zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, exact arbitrary-precision `BigInt` for char-0 + exact `u64`/`u128` $\mathbb{F}_p$ arithmetic for finite fields, zero mocks) plus a zero-dependency core Lean 4 (`v4.34.1`) formalization (`lean/`).

### Panel 1 — Positive Controls (3 Live Controls)
- **Control 1A (Char-0 `E(Q)` EDS Divisibility & $O(1)$ Height Scalar Recovery):**
  Minimal Cremona rank-1 curves `37a1` ($y^2 + y = x^3 - x$), `43a1` ($y^2 + y = x^3 + x^2$), and `53a1` ($y^2 + xy + y = x^3 - x^2$) with $P = (0, 0)$ ($W_1 = W_2 = 1$). Compute exact `BigInt` integer EDS terms $W_1, \dots, W_{48}$ via exact Ward doubling/odd-even recurrence.
  - Verify `100.0%` exact divisibility $m \mid n \implies W_m \mid W_n$ across all divisor pairs in `1..24` (`84` pairs per curve = `252/252`) and `1..48`.
  - Fit OLS $\log |W_n| \approx c \cdot n^2 + d$ on $n \in [5, 24]$ and on $n \in [5, 48]$ (verifying $R^2 > 0.999$ asymptotically on $n \in [5, 48]$ and recording $R^2$ on $n \in [5, 24]$).
  - Recover exact scalar $k$ from $|W_k|$ in $O(1)$ time via $\hat{k} = \operatorname{round}(\sqrt{\max(0, (\log|W_k| - d)/c)})$ refined over a fixed $O(1)$ radius-$4$ window (`<= 9` probes) for all $k \in \{5, \dots, 24\}$ (`60/60 = 100.0%` exact).
- **Control 1B (Lucas / Fibonacci Linear-Recurrence Mod $p$):**
  Across all `24` primes from Panel 2, run exact $\mathbb{F}_p$ Berlekamp–Massey on Fibonacci ($F_1=1, F_2=1$) and Lucas ($L_1=1, L_2=3$) sequences of length `256` and verify exact linear complexity $L = 2$ on `48/48` (`100.0%`) sequences.
- **Control 1C (Degenerate / Cuspidal / Anomalous Linear Net Mod $p$):**
  Across all `24` primes from Panel 3, form $W_{\mathrm{lin}}(a, b) = c(a + k b) \bmod p$ with random nonzero $c, k \in \mathbb{F}_p^*$.
  - Compute exact $\mathbb{F}_p$ Gaussian-elimination rank of every $r \times r$ submatrix ($a, b \in [0, r)$) for $r \in \{8, 16, 32, 64\}$ (`96/96` matrices) and verify exact rank `2 / r`.
  - Verify `24/24` (`100.0%`) exact $O(1)$ recovery of $k$ from the $3 \times 3$ augmented kernel / submatrix system.

### Panel 2 — 1D Prime-Field EDS `W_n mod p` (`24` Prime-Order Curves, `8..14b`)
Deterministic curve generation via `splitmix64-v1` from `SEEDS.json` (`24` prime-order short Weierstrass curves $E(\mathbb{F}_p)$ spanning `8..14b`, verified prime $p$ and prime $N = \#E(\mathbb{F}_p)$ via exact point counting / Baby-Step Giant-Step order verification and Miller–Rabin):
1. **Exactness & Ladder Parity:** Implement BOTH the $O(\log n)$ Shipsey–Stange 8-tuple binary EDS ladder AND sequential Ward/Somos-4 propagation for $W_1, \dots, W_{2N} \bmod p$:
   - Verify `100.0%` exact ladder-vs-sequential parity across sampled indices up to $2N$.
   - Verify `100.0%` exact rank of apparition ($W_n \equiv 0 \pmod p \iff N \mid n$ for $1 \le n \le 2N$).
   - Verify `100.0%` exact $x$-coordinate recovery $x([n]P) \equiv x(P) - W_{n-1} W_{n+1} / W_n^2 \pmod p$ for all $1 \le n < N$.
   - Verify `100.0%` exact Ward–Shipsey quasi-periodicity $W_{n+N} \equiv \alpha \cdot \beta^n \cdot W_n \pmod p$ for all $1 \le n \le N$, and record exact strict period $T = m \cdot N \ge N$ verified via the $O(\log T)$ ladder.
2. **Berlekamp–Massey Linear Complexity:**
   - Measure exact $\mathbb{F}_p$ Berlekamp–Massey linear complexity $L(W_1, \dots, W_{2M})$ at $M \in \{64, 128, 256, 512\}$ across all `24` curves, AND at full quasi-period $M = N$ (`2N` terms) across all `9` curves at `8..10b`.
   - Record $L(W_n) / M$ (predicting `1.000` whenever $M \le N$ and strict period $T > 2M$).
3. **Mod-$p$ Lifted-Divisibility Destruction:**
   - Lift $W_n \bmod p$ to canonical representatives in $\{0, \dots, p-1\}$ and test all divisor pairs $(m, d \cdot m)$ with $m \ge 2, d \ge 2, d \cdot m \le \min(N - 1, 512)$.
   - Compare exact divisibility rate `I[W_m | W_{dm}]`, nontrivial gcd rate `I[gcd(W_m, W_{dm}) > 1]`, and mean $\log \gcd(W_m, W_{dm})$ against matched uniform random pairs $(u, v) \in \{1, \dots, p-1\}^2$ via two-sample $Z$-scores (predicting $|Z| < 2.0$).

### Panel 3 — 2D Stange Elliptic Net `W(a, b) mod p` (`24` Prime-Order Curves, `10..18b`)
Deterministic generation of `24` prime-order short Weierstrass curves spanning `10..18b`:
1. **Exact 2D Net Construction & Zero-Locus Verification:**
   - Initialize the `8` canonical Stange base values $W(1,0), W(2,0), W(3,0), W(4,0), W(0,1), W(1,1), W(2,1), W(-1,1)$ directly from $P, Q, P+Q, P-Q$ (plus vertical seed $W(0,2..4), W(1,2)$ verified against Stange's exact base identities) and propagate via exact zero-safe 2D Stange recurrence (cross-relation + horizontal/vertical Somos-4 + $(2,3)$-shift zero fallback + direct ladder safety net).
   - **Planted Small-$k$ Verification (`24` curves):** Set $k_{\mathrm{plant}} = N - s$ ($s \in [3, 9]$) so nontrivial zeros $(s, 1), (2s, 2), \dots$ appear inside the $24 \times 24$ grid; verify `100.0%` exact zero-locus equivalence $W(a, b) \equiv 0 \pmod p \iff [a]P + [b]Q = \mathcal{O}$ and `100.0%` exact $x([a]P + [b]Q)$ recovery.
   - **Random-$k$ Full-Grid Verification (`9` curves at `10..12b`):** For random full-size $k$, verify `100.0%` exact zero-locus equivalence and $x([a]P + [b]Q)$ recovery across the $M \times M$ grid ($M = \lfloor\sqrt{N}\rfloor + 1$).
2. **Exact $\mathbb{F}_p$-Matrix Rank (`r in {8, 16, 32, 64}`):**
   - For random $Q = [k]P$ across all `24` curves, compute exact $\mathbb{F}_p$-rank of:
     - Raw $r \times r$ net matrix $M_{a,b} = W(a, b) \bmod p$ ($a, b \in [1, r]$, and verified on $[0, r)$),
     - Normalized $r \times r$ net matrix $\widetilde{M}_{a,b} = W(a, b) \cdot (W(a, 0) W(0, b))^{-1} \bmod p$ ($a, b \in [1, r]$).
   - Verify full rank `r / r` (zero rank deficiency, contrasting with `2 / r` in Control 1C).
3. **2D Stange-Net Zero-Search vs Matched $W = 16$ Pollard $\rho$ (`64/64` Verified Solves) & Near-Zero Uniformity Audit:**
   - Across `16` curves spanning `10..18b` $\times$ `4` random targets/curve (`64` matched instances):
     - Run exact **2D Stange-Net Zero-Search** over the Minkowski-guaranteed signed box $b \in [1, M-1], a \in [-(M-1), M-1]$ ($M = \lfloor\sqrt{N}\rfloor + 1$), stopping on the first nontrivial zero $W(a, b) = 0 \pmod p$, recovering $k = -a b^{-1} \bmod N$, and verifying $[k]P = Q$ (`64/64` verified). Record exact net evaluations and field ops.
     - Run matched **$W = 16$ cycle-free Pollard $\rho$** (Brent cycle detection, affine/Montgomery-comparable EC steps + `ops30` accounting, verifying $[k]P = Q$ on `64/64` instances).
     - Compare OLS $\log(\text{work})$ vs $\log N$ slopes (predicting $\approx 1.00$ for 2D Stange-net grid search vs $\approx 0.50$ for Pollard $\rho$, i.e. $\Omega(\sqrt{N})$ worse!).
   - **Near-Zero Uniformity Audit (`d in {1, 2, 3, 4, 5}`):**
     - Around the first nontrivial zero $(a_0, b_0)$ of each of the `64` targets, sample all nonzero net entries $W(a, b) \bmod p$ at $L_\infty$ distance $d = \max(|a - a_0|, |b - b_0|) \in \{1, 2, 3, 4, 5\}$.
     - Test mean normalized residue $u = W(a, b) / p$ against $\mathbb{E}[u] = 0.5, \operatorname{Var}(u) = 1/12$ and small-residue rate $\Pr[u < 0.1]$ against $0.1$ via exact $Z$-scores (predicting $|Z| < 2.0$ across all distances).

### Panel 4 — Constructive Lean 4 (`v4.34.1`) Formal Verification
Zero-dependency core Lean 4 library `lean/EllipticNetEdsSomos4.lean` (`leanprover/lean4:v4.34.1`, `>= 55` proved theorems, `0 sorry`, `0 native_decide`, standard axioms only, `lake build < 15 s`), proving:
1. Ward–Shipsey quasi-periodicity induction, Somos-4 scale invariance, and rank-of-apparition period lower bound $T \ge N$.
2. 2D Stange quadratic-form scale invariance and exact zero-locus equivalence $W(a, b) = 0 \iff a + b k \equiv 0 \pmod N$.
3. Sub-$\sqrt{N}$ empty-box barrier (dense zero-free key count $\ge N - 1 - 2(M-1)^2$ whenever $2M^2 < N$) and exact Pigeonhole/Minkowski $M^2 > N$ zero existence & $\Omega(N)$ grid lower bound.
4. Rank-2 linear-net collapse ($\det_3 = 0$, $O(1)$ scalar recovery, Lucas/Fibonacci Hankel $\det_3 = 0$) vs diagonal-normalization rank preservation.
5. Char-0 exact divisibility & height monotonicity vs exact mod-$p$ divisibility and $\gcd$-inheritance destruction (residue surjectivity mod prime $p$).

## 3. Integrity & Invalidation Rules

Any of the following invalidates the study and halts reporting:
1. Any char-0 divisibility check fails on `37a1`, `43a1`, or `53a1`.
2. Any discrepancy between the $O(\log n)$ Shipsey–Stange ladder, sequential Ward/Somos-4, exact elliptic curve $x([n]P)$, or Ward–Shipsey quasi-periodicity on any Panel 2 curve.
3. Any discrepancy between $W(a, b) = 0 \pmod p$ and $[a]P + [b]Q = \mathcal{O}$ or $x([a]P + [b]Q)$ on any Panel 3 curve.
4. Any failed $[k_{\mathrm{rec}}]P == Q$ verification in the `64` Stange-net zero-searches or `64` matched Pollard $\rho$ solves.
5. Any `sorry`, custom `axiom`, or `native_decide` in `lean/EllipticNetEdsSomos4.lean`, or `commit_dirty: true` in the `benchrec` record.
