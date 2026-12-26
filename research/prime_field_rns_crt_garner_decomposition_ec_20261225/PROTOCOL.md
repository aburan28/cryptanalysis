# Protocol — Wave 107A: Residue Number System (`RNS`), Chinese Remainder Theorem (`CRT`) & Garner Decomposition Wall on Prime-Order `E(F_p)` (`PRIME-RESIDUE-NUMBER-SYSTEM-CRT-GARNER-DECOMPOSITION-EC-WALL-20261225`)

- **Study ID:** `PRIME-RESIDUE-NUMBER-SYSTEM-CRT-GARNER-DECOMPOSITION-EC-WALL-20261225` (`EXP-PRNS-001`)
- **Branch:** `research/prime-rns-crt-garner-decomposition-ec-20261225`
- **Seeds Manifest:** `SEEDS.json` (immutable after Commit 1; deterministic `splitmix64-v1` streams)
- **Evidence Hygiene:** Every empirical quantity, ratio, Z-score, exponent, and conclusion will be tagged `[pcc:unverified]`. Zero `PCC-*` claims will be minted.

## 1. Scientific Question

Residue Number Systems (`RNS`), the Chinese Remainder Theorem (`CRT`), and Garner mixed-radix reconstruction decompose large integer and modular computations into independent small-modulus channels:

1. **Group-order CRT decomposition (Pohlig–Hellman):** When $\#E(\mathbb{F}_p) = N = \prod q_i^{e_i}$ is smooth, the group isomorphism $E(\mathbb{F}_p) \cong \bigoplus_i E(\mathbb{F}_p)[q_i^{e_i}]$ reduces ECDLP to $O(\sum_i e_i \sqrt{q_i})$ work followed by exact Garner reconstruction of $k \bmod N$.
2. **Coordinate-level RNS arithmetic:** Any field element $a \in \mathbb{F}_p$ can be represented redundantly as $(a \bmod m_1, \dots, a \bmod m_r)$ for pairwise coprime moduli satisfying $M = \prod_{j=1}^r m_j > 2 p^2$, enabling carry-free parallel channel additions and multiplications followed by exact Garner mixed-radix reconstruction in $\mathbb{Z}$ and reduction modulo $p$.
3. **Naive integer-lift coordinate reduction:** Lifting affine coordinates $(x(P), y(P)) \in [0, p-1]^2 \subset \mathbb{Z}^2$ and reducing modulo small primes $m_i < p$ attempts to induce a curve map $E(\mathbb{F}_p) \to E(\mathbb{F}_{m_i})$.

We test rigorously whether **any** of these three CRT / RNS / Garner decompositions can break prime-order $E(\mathbb{F}_p)$ ECDLP below the generic $\Omega(\sqrt{N})$ Pollard rho barrier—or whether (a) prime-order indivisibility forces $E(\mathbb{F}_p)/q E(\mathbb{F}_p) = \{\mathcal{O}\}$, (b) zero ring homomorphisms $\mathbb{Z}/p\mathbb{Z} \not\to \mathbb{Z}/m_i\mathbb{Z}$ for $\gcd(p, m_i) = 1$ cause catastrophic carry-wrap breakdown under naive lift reduction, and (c) exact RNS/Garner coordinate arithmetic is a representation isomorphism that leaves the exact Pollard rho collision step index invariant (`1.000000x` parity) while adding positive channel/reconstruction overhead.

## 2. Experimental Design (Strict 5-Panel Structure)

All computations run in a single deterministic, zero-dependency, `#![forbid(unsafe_code)]` Rust crate (`native/`) consuming `SEEDS.json` (`cargo clippy --all-targets -- -D warnings` `0` warnings, `timeout 15 cargo test --release` `< 2 s`, clean-tree `benchrec` wall time `< 5 s`).

### Panel 1 — Positive Control A: Composite-Order `E(F_p)` Group-Order CRT / Garner Pohlig–Hellman (`24` Smooth-Order Curves `12..20b`)

- Generate `24` elliptic curves $E(\mathbb{F}_p)$ across `12..20b` (`3` curves each at `12, 13, 14, 15, 16, 17, 18, 20b`) equipped with a base point $G$ of smooth composite order $N = \prod q_i^{e_i}$ satisfying $q_{\max} \le 37$ and at least `3` distinct prime factors.
- On each curve, solve a random target $Q = [k]G$ via:
  - **Exact Pohlig–Hellman + Garner CRT reconstruction** (lifting each prime-power component $k \bmod q_i^{e_i}$ via subgroup projection + BSGS and reconstructing $k \bmod N$ via Garner mixed-radix CRT), AND
  - **Full-order `W = 16` negation Pollard rho** on the identical `(E, G, Q)` instance.
- Verify **`24/24` (`100.0%`)** exact `[k_rec]G == Q` solves for both solvers, sub-rho Pohlig–Hellman OLS step slope `<< 0.50`, full-order Pollard rho OLS slope `~ 0.50`, and strong step/op speedup of CRT/Garner Pohlig–Hellman over full-order Pollard rho.

### Panel 2 — Positive Control B: Exact Coordinate-Level `RNS` / Garner Modular Arithmetic on `F_p` & `E(F_p)` (`24` Primes `12..18b`)

- Across `24` prime-order curves $E(\mathbb{F}_p)$ (`12..18b`), construct an exact multi-channel RNS basis $m_1, \dots, m_r$ (smallest prefix of pairwise coprime moduli from `SEEDS.json` coprime to $p$ with $M = \prod_{j=1}^r m_j > 2 p^2$) and exact Garner mixed-radix reconstruction back to $\mathbb{Z}$ followed by mod-$p$ reduction.
- Verify:
  - **`24,000/24,000` (`100.0%`)** exact field arithmetic parity (`1,000` random `(a, b)` pairs per prime) for `(a + b) mod p`, `(a - b) mod p`, and `(a * b) mod p` between RNS/Garner and native `u128` $\mathbb{F}_p$;
  - **`2,400/2,400` (`100.0%`)** exact elliptic-curve point addition and scalar multiplication parity (`100` operations per curve) between RNS-backed $E(\mathbb{F}_p)$ and native $E(\mathbb{F}_p)$.

### Panel 3A — Cold Prime-Order `E(F_p)` Group-Order Indivisibility & RNS-Channel Zero-Information Wall (`28` Cold Curves `12..18b`, `28,000` Targets)

- Generate `28` cold non-CM prime-order $E(\mathbb{F}_p)$ curves (`4` curves at each bitwidth `12..18b`, prime $N = \#E(\mathbb{F}_p) \neq p$, $j \notin \{0, 1728\}$).
- **Group-order indivisibility (`420` curve–modulus pairs):** Across all `28` curves and `15` small primes $q \in \{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47\}$, verify **`420/420` (`100.0%`)** satisfy $\gcd(N, q) = 1$ and verify explicitly that $[q]: E(\mathbb{F}_p) \to E(\mathbb{F}_p)$ is a bijection with explicit inverse $[q^{-1} \bmod N]$, so $E(\mathbb{F}_p)/q E(\mathbb{F}_p) = \{\mathcal{O}\}$ (**`0/28`** non-trivial CRT quotients, **`0/28`** Pohlig–Hellman splits).
- **RNS-channel zero-information wall (`28,000` targets):** Across `1,000` cold targets $Q = [k]G$ per curve (`28,000` total) and residue channels $m_j \in \{3, 5, 7, 11, 13, 17\}$, measure:
  - exact match rates $\Pr[x(Q) \bmod m_j == k \bmod m_j]$ and $\Pr[y(Q) \bmod m_j == k \bmod m_j]$ vs null $1/m_j$,
  - bias-corrected mutual information $\mathrm{MI}_{\text{bc}}(x(Q) \bmod m_j;\, k \bmod m_j)$ and $\mathrm{MI}_{\text{bc}}(y(Q) \bmod m_j;\, k \bmod m_j)$ (Miller–Madow) and $\chi^2$ Z-scores,
  - `ROC-AUC` predicting `LSB(k)` from `x(Q) mod m_j` and `y(Q) mod m_j` with exact Mann–Whitney Z-scores.
  - Verify **`0/28`** leaking curves (`mean ROC-AUC ~ 0.50`, `MI_bc ~ 0`, exact match rates `~ 1/m_j`, `max |Z| < 3.5`).

### Panel 3B — Naive Ring-Lift Coordinate Reduction `E(Z/pZ) -/-> E(Z/m_i Z)` Homomorphism Breakdown Wall (`28` Cold Curves, `28,000` Targets)

- Across the same `28` cold curves and `28,000` targets (`1,000`/curve), lift affine coordinates `G = (x_G, y_G)`, `Q = (x_Q, y_Q)` into $\mathbb{Z}^2$ and reduce modulo every small prime $m_i \in \{5, 7, 11, 13, 17\}$ for which the reduced Weierstrass curve $E_{m_i}: y^2 = x^3 + (a \bmod m_i)x + (b \bmod m_i)$ over $\mathbb{F}_{m_i}$ is non-singular ($\Delta \not\equiv 0 \pmod{m_i}$).
- Test both:
  1. **Reduced curve membership:** whether $(x(Q) \bmod m_i, y(Q) \bmod m_i) \in E(\mathbb{F}_{m_i})$, and
  2. **Scalar-multiplication homomorphism:** whether $(x([k]G) \bmod m_i, y([k]G) \bmod m_i) == [k](G \bmod m_i)$ on $E(\mathbb{F}_{m_i})$ (including conditioned on instances where $G \bmod m_i \in E(\mathbb{F}_{m_i})$).
- Verify catastrophic carry-wrap breakdown (`> 90%` mismatch rate on **`28/28`** curves across `28,000` targets; **`0/28`** curves admit CRT-lift solves) caused by the absence of any ring homomorphism $\mathbb{Z}/p\mathbb{Z} \to \mathbb{Z}/m_i\mathbb{Z}$ for $\gcd(p, m_i) = 1$.

### Panel 4 — E2E Head-to-Head Benchmark: Native vs Exact RNS-Backed `W = 16` Negation Pollard Rho (`112` Targets Across `28` Cold Curves)

- Across all `28` cold prime-order curves (`12..18b`, `4` targets/curve = `112` targets), run identical `W = 16` negation Pollard rho (canonical `<-1>`-quotient Teske walk + Brent cycle detection, identical walk seeds and partition function) backed by:
  1. **Native `u128` $\mathbb{F}_p$ arithmetic**, and
  2. **Exact multi-channel RNS/Garner $\mathbb{F}_p$ arithmetic**.
- Verify **`112/112` (`100.0%`)** exact `[k_rec]G == Q` solves for BOTH arms, **exact `1.000000x` step-count identity** (`112/112` exact step parity, `Welch Z = 0.0000`, `OLS slope ~ 0.50`, `O(1)` working memory `< 1 KiB`), and report the exact wall-clock and RNS-channel/Garner overhead per step (`0/28` cold CRT/RNS sub-rho solves).

### Panel 5 — Pure Core Lean 4 Formalization (`lean/RnsCrtGarnerDecompositionEcWall.lean`)

- Zero external dependencies (`leanprover/lean4:v4.34.1`, NO Mathlib), **`>= 165`** public constructive theorems, **`0` `sorry`**, **`0` custom axioms**, **`0` `native_decide`**, axioms strictly within `[propext, Quot.sound]`, `timeout 15 lake build`:
  1. Exact constructive 2-modulus & 3-modulus CRT & Garner mixed-radix reconstruction bijections and exact RNS mod-$p$ arithmetic parity for $M > 2 p^2$;
  2. Exact prime-order indivisibility theorem: for prime $N$ and $1 < d < N$, $\gcd(N, d) = 1$ and $k \mapsto d \cdot k \bmod N$ is a bijection (`0` non-trivial quotients, zero Pohlig–Hellman split);
  3. Exact zero-ring-homomorphism obstruction: for distinct primes $p \neq q$ (and any coprime $p, m$ with $m > 1$), there is NO ring homomorphism $f: \mathbb{Z}/p\mathbb{Z} \to \mathbb{Z}/q\mathbb{Z}$ sending $1 \mapsto 1$ (since $0 = f(p \cdot 1) = p \bmod q \neq 0$);
  4. Exact representation-invariance theorem: any bijection $\iota: \mathbb{F}_p \xrightarrow{\sim} R$ transporting the field/curve operations leaves the exact Pollard-rho trajectory and collision step index invariant (`1.0x` parity);
  5. Concrete `secp256k1` theorems (exact prime order coprime to all small primes $q \le 97$, zero ring homomorphisms $\mathbb{F}_{p_{\text{secp}}} \to \mathbb{F}_q$ for all $q < p_{\text{secp}}$).

## 3. Invalidation & Censoring Rules

- Any Panel 1 Pohlig–Hellman or Pollard rho solve failing `[k_rec]G == Q` (`< 24/24`) invalidates Panel 1.
- Any Panel 2 RNS/Garner parity mismatch (`< 24,000/24,000` field or `< 2,400/2,400` curve) invalidates Panel 2.
- Any Panel 3A cold curve failing primality or $\gcd(N, q) = 1$ (`< 420/420`) invalidates Panel 3A.
- Any Panel 4 Pollard rho solve failing `[k_rec]G == Q` (`< 112/112`) or breaking `112/112` native-vs-RNS step parity invalidates Panel 4.
- Any `sorry`, custom `axiom`, `native_decide`, or `Classical.choice` dependency invalidates Panel 5.
- Clean-tree `benchrec` wall time must remain `< 20 s` (`< 5 s` target) with `commit_dirty: false`.
