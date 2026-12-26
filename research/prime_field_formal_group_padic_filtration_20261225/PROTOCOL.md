# Protocol: Elliptic Formal Group Law $\hat{E}(p\mathbb{Z}_p)$, Exact $p$-Adic Filtration & Formal Logarithm $\log_{\hat{E}}(z)$ — Anomalous Collapse vs Ordinary One-Time-Pad Wall (`PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225`)

- **Study ID:** `PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225`
- **Expspec ID:** `EXP-PFGH-001`
- **Branch:** `research/prime-formal-group-padic-filtration-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` theorems, `0 sorry`), synthetic prime-field anomalous and ordinary curves only.

## 1. Core Scientific Question

Let $E/\mathbb{F}_p$ be an elliptic curve of prime order $N = \#E(\mathbb{F}_p)$ ($p \ge 2^{11}$), with generator $G$ and target $Q = [k]G$. Lifting $E, G, Q$ to $\tilde{E}(\mathbb{Z}/p^m\mathbb{Z})$ ($m \in \{2, 3, 4\}$) produces an unknown formal-group kernel offset $U \in E_1(\mathbb{Z}/p^m\mathbb{Z})$ satisfying $\tilde{Q} = [k]\tilde{G} + U$. Multiplying by $N$ places all terms into the formal-group kernel $E_1(\mathbb{Z}/p^m\mathbb{Z})$, where the exact formal logarithm $\log_{\hat{E}}: E_1(\mathbb{Z}/p^m\mathbb{Z}) \xrightarrow{\sim} (p\mathbb{Z}/p^m\mathbb{Z}, +)$ gives:
$$\log_{\hat{E}}([N]\tilde{Q}) \equiv k \cdot \log_{\hat{E}}([N]\tilde{G}) + N \cdot \log_{\hat{E}}(U) \pmod{p^m}.$$
Dividing by $p$ yields $q \equiv k \cdot g + N \cdot u \pmod{p^{m-1}}$. We investigate rigorously:

- **Q1 (Positive Control A — Formal Group Law & Live Anomalous Collapse):** Does our zero-dep exact $\mathbb{Z}/p^m\mathbb{Z}$ (`m = 2, 3, 4`) projective curve arithmetic, Hensel lifter, and invariant-differential formal logarithm $\log_{\hat{E}}(z)$ verify `2,400/2,400` (`100.0%`) exact formal-log additivity mod $p^4$ (including nontrivial general-Weierstrass nonlinear terms where raw uniformizer $z$ fails additivity!), shatter `24/24` genuine anomalous curves (`#E(F_p) = p`, `12b..26b`) in $O(\log p)$ (`OLS < 0.10 << 0.50`) beating matched $W=16$ $\langle -1\rangle$-Pollard rho by orders of magnitude, and achieve `240/240` (`100.0%`) lift invariance across `10` random Hensel lifts per curve `[pcc:unverified]`?
- **Q2 (Positive Control B — Planted Zero-Offset Lift on Ordinary Curves):** On `28` cold ordinary prime-order curves (`#E = N != p`, `12b..18b`), if an oracle supplies the exact consistent zero-offset lift $\tilde{Q} = [k]\tilde{G} \bmod p^4$ ($U = \mathcal{O}$), does $\log_{\hat{E}}([N]\tilde{Q}) \cdot \log_{\hat{E}}([N]\tilde{G})^{-1} \bmod p$ recover exact `k` on `28/28` (`100.0%`) curves in $O(\log p)$ (`OLS < 0.10 << 0.50`) — isolating the single term $N \cdot \log_{\hat{E}}(U)$ as the sole obstruction `[pcc:unverified]`?
- **Q3 (Core Cold Ordinary $p$-Adic One-Time-Pad & Higher-Precision Underdetermination):** On the same `28` cold ordinary curves (`gcd(N, p) = 1`), does an independent Hensel lift $\tilde{Q}$ yield `0/28` exact recoveries across `p^2, p^3, p^4`, `100.0%` exact affine bijection under $x(\tilde{Q}) \mapsto x(\tilde{Q}) + c p$ (`20/20` distinct shifted residues per curve), zero leakage (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits vs `1.0000` on controls) across `28,000` canonically lifted cold targets, and zero higher-digit (`p^2, p^3`) leakage `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks & Lifted-Walk Overhead):** Comparing `anomalous_formal_log_smart`, `planted_zero_offset_padic_log`, `cold_pollard_rho_w16_neg` (`112/112` verified), `cold_padic_formal_log_probe` (`0/28`), and `padic_lifted_rho_w16` (`112/112` verified in $E(\mathbb{Z}/p^2\mathbb{Z})$), does lifting Pollard rho into $E(\mathbb{Z}/p^2\mathbb{Z})$ leave the `~0.50` scaling exponent unchanged while imposing a strict `> 4x` arithmetic overhead `[pcc:unverified]`?
- **Q5 (Zero-Dependency Core Lean 4 Formalization):** Can we machine-check the exact Anomalous $p^2$-Cancellation Theorem, Ordinary $p$-Adic One-Time-Pad Bijection Theorem, Higher-Precision $p^m$ Underdetermination Theorem, Canonical-Lift Torsion Annihilation Theorem, and Formal-Group Filtration Closure in `lean/FormalGroupPadicFiltrationWall.lean` (`>= 105` public theorems, `0 sorry`, `< 15 s`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Formal Group Law & Anomalous Collapse (`24` Curves `12b..26b`)

### 2.1 Anomalous Curve Corpus (`24` Curves, `12b..26b`)
Using class-number-1 CM discriminants $D \in \{-11, -19, -43, -67, -163\}$ (where $|D| \equiv 3 \pmod 8$ ensures $p = (1 + |D|v^2)/4$ is odd for every odd $v$), deterministically sample `24` prime-field anomalous curves across bit-lengths:
`[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 22, 23, 24, 25, 26]`.
For each prime $p = (1 + |D|v^2)/4$, construct $E_j: y^2 = x^3 + 3 c x + 2 c$ ($c = j_D/(1728 - j_D) \bmod p$) and select the twist ($E_j$ or $E_j^{(d)}$) satisfying $[p]G = \mathcal{O}$ for non-identity $G \in E(\mathbb{F}_p)$ (which by Hasse's bound proves $\#E(\mathbb{F}_p) = p$).

### 2.2 Exact $\mathbb{Z}/p^m\mathbb{Z}$ Arithmetic & Formal Logarithm Verification
- Exact `u128` + 256-bit modular reduction (`mul_mod_u128` handling $p^4 \le 2^{104} < 2^{112}$ with fast path for $m = 2$).
- Complete projective Renes–Costello–Batina (RCB) addition law on short Weierstrass $E(\mathbb{Z}/p^m\mathbb{Z})$ (`m = 2, 3, 4`), exception-free on every odd-order curve (no $\mathbb{F}_p$-rational 2-torsion).
- Exact quadratic Hensel lifting of $(x_0, y_0) \in E(\mathbb{F}_p)$ to $(x, y) \in E(\mathbb{Z}/p^m\mathbb{Z})$ for arbitrary $x \equiv x_0 \pmod p$.
- Exact invariant-differential formal logarithm $\log_{\hat{E}}(z) = \sum_{j\ge 1} c_j z^j / j \bmod p^4$ computed BOTH on short Weierstrass $E$ and on its explicitly isomorphic general-Weierstrass model $E': y'^2 + 2 x' y' + 2 y' = x'^3 - x'^2 + (A - 2)x' + (B - 1)$ (where $c_1 = 1, c_2 = 2, c_3 = 3$ are all nonzero mod $p$, so raw uniformizer $z'$ fails additivity mod $p^4$ while $\log_{\hat{E}'}(z') = z' + z'^2 + z'^3 \bmod p^4$ matches $F_{E'}(z'_1, z'_2)$ and achieves exact `2,400/2,400` additivity across `100` kernel pairs per curve!).
- Live Smart formal-group attack on all `24` curves: recover $k_{\text{rec}} = (\log_{\hat{E}}([p]\tilde{Q}) / p) \cdot (\log_{\hat{E}}([p]\tilde{G}) / p)^{-1} \bmod p$ (shifting $\tilde{B} \leftarrow \tilde{B} + p$ if canonical lift $g \equiv 0 \pmod p$ occurs), verify `[k_rec]G == Q` (`24/24`), verify lift invariance across `10` distinct random Hensel lifts $\tilde{Q}$ per curve (`240/240`), and benchmark directly against matched $W = 16$ $\langle -1\rangle$-Pollard rho (`24/24` verified).

## 3. Panel 2: Positive Control B — Planted Zero-Offset Lift on `28` Ordinary Prime-Order Curves (`12b..18b`)

Deterministically sample `28` ordinary prime-order curves (`4` per bit-length `12..18b`), with $N = \#E(\mathbb{F}_p)$ prime, $N \ne p$ ($\gcd(N, p) = 1$), $j(E) \notin \{0, 1728\}$, verified by exact Hasse-BSGS point counting and Miller–Rabin primality.
For each curve, form the oracle consistent lift $\tilde{Q}_{\text{zero}} = [k_{\text{secret}}]\tilde{G} \in \tilde{E}(\mathbb{Z}/p^4\mathbb{Z})$ ($U = \mathcal{O}$). Compute $r = (\log_{\hat{E}}([N]\tilde{Q}_{\text{zero}})/p) \cdot (\log_{\hat{E}}([N]\tilde{G})/p)^{-1} \bmod p$, lift to $[1, N-1]$ (checking $r$ and $r + p$ when $N > p$), and verify exact `[k_rec]G == Q` (`28/28`) and $O(\log p)$ scaling (`OLS < 0.10 << 0.50`).

## 4. Panel 3: Core Cold Ordinary $p$-Adic One-Time-Pad & Higher-Precision Audit (`28` Curves, `p^2, p^3, p^4`)

- **3A. Random-Lift Uniformity & Affine Shift Bijection (`28 x 20 = 560` lifts + `28 x 20 = 560` affine shifts + `28,000` cold targets):**
  - On each of the `28` ordinary curves, test `20` independent random Hensel lifts $\tilde{Q}$ at precisions $p^2, p^3, p^4$: record exact recovery count (`0/28` on cold canonical lift, `0/560` on random lifts up to $1/p$ coincidence).
  - Perturb $x(\tilde{Q}) \mapsto x(\tilde{Q}) + c \cdot p$ for $c \in \{0, \dots, 19\}$: verify `20/20` distinct uniformly spaced residues $r_c = (r_0 + c \cdot \Delta r) \bmod p$ on all `28/28` curves (`560/560`, `100.0%` exact affine bijection!).
  - Across `28` curves $\times$ `1,000` cold targets (`28,000` total) lifted canonically ($0 \le x(\tilde{Q}) < p$), compute ROC `AUC` of normalized score $r/p$ predicting binary label $y = \mathbf{1}[(k \bmod p) \ge p/2]$, and Miller–Madow bias-corrected 1-bit mutual information `MI_bc` between $\mathbf{1}[r \ge p/2]$ and $\mathbf{1}[(k \bmod p) \ge p/2]$, contrasting directly against anomalous & zero-offset controls (`AUC = 1.0000`, `MI_bc = 1.0000` bits).
- **3B. Higher-Precision `p^3, p^4` & Multi-Lift Digit Independence:**
  - Compute exact $r^{(m)}(\tilde{Q}) = (\log_{\hat{E}}([N]\tilde{Q})/p) \cdot (\log_{\hat{E}}([N]\tilde{G})/p)^{-1} \bmod p^{m-1}$ for $m \in \{2, 3, 4\}$.
  - Verify `0/28` cold recoveries at $p^2$, $p^3$, and $p^4$, and measure `AUC` & `MI_bc` on higher $p$-adic digits $d_2 = \lfloor r^{(3)} / p \rfloor \bmod p$ and $d_3 = \lfloor r^{(4)} / p^2 \rfloor \bmod p$ across `5,600` (`28 x 200`) targets, plus confirm that averaging `20` random lifts modulo $p$ fails (`0/28`).

## 5. Panel 4: End-to-End Live Benchmarks (`28` Ordinary + `24` Anomalous Curves)

Compare five engines under a unified counted arithmetic model (`ops30 = fmul + 30 * finv` for $\mathbb{F}_p$ and $\mathbb{Z}/p^m\mathbb{Z}$ ring multiplications/inversions + wall time):
1. `anomalous_formal_log_smart` (`24/24` anomalous curves `12b..26b`),
2. `planted_zero_offset_padic_log` (`28/28` ordinary curves `12b..18b`),
3. `cold_pollard_rho_w16_neg` (`28` ordinary curves $\times$ `4` seeds = `112/112` verified, $W = 16$ $\langle -1\rangle$-Pollard rho, $O(1)$ RAM),
4. `cold_padic_formal_log_probe` (`28` ordinary curves at `p^2, p^3, p^4` -> `0/28` recoveries),
5. `padic_lifted_rho_w16` (`28` ordinary curves $\times$ `4` seeds = `112/112` verified, identical $W = 16$ $\langle -1\rangle$-rho stepped in $E(\mathbb{Z}/p^2\mathbb{Z})$ -> same `~0.50` exponent with strict `> 4x` arithmetic overhead).

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

- File: `lean/FormalGroupPadicFiltrationWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 105` public theorems, `0 sorry`, `< 15 s` build, standard axioms only).
- Machine-checks: (1) Anomalous $p^2$-Cancellation & Lift Invariance, (2) Ordinary $p$-Adic One-Time-Pad Bijection & Uniformity, (3) Higher-Precision $p^m$ Underdetermination & Digit Independence, (4) Canonical-Lift Torsion Annihilation, (5) Formal-Group Filtration Closure & Valuation Algebra, and (6) Zero-Offset Positive Control & Lifted-Walk Overhead Domination.

## 7. Invalidating & Censoring Conditions
- Any formal-log additivity discrepancy in the `2,400` kernel pairs invalidates Panel 1.
- Any failed `[k_rec]G == Q` on anomalous (`24/24`), zero-offset (`28/28`), anomalous rho (`24/24`), cold ordinary rho (`112/112`), or lifted rho (`112/112`) invalidates the corresponding panel.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
