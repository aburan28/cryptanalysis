# Protocol: Prime-Field `E(F_p)` Jet-Space / Dual-Number Deformations `E_eps(F_p[eps]/(eps^k))`, Kodaira–Spencer Splitting & Equal- vs Mixed-Characteristic Barrier (`PRIME-JETSPACE-KODAIRA-SPENCER-20261225`)

- **Study ID:** `PRIME-JETSPACE-KODAIRA-SPENCER-20261225`
- **Expspec ID:** `EXP-PJKS-001`
- **Branch:** `research/prime-jetspace-kodaira-spencer-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

We investigate whether lifting a prime-order elliptic curve $E / \mathbb{F}_p$ into equal-characteristic $k$-jet / dual-number rings $R_k = \mathbb{F}_p[\varepsilon]/(\varepsilon^k)$ ($k \in \{2, 3, 4\}$) — either trivially ($E(R_k)$) or via non-trivial Kodaira–Spencer deformations $E_\varepsilon : y^2 = x^3 + (A_0 + \varepsilon A_1 + \dots) x + (B_0 + \varepsilon B_1 + \dots)$ with non-vanishing Kodaira–Spencer invariant $\mathrm{KS}(E_\varepsilon) \propto 3 B_0 A_1 - 2 A_0 B_1 \not\equiv 0 \pmod{p}$ — leaks discrete logarithms, breaks anomalous curves, yields improved index-calculus factor bases, or simplifies Semaev $S_3$ polynomial systems on prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`:

- **Q1 (Infinitesimal Jet Subgroup $E_1(R_k)$ `O(1)` DLP & Anomalous Mixed- vs Equal-Characteristic Dichotomy):**
  - On `24` prime-order curves (`14..22b`, $k \in \{2, 3, 4\}$), does exact complete projective (Renes–Costello–Batina) arithmetic on $E_\varepsilon(R_k)$ satisfy all group axioms across `>= 10,000` tuples, and does the exact truncated formal-group logarithm $\log_E(t) \bmod \varepsilon^k$ ($t = -X/Y$) recover `100.0%` of $E_1(R_k)$ discrete logarithms in $O(1)$ time while confirming $[p]u = O$ for every $u \in E_1(R_k)$ `[pcc:unverified]`?
  - On `16` anomalous curves `#E(F_p) = p` (`14..20b`, `64` instances), how does $[p]\tilde{P}$ behave across (i) mixed-characteristic $\mathbb{Z}/p^2\mathbb{Z}$ (Smart lift), (ii) equal-characteristic trivial lift $E(R_2)$ (`A_1 = B_1 = 0`), (iii) equal-characteristic isotrivial deformation (`3 B_0 A_1 - 2 A_0 B_1 = 0 mod p`), and (iv) equal-characteristic non-trivial Kodaira–Spencer deformation $E_\varepsilon(R_2)$ (`3 B_0 A_1 - 2 A_0 B_1 != 0 mod p`) `[pcc:unverified]`?
- **Q2 (Schur–Zassenhaus Unique $N$-Torsion Splitting & Canonical Jet-Coordinate `x_1(P)` Audit on Ordinary Prime-Order `E(F_p)`):**
  - Across `32` ordinary prime-order curves (`gcd(N, p) = 1`, `12..20b`, $k \in \{2, 3, 4\}$, `>= 16,000` points) under non-trivial Kodaira–Spencer deformations $E_\varepsilon(R_k)$, does the Schur–Zassenhaus projection $s(P) = \tilde{P} - [N^{-1} \bmod p]([N]\tilde{P}) = [p]([p^{-1} \bmod N]\tilde{P})$ yield a `100.0%` lift-independent, exact $N$-torsion group homomorphism $s : E(\mathbb{F}_p) \hookrightarrow E_\varepsilon(R_k)[N]$ whose non-canonical coset residue $[N](\tilde{P}) = [N]u$ has zero mutual information with $k \bmod N$ (`|Z| < 2.0`) `[pcc:unverified]`?
  - Does the canonical non-trivial jet coordinate $x_1(P) = (s(P))_1 \in \mathbb{F}_p$ exhibit any correlation, mutual information, or Walsh–Hadamard bias with $k \bmod N$ (`|Z| < 2.0`), or give any $m = 2, 3$ relation-yield boost for jet-coordinate factor bases `B_jet = {P : x_1(P) < L}` or simultaneous `(x_0, x_1)` filters over standard `B_x0` / random bases, or improve end-to-end index calculus over direct $E(\mathbb{F}_p)$ IC or matched `W = 16` Pollard $\rho$ (`64/64` verified solves across `12..18b`) `[pcc:unverified]`?
- **Q3 (Live `msolve 0.11.0` F4 Jet-Lifted `S_3` vs Direct `E(F_p)` `S_3`):**
  - Across $p \in \{103, 307, 1009\}$ and $|B| \in \{4, 6, 8\}$, does expanding $S_3^{(E_\varepsilon)}(x_1 + \varepsilon u_1, x_2 + \varepsilon u_2, x_Q + \varepsilon u_Q) \equiv 0 \pmod{\varepsilon^2}$ into its $\varepsilon^0$ and $\varepsilon^1$ tangent equations preserve `100%` solution-set parity with direct $E(\mathbb{F}_p)$ $S_3$ while blowing up live `msolve 0.11.0` F4 peak Macaulay cells by `>> 10x` from doubling variables `(x_1, x_2) -> (x_1, x_2, u_1, u_2)` `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):**
  - Can we formalize dual-number ring $R_2 = \mathbb{F}_p[\varepsilon]/(\varepsilon^2)$ arithmetic, $E_1(R_2) \cong (\mathbb{F}_p, +)$ $O(1)$ DLP soundness, equal-characteristic $p$-annihilation vs mixed-characteristic $\mathbb{Z}/p^2\mathbb{Z}$, the general Schur–Zassenhaus unique splitting and zero-MI coset decoupling theorem, and $S_m$ relation conservation + strict jet overhead in zero-dependency Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`) `[pcc:unverified]`?

## 2. Panel 1: Positive Controls (`E_1(R_k)` `O(1)` DLP & Anomalous Mixed- vs Equal-Char Contrast)

### 2.1 Control 1A: Exact `E_1(R_k)` Formal-Group `O(1)` DLP (`24` Curves `14..22b`, `k in {2, 3, 4}`)
- **Curve Corpus (`24` curves):** Deterministic prime-order curves from `SEEDS.json` across `b in {14, 16, 18, 20, 22}` (`5, 5, 5, 5, 4` curves), each equipped with a non-trivial Kodaira–Spencer deformation $A(\varepsilon) = A_0 + A_1 \varepsilon + \dots$, $B(\varepsilon) = B_0 + B_1 \varepsilon + \dots$ satisfying $3 B_0 A_1 - 2 A_0 B_1 \not\equiv 0 \pmod{p}$.
- **Group-Law Axioms (`10,800 >= 10,000` tuples):** Using complete projective Renes–Costello–Batina (`RCB`) formulas over $R_k$, verify on-curve preservation, identity $P + O = P$, inverse $P + (-P) = O$, and associativity $(P + Q) + R = P + (Q + R)$ across `150` random tuples (mixing affine lifts and $E_1(R_k)$ points) per `(curve, k)` (`24 * 3 * 150 = 10,800` tuples).
- **Exact `E_1(R_k)` `O(1)` DLP (`216 >= 192` instances):** For `3` random instances per `(curve, k)` (`P \in E_1(R_k) \setminus \{O\}`, scalar `m \in \{1, \dots, p-1\}`, `Q = [m]P`), recover `m` in $O(1)$ time via the exact truncated formal-group logarithm $\log_E(t) \bmod \varepsilon^k$ ($t = -X/Y$; for short Weierstrass and $k \le 4$, $w(t) = t^3 + O(t^7)$ so $\omega(t) = dt/(1 - 2Atw - 3Bw^2) \equiv dt \pmod{\varepsilon^4}$ and $\log_E(t) \equiv t \pmod{\varepsilon^4}$), verify `m_rec == m` and `[m_rec]P == Q` (`100.0%`), and verify equal-characteristic annihilation `[p]P == O` (`216/216`).
- **Ring Arithmetic Cost:** Count exact base-field multiplications (`fmul`) per $R_k$ multiplication (`3`, `6`, `10` for $k = 2, 3, 4$) and per complete projective addition.

### 2.2 Control 1B: Mixed-Char (`Z/p^2 Z`) vs Equal-Char (`F_p[eps]/(eps^2)`) on Anomalous `#E(F_p) = p` (`16` Curves `14..20b`, `64` Instances)
- **Anomalous Corpus (`16` curves, `64` targets):** `4` true anomalous prime curves `#E(F_p) = p` at each `b in {14, 16, 18, 20}` constructed via class-number-1 CM families ($D \in \{-7, -11, -19, -43, -67, -163\}$) and certified by exact `[p]P == O` for a non-identity point $P \in E(\mathbb{F}_p)$ (unique order in the Hasse interval). `4` deterministic targets $Q = [k^*]P$ per curve (`64` total).
- **Four Tested Lift Regimes (all `64` instances each):**
  1. `mixed_z_p2` (Smart lift to $\mathbb{Z}/p^2\mathbb{Z}$, non-canonical lift): measure `[p]tilde{P} != O`, formal-group ratio $t([p]\tilde{Q})/t([p]\tilde{P}) \bmod p$, and exact `[k_rec]P == Q` recovery (`64/64`).
  2. `equal_trivial` ($E(R_2)$, $A_1 = B_1 = 0$): measure `[p]tilde{P}` directly (testing exact vanishing `[p]tilde{P} == O`, `0/64` nonzero).
  3. `equal_isotrivial` ($E_\varepsilon(R_2)$ with nonzero $(A_1, B_1) = (2 c A_0, 3 c B_0)$ so $3 B_0 A_1 - 2 A_0 B_1 \equiv 0 \pmod{p}$): measure `[p]tilde{P}` directly (testing exact vanishing `[p]tilde{P} == O`, `0/64` nonzero).
  4. `equal_ks_nontrivial` ($E_\varepsilon(R_2)$ with non-vanishing Kodaira–Spencer invariant $\mathrm{ks} = 3 B_0 A_1 - 2 A_0 B_1 \not\equiv 0 \pmod{p}$): measure `[p]tilde{P}` directly across two distinct lifts `x_1` and two independent non-trivial KS directions, testing (a) whether `[p]tilde{P}` is nonzero, (b) lift-independence, (c) exact proportionality `t([p]tilde{P})_1 / ks = const_E(P) mod p`, and (d) whether equal-characteristic Kodaira–Spencer deformation solves anomalous ECDLP (`64/64`) in $O(1)$ time via Frobenius–Verschiebung non-splitting!

## 3. Panel 2: Schur–Zassenhaus Unique $N$-Torsion Jet Section `s(P)` on Ordinary Prime-Order `E(F_p)` (`32` Curves `12..20b`, `k in {2, 3, 4}`)

### 3.1 Panel 2A: Exact Schur–Zassenhaus Splitting & Zero-MI Coset Decoupling (`17,280 >= 16,000` Points)
- **Corpus (`32` curves):** Ordinary prime-order curves ($\gcd(N, p) = 1$) across `b in {12, 14, 16, 18, 20}` (`8, 8, 6, 6, 4` curves), each paired with a non-trivial Kodaira–Spencer deformation ($3 B_0 A_1 - 2 A_0 B_1 \not\equiv 0 \pmod{p}$) for $k \in \{2, 3, 4\}$.
- **Splitting Checks (`32 * 3 * 180 = 17,280` points):**
  1. Compute $s(P)$ from two independent random lifts $\tilde{P}_a, \tilde{P}_b \in E_\varepsilon(R_k)$ using both Method 1 ($[p]([p^{-1} \bmod N]\tilde{P})$) and Method 2 ($\tilde{P} - [N^{-1} \bmod p]([N]\tilde{P})$), verifying `100.0%` exact equality across lifts and methods.
  2. Verify exact group homomorphism $s(P + Q) == s(P) + s(Q)$ in $E_\varepsilon(R_k)$ and exact torsion annihilation $[N]s(P) == O$ (`17,280 / 17,280`).
  3. For non-canonical lifts $\tilde{P}_j = s([j]P) + u_j$ ($u_j \in E_1(R_k)$ independent uniform), verify $[N]\tilde{P}_j == [N]u_j$ (`100.0%`) and measure `8 x 8` contingency mutual information and permutation `Z`-score between `t([N]tilde{P}_j)_1` and `j mod N` (`max |Z| < 2.0`).

### 3.2 Panel 2B: Canonical Jet-Coordinate `x_1(P) = (s(P))_1` Pseudorandomness, Factor-Base Yield & End-to-End IC (`64/64` Checked Solves `[pcc:unverified]`)
- **Pseudorandomness Audit (`32` curves, `1,024` sequential multiples `[k]s(P)` per curve = `32,768` canonical evaluations):**
  - Measure Pearson correlation `r(x_1([k]P), k)` (`Z = r * sqrt(1024)`), `8 x 8` binned mutual information `I(x_1([k]P); k)` with `chi^2` `Z`-score, and exact `1024`-point `FWHT` max spectral peak `max |W_hat| / sqrt(1024)` on `lsb(x_1([k]P))` and `msb(x_1([k]P))`.
- **Jet-Factor-Base `m = 2` and `m = 3` Yield Audit (`32` curves):**
  - On each curve, sample a canonical pool of `M_pool` distinct points (all points at `12b`, `2,048` deterministic points at `14..20b`) and extract `4` equal-sized factor bases of size `L = 64` (at `12b..16b`) or `L = 96` (at `18..20b`): `B_x0` (smallest `x_0`), `B_jet` (smallest `x_1(P)`), `B_joint` (smallest normalized `x_0/p + x_1/p`), and `B_rand` (uniform random).
  - Across `512` deterministic targets `Q` per curve, count exact `m = 2` (`±R_i ± R_j = Q`) and `m = 3` (`±R_i ± R_j ± R_k = Q`) decompositions in all `4` bases and compute two-sample yield ratios and `Z`-scores (`|Z| < 2.0` parity).
- **End-to-End Jet-IC vs Direct `E(F_p)` IC vs Matched `W = 16` Pollard $\rho$ (`16` curves `12..18b`, `64` targets):**
  - On `4` curves per `b in {12, 14, 16, 18}` × `4` scalar-blind targets = `64` targets, run three complete end-to-end checked solvers (`64/64` `[k_rec]P == Q` checked `[pcc:unverified]`):
    1. **Direct `E(F_p)` IC:** `m = 2` relation collection over `B_x0` (`L in {24, 48, 84, 144}`) + exact Gaussian elimination mod `N`.
    2. **Jet-Lifted `E_eps(R_2)` IC:** identical `m = 2` relation collection over `B_jet` computed directly in `E_eps(R_2)` + exact Gaussian elimination mod `N`.
    3. **Matched `W = 16` Cycle-Free Pollard $\rho$:** Teske `W = 16` walk with Brent cycle detection and deterministic restart on degenerate collisions.
  - Record exact `fmul` counts, group operations, OLS log-log scaling exponents, and wall times across `12..18b`.

## 4. Panel 3: Live `msolve 0.11.0` F4 Jet-Lifted `S_3` vs Direct `E(F_p)` `S_3`

- **Grid (`9` `(p, |B|)` cells, `18` instances):** Primes $p \in \{103, 307, 1009\}$ (one ordinary prime-order curve per prime with non-trivial Kodaira–Spencer deformation `ks != 0`), factor-base sizes $|B| \in \{4, 6, 8\}$, `2` deterministic targets per cell (`1` planted `m = 2` hit `Q = R_0 + R_1` and `1` second target `Q = R_1 + R_2` / non-hit).
- **Systems Compared via Live `msolve 0.11.0 -v 2 -t 1`:**
  1. **Direct `E(F_p)` `S_3` (`2` vars `x1, x2`):** `S_3^0(x1, x2, xQ) = 0`, `F_B(x1) = 0`, `F_B(x2) = 0`.
  2. **Jet-Lagrange `E_eps(R_2)` `S_3` (`4` vars `x1, x2, u1, u2`):** `S_3^0 = 0`, exact $\varepsilon^1$ tangent equation `S_3^1(x1, x2, u1, u2; xQ, uQ, A1, B1) = 0`, `F_B(x1) = 0`, `F_B(x2) = 0`, `u1 - L_B(x1) = 0`, `u2 - L_B(x2) = 0`.
  3. **Jet-Product `E_eps(R_2)` `S_3` (`4` vars `x1, x2, u1, u2`):** `S_3^0 = 0`, `S_3^1 = 0`, `F_B(x1) = 0`, `F_B(x2) = 0`, `G_B(u1) = 0`, `G_B(u2) = 0`.
- **Measurements:** Verify `100%` exact solution-set / quotient-dimension parity between Direct and Jet-Lagrange (and cross-check against exhaustive `B x B` enumeration on both `S_3^0` and `S_3^1`), and record exact `d_solv`, `peak_cells`, `total_cells`, `f4_rounds`, and peak-cell blowup ratio.

## 5. Panel 4: Zero-Dependency Lean 4 Formalization

File: `lean/JetspaceKodairaSpencerObstruction.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 55` constructive proved theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms only (`#print axioms` checked `[pcc:unverified]`).

## 6. Invalidating Conditions
- Any failure of group-law axioms across `>= 10,000` tuples or `< 100.0%` exact recovery in Panel 1A `E_1(R_k)` `O(1)` DLP invalidates Panel 1A.
- Any failure of Smart's mixed-char $\mathbb{Z}/p^2\mathbb{Z}$ lift to recover `64/64` anomalous instances, or any nonzero `[p]tilde{P}` on trivial/isotrivial equal-char $E(R_2)$ invalidates Panel 1B.
- Any lift-dependence, homomorphism violation, or nonzero `[N]s(P)` across `>= 16,000` points invalidates Panel 2A.
- Any unverified `[k_rec]P != Q` solve in Panel 2B (`64/64` per solver) invalidates Panel 2B.
- Any solution-set discrepancy between Direct `S_3`, Jet-Lagrange `S_3`, and exhaustive `B x B` enumeration invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 4.
