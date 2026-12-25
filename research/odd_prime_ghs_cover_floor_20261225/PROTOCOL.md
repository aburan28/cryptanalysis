# Protocol: ODD-PRIME-GHS-COVER-FLOOR-20261225

- **Study ID:** `ODD-PRIME-GHS-COVER-FLOOR-20261225`
- **Lead / Hypothesis / Ideas:** `LEAD-TRF-odd-prime-ghs-cover-floor` (`EXP-PEXT-212d5c`, `H-PEXT-d536a1`, `IDEA-20261024-7be1c6`, `IDEA-20261024-d84f20`)
- **Date:** `2026-12-25`
- **Branch:** `research/odd-prime-ghs-cover-floor-20261225`
- **Claim discipline:** Every empirical count, ratio, fitted exponent, and cost estimate is tagged `[pcc:unverified]`. Zero net-new `PCC-*` IDs are minted. Only synthetic/public small and benchmark fields are evaluated.

## 1. Research Question

For an elliptic curve $E / K$ over a prime-degree extension $K = \mathbb{F}_{q^n}$ ($q$ odd, $n \in \{3, 5, 7, 11\}$ prime) and the $(\mathbb{Z}/2)^m$ Gaudry–Hess–Smart (GHS) Weil-descent compositum $C \to \mathbb{P}^1$ of the $n$ Frobenius-conjugate double covers branched over $B_T \subset \mathbb{P}^1(\bar{K})$ ($T \in E(K)/2E(K)$, with $T = 0$ being $x(E[2]) \cup \{\infty\}$):

1. What are the exact $\mathbb{F}_2[x]/(x^n - 1)$ cyclic-module dimension spectra $m$, branch-union sizes $r$, and Riemann–Hurwitz cover genus floors $g(m, r) = 2^{m-2}(r - 4) + 1$ ($m \ge 2$) across every $2$-torsion splitting type (`split` `(1,1,1,1)`, `Z2` `(1,1,2)`, `odd` `(1,3)`) and non-$x$-line degree-2 torsor ($T \ne 0$: `(2,2)` and `(4)`)?
2. At $n = 7$, do exhaustive constructive enumerations over $q \in \{3, 5, 7, 11\}$, stratified $50{,}000$-class $q = 11$ verification, and exact full-structure verification over all $435{,}847{,}959$ $\mathbb{F}_3$-structures on the $q = 3$ stratified corpus (`24` curves per stratum + all $j \in \mathbb{F}_3$ + 2-isogeny neighbors) exhibit zero violations of the genus floors ($g \ge 7$ split, $g \ge 161$ for $\mathbb{Z}/2$ with $4 \mid \#E$, $g \ge 193$ for $\#E \equiv 2 \pmod 4$ and odd $j \notin \mathbb{F}_q$) and asymptotic split-locus density $\Theta(q^{-3})$ `[pcc:unverified]`?
3. When the isogeny-walk reach cost ($\Theta(q^3)$ steps on $4 \mid \#E(K)$ classes, zero reachability on $4 \nmid \#E(K)$ classes, plus $v_2$ parity obstruction at $q \equiv 3 \pmod 4$) is charged alongside genus-$g$ Jacobian index calculus under metrics `M0` (RAM ops), `M1` (2D mesh $AT$), and `M2` ($T \times M$), how does the total attack cost compare against Pollard rho on $n \in \{3, 5, 7, 11\}$ extension fields and prime-field $E(\mathbb{F}_p)$ (`n = 1`)?

## 2. Experimental Panels

### Panel 1: Exact $\mathbb{F}_2[x]/(x^n - 1)$ Module, Orbit-Placement Spectrum, Non-$x$-Line $T \ne 0$, & Char-2 Control
- Exhaustively enumerate all canonical Frobenius-orbit branch placements for $n \in \{3, 5, 7, 11\}$ and all five $K$-degree branch types:
  - $T = 0$: `split` `(1,1,1,1)`, `Z2` `(1,1,2)`, `odd` `(1,3)`.
  - $T \ne 0$: `split_T` `(2,2)`, `Z2_T` `(4)`.
- Compute $m = \deg \operatorname{lcm}_O h_O$, $r = \sum_O |O|$, and $g = 2^{m-2}(r - 4) + 1$ ($m \ge 2$).
- **Positive control 1 (Characteristic 2):** Enumerate every $b \in \mathbb{F}_{2^{7\ell}}^*$ for $\ell \in \{1, 2, 3\}$ ($q \in \{2, 4, 8\}$, $2{,}113{,}661$ elements total), measuring the exact GHS magic-number histogram $m_b = \dim_{\mathbb{F}_2}\operatorname{span}\{1, \sigma^i(b)\}_{0 \le i < 7}$ and checking $m_b = \deg \operatorname{lcm}(\operatorname{Ord}_b, x + 1)$ with $0$ mismatches.
- **Positive control 2 (Coset vs Overlap Equivalence):** On $n = 3$ ($q \in \{3, 5, 7\}$) and $n = 5$ ($q = 3$, all $488$ isomorphism classes), verify that the exact low-genus overlap enumerator reproduces the brute-force full-coset minimum genus and non-generic $(m, r)$ counts with `0` discrepancies, and reproduces all derived floor statements (`D0`, `D1`, `D2`, `D3`, `D4`, `D5`).

### Panel 2: Exhaustive & Stratified $n = 7$ $j$-Invariant Census ($q \in \{3, 5, 7, 11\}$) + $q = 3$ Exact Stratified Structure Census
- **Exhaustive constructive genus-7 enumeration ($q \in \{3, 5, 7, 11\}$):** Enumerate every $x \in \mathbb{F}_{q^7} \setminus \mathbb{F}_q$ modulo $\operatorname{PGL}_2(\mathbb{F}_q)$ (`(q^7 - q)/(q^3 - q)` orbit reps) paired with all $14$ weight-$4$ nonzero codewords of the two $[7,3,4]$ cyclic codes (`{0,2,3,4}` and `{0,1,2,4}` rotations). Map each configuration to $j(\lambda)$, verify $(m, r) = (3, 7)$ and non-hyperellipticity (`0` genus-0 involutions), and compare $|J_7(\mathbb{F}_{q^7})|$ against $|J_{\text{split}}(\mathbb{F}_{q^7})|$.
- **Independent 2-torsion & stratified $q = 11$ census:** Sample `50,000` seeded non-subfield $j$-invariants in $\mathbb{F}_{11^7} \setminus \mathbb{F}_{11}$, construct explicit Weierstrass curves, classify $E(\mathbb{F}_{11^7})[2]$ by exact cubic root-finding / Cantor–Zassenhaus factorization over $\mathbb{F}_{11^7}$, test whether $j \in J_7$ occurs ONLY on split curves, and test for `0` non-subfield covers below $g = 7$ `[pcc:unverified]`.
- **Exact $q = 3, n = 7$ stratified structure census (completing `EXP-PEXT-212d5c`):** Enumerate all $\mathbb{F}_{3^7}$-isomorphism classes via the characteristic-3 normal families, draw `24` seeded classes per stratum (`odd`, `Z2_2mod4`, `Z2_0mod4`, `split`) plus ALL `odd_jFq` classes and all $\mathbb{F}_{3^7}$-rational $2$-isogeny neighbors (identical seed `20261012`, tag `3077`), and evaluate the exact low-genus structure spectrum across all $435{,}847{,}959$ $\mathbb{F}_3$-structures per model (proving exact minimum genus, exact `(3, 7)` count, exact configuration-to-curve agreement `P7`, and `0` violations of `M7`, `D0`, `E7`, `T7`, `O7`).

### Panel 3: Charged Isogeny-Walk Reach (`IDEA-20261024-7be1c6`) & Full-Cost Comparison vs Pollard Rho (`M0, M1, M2`)
- **Isogeny-class reach & 2-adic shape (`v_2`) audit:**
  - At $n = 5$ ($q \in \{3, 5, 7, 11\}$) and $n = 7$ ($q \in \{3, 5, 7\}$), compute $\#E(K)$ and Frobenius trace $t$ for every constructive floor curve, tabulate the share of $4 \mid \#E(K)$ isogeny classes containing a floor curve (testing the $n/2 - 3$ hits-per-class exponent), and check the $v_2(\#E(K)) = 2$ obstruction at $q \equiv 3 \pmod 4$ vs $q \equiv 1 \pmod 4$.
  - Verify the exact volcano split-count law on $n = 3$ ($q = 5, 7$) and $n = 5$ ($q = 3$): $N_{\text{split}}(t) > 0 \iff 4 \mid \#E(K)$, and `0` floor hits when $4 \nmid \#E(K)$.
- **Live charged Vélu isogeny walks ($n = 7$, $q \in \{3, 5\}$):** From `200` seeded random target curves per $q$ with $4 \mid \#E(\mathbb{F}_{q^7})$ (after deterministic 2-isogeny ascent to the split crater when needed), run unbiased odd-degree Vélu $\ell$-isogeny walks ($\ell \in \{3, 5, 7\}$) inside the target's isogeny class, recording step count to first $j \in J_7$ hit and comparing empirical median/mean hitting length against $1 / \delta_7(q) = |J_{\text{split}}| / |J_7| = \Theta(q^3)$.
- **Three-metric cost accounting (`M0, M1, M2`) vs Pollard rho:** Price charged walk + genus-$g$ Jacobian index calculus (optimistic hyperelliptic GTTD `O((g-2)! q^{2 - 2/g})`, memory `M = q`, AND noting `(3, 7)` covers are 100% non-hyperelliptic) vs Pollard rho (`q^{n/2}`, `O(1)` memory) for $n \in \{3, 5, 7, 11\}$, cryptographic $q = 2^{37}, n = 7$ (`259b` group), and prime-field $E(\mathbb{F}_p)$ (`n = 1`, `transfers_to_prime_field_fp: false`).

### Panel 4: Core Lean 4 Formalization (`lean/OddPrimeGhsCoverFloor.lean`)
- Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, no `native_decide`, standard axioms only).
- Machine-check `40+` theorems covering: $\mathbb{F}_2[x]$ factorizations of $x^n - 1$ for $n \in \{3, 5, 7, 11\}$, multiplicative orders $\operatorname{ord}_n(2)$, prime-field $n = 1$ non-descent, orbit-size dichotomies, exact $\mathbb{F}_2^7$ cyclic-shift span dimensions and non-hyperellipticity of all 14 weight-4 `[7,3,4]` codewords, Riemann–Hurwitz genus floors for all $2$-torsion types and $T \ne 0$ torsors, char-2 magic-number partition identity, and three-metric `M0/M1/M2` walk-vs-IC-vs-rho inequalities.

## 3. Controls & Falsification Rules
- **Positive controls:** Char-2 magic-number counts match $q - 1$, $2q^4 - 2q$, $q^7 - 2q^4 + q$ with `0` mismatches; $n = 3, 5$ fast overlap enumerator matches full-coset enumeration on `100%` of classes; $n = 7$ constructive $J_7$ agrees `100%` with $q = 3$ stratified structure census (`P7`).
- **Falsifiers:** Any curve violating its derived genus floor, any $m \notin \{1, 3, 4, 6, 7\}$ at $n = 7$, any non-split curve attaining $g = 7$, any hyperelliptic $(3, 7)$ cover, any floor hit with $4 \nmid \#E(K)$, or any `P7` mismatch invalidates the derivation or flags an implementation defect.
- **Scope boundary:** `transfers_to_prime_field_fp: false`. No claim is made about prime-field curves $E(\mathbb{F}_p)$, deployed curves, or descent/transfer injectivity of $(3, 7)$ covers to $\mathbb{F}_q$.
