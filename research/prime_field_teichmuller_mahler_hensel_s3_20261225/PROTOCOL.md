# Wave 63C Protocol: Prime-Field `E(F_p)` Canonical `Z/p^k Z` Teichmüller Lifts (`E^{can}`), `p`-Adic Mahler / Amice Interpolation Decay & Hensel-Lifted `S_3` (`mod p^k`) Audit (`PRIME-TEICHMULLER-MAHLER-HENSEL-S3-20261225`)

- **Study ID:** `PRIME-TEICHMULLER-MAHLER-HENSEL-S3-20261225` (`EXP-PTMH-001`)
- **Branch:** `research/prime-teichmuller-mahler-hensel-s3-20261225`
- **Owner:** `antigravity-wave63c`
- **Created:** `2026-12-25`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Objective

Earlier $p$-adic lift probes on prime-order elliptic curves $E(\mathbb{F}_p)$ demonstrated that arbitrary $O(p)$ lifts $\tilde{P} \in \tilde{E}(\mathbb{Z}/p^k\mathbb{Z})$ are masked by random coset noise in the formal-group kernel $E_1(\mathbb{Z}/p^k\mathbb{Z})$. This study removes arbitrary lift noise completely by constructing the **unique canonical $N$-torsion Teichmüller lift**
$$\tau : E(\mathbb{F}_p)[N] \xrightarrow{\ \sim\ } \tilde{E}(\mathbb{Z}/p^k\mathbb{Z})[N], \qquad \tau(P) = \big[(p^{k-1})^{-1} \bmod N\big]\big([p^{k-1}]\tilde{P}\big),$$
for $k \in \{2, 3, 4\}$ across exact canonical CM lifts ($j = 0$ with $\mathrm{End}(\tilde{E}) = \mathbb{Z}[\zeta_3]$, $j = 1728$ with $\mathrm{End}(\tilde{E}) = \mathbb{Z}[i]$) and generic ordinary good lifts, using exact zero-dependency projective Renes–Costello–Batina (RCB) arithmetic over $\mathbb{Z}/p^k\mathbb{Z}$.

We test three primary scientific questions:
1. **Q1 (`p`-Adic Mahler / Amice Convergence vs Non-Analyticity):** Does $x(\tau([n]G)) \bmod p^3$ exhibit any $p$-adic Mahler / Amice valuation growth $v_p(\Delta^m f(0)) \ge m$ or non-trivial held-out Mahler interpolation accuracy, in contrast to positive controls on the formal-group subgroup $E_1(\mathbb{Z}/p^4\mathbb{Z})$ and anomalous $\#E(\mathbb{F}_p) = p$ Smart lifts?
2. **Q2 (Canonical Higher-Digit $x_1^{\mathrm{can}}(P)$ Leakage & `m = 2` Factor-Base Yield):** Does the lift-independent canonical $p$-adic digit $x_1^{\mathrm{can}}(P) = ((x(\tau(P)) - x_0(P)) / p) \bmod p$ leak $k \bmod N$ under Pearson correlation, binned mutual information, or Walsh–Hadamard (FWHT) spectral testing against a `200`-permutation null, or improve $m = 2$ factor-base yield relative to a matched random factor base?
3. **Q3 (Hensel-Lifted Semaev `S_3` Conservation & Cold ECDLP Scaling):** Does Hensel-lifting Semaev's third summation polynomial $S_3^{(\tilde{E})}(x(\tau(P_1)), x(\tau(P_2)), x(\tau(Q))) \equiv 0 \pmod{p^k}$ ($k \in \{2, 3, 4\}$) add any extra false-positive pruning or new relations over $S_3^{(E)} \equiv 0 \pmod p$, and can $\mathbb{Z}/p^2\mathbb{Z}$ Teichmüller-digit $m = 2$ IC beat direct $E(\mathbb{F}_p)$ $m = 2$ IC or matched $W = 16$ Pollard $\rho$ on cold ECDLP solves?
4. **Q4 (Constructive Core Lean 4 Certification):** Can the Mahler forward-difference / polynomial annihilation identities, the canonical $N$-torsion Teichmüller isomorphism theorem ($\gcd(N, p) = 1$), the Hensel-$S_3$ conservation tautology, and the $\Omega(\sqrt{N})$ complexity preservation be proved constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only)?

## 2. Experimental Design (4 Panels)

All random choices are driven deterministically from immutable `SEEDS.json` (`splitmix64-v1`). Arithmetic over $\mathbb{Z}/p^k\mathbb{Z}$ uses exact `u64`/`u128` (and exact 2-limb Montgomery arithmetic when $p^k \ge 2^{64}$) with complete projective RCB formulas (zero divisions inside scalar multiplication).

### Panel 1 — Positive Controls (`E_1(Z/p^4 Z)` & Anomalous Smart Lift)
- **Control 1A (`16` primes `10..16b`, `k = 4`):** Construct exact $P_1 = (-t_1, 1, -w_1) \in E_1(\mathbb{Z}/p^4\mathbb{Z}) \setminus E_2(\mathbb{Z}/p^4\mathbb{Z})$ with $t_1 = p u_0$ and $w_1 = t_1^3 + a t_1 w_1^2 + b w_1^3 \bmod p^4$. Using exact RCB projective multiplication, compute $t([j]P_1) = -X([j]P_1) Y([j]P_1)^{-1} \bmod p^4$ and exact Mahler differences $a_m = \Delta^m t([n]P_1)|_{n=0} \bmod p^4$ ($m = 1..8$). Verify `100.0%` exact Amice growth ($v_p(a_1) = 1$, $v_p(a_2) \ge 2$, $v_p(a_3) \ge 3$, $a_m \equiv 0 \pmod{p^4}$ for $m \ge 4$), `1,024/1,024` (`16 x 64`) exact held-out 4-point Mahler interpolation mod $p^4$, and `1,024/1,024` exact $O(1)$ scalar recovery mod $p^3$.
- **Control 1B (`12` anomalous `#E(F_p) = p` curves `12..18b`, `k = 2`):** Construct verified anomalous curves (`#E(F_p) = p`, CM discriminants $D \in \{-3, -7, -11, -19, -43, -67, -163\}$), lift to non-canonical $\tilde{E}/\mathbb{Z}/p^2\mathbb{Z}$, compute Smart's $p$-adic logarithm $\psi([n]\tilde{G}) = t([p n]\tilde{G}) / p \bmod p$, verify `100.0%` exact $\Delta^2 \psi([n]\tilde{G}) \equiv 0 \pmod p$, and verify `48/48` (`12 x 4`) exact $O(1)$ ECDLP recoveries `[k_rec]G == Q`.

### Panel 2 — Prime-Order `E(F_p)` Canonical `N`-Torsion Teichmüller Lift (`24` Curves `10..16b`)
Curve suite (`24` curves, all prime subgroup order $N \ge 521$, $\gcd(N, p) = 1$):
- `8` exact canonical CM `j = 0` ($y^2 = x^3 + b$, $h = 1$, $p \in 10..16\text{b}$),
- `8` exact canonical CM `j = 1728` ($y^2 = x^3 + a x$, $h = 2$, $p \in 11..16\text{b}$, $N \in 10..15\text{b}$),
- `8` generic ordinary `h = 1` ($y^2 = x^3 + a x + b$, $j \notin \{0, 1728\}$, $p \in 10..16\text{b}$).

Sub-audits:
- **2A (Exact Canonical Homomorphism, `k in {2, 3, 4}`):** `200` random pairs per `(curve, k)` (`14,400` total pairs) verifying lift-independence from two distinct initial $O(p)$ lifts, exact homomorphism $\tau(P + Q) = \tau(P) + \tau(Q) \pmod{p^k}$, exact $[N]\tau(P) = O \pmod{p^k}$, and CM endomorphism equivariance on the `16` canonical CM curves.
- **2B (Mahler / Amice Non-Analyticity, `k = 3`, `m = 1..16`):** `32` trajectories per curve (`768` total, `12,288` Mahler coefficients $a_m \bmod p^3$) measuring $\Pr[v_p(a_m) \ge 1]$, $\Pr[v_p(a_m) \ge \min(m, 3)]$, and `1,536` (`24 x 64`) held-out order-3 Mahler interpolation trials vs a matched random $\mathbb{Z}/p^3\mathbb{Z}$ permutation null.
- **2C (Canonical Digit `x_1^{can}` Pseudorandomness & `m = 2` Yield, `k = 2`):** Up to `1,024` consecutive multiples per curve (`>= 16,384` total points) audited via Pearson correlation, `8x8`-binned mutual information, and `512`-point FWHT max spectral bias against `200`-permutation nulls (reporting Stouffer-pooled $Z$-scores), plus `m = 2` factor-base yield (`B_x1` lowest-$x_1^{\mathrm{can}}$ vs matched `B_rand`, `500` targets/curve = `12,000` targets).

### Panel 3 — Hensel-Lifted Semaev `S_3` Conservation & Cold ECDLP (`16` Curves `12..18b`)
- **3A (Hensel `S_3` Tautology, `k in {2, 3, 4}`):** Across `16` prime-order curves (`12..18b`), test `1,500` genuine `E(F_p)` `m = 2` relations (`24,000` total) and `1,500` random non-relations (`24,000` total) at each $k \in \{2, 3, 4\}$ (`144,000` checks), verifying exact equivalence $S_3^{(\tilde{E})}(x(\tau(P_1)), x(\tau(P_2)), x(\tau(Q))) \equiv 0 \pmod{p^k} \iff S_3^{(E)}(x(P_1), x(P_2), x(Q)) \equiv 0 \pmod p$, plus an arbitrary-$O(p)$-lift contrast confirming non-canonical lifts fail mod $p^2$ at rate $\approx 1 - 1/p$.
- **3B (Cold ECDLP Benchmark, `64` targets = `16 x 4`):** Compare three verified solvers on identical targets: (i) `teich_zp2_m2_ic` ($\mathbb{Z}/p^2\mathbb{Z}$ Teichmüller-digit $B_{x_1}$ $m = 2$ IC charging all $\mathbb{Z}/p^2\mathbb{Z}$ lift ops), (ii) `fp_direct_m2_ic` (direct $E(\mathbb{F}_p)$ $m = 2$ IC), and (iii) matched `pollard_rho_w16` ($W = 16$ cycle-free negation Pollard $\rho$). Report exact `ops30`, `fmul`, wall time, and OLS log-log scaling exponents.

### Panel 4 — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization
Constructive proof file `lean/TeichmullerMahlerHenselS3.lean` (`>= 55` theorems, `0 sorry`, no custom axioms, no `native_decide`, `lake build < 15 s`).

## 3. Invalidation & Reporting Rules
- Any failure of positive controls (`< 100%` Panel 1A/1B recovery or Mahler growth), any homomorphism/lift-independence violation in Panel 2A, any Hensel-$S_3$ tautology violation in Panel 3A, any unverified cold ECDLP solve in Panel 3B, or any `sorry`/custom axiom in Lean 4 invalidates the run.
- All benchmark measurements must execute on a clean tree (`commit_dirty: false`) under `tools/benchrec.py`, pass `/home/adamburan/work/otto/bin/otto audit --reverify` and `otto lint-prose REPORT.md`, and pass `tools/prepush_research_gate.py --base origin/main`.
