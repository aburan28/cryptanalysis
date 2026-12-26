# Protocol: Commutative Isogeny Actions (`CSIDH` / `CRS`), Dihedral Hidden-Shift, and Prime-Order Ordinary `E(F_p)` ECDLP (`PRIME-COMMUTATIVE-ISOGENY-CSIDH-HIDDEN-SHIFT-VS-ECDLP-20261225`)

- **Study ID:** `PRIME-COMMUTATIVE-ISOGENY-CSIDH-HIDDEN-SHIFT-VS-ECDLP-20261225`
- **Experiment ID:** `EXP-PCSH-001`
- **Branch:** `research/prime-csidh-hidden-shift-isogeny-20261225`
- **Scope:** Prime-field elliptic-curve discrete logarithm problem (`E(F_p)` ECDLP, coordinate-only cold instances) vs commutative imaginary-quadratic class-group isogeny actions (`CSIDH` over supersingular `E/F_p` and `CRS` over small-discriminant ordinary `E/F_p`).
- **Evidence status:** All empirical quantities and thresholds in this protocol are pre-registered and tagged `[pcc:unverified]`.

## 1. Research Question

Does the commutative class-group isogeny action (`CSIDH` / `CRS`, $\operatorname{Cl}(\mathcal{O}) \star \mathcal{E}\ell\ell_p(\mathcal{O})$) — which supports smooth-prime $\mathbb{F}_p$-rational Vélu steps, Montgomery twist inversion ($E_A \mapsto E_{-A}$), dihedral hidden-shift ($f_1(x) = f_0(x + s)$), and sub-$\sqrt{p}$ smooth-norm class-group relation finding ($L_p[1/2]$) — transfer any sub-rho ($< O(\sqrt{N})$) shortcut to coordinate-only prime-order ordinary $E(\mathbb{F}_p)$ ECDLP (`[pcc:unverified]`)?

## 2. Experimental Design (5 Panels)

All native numerical computations run in a single zero-dependency Rust crate (`native/`, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` clean) seeded deterministically from `SEEDS.json` (`splitmix64-v1`).

### Panel 1: Live `CSIDH` $\mathbb{F}_p$-Supersingular Commutative Class-Group Action (Positive Control A)
- Construct `14` genuine `CSIDH` primes $p = 4 \cdot c \cdot \prod_{i=1}^r \ell_i - 1 \equiv 3 \pmod 4$ spanning `10b..20b`, where $E_0: y^2 = x^3 + x$ ($A = 0$) is $\mathbb{F}_p$-supersingular with $\#E_0(\mathbb{F}_p) = p + 1$ divisible by distinct small odd primes $\ell_1, \dots, \ell_r$ and $\operatorname{End}_{\mathbb{F}_p}(E_0) = \mathbb{Z}[\pi]$ ($\Delta = -4p$).
- Implement exact Montgomery projective $x$-only arithmetic (`xDBL`, `xADD`, `xLADDER`) and exact odd-degree $\ell$-isogeny Vélu formulas (cross-checked between the Costello–Hisil affine formula and Meyer–Reith projective formula).
- Verify `100%`:
  1. **Commutativity:** $([a]\cdot[b]) \star E_0 = ([b]\cdot[a]) \star E_0$ across sampled exponent vectors (`100%` exact $A \in \mathbb{F}_p$ equality).
  2. **Twist inversion:** $[a]^{-1} \star E_0 = E_{-A}$ where $E_A = [a] \star E_0$, and exact round-trip $\bar{\mathfrak{l}}(\mathfrak{l}(E_A)) = E_A$.
  3. **Dihedral hidden-shift relation:** $f_1(e) = [e] \star E_{\text{target}} = f_0(e + s)$ and $f_1(-e) = -f_0(s - e)$ for secret shift $s$.
- Run two live sub-$\sqrt{p}$ solvers on all `14` `CSIDH` primes:
  - **`csidh_mitm_claw`:** Meet-in-the-middle claw on Montgomery $A$-invariants in $\operatorname{Cl}(\mathbb{Z}[\pi])$ scaling as $O(\sqrt{h(-4p)}) = O(p^{1/4})$ (expected OLS slope `~0.25 << 0.50` in $\log_2(p)$ `[pcc:unverified]`).
  - **`csidh_smooth_norm_relation`:** Exact $\operatorname{Cl}(-4p)$ binary quadratic form Gauss composition & Lagrange reduction + smooth-norm relation finding $a^2 + p b^2 = \prod \ell_i^{e_i}$ (verified `100%` both in $\operatorname{Cl}(-4p)$ and on live Montgomery CSIDH isogenies $[\text{rel}] \star E_0 = E_0$) solving class-group vectorization / DLP with OLS slope strictly `< 0.35 << 0.50` in $\log_2(p)$ `[pcc:unverified]`.

### Panel 2: Live `CRS` Ordinary Small-Discriminant Isogeny Action (Positive Control B)
- Construct `12` ordinary elliptic curves $E/\mathbb{F}_p$ spanning `12b..18b` primes with tiny CM discriminants $D \in \{-23, -47, -59, -71, -83, -107, -131, -179, -191, -239, -251, -659\}$ ($h(D) \in [3, 15] \ll \sqrt{p}$), where $4p = t^2 - v^2 D$ ($v \in \{1, 2\}$) and $3 \mid t$, $D \equiv 2 \pmod 3$, guaranteeing both $3 \mid \#E(\mathbb{F}_p)$ and $3 \mid \#E^t(\mathbb{F}_p)$.
- Find exact $j$-invariant roots of $H_D(X) \bmod p$ via live zero-dep Cantor–Zassenhaus factorization, instantiate $E_0/\mathbb{F}_p$ with verified order $p + 1 - t$, and compute live $\mathbb{F}_p$-rational Weierstrass Vélu $3$-isogenies for both $\mathfrak{l}_3$ (on $E$) and $\bar{\mathfrak{l}}_3$ (via twist-rational $x_K$ on $E^t$).
- Verify `100%` that $\mathbb{F}_p$-rational $\ell$-isogeny walks close in exact tiny orbits of length $\operatorname{ord}(\mathfrak{l}_3) \mid h(D) \ll \sqrt{p}$, round-trip $\bar{\mathfrak{l}}_3(\mathfrak{l}_3(E)) \cong E$, and recover `12/12` secret isogeny paths via `crs_small_disc_mitm` in $O(\sqrt{h(D)})$ steps (`<= 6` steps, strictly `<< sqrt(p)` `[pcc:unverified]`).

### Panel 3: Core Prime-Field Cold Ordinary $E(\mathbb{F}_p)$ Triple Obstruction (`28` Curves `12b..18b`, `28,000` Targets)
- Generate `28` cold ordinary prime-order curves $E(\mathbb{F}_p)$ (`4` curves per bit-size `12..18`, prime order $N = \#E(\mathbb{F}_p) > 13$, $N \ne p$, $t \ne 0$, $j \notin \{0, 1728\}$), with `1,000` random cold targets $(G, Q = [k]G)$ per curve (`28,000` total targets).
- **Panel 3A (Zero Rational $\ell$-Torsion Collapse):** Test all `28 * 6 = 168` `(curve, ell)` pairs for $\ell \in \{2, 3, 5, 7, 11, 13\}$ via exact divisibility $\ell \mid N$ and exact $\mathbb{F}_p[x]$ root-lifting of the $\ell$-division polynomial $\psi_\ell(x)$ (`gcd(psi_ell(x), x^p - x)` roots lifting to $E(\mathbb{F}_p)$). Confirm `0/28` curves (`0/168` pairs) have any nontrivial $\mathbb{F}_p$-rational $\ell$-torsion point on $E(\mathbb{F}_p)$, contrasting with `100%` rational kernels on Panel 1 `CSIDH` curves `[pcc:unverified]`.
- **Panel 3B (Isogeny $k$-Invariance & Huge Discriminant $|\Delta_\pi| = \Theta(p)$):**
  - Measure exact $|\Delta_\pi| = 4p - t^2$ and $|\Delta_\pi|/p$ across all `28` cold curves (confirming $|\Delta_\pi|/p = \Theta(1)$, mean `~3.8..4.0`, and class number $h(\Delta_\pi) \sim \sqrt{p}$ vs Panel 2 `CRS` $|D|/p \ll 0.05$).
  - Construct explicit $\mathbb{F}_p$-rational Vélu $\ell$-isogenies $\phi: E \to E'$ on both cold curves with twist-rational $3$-torsion kernels ($3 \mid \#E^t(\mathbb{F}_p)$) and `28` matched isogenous check curves, verifying on `100%` of tested pairs (`>= 2,800` scalar checks) that $\phi([k]G) = [k]\phi(G)$ preserves the exact unknown scalar $k$ with `0` bit reduction `[pcc:unverified]`.
  - Check split Elkies primes via $\Phi_3(j(E), Y) \bmod p$ roots on all `28` cold curves, confirming that even when $\mathbb{F}_p$-rational $3$-isogenies exist, they preserve prime group order $N$ and scalar $k$ identically.
- **Panel 3C (No Smooth-Norm Splitting & Zero Coordinate/Twist Leakage):** Across all `28,000` cold `(G, [k]G)` targets, measure `AUC` and Miller–Madow bias-corrected mutual information `MI_bc` between $k$ (half-split and parity) and (i) Legendre quadratic-twist parity $\chi_p(x(Q))$, (ii) $13$-smoothness of $x(Q)$, and (iii) dihedral negation-folding $\min(x(Q), p - x(Q))$, verifying `AUC in [0.490, 0.510]` and `MI_bc <= 0.0005` bits `[pcc:unverified]`.

### Panel 4: End-to-End Live Benchmarks
Compare five live solvers on identical seeded instances:
1. `csidh_mitm_claw` & `csidh_smooth_norm_relation` (`14/14` verified on Panel 1 `CSIDH` primes `10b..20b`, sub-$\sqrt{p}$ OLS scaling `[pcc:unverified]`).
2. `crs_small_disc_mitm` (`12/12` verified on Panel 2 `CRS` curves `12b..18b`, $O(\sqrt{h(D)}) \ll \sqrt{p}$ `[pcc:unverified]`).
3. `cold_ec_pollard_rho_w16_neg` (`112/112` verified across `28` cold `E(F_p)` curves $\times$ `4` seeds, $O(\sqrt{N})$ slope `~0.50`, $O(1)$ RAM `[pcc:unverified]`).
4. `cold_ec_csidh_velu_probe` (`0/28` cold solves — $\mathbb{F}_p$-rational $\ell$-torsion kernels vanish on prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`).
5. `cold_ec_isogeny_k_transfer_probe` (`0/28` cold solves — $\phi([k]G) = [k]\phi(G)$ preserves the unknown scalar $k$ `[pcc:unverified]`).

### Panel 5: Zero-Dep Core Lean 4 Formalization (`lean/CsidhHiddenShiftIsogenyWall.lean`)
Certify in zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 115` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`):
1. Commutative group/monoid action axioms and free/transitive torsor hidden-shift uniqueness.
2. Montgomery $\mathbb{F}_p$-supersingular twist involution ($A \mapsto -A$) and dihedral hidden-shift symmetry ($f_1(x) = f_0(x + s)$).
3. `CSIDH` smooth-order divisibility ($\ell_i \mid 4\prod\ell_i = p + 1$) vs prime-order $E(\mathbb{F}_p)$ coprimality ($\text{Prime } N \to \ell < N \to \gcd(\ell, N) = 1 \to$ zero nontrivial $\ell$-torsion).
4. Homomorphism / isogeny scalar $k$-invariance ($\phi(k \bullet G) = k \bullet \phi(G)$ for all $k \in \mathbb{N}$, zero bit reduction).
5. Hasse discriminant positivity ($4p - t^2 > 0$), smooth-norm sign dichotomy mod $\ell_i$, and generic $\Omega(\sqrt{N})$ collision / `secp256k1` $2^{256}$ arithmetic bounds.

## 3. Verification, Audit, and Publication Gates
- `expspec validate` on `EXP-PCSH-001.yaml` and `experiment.yaml` exits `0`.
- `cargo clippy --all-targets -- -D warnings` exits `0` with `0` warnings; `timeout 15 cargo test --release` exits `0` in `< 2 s`.
- `lake build` exits `0` in `< 15 s` with `>= 115` public theorems, `0 sorry`, and standard axioms only.
- Clean-tree `tools/benchrec.py` run finishes in `< 20 s` (`commit_dirty: false`).
- `otto verify`, `otto audit --reverify`, and `otto lint-prose REPORT.md` all exit `0`.
- `REPORT.md`, `REPORT.svg`, and `REPORT.pdf` are each `< 64 KiB`.
- `tools/prepush_research_gate.py --base origin/main` returns `STATUS: OK`.
