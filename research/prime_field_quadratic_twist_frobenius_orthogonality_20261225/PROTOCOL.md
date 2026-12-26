# Wave 69C Preregistered Protocol: Prime-Field `E(F_p)` Quadratic-Twist Isomorphism, Frobenius Eigenspace Orthogonality, and Active-vs-Passive ECDLP Audit

- **Study ID:** `PRIME-QUADRATIC-TWIST-FROBENIUS-ORTHOGONALITY-20261225`
- **Experiment ID:** `EXP-PQTF-001`
- **Status:** Preregistered (Commit 1, prior to implementation and execution)
- **Seeds File:** `SEEDS.json` (immutable after Commit 1)
- **Epistemic Tag:** All quantitative hypotheses, measurements, ratios, scaling exponents, and findings in this study carry `[pcc:unverified]` and mint zero `PCC-*` ledger IDs.

## 1. Scientific Question

Every prime-order short-Weierstrass elliptic curve $E/\mathbb{F}_p : y^2 = x^3 + Ax + B$ ($N = \#E(\mathbb{F}_p) = p + 1 - t_E$ prime) is explicitly isomorphic over $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - d)$ (where $d \in \mathbb{F}_p^\times$ is a quadratic non-residue) to its quadratic twist $E^d/\mathbb{F}_p : y'^2 = x'^3 + d^2 A x' + d^3 B$ of order $M = \#E^d(\mathbb{F}_p) = p + 1 + t_E$, via
$$\psi(x, y) = (d x,\, d u y), \qquad \psi^{-1}(x', y') = (d^{-1} x',\, d^{-2} u y').$$
Because $M = p + 1 + t_E$ is independent of the primality of $N$, prime-order curves frequently admit completely $B$-smooth quadratic twists $M = \prod_i q_i^{e_i}$ on which discrete logarithms are solvable in polynomial time via Pohlig-Hellman. When an *active* scalar-multiplication oracle omits point validation, smooth twists (on $x$-only ladders) and invalid curves $E_{B'}$ (on short-Weierstrass addition formulas independent of $B$) shatter $E(\mathbb{F}_p)$ via Chinese Remainder Theorem (CRT) in $O(\log^2 p)$ time.

This study establishes—both experimentally (zero-dependency Rust, `#![forbid(unsafe_code)]`) and formally (zero-dependency core Lean 4 `v4.34.1`)—why the **exact same** $\mathbb{F}_{p^2}$-isomorphism $\psi$ yields **zero passive speedup** for cold coordinate-only prime-order $E(\mathbb{F}_p)$ ECDLP, even when $\#E^d(\mathbb{F}_p)$ is $100\%$ smooth:
1. Over $\mathbb{F}_{p^2}$, Frobenius $\mathrm{Frob}(x', y') = (x'^p, y'^p)$ acts with $\mathrm{Frob}(u) = -u$, placing $E^d(\mathbb{F}_p) = \ker(\mathrm{Frob} - 1)$ and $\psi(E(\mathbb{F}_p)) \subseteq \ker(\mathrm{Frob} + 1)$ into **orthogonal Frobenius eigenspaces**.
2. Consequently, $\mathrm{Tr}_{\mathbb{F}_{p^2}/\mathbb{F}_p}(\psi(P)) = \psi(P) + \mathrm{Frob}(\psi(P)) = \mathcal{O}$ for every $P \in E(\mathbb{F}_p)$, and because $\gcd(N, M) = 1$, $\mathrm{Hom}(E(\mathbb{F}_p), E^d(\mathbb{F}_p)) = \{0\}$: the image $\psi(E(\mathbb{F}_p))$ has zero projection onto the smooth subgroup $E^d(\mathbb{F}_p)$.
3. Semaev's third summation polynomial $S_3(x_1, x_2, x_3)$ over $\mathbb{F}_p$ has discriminant $\Delta(x_1, x_2) = 16 f(x_1) f(x_2)$, so $S_3$ strictly separates curve pairs ($E + E \to E$) from twist pairs ($E^d + E^d \to E^d$) while staying irreducible on mixed pairs ($E + E^d$), imparting zero relation-density or root-splitting bias to smooth-twist curves.
4. Working passively in $T_2 = \psi(E(\mathbb{F}_p)) \subset E^d(\mathbb{F}_{p^2})$ preserves the exact $\Theta(\sqrt{N})$ group-operation complexity of Pollard rho while paying a strict $\ge 3\times$ $\mathbb{F}_{p^2}$ field-multiplication overhead.

## 2. Experimental Panels (Deterministic `SEEDS.json`)

All curve orders are certified exactly via Hasse-interval Shanks BSGS + deterministic Miller-Rabin primality testing + exact point-order verification. All secret-key recoveries are verified by exact curve recomputation $[k_{\mathrm{rec}}]G = Q$.

### Panel 1 — Positive Controls: Active Smooth-Twist & Invalid-Curve Oracle CRT Key Recovery (`16..28b`)
- **Control 1A (Live Smooth-Twist $x$-Only Oracle Attack):**
  - `16` prime-order curves $E(\mathbb{F}_p)$ across rungs `[16, 20, 24, 28]` (`4` curves per rung), each with $N = \#E(\mathbb{F}_p)$ strictly prime and $M = \#E^d(\mathbb{F}_p)$ $B$-smooth ($B \in \{256, 512, 1024, 2048\}$ per rung).
  - Exact unvalidated $x$-only Brier-Joye Weierstrass scalar-multiplication oracle $x([k]P)$ without curve-membership check.
  - `4` deterministic secret keys $k \in [2, N-2]$ per curve (`64` total trials).
  - Attack: feed prime-power twist points $P_i \in E^d(\mathbb{F}_p)$ of order $q_i^{e_i} \mid \lambda(E^d)$, recover $\pm k \bmod q_i^{e_i}$ via small BSGS, align relative signs via pairwise sum queries $x([k](P_a + P_i))$, lift via CRT, resolve global sign and small shift modulo $L$ against $[k_{\mathrm{rec}}]G = Q$.
  - Direct matched baseline: live cold $W = 16$ Brent Pollard rho on the exact same `64` `(curve, G, Q)` instances.
- **Control 1B (Live Invalid-Curve $B'$-Variation Attack on Twist-Prime Curves):**
  - `16` twist-secure prime-order curves across rungs `[16, 20, 24, 28]` (`4` curves per rung), where **both** $N = \#E(\mathbb{F}_p)$ and $M = \#E^d(\mathbb{F}_p)$ are strictly prime.
  - Unvalidated short-Weierstrass affine scalar-multiplication oracle $(x, y) \mapsto [k](x, y)$ (whose chord/tangent addition formulas never read $B$).
  - `4` deterministic secret keys per curve (`64` total trials).
  - Attack: scan invalid curves $E_{B'}: y^2 = x^3 + Ax + B'$ ($B' \neq B$, $\Delta_{B'} \neq 0$), extract pairwise-coprime prime-power points $P_j \in E_{B'}(\mathbb{F}_p)$ with $q_j \le 256$ until $\prod q_j^{e_j} > N$, query the oracle, solve tiny BSGS for $k \bmod q_j^{e_j}$, and reconstruct $k$ via CRT.
  - Direct matched baseline: live cold $W = 16$ Brent Pollard rho on the exact same `64` `(curve, G, Q)` instances.

### Panel 2 — Exact $\mathbb{F}_{p^2}$-Isomorphism, Frobenius Eigenspace Orthogonality, and $S_3$ Cross-Twist Parity Audit (`14..22b`)
- **Cohorts:** `32` prime-order curves across rungs `[14, 16, 18, 20, 22]` (`[4, 3, 3, 3, 3]` per cohort):
  - `16` **smooth-twist** prime-order curves ($N$ prime, $M$ $B$-smooth with $B \in \{64, 128, 256, 512, 1024\}$).
  - `16` **matched twist-prime** prime-order curves ($N$ prime and $M$ strictly prime).
- **Panel 2A (Explicit $\mathbb{F}_{p^2}$-Isomorphism & Frobenius Orthogonality):**
  - Across `256` random nonzero points $P \in E(\mathbb{F}_p)$ and `256` random pairs $(P, Q)$ per curve (`8,192` points and `8,192` pairs total), plus `256` twist points $T \in E^d(\mathbb{F}_p)$ per curve (`8,192` twist points):
    1. Verify $\#E(\mathbb{F}_p) + \#E^d(\mathbb{F}_p) = 2(p + 1)$, $\#E(\mathbb{F}_{p^2}) = \#E(\mathbb{F}_p)\cdot \#E^d(\mathbb{F}_p)$, and $\gcd(N, M) = 1$ on `32/32` curves.
    2. Verify $\psi(P) \in E^d(\mathbb{F}_{p^2})$, $\psi(P + Q) = \psi(P) + \psi(Q)$, and $\psi^{-1}(\psi(P)) = P$ on `8,192/8,192` instances.
    3. Compute explicit $p$-th power Frobenius $\mathrm{Frob}(x', y') = (x'^p, y'^p)$ in $\mathbb{F}_{p^2}$ and verify `100.0%` exact identities: $\mathrm{Frob}(\psi(P)) = -\psi(P)$, $\mathrm{Tr}(\psi(P)) = \psi(P) + \mathrm{Frob}(\psi(P)) = \mathcal{O}$, $[N]\psi(P) = \mathcal{O}$, $[M]\psi(P) \neq \mathcal{O}$, and on $E^d(\mathbb{F}_p)$ verify $\mathrm{Frob}(T) = +T$ and $[M]T = \mathcal{O}$.
- **Panel 2B (Semaev $S_3$ Cross-Twist Root-Splitting & $m = 2$ Relation Parity Audit):**
  - Per curve (`32` curves): probe `4,096` uniform pairs $(x_1, x_2) \in \mathbb{F}_p^2$ (`65,536` smooth-twist vs `65,536` twist-prime) to test:
    - Exact Galois parity (`E+E -> E`, `E^d+E^d -> E^d`, `E+E^d -> irreducible`),
    - `E(F_p)` vs `E^d(F_p)` root-splitting fraction and Legendre bias $\mathbb{E}[\chi(f(x_3))]$ across smooth-twist vs twist-prime cohorts (two-sample $Z$-test).
  - Per curve (`32` curves): probe `4,096` curve-pair $(x_1, x_2) \in \mathcal{B}^2$ (`\mathcal{B} = \{1..\lfloor p/16\rfloor\}`, `65,536` per cohort) for $m = 2$ Semaev relation density ($x_3 \in \mathcal{B}$), comparing smooth-twist vs twist-prime via two-sample $Z$-test.

### Panel 3 — Cold Passive ECDLP Shootout: Smooth-Twist vs Twist-Prime $E(\mathbb{F}_p)$ & Trace-Zero $T_2 = \psi(E(\mathbb{F}_p)) \subset E^d(\mathbb{F}_{p^2})$ (`14..22b`)
- Same `32` curves (`16` smooth-twist + `16` twist-prime across `14..22b`), `4` deterministic targets per curve:
  - Arm (a): `64` cold $W = 16$ Brent Pollard rho solves on smooth-twist $E(\mathbb{F}_p)$.
  - Arm (b): `64` cold $W = 16$ Brent Pollard rho solves on matched twist-prime $E(\mathbb{F}_p)$. (Combined `128/128` verified $[k_{\mathrm{rec}}]G = Q$ on $E(\mathbb{F}_p)$.)
  - Arm (c): `128` cold $W = 16$ Brent Pollard rho solves on the $\mathbb{F}_{p^2}$ trace-zero image $T_2 = \psi(E(\mathbb{F}_p)) \subset E^d(\mathbb{F}_{p^2})$ (`64` smooth-twist + `64` twist-prime, `128/128` verified $[k_{\mathrm{rec}}]\psi(G) = \psi(Q)$ and $[k_{\mathrm{rec}}]G = Q$).
- Measure exact group operations `ops`, normalized cost $S = \mathrm{ops}/\sqrt{N}$, OLS log-log scaling slope $\alpha_\rho$, exact counted $\mathbb{F}_p$ field multiplications (`fp_muls`), and wall-clock `ns/op`.

## 3. Lean 4 Formalization Scope

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lean/QuadraticTwistFrobeniusOrthogonality.lean`, `>= 65` constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `lake build < 15 s`) certifying:
1. Trace negation `#E + #E^d = 2(p + 1)` and quadratic-extension order factorization `#E(F_{p^2}) = #E * #E^d`.
2. Explicit $\mathbb{F}_{p^2}$ ring structure, norm multiplicativity, Frobenius automorphism $\mathrm{Frob}(u) = -u$, and $\mathrm{Frob}(\psi(P)) = -\psi(P)$ & $\mathrm{Tr}(\psi(P)) = \mathcal{O}$.
3. Eigenspace intersection $\ker(\mathrm{Frob} - 1) \cap \ker(\mathrm{Frob} + 1) \subseteq E[2]$ (trivial for odd prime $N$), coprime-order Hom-vanishing ($\gcd(N, M) = 1 \implies \mathrm{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$), and non-annihilation $[M]\psi(P) \neq \mathcal{O}$.
4. Exact Semaev $S_3$ discriminant identity $\Delta = 16 f(x_1) f(x_2)$, active smooth-twist CRT uniqueness ($\prod q_i > N$), $x$-only pairwise sign resolution, and invalid-curve $B$-independence.
5. $\mathbb{F}_{p^2}$ Karatsuba $\ge 3\times$ arithmetic overhead over $\mathbb{F}_p$ and $\Omega(\sqrt{N})$ preservation under group isomorphism.

## 4. Invalidation & Quality Gates

- Any curve order mismatch, off-curve point, or failed $[k_{\mathrm{rec}}]G = Q$ verification invalidates the run.
- Any `sorry`, custom `axiom`, or `native_decide` in Lean 4 invalidates the formalization.
- Clean-tree `python3 tools/benchrec.py` must record `commit_dirty: false` and `wall_s < 20 s`.
- `cargo clippy --all-targets -- -D warnings` (0 warnings), `cargo test --release` (`< 2 s`), `otto audit --reverify` (`status: accept`, exit `0`), `otto lint-prose REPORT.md` (exit `0`), `REPORT.svg` & `REPORT.pdf` `< 64 KiB` each, and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
