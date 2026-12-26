# Wave 69C Preregistered Predictions (`EXP-PQTF-001`)

- **Study ID:** `PRIME-QUADRATIC-TWIST-FROBENIUS-ORTHOGONALITY-20261225`
- **Epistemic Status:** All numerical predictions below carry `[pcc:unverified]`.

## Predictions

1. **P1 — Active Positive Controls (`Control 1A` & `Control 1B`, `16..28b`, confidence `0.99`) [pcc:unverified]:**
   - **Control 1A (Smooth-Twist $x$-Only Oracle):** `64/64` (`100.0%`) exact verified key recoveries `[k_rec]G == Q` across `16` smooth-twist prime-order curves (`16..28b`), with mean attacker group ops scaling sublinearly / polynomially (`<< O(sqrt(N))`) and beating matched cold $W=16$ Pollard rho by `> 10x` at `24b` and `> 50x` at `28b` (`10x..1,000x` across the `20..28b` ladder) `[pcc:unverified]`.
   - **Control 1B (Invalid-Curve $B'$-Variation Oracle on Twist-Prime Curves):** `64/64` (`100.0%`) exact verified key recoveries `[k_rec]G == Q` across `16` strictly twist-prime curves (`#E` prime and `#E^d` prime, `16..28b`), beating matched cold $W=16$ Pollard rho by `> 10x` at `24b` and `> 50x` at `28b` `[pcc:unverified]`.

2. **P2 — Exact $\mathbb{F}_{p^2}$-Isomorphism & Frobenius Eigenspace Orthogonality (`Panel 2A`, `14..22b`, confidence `0.99`) [pcc:unverified]:**
   - Across `32` prime-order curves (`16` smooth-twist + `16` twist-prime), `32/32` satisfy `#E + #E^d == 2(p + 1)`, `#E(F_{p^2}) == #E * #E^d`, and `gcd(N, M) == 1` `[pcc:unverified]`.
   - Across `8,192` nonzero points $P \in E(\mathbb{F}_p)$ and `8,192` pairs $(P, Q)$: `8,192/8,192` (`100.0%`) satisfy $\psi(P) \in E^d(\mathbb{F}_{p^2})$, $\psi(P+Q) = \psi(P)+\psi(Q)$, $\mathrm{Frob}(\psi(P)) = -\psi(P)$, $\mathrm{Tr}(\psi(P)) = \mathcal{O}$, $[N]\psi(P) = \mathcal{O}$, and $[M]\psi(P) \neq \mathcal{O}$ (`0` projection onto $E^d(\mathbb{F}_p)$); and `8,192/8,192` twist points $T \in E^d(\mathbb{F}_p)$ satisfy $\mathrm{Frob}(T) = +T$ and $[M]T = \mathcal{O}$ `[pcc:unverified]`.

3. **P3 — Semaev $S_3$ Cross-Twist Root-Splitting & Relation Parity (`Panel 2B`, `32` curves, confidence `0.98`) [pcc:unverified]:**
   - `100.0%` exact Galois parity across `131,072` random pairs (`E+E -> E`, `E^d+E^d -> E^d`, `E+E^d -> irreducible over F_p`) `[pcc:unverified]`.
   - Zero statistically significant difference between the `16` smooth-twist curves and `16` twist-prime curves in `E(F_p)` vs `E^d(F_p)` root-splitting fraction, Legendre character bias, or `m = 2` Semaev relation density (`ratio` within `[0.97, 1.03]`, `max |Z| < 2.0`) `[pcc:unverified]`.

4. **P4 — Cold Passive ECDLP Shootout (`Panel 3`, `14..22b`, confidence `0.98`) [pcc:unverified]:**
   - `128/128` verified $E(\mathbb{F}_p)$ solves (`64` smooth-twist + `64` twist-prime) and `128/128` verified $T_2 = \psi(E(\mathbb{F}_p)) \subset E^d(\mathbb{F}_{p^2})$ solves `[pcc:unverified]`.
   - Smooth-twist vs twist-prime $E(\mathbb{F}_p)$ normalized Pollard rho cost ratio within `[0.85, 1.15]` with `|Z| < 2.0` and both OLS log-log slopes $\alpha_\rho \in [0.46, 0.54]$ `[pcc:unverified]`.
   - Trace-zero $T_2 \subset E^d(\mathbb{F}_{p^2})$ exhibits identical group-op scaling ($\alpha_\rho \in [0.46, 0.54]$, group-op ratio vs $E(\mathbb{F}_p)$ within `[0.85, 1.15]`, `|Z| < 2.0`) while paying a strict `>= 3.0x` $\mathbb{F}_p$ field-multiplication overhead (`~ 4.67x` exact `fp_muls` per affine addition) and strictly higher wall-clock `ns/op` (`> 1.5x..3x`) `[pcc:unverified]`.

5. **P5 — Core Lean 4 Formalization (`lean/QuadraticTwistFrobeniusOrthogonality.lean`, confidence `0.99`) [pcc:unverified]:**
   - Builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, and `0 native_decide` `[pcc:unverified]`.
