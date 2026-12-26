# Protocol — EXP-PGHS-001 (`PRIME-WEIL-DESCENT-GHS-COVER-GENUS-GROWTH-EC-WALL-20261225`)

## 1. Objective & Scientific Question

Over composite finite fields $\mathbb{F}_{q^n}$ ($n \ge 3$), Gaudry–Hess–Smart (GHS) Weil descent embeds an elliptic curve $E(\mathbb{F}_{q^n})$ of order $N \approx q^n$ into the Jacobian $\mathrm{Jac}(C_g)(\mathbb{F}_q)$ of a genus-$g$ cover over the **strictly smaller** base field $\mathbb{F}_q$ ($q \approx N^{1/n}$). When $g$ stays small relative to $n$, Gaudry–Thériault index calculus runs in $\tilde{O}(q^{2 - 2/g}) = \tilde{O}(N^{(2 - 2/g)/n})$, which strictly beats $O(N^{1/2})$ Pollard $\rho$ whenever $4(g - 1) < n g$ (e.g., $g = 3, n = 3$ gives $N^{4/9} = N^{0.444\dots} \ll N^{0.500}$).

This preregistered study (`EXP-PGHS-001`) directly tests whether **same-field higher-genus covers / Prym embeddings over a prime field $\mathbb{F}_p$ ($n = 1$)** — specifically explicit bielliptic genus-$2$ covers $\pi_1 : C_2 \to E_1$ over $\mathbb{F}_p$ ($C_2 : Y^2 = X^6 + a X^2 + b$, $E_1 : y^2 = x^3 + a x + b$, $\pi_1(X, Y) = (X^2, Y)$) and higher-genus same-field embeddings $E(\mathbb{F}_p) \hookrightarrow \mathrm{Jac}(C_g)(\mathbb{F}_p)$ ($g \in \{2, 3, 4\}$) — can achieve better-than-$\sqrt{p}$ smoothness or sub-$\rho$ index calculus, or whether the prime-field $n = 1$ constraint forces an unconditional **complexity-inversion wall** where Gaudry–Thériault degrades to $\Omega(p^{2 - 2/g}) \ge \Omega(p^{1.00}) \gg O(p^{1/2})$ for every genus $g \ge 2$.

## 2. Five-Panel Experimental Design

All RNG streams, curve generation parameters, prime lists, and budgets are frozen prior to implementation in `SEEDS.json`.

### Panel 1 — Positive Control A: Exact Bielliptic Genus-2 Pullback $\pi_1^* : E_1(\mathbb{F}_p) \to \mathrm{Jac}(C_2)(\mathbb{F}_p)$
- **Curve family:** `24` prime-order short-Weierstrass curves $E_1 : y^2 = x^3 + a x + b$ over prime fields $\mathbb{F}_p$ (`6` curves per bit-rung across `b in {12, 14, 16, 18}`).
- **Bielliptic cover:** $C_2 : Y^2 = F(X) = X^6 + a X^2 + b$ (automatically smooth of genus $2$ whenever $E_1$ has odd prime order $N$, since $b \neq 0$ and $4 a^3 + 27 b^2 \not\equiv 0 \pmod p$), with two $\mathbb{F}_p$-rational points at infinity $\infty_\pm$ and $D_\infty = [\infty_+] + [\infty_-]$.
- **Arithmetic:** Zero-dependency `#![forbid(unsafe_code)]` Rust exact monic degree-$6$ balanced Cantor Mumford arithmetic representing every divisor class in $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ uniquely as $D(u, v, n) = \mathrm{div}_{\mathrm{aff}}(u, v) + n \infty_+ + (2 - \deg u - n)\infty_- - D_\infty$ with $\deg u \le 2$, $\deg v < \deg u$, $u \mid F - v^2$, and $0 \le n \le 2 - \deg u$.
- **Pullback map:** $\pi_1^*(x_0, y_0) = D(X^2 - x_0, y_0, 0)$ and $\pi_1^*(\mathcal{O}_{E_1}) = D(1, 0, 1) = 0_{\mathrm{Jac}}$.
- **Verification:** Across `24` curves $\times$ `100` random `(G, k)` pairs (`2,400` total), check exact injective homomorphism $\pi_1^*([k]G) == [k]\pi_1^*(G)$ AND exact Cantor group-law associativity $(D_1 + D_2) + D_3 == D_1 + (D_2 + D_3)$ on `2,400` random triples.

### Panel 2 — Positive Control B: Live Small-Base-Field $\mathrm{Jac}(C_3)(\mathbb{F}_q)$ Gaudry–Thériault $O(q^{4/3})$ Index Calculus
- **Curve family:** `12` smooth odd-degree genus-$3$ hyperelliptic curves $C_3 : Y^2 = X^7 + c_5 X^5 + c_3 X^3 + c_1 X + c_0$ over the `12` primes $q \in \{13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 59, 67\}$, whose exact Jacobian orders $\#\mathrm{Jac}(C_3)(\mathbb{F}_q) \approx q^3$ (computed via Frobenius zeta function $N_1, N_2, N_3$ and verified by `[#Jac] D == 0`) span `11..18` bits and contain a large prime-order subgroup $N \mid \#\mathrm{Jac}(C_3)(\mathbb{F}_q)$ ($N > q^3 / 4$).
- **Live solver:** Exact odd-degree genus-$3$ Cantor arithmetic + Gaudry–Thériault $O(q^{4/3})$ index calculus:
  - Reduced factor base $\mathcal{F}_B$ of degree-$1$ divisors of size $B = \max(4, \min(M_{\text{full}} - 1, \lfloor 1.5 q^{2/3} \rfloor))$;
  - Harvesting fully-split degree-$3$ divisors $u(X) = (X - r_1)(X - r_2)(X - r_3)$ over $\mathbb{F}_q$ with $1$-large-prime graph merging (converting pairs of $1$-LP partials sharing a large prime $L \notin \mathcal{F}_B$ into full relations over $\mathcal{F}_B$);
  - Exact sparse modular Gaussian elimination over $\mathbb{F}_N$ to extract a nontrivial left kernel vector and recover $k \bmod N$, verified by $[k]G == Q$ in $\mathrm{Jac}(C_3)(\mathbb{F}_q)$.
- **Matched baseline:** Live cycle-free $W = 16$ negation Pollard $\rho$ inside the exact same prime-order subgroup of $\mathrm{Jac}(C_3)(\mathbb{F}_q)$ on the exact same `12` instances.

### Panel 3A — Same-Field $\mathbb{F}_p$ Bielliptic Pullback Smoothness & Single-DOF Wall
- **Curve family:** `28` cold prime-order short-Weierstrass curves $E(\mathbb{F}_p)$ (`7` curves per bit-rung across `b in {12, 14, 16, 18}`), disjoint from Panel 1 seeds.
- **Smoothness audit (`28,000` cold pullback divisors + `28,000` generic $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ divisors):**
  - On each curve, sample `1,000` cold pullback divisors $D = \pi_1^*([a]G + [b]Q) = \langle X^2 - x_0, y_0, 0 \rangle$ and measure:
    1. Exact $\mathbb{F}_p$-splitting rate of $u(X) = X^2 - x_0$ (splits iff $(x_0 / p) = +1$, expected $\approx 0.500$);
    2. Exact symmetric factor-base hit rates for $B_1 = \lceil \sqrt{p} \rceil$ and $B_2 = \lceil p^{1/3} \rceil$ against the exact uniform single-DOF null $2 B / (N - 1)$;
    3. Exact generic-divisor splitting rate of `1,000` full-Jacobian divisors $D \in \mathrm{Jac}(C_2)(\mathbb{F}_p)$ against the generic $2$-DOF rate $\approx \frac{1}{2}(B/p)^2$.
- **Live same-field $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ index calculus:**
  - Across all `28` cold curves (`12..18b`), harvest $B + 1$ relations over $\mathcal{F}_B^{\text{sym}}$ ($B = \lceil p^{1/3} \rceil$) via live Cantor arithmetic on $\pi_1^*([a]G + [b]Q)$, solve the exact `mod N` linear system to recover $k$, and verify $[k]G == Q$.

### Panel 3B — Prime-Field $n = 1$ No-Subfield & Higher-Genus $g \in \{2, 3, 4\}$ Complexity-Inversion Wall
- Certify across all `28` cold prime-order curves that $p$ is prime (extension degree $n = 1$, $0$ proper subfields $\mathbb{F}_q \subsetneq \mathbb{F}_p$, blocking GHS Weil descent unconditionally).
- Evaluate the exact same-field Gaudry–Thériault complexity $p^{2 - 2/g}$ vs $\sqrt{N}$ for $g \in \{2, 3, 4\}$ on every cold curve and at `secp256k1` ($256\text{b}$).
- Run live cycle-free $W = 16$ negation Pollard $\rho$ directly inside $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ on the pullback image $\pi_1^*(E(\mathbb{F}_p))$ across `28` curves $\times$ `4` targets (`112` instances), recording Cantor steps, field ops, wall time, and exact `[k]G == Q` verification.

### Panel 4 — E2E Head-to-Head Benchmarks
Compare all four live verified solvers on matched cost units (counted group operations, `ops30` / GAE, wall time, RAM, and OLS log-log scaling exponent with 95% CI):
1. Native $E(\mathbb{F}_p)$ cycle-free $W = 16$ negation Pollard $\rho$ (`112/112`, `O(1)` RAM);
2. Pullback $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ cycle-free $W = 16$ negation Pollard $\rho$ (`112/112`);
3. Same-field $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ index calculus (`28/28`);
4. Small-$q$ $\mathrm{Jac}(C_3)(\mathbb{F}_q)$ Gaudry–Thériault index calculus positive control (`12/12`) vs matched `Jac(C_3)` Pollard $\rho$ (`12/12`).

### Panel 5 — Core Lean 4 Formalization
Pure zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`, no Mathlib, `0 sorry`, standard axioms `[propext, Quot.sound]` only) in `lean/SameFieldHigherGenusPrymGhsEcWall.lean` with $\ge 150$ public constructive theorems certifying:
- Exact same-field Gaudry–Thériault exponent inversion for all $g \ge 2$;
- Exact composite-field crossover $(g - 2)^2 > 0 \iff g \ge 3$ and general $(n, g)$ threshold $4(g - 1) < n g$;
- Exact same-field generic-divisor $B$-factor-base + sparse-LA bound $W^{g+1} \ge p^{2g}$ ($W \ge p^{2g/(g+1)} \ge p^{4/3} \gg p^{1/2}$);
- Exact $n = 1$ prime-field subfield non-existence;
- Single-DOF bielliptic pullback relation wall ($W \ge N / 2$);
- Concrete `secp256k1` ($256\text{b}$), `P-384`, and `P-521` bit-gap certifications.

## 3. Falsification & Invalidation Criteria

- **Falsifier (would overturn the same-field obstruction):** Any cold prime-order $E(\mathbb{F}_p)$ curve exhibits statistically significant ($> 4\sigma$ and $> 2\times$ null) pullback smoothness excess in Panel 3A, OR same-field $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ index calculus achieves verified E2E OLS slope $< 0.50$ or beats native $W = 16$ Pollard $\rho$ on the `18b` rung.
- **Invalidation:** Any Panel 1 homomorphism or associativity failure; any Panel 2, 3A, 3B, or 4 solver returning an unverified scalar (`[k]G != Q`); any `sorry`, custom axiom, or `native_decide` in Lean 4; or any `benchrec` dirty-tree / timeout failure.

## 4. Epistemic Hygiene & Commit Discipline

- Commit 1: Preregistration (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PGHS-001.yaml`, `experiment.yaml`, `[ ]` in `docs/ACTIVE.md`).
- Commit 2: Zero-dep Rust implementation (`cargo clippy --all-targets -- -D warnings`, `timeout 15 cargo test --release`) + Core Lean 4 formalization (`timeout 120 lake build`), with build caches deleted before commit.
- Commit 3: Clean-tree `benchrec.py` run (`commit_dirty: false`, `wall_s < 20 s`), `REPORT.{md,svg,pdf}` (`< 64 KiB` each), `otto verify` + `otto audit --reverify` + `otto lint-prose REPORT.md`, `[x]` in `docs/ACTIVE.md`, and `prepush_research_gate.py --base origin/main` passing with `STATUS: OK`.
- Every empirical metric, count, ratio, slope, and timing claim carries `[pcc:unverified]`; zero `PCC-*` IDs are minted.
