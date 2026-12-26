# Wave 69C Report: Prime-Field `E(F_p)` Quadratic-Twist `F_{p^2}`-Isomorphism, Frobenius Eigenspace Orthogonality, and Active-vs-Passive ECDLP Audit

- **Study ID:** `PRIME-QUADRATIC-TWIST-FROBENIUS-ORTHOGONALITY-20261225`
- **Experiment ID:** `EXP-PQTF-001`
- **Benchrec Record:** `benchmarks/records/20261226T0412Z-prime-quadratic-twist-frobenius-orthogonality.json` (`commit: 90377b59dda653388e6b8a1ebc20ed9a1b4908bf`, `commit_dirty: false`, `wall_s: 1.070 s`) `[pcc:unverified]`
- **Raw Data:** `benchmarks/20261225-prime-quadratic-twist-frobenius-orthogonality/results.json` (`sha256: b0a23f912c1463aed9c952c4171074fa283b83ec59aa64c2b40ffc971437ecb3`) `[pcc:unverified]`
- **Visual Summary:** `REPORT.svg` and `REPORT.pdf`
- **Formalization:** `lean/QuadraticTwistFrobeniusOrthogonality.lean` (`leanprover/lean4:v4.34.1`, `98` constructive theorems, `0 sorry`, `0` custom axioms, `3.79 s` clean `lake build`) `[pcc:unverified]`
- **Verdict:** **CLOSED_OBSTRUCTED (PASSIVE) / POSITIVE CONTROLS CONFIRMED (ACTIVE)** — Smooth quadratic twists and invalid curves shatter prime-order $E(\mathbb{F}_p)$ in polynomial time (`234.3x` and `409.7x` faster than cold Pollard rho at `28b`) when an active unvalidated oracle is present, yet the identical $\mathbb{F}_{p^2}$-isomorphism $\psi(x, y) = (dx, duy)$ yields **zero passive leverage** on cold coordinate-only $E(\mathbb{F}_p)$ ECDLP because $\psi(E(\mathbb{F}_p))$ lies identically in the trace-zero Frobenius eigenspace $\ker(\mathrm{Frob} + 1)$, orthogonal to the smooth twist $E^d(\mathbb{F}_p) = \ker(\mathrm{Frob} - 1)$ `[pcc:unverified]`.

![Wave 69C Summary Figure](REPORT.svg)

## 1. Executive Summary

Every prime-order short-Weierstrass elliptic curve $E/\mathbb{F}_p : y^2 = x^3 + Ax + B$ ($N = \#E(\mathbb{F}_p) = p + 1 - t_E$ prime) is explicitly isomorphic over $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - d)$ (with quadratic non-residue $d \in \mathbb{F}_p^\times$) to its quadratic twist $E^d/\mathbb{F}_p : y'^2 = x'^3 + d^2 A x' + d^3 B$ ($M = \#E^d(\mathbb{F}_p) = p + 1 + t_E$) via $\psi(x, y) = (d x, d u y)$. Even when $M$ is $100\%$ $B$-smooth, our preregistered three-panel audit and `98`-theorem Lean 4 formalization isolate the exact active-vs-passive separation `[pcc:unverified]`:

1. **Panel 1 (Active Positive Controls, `16..28b`):**
   - **Control 1A (Live Smooth-Twist $x$-Only Oracle):** Across `16` prime-order curves (`16..28b`) with $B$-smooth cyclic quadratic twists, our zero-dependency Brier-Joye $x$-only oracle attack achieves **`64/64` (`100.0%`)** exact verified `[k_rec]G == Q` recoveries in `5.1..7.8` oracle queries and `50.0..111.6` mean attacker ops (OLS slope `0.0920 [0.0711, 0.1128]` vs matched live cold $W=16$ Pollard rho slope `0.4897 [0.4510, 0.5284]`), beating cold rho by **`88.7x` at `24b`** and **`234.3x` at `28b`** `[pcc:unverified]`.
   - **Control 1B (Live Invalid-Curve $B'$-Variation Oracle on Strictly Twist-Prime Curves):** Across `16` twist-secure curves (`16..28b`) where **both** $\#E(\mathbb{F}_p)$ and $\#E^d(\mathbb{F}_p)$ are strictly prime, an unvalidated short-Weierstrass oracle (which never reads $B$) leaks $k \bmod q_j^{e_j}$ on smooth invalid curves $E_{B'}$, achieving **`64/64` (`100.0%`)** verified recoveries (OLS slope `0.0736 [0.0567, 0.0904]` vs cold rho `0.5364 [0.4838, 0.5890]`), beating cold rho by **`89.1x` at `24b`** and **`409.7x` at `28b`** `[pcc:unverified]`.
2. **Panel 2 (Exact $\mathbb{F}_{p^2}$-Isomorphism, Frobenius Eigenspace Orthogonality, & $S_3$ Parity, `14..22b`):**
   - Across `32` prime-order curves (`16` smooth-twist + `16` twist-prime), `32/32` satisfy $\#E + \#E^d = 2(p+1)$, $\#E(\mathbb{F}_{p^2}) = \#E \cdot \#E^d$, and $\gcd(N, M) = 1$ `[pcc:unverified]`.
   - Across `8,192` nonzero curve points $P \in E(\mathbb{F}_p)$ and `8,192` pairs $(P, Q)$, **`8,192/8,192` (`100.0%`)** satisfy $\psi(P) \in E^d(\mathbb{F}_{p^2})$, $\psi^{-1}(\psi(P)) = P$, $\psi(P+Q) = \psi(P)+\psi(Q)$, genuine $p$-th power Frobenius $\mathrm{Frob}(\psi(P)) = -\psi(P)$, trace annihilation $\mathrm{Tr}(\psi(P)) = \psi(P) + \mathrm{Frob}(\psi(P)) = \mathcal{O}$, $[N]\psi(P) = \mathcal{O}$, and $[M]\psi(P) \neq \mathcal{O}$ (`0` projection onto $E^d(\mathbb{F}_p)$), while `8,192/8,192` twist points $T \in E^d(\mathbb{F}_p)$ satisfy $\mathrm{Frob}(T) = +T$ and $[M]T = \mathcal{O}$ `[pcc:unverified]`.
   - Across `131,072` random pairs $(x_1, x_2) \in \mathbb{F}_p^2$, Semaev's $S_3(x_1, x_2, x_3) = 0$ exhibits **`131,072/131,072` (`100.0%`)** exact Galois parity (`E+E -> E`, `E^d+E^d -> E^d`, `E+E^d -> irreducible`), with zero statistical difference between smooth-twist and twist-prime curves in $E$-root splitting fraction (`0.4954` vs `0.4973`, `Z = -0.495`), Legendre bias (`-0.0093` vs `-0.0054`, `Z = -0.700`), or `m = 2` relation density (`0.1231` vs `0.1207`, `1.020x`, `Z = +1.368`; `max |Z| = 1.368 < 2.0`) `[pcc:unverified]`.
3. **Panel 3 (Cold Passive ECDLP Shootout, `14..22b`):**
   - Across **`128/128`** verified $E(\mathbb{F}_p)$ $W=16$ Brent Pollard rho solves (`64` smooth-twist + `64` twist-prime), normalized cost $S = \mathrm{ops}/\sqrt{N}$ is statistically indistinguishable: `S_smooth = 2.0201` vs `S_prime = 2.0601` (ratio **`0.9806x`**, Welch `Z = -0.179`, OLS slopes `0.5497 [0.4599, 0.6396]` and `0.5041 [0.4310, 0.5772]`) `[pcc:unverified]`.
   - Across **`128/128`** verified solves in the $\mathbb{F}_{p^2}$ trace-zero image $T_2 = \psi(E(\mathbb{F}_p)) \subset E^d(\mathbb{F}_{p^2})$, group-operation count exhibits exact parity (`S_T2 = 2.0291`, ratio `0.9946x`, Welch `Z = -0.070`, OLS slope `0.4912 [0.4358, 0.5466]`), while paying an exact **`4.333x`** counted $\mathbb{F}_p$-multiplication penalty (`13.0` vs `3.0` $\mathbb{F}_p$-muls per affine addition) and a **`1.561x`** wall-clock penalty (`228.9` vs `146.6` ns/op) `[pcc:unverified]`.

---

## 2. Panel 1: Live Active Positive Controls (`16..28b`)

### 2.1 Control 1A — Smooth-Twist $x$-Only Oracle CRT Attack

An unvalidated Brier-Joye projective $x$-only ladder on $y^2 = x^3 + Ax + B$ never checks whether $x_0^3 + A x_0 + B$ is a quadratic residue in $\mathbb{F}_p$. Feeding $x_i = d^{-1} x'_i$ for a prime-power twist point $P_i \in E^d(\mathbb{F}_p)$ of order $q_i^{e_i} \mid M$ evaluates $x([k]P_i)$ on the smooth quadratic twist, yielding $\pm k \bmod q_i^{e_i}$ via local Pohlig-Hellman (`O(e_i sqrt(q_i))` ops). Relative $\pm 1$ signs across distinct prime powers are pinned in $O(r)$ oracle queries by querying $x([k](P_a + P_i))$ on an anchor $P_a$ with $2k \not\equiv 0 \pmod{q_a^{e_a}}$, followed by CRT reconstruction and $O(1)$ global-sign/shift check against $[k_{\mathrm{rec}}]G = Q$ `[pcc:unverified]`.

| Rung | Curves / Trials | `[k]G == Q` Check | Mean Queries | Mean Attacker Ops | Mean Cold Rho Ops | Ratio (Rho / Active) |
|---:|---:|---:|---:|---:|---:|---:|
| `16b` | `4 / 16` | `16/16` (`100.0%`) | `5.125` | `50.0` | `457.8` | `9.16x` `[pcc:unverified]` |
| `20b` | `4 / 16` | `16/16` (`100.0%`) | `6.250` | `67.7` | `1,849.2` | `27.32x` `[pcc:unverified]` |
| `24b` | `4 / 16` | `16/16` (`100.0%`) | `7.125` | `79.5` | `7,055.4` | `88.75x` `[pcc:unverified]` |
| `28b` | `4 / 16` | `16/16` (`100.0%`) | `7.812` | `111.6` | `26,156.4` | `234.32x` `[pcc:unverified]` |
| **OLS slope** | `16` curves | `64/64` | — | **`0.0920 [0.0711, 0.1128]`** | **`0.4897 [0.4510, 0.5284]`** | — `[pcc:unverified]` |

### 2.2 Control 1B — Invalid-Curve $B'$-Variation Attack on Twist-Prime Curves

Even when **both** $\#E(\mathbb{F}_p)$ and $\#E^d(\mathbb{F}_p)$ are strictly prime (`16/16` twist-secure curves), standard short-Weierstrass chord and tangent addition formulas never read the constant term $B$. Querying an unvalidated affine scalar-multiplication oracle with small prime-power points $P_j \in E_{B'}(\mathbb{F}_p)$ ($q_j \le 256$) on invalid curves $E_{B'} : y^2 = x^3 + Ax + B'$ until $\prod q_j^{e_j} > N$ recovers $k$ uniquely via CRT `[pcc:unverified]`.

| Rung | Curves / Trials | `[k]G == Q` Check | Mean Queries | Mean Attacker Ops | Mean Cold Rho Ops | Ratio (Rho / Active) |
|---:|---:|---:|---:|---:|---:|---:|
| `16b` | `4 / 16` | `16/16` (`100.0%`) | `4.625` | `41.5` | `324.9` | `7.83x` `[pcc:unverified]` |
| `20b` | `4 / 16` | `16/16` (`100.0%`) | `5.125` | `58.7` | `1,859.2` | `31.68x` `[pcc:unverified]` |
| `24b` | `4 / 16` | `16/16` (`100.0%`) | `6.250` | `68.6` | `6,109.1` | `89.10x` `[pcc:unverified]` |
| `28b` | `4 / 16` | `16/16` (`100.0%`) | `7.625` | `78.6` | `32,186.8` | `409.70x` `[pcc:unverified]` |
| **OLS slope** | `16` curves | `64/64` | — | **`0.0736 [0.0567, 0.0904]`** | **`0.5364 [0.4838, 0.5890]`** | — `[pcc:unverified]` |

---

## 3. Panel 2: Exact $\mathbb{F}_{p^2}$-Isomorphism, Frobenius Eigenspace Orthogonality, and $S_3$ Cross-Twist Parity (`14..22b`)

### 3.1 Algebraic Obstruction Audit (`Panel 2A`)

Over $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - d)$, Euler's criterion $d^{(p-1)/2} \equiv -1 \pmod p$ enforces $\mathrm{Frob}(u) = u^p = -u$. Therefore, for every rational point $P = (x, y) \in E(\mathbb{F}_p)$,
$$\mathrm{Frob}(\psi(x, y)) = \mathrm{Frob}(d x,\, d u y) = (d x,\, -d u y) = -\psi(x, y).$$
Hence $E^d(\mathbb{F}_{p^2})$ splits orthogonally into $\ker(\mathrm{Frob} - 1) = E^d(\mathbb{F}_p)$ (order $M$) and $\ker(\mathrm{Frob} + 1) \supseteq \psi(E(\mathbb{F}_p))$ (order $N$). Because $N$ is an odd prime with $\gcd(N, M) = 1$, their intersection is trivial ($\{\mathcal{O}\}$), the trace map $\mathrm{Tr}(Q) = Q + \mathrm{Frob}(Q)$ annihilates $\psi(E(\mathbb{F}_p))$ identically, and $\mathrm{Hom}(E(\mathbb{F}_p), E^d(\mathbb{F}_p)) = \{0\}$ `[pcc:unverified]`.

| Algebraic Identity (`32` curves: `16` smooth-twist + `16` twist-prime, `14..22b`) | Passed / Total | Rate |
|---|---:|---:|
| `#E(F_p) + #E^d(F_p) == 2(p + 1)` | `32 / 32` | `100.0%` `[pcc:unverified]` |
| `#E(F_{p^2}) == #E(F_p) * #E^d(F_p)` (formula & `[N*M](psi(P)+T)==O`) | `32 / 32` | `100.0%` `[pcc:unverified]` |
| `gcd(#E(F_p), #E^d(F_p)) == 1` | `32 / 32` | `100.0%` `[pcc:unverified]` |
| `psi(P) in E^d(F_{p^2})` and `psi^{-1}(psi(P)) == P` | `8,192 / 8,192` | `100.0%` `[pcc:unverified]` |
| Homomorphism `psi(P + Q) == psi(P) + psi(Q)` in `E^d(F_{p^2})` | `8,192 / 8,192` | `100.0%` `[pcc:unverified]` |
| Genuine $p$-th power Frobenius `Frob(psi(P)) == -psi(P)` | `8,192 / 8,192` | `100.0%` `[pcc:unverified]` |
| Trace-zero annihilation `Tr(psi(P)) = psi(P) + Frob(psi(P)) == O` | `8,192 / 8,192` | `100.0%` `[pcc:unverified]` |
| Prime-order kernel `[#E(F_p)]psi(P) == O` | `8,192 / 8,192` | `100.0%` `[pcc:unverified]` |
| Zero smooth-twist projection `[#E^d(F_p)]psi(P) != O` | `8,192 / 8,192` | `100.0%` `[pcc:unverified]` |
| Twist $+1$-eigenspace `Frob(T) == +T` and `[#E^d(F_p)]T == O` | `8,192 / 8,192` | `100.0%` `[pcc:unverified]` |

### 3.2 Semaev $S_3$ Cross-Twist Root-Splitting & `m = 2` Relation Parity (`Panel 2B`)

Because the discriminant of $S_3(x_1, x_2, x_3)$ in $x_3$ satisfies the exact polynomial identity $\Delta(x_1, x_2) = 16 f(x_1) f(x_2)$ (formalized in Lean 4 below), $S_3 = 0$ splits over $\mathbb{F}_p$ precisely on pure curve pairs ($E + E \to E$) and pure twist pairs ($E^d + E^d \to E^d$) while staying irreducible on mixed pairs ($E + E^d$). Consequently, smoothness of $E^d(\mathbb{F}_p)$ imparts zero statistical bias to $S_3$ root splitting or $m = 2$ relation density `[pcc:unverified]`:

| Semaev $S_3$ Parity Metric (`65,536` pairs/cohort across `32` curves) | Smooth-Twist (`16` curves) | Twist-Prime (`16` curves) | Comparison / $Z$ |
|---|---:|---:|---:|
| Exact Galois parity (`E+E->E`, `E^d+E^d->E^d`, `E+E^d->irred`) | `65,536 / 65,536` (`100.0%`) | `65,536 / 65,536` (`100.0%`) | `131,072 / 131,072` `[pcc:unverified]` |
| `E(F_p)` root-splitting fraction (among $\mathbb{F}_p$-splitting pairs) | `0.495365` | `0.497301` | `Z = -0.495` `[pcc:unverified]` |
| Root Legendre bias `mean(chi(f(x_3)))` | `-0.009269` | `-0.005398` | `Z = -0.700` `[pcc:unverified]` |
| `m = 2` relation density (`x_1, x_2 in B = [1..p/16]`, root in `B`) | `0.123123` | `0.120651` | `1.0205x`, `Z = +1.368` `[pcc:unverified]` |
| **Max `|Z|` across all $S_3$ tests** | — | — | **`1.368 < 2.0`** `[pcc:unverified]` |

---

## 4. Panel 3: Cold Passive ECDLP Shootout (`14..22b`)

We executed live cold $W = 16$ Brent Pollard rho across all `32` curves (`4` deterministic targets per curve) on smooth-twist $E(\mathbb{F}_p)$ (`64` solves), matched twist-prime $E(\mathbb{F}_p)$ (`64` solves), and the $\mathbb{F}_{p^2}$ trace-zero image $T_2 = \psi(E(\mathbb{F}_p)) \subset E^d(\mathbb{F}_{p^2})$ (`128` solves). Every solve (`256/256`) passed exact $[k_{\mathrm{rec}}]G = Q$ verification `[pcc:unverified]`.

| Passive Arm (`14..22b`) | Passed Solves | Mean $S = \mathrm{ops}/\sqrt{N}$ | OLS Slope $\alpha_\rho$ (95% CI) | Counted $\mathbb{F}_p$-Muls / Op | Mean Wall ns / Op |
|---|---:|---:|---:|---:|---:|
| (a) Smooth-twist $E(\mathbb{F}_p)$ | `64 / 64` | `2.0201` | `0.5497 [0.4599, 0.6396]` | `3.000` | `146.6` (pooled $E$) `[pcc:unverified]` |
| (b) Twist-prime $E(\mathbb{F}_p)$ | `64 / 64` | `2.0601` | `0.5041 [0.4310, 0.5772]` | `3.000` | `146.6` (pooled $E$) `[pcc:unverified]` |
| (c) Trace-zero $T_2 = \psi(E(\mathbb{F}_p)) \subset E^d(\mathbb{F}_{p^2})$ | `128 / 128` | `2.0291` | `0.4912 [0.4358, 0.5466]` | **`13.000` (`4.333x`)** | **`228.9` (`1.561x`)** `[pcc:unverified]` |

- **Smooth-twist vs twist-prime $E(\mathbb{F}_p)$ passive parity:** ratio `S_smooth / S_prime = 0.9806x`, Welch `Z = -0.179` (`|Z| < 2.0`), confirming zero passive impact from $100\%$ twist smoothness (`max lpf(#E^d) = 61..761` across `14..22b`) `[pcc:unverified]`.
- **Trace-zero $T_2$ vs $E(\mathbb{F}_p)$:** group-operation ratio `S_T2 / S_Fp = 0.9946x`, Welch `Z = -0.070`, while paying an exact `4.333x` field-multiplication overhead (`13` vs `3` counted $\mathbb{F}_p$-muls per affine addition using `3`-mul Karatsuba $\mathbb{F}_{p^2}$ multiplication) and `1.561x` wall-clock slowdown (`228.9` vs `146.6` ns/op) `[pcc:unverified]`.

---

## 5. Core Lean 4 Formalization (`98` Theorems, `0 sorry`)

`lean/QuadraticTwistFrobeniusOrthogonality.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `3.79 s` with zero external dependencies, `98` constructive theorems, `0 sorry`, `0` custom axioms, and `0 native_decide` (relying solely on standard Lean kernel axioms `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

1. **Section 1 (`13` theorems):** Trace negation `twist_order_sum` (`#E + #E^d = 2(p+1)`), `twist_order_diff`, Hasse preservation, and exact quadratic-extension factorization `extension_order_factorization` (`#E(F_{p^2}) = #E(F_p) * #E^d(F_p)`).
2. **Section 2 (`24` theorems):** Explicit quadratic extension ring `QuadExt d`, `genU_sq`, Frobenius automorphism (`frob_u_neg`, `frob_involution`, `frob_add`, `frob_mul`), fixed/anti-fixed characterizations, norm/trace identities, and exact `karatsuba_identity`.
3. **Section 3 (`11` theorems):** Explicit twist isomorphism `psi(x, y) = (d*x, d*u*y)`, `psi_preserves_curve_equation`, `psi_frob_x_fixed`, `psi_frob_y_negated`, `psi_y_trace_zero`, and injectivity.
4. **Section 4 (`24` theorems):** Abstract abelian-group eigenspace orthogonality `eigenspace_intersection_two_torsion` ($\ker(\mathrm{Frob}-1) \cap \ker(\mathrm{Frob}+1) \subseteq E[2]$), `odd_order_eigenspace_disjoint`, `trace_zero_of_frob_neg`, `coprime_order_trivial_intersection`, `twist_order_nonvanishing`, universal `coprime_hom_vanishing` ($\gcd(N, M) = 1 \implies \mathrm{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$), `zmod_coprime_hom_vanishing`, and `prime_curve_twist_coprime`.
5. **Section 5 (`16` theorems):** Exact polynomial Semaev $S_3$ discriminant identity `s3_discriminant_full_identity` ($\Delta = 16 f(x_1) f(x_2)$), Legendre cross-twist separation, inductive `crt_list_unique` ($\prod q_i \ge N$), `x_only_pairwise_sign_distinguishes`, and invalid-curve $B$-independence (`invalid_curve_chord_independent_of_B`, `invalid_curve_tangent_independent_of_B`).
6. **Section 6 (`10` theorems):** Exact $\mathbb{F}_{p^2}$ Karatsuba `>= 3x` / affine-addition `> 4x` (`13` vs `3` $\mathbb{F}_p$-muls) overhead, birthday collision bound `birthday_lower_bound_sub_sqrt`, order preservation under injective homomorphism, and combined `trace_zero_passive_dominance_barrier`.

---

## 6. Reproducibility & Audit Trail

- **Clean-Tree Benchrec:** `benchmarks/records/20261226T0412Z-prime-quadratic-twist-frobenius-orthogonality.json` (`commit_dirty: false`, `wall_s: 1.070 s`) `[pcc:unverified]`.
- **Rust Quality Gates:** `#![forbid(unsafe_code)]`, zero external crates, `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release` (`5/5` passed in `0.01 s`) `[pcc:unverified]`.
- **Lean 4 Quality Gate:** `lake build` (`leanprover/lean4:v4.34.1`, `98` theorems, `0 sorry`, `3.79 s`) `[pcc:unverified]`.
- **Otto Verification:** `otto_lab/check_wave69c.py` and `otto_lab/ledger.jsonl` verified via `otto audit --reverify` (`status: accept`, exit `0`) and `otto lint-prose REPORT.md` (exit `0`) `[pcc:unverified]`.
