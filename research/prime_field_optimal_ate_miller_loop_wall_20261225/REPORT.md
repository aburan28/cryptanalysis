# Wave 100D Report: Optimal-Ate / Tate Miller-Loop Pairing Transfer, Trivial-Codomain Collapse $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$, and the Huge-Embedding-Degree Wall on Prime-Order $E(\mathbb{F}_p)$

- **Study ID:** `PRIME-ELLIPTIC-CURVE-PAIRING-OPTIMAL-ATE-MILLER-LOOP-WALL-20261225`
- **Expspec ID:** `EXP-PATE-001`
- **Branch:** `research/prime-optimal-ate-miller-loop-ec-20261225`
- **Benchrec Record:** [`20261226T1451Z-prime-optimal-ate-miller-loop.json`](../../benchmarks/records/20261226T1451Z-prime-optimal-ate-miller-loop.json) (`commit_dirty: false`, `wall_s: 0.623 s` `[pcc:unverified]`)
- **Raw Evidence:** [`results.json`](../../benchmarks/20261225-prime-optimal-ate-miller-loop/results.json) (SHA-256 `984f76731f23975c6ae2ce3429accac41fa5a7331f0f863e9668f483b5eedf5c` `[pcc:unverified]`)
- **Visuals:** [`REPORT.svg`](REPORT.svg), [`REPORT.pdf`](REPORT.pdf)
- **Lean 4 Formalization:** [`OptimalAteMillerLoopEcWall.lean`](lean/OptimalAteMillerLoopEcWall.lean) (`234` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `4.26 s` CPU build `[pcc:unverified]`)
- **Verdict:** **CLOSED_OBSTRUCTION (Scoped Negative on Cold Prime-Order $E(\mathbb{F}_p)$)** — both pairing positive controls succeed at `100.0%` (`1,600/1,600` $k = 2$ and `600/600` $k = 3$ exact bilinearity & Ate-vs-Tate consistency, `12/12` shortened Ate loops at `0.516x` Miller ops, `16/16` live Tate + $T_2(\mathbb{F}_p)$ $\mathbb{Z}[i]$ 1LP quadratic-line-sieve IC solves at strictly sub-rho `OLS = 0.3152`, and `1,600/1,600` + `600/600` `O(log p)` pairing `DDH` decisions at `OLS = 0.0973`), while on `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28,000` targets) `28/28` satisfy $\gcd(N, p^d - 1) = 1$ for $d \in \{1, 2, 3, 4, 6, 12\}$ (`median ord_N(p)/N = 0.5000`), `28,000/28,000` (`100.0%`) raw Miller outputs are already $N$-th powers in $\mathbb{F}_p^*$ ($\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$) with `99.986%` / `99.989%` raw bilinearity failures, `0/28` curves leak (`pooled MI_bc = 0.00000` bits, `max |Z| = 2.973`, cold `DDH = 50.04%`), `W = 16` negation Pollard $\rho$ verifies `112/112` cold solves (`OLS = 0.5185`, `576 B` `O(1)` RAM), and storing a single $\mathbb{F}_{p^k}$ target element scales at `OLS = 1.0410` (`1,750.3x` Pollard $\rho$ ops already at `18b`) `[pcc:unverified]`.

---

## 1. Executive Summary & Decision-Rule Audit

| Panel | Target Regime | Method | Solves / Checks | Scaling / Leakage Metric | Outcome |
|---|---|---|---:|---|---|
| **Panel 1 (Control A)** | `16` $k = 2$ (`12..20b`) + `12` $k = 3$ MNT (`10..16b`) | Miller Tate/Ate + $T_2(\mathbb{F}_p)$ $\mathbb{Z}[i]$ 1LP IC | `1,600/1,600` ($k=2$), `600/600` ($k=3$ bilin & Ate=Tate), `16/16` IC `[pcc:unverified]` | IC `OLS = 0.3152` (`rnd 0.3043` vs $\rho$ `0.5693`); Ate `0.516x` Miller ops (`12/12`) `[pcc:unverified]` | **PASS (sub-rho & shortened loop)** `[pcc:unverified]` |
| **Panel 2 (Control B)** | `16` $k = 2$ + `12` $k = 3$ MNT curves | Live pairing `DDH` / co-`DDH` oracle | `1,600/1,600` ($k=2$: `800` TP / `800` TN), `600/600` ($k=3$) `[pcc:unverified]` | `0` FP, `0` FN, `k=2` `DDH` `OLS = 0.0973 << 0.50` (`O(log p)`) `[pcc:unverified]` | **PASS (`O(log p)` exact)** `[pcc:unverified]` |
| **Panel 3A (Cold Wall A)** | `28` cold $E(\mathbb{F}_p)$ (`12..18b`, `28,000` targets) | Embedding degree $k = \operatorname{ord}_N(p)$ & $\mathbb{F}_p^*$ $N$-th power check | `28/28` coprime ($d \le 12$), `28,000/28,000` Fermat & $N$-th powers `[pcc:unverified]` | `min ord_N(p) = 205`, `med ord/N = 0.5000`, raw fail `99.986%` ($f_N$) / `99.989%` ($f_{t-1}$) `[pcc:unverified]` | **CODOMAIN TRIVIAL WALL** `[pcc:unverified]` |
| **Panel 3B (Cold Wall B)** | `28` cold $E(\mathbb{F}_p)$ (`28,000` targets, `2,800` DDH) | Raw $f_N, f_{t-1}, f_3, f_5$ & Legendre symbols | `0/28` leaks, `0/28` cold `DDH` breaks, `0/28` (`0/112`) cold solves `[pcc:unverified]` | `AUC = 0.4977 / 0.5029`, `pooled MI_bc = 0.00000` b, `max |Z| = 2.973`, `DDH = 50.04%` `[pcc:unverified]` | **NULL / BLINDNESS CONFIRMED** `[pcc:unverified]` |
| **Panel 4 (E2E Cold)** | `28` cold $E(\mathbb{F}_p)$ (`12..18b`, `112` targets) | `W = 16` negation Pollard $\rho$ vs $\mathbb{F}_{p^k}$ bits | `112/112` $\rho$ verified (`24` restarts) vs `0/28` IC & raw Miller `[pcc:unverified]` | $\rho$ `OLS = 0.5185` (`S = 1.560`, `576 B`) vs $\mathbb{F}_{p^k}$ bits `OLS = 1.0410` (`1,750.3x` at `18b`) `[pcc:unverified]` | **GENERIC $\Omega(\sqrt{N})$ FLOOR** `[pcc:unverified]` |
| **Panel 5 (Lean 4)** | Core Lean 4 `v4.34.1` (zero deps) | Constructive formal proofs | `234` theorems (`>= 150` target), `0 sorry` `[pcc:unverified]` | `[propext, Quot.sound]` only, `secp256k1` & `P-256` $d \le 12$ + `2^{128}` certified `[pcc:unverified]` | **CERTIFIED** `[pcc:unverified]` |

All six pre-registered predictions (`P1`–`P6`) and all three decision rules (`R1`–`R3`) passed with zero invalidations `[pcc:unverified]`.

---

## 2. Panel 1: Positive Control A — Live Miller Tate & Shortened Ate Pairings + Sub-Rho $T_2(\mathbb{F}_p)$ Transfer

1. **Supersingular $k = 2$ Transfer (`16` curves, `12..20b`, $p = 4N - 1$, $E: y^2 = x^3 + x$, $\phi(x, y) = (-x, iy)$):**
   Exact Miller Tate pairing $e_N(P, \phi(Q)) = f_{N, P}(\phi(Q))^{(p^2 - 1)/N}$ verified `1,600/1,600` (`100.0%`) non-degeneracy and bilinearity `[pcc:unverified]`. Live Tate transfer into $\mu_N \subset T_2(\mathbb{F}_p)$ followed by 2D Gauss–Lagrange lattice reduction + 1LP quadratic-line-sieve index calculus over Gaussian primes $q \equiv 1 \pmod 4$ solved `16/16` (`100.0%`) exact `[k_rec]G == Q` instances at strictly sub-rho `OLS(grp+LA) = 0.3152 < 0.32 << 0.50` (`OLS(rounds) = 0.3043`, `OLS(total_ops) = 0.4145`) versus matched `W = 16` negation Pollard $\rho$ (`16/16`, `OLS = 0.5693`) in `46.30 ms` total (including Panel 1B) `[pcc:unverified]`.

| Bit-length $b$ | $k=2$ Curves | Tate Bilin Pass | $T_2$ IC Solved | Mean IC `grp+LA` Ops | Mean IC Rounds | Matched $\rho$ Solved | Mean $\rho$ Ops |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2` | `200/200` | `2/2` | `202.0` | `5.5` | `2/2` | `26.0` |
| `13b` | `2` | `200/200` | `2/2` | `293.5` | `12.5` | `2/2` | `69.5` |
| `14b` | `2` | `200/200` | `2/2` | `412.0` | `10.0` | `2/2` | `56.5` |
| `15b` | `2` | `200/200` | `2/2` | `438.5` | `12.5` | `2/2` | `59.5` |
| `16b` | `2` | `200/200` | `2/2` | `605.5` | `17.0` | `2/2` | `198.5` |
| `17b` | `2` | `200/200` | `2/2` | `544.0` | `17.0` | `2/2` | `85.5` |
| `18b` | `2` | `200/200` | `2/2` | `707.5` | `21.5` | `2/2` | `282.0` |
| `20b` | `2` | `200/200` | `2/2` | `1,478.0` | `38.5` | `2/2` | `894.5` |

*(All table values `[pcc:unverified]`.)*

2. **Shortened Ate vs Full Tate on $k = 3$ MNT Curves (`12` curves, `10..16b`, $p = 12\ell^2 - 1$, $t = -1 \pm 6\ell$, $N = p + 1 - t$):**
   Across all `12` MNT curves (both positive and negative $t - 1$ branches, over irreducible $\mathbb{F}_{p^3} = \mathbb{F}_p[v]/(v^3 + c_1 v + c_0)$ with explicit $G_2 = E(\mathbb{F}_{p^3})[N] \cap \ker(\pi - [p])$ generator), BOTH full Tate $e_N(Q, P)$ and shortened Ate $a_T(Q, P) = f_{t-1, Q}(P)^{(p^3 - 1)/N}$ verified `600/600` (`100.0%`) non-degeneracy, bilinearity, and exact algebraic consistency $a_T(Q, P)^{3 T^2 \bmod N} = e_N(Q, P)^{(T^3 - 1)/N \bmod N}$, with `12/12` shortened Miller loops (`mean log2(|t-1|)/log2(N) = 0.5687`, approaching $1/\varphi(3) = 0.500$, and `mean Ate/Tate Miller-op ratio = 0.5161`) `[pcc:unverified]`.

| Curve ($b$, $\ell$) | $p$ | $N$ | $t$ | $|t - 1|$ | $\frac{\log_2 |t-1|}{\log_2 N}$ | Tate Miller Ops | Ate Miller Ops | Bilin / Ate=Tate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` ($\ell=7,+$) | `587` | `547` | `+41` | `40` | `0.585` | `42` | `22` | `50/50` / `50/50` |
| `10b` ($\ell=7,-$) | `587` | `631` | `-43` | `44` | `0.587` | `48` | `24` | `50/50` / `50/50` |
| `11b` ($\ell=13,+$) | `2,027` | `1,951` | `+77` | `76` | `0.572` | `56` | `28` | `50/50` / `50/50` |
| `12b` ($\ell=14,+$) | `2,351` | `2,269` | `+83` | `82` | `0.570` | `56` | `28` | `50/50` / `50/50` |
| `13b` ($\ell=25,+$) | `7,499` | `7,351` | `+149` | `148` | `0.561` | `64` | `32` | `50/50` / `50/50` |
| `14b` ($\ell=29,-$) | `10,091` | `10,267` | `-175` | `176` | `0.560` | `62` | `32` | `50/50` / `50/50` |
| `15b` ($\ell=37,-$) | `16,427` | `16,651` | `-223` | `224` | `0.557` | `64` | `32` | `50/50` / `50/50` |
| `16b` ($\ell=68,-$) | `55,487` | `55,897` | `-409` | `410` | `0.550` | `76` | `40` | `50/50` / `50/50` |

*(Representative subset of the `12` MNT curves; all `12/12` verified `50/50` in `results.json`; all values `[pcc:unverified]`.)*

---

## 3. Panel 2: Positive Control B — Live `O(log p)` Pairing `DDH` Oracle

Across `16` $k = 2$ curves (`1,600` tuples = `800` true + `800` random), the live Tate pairing `DDH` oracle $e_N([a]G, \phi([b]G)) \stackrel{?}{=} e_N(G, \phi([c]G))$ achieved **`1,600/1,600` (`100.0%`)** exact accuracy (`800` TP, `800` TN, `0` FP, `0` FN) with `OLS` slope in $\log_2(p)$ equal to **`0.0973 << 0.50`** (`O(log p)` logarithmic scaling), while across the `12` $k = 3$ MNT curves (`600` co-DDH tuples = `300` true + `300` random), the shortened Ate pairing oracle achieved **`600/600` (`100.0%`)** exact decisions in `28.44 ms` total `[pcc:unverified]`.

---

## 4. Panel 3A & 3B: Cold Prime-Order $E(\mathbb{F}_p)$ Trivial-Codomain & Raw-Miller Wall (`28` Curves, `28,000` Targets)

Across `28` cold ordinary prime-order curves (`4` each at `12..18b`, `28,000` targets = `1,000`/curve):

1. **Panel 3A (Trivial Codomain $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$ & Huge Embedding-Degree Wall):**
   - `28/28` (`100.0%`) satisfy $\gcd(N, p^d - 1) = 1$ for all $d \in \{1, 2, 3, 4, 6, 12\}$, with exact `min ord_N(p) = 205 >> 12`, **`median ord_N(p)/N = 0.5000`** (`mean = 0.5034`) `[pcc:unverified]`.
   - **`28,000/28,000` (`100.0%`)** cold targets satisfy $f_{N, G}(Q)^{p-1} \equiv 1 \pmod p$ AND **$f_{N, G}(Q) \equiv (f_{N, G}(Q)^{e})^N \pmod p$** ($e = N^{-1} \bmod (p - 1)$) — constructively proving that every single base-field Miller output is already an $N$-th power in $\mathbb{F}_p^*$ ($\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$) `[pcc:unverified]`.
   - Without final exponentiation, raw $f_{N, G}$ fails multiplicative homomorphism on **`27,996/28,000` (`99.986%`)** pairs and raw $f_{t-1, G}$ fails on **`27,997/28,000` (`99.989%`)** pairs `[pcc:unverified]`.
2. **Panel 3B (Raw Miller-Output & Ate-Loop Residue Independence Wall):**
   - Across `28,000` cold targets, raw $f_{N, G}(Q), f_{t-1, G}(Q), f_{3, G}(Q), f_{5, G}(Q)$ and their Legendre symbols yield **`0/28` leaking curves**: `mean AUC = 0.4977` ($f_N$), `0.5029` ($f_{t-1}$), `0.4995` ($f_3$), `0.4953` ($f_5$); `pooled MI_bc = 0.00000` bits ($f_N$ & $f_{t-1}$), `0.00028` bits ($f_3$), `0.00027` bits ($f_5$); `max |Z| = 2.973 < 3.5` (`pooled Z = -0.550` $f_N$, `+0.753` $f_{t-1}$) `[pcc:unverified]`.
   - Cold raw-Miller `DDH` (`2,800` tuples) hits **`1,401/2,800` (`50.04%`, `0/28` breaks)** and naive cold raw-Miller ratio recovery solves **`0/112` (`0/28` curves)** `[pcc:unverified]`.

| Bit-length $b$ | Med $k/N$ | Min $k$ | 3B `AUC` ($f_N$ / $f_{t-1}$) | 3B `MI_bc` $f_N$ (b) | 3B Max `|Z|` | Cold `DDH` | P4 $\rho$ Ops (`16/16`) | P4 $\mathbb{F}_{p^k}$ Bits | $\mathbb{F}_{p^k} / \rho$ |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `12b` | `0.666` | `780` | `0.4893 / 0.5282` | `0.01469` | `1.90` | `50.0%` | `87.9` | `16,850` | `191.7x` |
| `13b` | `0.667` | `826` | `0.5101 / 0.4954` | `0.01250` | `1.96` | `50.0%` | `109.2` | `44,073` | `403.6x` |
| `14b` | `0.300` | `205` | `0.4853 / 0.4977` | `0.00236` | `1.90` | `50.2%` | `146.4` | `47,846` | `326.9x` |
| `15b` | `0.417` | `1,354` | `0.4970 / 0.4916` | `0.00258` | `2.97` | `50.0%` | `195.5` | `163,812` | `837.9x` |
| `16b` | `0.375` | `11,828` | `0.4915 / 0.5015` | `0.00323` | `1.58` | `50.0%` | `427.3` | `392,324` | `918.1x` |
| `17b` | `0.500` | `16,963` | `0.5166 / 0.4943` | `0.00442` | `2.21` | `50.0%` | `369.2` | `627,146` | `1,698.7x` |
| `18b` | `0.333` | `24,723` | `0.4940 / 0.5115` | `0.00044` | `2.34` | `50.0%` | `827.1` | `1,447,631` | `1,750.3x` |

*(All table values `[pcc:unverified]`.)*

---

## 5. Panel 4 & Panel 5: E2E Head-to-Head Benchmarks & Core Lean 4 Formalization

- **Panel 4 (E2E Benchmarks):** Cycle-free `W = 16` negation Pollard $\rho$ verified **`112/112` (`100.0%`)** exact cold solves across `28` curves (`12..18b`) with `OLS = 0.5185`, `mean S = 1.560`, `24` restarts, and constant `576 B` (`O(1)`) RAM, whereas both live $T_2(\mathbb{F}_p)$ IC (`16/16` on $k=2$ control) and raw-Miller/Ate probes drop to **`0/28` (`0/112`)** on cold $E(\mathbb{F}_p)$, and merely storing a SINGLE $\mathbb{F}_{p^k}$ target element requires $k \log_2(p)$ bits scaling at **`OLS = 1.0410 >> 0.50`** (`1,447,631` bits vs `827.1` Pollard $\rho$ ops = **`1,750.3x`** worse already at `18b`) `[pcc:unverified]`.
- **Panel 5 (Core Lean 4 Formalization):** [`lean/OptimalAteMillerLoopEcWall.lean`](lean/OptimalAteMillerLoopEcWall.lean) compiles cleanly under `leanprover/lean4:v4.34.1` (`4.26 s` CPU time) with **`234` public constructive theorems**, `0 sorry`, zero external dependencies, zero `native_decide`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`. It formally proves:
  1. **Exact Triviality of Tate/Ate Codomain:** `tate_codomain_trivial_of_coprime`, `mu_n_trivial_of_coprime`, `all_elements_same_coset_of_coprime`, and `mod_nth_root_recovery` ($\gcd(N, p^d - 1) = 1 \implies \forall a \in \mathbb{F}_{p^d}^*,\; (a^e)^N = a$ and $\mathbb{F}_{p^d}^* / (\mathbb{F}_{p^d}^*)^N = \{1\}$);
  2. **Exact Embedding-Degree Divisibility Criterion:** `emb_deg_divisibility_iff` ($N \mid (p^d - 1) \iff \operatorname{ord}_N(p) \mid d$) and `tate_codomain_trivial_below_emb_deg`;
  3. **Ate Frobenius-Eigenvalue & MNT $k = 3$ Identities:** `ate_frobenius_mod_eq` ($p \equiv t - 1 \pmod N$), `g1_cap_g2_trivial`, `ateTowerSum_mod_eq`, `mnt3_pos_phi3_divisible`, `mnt3_pos_ate_cubic_identity`, and `mnt3_pos_ate_loop_sqrt_bound`;
  4. **Bilinear DDH vs Trivial-Codomain Collapse:** `pairing_decides_ddh_of_nondegenerate` vs `pairing_identically_one_of_coprime` & `no_nondegenerate_pairing_of_coprime`;
  5. **Extension-Field Representation Lower Bound:** `fpkBitWidth_linear_in_order_of_half_deg` & `fpkBitWidth_256bit_half_order`;
  6. **Concrete `secp256k1` & `NIST P-256` Certifications:** `secp256k1_coprime_d1..d12`, `secp256k1_tate_codomain_trivial_d1..d12`, `secp256k1_pollard_rho_128bit_barrier`, `wave100d_secp256k1_unified_wall`, and matching `wave100d_p256_unified_wall` `[pcc:unverified]`.
