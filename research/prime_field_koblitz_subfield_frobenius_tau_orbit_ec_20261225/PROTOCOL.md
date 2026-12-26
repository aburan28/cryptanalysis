# Protocol: Koblitz / Subfield Frobenius `tau`-Orbit Rho Speedup vs Prime-Field `E(F_p)` Wall (`PRIME-KOBLITZ-SUBFIELD-FROBENIUS-TAU-ORBIT-EC-WALL-20261225`)

- **Study ID:** `PRIME-KOBLITZ-SUBFIELD-FROBENIUS-TAU-ORBIT-EC-WALL-20261225`
- **Expspec ID:** `EXP-PKOB-001`
- **Branch:** `research/prime-koblitz-subfield-frobenius-tau-orbit-ec-20261225`
- **Base Commit:** `b37a2790a0`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, slope, count, or timing claim is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only), synthetic Koblitz and synthetic prime-order `E(F_p)` curves only.

## 1. Research Questions

On Koblitz / subfield curves $E_a(\mathbb{F}_{q^m})$ (such as NIST `K-283`, `K-409`, `K-571` over $\mathbb{F}_{2^m}$), the $q$-power Frobenius endomorphism $\tau(x, y) = (x^q, y^q)$ has order $m$ on the curve, generating an automorphism/equivalence group $\langle -1, \tau \rangle$ of size $2 m$ that gives Wiener–Zuccherato / Gallant–Lambert–Vanstone (`1998`) a real $\sqrt{2 m}$ speedup on Pollard $\rho$ (plus doubling-free $\tau$-adic scalar multiplication). We methodically test and formally separate:

- **Q1 (Positive Control A — Live Binary Koblitz `E_a(F_{2^m})` `<-1, tau>` Quotient Pollard Rho):** Across `4` binary Koblitz curves $E_a(\mathbb{F}_{2^m})$ for $m \in \{11, 13, 17, 19\}$ (`16` targets per curve = `64` targets), does our exact `<-1, tau>` quotient Pollard $\rho$ verify `100.0%` Frobenius eigenvalue $[\lambda_\tau]P = \tau(P)$ and $|\text{Orb}_{\langle -1, \tau \rangle}(P)| = 2 m$, recover `64/64` exact discrete logs, and deliver the expected $\approx \sqrt{m}$ speedup over negation-only $\rho$ and $\approx \sqrt{2 m}$ speedup over plain $\rho$, while STILL scaling at OLS $\approx 0.50$ in $\log_2(N)$ `[pcc:unverified]`?
- **Q2 (Positive Control B — Live Doubling-Free `tau`-adic Scalar Multiplication):** Across `640` targets (`160` random scalars per Koblitz curve across $m \in \{11, 13, 17, 19\}$), does exact Solinas $\tau$-adic NAF (`TNAF`, zero point doublings!) agree `640/640` (`100.0%`) with binary double-and-add on $E_a(\mathbb{F}_{2^m})$ `[pcc:unverified]`?
- **Q3 (Prime-Field `m = 1` Frobenius Triviality & Base-Change Fixed-Point Wall):** Across `28` cold generic prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28,000` cold points $P = [k]G$), do `28,000/28,000` (`100.0%`) satisfy $\pi(P) = (x^p, y^p) = P$ ($|\text{Orb}_\pi(P)| = 1$ identically, `0/28` curves with $|\text{Orb}_\pi| > 1$) and $|\text{Aut}(E)| = 2$ (`j not in {0, 1728}`), and after explicitly lifting `16` curves to $E(\mathbb{F}_{p^3})$ ($\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c)$), do `1,600/1,600` extension points $R \in E(\mathbb{F}_{p^3}) \setminus E(\mathbb{F}_p)$ exhibit $|\text{Orb}_\pi(R)| = 3$ while `1,600/1,600` (`100.0%`) base-changed $\mathbb{F}_p$-rational points $P \in E(\mathbb{F}_p) \subset E(\mathbb{F}_{p^3})$ STILL satisfy $|\text{Orb}_\pi(P)| = 1$ `[pcc:unverified]`?
- **Q4 (Cold `E(F_p)` Quotient-Rho Equivalence-Class Ceiling & E2E Head-to-Head):** Across the `28` cold prime-order $E(\mathbb{F}_p)$ curves (`112` cold targets), do plain $\rho$, `<-1>` negation $\rho$, and `<-1, pi>` Frobenius-negation $\rho$ all achieve `112/112` exact solves at OLS $\approx 0.50$, with `~ sqrt(2)` speedup from negation alone and exact `1.000x` (`|Welch Z| < 1.0`, `0.000` bits!) from adding $\pi$ over negation alone `[pcc:unverified]`?
- **Q5 (Core Lean 4 Formalization):** Can we prove `>= 150` constructive zero-`sorry` theorems in zero-dependency core Lean 4 (`v4.34.1`, `[propext, Quot.sound]` only, `lake build < 15 s`) certifying Fermat/Frobenius prime-field triviality ($|\text{Orb}_\pi(P)| = 1$ even after base-change $E(\mathbb{F}_p) \to E(\mathbb{F}_{p^m})$), Koblitz $\tau^2 - \mu \tau + 2 = 0$ and `TNAF` step exactness, the `<= sqrt(2*m)` Wiener–Zuccherato bound & logarithmic ceiling ($2 m \ll N^\varepsilon$), and concrete `NIST K-283`, `NIST P-256`, and `secp256k1` security certifications `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Binary Koblitz `E_a(F_{2^m})` Quotient Pollard Rho

### 2.1 Curve Corpus (`4` Standard Binary Koblitz Curves, `m in {11, 13, 17, 19}`)
All four curves are standard prime-subgroup binary Koblitz curves $E_a : y^2 + x y = x^3 + a x^2 + 1$ over $\mathbb{F}_{2^m} = \mathbb{F}_2[z]/(f_m(z))$ with exact cofactor $h \in \{2, 4\}$ and prime subgroup order $N$:
- `m = 11`, $a = 1$ ($\mu = +1$), $f_{11}(z) = z^{11} + z^2 + 1$, $\#E_1(\mathbb{F}_{2^{11}}) = 1982 = 2 \cdot 991$ ($N = 991$, `10b`)
- `m = 13`, $a = 0$ ($\mu = -1$), $f_{13}(z) = z^{13} + z^4 + z^3 + z + 1$, $\#E_0(\mathbb{F}_{2^{13}}) = 8012 = 4 \cdot 2003$ ($N = 2003$, `11b`)
- `m = 17`, $a = 1$ ($\mu = +1$), $f_{17}(z) = z^{17} + z^3 + 1$, $\#E_1(\mathbb{F}_{2^{17}}) = 131174 = 2 \cdot 65587$ ($N = 65587$, `17b`)
- `m = 19`, $a = 1$ ($\mu = +1$), $f_{19}(z) = z^{19} + z^5 + z^2 + z + 1$, $\#E_1(\mathbb{F}_{2^{19}}) = 525086 = 2 \cdot 262543$ ($N = 262543$, `19b`)

### 2.2 Orbit & Eigenvalue Verification
- Verify exact Frobenius characteristic identity $\tau^2(P) - [\mu]\tau(P) + [2]P = \mathcal{O}$, exact scalar eigenvalue $[\lambda_\tau]P = \tau(P)$ ($\lambda_\tau^2 - \mu \lambda_\tau + 2 \equiv 0 \pmod N$, $\text{ord}_N(\lambda_\tau) = m$), and exact orbit cardinality $|\text{Orb}_{\langle -1, \tau \rangle}(P)| = 2 m$ across `100` subgroup points per curve (`400/400`).

### 2.3 Matched Quotient Pollard Rho Solvers (`16` Targets/Curve = `64` Targets)
On identical deterministic targets $Q = [k_{\text{secret}}]G$ ($k_{\text{secret}} \in [2, N-2]$) using identical Brent cycle detection and `W = 64` adding walk with deterministic fruitless-2-cycle doubling escape and deterministic restart on any degenerate $\Delta b \equiv 0 \pmod N$:
1. **`koblitz_rho_plain`:** No equivalence class (`canon(P) = P`, $|\text{Orb}| = 1$).
2. **`koblitz_rho_neg`:** Negation equivalence class `<-1>` (`canon(P) = min(P, -P)`, $|\text{Orb}| = 2$).
3. **`koblitz_rho_frob_neg`:** Full Frobenius-negation quotient `<-1, tau>` (`canon(P) = min_{0 <= j < m, s in {+1,-1}} (s * tau^j(P))`, $|\text{Orb}| = 2 m$).
All `3 x 64 = 192` solves MUST verify `[k_rec]G == Q`. Measure exact group steps, exact field ops, ratios `plain / frob_neg` ($\approx \sqrt{2 m}$) and `neg / frob_neg` ($\approx \sqrt{m}$), and OLS log-log slope of steps vs $\log_2(N)$.

## 3. Panel 2: Positive Control B — Live Doubling-Free `tau`-adic Scalar Multiplication

Across all `4` Koblitz curves (`160` deterministic scalars $k \in [1, N-1]$ per curve = `640` targets):
- Compute $[k]G$ via standard binary double-and-add (`ec_mul_binary`, counting EC point doublings and EC additions).
- Compute $[k]G$ via exact Solinas $\tau$-adic NAF (`ec_mul_tnaf`, zero EC point doublings, counting Frobenius squarings $\tau(P) = (x^2, y^2)$ and EC additions).
- Verify `640/640` (`100.0%`) exact point equality, `0` EC point doublings for `ec_mul_tnaf`, and `100%` NAF non-adjacency (`u_j * u_{j+1} == 0`).

## 4. Panel 3A: Prime-Field `m = 1` Frobenius Triviality & Base-Change Fixed-Point Wall

- Sample `28` cold prime-order generic $E(\mathbb{F}_p)$ curves across `b in {12, 13, 14, 15, 16, 17, 18}` (`4` curves per bit-length, strictly prime $N = \#E(\mathbb{F}_p) \ne p$, $j(E) \notin \{0, 1728\}$), ensuring at least `16` curves have $p \equiv 1 \pmod 3$ for direct cubic binomial extension $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c)$ (with non-cube $c^{(p-1)/3} \not\equiv 1 \pmod p$).
- On all `28` curves (`1,000` cold points $P = [k]G$ per curve = `28,000` points): explicitly compute $\pi(P) = (x^p \bmod p, y^p \bmod p)$ via modular exponentiation and verify `28,000/28,000` satisfy $\pi(P) = P$ ($|\text{Orb}_\pi(P)| = 1$), `0/28` curves have $|\text{Orb}_\pi| > 1$, and `28/28` curves satisfy $j(E) \notin \{0, 1728\}$ ($|\text{Aut}(E)| = 2$, $|\langle -1, \pi \rangle| = 2$).
- On `16` $p \equiv 1 \pmod 3$ curves, construct $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c)$ and lift $E(\mathbb{F}_p) \hookrightarrow E(\mathbb{F}_{p^3})$:
  - Test `100` base-changed $\mathbb{F}_p$-rational points per curve (`1,600` points): verify `1,600/1,600` satisfy $\pi(P) = (x^p, y^p) = P$ ($|\text{Orb}_\pi(P)| = 1$)!
  - Test `100` non-$\mathbb{F}_p$ extension points $R \in E(\mathbb{F}_{p^3}) \setminus E(\mathbb{F}_p)$ per curve (`1,600` points): verify `1,600/1,600` lie on $E(\mathbb{F}_{p^3})$ and satisfy $\pi(R) \ne R$, $\pi^2(R) \ne R$, $\pi^3(R) = R$ ($|\text{Orb}_\pi(R)| = 3$)!

## 5. Panel 3B & Panel 4: Cold `E(F_p)` Quotient-Rho Ceiling & E2E Head-to-Head

- Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4` cold targets per curve = `112` targets), execute `3` exact $O(1)$-memory Brent Pollard $\rho$ engines (`W = 64` adding walk with 2-cycle doubling escape):
  1. `fp_rho_plain` (`canon(P) = P`, $|\text{Orb}| = 1$),
  2. `fp_rho_neg` (`canon(P) = min(P, -P)`, $|\text{Orb}| = 2$),
  3. `fp_rho_frob_neg` (`canon(P) = min(P, -P, pi(P), -pi(P))`, explicitly computing $\pi(P) = (x^p \bmod p, y^p \bmod p)$ at every step!).
- Verify `112/112` exact `[k_rec]G == Q` solves for all `3` engines, `~ sqrt(2)` step speedup from `fp_rho_neg` over `fp_rho_plain`, exact `1.000x` (`|Welch Z| < 1.0`, `0.000` bits!) step ratio between `fp_rho_frob_neg` and `fp_rho_neg` (plus increased `fmul` cost from computing `(x^p, y^p)`), and OLS log-log slope $\approx 0.50$ across all `3` engines.
- Compile Panel 4 E2E head-to-head comparison across Koblitz `<-1, tau>` $\rho$, cold $E(\mathbb{F}_p)$ `<-1>` $\rho$, and cold $E(\mathbb{F}_p)$ `<-1, pi>` $\rho$.

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

- File: `lean/KoblitzSubfieldFrobeniusTauOrbitEcWall.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 150` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`.
- Certifies: Fermat/Frobenius prime-field triviality (`frobenius_orbit_size_one_over_fp`, base-change fixed-point invariance), Koblitz $\tau^2 - \mu\tau + 2 = 0$ and exact `TNAF` step arithmetic, `<= 2*m` quotient orbit bound & Wiener–Zuccherato `<= sqrt(2*m)` logarithmic ceiling, generic prime-field $|\text{Aut}(E)| \in \{2, 4, 6\}$ ceiling, and concrete `NIST K-283`, `NIST K-409`, `NIST K-571`, `NIST P-256`, and `secp256k1` security certifications.

## 7. Invalidating & Censoring Conditions
- Any Koblitz Frobenius eigenvalue or `2*m` orbit mismatch, or any `TNAF` vs binary scalar-mul mismatch invalidates Panels 1–2.
- Any prime-field point with $\pi(P) \ne P$ or any `E(F_{p^3})` base-changed $\mathbb{F}_p$-point with $|\text{Orb}_\pi(P)| \ne 1$ invalidates Panel 3A.
- Any ECDLP solve failing `[k_rec]G == Q` invalidates Panels 1 or 3B.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
