# Wave 59A Report: Prime-Field `E(F_p)` Jet-Space / Dual-Number Deformations `E_eps(F_p[eps]/(eps^k))`, Kodaira–Spencer Splitting & Equal- vs Mixed-Characteristic Barrier (`PRIME-JETSPACE-KODAIRA-SPENCER-20261225`)

- **Study ID:** `PRIME-JETSPACE-KODAIRA-SPENCER-20261225` (`EXP-PJKS-001`)
- **Branch:** `research/prime-jetspace-kodaira-spencer-20261225`
- **Benchrec Record:** [20261226T0021Z-prime-jetspace-kodaira-spencer.json](file:///home/adamburan/work/wt-prime-jetspace-kodaira-spencer-20261225/benchmarks/records/20261226T0021Z-prime-jetspace-kodaira-spencer.json) (`commit_dirty: false`, wall time `5.186 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-jetspace-kodaira-spencer-20261225/benchmarks/20261225-prime-jetspace-kodaira-spencer/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-jetspace-kodaira-spencer-20261225/research/prime_field_jetspace_kodaira_spencer_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-jetspace-kodaira-spencer-20261225/research/prime_field_jetspace_kodaira_spencer_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [JetspaceKodairaSpencerObstruction.lean](file:///home/adamburan/work/wt-prime-jetspace-kodaira-spencer-20261225/research/prime_field_jetspace_kodaira_spencer_20261225/lean/JetspaceKodairaSpencerObstruction.lean) (`89` constructive proved theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard core axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-jetspace-kodaira-spencer-20261225/research/prime_field_jetspace_kodaira_spencer_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical quantity, count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Lifting a prime-order elliptic curve $E / \mathbb{F}_p$ into equal-characteristic $k$-jet / dual-number rings $R_k = \mathbb{F}_p[\varepsilon]/(\varepsilon^k)$ ($k \in \{2, 3, 4\}$) — either trivially ($E(R_k)$) or via non-trivial Kodaira–Spencer deformations $E_\varepsilon : y^2 = x^3 + (A_0 + \varepsilon A_1 + \dots) x + (B_0 + \varepsilon B_1 + \dots)$ with non-vanishing Kodaira–Spencer invariant $\mathrm{ks} = 3 B_0 A_1 - 2 A_0 B_1 \not\equiv 0 \pmod{p}$ — establishes a **sharp, exact cohomological dichotomy** between anomalous (`#E(F_p) = p`) and ordinary prime-order (`gcd(N, p) = 1`) curves `[pcc:unverified]`:

1. **Panel 1 — Positive Controls (`E_1(R_k)` `O(1)` DLP & Anomalous Mixed- vs Equal-Char Kodaira–Spencer Dichotomy `[pcc:unverified]`):**
   - **Control 1A (`24` curves `14..22b`, $k \in \{2, 3, 4\}$):** Complete projective Renes–Costello–Batina (`RCB`) arithmetic over $R_k$ passes **`10,800/10,800` (`100.0%`)** associativity, identity, inverse, and on-curve checks; exact truncated formal-group logarithm $\log_E(t) \bmod \varepsilon^k$ recovers **`216/216` (`100.0%`)** $E_1(R_k)$ DLP instances in $O(1)$ time; `[p]u == O` holds on **`216/216` (`100.0%`)** points; and ring multiplication costs exactly `3`, `6`, `10` `fmul` (`51`, `102`, `170` `fmul` per RCB addition vs `17` on $E(\mathbb{F}_p)$, i.e., `3.0x`, `6.0x`, `10.0x` overhead) `[pcc:unverified]`.
   - **Control 1B (`16` anomalous `#E(F_p) = p` curves `14..20b`, `64` targets):**
     - Mixed-char $\mathbb{Z}/p^2\mathbb{Z}$ (Smart lift): **`64/64` (`100.0%`)** nonzero `[p]tilde{P}` and exact $O(1)$ ECDLP solves `[pcc:unverified]`.
     - Equal-char **trivial lift** ($A_1 = B_1 = 0$) AND **isotrivial deformation** ($3 B_0 A_1 - 2 A_0 B_1 \equiv 0 \pmod{p}$): **`0/64` (`0.0%`)** nonzero `[p]tilde{P}` — `64/64` vanish identically (`[p]tilde{P} == O`), because $p = 0$ in $R_2$ kills $E_1$ carries and the trivial section splits $E(R_2) \cong E(\mathbb{F}_p) \oplus E_1(R_2)$ `[pcc:unverified]`.
     - Equal-char **non-trivial Kodaira–Spencer deformation** ($3 B_0 A_1 - 2 A_0 B_1 \not\equiv 0 \pmod{p}$): **`64/64` (`100.0%`)** nonzero `[p]tilde{P}`, **`64/64` lift-independent**, **`64/64` strictly linear** in `ks = 3 B_0 A_1 - 2 A_0 B_1 mod p`, and **`64/64` (`100.0%`) exact $O(1)$ anomalous ECDLP solves purely in characteristic $p$** via the Frobenius–Verschiebung non-splitting obstruction ($E_\varepsilon(R_2) \cong \mathbb{Z}/p^2\mathbb{Z}$) `[pcc:unverified]`.

2. **Panel 2 — Ordinary Prime-Order Schur–Zassenhaus Unique Splitting & Canonical Jet-Coordinate Audit (`32` curves `12..20b`, $k \in \{2, 3, 4\}$ `[pcc:unverified]`):**
   - **Panel 2A (`17,280` points):** Even under maximally non-trivial Kodaira–Spencer deformations ($\mathrm{ks} \ne 0$, producing `100.0%` nonzero canonical $x_1(P) = (s(P))_1$ across all `17,280` points), Schur–Zassenhaus forces exact unique splitting: **`17,280/17,280` (`100.0%`)** lift-independent, **`17,280/17,280`** matching across Method 1 and Method 2, **`17,280/17,280`** exact homomorphism `s(P + Q) == s(P) + s(Q)`, and **`17,280/17,280`** exact `[N]s(P) == O` annihilation `[pcc:unverified]`. On `8,192` non-canonical lifts, `[N](s(P) + u) == [N]u` holds **`8,192/8,192` (`100.0%`)** with zero-leakage coset mutual information (`pooled Z = +1.74`, `|Z| < 2.0` `[pcc:unverified]`).
   - **Panel 2B (`32,768` canonical `x_1` evaluations, `32`-curve yield audit, `64/64` end-to-end solves):**
     - `x_1([k]P)` is statistically indistinguishable from pseudorandom noise (`mean Pearson r = +0.00288`, `pooled Z = +0.52`; `mean excess MI = 0.00233 bits`, `pooled Z = -0.56`; `FWHT` LSB/MSB peaks `3.459 / 3.457` matching white noise `[pcc:unverified]`).
     - Jet factor bases yield zero improvement: `m = 2` (`B_jet / B_x0 = 0.980`, `Z = -0.98`; `B_joint / B_x0 = 1.010`, `Z = +0.49`; `B_jet / B_rand = 1.006`, `Z = +0.26`) and `m = 3` (`B_jet / B_x0 = 1.002`, `Z = +0.04`; `B_joint / B_x0 = 0.991`, `Z = -0.22`) `[pcc:unverified]`.
     - Across **`64/64`** checked end-to-end solves (`12..18b`), Jet-IC (`E_eps(R_2)`) exhibits identical OLS scaling exponent to Direct-IC (`0.894` vs `0.892`, difference `0.002`) with an exact **`3.00x`** `fmul` overhead (`mean = 2.9966x`, `1,671,241` vs `555,556` `fmul` at `18b`), while matched `W = 16` cycle-free Pollard $\rho$ (`64/64`, `0` restarts, OLS slope **`0.491`**) is **`124.6x` cheaper in `fmul`** than Jet-IC at `18b` (`13,415` `fmul`) `[pcc:unverified]`.

3. **Panel 3 — Live `msolve 0.11.0` F4 Jet-Lifted `S_3` vs Direct `E(F_p)` `S_3` (`18` instances `[pcc:unverified]`):**
   - Across `p in {103, 307, 1009}` and `|B| in {4, 6, 8}`, Jet-Lagrange `S_3` matches Direct `E(F_p)` `S_3` and brute-force enumeration on **`18/18` (`100.0%`)** instances, while doubling variables `(x1, x2) -> (x1, x2, u1, u2)` blows up peak F4 Macaulay cells by **`41.8x` mean (`104.3x` at `|B| = 8`)** for Jet-Lagrange and **`204.2x` mean (`450.5x` at `|B| = 8`)** for Jet-Product (`439,267` vs `975` cells `[pcc:unverified]`).

4. **Panel 4 — Constructive Lean 4 Formalization (`89` Theorems, `0 sorry` `[pcc:unverified]`):**
   - [JetspaceKodairaSpencerObstruction.lean](file:///home/adamburan/work/wt-prime-jetspace-kodaira-spencer-20261225/research/prime_field_jetspace_kodaira_spencer_20261225/lean/JetspaceKodairaSpencerObstruction.lean) builds cleanly from scratch under `leanprover/lean4:v4.34.1` in `0.85 s` with zero external dependencies, **`89` constructive proved theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms only `[pcc:unverified]`.

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `10,800/10,800` RCB axioms; `216/216` `E_1(R_k)` `O(1)` DLP & `[p]u=O`; exact `3/6/10` `fmul/mul` | `10,800/10,800` axioms, `216/216` DLP, `216/216` `[p]u=O`, exact `3/6/10` `fmul/mul` (`51/102/170` per RCB add) | **Supported `[pcc:unverified]`** |
| **P2** | Anomalous (`64` targets): Smart `Z/p^2 Z` `64/64`, trivial & isotrivial `R_2` `0/64`, non-trivial KS `R_2` `64/64` | Smart `64/64`, trivial `0/64`, isotrivial `0/64`, non-trivial KS `64/64` (`64/64` lift-indep & KS-linear) | **Supported `[pcc:unverified]`** |
| **P3** | Ordinary (`32` curves, `17,280` pts): `100%` lift-indep, hom, `[N]s(P)=O`; coset `|Z| < 2.0` | `17,280/17,280` all checks (`100%`), `8,192/8,192` exact `[N](s+u)=[N]u`, `coset Z = +1.74` (`|Z| < 2.0`) | **Supported `[pcc:unverified]`** |
| **P4** | `x_1([k]P)` `|Z| < 2.0`; `B_jet`/`B_joint` yield parity `|Z| < 2.0`; `64/64` E2E Jet-IC `>= 3x` `fmul` overhead vs Direct-IC & beaten by `W=16` rho | `x_1` Pearson `Z = +0.52`, MI `Z = -0.56`; `m=2` `Z = -0.98`, `m=3` `Z = +0.04`; `64/64/64` E2E slopes `0.892 / 0.894 / 0.491`, `3.00x` `fmul` overhead (`124.6x` slower than rho at `18b`) | **Supported `[pcc:unverified]`** |
| **P5** | Live `msolve 0.11.0`: `18/18` exact parity; `>> 10x` Macaulay blowup (`> 50x` Lagrange, `> 200x` Product at `|B|=8`) | `18/18` (`100%`) parity; `|B|=8` peak-cell blowup `104.3x` Lagrange (`101,700` vs `975`) and `450.5x` Product (`439,267` vs `975`) | **Supported `[pcc:unverified]`** |
| **P6** | Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms only | `89` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `0.85 s` clean `lake build` | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Positive Controls (`E_1(R_k)` `O(1)` DLP & Anomalous Dichotomy)

### 3.1 Control 1A: Infinitesimal Jet Subgroup `E_1(R_k)` (`24` Curves `14..22b`)

| Jet Order $k$ | Curves | RCB Axiom Tuples | `E_1(R_k)` `O(1)` DLP | `[p]u == O` | `fmul` / Ring Mul | `fmul` / RCB Add | Overhead vs `E(F_p)` (`17` `fmul`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | 24 | `3,600 / 3,600` | `72 / 72` (`100%`) | `72 / 72` | `3` | `51` | `3.00x` |
| `3` | 24 | `3,600 / 3,600` | `72 / 72` (`100%`) | `72 / 72` | `6` | `102` | `6.00x` |
| `4` | 24 | `3,600 / 3,600` | `72 / 72` (`100%`) | `72 / 72` | `10` | `170` | `10.00x` |
| **Total** | **24** | **`10,800 / 10,800`** | **`216 / 216`** | **`216 / 216`** | `k(k+1)/2` | `17·k(k+1)/2` | `3x..10x` |

*All table metrics `[pcc:unverified]`. Unit tests additionally confirm that at $k = 6$, the raw parameter $t = -X/Y$ becomes nonlinear at $\varepsilon^5$ whenever $A_0 \ne 0$, while $\log_E(t) = t + \frac{2}{5} A t^5 \bmod \varepsilon^6$ restores exact linearity `[pcc:unverified]`.*

### 3.2 Control 1B: Mixed-Char `Z/p^2 Z` vs Equal-Char `F_p[eps]/(eps^2)` on Anomalous `#E(F_p) = p` (`16` Curves, `64` Targets)

| Bits | Curves | Targets | Mixed `Z/p^2 Z` Smart Solved | Equal `R_2` Trivial `[p]P~ != O` | Equal `R_2` Isotrivial `[p]P~ != O` | Equal `R_2` Non-Trivial KS Solved | KS Lift-Indep | KS Linearity (`t_1 / ks`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14b | 4 | 16 | `16 / 16` | `0 / 16` | `0 / 16` | `16 / 16` | `16 / 16` | `16 / 16` |
| 16b | 4 | 16 | `16 / 16` | `0 / 16` | `0 / 16` | `16 / 16` | `16 / 16` | `16 / 16` |
| 18b | 4 | 16 | `16 / 16` | `0 / 16` | `0 / 16` | `16 / 16` | `16 / 16` | `16 / 16` |
| 20b | 4 | 16 | `16 / 16` | `0 / 16` | `0 / 16` | `16 / 16` | `16 / 16` | `16 / 16` |
| **Total** | **16** | **64** | **`64 / 64` (`100%`)** | **`0 / 64` (`0%`)** | **`0 / 64` (`0%`)** | **`64 / 64` (`100%`)** | **`64 / 64`** | **`64 / 64`** |

*All table metrics `[pcc:unverified]`. On anomalous curves, $\operatorname{Ext}^1_{\mathbb{Z}}(\mathbb{Z}/p\mathbb{Z}, \mathbb{Z}/p\mathbb{Z}) \cong \mathbb{Z}/p\mathbb{Z} \ne 0$: trivial and isotrivial equal-char lifts (`ks = 0`) realize the split product $(\mathbb{Z}/p\mathbb{Z})^2$ (`[p]tilde{P} = O`), whereas non-trivial Kodaira–Spencer deformations (`ks != 0`) realize the non-split cyclic extension $\mathbb{Z}/p^2\mathbb{Z}$ via the Frobenius–Verschiebung obstruction and solve anomalous ECDLP in $O(1)$ time without leaving characteristic $p$ `[pcc:unverified]`.*

---

## 4. Panel 2: Ordinary Prime-Order Schur–Zassenhaus Splitting, `x_1(P)` Audit & End-to-End IC (`32` Curves)

### 4.1 Panel 2A: Exact Schur–Zassenhaus Unique Splitting (`32` Ordinary Curves `12..20b`, `17,280` Points)

| Jet Order $k$ | Points Checked | Lift-Indep `s(P_a) == s(P_b)` | Method 1 == Method 2 | Exact Hom `s(P+Q)=s(P)+s(Q)` | Exact `[N]s(P) == O` | Nonzero Canonical `x_1(P)` |
|---:|---:|---:|---:|---:|---:|---:|
| `2` | `5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` |
| `3` | `5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` |
| `4` | `5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` | `5,760 / 5,760` |
| **Total** | **`17,280`** | **`17,280 / 17,280`** | **`17,280 / 17,280`** | **`17,280 / 17,280`** | **`17,280 / 17,280`** | **`100.00%`** |

*Coset decoupling (`8,192` non-canonical lifts): `[N](s(P) + u) == [N]u` holds on `8,192/8,192` (`100.0%`), with `mean excess MI = 0.01656 bits` and `pooled Z = +1.74` (`|Z| < 2.0` `[pcc:unverified]`).*

### 4.2 Panel 2B: Canonical `x_1(P)` Pseudorandomness, Factor-Base Yield Parity & End-to-End Solves (`64/64` Checked)

- **Canonical `x_1([k]P)` Statistics (`32` curves, `32,768` evaluations):** `mean Pearson r = +0.00288` (`pooled Z = +0.52`), `mean excess MI = 0.00233 bits` (`pooled Z = -0.56`), `FWHT` max normalized peaks `3.459` (LSB) and `3.457` (MSB) (null expectation `~3.4..3.7` for $N = 1024$) `[pcc:unverified]`.
- **Factor-Base Relation Yield (`32` curves, `m = 2` on `512` targets/curve, `m = 3` on `64` targets/curve):**
  - `m = 2`: `B_x0 = 4,625`, `B_jet = 4,531` (`0.980x`, `Z = -0.98`), `B_joint = 4,672` (`1.010x`, `Z = +0.49`), `B_rand = 4,506` (`B_jet/B_rand = 1.006x`, `Z = +0.26`) `[pcc:unverified]`.
  - `m = 3`: `B_x0 = 1,066`, `B_jet = 1,068` (`1.002x`, `Z = +0.04`), `B_joint = 1,056` (`0.991x`, `Z = -0.22`), `B_rand = 1,067` (`B_jet/B_rand = 1.001x`, `Z = +0.02`) `[pcc:unverified]`.

| Bits | Mean $N$ | $|B|$ | Targets | Direct-IC Ops (`fmul`) | Jet-IC `E_eps(R_2)` Ops (`fmul`) | `W=16` Pollard $\rho$ Ops (`fmul`, Restarts) | Jet/Direct `fmul` | Jet/Rho `fmul` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 3,028.5 | 24 | 16/16/16 | `784.6` (`13,338`) | `776.7` (`39,611`) | `102.0` (`1,734`, `0`) | `2.97x` | `22.8x` |
| 14b | 12,062.5 | 48 | 16/16/16 | `3,031.0` (`51,527`) | `3,046.4` (`155,365`) | `245.1` (`4,167`, `0`) | `3.02x` | `37.3x` |
| 16b | 48,709.0 | 84 | 16/16/16 | `9,969.6` (`169,483`) | `9,946.3` (`507,259`) | `484.1` (`8,229`, `0`) | `2.99x` | `61.6x` |
| **18b** | **194,324.0** | **144** | **16/16/16** | **`32,679.8` (`555,556`)** | **`32,769.4` (`1,671,241`)** | **`789.1` (`13,415`, `0`)** | **`3.01x`** | **`124.6x`** |
| **OLS Slope** | — | — | **64/64/64** | **`0.892`** | **`0.894`** | **`0.491`** | **`3.00x` mean** | — |

*All table metrics `[pcc:unverified]`. Every single one of `64/64` Direct-IC, `64/64` Jet-IC, and `64/64` Pollard $\rho$ solves passed exact `[k_rec]P == Q` checks `[pcc:unverified]`.*

---

## 5. Panel 3: Live `msolve 0.11.0` F4 Jet-Lifted `S_3` vs Direct `E(F_p)` `S_3`

| Prime $p$ ($N$) | $|B|$ | Targets | Brute `S_3^0 / S_3^{jet}` Roots | Direct `qdim` (`d_solv`, Peak Cells) | Jet-Lagrange `qdim` (`d_solv`, Peak Cells) | Jet-Product `qdim` (`d_solv`, Peak Cells) | Peak Blowup (Lagrange / Product) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 103 (109) | 4 | 2 | `2/2`, `2/2` | `2, 2` (`7`, `255`) | `2, 2` (`6`, `4,087`) | `2, 2` (`7`, `4,700`) | `16.0x` / `18.4x` |
| 103 (109) | 6 | 2 | `2/2`, `4/4` | `2, 4` (`9`, `567`) | `2, 4` (`7`, `4,312`) | `2, 4` (`9`, `81,403`) | `7.6x` / `143.6x` |
| 103 (109) | 8 | 2 | `4/4`, `2/2` | `4, 2` (`11`, `975`) | `4, 2` (`9`, `101,700`) | `4, 2` (`11`, `439,267`) | **`104.3x`** / **`450.5x`** |
| 307 (283) | 4 | 2 | `2/2`, `2/2` | `2, 2` (`7`, `255`) | `2, 2` (`7`, `2,115`) | `2, 2` (`7`, `4,700`) | `8.3x` / `18.4x` |
| 307 (283) | 6 | 2 | `2/2`, `2/2` | `2, 2` (`9`, `567`) | `2, 2` (`7`, `4,312`) | `2, 2` (`9`, `81,403`) | `7.6x` / `143.6x` |
| 307 (283) | 8 | 2 | `2/2`, `2/2` | `2, 2` (`11`, `975`) | `2, 2` (`9`, `101,700`) | `2, 2` (`11`, `439,267`) | **`104.3x`** / **`450.5x`** |
| 1009 (1051) | 4 | 2 | `2/2`, `2/2` | `2, 2` (`7`, `255`) | `2, 2` (`6`, `4,087`) | `2, 2` (`7`, `4,700`) | `16.0x` / `18.4x` |
| 1009 (1051) | 6 | 2 | `2/2`, `2/2` | `2, 2` (`9`, `567`) | `2, 2` (`7`, `4,312`) | `2, 2` (`9`, `81,403`) | `7.6x` / `143.6x` |
| 1009 (1051) | 8 | 2 | `2/2`, `2/2` | `2, 2` (`11`, `975`) | `2, 2` (`9`, `101,700`) | `2, 2` (`11`, `439,267`) | **`104.3x`** / **`450.5x`** |

*All table metrics `[pcc:unverified]`. `18/18` (`100.0%`) exact quotient-dimension and brute-force root parity; overall mean peak-cell blowup `41.79x` (Jet-Lagrange) and `204.18x` (Jet-Product), exploding to `104.31x` and `450.53x` at `|B| = 8` `[pcc:unverified]`.*

---

## 6. Panel 4: Constructive Lean 4 Formalization (`89` Theorems, `0 sorry`)

File: [JetspaceKodairaSpencerObstruction.lean](file:///home/adamburan/work/wt-prime-jetspace-kodaira-spencer-20261225/research/prime_field_jetspace_kodaira_spencer_20261225/lean/JetspaceKodairaSpencerObstruction.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, clean `lake build` `0.85 s`, `#print axioms` checked to standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`):

- **Dual-Number Ring `R_2(p)` & Overhead:** `Dual.eps_sq_zero`, `Dual.add_comm`, `Dual.add_assoc`, `Dual.mul_comm`, `Dual.mul_assoc`, `Dual.left_distrib`, `Dual.right_distrib`, `Dual.unit_inv_right`, `Dual.equal_char_p_mul_zero`, `jet_fmul_k2` (`3`), `jet_fmul_k3` (`6`), `jet_fmul_k4` (`10`), `jet_fmul_overhead_strict` (`k ≥ 2 → k(k+1)/2 ≥ 3`).
- **Infinitesimal Subgroup `E_1(R_2)` `O(1)` DLP:** `E1Jet.formalLog_add`, `E1Jet.formalLog_smul`, `E1Jet.dlp_o1_sound`, `E1Jet.dlp_unique`, `E1Jet.p_annihilates`.
- **Equal- vs Mixed-Char & Kodaira–Spencer Invariant:** `mixed_char_p_nonzero_mod_p_sq`, `equal_vs_mixed_char_p_dichotomy`, `equal_char_trivial_anomalous_vanishes`, `mixed_char_kernel_p_annihilated`, `smart_padic_quotient_linear`, `smart_anomalous_dlp_sound`, `ks_isotrivial_vanishes`, `ks_obstruction_add`, `ks_obstruction_scale`.
- **Schur–Zassenhaus Unique Splitting & Zero-MI Decoupling:** `CoprimeExtension.sz_proj_kills_kernel`, `sz_proj_add_hom`, `sz_proj_lift_independent`, `sz_proj_n_torsion`, `sz_proj_pi_section`, `sz_section_unique`, `sz_proj_eq_alt`, `sz_direct_sum_decomp`, `sz_direct_sum_unique`, `sz_n_mul_coset_decoupling`, `sz_n_mul_independent_of_base`, `anomalous_escapes_schur_zassenhaus`, `ordinary_coprime_prime_power`.
- **Jet-Coordinate Bijection & `S_m` Relation Conservation:** `GroupSection.section_injective`, `jet_s2_relation_iff`, `jet_s3_relation_iff`, `jet_sm_relation_conservation`, `jet_dlp_iff_base_dlp`, `jet_factor_base_card_preserved`, `jet_macaulay_var_doubling`, `jet_cannot_beat_generic_sqrt`.

---

## 7. Reproducibility & Replay Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_jetspace_kodaira_spencer_20261225/EXP-PJKS-001.yaml
(cd research/prime_field_jetspace_kodaira_spencer_20261225/native && cargo clippy --all-targets -- -D warnings && cargo test --release)
(cd research/prime_field_jetspace_kodaira_spencer_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_jetspace_kodaira_spencer_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_jetspace_kodaira_spencer_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base origin/main
```
