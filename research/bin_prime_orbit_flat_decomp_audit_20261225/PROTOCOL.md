# Protocol: Co-Designed Binary Affine-2-Flat / Orbit-Canonical Factor Bases, Frobenius Search Symmetry, & Prime-Field `Aut(E)` Orbit Ceiling (`BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225`)

- **Study ID:** `EXP-BPOF-001` (`BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225`)
- **Resolves & Closes:** `LEAD-ICB-kic-golden-base-exact-decomp` and `LEAD-ICB-frobenius-search-symmetry`, plus their prime-field `E(F_p)` CM analogs (`j = 0, 1728`, generic)
- **Branch:** `research/bin-prime-orbit-flat-decomp-audit-20261225` (branched off restored `origin/main` `1def102cee`)
- **Scope & non-transfer disclosure:** Standalone binary Koblitz `E_a(F_{2^n})` measurements (`n in {13, 17, 19, 23, 29}`), prime-field `E(F_p)` measurements (`24` curves across `12..18b`: `8` with `j = 0`, `8` with `j = 1728`, `8` generic), live `cadical 2.1.3` SAT solves, end-to-end discrete-log solves verified `[k_rec]G == Q`, and machine-checked core Lean 4 (`v4.34.1`) proofs. No deployed key recovery or cryptographic break is claimed `[pcc:unverified]`.

---

## 1. Research Questions

1. **Q1 (`LEAD-ICB-kic-golden-base-exact-decomp` — Co-Designed Binary Factor Bases & SAT vs Exact MITM):** On real binary Koblitz curves `E_a(F_{2^n})` (`a in {0, 1}`, `n in {13, 17, 19, 23, 29}`), do co-designed factor bases — (i) linear subspace `V`, (ii) union of `E_a`-pure affine 2-flats `a_i + W_2`, or (iii) `tau`-orbit-canonical abscissa pool (`x_canon = min_j x^{2^j}`) — produce ANY `m = 2` or `m = 3` relation-coverage gain beyond matched-cardinality random factor bases (`|Z| < 2.0`), and how does live `cadical 2.1.3` flat SAT encoding compare in exact solution parity and wall time against exact orbit-canonical MITM lookup on identical seeded instances (`n in {13, 17, 19}`) `[pcc:unverified]`?
2. **Q2 (`LEAD-ICB-frobenius-search-symmetry` — Unsound Fixed-Target `tau`-Breaking, Proposition T, & Genuine `tau`-Orbit Quotient):**
   - **(2A)** On a fixed target `Q` with a non-`tau`-invariant subspace `V` (`tau(V) != V`), does adding fixed-target `tau`-orbit symmetry-breaking clauses drop valid decompositions (`false UNSAT rate > 0%` in live `cadical 2.1.3` and exhaustive search) `[pcc:unverified]`?
   - **(2B — Proposition T)** Across `n in {13, 17, 19, 23, 29}`, does `tau^j(Q) in V + V` hold if and only if `Q in tau^{-j}(V) + tau^{-j}(V)`, showing that scanning all `n` Frobenius conjugates of `Q` against fixed `V` is equivalent to `n` charged attempts against `n` conjugate bases (`cost >= 0.95x` per attempt, zero free `n`-fold per-attempt speedup) `[pcc:unverified]`?
   - **(2C — Positive Control)** Where Frobenius symmetry IS mathematically sound, does (i) `tau`-orbit quotienting of `m = 2, 3` linear algebra compress matrix dimension by exact factor `n` while achieving `100%` exact discrete-log recovery `[k_rec]G == Q`, and (ii) Koblitz `<-1, tau>`-quotiented Pollard rho achieve the exact `sqrt(2n)` speedup (`100%` verified solves, strictly beating IC across `n = 17..29`) `[pcc:unverified]`?
3. **Q3 (Prime-Field `E(F_p)` Analog — AP Flats & `j = 0 / 1728` Automorphism-Orbit Ceiling):** Across `24` prime-field curves `12..18b` (`8` prime-order `j = 0` with `|Aut| = 6`; `8` minimal-cofactor `h = 2` `j = 1728` with prime subgroup `r = #E/2` and `|Aut| = 4`, since `(0,0) in E[2]`; `8` prime-order generic with `|Aut| = 2`):
   - Do affine arithmetic-progression (AP) flat bases (`x_0 + i * delta`) and `Aut(E)`-orbit-canonical bases match random `m = 2` yield (`|Z| < 2.0`),
   - Does `Aut(E)`-orbit quotienting compress LA matrix dimension by exact factor `|Aut|/2` (`3x` on `j = 0`, `2x` on `j = 1728`, `1x` on generic) while recovering `100%` of exact discrete logs `[k_rec]G == Q`, and
   - Do `96/96` live end-to-end verified solves confirm the exact `sqrt(|Aut|)` Pollard-rho ceiling (`<= sqrt(6) ≈ 2.45x`) with `0` sub-rho routes `[pcc:unverified]`?
4. **Q4 (Core Lean 4 Formalization):** Can Proposition T, the Non-Invariant Subspace Unsoundness Lemma, Conjugate Relation Row Collapse, and the Exact Automorphism-Quotient Generic Floor `Omega(sqrt(N / |Aut|))` (`|Aut| <= 6` on `E(F_p)`, `p > 3`) be formally proved constructively in zero-dep Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only, `< 15 s` build) `[pcc:unverified]`?

---

## 2. Exact Mathematical Constructions

### 2.1 Binary Koblitz Curves `E_a(F_{2^n})`
We work on real anomalous binary curves `E_a / F_{2^n}: y^2 + x y = x^3 + a x^2 + 1` (`a in {0, 1}`) with Frobenius endomorphism `tau(x, y) = (x^2, y^2)` satisfying `tau^2 - mu * tau + 2 = 0` (`mu = (-1)^{1-a}`), exact order `#E_a(F_{2^n}) = 2^n + 1 - V_n`, and cofactor `h = 4` (`a = 0`) or `h = 2` (`a = 1`).
- Prime degrees `n in {13, 17, 19, 23, 29}` with verified irreducible defining polynomials over `GF(2)`:
  - `n = 13`: `0x201b` (`a = 0`, `r = 2003` prime)
  - `n = 17`: `0x20009` (`a = 1`, `r = 65587` prime)
  - `n = 19`: `0x80027` (`a = 0`, `r = 130873` prime; `a = 1`, `r = 262543` prime)
  - `n = 23`: `0x800021` (`a = 0`, `r = 2095853` prime; `a = 1`, `r = 4196903` prime)
  - `n = 29`: `0x20000005` (`a = 0`, `r_odd = 134207651 = 8353 * 16067`; `a = 1`, `r_odd = 268455611 = 6323 * 42457`, squarefree cyclic odd subgroup on which `tau` has exact CRT eigenvalue `lambda_tau mod r_odd`).
- Binary Semaev `S_3` polynomial for `E_a`:
  $$S_3(x_1, x_2, x_3) = (x_1 x_2 + x_1 x_3 + x_2 x_3)^2 + x_1 x_2 x_3 + 1 \in \mathbb{F}_{2^n}[x_1, x_2, x_3].$$
- For `E_a`-pure affine 2-flats `a_i + W_2` (`W_2 = span(u_1, u_2)`), all `4` points of every selected 2-flat satisfy `Tr(x + a + 1/x^2) = 0`, eliminating twist contamination in the `cadical 2.1.3` Tseitin CNF encoding of `S_3(x_1, x_2, x_Q) = 0`.

### 2.2 Prime-Field `E(F_p)` CM & Generic Families (`24` Curves, `12..18b`)
At each bit-size `b in {12, 14, 16, 18}` (`2` curves per family x `3` families x `4` bit-sizes = `24` curves):
- **`j = 0`** (`y^2 = x^3 + B`, `p ≡ 1 mod 3`, prime order `r = #E(F_p)`): `Aut(E) = <-1, zeta>` (`|Aut| = 6`, abscissa orbit size `3`, `zeta(x, y) = (omega x, y)`).
- **`j = 1728`** (`y^2 = x^3 + A x`, `p ≡ 1 mod 4`, minimal cofactor `h = 2` forced by `(0,0) in E[2]`, prime subgroup order `r = #E(F_p)/2`): `Aut(E) = <iota>` (`|Aut| = 4`, abscissa orbit size `2`, `iota(x, y) = (-x, i_p y)`).
- **Generic `j != 0, 1728`** (`y^2 = x^3 + A x + B`, prime order `r = #E(F_p)`): `Aut(E) = {+1, -1}` (`|Aut| = 2`, abscissa orbit size `1`).

---

## 3. Experimental Panels & Frozen Schedule (`SEEDS.json`)

1. **Panel 1 (Co-Designed Binary Factor Bases & SAT vs MITM):**
   - **1A (`m = 2` & `m = 3` Coverage Parity):** Across `n in {13, 17, 19, 23, 29}` (primary curves `(13,0), (17,1), (19,0), (23,0), (29,1)`), compare exact `m = 2` and `m = 3` coverage of (i) linear subspace `V`, (ii) `E_a`-pure affine 2-flat union, (iii) `tau`-orbit-canonical abscissa pool (`x_canon = min_j x^{2^j}`), and (iv) `16` matched-cardinality random bases (`|Z|` computed against empirical random-null mean & std).
   - **1B (Live `cadical 2.1.3` Flat SAT vs Exact Orbit-Canonical MITM):** On `n in {13, 17, 19}` (`12` seeded instances per `n`: `6` planted-SAT + `6` random = `36` live `cadical 2.1.3` solves, `2.0 s` per-call timeout cap), encode `S_3(x_1, x_2, x_Q) = 0` over the `E_a`-pure affine 2-flat union in DIMACS CNF and compare against exact MITM lookup on the identical instances: verify `100%` SAT/UNSAT & witness parity (`±P_1 ± P_2 == Q`) and exact SAT / MITM wall-time ratio.
2. **Panel 2 (Frobenius Search Symmetry Audit):**
   - **2A (Unsound Fixed-Target `tau`-Breaking):** On fixed targets `Q` with non-`tau`-invariant `V` (`tau(V) != V` verified on every curve), compare unfiltered decomposition vs naive fixed-target `tau`-canonical breaking (`x_1 = x_canon(x_1)`) via BOTH live `cadical 2.1.3` (`n in {13, 17, 19}`, `12` planted-SAT instances per `n` = `36` live paired SAT solves) and exhaustive verification (`n in {13, 17, 19, 23, 29}`, `64` planted-SAT instances per `n`), measuring exact `false UNSAT rate > 0%`.
   - **2B (Proposition T Bijection & Charged Cost):** Across `n in {13, 17, 19, 23, 29}` (`256` targets per `n`), verify bit-for-bit equivalence `tau^j(Q) in V + V <-> Q in tau^{-j}(V) + tau^{-j}(V)` for all `0 <= j < n`, and measure charged work ratio against `n` independent random bases (`>= 0.95x`).
   - **2C (Positive Controls — `tau`-Orbit LA Quotient & `sqrt(2n)` Koblitz Rho):**
     - Live `tau`-orbit quotiented `m = 2` (and `m = 3`) IC relation collection + exact Gaussian elimination mod `r` on `n in {13, 17, 19}` (`12` targets per `n` = `36` verified `[k_rec]G == Q` solves), verifying exact `n`-fold matrix column compression (`13x, 17x, 19x`) and `0` rank gain from conjugate rows (`tau(rel)` collapses to scalar multiple `lambda_tau * row`).
     - Live `<-1, tau>`-quotiented Pollard rho vs matched plain Pollard rho across `n in {13, 17, 19, 23, 29}` (`16` targets per `n` = `80/80` quotiented + `80/80` plain verified `[k_rec]G == Q` solves), verifying exact `sqrt(2n)` speedup and strict dominance over IC across `n = 17..29`.
3. **Panel 3 (Prime-Field `E(F_p)` Analog — `24` Curves `12..18b`):**
   - Exact `m = 2` yield parity (`|Z| < 2.0`) comparing AP flat bases, `Aut(E)`-orbit-canonical bases, and `16` matched random bases per curve across all `24` curves.
   - Exact `Aut(E)`-orbit LA column compression (`3x` for `j = 0`, `2x` for `j = 1728`, `1x` for generic) with live Gaussian elimination mod `r` (`24/24` curves, `96/96` verified `[k_rec]G == Q` IC solves).
   - Live `Aut(E)`-quotiented Pollard rho vs plain Pollard rho (`4` targets per curve x `24` curves = `96/96` quotiented + `96/96` plain verified `[k_rec]G == Q` solves), confirming exact `sqrt(|Aut|)` ceiling (`sqrt(6) ≈ 2.45x`, `sqrt(4) = 2.00x`, `sqrt(2) ≈ 1.41x`) and `0` sub-rho routes.
4. **Panel 4 (Core Lean 4 Formalization — `lean/BinPrimeOrbitFlatDecomp.lean`):**
   - Zero-dep Lean 4 (`v4.34.1`), `>= 55` constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only, `lake build` `< 15 s` `[pcc:unverified]`.

---

## 4. Reproducibility, Verification & Hygiene
- PRNG: deterministic `splitmix64-v1` driven strictly from frozen `SEEDS.json` (immutable after Commit 1).
- Rust crate: zero external dependencies, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings`, `cargo test --release` `< 2 s`.
- Clean-tree `benchrec` (`commit_dirty: false`, `< 25 s`), pinned Otto V0-certificate verification (`otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`), vector `REPORT.svg` & `REPORT.pdf` (`< 64 KiB` each), `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
- Every empirical number, ratio, exponent, or finding carries `[pcc:unverified]`; zero `PCC-*` IDs minted.
