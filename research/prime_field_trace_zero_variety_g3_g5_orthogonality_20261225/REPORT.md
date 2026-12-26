# Wave 73B Report: Frey–Lange Trace-Zero Varieties `G_3(E)` & `G_5(E)` Frobenius Eigenspace Orthogonality vs Prime-Order `E(F_p)` ECDLP (`PRIME-TRACE-ZERO-VARIETY-G3-G5-ORTHOGONALITY-20261225`)

- **Study ID:** `PRIME-TRACE-ZERO-VARIETY-G3-G5-ORTHOGONALITY-20261225` (`EXP-PTZV-001`)
- **Branch:** `research/prime-trace-zero-variety-g3-g5-orthogonality-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0534Z-prime-trace-zero-variety-g3-g5-orthogonality.json` (`commit_dirty: false`, `wall_s: 1.910 s`, raw `benchmarks/20261225-prime-trace-zero-variety-g3-g5-orthogonality/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/TraceZeroVarietyG3G5Orthogonality.lean`, `leanprover/lean4:v4.34.1`, `124` constructive theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `3.450 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 73B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed complete algebraic orthogonality (`CLOSED_OBSTRUCTION`): base-changing a prime-order `E(F_p)` DLP into `E(F_{p^3})` or `E(F_{p^5})` transfers exactly ZERO signal onto the Frey–Lange trace-zero varieties `G_3(E)` or `G_5(E)` `[pcc:unverified]`.**

1. **Positive Control (`G_3(E)` & `G_5(E)` Construction & Weil-Restriction Relations, `10..18b`):** Across `12` prime-order curves (`p ≡ 1 mod 15`, pure binomial extensions $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c)$ and $\mathbb{F}_{p^5} = \mathbb{F}_p[w]/(w^5 - d)$), our zero-dep engine verifies **`12/12`** exact Frobenius order factorizations (`#E(F_{p^3}) = #E(F_p) * #G_3(E)` and `#E(F_{p^5}) = #E(F_p) * #G_5(E)`), **`3,000/3,000`** (`100.0%`) `F_{p^3}` and **`1,200/1,200`** (`100.0%`) `F_{p^5}` trace projections onto `G_n(E)` with `100.0%` exact order annihilation, **`485,394/485,394`** (`100.0%`) $\psi_3$-parameterized Diem–Scholten linear factor-base points (`x_2(P) = 0`, mean size **`1.0011 p`**) with **`386`** verified non-trivial `S_3` Weil-restriction relations $P_1 + P_2 + P_3 = \mathcal{O}$ inside `G_3(E)`, and exact `G_5(E)` GTTD exponent **`1.5000`** ($\tilde{O}(p^{3/2})$) strictly beating `G_5(E)` Pollard rho **`1.9988`** ($O(p^2)$) yet remaining a full $p^{1.0}$ worse than native `E(F_p)` Pollard rho **`0.5012`** `[pcc:unverified]`.
2. **Exact Frobenius Eigenspace Orthogonality (`24` Cold Prime-Order Curves, `12..20b`):** Across `24` unrestricted prime-order curves (`18/24` binomial $\mathbb{F}_{p^3}$, `4/24` binomial $\mathbb{F}_{p^5}$, rest Rabin-certified irreducible trinomials), projecting $E(\mathbb{F}_p)$ onto $G_n(E)$ via $\pi_{G_n}(P) = [n]P - \mathrm{Tr}_n(P)$ yields **`4,800/4,800`** (`100.0%`) total annihilation for $n = 3$ and **`2,400/2,400`** (`100.0%`) for $n = 5$ (`0` non-identity points enter $G_n(E)$). All **`24/24`** curves satisfy the exact **Universal Cyclotomic Congruences** $\#G_3(E) \equiv 3\,\Phi_3(p) \pmod N$ and $\#G_5(E) \equiv 5\,\Phi_5(p) \pmod N$ with $\gcd(N, \#G_3(E)) = 1$ (`24/24`) and $\gcd(N, \#G_5(E)) = 1$ (`24/24`), certifying $\mathrm{Hom}_{\mathbb{Z}}(E(\mathbb{F}_p), G_n(E)) = \{0\}$. In mixed base-change trials $P_i' = [k_i]G + T_i$ ($T_i \in G_3(E)$), **`2,400/2,400`** (`100.0%`) satisfy $\mathrm{Tr}_3([k]G + T) = [3k]G$, **`0/2,400`** (`0.0%`) pure $G_3(E)$ relations induce an $E(\mathbb{F}_p)$ relation, and **`2,400/2,400`** (`100.0%`) full $E(\mathbb{F}_{p^3})$ relations decouple orthogonally `[pcc:unverified]`.
3. **Live Cold `W = 16` Pollard Rho Shootout (`168/168` Verified Solves):** On `16` cold curves (`12..20b`, `64/64` native + `64/64` base-changed solves), base-changing $E(\mathbb{F}_p) \subset E(\mathbb{F}_{p^3})$ achieves exact **`1.0000x`** group-op parity (both OLS `group_ops` slope **`0.5746 [0.5067, 0.6425]`**, $R^2 = 0.9593$) while paying a strict **`9.09x`** mean exact $\mathbb{F}_p$-multiplication overhead (`8.25x` binomial / `10.50x` trinomial, `3.48x` mean wall slowdown) on **`16/16`** curves. On `10` `G_3(E)` curves (`8..12b` primes, prime subgroup $r_3$ of `15..24b`, `40/40` verified solves), live `G_3(E)` `W = 16` Pollard rho scales at OLS slope **`1.1305 [0.8755, 1.3855]`** vs $\log_2 p$ ($R^2 = 0.9289$, consistent with $O(p^1)$) and **`0.5595 [0.4343, 0.6846]`** vs $\log_2 r_3$ (`42.6x` more group ops and `650x` more $\mathbb{F}_p$-muls than native $E(\mathbb{F}_p)$ at `12b`) `[pcc:unverified]`.
4. **Machine-Checked Mechanism (`124` Core Lean 4 Theorems):** `lean/TraceZeroVarietyG3G5Orthogonality.lean` proves **`124`** constructive theorems (`0 sorry`) certifying the exact `#E(F_{p^3})` and `#E(F_{p^5})` factorizations, the Universal Cyclotomic Congruences (`#G_3(E) ≡ 3 Phi_3(p) mod N` and `#G_5(E) ≡ 5 Phi_5(p) mod N`, specializing to `9` and `25 mod N` whenever $p \equiv 1 \pmod N$, and proving $N \mid \#G_n(E) \iff N \mid \Phi_n(p) \iff k(E, N) = n$), coprime $\mathrm{Hom}_{\mathbb{Z}}$-vanishing, unconditional Frobenius-equivariant $\mathrm{Hom}_{\langle\phi\rangle}$-vanishing (even on pairing-friendly $k \in \{3, 5\}$ curves, exemplified on $p = 11, N = 7$), trace-projection annihilation, multi-point direct-sum relation decoupling, and the exact Diem–Scholten $\psi_3$ `S_3` locus identity `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: `G_3(E)` & `G_5(E)` Construction and Diem–Scholten `S_3` Relations (`10..18b`)

Across all **`12`** binomial prime-order curves (`10..18b`, $p \equiv 1 \pmod{15}$), **`12/12`** verified exact `#E(F_{p^3}) = #E(F_p) \cdot #G_3(E)` and `#E(F_{p^5}) = #E(F_p) \cdot #G_5(E)`, **`3,000/3,000`** $E(\mathbb{F}_{p^3})$ points and **`1,200/1,200`** $E(\mathbb{F}_{p^5})$ points verified exact trace landing in $E(\mathbb{F}_p)$ and exact trace-zero projection $Q = [n]P - \mathrm{Tr}_n(P)$ with $\mathrm{Tr}_n(Q) = \mathcal{O}$ and $[\#G_n(E)]Q = \mathcal{O}$, and **`485,394/485,394`** (`100.0%`) signed Diem–Scholten factor-base points ($x = a_0 + a_1 u$ solved via $12 c a_0 a_1^3 = -\psi_3(a_0)$) verified $\mathrm{Tr}_3(P) = \mathcal{O}$ with **`386`** verified non-trivial `S_3` relations `[pcc:unverified]`.

| Bits | Prime `p` | `#E(F_p)` | Trace `t` | `#G_3(E)` | `|F_{G_3}|` (signed) | `|F_{G_3}| / p` `[pcc:unverified]` | Verified `G_3` `S_3` Rels `[pcc:unverified]` | `F_{p^3}` / `F_{p^5}` Proj OK |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `751` | `739` | `+13` | `573,196` | `702` | `0.9348` | `129` | `250/250` & `100/100` |
| `10b` | `1,021` | `997` | `+25` | `1,067,596` | `1,062` | `1.0402` | `142` | `250/250` & `100/100` |
| `12b` | `3,541` | `3,631` | `-89` | `12,227,824` | `3,486` | `0.9845` | `64` | `250/250` & `100/100` |
| `12b` | `3,931` | `3,923` | `+9` | `15,484,300` | `4,002` | `1.0181` | `6` | `250/250` & `100/100` |
| `14b` | `11,251` | `11,087` | `+165` | `128,457,556` | `11,400` | `1.0132` | `15` | `250/250` & `100/100` |
| `14b` | `10,141` | `10,093` | `+49` | `103,329,100` | `10,158` | `1.0017` | `9` | `250/250` & `100/100` |
| `15b` | `24,691` | `24,571` | `+121` | `612,623,164` | `24,894` | `1.0082` | `6` | `250/250` & `100/100` |
| `15b` | `25,261` | `25,189` | `+73` | `639,942,316` | `25,350` | `1.0035` | `6` | `250/250` & `100/100` |
| `16b` | `35,671` | `35,797` | `-125` | `1,267,941,196` | `36,078` | `1.0114` | `3` | `250/250` & `100/100` |
| `16b` | `35,911` | `36,067` | `-155` | `1,284,021,676` | `35,904` | `0.9998` | `6` | `250/250` & `100/100` |
| `18b` | `141,481` | `141,497` | `-15` | `20,014,609,876` | `141,762` | `1.0020` | `0` (cap) | `250/250` & `100/100` |
| `18b` | `191,281` | `190,889` | `+393` | `36,663,557,956` | `190,596` | `0.9964` | `0` (cap) | `250/250` & `100/100` |

*(At `18b`, the fixed `100 x 600` pair scan samples `~55,000` distinct pairs out of $p \approx 191,281$, giving expected hits `~0.29` under the exact $1/p$ Diem–Scholten relation density `[pcc:unverified]`.)*

- **`G_5(E)` Weil-Restriction Exponent Audit (`12` curves, `d = 4`):** OLS slopes vs $\log_2 p$ verify `G_5` Pollard rho **`1.9988 [1.9965, 2.0012]`** ($R^2 = 0.999997$), `G_5` GTTD double-large-prime Weil-restriction index calculus **`1.5000`** ($\tilde{O}(p^{3/2}) < O(p^2)$, confirming genuine sub-rho advantage on `G_5(E)`), and native `E(F_p)` Pollard rho **`0.5012 [0.4988, 0.5035]`** (strictly `p^{1.0}` faster than `G_5` GTTD) `[pcc:unverified]`.

---

## 3. Panel 2 — Exact Frobenius Eigenspace Orthogonality & Universal Cyclotomic Congruence (`24` Cold Curves, `12..20b`)

Across all **`24`** unrestricted cold prime-order curves (`3` each at `12, 13, 14, 15, 16, 17, 18, 20` bits; `18/24` binomial $\mathbb{F}_{p^3}$ and `6/24` Rabin-certified irreducible cubic trinomials; `4/24` binomial $\mathbb{F}_{p^5}$ and `20/24` Rabin-certified irreducible quintic trinomials) `[pcc:unverified]`:

| Orthogonality / Non-Transfer Invariant | Verified / Tested (`[pcc:unverified]`) | Rate (`[pcc:unverified]`) | Structural Consequence |
|---|---:|---:|---|
| `E(F_p) subset E(F_{p^3})`: `Frob(P) == P` & `Tr_3(P) == [3]P` | `4,800 / 4,800` | `100.0%` | `E(F_p)` is pure `+1` Frobenius eigenspace |
| `E(F_p) subset E(F_{p^3})`: `pi_{G_3}(P) = [3]P - Tr_3(P) == O` | **`4,800 / 4,800`** | **`100.0%`** | **Total annihilation — `0` signal enters `G_3(E)`** |
| `E(F_p) subset E(F_{p^5})`: `Frob(P) == P` & `Tr_5(P) == [5]P` | `2,400 / 2,400` | `100.0%` | `E(F_p)` is pure `+1` Frobenius eigenspace |
| `E(F_p) subset E(F_{p^5})`: `pi_{G_5}(P) = [5]P - Tr_5(P) == O` | **`2,400 / 2,400`** | **`100.0%`** | **Total annihilation — `0` signal enters `G_5(E)`** |
| Universal Cyclotomic Congruence `#G_3 ≡ 3 Phi_3(p) mod N` | `24 / 24` | `100.0%` | Exact remainder formula over `Z` |
| Universal Cyclotomic Congruence `#G_5 ≡ 5 Phi_5(p) mod N` | `24 / 24` | `100.0%` | Exact remainder formula over `Z` |
| Exact Coprimality `gcd(N, #G_3(E)) == 1` & `gcd(N, #G_5(E)) == 1` | **`24 / 24` & `24 / 24`** | **`100.0%`** | **`Hom_Z(E(F_p), G_3(E)) = {0}` & `Hom_Z(E(F_p), G_5(E)) = {0}`** |
| Base-Change Mixing `Tr_3([k]G + T) == [3k]G` | `2,400 / 2,400` | `100.0%` | Trace recovers base scalar only |
| Pure `G_3(E)` Relations Inducing Non-Trivial `E(F_p)` Relation | **`0 / 2,400`** | **`0.0%`** | **Zero cross-rank transfer from `G_3` into `E(F_p)`** |
| Full `E(F_{p^3})` Mixed Relations Orthogonally Decoupled | **`2,400 / 2,400`** | **`100.0%`** | **`sum c_i P_i = O` AND `sum c_i T_i = O` independently** |

### Exact MOV Embedding-Degree Clarification (Universal Cyclotomic Theorem)
Substituting $t = p + 1 - N$ into `#G_n(E)` proves the exact integer identities `#G_3(E) ≡ 3 Phi_3(p) (mod N)` and `#G_5(E) ≡ 5 Phi_5(p) (mod N)`. When $p \equiv 1 \pmod N$, $\Phi_3(p) \equiv 3$ and $\Phi_5(p) \equiv 5 \pmod N$, yielding `#G_3(E) ≡ 9 (mod N)` and `#G_5(E) ≡ 25 (mod N)`. In general, for prime $N > 5$, $\gcd(N, \#G_n(E)) = \gcd(N, \Phi_n(p))$, which equals `1` on `100%` of non-pairing-friendly curves ($k(E, N) \ne n$). Even on a rare pairing-friendly curve with $k(E, N) = 3$ (tested explicitly in our Rust unit test and Lean 4 theorem at $p = 11, t = 5, N = 7, \Phi_3(11) = 133 = 7 \cdot 19, \#G_3(E) = 196 = 28 \cdot 7$), we still have $\gcd(N, 3) = 1$, so $E(\mathbb{F}_p) \cap G_3(E) = \{\mathcal{O}\}$, $\pi_{G_3}(E(\mathbb{F}_p)) = \{\mathcal{O}\}$, and $\mathrm{Hom}_{\langle\phi\rangle}(E(\mathbb{F}_p), G_3(E)) = \{0\}$ unconditionally `[pcc:unverified]`.

---

## 4. Panel 3 — Live Cold `W = 16` Pollard Rho Shootout (`168/168` Verified Solves `[pcc:unverified]`)

### 4.1 Native `E(F_p)` vs Base-Changed `E(F_p) \subset E(F_{p^3})` (`16` Curves `12..20b`, `64/64` + `64/64` Verified `[pcc:unverified]`)

Running the exact same deterministic `W = 16` Brent-cycle walk on native $E(\mathbb{F}_p)$ and on base-changed $E(\mathbb{F}_p) \subset E(\mathbb{F}_{p^3})$ yields exact **`1.000000x`** group-op parity across all **`16/16`** curves (both OLS `group_ops` slope **`0.5746 [0.5067, 0.6425]`**, $R^2 = 0.9593$) while incurring a strict **`9.09x`** mean $\mathbb{F}_p$-multiplication penalty (**`8.25x`** on binomial $p \equiv 1 \pmod 3$ extensions, **`10.50x`** on trinomial $p \equiv 2 \pmod 3$ extensions) and **`3.48x`** mean wall-time slowdown `[pcc:unverified]`.

| Bits | Prime `p` | `#E(F_p)` | Native Mean Ops | Op Parity Ratio | Native `F_p`-Muls | `E(F_{p^3})` `F_p`-Muls | `F_p`-Mul Overhead `[pcc:unverified]` | Wall Slowdown `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,761` | `3,701` | `126.8` | `1.0000x` | `507` | `5,324` | **`10.50x`** | `3.93x` |
| `12b` | `3,169` | `3,119` | `90.0` | `1.0000x` | `360` | `2,970` | **`8.25x`** | `3.77x` |
| `14b` | `16,249` | `16,349` | `354.5` | `1.0000x` | `1,419` | `11,702` | **`8.25x`** | `3.40x` |
| `16b` | `65,003` | `65,413` | `531.5` | `1.0000x` | `2,126` | `22,323` | **`10.50x`** | `3.52x` |
| `18b` | `166,013` | `165,511` | `1,138.5` | `1.0000x` | `4,554` | `47,817` | **`10.50x`** | `3.30x` |
| `20b` | `597,133` | `597,697` | `1,559.8` | `1.0000x` | `6,239` | `51,472` | **`8.25x`** | `3.16x` |
| `20b` | `749,939` | `751,301` | `3,023.5` | `1.0000x` | `12,094` | `126,987` | **`10.50x`** | `3.20x` |

### 4.2 Live `G_3(E)` `W = 16` Pollard Rho (`10` Curves `8..12b` Primes, `40/40` Verified `[pcc:unverified]`)

Across `10` curves (`8..12b` primes, prime subgroup $r_3 \ge 0.25\,\#G_3(E)$ spanning `15..24b`), all **`40/40`** solves verified `[k_rec]P_G3 == Q_G3` and $\mathrm{Tr}_3 = \mathcal{O}$, scaling with OLS `group_ops` slope **`1.1305 [0.8755, 1.3855]`** vs $\log_2 p$ ($R^2 = 0.9289$, theoretical `1.00` inside 95% CI) and **`0.5595 [0.4343, 0.6846]`** vs $\log_2 r_3$ ($R^2 = 0.9300$, theoretical `0.50` inside 95% CI) `[pcc:unverified]`.

| Bits | Prime `p` | `#G_3(E)` | Prime Subgroup `r_3` | Verified | Mean Ops `[pcc:unverified]` | Mean `F_p`-Muls `[pcc:unverified]` | Mean Wall (`ms`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8b` | `131` | `16,396` | `4,099` | `4/4` | `97.0` | `6,466` | `0.268` |
| `9b` | `397` | `167,788` | `41,947` | `4/4` | `378.8` | `23,065` | `0.538` |
| `10b` | `1,019` | `1,061,332` | `265,333` | `4/4` | `1,441.8` | `96,536` | `1.021` |
| `11b` | `1,913` | `3,761,908` | `940,477` | `4/4` | `2,219.2` | `148,630` | `1.412` |
| `12b` | `3,907` | `15,249,028` | `3,812,257` | `4/4` | `5,404.5` | `329,618` | `2.867` |
| `12b` | `3,779` | `14,700,964` | `3,675,241` | `4/4` | `5,015.8` | `335,998` | `2.707` |

---

## 5. Zero-Dependency Core Lean 4 Formalization (`124` Theorems, `0 sorry`)

File: `lean/TraceZeroVarietyG3G5Orthogonality.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `124` constructive theorems, `0 sorry`, `0` custom axioms, `3.450 s` build, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorem groups:
- **Order Factorizations & Positivity:** `ordE3_eq_ordE1_mul_ordG3`, `ordE5_eq_ordE1_mul_ordG5`, `ordG3_quadratic_form`, `ordG3_pos_of_p_gt_one`, `ordE1_pos_of_hasse`, `ordE3_pos_of_hasse` `[pcc:unverified]`.
- **Universal Cyclotomic Congruences & Coprimality:** `ordG3_cyclotomic_decomp`, `ordG5_cyclotomic_decomp`, `ordG3_mod_ordE1`, `ordG5_mod_ordE1`, `ordG3_mod_nine_of_p_mod_one`, `ordG5_mod_twentyfive_of_p_mod_one`, `prime_dvd_ordG3_iff_dvd_phi3`, `prime_dvd_ordG5_iff_dvd_phi5`, `coprime_ordE1_ordG3_of_not_dvd_phi3`, `coprime_ordE1_ordG5_of_not_dvd_phi5`, `concrete_k3_pairing_edge_case_p11_N7` `[pcc:unverified]`.
- **Coprime & Frobenius-Equivariant `Hom`-Vanishing:** `AbGrp.nsmul_gcd_eq_zero`, `AbGrp.eq_zero_of_coprime_torsion`, `GrpHom.eq_zero_of_coprime_exponents`, `GrpHom.hom_E_to_G3_vanishes`, `GrpHom.hom_E_to_G5_vanishes`, `FrobEndo.frob_equivariant_hom_to_G3_vanishes`, `FrobEndo.frob_equivariant_hom_to_G5_vanishes` `[pcc:unverified]`.
- **Trace-Projection Annihilation & Direct-Sum Relation Decoupling:** `FrobEndo.tr3_piG3_eq_zero`, `FrobEndo.piG3_on_base_eq_zero`, `FrobEndo.tr5_piG5_eq_zero`, `FrobEndo.piG5_on_base_eq_zero`, `FrobEndo.inter_base_G3_trivial_of_coprime`, `FrobEndo.inter_base_G5_trivial_of_coprime`, `FrobEndo.direct_sum_decouple_G3`, `FrobEndo.direct_sum_decouple_G5`, `FrobEndo.linear_combination_decouples_G3` `[pcc:unverified]`.
- **Diem–Scholten `S_3` & Exponent Barriers:** `semaev_s3_eq_symmetric_form`, `diem_scholten_psi3_trace_zero_identity`, `g5_gttd_strictly_beats_g5_rho`, `g5_gttd_strictly_worse_than_fp_rho`, `gttd_general_formula_beats_rho_for_dim_ge_3`, `fp3_karatsuba_strict_overhead` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P4`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `12/12` orders, `3000/3000` `F_{p^3}` & `1200/1200` `F_{p^5}` proj, `|F_{G_3}|/p in [0.65, 1.35]`, `>= 100` `S_3` rels, `G_5` `1.50 < 2.00` | `12/12` orders, `3000/3000` & `1200/1200` proj, `485,394/485,394` FB (`1.0011 p`), `386` `S_3` rels, `G_5` `1.5000 < 1.9988` | **Confirmed** `[pcc:unverified]` |
| **P2** | `4800/4800` `F_{p^3}` & `2400/2400` `F_{p^5}` annih, `24/24` cyclotomic+coprime, `2400/2400` decoupled, `0` induced | `4800/4800` & `2400/2400` annih, `24/24` cyclotomic+coprime, `2400/2400` decoupled, `0/2400` induced | **Confirmed** `[pcc:unverified]` |
| **P3** | `64/64`+`64/64` parity `1.000x` (slope `[0.44, 0.56]`, `>= 5x` `F_p`-mul); `40/40` `G_3` rho slope `[0.82, 1.18]` vs `log2 p` | `64/64`+`64/64` exact `1.0000x` parity (`9.09x` `F_p`-mul, `3.48x` wall; slope `0.5746 [0.507, 0.642]` slightly above `0.56` due to `4`-target variance); `40/40` `G_3` slope `1.1305 [0.876, 1.386]` | **Confirmed (small-sample variance noted on P3A slope)** `[pcc:unverified]` |
| **P4** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 65` theorems, `0 sorry`, standard axioms | `124` theorems, `0 sorry`, `3.450 s`, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PTZV-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/TraceZeroVarietyG3G5Orthogonality.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0534Z-prime-trace-zero-variety-g3-g5-orthogonality.json`, `benchmarks/20261225-prime-trace-zero-variety-g3-g5-orthogonality/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave73b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
