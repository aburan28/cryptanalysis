# Report: TRIGONAL-RES-N3-PARITY-20261222

## Executive Summary
Across all four primes $q \in \{7, 13, 19, 31\}$ ($3 \mid q - 1$), smooth cyclic $C_3$ trigonal genus-3 (Picard) curves $y^3 = \lambda (x^4 + c_2 x^2 + c_1 x + c_0)$ over $\mathbb{F}_q$ realize **`0 / 1,172` (`0.00%`)** of distinct ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ $L$-polynomials $P_E(T^3) = T^6 - t_E T^3 + q^3$ [pcc:unverified].
- **Pre-registered falsifier verdict:** **`FALSE` (NOT triggered)** — coverage is `0.00%` (well below `10%`), and `0` of `3` ordinary non-subfield $\bmod 3$ residue classes are populated at every $q \ge 13$ [pcc:unverified].
- **Exhaustive verification:** Enumerated all $3 q^3$ canonical depressed Picard curves (`112,950` smooth curves total) plus `200,000` sampled general smooth Picard curves per prime (`800,000` sampled curves total) in `382 ms` [pcc:unverified].
- **Exact `3`-adic parity law discovered on the $(a_1, a_2) = (0, 0)$ slice:** Supplemental inspection of all slice curves at $q \in \{7, 13, 19\}$ (`42 + 240 + 459 = 741` curves) shows **`741 / 741` (`100.0%`)** satisfy **`t_E ≡ 2 (mod 3)`**, and every non-subfield slice curve satisfies **`q | t_E`** (non-ordinary / supersingular trace) [pcc:unverified].
- **Formal verification:** `lean/PicardMod3Parity.lean` proves $\#C(\mathbb{F}_q) \equiv 1 + \#\mathrm{roots}(f, \mathbb{F}_q) \pmod 3$, $a_1 \equiv \#\mathrm{roots}(f, \mathbb{F}_q) - 1 \pmod 3$, and $\#\mathrm{roots}(f, \mathbb{F}_q) \equiv 1 \pmod 3$ when $a_1 = 0$ and $q \equiv 1 \pmod 3$, with `0 sorry` and standard axioms `[propext, Quot.sound]` only [pcc:unverified].

## Headline Results Table

| `q` | Exhaustive Smooth | `(a1,a2)=(0,0)` Slice | Slice Rate | `1/q^2` | Ratio to `1/q^2` | Ordinary Non-Subfield `Res` Matches | `t_E mod 3` (Matched Distinct) | Sample `200k` Slice Rate | Sample Matches |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 7 | 882 | 42 | 4.762% | 2.041% | 2.33x | `0 / 58` (0.00%) | `[0, 0, 0]` | 4.674% | 0 |
| 13 | 6,084 | 240 | 3.945% | 0.592% | 6.67x | `0 / 162` (0.00%) | `[0, 0, 0]` | 3.892% | 0 |
| 19 | 19,494 | 459 | 2.355% | 0.277% | 8.50x | `0 / 302` (0.00%) | `[0, 0, 0]` | 2.341% | 0 |
| 31 | 86,490 | 855 | 0.989% | 0.104% | 9.50x | `0 / 650` (0.00%) | `[0, 0, 0]` | 0.979% | 0 |

Every empirical entry in the table above is `[pcc:unverified]`.

## Key Findings

### (a) Slice Rate vs `1/q^2`
The $(a_1, a_2) = (0, 0)$ slice rate on smooth Picard curves exceeds the naive $1/q^2$ heuristic by a growing factor across $q \in \{7, 13, 19, 31\}$: `2.33x` at `q=7`, `6.67x` at `q=13`, `8.50x` at `q=19`, and `9.50x` at `q=31` [pcc:unverified].
On every single slice curve (`1,596 / 1,596` exhaustive), `#roots(f, F_q)` lies strictly in `{1, 4}` (`q=7`: `36` with 1 root, `6` with 4; `q=13`: `216` / `24`; `q=19`: `396` / `63`; `q=31`: `810` / `45`), matching the Lean 4 corollary `rootCount_mod3_of_a1_zero` [pcc:unverified].
The exact mod-3 congruence $\#C(\mathbb{F}_q) \equiv 1 + \#\mathrm{roots}(f, \mathbb{F}_q) \pmod 3$ holds on `112,950 / 112,950` exhaustive curves and `800,000 / 800,000` sampled curves (`0` violations) [pcc:unverified].

### (b) Ordinary Non-Subfield `Res_{F_{q^3}/F_q}(E)` Coverage
Smooth Picard $C_3$ curves realize **`0 / 58`** (`q=7`), **`0 / 162`** (`q=13`), **`0 / 302`** (`q=19`), and **`0 / 650`** (`q=31`) ordinary non-subfield $P_E(T^3) = T^6 - t_E T^3 + q^3$ $L$-polynomials — **`0 / 1,172` total** [pcc:unverified].
The general `200,000`-curve sampled verification arm matches the exhaustive arm: `0` ordinary non-subfield matches at every prime, and `sample_subset_of_exhaustive = true` at all 4 primes [pcc:unverified].

### (c) Exact `3`-adic Parity Law and `q`-Divisibility on the Slice
Supplemental exact inspection of all slice curves for $q \in \{7, 13, 19\}$ reveals why coverage is identically zero [pcc:unverified]:
- **`q = 7`** (`42` slice curves): distinct $t_E \in \{-28, -7, 20, 35\}$. All `42 / 42` satisfy $t_E \equiv 2 \pmod 3$. The lone trace not divisible by `7` is `t_E = 20 = (-1)^3 - 3(7)(-1)` (subfield). The remaining `36 / 42` have $7 \mid t_E$ [pcc:unverified].
- **`q = 13`** (`240` slice curves): distinct $t_E \in \{-91, -70, 26, 65\}$. All `240 / 240` satisfy $t_E \equiv 2 \pmod 3$. The lone trace not divisible by `13` is `t_E = -70 = 2^3 - 3(13)(2)` (subfield). The remaining `144 / 240` have $13 \mid t_E$ [pcc:unverified].
- **`q = 19`** (`459` slice curves): distinct $t_E \in \{-133, -19, 56, 152\}$. All `459 / 459` satisfy $t_E \equiv 2 \pmod 3$. The lone trace not divisible by `19` is `t_E = 56 = (-1)^3 - 3(19)(-1)` (subfield). The remaining `324 / 459` have $19 \mid t_E$ [pcc:unverified].
- **`q = 31`** (`855` slice curves): `slice_t_e_min = -217 = -7*31` and `slice_t_e_max = 341 = 11*31`, both $\equiv 2 \pmod 3$ and divisible by `31` [pcc:unverified].

Thus cyclic $C_3$ Picard curves exhibit an even stronger dual obstruction than hyperelliptic $C_2$ curves (which restricted to even $t_E$ in PRs `#3286`–`#3288`): on the $(a_1, a_2) = (0, 0)$ slice, every curve appears forced to $t_E \equiv 2 \pmod 3$, and every non-subfield trace is forced to $q \mid t_E$ (non-ordinary) [pcc:unverified].

### (d) Extra Automorphisms (`C_2`, `C_3`, `C_4`)
Among ordinary non-subfield $P_E(T^3)$-matched curves, all four automorphism buckets (`C3_generic`, `C6_extra_C2`, `C9_extra_C3`, `C12_extra_C4`) have count `0` because there are `0` ordinary non-subfield matches [pcc:unverified].
On the broader $(a_1, a_2) = (0, 0)$ slice at `q in {7, 13, 19}`, `c_1 = 0` (extra $C_2$ involution) appears `0` times at `q=7`, `0` times at `q=13`, and `9` times at `q=19` [pcc:unverified].

## Artifacts and Verification
- Data: [data/results.json](file:///home/adamburan/work/wt-trigonal-res-n3-20261222/research/prime_field_trigonal_res_n3_20261222/data/results.json)
- Figures: [REPORT.svg](file:///home/adamburan/work/wt-trigonal-res-n3-20261222/research/prime_field_trigonal_res_n3_20261222/REPORT.svg), [REPORT.pdf](file:///home/adamburan/work/wt-trigonal-res-n3-20261222/research/prime_field_trigonal_res_n3_20261222/REPORT.pdf)
- Rust crate: [native/src/lib.rs](file:///home/adamburan/work/wt-trigonal-res-n3-20261222/research/prime_field_trigonal_res_n3_20261222/native/src/lib.rs) (`#![forbid(unsafe_code)]`, zero dependencies, `cargo test --release` 4/4 pass, `cargo clippy --all-targets -- -D warnings` clean)
- Lean 4 proof: [lean/PicardMod3Parity.lean](file:///home/adamburan/work/wt-trigonal-res-n3-20261222/research/prime_field_trigonal_res_n3_20261222/lean/PicardMod3Parity.lean) (`0 sorry`, axioms `[propext, Quot.sound]`, [lean/axioms.txt](file:///home/adamburan/work/wt-trigonal-res-n3-20261222/research/prime_field_trigonal_res_n3_20261222/lean/axioms.txt))
- Benchmark record: [benchmarks/records/20261222T2051Z-trigonal-res-n3-parity.json](file:///home/adamburan/work/wt-trigonal-res-n3-20261222/benchmarks/records/20261222T2051Z-trigonal-res-n3-parity.json)
- Otto lab: `otto_lab/` verified with `otto audit --reverify` [pcc:unverified]
