# SUBEXP1-A: Straight-Line Program Complexity with Free Frobenius, Power, and Legendre Gates on `E(F_p)`

- **Study ID:** `SUBEXP1-A-20261220` (`SUBEXP-1 remainder`)
- **Branch:** `research/prime-subexp1-aprime-20261220`
- **Decision:** **Closure (no approximate homomorphism found on ordinary prime-order curves; falsifier did not fire)** `[pcc:unverified]`.
- **Standing:** Public synthetic toy curves only (`p in {1009, 4099, 16411}`). Every empirical number and summary carries `[pcc:unverified]`. Zero `PCC-*` identifiers minted.

## 1. Executive Summary

Replacing algebraic geometric degree with straight-line-program (SLP) complexity equipped with free Frobenius (`x -> x^p`), arbitrary power (`x -> x^e`), and Legendre (`x -> x^{(p-1)/2}`) gates does **not** yield approximate additive homomorphisms on ordinary prime-order elliptic curves `E(F_p)` (`r = #E(F_p) != p`) `[pcc:unverified]`.

Across `3,840` non-degenerate `T <= 8` SLPs evaluated over `6` ordinary prime-order curves (`p in {1009, 4099, 16411}`, `2` A/A curves per prime, `10,000` random pairs per SLP) `[pcc:unverified]`:
- **Zero falsifier hits (`0 / 3,840`):** no ordinary SLP achieved `>= 5%` excess additive agreement over its matched independent-draw baseline (`mod p` or `mod r`); global maximum excess across all `3,840` SLPs was `0.45%` (`0.0045`) `[pcc:unverified]`.
- **Zero exact homomorphisms (`0 / 3,840`):** consistent with the machine-checked theorem `SubexpSlp.hom_order_coprime_eq_zero` (`gcd(r, p) = 1` forces every homomorphism `E(F_p) -> (F_p, +)` to be identically zero) `[pcc:unverified]`.
- **Zero Frobenius-vs-identity mismatches (`0 / 384,000` checked evaluations):** empirically confirming Fermat's Little Theorem `x^p = x` on `F_p`, formally proved in `SubexpSlp.frobGate_eq_id` and `SubexpSlp.evalSlp_elimFrob` `[pcc:unverified]`.
- **Anomalous positive control passed (`100.0%`):** on `#E_anom(F_1009) = 1009` (`y^2 = x^3 + x + 79`), Smart's `p`-adic lift achieved `10,000 / 10,000` (`100.0000%`) additive agreement vs `7 / 10,000` (`0.0700%`) independent baseline (`+99.93%` excess) and full image `|Im(phi)| = 1009` in `746.0` `Z/p^2 Z` ring operations per evaluation (`O(log p)`) `[pcc:unverified]`.
- **Otto harness decision:** `refuted` (`64 / 64` runs, A/A negative control passed at `78,125 ppm <= 300,000 ppm`, Smart anomalous positive control passed at `+499,500,000 ppm >= 100,000,000 ppm`, candidate `slp_pow_frob` killed at `+796,875 ppm < 5,000,000 ppm`); `otto audit` verified `67` ledger entries intact `[pcc:unverified]`.

![SUBEXP1-A Summary](REPORT.svg)

*Figure 1: Left — additive agreement rates across primes `p in {1009, 4099, 16411}` tracking the `1/p` random baseline, vs Smart's `100.0%` anomalous positive control. Right — raw agreement vs matched independent-draw baseline isolating genuine group structure (`+99.93%` excess) from low-entropy and zero-mass collision artifacts (`< 0.7%` excess) `[pcc:unverified]`.*

## 2. Empirical Results Across Ordinary Curves and Controls

Every curve was tested on `10,000` seeded random triples `(P, Q, P + Q)` (`P, Q, P + Q != O`) alongside matched independent triples `(P, Q, Z)` `[pcc:unverified]`.

| Curve `(p, r, A, B)` | Family (`N` SLPs) | Mean `mod p` | Max `mod p` | Max Indep `mod p` | Max Excess `mod p` | Max Excess `mod r` | Exact Homs |
|---|---|---:|---:|---:|---:|---:|---:|
| `1009, 997` (`set 0`) | `random-slp-pow-frob` (256) | `0.001014` | `0.002400` | `0.001800` | `0.001800` | `0.001600` | `0` |
| `1009, 997` (`set 0`) | `poly-slp` (128) | `0.000956` | `0.003300` | `0.001800` | `0.001900` | `0.001600` | `0` |
| `1009, 997` (`set 0`) | `legendre-weighted-slp` (128) | `0.000988` | `0.002100` | `0.001900` | `0.001200` | `0.001200` | `0` |
| `1009, 997` (`set 0`) | `frobenius-twist-slp` (128) | `0.001016` | `0.001800` | `0.001900` | `0.001100` | `0.001300` | `0` |
| `1009, 997` (`set 1`) | All 4 families (640) | `0.000940-0.001040` | `0.002200` | `0.002100` | `0.001200` | `0.001400` | `0` |
| `4099, 4111` (`set 0`) | `random-slp-pow-frob` (256) | `0.000826` | `0.127000` (z) | `0.127600` (z) | `0.000500` | `0.000700` | `0` |
| `4099, 4111` (`set 0`) | Other 3 families (384) | `0.000216-0.000323` | `0.000700` | `0.000900` | `0.000600` | `0.000700` | `0` |
| `4099, 4013` (`set 1`) | `random-slp-pow-frob` (256) | `0.000757` | `0.125200` (z) | `0.120700` (z) | `0.004500` | `0.004400` | `0` |
| `4099, 4013` (`set 1`) | Other 3 families (384) | `0.000242-0.000264` | `0.000800` | `0.000800` | `0.000600` | `0.000700` | `0` |
| `16411, 16267` (`set 0`) | All 4 families (640) | `0.000053-0.000067` | `0.000400` | `0.000300` | `0.000300` | `0.000500` | `0` |
| `16411, 16339` (`set 1`) | All 4 families (640) | `0.000062-0.000081` | `0.000400` | `0.000400` | `0.000400` | `0.000400` | `0` |
| **Anomalous `1009, 1009`** | **Smart `p`-adic lift (1)** | **`1.000000`** | **`1.000000`** | **`0.000700`** | **`+0.999300`** | **`+0.999300`** | **`1`** |

Table 1: Summary of all `3,840` ordinary SLPs and the anomalous Smart positive control `[pcc:unverified]`. Rows marked `(z)` are zero-mass `(L(u) + 1) · g(P)` artifacts discussed in Section 3.

## 3. Honest Assessment of Pre-Registered Predictions and Confounders

- **P1 nuance (raw `[0, 3/p]` bound vs excess over independent baseline):** Every family's mean agreement tracked `1/p` (`0.000991` at `p = 1009`, `0.000244` at `p = 4099`, `0.000061` at `p = 16411`), and `0 / 3,840` SLPs exceeded `5%` excess agreement `[pcc:unverified]`. Two instructive finite-sample / distribution artifacts exceeded the raw `3/p` upper bound without any group-homomorphism signal:
  1. **Zero-mass SLP artifact (`p = 4099`, `random-slp-pow-frob`):** A random SLP forming `(L(u) + 1) * g(P)` takes `>= 128` distinct nonzero values on half the curve (passing the image-size filter) while evaluating to `0` on the other half (`P(f(P) = 0) = 1/2`), producing `P(0 + 0 = 0) = (1/2)^3 = 12.5%` raw collisions (`0.1270` and `0.1252`), matched identically by its independent-draw baseline (`0.1276` and `0.1207`, excess `0.0005` and `0.0045`) `[pcc:unverified]`.
  2. **Poisson extreme-value tail (`p = 16411`):** With expected hits `lambda = 10,000 / 16,411 = 0.609` per SLP, the maximum over `128-256` independent SLPs reaches `3-4` hits (`0.0003-0.0004` vs `3/p = 0.000183`), identical to `max_indep_rate = 0.0003-0.0004` `[pcc:unverified]`.
- **Low-entropy `{0, 1}` Legendre confounder control:** Across all `6` ordinary curves, `(L(x) + 1) / 2` recorded raw agreement `0.3740-0.3809` (`~3/8 = 37.5%`) vs matched independent baseline `0.3678-0.3884` (excess `-0.0123` to `+0.0092`), confirming zero group-structure signal `[pcc:unverified]`.
- **P2 (anomalous positive control):** Confirmed exactly (`10,000 / 10,000 = 100.0000%`, `|Im(phi)| = 1009`, `746.0` ring ops/eval), plus exhaustive unit-test verification `phi([k]G) = k * phi(G) mod 1009` for all `k in 1..1008` `[pcc:unverified]`.

## 4. Formal Verification (`lean/SubexpSlp.lean`)

Compiled cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies, `0 sorry`, and standard axioms `[propext, Quot.sound]` only:
1. `SubexpSlp.hom_order_coprime_eq_zero`: any homomorphism `phi: G -> (Z/pZ, +)` from a group of exponent `r` with `Nat.Coprime r p` satisfies `(phi g).val = 0` for all `g` `[pcc:unverified]`.
2. `SubexpSlp.fermat_little_mod` & `SubexpSlp.frobGate_eq_id`: Fermat's Little Theorem `x^p % p = x % p` proves `frobGate p x = x` for all `x : Fin p` `[pcc:unverified]`.
3. `SubexpSlp.evalSlp_elimFrob`: replacing every `frob` gate with an identity `copy` wire preserves SLP evaluation identically on all `F_p`-rational inputs `[pcc:unverified]`.

## 5. Reproducibility and Audit Trail

- **Rust crate (`native/`, `#![forbid(unsafe_code)]`, zero deps):** `cargo test --release` (`3/3` passed), `cargo clippy --all-targets -- -D warnings` (`0` warnings), full measurement elapsed `1,873 ms` (`results-summary.json`) `[pcc:unverified]`.
- **Otto lab (`otto_lab/`):** `67` ledger entries, hypothesis `sha256:2a0cb9690257...` judged `refuted`, `otto audit` passed (`chain intact, every decision re-derived`) `[pcc:unverified]`.
- **Benchmark record:** `benchmarks/records/20261221T0618Z-subexp1-aprime-slp.json` (status `measured`) `[pcc:unverified]`.
