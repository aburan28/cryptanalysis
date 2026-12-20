# PROTOCOL — Experiment S4: CDCL on Bit-Blasted Tower/QRS Decomposition Systems

- **Study ID:** `PRIME-S4-CDCL-TOWER-20261220`
- **Status:** Frozen prior to implementation and measurement (never edited after commit)
- **Related:** SAT twin of PR `#2827` (`research/prime_field_qrs_tower_split_20261213`), addressing draft `#2991`

## 1. Research Question

When the `m = 2` Semaev summation polynomial `S_3(x_1, x_2, x_R) = 0` combined with factor-base membership systems of `#2827` (`kummer-qrs` squaring chain `x^(2^t) = 1`, `random-qrs` general squaring chain, `flat-qrs` Horner chain, and `kummer-direct` one-hot table membership) are bit-blasted into DIMACS CNF at matched factor-base sizes `|V| in {4, 8, 16}` over prime fields `F_p` with `16 | (p - 1)` (`p in {257, 641, 769}`), do CDCL conflicts grow exponentially in `|V|`, is CDCL dominated by `msolve` 0.11.0 at `|V| = 16`, and does `#2827`'s Kummer-versus-random F4 column advantage (12–34%) appear in CDCL conflict counts?

## 2. Mathematical Formulation

For each prime `p in {257, 641, 769}` (satisfying `16 | (p - 1)` so `F_p*` contains a unique multiplicative subgroup of order `2^t` for every `t in {2, 3, 4}`), we select a deterministic short Weierstrass elliptic curve `E: y^2 = x^3 + A*x + B` over `F_p` with `4*A^3 + 27*B^2 != 0 (mod p)`, `A != 0`, `B != 0`.

For `m = 2`, the third Semaev summation polynomial is:

```
S_3(x_1, x_2, x_R)
  = (x_1 - x_2)^2 * x_R^2
    - 2 * ((x_1 + x_2) * (x_1 * x_2 + A) + 2*B) * x_R
    + (x_1 * x_2 - A)^2
    - 4 * B * (x_1 + x_2)
  = 0 (mod p).
```

For each `t in {2, 3, 4}` (`|V| = 2^t in {4, 8, 16}`), two factor bases of exact cardinality `|V|` are fixed deterministically from `SEEDS.json`:
- `V_kum = { x in F_p : x^(2^t) = 1 }` (the `2^t`-th roots of unity in `F_p*`).
- `V_rand subset F_p` of exact size `|V| = 2^t`, sampled without replacement via seeded SplitMix64, with monic vanishing polynomial `P_V(x) = prod_{v in V_rand} (x - v) = x^(2^t) + sum_{k=0}^{2^t-1} c_k * x^k`.

### Arms (4 encodings)

1. **`kummer-qrs`** (`V = V_kum`): For each `i in {1, 2}`, quadratic squaring chain `y_{i,1} = x_i^2`, `y_{i,2} = y_{i,1}^2`, ..., `y_{i,t-1}^2 = 1`, together with `S_3(x_1, x_2, x_R) = 0`. Identical polynomial equations are emitted for both CNF bit-blasting and `msolve`.
2. **`random-qrs`** (`V = V_rand`): For each `i in {1, 2}`, quadratic squaring chain `y_{i,1} = x_i^2, ..., y_{i,t-1} = y_{i,t-2}^2`, binary-expansion quadratic monomial definitions `m_{i,k} = y_{i,lsb(k)} * m_{i,k \ lsb(k)}` for all `k in [1, 2^t - 1]` with `popcount(k) >= 2`, and the vanishing relation `y_{i,t-1}^2 + sum_{k=0}^{2^t-1} c_k * m_{i,k} = 0`, together with `S_3(x_1, x_2, x_R) = 0`. Identical quadratic equations are emitted for both CNF bit-blasting and `msolve`.
3. **`flat-qrs`** (`V = V_rand`): For each `i in {1, 2}`, flat Horner chain `h_{i,1} = x_i + c_{2^t-1}`, `h_{i,j} = h_{i,j-1} * x_i + c_{2^t-j}` for `j = 2 .. 2^t`, with `h_{i,2^t} = 0`, together with `S_3(x_1, x_2, x_R) = 0`. Identical equations are emitted for both CNF bit-blasting and `msolve`.
4. **`kummer-direct`** (`V = V_kum`): In CNF, one-hot table membership with `2^t` selector booleans `s_{i,0}, ..., s_{i,2^t-1}` satisfying exact-one (`sum s_{i,k} = 1`) and bit-implications `s_{i,k} => (x_i = v_k)` for `v_k in V_kum`, together with `S_3(x_1, x_2, x_R) = 0`. In `msolve`, the direct flat degree-`2^t` system `x_i^(2^t) - 1 = 0` (`i = 1, 2`) together with `S_3(x_1, x_2, x_R) = 0`.

## 3. Bit-Blasting Specification (DIMACS CNF)

Each field element `a in F_p` is represented as `w = ceil(log2(p))` Boolean variables (`w = 9` for `p = 257`, `w = 10` for `p in {641, 769}`) in little-endian unsigned binary, constrained to `0 <= a < p` via exact zero-auxiliary-variable forbidden-prefix clauses.
- Modular addition `c = (a + b) mod p`: ripple-carry `(w+1)`-bit adder followed by conditional subtraction of `p` via a `(w+1)`-bit subtractor and `w` 2-to-1 Tseitin MUX gates.
- Modular subtraction `c = (a - b) mod p`: implemented as `a + (p - b) mod p` (or direct borrow-conditional add of `p`).
- Modular multiplication `c = (a * b) mod p`: functional double-and-add circuit over `w` bit steps (`acc <- (2*acc + (b_j ? a : 0)) mod p`), preserving forward unit-propagation determinism from inputs `(a, b)` to output `c`.
- Modular squaring `a^2 mod p`: invokes modular multiplication `(a, a)`.
- Modular constant multiplication `k * a mod p`: skips zero bits of `k`.
- Equation `lhs = 0 (mod p)`: forces all `w` output bits of `lhs` to `false`.

## 4. Targets, Solvers, and Ground-Truth Oracle

- For each `(p, |V|, V_family)` where `V_family in {V_kum, V_rand}`, we select `4` deterministic targets `x_R in F_p`: `2` SAT targets (for which exhaustive evaluation over `V x V` finds at least one pair `(x_1, x_2)` with `S_3(x_1, x_2, x_R) = 0 (mod p)`) and `2` UNSAT targets (for which no pair in `V x V` satisfies `S_3(x_1, x_2, x_R) = 0 (mod p)`).
- Total instances: `3 primes * 3 sizes * 4 arms * 4 targets = 144` instances.
- Every instance is evaluated by three external solvers, each with a hard `30 s` wall-clock timeout, single-threaded (`RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1`):
  1. `/usr/bin/cadical`
  2. `/usr/bin/kissat`
  3. `/home/adamburan/.local/bin/msolve -g 2 -t 1`
- Every completed instance is cross-checked against an exact `O(|V|^2)` exhaustive ground-truth oracle in direct `u64` mod-`p` arithmetic. Every SAT witness returned by CaDiCaL or Kissat is decoded from the bit-vector assignment of `(x_1, x_2)` and checked to satisfy `x_1 in V`, `x_2 in V`, and `S_3(x_1, x_2, x_R) = 0 (mod p)`.

## 5. Controls

1. **Cross-arm semantic parity:** `kummer-qrs` and `kummer-direct` share the exact same `V_kum` and target list and must agree 100% on SAT/UNSAT. `random-qrs` and `flat-qrs` share the exact same `V_rand` and target list and must agree 100% on SAT/UNSAT.
2. **A/A determinism control:** Re-run `p = 257, |V| = 4` across all 4 arms on CaDiCaL and Kissat to confirm zero drift in deterministic structural counters (variables, clauses, conflicts, decisions).
3. **Unit-test arithmetic verification:** Exhaustive/seeded unit tests verifying bit-blasted modular add, sub, mul, square, and `S_3` against direct `u64` arithmetic on `p = 257`.

## 6. Claim Limits and Honest Reporting

- Toy prime fields (`p <= 769`), `m = 2`, single decomposition query only.
- No end-to-end ECDLP claim, no sub-rho claim, no extrapolation to cryptographic primes.
- Every empirical count, ratio, or timing in markdown reports carries `[pcc:unverified]`. No `PCC-*` identifier is minted.
