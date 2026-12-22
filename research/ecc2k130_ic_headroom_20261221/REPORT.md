# ECC2K-130 index calculus: how much is the existing code maxed out?

Date: 2026-12-21. Branch: `research/ecc2k130-ic-headroom-20261221`.
Question: the Rust IC code in `suite/src/cryptanalysis/` is good — what
limits it, and how far is it from sub-ρ (total cost < 2^65 group operations)
for ECC2K-130? This is a measurement + cost-model note, not a speedup
claim. No DLP was solved; nothing here is a `PCC-*` claim.

## Verdict

**The implementation is not the bottleneck. The factor-base / decomposition
tradeoff is.** At toy degrees every measured phase (selection, linear
algebra conversion, oracle refutation) is cheap and scales gently. At 131
the shipped HW-2 / 3-point campaign is ~49 bits above ρ in total cost
because its hit rate is 2^-96.8 per probe. The only rung in the cost
model that crosses below 2^65 is HW-6 / m=4, and that rung needs a
decomposition oracle that does not exist in the codebase: the pair-table
route needs 7×10^13 pair-orbits of storage, and the algebraic oracle
(Gröebner/SAT) has never been measured on ONB-sparse bases. Sub-ρ for
ECC2K-130 is therefore an oracle problem, not an engineering-polish
problem.

## Why 131 is structurally hard

- 131 is prime and `ord_131(2) = 130`, so there is no nontrivial
  Frobenius-invariant subspace and no nontrivial subfield factor base.
  The general `build_frobenius_factor_base` ladder in
  `koblitz_scaling_bench` stops being useful: ℓ stays ≤ 6 only because
  the ladder n ≤ 63 has small `ord_n(2)`.
- Every subgroup point is a double (odd-order group) and `x(2P)` has
  absolute trace 0. In the type-II ONB, trace = Hamming-weight parity,
  so **every factor-base x-coordinate has even Hamming weight**.
  Hamming-weight-3 bases are empty by parity; HW-4 is the next rung
  above the shipped HW-2 base. Verified by the new test
  `headroom_hw_parity_and_hw4_acceptance` (0 odd-HW x among all 3,668
  base points).

## Measured state of the shipped campaign

- `ecc2k130_index_calculus.rs`: HW-2 base, 14 Frobenius orbits,
  3,668 signed points, validated against the published curve/target.
- `ecc2k130_search.rs`: 3-point decomposition by SQLite pair-table
  lookup over those 3,668 points; probes are uniform `[a]G + [b]Q`
  (SHAKE-256 stream). Hit rate = C(3668,3)/2^129.7 ≈ **2^-96.8**.
  ~30 relations for the 14 unknowns ⇒ ~2^101.7 probes, ~2^113.5
  group operations including the per-probe table scan. Dead by ~49
  bits. (The per-probe SQLite scan cost itself was not measured: no
  campaign DB exists on this host.)

## Measured next rung: HW-4

New test samples canonical HW-4 representatives (random 4-subsets,
reduced under Frobenius rotation):

```
HW4 sample: reps=2000 on_curve=986 subgroup_accepted=502 rate=0.5091
```

C(131,4)/131 = 89,440 canonical reps ⇒ ~49.3% on curve ⇒ ~51%
in subgroup ⇒ **~22,400 orbits, B ≈ 5.9M signed points**. With an
orbit-pair table (251M pair-orbits, ~8 GiB — feasible) and m=4, the
model gives hit 2^-44.3, ~2^59.8 probes for ~45k relations, total
~2^82.3 — still **17 bits above ρ**. HW-4 alone does not close it.

## Toy-scale phase measurements (existing benches, this host)

- `koblitz_phase_prices 53 15000`: one batched group addition
  = 21.32 ns; selection of 144 orbits cost 431,871 group additions
  total; LA multiply-add conversion = 0.34 group additions. Selection
  and LA are not the wall at toy scale.
- `koblitz_decompose_bench` (Frobenius-subspace Gröbner oracle):
  n=15 m=3: 9.6 ms / 8 targets, 0 found; n=31 m=3: 427 ms / 8 targets,
  125M word ops; n=15 m=4: 19.9 ms. At n=31 m=4 the system builder
  returns `None` (budget guard trips, 0 F4 calls) — the oracle has a
  hard applicability wall before it has a speed wall.
- `koblitz_scaling_bench`: first-fall degree stays 2–3 on the ladder;
  vars = m·ℓ + (m−2)·n, so cost growth is driven by the chaining
  term, not by ℓ.

## Cost model (hit rate = C(B,m)/r, r ≈ 2^129.7)

| rung | B | m | hit/probe | probes | total (group ops) | vs ρ |
|---|---:|---:|---:|---:|---:|---:|
| HW-2 (shipped) | 3,668 | 3 | 2^-96.8 | 2^101.7 | 2^113.5 | +48.5 bits |
| HW-2 | 3,668 | 4 | 2^-86.9 | 2^91.8 | 2^103.7 | +38.7 bits |
| HW-4 (measured) | 5.9M | 3 | 2^-64.8 | 2^80.3 | 2^102.8 | +37.8 bits |
| HW-4 (measured) | 5.9M | 4 | 2^-44.3 | 2^59.8 | 2^82.3 | +17.3 bits |
| HW-6 (extrap.) | 3.1B | 3 | 2^-37.7 | 2^61.2 | 2^92.7 | +27.7 bits |
| HW-6 (extrap.) | 3.1B | 4 | 2^-8.2 | 2^31.7 | 2^63.2 | **−1.8 bits** |

Per-probe cost in the table is one B-length scan (pair/orbit-pair
lookup). HW-6 numbers extrapolate the measured HW-4 acceptance rates
(49% on curve, 51% subgroup) to C(131,6)/131 = 47.7M canonical reps.

## What would actually move the goal

1. **An m=4 decomposition oracle for ONB-sparse bases** whose
   per-probe cost is ≪ B. The HW-6/m=4 row is the only sub-ρ row,
   and it is only sub-ρ *if* the oracle is cheaper than a B-scan
   without a 7×10^13-entry pair table. The Oct SAT work
   (`experiments/ecc2k130-ic-goal-20260929/`, W15 gates) censored at
   592 s per single query — never measured as a per-probe oracle
   cost at toy scale. This is the missing experiment.
2. Measure the HW-4 orbit-pair-table probe cost at 131 (build the
   251M-entry table, time `find_in_snapshot`-style lookup) to confirm
   the 2^82.3 projection is a scan-cost problem, not a storage
   problem — i.e. confirm HW-4/m=4 is a dead end before spending on it.
3. Only if (1) shows an oracle with per-probe cost ≤ ~2^25 ops at
   toy scales: build the HW-4 (then HW-6) base generator generalising
   `hamming_weight_two_factor_base` to even weight w, with the
   canonical-representative census done exhaustively (89k reps is
   cheap; 47.7M reps needs the fast subgroup test).

Until (1) exists, further optimisation of the HW-2 campaign, the
pair-table scan, or the LA phase cannot change the verdict: they
optimise a 2^-97 hit rate.

## Addendum (exact census, 2026-12-21)

The HW-4 sampling estimate above is replaced by exact enumeration via
`hamming_weight_factor_base` (`suite/examples/koblitz_hw_base_survey.rs`):

- w <= 3: 2,795 distinct canonical orbits, **0** even-parity (w=3 adds
  nothing, exactly). 20 s.
- w <= 4: 89,440 distinct canonical orbits, 44,719 lifts, 22,269
  subgroup reps -> **22,283 orbits, 5,838,146 signed points** (vs
  sampled ~22,400 / ~5.9M). 830 s single-threaded.
- w=2 reproduces the shipped profile exactly (14 / 3,668), pinned by
  `hamming_weight_survey_two_matches_fixed_profile`; the fast ONB
  canonicalisation is pinned against the BigUint code by
  `fast_canonical_matches_biguint`.

## Addendum 2: sparse-weight SAT oracle probe (toy scale, negative)

`suite/examples/koblitz_hw_sat_probe.rs` encodes the symmetrised S4
system with free bits (l = n) plus sequential-counter exactly-w
constraints per summand, and compares against a pair-table scan for
the same HW-w base. At n=15, w=2 (base: 2 subgroup points):

- SAT median 9.6 s/probe (max 16.7 s), scan median 0.005 ms/probe.
- All 4 random targets and all 4 planted targets returned SAT, but
  **0/8 decoded triples verified** as subgroup decompositions
  (weight, lift-to-subgroup, sign-consistent sum to target).

The x-only S4 system has no way to express subgroup membership of
the summands, so models are algebraic decompositions into
non-subgroup points. The oracle as built is therefore not a valid
relation oracle, and its per-probe cost is already ~2^21× the scan at
n=15 (vars 45; at n=131 the system has 393 x-variables). The HW-6/m=4
row's oracle requirement (<= 2^33.3 ops/probe) is not met by this
encoding at toy scale, let alone at 131. A usable oracle needs the
subgroup/cofactor structure inside the encoding (the Oct W15 work
attacked exactly this via cofactor classes and censored at 592 s).

## Addendum 3: Groebner cardinality probe (toy scale, negative)

`suite/examples/koblitz_hw_groebner_probe.rs` adds per-summand parity
equations e_k(s) = C(w,k) (mod 2), k = 1..=w+1, to the free-bit S3
chain (n=15, m=3, w=2). Median 15 ms/probe (1000x faster than SAT),
but 0/8 found: the parity equations only pin popcount mod 2^b, and
the solver returns roots of weights 10, 2, 6 / 14, 2, 6 that the lift
filter rejects. Pinning weight exactly with F2 parities needs k up to
n (2^n monomials); a sequential-counter polynomial encoding needs
>64 variables, and `F2BoolMono` / `BoolSystemSatEncoding` hard-cap
monomials at 64 variables. The oracle infrastructure itself cannot
express the cardinality constraint at the sizes that matter.

## Overall assessment

Sub-rho for ECC2K-130 via Hamming-weight index calculus is
obstructed on three independent measured grounds: (1) hit-rate
counting (HW-2/m=3 is 49 bits above rho; HW-4/m=4 is 17 bits above;
only HW-6/m=4 crosses, needing an oracle <= 2^33.3/probe);
(2) both oracle encodings tried fail at toy scale (SAT: ~10 s/probe
and no subgroup enforcement; Groebner: parity equations don't pin
weight and the 64-var cap blocks counter encodings); (3) the
subgroup/cofactor condition is not expressible in x-only systems.
The only remaining direction is the Oct W15 cofactor-class SAT
approach (experiments/ecc2k130-ic-goal-20260929/), which was censored
at 592 s per query and never priced as an oracle.
