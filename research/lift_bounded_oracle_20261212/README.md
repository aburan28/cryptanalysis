# `lift-bounded`: point lifting as an `ic bench` relation-finding oracle

Date: 2026-12-12 / 2026-12-13. Branch `claude/focused-faraday-kdx3qw`, PR #2723
(oracle) and workspace PR #739 (lead specs, protocol runs, note). Owner task:
"work on making point lifting a possibility for relation finding for index
calculus". Every number here is producer-side `[pcc:unverified]`; the
measurement claim for this record is the pcc claim named at the end.

## What was built

`suite/src/cryptanalysis/ic_framework/lift_bounded.rs`, oracle `lift-bounded`
(prime regime, m = 2..9), listed by `ic bench --list`. For a target R and a
pair of factor-base abscissae with canonical points P1, P2 and signed
coefficients |c1| + |c2| = m, it lifts the three points to integers
(x + p·u, y + p·v, window `shift` = J), passes the Weierstrass curve
y² = x³ + a2x² + a4x + a6 through them, sieves the cell modulo auxiliary
primes 2^61 − 1 and 2^62 − 57, certifies `c1 P̂1 + c2 P̂2 = R̂` with the exact
rational group law, and re-checks the reduction modulo p before returning the
relation in the framework's index convention. `mode=modp` is the control arm
(the bounded finite-field relations themselves, the ceiling of any lifting
oracle, since a relation over Q reduces to the same bounded relation at every
good prime); `sieve=p|aux` chooses whether the reduction at p is the first
sieve (meet-in-the-middle shape, an abscissa table of the multiples c·P_j
built in `prepare`) or whether E(F_p) is never consulted before the final
check (pure lifting, pairs enumerated). Group operations on lift-curve
reductions are charged as counted additions; the exact rational work is
reported apart (`lift_exact_checks`, `lift_exact_ns`).

Tests (6, `cargo test --release --lib lift_bounded`): LMFDB 92a1 rational
group law; planted lift relations found and certified (y² = x³ − 4x + 1 mod
1009); a negative ordinate needs the shift window; `sieve=p` and `sieve=aux`
certify the same set on the 10-bit roster curve and every relation reduces;
parameter rejection. `cargo test --release --lib cli::tools::ic::bench`: 11
pass. The new files are clippy-clean under `-D warnings`.

## What was measured

The trunk lead-sweep protocol (`workspace:docs/lead-testing/PROTOCOL.md`),
phase 1: pinned fields bench-prime-16 (r = 65003, 40 abscissae) and
bench-prime-18 (r = 261673, 63 abscissae), six registry seeds, m = 2..9,
`max_trials` 2,000,000, against the fixed baseline arm (prime-abscissa + mitm,
matched rho priced). Lead specs `workspace:docs/lead-testing/leads/LIFT-01-bounded-point-lifting.json`
(lift arm, `mode=lift,sieve=p,shift=0`) and `LIFT-01c-bounded-modp-control.json`.
Runs: `evidence/LIFT-01-bounded-point-lifting/` and
`evidence/LIFT-01c-bounded-modp-control/` (verdict, manifest, every `ic bench`
report and status file; copies of the trunk's
`workspace:docs/notes/point-lifting-relation-finding-20261212/runs/`).
Cryptanalysis commit under test: `e0d6d0e4d594`.

Outcome (details, per-m table, graph and PDF in the trunk note and in
`REPORT.pdf` / `graph.svg` here):

- Verdicts: lift arm **FAIL**, control arm **FAIL** (measured negatives at
  phase 1, PROTOCOL §6; not promoted).
- The walk visited every non-identity element at 16 bits (65002 distinct
  targets per repeat; counts identical across seeds) and 99.9 % of them at
  18 bits (261407–261426), so each repeat is a census of the bounded
  relations of the pinned base: 4·C(n, 2) at m = 2 (3120 exactly; 7801–7808
  of 7812).
- Exact lifts certified over Q, summed over m = 2..9: 2 of 112,320 bounded
  relations at 16 bits, 0 of 280,991 at 18 bits; both at m = 2 (collinear
  naive lifts, the mod-p line alias). Realization rate 6.4e-4 (16 bits, m = 2),
  0 everywhere else. 0 reduction mismatches, 0 exact rejections.
- Cost: the lift arm never recovered a logarithm (every row `exhausted`); its
  S at the budget is ≥ 1524× (16 bits) and ≥ 3447× (18 bits) the baseline S
  at m = 2. The control arm costs 8.0× and 13.7× the baseline at m = 2 and
  4–11× at m = 3..9 (paired bootstrap 95 % intervals in the record): the
  probe shape of the oracle, which bounds the lift arm from below.

Scope: lift window J = 0, two base points, Weierstrass lift model, `sieve=p`;
J = 1, 2, `sieve=aux`, other lift models and growing-rank constructions are
not run here. No claim about any deployed curve; no speed claim.

## Coordinate-input evaluator (added 2026-12-13, PR #2726)

`validation/eval_point.py` defines `eval_point(E, G, Q)`: it drives
`ca-ic bench --prime-curve P,A,B,N,GX,GY --target-point QX,QY` with the
baseline (`prime-abscissa` + `mitm`), the mod-p control
(`lift-bounded:mode=modp`) or the lift arm (`lift-bounded:mode=lift,sieve=p,
shift=0`) at m = 2, checks `[k]G = Q` with its own arithmetic, and returns
`k = None` with the oracle's counters when an arm exhausts its budget.
`--exhaust` evaluated every nonzero scalar of the 10-bit control curve
(p = 1019, n = 977, size 24, 16 same-target rho runs, `max_trials` 20000;
`validation/eval_point_exhaustive.json`, 350 s wall):

| arm | solved | exhausted | S geomean | S / rho | bounded mod-p relations seen | exact lifts certified |
|:--|--:|--:|--:|--:|--:|--:|
| baseline | 976 / 976 | 0 | 54.46 | 15.88 | – | – |
| modp | 976 / 976 | 0 | 32.03 | 9.34 | 15,164 | 0 (not asked) |
| lift | 973 / 976 | 3 | 1387.50 | 404.36 | 917,992 | 18,416 |

No failures; every recovered logarithm passed `[k]G = Q`. On this toy curve
the lift arm does solve from exact lifts alone, at 25× the baseline's S and
43× the control's, because the realization rate there is 2.0e-2: it falls to
6.4e-4 at p = 65003 and to 0 of 280,991 at p = 261673 in the phase-1 runs,
the p-scaling JKSST predict. `[pcc:unverified]`.

## Records

- Bench record: `benchmarks/records/20261213T0041Z-lift-bounded-oracle-phase1.json`
  (raw files by SHA-256; S3 upload not possible from this session, no AWS
  credentials: `uploaded: false`, to be uploaded by CI or a credentialed session).
- pcc claims: `PCC-20261213-8836e4` (measurement, data, recompute proofs =
  the two `verdict.json` files; lacks the evaluator binding the research gate
  requires) superseded by `PCC-20261213-c02207` (the same measurement plus
  the evaluator script and its exhaustive record as attestation proofs).
- Trunk results index: `RES-point-lifting-relation-oracle-20261212`.
