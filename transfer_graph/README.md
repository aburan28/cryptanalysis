# transfer_graph — Elliptic Curve Transfer Graph

Implementation of the owner's *Elliptic Curve Transfer Graph* build spec.
Given an elliptic curve `E/F_p`, build the graph of every transfer of `E`'s DLP
into the Jacobian of a genus-2, -3 or -4 curve over the **same** field `F_p`,
and report, per transfer, construction cost, evaluation cost, target attack cost,
and whether anything beats Pollard rho on `E`.

> **Scope / status.** This is a milestone-by-milestone build (spec §7). **M1**
> (layer 1 + the Honda–Tate existence filter) is implemented and tested; the
> higher milestones are scaffolded with enforced mode guards and honest statuses.
> See the coverage table below and `MILESTONES` at the end. Every quantitative
> claim in reports is tagged `[pcc:unverified]` until independently replayed.

## Design decisions (owner defaults, stated explicitly)

- **Arithmetic core: PARI/GP via `cypari2`** (arbitrary precision everywhere;
  field elements are PARI `t_INTMOD`/`t_FFELT`, never fixed-width ints — spec
  hard requirement A1). The Rust `suite/src/highgenus/fp.rs` and `f4_fp` are
  word-size (`p < 2^64`) and so cannot be the core.
- **CLI: a documented Python entry point**, `python3 -m transfer_graph` /
  console script `ca-transfer`, rather than a Rust shim in `ca-ic`. The whole
  tool is Python+PARI, so a Rust subcommand would only forward a subprocess.
  The lab CLI `ca-ic hec` and the `suite/src/highgenus/*` engines are reused for
  the attack and relation-finding steps; the owner's `f4_fp` is the required
  engine for any Gröbner/summation-polynomial solving (spec §6.3).
- **Missing libraries are budgeted/estimate-only, never skipped.** Available
  here: PARI 2.19.x (cypari2 2.2.9), libgmp, PARI `seadata` (modular polynomials
  for `ell < 800`). Not available: Sage, GMP-ECM, CADO-NFS, python-flint, a `gp`
  binary, and the lab's local LMFDB index (needs duckdb + the NAS datasets on the
  owner's Mac). Steps that need an absent library run budgeted or estimate-only
  with the reason recorded in the output.

## Operating modes (spec §2, enforced in code — `modes.py`)

| Mode | `p` range | What runs |
|------|-----------|-----------|
| Exhaustive `E` | `p ≤ 2^20` (configurable) | full enumeration, Honda–Tate filter, brute ground truth, real attack benchmarks |
| Targeted `T` | any `p` ≤ 1024-bit | start from `E`, small-degree gluing via explicit parametrisations, L-polys from the construction, costs from fitted constants |
| Estimate-only `Est` | any infeasible step | record the step, its reason and estimated cost — never skip silently |

Hard guards (tested): attacks never run above exhaustive size; `select_mode`
refuses exhaustive mode above the ceiling; genus-2/3 L-polynomials come from the
construction and are verified, never from generic point counting; fixed seed and
recorded library versions in every output.

## Install & use

```sh
pip install cypari2                      # PARI/GP bindings (needs libpari)
# optional, for SEA at large p: PARI seadata package on the datadir
export TRANSFER_GRAPH_PARI_DATADIR=/path/to/pari/data   # contains seadata/

python3 -m transfer_graph versions       # library versions (recorded in outputs)
python3 -m transfer_graph coverage        # the A1–A40 table below
python3 -m transfer_graph build --p 103 --a4 1 --a6 2 --out graph.json
python3 -m transfer_graph existence --p 101 --a4 3 --a6 7
```

Tests: `PYTHONPATH=. python3 -m pytest tests/ -q` (42 tests).

## M1 validation (PARI oracle, `docs/m1-validation.md`)

For `p ∈ {23, 101, 211, 307, 521, 997}`: layer-1 size equals an *independently*
computed isogeny-class size (brute `(a4,a6)` enumeration with canonical-`u`
dedup — a different algorithm from the j+twist enumeration); every emitted
genus-2 node has `L_E | L_C`; and for every *real* genus-2 Jacobian (sampled via
PARI `hyperellcharpoly`) that splits into two elliptic factors, the Honda–Tate
existence filter built for one factor contains the other. All checks pass.
`[pcc:unverified]`

## A1–A40 coverage table (spec §11)

Modes: `E` exhaustive, `T` targeted, `Est` estimate-only (declared and enforced
per algorithm). Status: implemented+tested / partial / budgeted / estimate-only
/ not-started. No algorithm is "implemented+tested" without a test naming it
(enforced by `tests/test_registry.py`).

| Code | Algorithm | Modes | Status | Tests | Notes |
|------|-----------|-------|--------|-------|-------|
| A1 | Arbitrary-precision F_p / F_{p^k} arithmetic | E/T | implemented+tested | `test_arithmetic.py` | PARI t_INTMOD/t_FFELT; never fixed-width ints |
| A2 | Elliptic-curve group law over F_p and extensions | E/T | implemented+tested | `test_curve.py` | PARI ellinit/elladd/ellmul |
| A3 | SEA point counting (trace t, #E) | E/T | implemented+tested | `test_curve.py::test_sea` | ellsea; 1024-bit needs seadata-big (budgeted) |
| A4 | Budgeted factorisation (ECM+NFS) of t^2-4p | E/T/Est | partial | `test_endomorphism.py` | PARI factor/ECM present; NFS (CADO) absent -> budgeted/Est |
| A5 | Endomorphism ring, conductor, volcano climbing | E/T | partial | `test_endomorphism.py` | conductor from factored t^2-4p; climbing budgeted |
| A6 | ell-isogeny via Velu/sqrt-Velu, modular poly Phi_ell | E/T | implemented+tested | `test_isogeny.py::test_layer1_edges` | ellmodulareqn + polrootsmod |
| A7 | Volcano navigation (horizontal/vertical) | E | partial | `test_endomorphism.py` | edges labelled; full climb not started |
| A8 | Isogeny-class enumeration (all trace-t curves) | E | implemented+tested | `test_isogeny.py::test_class_size_matches_oracle` | j+twist; cross-checked vs brute dedup |
| A9 | ell-isogeny graph expansion/mixing check (reproduce 9.2) | E | partial | `test_isogeny.py::test_connected` | graph built; mixing metric not started |
| A10 | ell-torsion, torsion-field degree k, Weil/Tate pairing | E/T | partial | `test_torsion.py` | elltors/ellweilpairing wired; degree-k map partial |
| A11 | Galois-compatible anti-isometry enumeration E[n]->E'[n] | E/T | not-started | `-` | Frey-Kani input; X_E^-(n) parametrisation for n<=5 pending (M3) |
| A12 | Frey-Kani (n,n)-gluing: Richelot(2), explicit(3), theta(gen) | E/T | not-started | `-` | M2/M3 |
| A13 | Igusa-Clebsch invariants + dedup | E/T | partial | `test_invariants.py` | PARI genus2igusa wired; dedup helper present |
| A14 | Mestre reconstruction (curve from invariants) | E/T | not-started | `-` | M2 |
| A15 | (ell,ell)-isogenies between genus-2 Jacobians | E/T | not-started | `-` | AVIsogenies absent; M3 |
| A16 | HLP gluing (E to genus-2 Jac along 2-torsion) | E/T | not-started | `-` | M4 |
| A17 | Triple-elliptic gluing (E x E' x E'') | E | not-started | `-` | M4 |
| A18 | Trigonal (2,2,2)-isogeny hyperell->quartic (reproduce 9.1) | E/T | not-started | `-` | M4; ca-ic hec has quartic IC |
| A19 | Dixmier-Ohno / Shioda invariants + dedup | E/T | not-started | `-` | M4 |
| A20 | Quartic reconstruction from Dixmier-Ohno | E | not-started | `-` | M4 |
| A21 | Cover enumeration: Riemann-Hurwitz + monodromy tuples | E | not-started | `-` | M6 budgeted |
| A22 | Field-of-definition / descent check for covers | E | not-started | `-` | M6 |
| A23 | Honda-Tate Weil-poly enumeration (dim g-1 cofactors) | E/T | partial | `test_lpoly.py::test_existence_filter` | genus-2 elliptic cofactor done; dim-2 cofactor (g3) pending |
| A24 | Divisibility test: does L_E divide L_C | E/T | implemented+tested | `test_lpoly.py::test_divides` | exact integer polynomial division |
| A25 | L-poly verification [L_C(1)]D=0 on random divisors | E/T | partial | `test_lpoly.py::test_l_value` | interface + L(1); divisor arithmetic with M2+ |
| A26 | Jacobian-existence obstructions (HNR g2, Howe g3) | E/T | partial | `test_lpoly.py::test_point_counts` | point-count + Waterhouse necessary conds; full HNR split pending |
| A27 | LMFDB cross-check oracle | E | partial | `test_oracle.py` | local av_fq index + API hooks; dataset env-gated |
| A28 | Brute-force sweep (all genus-g curves, test divisibility) | E | partial | `test_isogeny.py::test_class_size_matches_oracle` | genus-1 brute dedup done; genus-2 sweep pending |
| A29 | Pollard rho (on E and in Jac) | E/Est | partial | `test_costmodel.py::test_rho` | rho cost formula; reuse ca-ic rho for execution |
| A30 | Genus-2 index calculus (GTTD, double large primes) | E/Est | partial | `test_costmodel.py` | estimate wired; execution via ca-ic hec |
| A31 | Genus-3 hyperelliptic index calculus | E/Est | partial | `test_costmodel.py` | estimate wired; execution via ca-ic hec |
| A32 | Diem non-hyperelliptic (quartic) index calculus | E/Est | partial | `test_costmodel.py` | estimate wired; execution via ca-ic hec c34 |
| A33 | Semaev summation polys + user's F4 Groebner solver | E | not-started | `-` | must use f4_fp (spec 6.3) |
| A34 | Cost-constant fitting + extrapolation | E/T/Est | partial | `test_costmodel.py` | extrapolation done; fitting from benchmarks pending (M5) |
| A35 | Graph store (nodes/edges/layers) + serialization | E/T | implemented+tested | `test_graph.py` | JSON v1 round-trip |
| A36 | Reachability and path-cost analysis | E/T | partial | `test_graph.py::test_layer1_reachable` | layer-1 connectivity; full path cost M5 |
| A37 | Global deduplication by invariants | E/T | partial | `test_isogeny.py` | layer-1 iso key done; higher-genus invariants M2+ |
| A38 | Coverage report (gluing vs brute-force ground truth) | E | not-started | `-` | M5 |
| A39 | beats_rho evaluation + escalation | E/T/Est | implemented+tested | `test_costmodel.py::test_beats_rho` | honest boolean + escalation + gap_bits |
| A40 | Lean statements/proofs of core lemmas | Est | not-started | `-` | offline; M7 optional |

Regenerate this table with `python3 -m transfer_graph.registry`.
Summary: 8 implemented+tested, 18 partial, 14 not-started.

## Milestones (spec §7)

1. **M1 — layer 1 + existence filter, validated against PARI for p<1000.** DONE
   (layer-1 enumeration A8, ell-isogeny edges A6, Honda–Tate genus-2 filter
   A23/A24/A26, graph store A35, cost model + beats_rho A39, modes).
2. M2 — Frey–Kani n=2,3 and the genus-2 graph for small p. NOT STARTED.
3. M3 — general-n Frey–Kani via (n,n)-isogenies. NOT STARTED.
4. M4 — HLP and triple gluing for genus 3, quartic vs hyperelliptic split
   (reproduce Smith 9.1 via `ca-ic hec --model c34`). NOT STARTED.
5. M5 — cost-model benchmarks and the beats_rho report. PARTIAL (model in place;
   constant fitting from benchmarks pending).
6. M6 — genus-4 cover enumeration, within budget. NOT STARTED.
7. M7 — optional Lean statements of the core lemmas. NOT STARTED.

## Landmarks (spec §9) reproducible now

- **9.6 (Howe–Nart–Ritzenthaler, flavour):** the existence filter's admissible
  genus-2 classes are consistent with every real split Jacobian sampled — see
  M1 validation. Full HNR Jacobian-existence decision is the next refinement.
- **9.2 (Jao–Miller–Venkatesan):** layer-1 ell-isogeny graph is built; expander
  / rapid-mixing metric is A9 (partial).
- 9.1, 9.3, 9.4, 9.5 require the genus-2/3 construction milestones (M2+).

## beats_rho

Theory predicts `beats_rho` is **always false** over `F_p` (A39). Any `true`
value is a bug or a result: the builder logs an `ESCALATE` note, the CLI prints
a stderr warning, and nothing is explained away. None has fired.
