# Explicit Mordell–Weil lattice lifts of SA-23

Status: corrected complete-work record; cold slope is at or above 1.2, and the
U=17 literal negative-control kill clause triggers. All empirical statements
are `[pcc:unverified]`. Draft PR:
https://github.com/isogeny-labs/cryptanalysis/pull/3389.

## Review correction and historical record

Independent review found that closed record `20261223T0030Z-mw-lattice-lift`
had omitted closure enumeration and output certification from its timed work
and inserted U=7 discovery as zero at unresolved precision. Its cold gate is
therefore **UNDECIDED**. The record and its raw files remain unchanged. Its
1.4012600242 value is only the OLS slope of its discovery-inclusive lower-bound
medians. An additive entry in `benchmarks/integrity-exclusions.json` excludes
that fit from decision-grade progress without altering the historical record.

The old caps conversion 0.583858 and the corrected value 0.6636981242 are only
three-cell lower-bound-fit/cold-fit proxies. **Neither is an asymptotic
exponent bound.** A genuine growing-d argument would have to cover rank and
section-count growth together with complete cold cost; no such argument is
presented here.

## Fibre probability and threshold

For fixed d, `S` is bounded in p and the archived/pullback sections supply at
least one affine specialization. For a uniform affine fibre point,

`Pr_R[liftable] = |sp_aff(S)|/#E_aff`, with `#E_aff = p + O(1)` and
`1 <= |sp_aff(S)| <= S`.

The probability is therefore `Theta(p^-1)`, giving fixed-family exponent
alpha=1. Under the audited caps bound, covering half a growing fibre needs
`U >= (5/12)log2 p + O(log log p)`, so an asymptotic cold cost `2^(u U)` below
1/2 would require `u<1.2` bits per unknown. The measured three-cell fits are not
extrapolated to that regime.

## Corrected implementation

`suite/src/cryptanalysis/mw_lattice_lift.rs` retains the exact Shioda pairing,
Bareiss independent-row selection, Hermite saturation, rational LDL sphere
enumeration with integer-only bounds, and complete archived-root closure. The
review added:

- fresh exhaustive polynomial-X discovery at U=7 with exact polynomial square
  extraction and equality against the archived signed section set;
- explicit closure and output-certificate timing inside complete cold work;
- `aa`, `structured`, and `structured_replay` arms on every target;
- eight public replicates, repeat markers, and three first-unique independent
  replicates per cell for analysis;
- matching-section lattice coordinates, mutation and invalid-target witnesses,
  target-comparison counters, output-certificate counts, and fibre group-op
  counts (zero because specialization is direct affine evaluation);
- a deterministic 2,000-iteration cluster bootstrap over the selected
  independent replicates.

The complete interval is
`T_discovery + T_setup + T_closure + T_target_enumeration +
T_output_certificates`. No closure or certificate work is left outside it.

## Corrected measurements

New record: `20261223T0140Z-mw-lattice-lift-complete-v2`.
The exact Git checkpoint commands were

```
CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push
CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate
```

The successful receipt serialized in the raw run is
`git+https://github.com/isogeny-labs/cryptanalysis#refs/heads/checkpoints/cryptanalysis/research__mw-lattice-lift-20261222:snapshots/20261223T014012Z-94ccb34f9988/`.
The gate succeeded before record creation and execution.

| U | discovery (s) | setup (s) | closure (s) | solver incl. output certificates (s) | complete-cold median (s) |
|---:|---:|---:|---:|---:|---:|
| 7 | 0.000292652 fresh Rust | 0.000172601 | 0.000081113 | 0.0000777275 | 0.0006240935 |
| 12 | 11.92 archived | 0.002791798 | 0.000574528 | 0.000464206 | 11.923830532 |
| 17 | 38.67 archived | 0.118002166 | 0.070959286 | 0.0708860255 | 38.9298474775 |

The selected independent replicates are r0/r1/r3 at U=7 and r0/r1/r2 at
U=12/17. All r0–r7 panels remain in the raw file, with later unique targets
marked reserve and repeated targets marked repeatability.

| diagnostic | value |
|---|---:|
| exact-node OLS slope | 0.8253954896 |
| solver-only OLS slope | 0.9832860412 |
| complete-cold OLS slope | **1.5928754981** |
| complete-cold bootstrap 95% interval | **[1.5924945156, 1.5934101353]** |
| cold gate | **COLD_SLOPE_AT_OR_ABOVE_1_2** |
| caps conversion of the three-cell fit proxy | 0.6636981242, not asymptotic |

The complete-cold gate is decided against the 1.2 threshold on this three-cell
panel. It does not establish a growing-d exponent. Wall measurements remain
exploratory readings from one shared development host. `[pcc:unverified]`

## Panel completeness and controls

The new raw panel has 227 rows:

- 64 `aa`, 64 `structured`, and 64 `structured_replay` rows;
- 18 structured rows in the independent analysis set;
- 69 rows explicitly marked repeatability;
- 24 invalid-target rows with rejected witnesses;
- 8 U=17 full-coverage negative rows;
- 3 mutated-section rows with rejected witnesses.

Every matching section index is accompanied by its exact lattice coordinate
vector. The raw rows include target comparisons, output-certificate operations,
fibre group operations, closure coverage, and all setup/enumeration counters.
All three arms have identical mathematical outputs and counters.
`[pcc:unverified]`

At U=17, every affine fibre point lifts. The non-liftable negative control is
inapplicable **and the original protocol's literal kill clause triggers** because
that required control cannot be constructed. This is not harmonized away. The
prospective amendment preserves that interpretation independently of the cold
slope result.

## Final additive control evidence

Final review found two control-only issues in v2. Its raw bytes and cold wall
result remain unchanged; new record `20261223T0225Z-mw-lattice-lift-controls-v3`
supplements them under `AMENDMENT-20261223-controls.md`.

The new evidence has 27 rows: 24 invalid-target controls and three counter
witnesses. Each invalid control starts at the selected honest target's affine
index, tries `y+1 mod p`, then scans subsequent affine points. Every row
serializes the source honest target/index, derived invalid target/index, and
its rejection. For example, U=7 r0 derives invalid `[3,10]` from honest `[3,9]`
at affine index 2; U=7 r4 starts at honest `[5,5]` index 3 and advances to
invalid `[5,7]` index 4 after the first changed point remains on curve.
`[pcc:unverified]`

The precise multiplication counter is `Poly::mul` calls. The surface check has
four `RatFn::mul` calls, each invoking two polynomial products, hence 8 per
surface check. Setup totals are 64/272/1920 at U=7/12/17. Output-certificate
operations are **14 per match**: 8 polynomial multiplications, 2 degree checks,
2 fibre evaluations, 1 fibre membership check, and 1 surface identity check.
The v2 values 5 and 11 are a diagnostic counter erratum only. This correction
changes no wall interval, recovered section, cold slope, bootstrap value, or
gate classification. `[pcc:unverified]`

New raw: `benchmarks/20261223-mw-lattice-lift-controls-v3/results.json`, 14,915
bytes, SHA-256
`aab1d3c749ea47cfa17d8ccdfdad5cffe56cf06402baa6fb6a84e8466652d011`.
Its Git checkpoint receipt is `20261223T022505Z-648953c81308`; no new wall-time
fit is introduced.

## Generic-solver context

No fresh same-target generic ratio exists. The archived generic msolve 0.10.1
figures are historical context with different primes, targets, section
populations, and accounting: 0.05–0.10 s at (47,12), 329 s at (53,18), and
328/796 s at (71,18). At the actual structured cell (17,18), generic msolve was
censored above **5,400 s**. The installed msolve 0.11.0 was not run. These
historical figures are not used for a comparative performance claim.

## Evidence and validation

- New raw: `benchmarks/20261223-mw-lattice-lift-complete/results.json`,
  714,084 bytes, SHA-256
  `ae8f1517e9f2b3f374156c3b29b060c84a95aa3344b77ee5e9d7aaec7bf04420`.
- Executable SHA-256:
  `1c25e97ba2db6d73f4aa19f8641a178c0bd5c819fbb8f1c2597e174d72f9e8b2`.
- Old raw remains at `benchmarks/20261222-mw-lattice-lift/results.json` with
  its original digest and bytes.
- `cargo test --release --lib mw_`: 22 passed, including fresh U=7 discovery,
  honest-derived invalid-target controls, certificate counters, and all prior
  lattice/section controls.
- Formatting, strict clippy, release `icx` tests, benchrec/progress checks, and
  prose/research gates are recorded in `docs/session-logs/2026-12-22.md` after
  the final run.
- S3 remains unavailable; the authorized Git checkpoint route was used. Small
  raw files are retained in Git with `uploaded:false` where applicable.

U=22/27 still lack explicit committed section lattices. No end-to-end ECDLP or
sub-rho claim is made.

![Corrected lattice pipeline, probability statement, and cold outcome](figure.png)

## Sources

Accepted lead YAML files, SA-23 preregistration, REPORT, main-session AUDIT,
ERRATA 8–9, and native generators are pinned in `PROTOCOL.md` and
`inputs/manifest.json`. `AMENDMENT-20261222.md` and `seeds-complete-v2.json`
govern the corrected panel. KB CLI and atlas CLI fallback failures are recorded
in the session log; no absence inference is based on them.
