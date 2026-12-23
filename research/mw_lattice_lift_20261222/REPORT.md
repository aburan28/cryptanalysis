# Explicit Mordell–Weil lattice lifts of SA-23

Status: development correctness evidence; cold benchmark record pending.
All empirical statements are `[pcc:unverified]`. Draft PR:
https://github.com/isogeny-labs/cryptanalysis/pull/3389.

## Decision framework

This study implements only the registered explicit-lattice solver reopening of
`LEAD-ICP-xedni-function-field-sections` and
`LEAD-TRF-function-field-xedni-lift`. It uses the actual SA-23 systems
`Y^2=X^3+t^d+1` and their archived integral sections. It does not revisit the
older p^-3 family or substitute generic lattice reduction on another system.

For fixed d, `S` is bounded in p and one section has one value at the prescribed
fibre, so

`Pr_R[liftable] = |sp(S)|/(p+1) <= S/(p+1) = Theta(p^-1)`.

The fixed-family prescribed-fibre exponent is alpha=1. Under the audited caps
bound, covering half a growing fibre needs
`U >= (5/12)log2 p + O(log log p)`. A cold cost `2^(u U)` has total exponent
below 1/2 only when `u<1.2` bits per unknown. This derivation preceded solver
outcomes and is frozen in `PROTOCOL.md`.

## Structured implementation

`suite/src/cryptanalysis/mw_lattice_lift.rs` performs:

1. archived high-to-low coefficient parsing, both section signs, exact surface
   and degree certificates;
2. the SA-23 Shioda pairing, including affine and infinity intersections;
3. exact Bareiss independent-row selection and rational section coordinates;
4. integer Hermite saturation of the coordinate lattice (mandatory at d=18),
   followed by exact transformed Gram and integral root-coordinate checks;
5. exact rational LDL decomposition and height-sphere recursion. All interval
   bounds and all inclusion decisions use integers/rationals; no floating point
   can drop a vector;
6. complete enumeration at height `2 chi`, equality against every archived
   minimal vector, target comparison, and exact surface/fibre certificates for
   every returned section.

`seeds.json` fixes BLAKE3 domain-separated child seeds and SplitMix64 draws for
three public replicates. The runner charges archived section discovery, input
and lattice setup, full enumeration, and certificates. Full enumeration always
finishes before returning, so a negative answer has the same complete-search
boundary as a positive answer.

## Development results

The exact setup reproduced the independent SA-23 metadata:

| p | d | U | rank | lattice determinant | archived roots | recursion nodes | unrepresented |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 11 | 6 | 7 | 4 | 16 | 8 | 88 | 0 |
| 47 | 12 | 12 | 7 | 3072 | 34 | 499 | 0 |
| 17 | 18 | 17 | 16 | 18939904 | 240 | 26864 | 0 |

`[pcc:unverified]` The d=18 greedy determinant is 170459136, nine times the
saturated determinant squared ratio expected from the archived index; the
saturated lattice determinant is 18939904. Every archived root has integral
coordinates and exact height 6 in that basis.

The full-sphere node counts give an ordinary least-squares diagnostic slope of
approximately 0.8244 log2-nodes per unknown over U=7,12,17; successive slopes
are approximately 0.5006 and 1.1509. Setup counters are reported separately and
are not hidden by this solver-only diagnostic:

| U | input certificates | Gram entries | Bareiss updates | rational row ops | HNF row ops |
|---:|---:|---:|---:|---:|---:|
| 7 | 8 | 28 | 98 | 128 | 4 |
| 12 | 34 | 561 | 5448 | 686 | 55 |
| 17 | 240 | 28680 | 823208 | 8192 | 1759 |

These are exact operation counts, not wall times and not an atlas-reopening
result. The archived generic-msolve reference remains 0.05–0.10 s at U=12 and
328–796 s at U=17 (2.4–2.7 bits/unknown), with different targets and accounting;
no timing ratio is formed between those historical rows and development node
counts.

## Controls

- Planted recovery returns the planted archived section among all certified
  matches at every development cell.
- Honest targets are drawn from all affine fibre points, independently of
  liftability; every returned match is certified.
- Negative targets at U=7 and U=12 return no matches after complete sphere
  enumeration.
- At U=17, p=17, t0=2, every one of the 17 affine fibre points is in the
  section image. The non-liftable negative control is therefore inapplicable.
  The frozen protocol's negative-arm rule says to mark this inapplicable, while
  its later kill list says failure to construct such a control kills the
  mechanism. That contradiction is preserved and blocks a reopening-success
  declaration. `[pcc:unverified]`
- The first off-surface one-coefficient mutation is rejected, and an off-fibre
  target is rejected before enumeration.
- A/A replay has identical section indices, root coverage, and counters.

## Cost and infrastructure boundaries

The cold interval is
`T_discovery + T_input + T_certify_inputs + T_gram + T_basis + T_saturation +
T_LDL + T_enumeration + T_certify_outputs`. Historical discovery is 11.92 s at
U=12 and 38.67 s at U=17. U=7 is reported as 0.00 s with only two-decimal
resolution and is treated as an unresolved small cost, not zero.

The S3 resume upload failed with HTTP 403. The repository's append-only Git
checkpoint transport succeeded and its gate passed at snapshot
`20261222T233714Z-f94564d3b840` (and subsequent snapshots). This is recorded as
the durable resume route, not as S3 availability. Frozen timing and benchmark
storage results, when present, will be added below with their exact receipts.

## Remaining obligations

- Complete the cold runner, benchmark record, and exact wall/counter table.
- Keep fresh msolve 0.11.0 separate from SA-23's archived 0.10.1 reference.
- U=22 and U=27 have no committed explicit section lattice; no scaling claim
  covers them.
- No end-to-end ECDLP solve or same-target growing-size rho comparison is in
  this study, so no sub-rho statement is made.

![Exact lattice pipeline, exponent gate, and development counts](figure.png)

## Sources

Accepted lead YAML files, SA-23 preregistration, REPORT, main-session AUDIT,
ERRATA 8–9, native `enum.c`, `lift.py`, `lift2.py`, and `cell.py` are pinned in
`PROTOCOL.md` and `inputs/manifest.json`. Existing exact function-field
arithmetic comes from `suite/src/cryptanalysis/ic_framework/mw_sections.rs`.
KB CLI and atlas CLI fallback failures are recorded in
`docs/session-logs/2026-12-22.md`; no absence inference is based on them.
