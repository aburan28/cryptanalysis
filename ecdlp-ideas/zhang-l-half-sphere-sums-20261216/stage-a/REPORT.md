# Stage A report: the search layer of Zhang's L[1/2] sphere-sum algorithm holds exactly on the ECC2K-130 family at toy sizes and on the real ECC2K-130 weights

Study `zhang-stage-a`, run 2026-12-16 from the protocol frozen in commit
`e334483ae` (`PROTOCOL.md`, `seeds.json` manifest version 2). Instrument
`suite/src/cryptanalysis/zhang_sphere_sum.rs`, runner
`suite/examples/zhang_stage_a.rs`, analysis `analyze.py`. Raw data
`results.jsonl` (23 lines, SHA-256
`72ef4a486a4353877568a495790912f585906392fce6d8b84a4822178e561bac`), tables
`TABLES.md`. Bench record `20261216T1844Z-zhang-stage-a-sphere-sum`.
Everything below is `[pcc:unverified]`: one session, one host, no
independent validator yet.

## Outcome word: confirmed

Every preregistered prediction held and every negative control failed as
required.

| prediction | result |
|---|---|
| P1, exhaustive support of `Omega` on both columns of every sphere block (`0 <= i <= 2r` order column, `0 <= i < r` logarithm column) | 0 violations in 1,666,688 exhaustive weight evaluations over 17 instances |
| P1 on the real ECC2K-130 curve, 8 planted weights per spot check | 16 of 16 with the predicted support (nonzero exactly at `k`, `k + r`, `0`, `r`) |
| P2, order and least logarithm (or absence) by the sphere search, no bad witness | 21 of 21 instances |
| negative control (logarithm table shifted by one) must fail | 16 of 16 failed: every control returned no logarithm and only witnesses that failed the group check (`k - 1`) |
| A/A replay | one instance of each arm (`koblitz a=0 m=13 rep=0`, `fp bits=12 rep=0`, `ecc2k130 idx=0`) replayed from the manifest: JSON identical except the `wall_s` fields |

## What was tested, in the paper's terms

K. Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time* (preprint,
16 December 2026), Sections 3 and 4 only: the elliptic-net weight `Omega(v)`
of (3.9) with the regularised quotient (3.5)-(3.7) and the chain of Section
4.3, and the sphere search of Section 4.2 with Lemma 4.1. The sums were
evaluated by brute-force enumeration of the digit vectors, so this is a
test of the paper's **search layer**, not of its evaluator (Sections 5 to
10, Appendix A) and not of its `L[1/2]` cost. The characteristic-2 case
with `a_1 = 1` (the ECC2K-130 shape `y^2 + xy = x^3 + a x^2 + 1`) is the
one the paper's "in every characteristic" claim was checked against; the
ECC2K-130 field polynomial `z^131 + z^13 + z^2 + z + 1` is used both at
`m = 131` and, through the same code path, its toy relatives.

## Instances (all from the frozen manifest; none excluded)

| arm | curve | `#E` | odd blocks | path | instances | expected answers recovered |
|---|---|---:|---|---|---:|---|
| Koblitz `a=0, m=13` | `y^2 + xy = x^3 + 1` over `GF(2^13)` | 8012 | 2003 | sphere, `k_0 = 1` | 6 | 6/6 |
| Koblitz `a=1, m=17` | `y^2 + xy = x^3 + x^2 + 1` over `GF(2^17)` | 131174 | 65587 | sphere, `k_0 = 2` | 4 | 4/4 |
| Koblitz `a=0, m=17` | `y^2 + xy = x^3 + 1` over `GF(2^17)` | 130972 | 137, 239 | both enumerated (below the scan), CRT | 4 | 4/4 |
| Koblitz `a=0, m=19` | `y^2 + xy = x^3 + 1` over `GF(2^19)` | 523492 | 130873 | sphere, `k_0 = 1`, `B = 65` | 2 | 2/2 |
| prime-field cross-check | random short Weierstrass, 12 and 14 bits | 2078, 3554, 9689, 15212 | 1039, 1777, 9689, 3803 | sphere, `k_0 = 1` | 4 | 4/4 |
| absence | `y^2 = x^3 + c x` over `F_19687813`, `l = 3137`, `E = Z/2 x Z/l x Z/l` | 19681538 | `3137^2` | sphere, `k_0 = 1`, `B = 65` | 1 | order `3137`, absence certified; companion `Q' = [2255]P` recovered |
| ECC2K-130 spot checks | the published curve, `#E = 4r`, `r` 129 bits | | `r` | single weights only | 2 (16 weights) | 16/16 |

Details worth recording from `results.jsonl`:

- Order-search witnesses were exactly the multiples of `r` inside the
  family's range: `2003, 4006, 6009, 8012` at `m = 13`; `65587, 131174,
  196761` at `m = 17`; `130873` alone at `m = 19` (the `B = 65` family
  reaches less far). The least witness was the order every time.
- Logarithm witnesses were the solution, found on two or more spheres, and
  in one case (`a=1, m=17, rep=2`, `k = 120`) also `k + r = 65707`, which
  reduces to the same class. No witness ever failed the group check.
- The negative control (table shifted by one) produced only witnesses
  `k - 1`, each rejected by `[k-1]P != Q`, and no logarithm. On the four
  `a=0, m=17` instances the control is not applicable: both blocks were
  solved by enumeration, so there is no logarithm table to shift; the
  analysis marks them `n/a`. This is a clarification of the protocol's
  "logarithm table" wording, not a change of rule.
- Absence: `Omega((i,-1)) = 0` for every `0 <= i < 3137` on the
  independent pair, and the logarithm search over the whole range found no
  nonzero sphere; the companion with a planted logarithm on the same
  noncyclic block was recovered.
- ECC2K-130: with planted `k` of 127 to 128 bits, the chain of `r` in base
  `Y = 4097` has 15 steps; each weight needed 24,000 to 121,000 recursive
  net evaluations with `BigInt` indices of about 258 bits and took 0.15 to
  0.8 s on one thread. `Omega(k) != 0`, `Omega(k + r) != 0`,
  `Omega(k +/- 1) = 0`, `Omega(0) != 0`, `Omega(r) != 0`, `Omega(1) =
  Omega(r - 1) = 0`, for both planted logarithms. [pcc:unverified]

## Cost of the instrument (P3, no prediction)

| arm | `Omega` evaluations for the search (P2) | exhaustive P1 evaluations | sphere queries | wall per instance |
|---|---:|---:|---:|---:|
| Koblitz `m=13` | 11,069 | 6,010 | about 167 k | 7.2 to 7.8 s |
| Koblitz `a=1, m=17` (`k_0 = 2`) | 263,064 | 196,762 | | 319 to 328 s |
| Koblitz `m=19` | 298,965 | 392,620 | | 619 to 620 s |
| prime field 12 to 14 bits | 10,117 to 21,001 | 3,118 to 29,068 | | 0.8 to 5.0 s |
| absence (`B = 65`) | 204,808 | 9,412 | | 55 s |
| totals | 1,978,493 | 1,666,688 | 70,425,621 | 2,644 s for the run |

Four rayon threads on one `Intel Xeon @ 2.30GHz` host; the binary field
multiply is a portable carry-less loop, not `pclmul`. These numbers
describe the brute-force instrument and say nothing about the paper's
algorithm. They are the inputs Stage B needs (the table sizes
`(8aB + 1) B^{k_0}` and the per-weight recursion depth).

## What this does and does not license

Licensed: on these instances, in characteristic 2 on the ECC2K-130 curve
shape and field polynomial and on prime-field toys, the weights of
Section 3 are supported exactly on the solutions, the isolation of Lemma
4.1 and the digit recovery of Section 4.2 return the order and the least
logarithm, absence is certified on a noncyclic block, and the same weight
construction has the right support on the real ECC2K-130 curve at 131 bits
with planted logarithms. The lab now has a tested, characteristic-free
reference implementation of the weights that any later evaluator must
reproduce.

Not licensed: anything about the fast evaluator, the `L_q[1/2, sqrt 12]`
bound, the hidden factor `D*`, or a practical cost; and nothing about the
security of ECC2K-130, whose difficulty under this algorithm rests
entirely on evaluating the sphere sums without enumerating them, which
this instrument does not do. The assessment's cost table (`../ASSESSMENT.md`
Section 4) stands: with the paper's own bound and `D* = 1` the algorithm is
`2^{46}` times rho at 131 bits.

## Deviations, exclusions, blockers

- After the freeze, `PROTOCOL.md` received only `[pcc:unverified]` tags at
  the end of four paragraphs to satisfy the prose lint (commit after the
  run; the diff against `e334483ae` shows no other change).
- No instance was excluded; no `k` resample was needed (every drawn pair
  was admissible for the Section 3 normalisation).
- The negative control is not applicable to the four enumerated-only
  instances (above).
- The instrument's declared shortcut (stop at the first `k_0` with a
  witness) was used; every instance stopped at `k_0 = 1` except the
  `a=1, m=17` block, which needed `k_0 = 2` as predicted from `8aB^2 <=
  r < 8aB^3`.
- Clippy with `-D warnings` is clean on the new files; the repository gate
  fails on two pre-existing lines elsewhere
  (`sym_techniques/hash/characteristic_search.rs:611`, `ic_fp2.rs:178`)
  that this change does not touch.
- The bench record's raw upload to the S3 store had no credentials in
  this session; the raw file is committed in Git with its SHA-256 above.
  The resume checkpoint went to the Git fallback ref
  `refs/heads/checkpoints/cryptanalysis/feat__upbeat-dirac-429syq`.
- The research-kb server, its CLI fallback and the lead atlas were
  unavailable; prior art was checked against the three checkouts
  (`../ASSESSMENT.md` Section 6).

## Next (Stage B, not started)

Measure the hidden `D*` on the same instances: implement the truncated
series ring over `k` and the interpolation of Section 7 at toy degrees
and record the actual `K`, `N` and weight-table denominators against
`Y^2`. Only if that is small does a GPU evaluator (Stage C) make sense.
