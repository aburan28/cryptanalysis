# LEAD-2 — FACTEXP: classical factoring exponent claims as red-team targets

- **Date frozen:** 2026-11-29. **Status:** standing screen; no claim under test today.
- **Kind:** adversarial screen, not a constructive lead. The lab does not pursue
  a new classical factoring exponent; it screens claims of one.
- **Format:** the `E_STAR` PASS/FAIL table of
  workspace:`docs/notes/subexp-algo-20261121/` (COPSM is the worked example).

## Claim class

Any paper, preprint or internal proposal asserting classical integer
factoring in time below L_N[1/3, (64/9)^{1/3} ≈ 1.923] (GNFS, Buhler–Lenstra–
Pomerance 1993; Coppersmith's multi-polynomial variant at 1.902 is the
theoretical floor and is never run), or any "dequantisation" of Shor/Regev.

## Prediction (preregistered)

**P1.** No claim in this class passes the screen in the next 24 months.
Confidence stated by this session: below 5 % that one does.
**P2.** Every failing claim fails at one of four named steps (§ Screen, S1–S4),
and the step is identifiable from the paper alone in at least half the cases.

A single claim that passes S1–S4 with a lab-run slope fit falsifies P1 and is
escalated to `red-team-breakthrough` and `validator-breakthrough` before anyone
says "breakthrough".

## Calibration set (known outcomes, used to test the screen itself)

| claim | year | where it fails | screen step |
|:--|:--|:--|:--|
| Schnorr, "Fast factoring integers by SVP algorithms" | 2021 | the SVP instances needed grow in dimension and hardness with log N; the "fac-relation" yield assumption does not hold at scale (Ducas's public reimplementation) | S2, S3 |
| Yan et al., "Factoring integers with sublinear resources on a superconducting quantum processor" | 2022 | the classical post-processing is Schnorr's; the QAOA step does not change the lattice hardness | S2, S3 |
| "classical Regev" / dequantisation sketches | 2023–25 | the period-finding over the multidimensional lattice is the quantum step; the classical shadow is a lattice-relation search of the same cost as before | S1 |

The screen must reject all three from the paper text (S1–S2) before any
compute is spent; if it does not, the screen is wrong, not the claim.

## Screen (frozen; PASS requires all four)

| step | question | PASS | FAIL |
|:--|:--|:--|:--|
| S1 | Which single step lowers the exponent, and what is its stated cost as a function of log N? | one step named with an explicit cost | cost hidden in "we solve an SVP/lattice/optimisation instance" |
| S2 | Hidden-exponential audit: list every parameter that grows with log N (lattice dimension, precision bits, number of relations, number of trials, success probability per trial) and bound its growth | all polynomial or sub-exponential with stated exponents | any parameter whose growth is unbounded or asserted "small in practice" |
| S3 | Slope test: run the claimed method and the control (`crax qs`/`gnfs`, same host, same build) on public moduli at 4 sizes and fit log₂ time vs bits | slope ratio below the GNFS slope with non-overlapping bootstrap CIs | slope equals or exceeds the control, or the method does not complete at the top size |
| S4 | Sealed bound: where the step is a lattice reach, a smoothness probability or a linear-algebra rank, derive the bound independently (COPSM did this with the Newton-polytope reach bound) | derived bound permits the claimed exponent | derived bound forecloses it |

## Cheapest discriminating test (S3 protocol)

- **Instances:** public RSA challenge numbers RSA-100, RSA-110, RSA-120,
  RSA-129 (all publicly factored; answers known) plus synthetic seeded
  semiprimes at 60, 80, 100, 120 bits for sub-minute replicates.
- **Arms:** claimed method; control `crax qs` (the suite's QS beats its GNFS
  at these sizes per `docs/CRAX.md` l.639); A/A arm: control run twice with
  interleaved order for the noise floor.
- **Seeds:** frozen panel of 8 derived seeds per size, logical stream
  `factexp/<claim-id>/<size>/<replicate>`, recorded before the run.
- **Confounders isolated:** same host and build, interleaved ABBA order,
  analyst masked to arm labels during the slope fit, wall and CPU both
  recorded.
- **Budget cap:** 1 CPU-day; a method that does not finish 120 bits in it fails
  S3.
- **Report:** slope fit with bootstrap CI per arm; distance to the GNFS slope
  as the quantity reported, not a pass/fail word.

## Falsification of this card

The card is wrong if a claim rejected by S1–S2 later factors a public
challenge number nobody else has factored. That is the only evidence that
counts; a paper's own tables do not.

## Not in scope

NFS constant-factor work (relation collection, filtering, block Wiedemann,
descent). Those are transfers from the IC program and are charged under the
IC success criterion, not here.

## Deviations and amendments (2026-11-29, after the first local test)

Local development check, not a benchmark record, [pcc:unverified]. Disclosed in `factexp/RESULTS.md` and `factexp/VERIFY.md` (non-blocking note 4); red-team finding numbers in `RED_TEAM.md`. **None of these changes a preregistered threshold retroactively; they are amendments for the next frozen manifest.** The text above is left as written, and no claim was screened (P1, P2, S1-S4 not run).

- **4 replicates, not 8**, and no `<claim-id>` component in the stream names (no claim existed).
- **Mirrored order A1..A16 B16..B1, not ABBA per cell** (ABBA per cell would need 4 passes).
- **Analyst not masked** to arm labels (no claim arm existed).
- **RSA-100, -110, -120, -129 were not run.** `crax qs` refuses sizes above its practical limit (RSA-100 is 330 bits) without `--force`; only synthetic 60-120 bit semiprimes ran.
- **Control slope unusable.** Measured slope 0.025 log2(s)/bit at 60-120 bits against an L[1/2, 1] local slope of about 0.141 near 120 bits (verifier's arithmetic): the control is startup and parameter dominated. The S3 size panel must move to sizes where the control slope is within 20 % of the L[1/2] slope (red-team finding 8); the control, `crax qs --force` and `crax gnfs`, must be able to finish within the budget at those sizes, which is not established.
- Three hypothesis labels (control slope usable, A/A no drift, `qs` accepts all sizes) are post hoc and are not in the card.
