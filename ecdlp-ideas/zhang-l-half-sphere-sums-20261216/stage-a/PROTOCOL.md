# Stage A protocol: brute-force falsification test of the search layer of Zhang's L[1/2] sphere-sum ECDLP algorithm, tailored to the ECC2K-130 family

Study id `zhang-stage-a`. Frozen 2026-12-16 before any data, in the commit
that adds this file; `seeds.json` beside it is the seed manifest
(`isogeny-labs/experiment-seeds/v1`). Preceded by the assessment
`../ASSESSMENT.md` (PR #2962), which recommended this test as the cheapest
discriminating experiment; retargeted to the ECC2K-130 family on the
owner's instruction of 2026-12-16 ("make sure the code is tailored to
ecc2k130"). Tracking: `docs/ACTIVE.md`, PR #2964. `[pcc:unverified]`
throughout until the report cites evidence.

Subject: K. Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*,
research preprint, 16 December 2026, Version 1 (kzoacn/math). Sections 3
and 4 only. Equation numbers below are the paper's.

## 1. Question and claims under test

The paper reduces `[i]P = Q` to weighted sums over spheres of digit
vectors; its fast evaluator (Sections 5 to 10, Appendix A) is not built
here. The question is whether the **search layer** is correct on its own,
in the characteristic and curve shape of ECC2K-130:

- **Claim class: theorem / identity, tested by exact computation.**
  Proposition 3.2: with `M` an odd annihilator prime to the characteristic
  and a chain `0 = A_0 < ... < A_t = M` of odd differences, `Omega(v)` of
  (3.9) is nonzero exactly when `R_v = O`. The paper asserts this "in every
  characteristic"; characteristic 2 with `a_1 = 1` is the case tested.
- **Claim class: theorem (algorithm correctness), tested by exact
  computation.** Section 4.2 with Lemma 4.1: the order search returns the
  order `r` as its least witness and the logarithm search returns the least
  `i` with `[i]P = Q` or certifies absence, when the sums are exact.

No comparative, statistical or cost claim is made. `omega_evals`,
`queries`, `recursive_evals` and wall times are recorded only as the cost
of the brute-force instrument and as inputs for Stage B.

## 2. Instrument

Rust module `suite/src/cryptanalysis/zhang_sphere_sum.rs` and runner
`suite/examples/zhang_stage_a.rs` (this PR), generic over a `Field` trait
with two backends: `F2m` (binary fields `GF(2^m)`, polynomial basis, three
64-bit limbs; the ECC2K-130 field is `GF(2^131)` with `z^131 + z^13 + z^2 +
z + 1`, the toy fields use standard irreducible trinomials and
pentanomials) and `Fp` (odd primes below `2^32`). Curves are in long
Weierstrass form; the ECC2K family is `y^2 + xy = x^3 + a x^2 + 1`.

- Net `W_v` of `(P, Q)` in the normalisation (3.1), with `Z = 2y + a_1 x +
  a_3`; small indices from (3.3) and the `b_2, b_4, b_6, b_8` forms of
  `psi_3`, `psi_4` quoted in Section 3.2; all others by the doubling
  recursion of Section 4.3 derived from (3.4), memoised. `X_v` by (3.5);
  `C_{b,v}` by (3.6) as `W_{bv}/W_v` where `W_v != 0` and by (3.7) as
  `b X_v^{(b^2-1)/2}` where `W_v = 0`; (4.3) for `b = c Y^h`.
- `Omega(v)` by (3.9) with the chain of Section 4.3 (base-`Y` digits of
  `M`, even digits split as `(c-1) + 1`, increasing place value).
- Parameters (4.1) from `n = 3 + ceil(log2 q)`. Primary reduction of
  Section 4.1 restricted to the **odd blocks prime to the
  characteristic**: the 2-primary part (cofactor 4 on the ECC2K family) is
  removed by multiplication and not solved.
- Small-order scan up to `8aB`, then the order search (`k_0 = 1, 2, ...`,
  `4a <= A <= 8aB + 1`, `0 <= J <= J* = a(B-1)^2/4`) and the logarithm
  search (`0 <= A <= ceil(r / B^{k_0})`) of Section 4.2, every sum by
  enumeration of the digit vectors on the sphere, digit recovery by
  nonzero sub-sums. Blocks solved by several sphere searches are combined
  by CRT.
- **Declared instrument shortcut.** The paper's machine runs every `k_0 <
  a`; the instrument stops at the first `k_0` whose family yields a
  witness, because under Proposition 3.2 every witness of a larger family
  is a multiple of `r` and cannot be smaller. The answer is unchanged if
  the paper is right; if it is wrong P1 fails first. Recorded as `k0`.
- Every extracted witness is checked against the group: `[m]P = O` for the
  order, `[i]P = Q` for the logarithm. A witness that fails the check is
  recorded in `bad_witnesses` and counts as a P2 failure.
- **ECC2K-130 single weights.** On the real curve (public parameters,
  `#E = 4r`, generator `G` of the order-`r` subgroup) with a planted
  `k < r` and `Q = [k]G`, `Omega` is evaluated with `BigInt` indices at
  eight places: logarithm column `k`, `k+1`, `k-1`, `k+r`; order column
  `0`, `1`, `r`, `r-1`. Expected support: nonzero at `k`, `k+r`, `0`, `r`;
  zero elsewhere. This is Proposition 3.2 at 131 bits; no search is run
  there, and none could be. [pcc:unverified]

Unit tests committed with the module and run before the data: the paper's
Example 3.3 (`F_13`, `P = (4,2)`, endpoints 0, 1, 4, 9: `Omega = 10, 0,
0, 4` at `i = 0, 1, 8, 9`); the `F2m` product against the suite's
`F2mElement::schoolbook_mul` on the ECC2K-130 generator coordinates;
irreducibility of the toy polynomials; the Lucas-sequence order
`#E_0(F_{2^131}) = 4r` against the published `r`; the Koblitz-13 axis
(`W(2,0) = x`, `W(3,0) = x^4 + x^3 + 1`, `W(4,0) = x^6 + x^2`), zero set,
(3.4) on large triples, (3.6) and (3.7); `Omega` support on both columns
of Koblitz-13; end-to-end sphere solves on Koblitz-13 (with its negative
control) and on `F_4099`; and two nonzero and two zero `Omega` values on
ECC2K-130 at 131 bits. [pcc:unverified]

## 3. Population and arms

**Koblitz panel (positive instances).** Fixed curves of the ECC2K family;
randomness in `P` and `k`.

| label | curve | `#E` | odd blocks | sphere path | replicates |
|---|---|---:|---|---|---:|
| `a=0, m=13` | `y^2 + xy = x^3 + 1` over `GF(2^13)` | 8012 | 2003 (prime) | yes, `B = 17` | 6 |
| `a=1, m=17` | `y^2 + xy = x^3 + x^2 + 1` over `GF(2^17)` | 131174 | 65587 (prime) | yes, `B = 17`, `k_0 = 2` expected | 4 |
| `a=0, m=17` | `y^2 + xy = x^3 + 1` over `GF(2^17)` | 130972 | 137, 239 | no: both below the scan 680, enumerated and CRT-combined | 4 |
| `a=0, m=19` | `y^2 + xy = x^3 + 1` over `GF(2^19)` | 523492 | 130873 (prime) | yes, `B = 65` | 2 |

Per replicate: random `x` until it lifts to a point `P` whose image under
the 2-part cofactor is not `O` (sign of `y` random); random `k` in `[1,
#E)`, `Q = [k]P`, resampled (at most 20 times, count recorded) when a
sphere block's pair has `Q_j = O` or when the normalisation of Section 3
is undefined for it (a relation `[a]P_j + [b]Q_j = O` with `max(|a|,|b|)
<= 5`, which the paper removes by column shifts and the instrument
excludes instead). Expected answers, held by the generator and compared
only after the solve: the odd-part order of `P` and `k` modulo it.

**Prime-field cross-check.** Bit sizes 12 and 14, 2 replicates each:
random prime `p`, random short-Weierstrass curve resampled until the odd
part of `#E` prime to `p` is prime and above the scan, random `P`, random
`k`. Same rules as the Koblitz panel.

**Absence instance.** One curve `y^2 = x^3 + c x` over `p = 2 l^2 + 2 l
+ 1` with `l` the smallest prime at or above 3001 such that `p` is prime
and `l` exceeds the scan `8aB` of `p`; Frobenius `(l+1) + l i` in `Z[i]`
gives `#E = 2 l^2` and full rational `l`-torsion. `P, Q` independent of
order `l`: expected order `l`, expected **absence**. A positive companion
`Q' = [k]P` on the same block is solved as well. (The odd blocks of the
ECC2K family are cyclic, so absence cannot occur there; this is the one
characteristic-`p` instance with no other substitute.) [pcc:unverified]

**ECC2K-130 spot checks.** 2 planted logarithms, 8 weights each, as in
Section 2.

**Negative control.** Each panel and cross-check instance is solved a
second time with the logarithm table's support shifted by one
(`lookup(i) = Omega(i+1)`, points unshifted). The sphere search must then
find nothing or extract witnesses that fail the point check. [pcc:unverified]

**Positive control.** The exact expected answer from the generator and the
group check on every witness; the companion solve on the absence curve.

**A/A.** The computation is deterministic; a replay of one instance from
the manifest must reproduce its JSON line except the `wall_s` fields. A
plumbing check, not a noise estimate.

**Variable ledger.** Instrument: one commit, `cargo build --release`,
`rustc 1.97.0`, rayon default threads (4) on one host; the thread count
changes only the schedule of a table fill, never a value. Inputs derived
from the manifest; the arm (real / control) is not part of any seed. No
timing claim is made, so host, order and layout are recorded, not
controlled. Analyst masking is not applicable: every outcome is an exact
match against a generator-held answer.

**Pilot.** One Koblitz-13 instance and one ECC2K-130 spot check were run
once before this freeze to time the instrument (scratch, not evidence,
selected nothing: the panel above was fixed from the exact group orders).
Its results are not part of the data; the frozen run regenerates them from
the same seeds.

## 4. Seeds

`seeds.json`: master seed (32 bytes hex), derivation
`blake3::derive_key("isogeny-labs/zhang-stage-a/v1", master || label)`,
labels `koblitz|a=<a>|m=<m>|rep=<r>`, `fp|bits=<b>|rep=<r>`,
`absence|idx=<i>`, `ecc2k130|idx=<i>`; first 8 bytes little endian into
`rand::rngs::SmallRng` (rand 0.8). Every random choice of an instance is
drawn from that one stream in the order the runner makes them, so an
instance is a pure function of the manifest and the commit. No wall-clock,
PID or host entropy anywhere.

## 5. Preregistered predictions and decision rule

- **P1 (support).** On every sphere block of every instance,
  exhaustively: `Omega((i,0)) != 0 <=> r | i` for `0 <= i <= 2r`, and
  `Omega((i,-1)) != 0 <=> i = k mod r` for `0 <= i < r` (absence: never).
  On ECC2K-130: the eight planted weights have the expected support.
  Prediction: zero violations everywhere. One violation falsifies
  Proposition 3.2 as implemented.
- **P2 (search).** Every Koblitz and cross-check instance: the odd-part
  order and `k mod order` recovered, `bad_witnesses` empty; the `a=0,
  m=17` instances through the enumerated path and CRT. Absence instance:
  order `l`, logarithm absent, companion recovered. Prediction: all. One
  miss falsifies the search layer as implemented.
- **P3 (cost record).** `omega_evals`, `queries`, `k0`, `recursive_evals`
  and wall times recorded; no prediction.
- **Control.** Every negative control must fail (logarithm not equal to
  the expected one, or `bad_witnesses` non-empty). A control that passes
  voids the run.

Outcome words: **confirmed** (P1 and P2 hold on every instance and every
control fails), **falsified** (any P1 violation or P2 miss with controls
behaving), **void** (any control passes, or a run error). Excluded
instances are listed with their reason and not replaced.

What a confirmation does and does not license: that the weights of
Section 3 and the search of Section 4 behave as the paper says on these
instances, in characteristic 2 on the ECC2K-130 curve shape and field
polynomial, when the sums are computed exactly. Nothing about the fast
evaluator, the `L[1/2]` bound, the hidden `D*`, or any practical cost; in
particular nothing about ECC2K-130's security, which rests on the search,
not on the weights. A falsification would be a counterexample to the
paper's search layer as read here, to be checked against the paper's text
before being reported as such.

## 6. Replay

```
cd suite
cargo run --release --example zhang_stage_a -- \
  --koblitz 0:13:6,1:17:4,0:17:4,0:19:2 --fp 12:2,14:2 --absence 1 --ecc2k130-spots 2 \
  --seed-hex <master from seeds.json> --commit <head> \
  --out ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-a/results.jsonl
python3 -I ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-a/analyze.py \
  ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-a/results.jsonl
```

Scope: public challenge curve parameters and synthetic toy instances
only; the planted ECC2K-130 logarithms are the instrument's own, and the
published challenge target is never used.
