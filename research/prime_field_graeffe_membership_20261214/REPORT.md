# Graeffe membership identity for Kummer / Dickson tower factor bases — exact numeric test cost and symbolic degree growth

Study `prime_field_graeffe_membership_20261214` (cost question of `LEAD-ICP-shared-coefficient-membership`).
Protocol: [PROTOCOL.md](PROTOCOL.md) (frozen 2026-12-14, amendments A1-A7 at its end). Seeds: [SEEDS.json](SEEDS.json).
Branch `research/prime-graeffe-membership-20261214`, PR [#2884](https://github.com/isogeny-labs/cryptanalysis/pull/2884),
Conductor `T-788`. Every number in this report is an unverified assertion tagged `[pcc:unverified]`;
no `PCC-*` id is minted (this lead builds no coordinate-input evaluator, so it is entitled to none).

## Decision

**negative-for-this-protocol** `[pcc:unverified]`.

The *identity* half of the hypothesis holds exactly and the *symbolic* half holds, but the *cost* half does not:

- P1 holds `[pcc:unverified]`: arms A (`graeffe`), B (`qring`) and C (`rootfind`) agree on every squarefree input
  (0 disagreements in 7056 samples over 84 cells); falsifier F1 did not fire.
- P2 holds `[pcc:unverified]`: on `sat_repeated` the Graeffe test and root-finding accept while the quotient-ring
  tower rejects, 1008 of 1008 samples — the quotient-ring test is strictly stronger, as registered.
- P3 fails `[pcc:unverified]`: the Graeffe count is affine in `t` with the exact closed form
  `t(m+1)^2 + m(m+1)/2` (all 84 cells), but the fitted `m`-exponent of its per-step slope is 1.585 (Kummer) and
  1.643 (Dickson), outside the registered `[1.8, 2.2]` (falsifier F2 fired); `mul_graeffe < mul_qring` in only 6 of
  84 cells (the `m = 8` cells with `t >= 4`), never for Dickson; the median per-cell `mul_qring / mul_graeffe` is 0.706.
- P4 fails `[pcc:unverified]`: root-finding costs more than 5x the Graeffe arm in 75 of 84 cells; the smallest ratio
  is 2.76 (`m in {2, 3}`, `t in {6, 8}`).
- P5 holds `[pcc:unverified]`: the Graeffe tower's total degree is `2^k` at every completed level for every
  `m in {2,3,4,5}` and both towers; the quotient-ring tower's is `max(0, 2^k - (m - 1))` (for `m = 2` exactly
  `2^k - 1`, as registered). Both double per level, so the symbolic system shares the quotient-ring tower's degree
  growth: there is no solver-cost gain (H2 holds; falsifier F3 did not fire).

So the cost question of the atlas lead closes as: **the Graeffe test is an exact membership test of the same
`O(t m^2)` shape and the same symbolic degree growth as the adjacent lead's quotient-ring tower
([#2794](https://github.com/isogeny-labs/cryptanalysis/pull/2794)), it is strictly weaker (it accepts repeated
roots inside `V`), and at every registered size it costs *more* `F_p` multiplications than the quotient-ring
tower except at `m = 8` with `t >= 4`, where it is at most 8 % cheaper** `[pcc:unverified]`. The adjacent lead's
quotient-ring test remains the better native membership test at these sizes. No end-to-end, pipeline, sub-rho or
NIST-size claim is made or implied; the membership test is one inner step of relation collection.

## What was measured

Instances (public synthetic toy fixtures, reused verbatim from the adjacent lead) `[pcc:unverified]`:
K1 Kummer `p = 12289`, `y^2 = x^3 + 3x + 9`, order 12143; D1 Dickson `p = 8191`, `y^2 = x^3 + 3x + 2`, order 8219;
K3 hold-out Kummer `p = 40961`, derived by the binary after the freeze as `b = 39`, order 40699, generator `(0, 7532)`.

Panel `[pcc:unverified]`: `m in {2,3,4,5,6,8}`, `t in {1,2,3,4,6,8}`, 28 registered cells per instance (84 in all),
five input classes per cell (24 + 24 + 12 + 12 + 12 = 84 samples), 7056 samples. Every arm runs on byte-identical
inputs in the same process with the same counted field type; counts are dense (amendment A1): a product with a zero
coefficient is charged like any other, so each arm's count is a function of `(p, m, t)` and the algorithm path only.

Arms `[pcc:unverified]`: A `graeffe` — `t` full-convolution Graeffe steps (`(-1)^m C(x)C(-x)`, odd coefficients
asserted zero), the Taylor shift `x -> x + 2` after each step in the Dickson case, then comparison with the
cold-recomputed `(x - c_top)^m`; A' `graeffe_sym` — the same decision from the symmetric recurrence (supplementary,
amendment A2); B `qring` — the adjacent lead's quotient-ring tower `R^(k+1) = (R^(k))^2 (-2) mod C`; C `rootfind` —
Cantor-Zassenhaus splitting plus the per-root tower. Reference: matched same-target negation-map Pollard rho in the
same binary (context anchor only).

## Cost: why the Graeffe arm is dearer here

With dense counting the closed forms are exact `[pcc:unverified]`: per Graeffe step `(m+1)^2` multiplications
(the full convolution of two length-`m+1` coefficient vectors) plus `m(m+1)/2` for the Taylor shift in the Dickson
case, plus the cold target `m(m+1)/2` once per call; per quotient-ring step `(3m^2 - m)/2` (square of a degree-`<m`
residue by symmetry, `m(m+1)/2`, then reduction `(m-1) m`). The Graeffe step is cheaper than the quotient-ring step
only once `(m+1)^2 < (3m^2 - m)/2`, i.e. `m >= 6`, and the cold target must be amortised over enough steps; on the
registered panel that leaves the three `m = 8` cells with `t in {4, 6, 8}` per Kummer instance (ratios 1.02, 1.06,
1.08) and none for Dickson `[pcc:unverified]`. The registered `m`-exponent proxy fails because the per-step slope is
`(m+1)^2`, whose log-log slope against `m` is `2m/(m+1)`, between 4/3 and 16/9 on `m in {2, ..., 8}`; the
`O(t m^2)` shape is right asymptotically, its registered operationalisation on the toy range is not met `[pcc:unverified]`.

The supplementary symmetric form A' costs `(m + 1) + floor(m^2/4)` per step — about half a full convolution — and is
cheaper than the quotient-ring tower in 65 of 84 cells `[pcc:unverified]`. That is a property of a form the protocol
did not register; it is reported so the next protocol can register it, not as a claim of this one.

Root-finding costs between 2.76 and 22 times the Graeffe arm; the ratio shrinks as `t` grows because the Graeffe count
grows with `t` while `x^p mod C` does not `[pcc:unverified]`.

## Symbolic growth and msolve

Both towers were expanded exactly over `F_p[e_0, ..., e_{m-1}]` to level 6, except two Graeffe-Dickson levels abandoned
at the 120 s wall limit from inside the expansion: `m = 4` level 6 (120.0 s) and `m = 5` level 6 (120.1 s); the `m = 5`
level 5 sits on the boundary (it was the abandoned level, at 123.0 s / 120.0 s / 120.0 s, in the three earlier runs)
`[pcc:unverified]`. Every completed level, in every run, obeys the two degree laws below. Total degree: Graeffe `2^k`
at every completed level; quotient-ring `max(0, 2^k - (m - 1))`, so the doubling per level is shared and no solver-cost
gain over #2794 follows from the Graeffe presentation. In the secondary msolve stage (msolve 0.9.4, 24 systems) every
system solved to a zero-dimensional ideal within 34 ms; the Graeffe systems of input degree `2^t` are already
Groebner bases (no F4 round), the quotient-ring systems of input degree `2^t - 1` needed F4 degrees 3, 4, 7, 8 and 16
on the cells where a round was needed `[pcc:unverified]`.

## Controls

A/A replay of cell `(K1, m=4, t=4)`: 2 replays of 96 records, bitwise identical `[pcc:unverified]`. Ordering null:
96 root-order permutations, 0 polynomial mismatches, 0 counter-or-verdict mismatches `[pcc:unverified]`. Arm defects
(asserted-zero odd Graeffe coefficients that were nonzero): 0 `[pcc:unverified]`. `sat_perturbed` samples landing on
another member of `V^m`: 0 `[pcc:unverified]`. Replay check (the panel and the rho reference re-run from the frozen
streams after the published run, timings removed): 7056 of 7056 panel rows identical, 0 rho rows differing, 84 cells
(`data/replay-check.json`) `[pcc:unverified]`. Matched same-target negation-map Pollard rho, context anchor only: median
669 / 542 / 1591 group operations per solved DLP on K1 / D1 / K3 (119814 / 84472 / 415872 `F_p` multiplications),
all 96 targets solved; no ratio with it is a speedup claim `[pcc:unverified]`.

## Finisher re-verification (2026-12-17)

Before the PR left draft, the finishing session re-checked the published evidence without re-running the
frozen panel, so amendment A7's run record is unchanged:

- `cargo test --release`: 60 tests pass (59 unit tests plus the independent replay below) and `cargo clippy
  --all-targets -- -D warnings` is clean (rustc 1.100.1, one thread pinned to CPU 25) `[pcc:unverified]`.
- Independent replay (`tests/independent_replay.rs`, zero dependencies, no shared code with the crate's
  polynomial arithmetic): the Graeffe test re-implemented from its definition (even part of `(-1)^m C(x) C(-x)`,
  binomial Taylor shift, comparison with `(x - c_top)^m`) reproduces arm A's, arm A''s and arm C's verdict on
  7056 of 7056 published rows and arm B's on every row outside `sat_repeated`; for 5040 rows with a root list
  the verdict through `M_t(r) = c_top` is the same; the recorded multiplication counts of A, A' and B equal
  the closed forms on all 7056 rows `[pcc:unverified]`. The test reads `data/rows.jsonl` (hydrated from the
  store) and skips when that file is absent unless `GRAEFE_REQUIRE_DATA=1`.
- `lake build` from scratch (`leanprover/lean4:v4.35.0`, core only): 0 errors, 0 `sorryAx`, the same 19
  theorems on `[propext, Classical.choice, Quot.sound]` as `lean/axiom-audit.txt`; 21 linter warnings
  (deprecated `if_pos` / `if_neg`, unused `simp` arguments); peak resident set 2.8 GiB `[pcc:unverified]`.
- Every headline number of this report was recomputed from `data/rows.jsonl` and `results-summary.json` alone
  (cells, samples, class pattern, the 6 / 65 / 75 cell counts, the upper-median ratio 0.706, the fitted
  exponents, the rho medians, both degree laws, the 24 msolve systems) `[pcc:unverified]`.
- Raw bytes are in `isogeny-labs/artifacts`, study `20261216-prime-field-graeffe-membership` (PR
  `isogeny-labs/artifacts#8`); `tools/artifacts/artifacts.py verify --remote` reports 4 entries, 0 problems
  `[pcc:unverified]`.

## Lean (core Lean 4, `leanprover/lean4:v4.35.0`, no Mathlib)

`lean/GraeffeMembership.lean` builds with `lake build`; `lean/axiom-audit.txt` is the `#print axioms` receipt: 19
theorems, all `[propext, Classical.choice, Quot.sound]`, 0 `sorry` `[pcc:unverified]`. Core Lean has no `Ring`/`Field`
hierarchy and no polynomial type, so the file builds a `Lean.Grind.CommRing` instance on coefficient sequences
(`Nat -> α` with the Cauchy product defined by head/tail recursion: the ring of formal power series, which contains the
polynomials; the additive structure is pointwise, so no normalisation of leading zeros is needed).

| result | Lean declaration | status |
|:--|:--|:--|
| even/odd decomposition `p = E(X^2) + X O(X^2)`, unique | `decomposition`, `even_eq_of_decomposition`, `odd_eq_of_decomposition` | proved `[pcc:unverified]` |
| composition with `X^2` is multiplicative | `subsq_mul` | proved `[pcc:unverified]` |
| defining identity `G m p (X^2) = (-1)^m p(X) p(-X)` and uniqueness (so arm A computes `G m p`) | `graeffe_defining`, `graeffe_unique` | proved `[pcc:unverified]` |
| step lemma `G (m+1) (p (X - r)) = G m p (X - r^2)` | `graeffe_step` | proved `[pcc:unverified]` |
| `G^t (prod (X - rho_i)) = prod (X - rho_i^(2^t))` for every commutative ring, by induction on `t` | `graeffe_iterate_prodRoots` | proved `[pcc:unverified]` |
| `G^t (prod (X - rho_i)) = (X - c)^m <-> forall i, rho_i^(2^t) = c` over a field | `graeffe_membership_iff` (`FieldLike`: `1 != 0`, nonzero elements are units) | proved `[pcc:unverified]` |
| evaluation is multiplicative; a product of linear factors vanishes at each root | `horner_cmul`, `evalP_prodRoots_eq_zero_of_mem` | proved `[pcc:unverified]` |
| repeated-root discriminator (Graeffe accepts `(x - r)^2` with `r^2 = c`; quotient ring rejects when `2r != 0`) | `graeffe_accepts_repeated_root`, `qring_repeated_residue`, `qring_rejects_repeated_root` | proved at `m = 2, t = 1` `[pcc:unverified]` |
| degree doubling at `m = 2`; Dickson shift at `m = 2` | `graeffe2_weight_doubles`, `dickson2_shift_identity` | proved `[pcc:unverified]` |

Honest bookkeeping and gaps `[pcc:unverified]`:
- *Multiplicity is handled, not assumed away*: the iteration theorem and the equivalence hold for roots listed with
  multiplicity; no squarefreeness hypothesis is needed, which is exactly why the Graeffe test accepts repeated roots
  inside `V` (P2).
- *Field-degree bookkeeping*: sections 1-5 are identities in an arbitrary commutative ring, so they hold over `F_p` and
  over every splitting field; the equivalence needs a field. That `F_p` is a field and that `F_p` embeds into the
  splitting field (so an equality of polynomials over `F_p` may be checked after extending scalars) is ordinary
  mathematics and is **not** formalised: core Lean has neither `ZMod` nor field extensions. `FieldLike` is the exact
  hypotheses used and nothing more.
- *Dickson iteration*: the Dickson step (Taylor shift by `+2` after the squaring step, roots `r -> r^2 - 2`) is
  implemented, measured, and proved at `m = 2` (`dickson2_shift_identity`); its general iteration is **not**
  formalised, because composition of a polynomial with `x + 2` needs the binomial theorem, which core Lean lacks.
- The first version of this file held fixed-degree coefficient identities for `m = 2, 3, 4`; the general theorems
  subsume them, and the `m = 3` ones had failed to compile (`sorryAx`), so only the `m = 2` statements are kept.

## Limitations and claim limits

Toy primes and degrees only (`p <= 40961`, `m <= 8`, `t <= 8`); wall times are exploratory and not used by any
prediction `[pcc:unverified]`. The counts are dense counts of the written algorithms; an implementation that skips
zero coefficients would spend less on planted inputs, and amendment A1 explains why that is not counted. The cold
`(x - c_top)^m` target is charged to A in every call as the protocol requires; caching it would change the `t = 1, 2`
cells and nothing in the decision. The single-target decomposition `C_cold` is not instantiated: only `C_witness` is
measured and every other term is `null` (unknown), never zero, in `results-summary.json` `[pcc:unverified]`.

## Reproduction

```
cd research/prime_field_graeffe_membership_20261214/native/graeffe-membership && cargo test --release && cargo clippy --all-targets -- -D warnings
cd ../.. && GRAEFE_PIN_CPU=21 taskset -c 21 ./native/graeffe-membership/target/release/graeffe-membership all --out data --max-level 6
# independent replay of the published rows (needs data/rows.jsonl hydrated from the store):
GRAEFE_REQUIRE_DATA=1 cargo test --release --test independent_replay
GRAEFE_PIN_CPU=21 taskset -c 21 ./native/graeffe-membership/target/release/graeffe-membership replay-check --out data
cd lean && lake build
```

Environment of the published run `[pcc:unverified]`: host `wrx90`, one thread pinned to CPU 21, 4 GiB address-space
cap, rustc 1.100.1 (called from the toolchain directory because the `rustup` proxy was missing from `~/.cargo/bin`
during the first session), msolve 0.9.4-2 at `/usr/bin/msolve`, Lean 4.35.0. Source hashes of every `src/` file of the published run are in
`results-summary.json` under `study.source_sha256` (the `src/` files are byte-identical to the published run;
`tests/independent_replay.rs` was added afterwards and changes no count). Run record: amendment A7 (four full runs, identical verdicts,
counters, degrees and monomial counts). Raw bytes: `isogeny-labs/artifacts` study
`20261216-prime-field-graeffe-membership` (PR `isogeny-labs/artifacts#8`), hydrate with
`ARTIFACTS_REMOTE=file://<store clone>/store python3 tools/artifacts/artifacts.py pull research/prime_field_graeffe_membership_20261214`.

## Tables

Generated by the binary (`data/tables.md`, `src/tables.rs`) from the same in-memory results as `results-summary.json`.

<!-- generated by `graeffe-membership all` (src/tables.rs); every number below is [pcc:unverified] -->

Median = `v[n/2]` of the sorted per-sample counts in the cell (the crate's convention).

### Instances (public synthetic toy fixtures) [pcc:unverified]

| id | tower | p | a | b | order n | generator (x, y) | derived after freeze |
|:--|:--|--:|--:|--:|--:|:--|:--|
| K1 | kummer | 12289 | 3 | 9 | 12143 | (0, 12286) | false |
| D1 | dickson | 8191 | 3 | 2 | 8219 | (0, 128) | false |
| K3 | kummer | 40961 | 3 | 39 | 40699 | (0, 7532) | true |

### Panel: median `F_p` multiplications per membership call, every registered cell [pcc:unverified]

| instance | tower | m | t | c_top | \|V\| | samples | A graeffe | A' graeffe_sym | B qring | C rootfind | B/A | C/A | A = closed form | B = closed form |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--:|:--:|
| K1 | kummer | 2 | 1 | 1 | 2 | 84 | 12 | 7 | 5 | 193 | 0.42 | 16.1 | yes | yes |
| K1 | kummer | 2 | 2 | 1 | 4 | 84 | 21 | 11 | 10 | 195 | 0.48 | 9.3 | yes | yes |
| K1 | kummer | 3 | 2 | 1 | 4 | 84 | 38 | 18 | 24 | 558 | 0.63 | 14.7 | yes | yes |
| K1 | kummer | 4 | 2 | 1 | 4 | 84 | 60 | 28 | 44 | 1065 | 0.73 | 17.8 | yes | yes |
| K1 | kummer | 2 | 3 | 10259 | 8 | 84 | 30 | 15 | 15 | 197 | 0.50 | 6.6 | yes | yes |
| K1 | kummer | 3 | 3 | 10259 | 8 | 84 | 54 | 24 | 36 | 534 | 0.67 | 9.9 | yes | yes |
| K1 | kummer | 4 | 3 | 10259 | 8 | 84 | 85 | 37 | 66 | 1097 | 0.78 | 12.9 | yes | yes |
| K1 | kummer | 5 | 3 | 10259 | 8 | 84 | 123 | 51 | 105 | 1715 | 0.85 | 13.9 | yes | yes |
| K1 | kummer | 6 | 3 | 10259 | 8 | 84 | 168 | 69 | 153 | 2569 | 0.91 | 15.3 | yes | yes |
| K1 | kummer | 8 | 3 | 10259 | 8 | 84 | 279 | 111 | 276 | 4688 | 0.99 | 16.8 | yes | yes |
| K1 | kummer | 2 | 4 | 4085 | 16 | 84 | 39 | 19 | 20 | 199 | 0.51 | 5.1 | yes | yes |
| K1 | kummer | 3 | 4 | 4085 | 16 | 84 | 70 | 30 | 48 | 558 | 0.69 | 8.0 | yes | yes |
| K1 | kummer | 4 | 4 | 4085 | 16 | 84 | 110 | 46 | 88 | 1077 | 0.80 | 9.8 | yes | yes |
| K1 | kummer | 5 | 4 | 4085 | 16 | 84 | 159 | 63 | 140 | 1741 | 0.88 | 10.9 | yes | yes |
| K1 | kummer | 6 | 4 | 4085 | 16 | 84 | 217 | 85 | 204 | 2581 | 0.94 | 11.9 | yes | yes |
| K1 | kummer | 8 | 4 | 4085 | 16 | 84 | 360 | 136 | 368 | 4756 | 1.02 | 13.2 | yes | yes |
| K1 | kummer | 2 | 6 | 5683 | 64 | 84 | 57 | 27 | 30 | 203 | 0.53 | 3.6 | yes | yes |
| K1 | kummer | 3 | 6 | 5683 | 64 | 84 | 102 | 42 | 72 | 566 | 0.71 | 5.5 | yes | yes |
| K1 | kummer | 4 | 6 | 5683 | 64 | 84 | 160 | 64 | 132 | 1094 | 0.82 | 6.8 | yes | yes |
| K1 | kummer | 5 | 6 | 5683 | 64 | 84 | 231 | 87 | 210 | 1690 | 0.91 | 7.3 | yes | yes |
| K1 | kummer | 6 | 6 | 5683 | 64 | 84 | 315 | 117 | 306 | 2562 | 0.97 | 8.1 | yes | yes |
| K1 | kummer | 8 | 6 | 5683 | 64 | 84 | 522 | 186 | 552 | 4725 | 1.06 | 9.1 | yes | yes |
| K1 | kummer | 2 | 8 | 9187 | 256 | 84 | 75 | 35 | 40 | 207 | 0.53 | 2.8 | yes | yes |
| K1 | kummer | 3 | 8 | 9187 | 256 | 84 | 134 | 54 | 96 | 549 | 0.72 | 4.1 | yes | yes |
| K1 | kummer | 4 | 8 | 9187 | 256 | 84 | 210 | 82 | 176 | 1095 | 0.84 | 5.2 | yes | yes |
| K1 | kummer | 5 | 8 | 9187 | 256 | 84 | 303 | 111 | 280 | 1759 | 0.92 | 5.8 | yes | yes |
| K1 | kummer | 6 | 8 | 9187 | 256 | 84 | 413 | 149 | 408 | 2591 | 0.99 | 6.3 | yes | yes |
| K1 | kummer | 8 | 8 | 9187 | 256 | 84 | 684 | 236 | 736 | 4754 | 1.08 | 7.0 | yes | yes |
| D1 | dickson | 2 | 1 | 2 | 2 | 84 | 15 | 10 | 5 | 301 | 0.33 | 20.1 | yes | yes |
| D1 | dickson | 2 | 2 | 0 | 4 | 84 | 27 | 17 | 10 | 303 | 0.37 | 11.2 | yes | yes |
| D1 | dickson | 3 | 2 | 0 | 4 | 84 | 50 | 30 | 24 | 883 | 0.48 | 17.7 | yes | yes |
| D1 | dickson | 4 | 2 | 0 | 4 | 84 | 80 | 48 | 44 | 1774 | 0.55 | 22.2 | yes | yes |
| D1 | dickson | 2 | 3 | 770 | 8 | 84 | 39 | 24 | 15 | 305 | 0.38 | 7.8 | yes | yes |
| D1 | dickson | 3 | 3 | 770 | 8 | 84 | 72 | 42 | 36 | 888 | 0.50 | 12.3 | yes | yes |
| D1 | dickson | 4 | 3 | 770 | 8 | 84 | 115 | 67 | 66 | 1802 | 0.57 | 15.7 | yes | yes |
| D1 | dickson | 5 | 3 | 770 | 8 | 84 | 168 | 96 | 105 | 2990 | 0.62 | 17.8 | yes | yes |
| D1 | dickson | 6 | 3 | 770 | 8 | 84 | 231 | 132 | 153 | 4262 | 0.66 | 18.5 | yes | yes |
| D1 | dickson | 8 | 3 | 770 | 8 | 84 | 387 | 219 | 276 | 7931 | 0.71 | 20.5 | yes | yes |
| D1 | dickson | 2 | 4 | 5819 | 16 | 84 | 51 | 31 | 20 | 307 | 0.39 | 6.0 | yes | yes |
| D1 | dickson | 3 | 4 | 5819 | 16 | 84 | 94 | 54 | 48 | 891 | 0.51 | 9.5 | yes | yes |
| D1 | dickson | 4 | 4 | 5819 | 16 | 84 | 150 | 86 | 88 | 1774 | 0.59 | 11.8 | yes | yes |
| D1 | dickson | 5 | 4 | 5819 | 16 | 84 | 219 | 123 | 140 | 2892 | 0.64 | 13.2 | yes | yes |
| D1 | dickson | 6 | 4 | 5819 | 16 | 84 | 301 | 169 | 204 | 4238 | 0.68 | 14.1 | yes | yes |
| D1 | dickson | 8 | 4 | 5819 | 16 | 84 | 504 | 280 | 368 | 7764 | 0.73 | 15.4 | yes | yes |
| D1 | dickson | 2 | 6 | 3470 | 64 | 84 | 75 | 45 | 30 | 311 | 0.40 | 4.1 | yes | yes |
| D1 | dickson | 3 | 6 | 3470 | 64 | 84 | 138 | 78 | 72 | 897 | 0.52 | 6.5 | yes | yes |
| D1 | dickson | 4 | 6 | 3470 | 64 | 84 | 220 | 124 | 132 | 1778 | 0.60 | 8.1 | yes | yes |
| D1 | dickson | 5 | 6 | 3470 | 64 | 84 | 321 | 177 | 210 | 2883 | 0.65 | 9.0 | yes | yes |
| D1 | dickson | 6 | 6 | 3470 | 64 | 84 | 441 | 243 | 306 | 4339 | 0.69 | 9.8 | yes | yes |
| D1 | dickson | 8 | 6 | 3470 | 64 | 84 | 738 | 402 | 552 | 7825 | 0.75 | 10.6 | yes | yes |
| D1 | dickson | 2 | 8 | 1624 | 256 | 84 | 99 | 59 | 40 | 315 | 0.40 | 3.2 | yes | yes |
| D1 | dickson | 3 | 8 | 1624 | 256 | 84 | 182 | 102 | 96 | 903 | 0.53 | 5.0 | yes | yes |
| D1 | dickson | 4 | 8 | 1624 | 256 | 84 | 290 | 162 | 176 | 1639 | 0.61 | 5.7 | yes | yes |
| D1 | dickson | 5 | 8 | 1624 | 256 | 84 | 423 | 231 | 280 | 2874 | 0.66 | 6.8 | yes | yes |
| D1 | dickson | 6 | 8 | 1624 | 256 | 84 | 581 | 317 | 408 | 4336 | 0.70 | 7.5 | yes | yes |
| D1 | dickson | 8 | 8 | 1624 | 256 | 84 | 972 | 524 | 736 | 7796 | 0.76 | 8.0 | yes | yes |
| K3 | kummer | 2 | 1 | 1 | 2 | 84 | 12 | 7 | 5 | 216 | 0.42 | 18.0 | yes | yes |
| K3 | kummer | 2 | 2 | 1296 | 4 | 84 | 21 | 11 | 10 | 218 | 0.48 | 10.4 | yes | yes |
| K3 | kummer | 3 | 2 | 1296 | 4 | 84 | 38 | 18 | 24 | 625 | 0.63 | 16.4 | yes | yes |
| K3 | kummer | 4 | 2 | 1296 | 4 | 84 | 60 | 28 | 44 | 1229 | 0.73 | 20.5 | yes | yes |
| K3 | kummer | 2 | 3 | 14199 | 8 | 84 | 30 | 15 | 15 | 220 | 0.50 | 7.3 | yes | yes |
| K3 | kummer | 3 | 3 | 14199 | 8 | 84 | 54 | 24 | 36 | 677 | 0.67 | 12.5 | yes | yes |
| K3 | kummer | 4 | 3 | 14199 | 8 | 84 | 85 | 37 | 66 | 1206 | 0.78 | 14.2 | yes | yes |
| K3 | kummer | 5 | 3 | 14199 | 8 | 84 | 123 | 51 | 105 | 1977 | 0.85 | 16.1 | yes | yes |
| K3 | kummer | 6 | 3 | 14199 | 8 | 84 | 168 | 69 | 153 | 2873 | 0.91 | 17.1 | yes | yes |
| K3 | kummer | 8 | 3 | 14199 | 8 | 84 | 279 | 111 | 276 | 5216 | 0.99 | 18.7 | yes | yes |
| K3 | kummer | 2 | 4 | 21379 | 16 | 84 | 39 | 19 | 20 | 222 | 0.51 | 5.7 | yes | yes |
| K3 | kummer | 3 | 4 | 21379 | 16 | 84 | 70 | 30 | 48 | 625 | 0.69 | 8.9 | yes | yes |
| K3 | kummer | 4 | 4 | 21379 | 16 | 84 | 110 | 46 | 88 | 1175 | 0.80 | 10.7 | yes | yes |
| K3 | kummer | 5 | 4 | 21379 | 16 | 84 | 159 | 63 | 140 | 1984 | 0.88 | 12.5 | yes | yes |
| K3 | kummer | 6 | 4 | 21379 | 16 | 84 | 217 | 85 | 204 | 2893 | 0.94 | 13.3 | yes | yes |
| K3 | kummer | 8 | 4 | 21379 | 16 | 84 | 360 | 136 | 368 | 5276 | 1.02 | 14.7 | yes | yes |
| K3 | kummer | 2 | 6 | 22016 | 64 | 84 | 57 | 27 | 30 | 226 | 0.53 | 4.0 | yes | yes |
| K3 | kummer | 3 | 6 | 22016 | 64 | 84 | 102 | 42 | 72 | 677 | 0.71 | 6.6 | yes | yes |
| K3 | kummer | 4 | 6 | 22016 | 64 | 84 | 160 | 64 | 132 | 1239 | 0.82 | 7.7 | yes | yes |
| K3 | kummer | 5 | 6 | 22016 | 64 | 84 | 231 | 87 | 210 | 2001 | 0.91 | 8.7 | yes | yes |
| K3 | kummer | 6 | 6 | 22016 | 64 | 84 | 315 | 117 | 306 | 2877 | 0.97 | 9.1 | yes | yes |
| K3 | kummer | 8 | 6 | 22016 | 64 | 84 | 522 | 186 | 552 | 5283 | 1.06 | 10.1 | yes | yes |
| K3 | kummer | 2 | 8 | 9624 | 256 | 84 | 75 | 35 | 40 | 230 | 0.53 | 3.1 | yes | yes |
| K3 | kummer | 3 | 8 | 9624 | 256 | 84 | 134 | 54 | 96 | 629 | 0.72 | 4.7 | yes | yes |
| K3 | kummer | 4 | 8 | 9624 | 256 | 84 | 210 | 82 | 176 | 1226 | 0.84 | 5.8 | yes | yes |
| K3 | kummer | 5 | 8 | 9624 | 256 | 84 | 303 | 111 | 280 | 1984 | 0.92 | 6.5 | yes | yes |
| K3 | kummer | 6 | 8 | 9624 | 256 | 84 | 413 | 149 | 408 | 2941 | 0.99 | 7.1 | yes | yes |
| K3 | kummer | 8 | 8 | 9624 | 256 | 84 | 684 | 236 | 736 | 5239 | 1.08 | 7.7 | yes | yes |

### Verdict pattern per input class (accepts / samples, all 84 cells pooled) [pcc:unverified]

| class | n | A graeffe | A' graeffe_sym | B qring | C rootfind | registered pattern |
|:--|--:|--:|--:|--:|--:|:--|
| `sat_squarefree` | 2016 | 2016 | 2016 | 2016 | 2016 | all three arms accept (holds) |
| `unsat_one_violator` | 2016 | 0 | 0 | 0 | 0 | all three arms reject (holds) |
| `unsat_generic` | 1008 | 0 | 0 | 0 | 0 | all three arms reject (holds) |
| `sat_repeated` | 1008 | 1008 | 1008 | 0 | 1008 | A and C accept, B rejects (holds) |
| `sat_perturbed` | 1008 | 0 | 0 | 0 | 0 | all three arms reject (holds) |

### Controls [pcc:unverified]

- A/A replay of cell `K1 m=4 t=4 sat_squarefree`: 2 replays x 96 records, bitwise identical: **true**.
- Ordering null: 96 root-order permutations checked, 0 polynomial mismatches, 0 counter-or-verdict mismatches.
- Arm defects (asserted-zero odd Graeffe coefficients that were nonzero): 0.
- `sat_perturbed` samples that accidentally landed on another member of `V^m`: 0.

### Matched same-target negation-map Pollard rho reference (context anchor only; no ratio with it is a speedup claim) [pcc:unverified]

| instance | order n | targets | solved and verified | median group ops / DLP | median `F_p` muls / DLP | total restarts | max steps |
|:--|--:|--:|--:|--:|--:|--:|--:|
| K1 | 12143 | 32 | 32 | 669 | 119814 | 248 | 807 |
| D1 | 8219 | 32 | 32 | 542 | 84472 | 176 | 684 |
| K3 | 40699 | 32 | 32 | 1591 | 415872 | 760 | 3384 |

### Symbolic towers over `F_p[e_0, ..., e_{m-1}]`, `p = 12289`: total degree and monomial count per level [pcc:unverified]

| presentation | m | total degree at level k = 0, 1, ... | monomials at level k = 0, 1, ... | degree = 2^k | degree = max(0, 2^k - (m-1)) | last doubling ratio | censored |
|:--|--:|:--|:--|:--:|:--:|--:|:--|
| graeffe_kummer | 2 | 1, 2, 4, 8, 16, 32, 64 | 3, 4, 5, 7, 11, 19, 35 | holds | n/a | 2.000 | no |
| qring_kummer | 2 | 0, 1, 3, 7, 15, 31, 63 | 1, 2, 4, 8, 16, 32, 64 | n/a | holds | 2.032 | no |
| graeffe_dickson | 2 | 1, 2, 4, 8, 16, 32, 64 | 3, 8, 16, 41, 127, 443, 1651 | holds | n/a | 2.000 | no |
| qring_dickson | 2 | 0, 1, 3, 7, 15, 31, 63 | 1, 3, 7, 21, 73, 273, 1057 | n/a | holds | 2.032 | no |
| graeffe_kummer | 3 | 1, 2, 4, 8, 16, 32, 64 | 4, 6, 10, 22, 62, 206, 750 | holds | n/a | 2.000 | no |
| qring_kummer | 3 | 0, 0, 2, 6, 14, 30, 62 | 1, 1, 5, 19, 71, 271, 1055 | n/a | holds | 2.067 | no |
| graeffe_dickson | 3 | 1, 2, 4, 8, 16, 32, 64 | 4, 15, 43, 181, 1009, 6665, 48307 | holds | n/a | 2.000 | no |
| qring_dickson | 3 | 0, 0, 2, 6, 14, 30, 62 | 1, 2, 7, 37, 233, 1617, 11937 | n/a | holds | 2.067 | no |
| graeffe_kummer | 4 | 1, 2, 4, 8, 16, 32, 64 | 5, 9, 20, 65, 307, 1847, 12735 | holds | n/a | 2.000 | no |
| qring_kummer | 4 | 0, 0, 1, 5, 13, 29, 61 | 1, 1, 4, 26, 165, 1120, 8129 | n/a | holds | 2.103 | no |
| graeffe_dickson | 4 | 1, 2, 4, 8, 16, 32 | 5, 27, 105, 670, 6266, 74738 | holds | n/a | 2.000 | level time limit: 120019 ms > 120000 ms, abandoned inside the level (level 6) |
| qring_dickson | 4 | 0, 0, 1, 5, 13, 29, 61 | 1, 2, 6, 44, 447, 5322, 71371 | n/a | holds | 2.103 | no |
| graeffe_kummer | 5 | 1, 2, 4, 8, 16, 32, 64 | 6, 12, 34, 164, 1276, 13628, 175604 | holds | n/a | 2.000 | no |
| qring_kummer | 5 | 0, 0, 0, 4, 12, 28, 60 | 1, 1, 1, 25, 259, 2932, 37701 | n/a | holds | 2.143 | no |
| graeffe_dickson | 5 | 1, 2, 4, 8, 16, 32 | 6, 42, 213, 2035, 31226, 660834 | holds | n/a | 2.000 | level time limit: 120142 ms > 120000 ms, abandoned inside the level (level 6) |
| qring_dickson | 5 | 0, 0, 0, 4, 12, 28, 60 | 1, 2, 3, 37, 612, 11863, 275072 | n/a | holds | 2.143 | no |

### Secondary msolve stage (`msolve 0.9.4`, `-g 2 -v 2 -t 1`, 60 s timeout, 4 GiB address-space cap, one CPU) [pcc:unverified]

Binary `/usr/bin/msolve`, package `msolve 0.9.4-2`, pin `taskset -c 21`; every cell's status is recorded, a timeout would be a kept censored cell.

| presentation | tower | m | t | registered | equations | variables | max input degree | status | F4 max degree | max matrix (rows x cols) | basis length | zero-dimensional | wall ms (exploratory) |
|:--|:--|--:|--:|:--:|--:|--:|--:|:--|--:|:--|--:|:--:|--:|
| graeffe | kummer | 2 | 1 | true | 2 | 2 | 2 | solved | none (no F4 round needed) | 2 x 4 | 2 | true | 34 |
| qring | kummer | 2 | 1 | true | 2 | 2 | 1 | solved | none (no F4 round needed) | 2 x 3 | 2 | true | 12 |
| graeffe | dickson | 2 | 1 | true | 2 | 2 | 2 | solved | none (no F4 round needed) | 2 x 4 | 2 | true | 10 |
| qring | dickson | 2 | 1 | true | 2 | 2 | 1 | solved | none (no F4 round needed) | 2 x 3 | 2 | true | 19 |
| graeffe | kummer | 3 | 2 | true | 3 | 3 | 4 | solved | none (no F4 round needed) | 3 x 10 | 3 | true | 28 |
| qring | kummer | 3 | 2 | true | 3 | 3 | 2 | solved | 3 | 16 x 15 | 6 | true | 13 |
| graeffe | dickson | 3 | 2 | true | 3 | 3 | 4 | solved | none (no F4 round needed) | 3 x 19 | 3 | true | 11 |
| qring | dickson | 3 | 2 | true | 3 | 3 | 2 | solved | 3 | 16 x 15 | 6 | true | 12 |
| graeffe | kummer | 2 | 2 | false | 2 | 2 | 4 | solved | none (no F4 round needed) | 2 x 5 | 2 | true | 12 |
| qring | kummer | 2 | 2 | false | 2 | 2 | 3 | solved | 4 | 4 x 10 | 4 | true | 12 |
| graeffe | dickson | 2 | 2 | false | 2 | 2 | 4 | solved | none (no F4 round needed) | 2 x 9 | 2 | true | 13 |
| qring | dickson | 2 | 2 | false | 2 | 2 | 3 | solved | 4 | 4 x 10 | 4 | true | 14 |
| graeffe | kummer | 2 | 3 | false | 2 | 2 | 8 | solved | none (no F4 round needed) | 2 x 7 | 2 | true | 8 |
| qring | kummer | 2 | 3 | false | 2 | 2 | 7 | solved | 8 | 8 x 36 | 8 | true | 9 |
| graeffe | dickson | 2 | 3 | false | 2 | 2 | 8 | solved | none (no F4 round needed) | 2 x 25 | 2 | true | 8 |
| qring | dickson | 2 | 3 | false | 2 | 2 | 7 | solved | 8 | 8 x 36 | 8 | true | 8 |
| graeffe | kummer | 3 | 3 | false | 3 | 3 | 8 | solved | none (no F4 round needed) | 3 x 22 | 3 | true | 8 |
| qring | kummer | 3 | 3 | false | 3 | 3 | 6 | solved | 7 | 54 x 97 | 28 | true | 8 |
| graeffe | dickson | 3 | 3 | false | 3 | 3 | 8 | solved | none (no F4 round needed) | 3 x 85 | 3 | true | 8 |
| qring | dickson | 3 | 3 | false | 3 | 3 | 6 | solved | 7 | 54 x 97 | 28 | true | 8 |
| graeffe | kummer | 2 | 4 | false | 2 | 2 | 16 | solved | none (no F4 round needed) | 2 x 11 | 2 | true | 8 |
| qring | kummer | 2 | 4 | false | 2 | 2 | 15 | solved | 16 | 16 x 136 | 16 | true | 8 |
| graeffe | dickson | 2 | 4 | false | 2 | 2 | 16 | solved | none (no F4 round needed) | 2 x 81 | 2 | true | 8 |
| qring | dickson | 2 | 4 | false | 2 | 2 | 15 | solved | 16 | 16 x 136 | 16 | true | 8 |

### Registered predictions (`PROTOCOL.md` section 5), resolved by measurement [pcc:unverified]

- **P1 (agreement on squarefree inputs): holds.** `graeffe` vs `rootfind` disagreements: 0 of 7056; `graeffe` vs `qring` disagreements outside `sat_repeated`: 0; `graeffe` vs `graeffe_sym`: 0. Falsifier F1 (any `graeffe` vs `rootfind` disagreement on a squarefree input) did not fire.
- **P2 (the quotient-ring test is strictly stronger): holds.** `sat_repeated` samples with A accept, C accept, B reject: 1008 of 1008. Falsifier F4 did not fire.
- **P3 (cost law): fails.** (a) `mul_graeffe(m, t)` is affine in `t` with the closed form `t (m+1)^2 + m(m+1)/2` (Kummer; `+ t m(m+1)/2` for Dickson), and `mul_qring = t (3m^2 - m)/2`: all of 84 cells match both closed forms exactly. (b) Fitted log-log exponent of the per-step slope in `m` over `m in {2,3,4,5,6,8}`: Kummer 1.585 (slopes m=2:9, m=3:16, m=4:25, m=5:36, m=6:49, m=8:81), Dickson 1.643 (slopes m=2:12, m=3:22, m=4:35, m=5:51, m=6:70, m=8:117); both must lie in `[1.8, 2.2]`: fails. Falsifier F2 fired. (c) `mul_graeffe < mul_qring` in every registered cell: 6 of 84 cells (fails). (d) median of the per-cell `mul_qring / mul_graeffe` = 0.706, required in `[1.5, 4.0]`: fails. Supplementary arm A' `graeffe_sym` is cheaper than `qring` in 65 of 84 cells (not a registered prediction).
- **P4 (root-finding is dearer): fails.** Median `mul_rootfind / mul_graeffe > 5` in 75 of 84 cells; smallest ratio 2.76.
- **P5 (shared symbolic degree growth): holds.** Graeffe tower total degree `= 2^k` at every completed level of every `m in {2,3,4,5}` and both towers: holds; quotient-ring tower degree `= max(0, 2^k - (m-1))` at every completed level (for `m = 2` that is `2^k - 1`, as registered): holds. Both double per level once reduction has started, so the symbolic system shares the quotient-ring tower's degree growth (H2 holds; falsifier F3 did not fire). Censored levels are named in the table; the degree law is read off the completed levels only.
- Supplementary: fitted exponent of arm A' `graeffe_sym`: Kummer 1.329, Dickson 1.567.

### Decision (`PROTOCOL.md` section 7) [pcc:unverified]

Every registered cell was run: **yes** (7056 samples in 84 cells; A/A replay and ordering null above). Registered per-class verdict pattern: holds. Predictions: P1 holds, P2 holds, P3 fails, P4 fails, P5 holds. Decision: **negative-for-this-protocol**.

