# Fresh-seed paired target-origin Xedni recovery protocol

Date: 2026-12-02. Status: prospectively specified; no natural outcome row may
be generated before this protocol, the runner, the analyzer, the frozen
base sweep, the binary, and `FREEZE.json` are committed and the selftest gate
passes. [pcc:unverified]

## Question and paired intervention

On a fresh deterministic panel over the frozen November 17 lift path, does
replacing the frozen generic chord origin with the target-dependent chord
origin of `research/xedni_target_origin_20261118` increase exact target
recovery from certified relations, at unchanged lift, points, candidate box,
and admission rules?

Every row constructs one source instance and one optimized lifted cubic by
the frozen path (the Rust `ca-icx xedni-lift` optimization, certified
exactly as in the base sweep). The target is the last selected point; the
first selected point is the designated known chord partner.

- **Baseline arm (frozen):** the generic chord origin chosen by
  `choose_chord_origin` (avoiding the target), candidates enumerated in the
  frozen coefficient box `|n_i| <= 2` against the frozen auxiliary primes,
  the first exact relation under the frozen minimum-weight ordering, and
  recovery through the frozen `source_recovery` (requires an invertible
  explicit target coefficient `n_t`). This arm is the unmodified base sweep:
  the runner calls the original `find_relation` unchanged and cross-checks
  its own recomputation against it.
- **Origin arm (intervention):** the target-dependent chord origin
  `O_t = third_intersection(C, P_target, P_partner)` (residual of the chord
  through the lifted target and the designated partner; at good reduction
  its source multiplier is `m_O = -(t + m_j)`). Candidates are enumerated in
  the same box against the same auxiliary primes with respect to `O_t`, the
  first exact relation under the same minimum-weight ordering is certified
  exactly on the lifted cubic with respect to `O_t`, and recovery uses the
  effective coefficient `n_t + S`, `S = sum_i n_i`:

```text
residue:   sum_i n_i m_i + S*(t + m_j)          == 0 (mod ord)
recovery:  (n_t + S) * t == -( sum_{i != t} n_i m_i + S * m_j )   (mod ord)
```

  The wrapper replays the source RNG prefix independently and verifies the
  residue with the true target scalar on every certified origin-arm
  relation; a nonzero residue invalidates the row. If `O_t` coincides with
  a selected point or its construction raises, the row records
  `origin_degenerate` and the origin arm is not attempted (retained, not
  excluded from the `ok` denominator).

The intervention is only the origin and its recovery channel. It may not
change the source instance, the lift, the points, the box, the auxiliary
primes, the ordering, or the baseline arm in any way.

## Tool choice (repository Rust-first rule, 2026-12-02)

All lift construction and optimization arithmetic runs in the existing Rust
`ca-icx xedni-lift --model plane-cubic` path, unchanged. Relation
enumeration, exact certification, and recovery reuse the frozen exact
control primitives of `research/xedni_plane_group_20261117/sweep.py`
unmodified (the established frozen-runner pattern); the target-origin
recovery algebra is the already-implemented and Lean-checked mechanism of
`research/xedni_target_origin_20261118` (`formal/TargetChordOrigin.lean`).
The runner adds orchestration only; no new arithmetic is implemented outside
the suite.

## Fresh panel and budgets

Master seed `xedni-target-origin-frequency-20261202-v1`. Grid: primes
`{31,67,127,251}`, families `{generic,j0}`, lifts `{balanced,wide}`, ranks
`{6,7,8,9}`, 25 trials per cell: 1,600 paired rows, sequential, 1,800-second
external cap. Every row and failure is retained.

```sh
timeout 1800 python3 research/xedni_target_origin_frequency_20261202/runner.py run \
  --binary suite/target/release/ca-icx \
  --output research/xedni_target_origin_frequency_20261202/run/rows.jsonl \
  --master xedni-target-origin-frequency-20261202-v1 \
  --primes 31,67,127,251 --families generic,j0 --lifts balanced,wide \
  --r-values 6,7,8,9 --trials 25
python3 research/xedni_target_origin_frequency_20261202/analyze.py \
  research/xedni_target_origin_frequency_20261202/run/rows.jsonl \
  research/xedni_target_origin_frequency_20261202/run/summary.json
```

## Estimands, controls, and decision boundary

Primary: paired correct target recoveries per arm, overall, by rank, and by
cell; `origin_only` / `baseline_only` / `both` / `neither` among `ok` rows.
Secondary: certified-relation counts and exact-check counts per arm; channel
frequencies among doubly certified rows (`n_t` invertible, `n_t + S`
invertible, both, neither); `origin_degenerate` counts.

Fixed controls (selftest gate, must pass before any row): the
`y^2 = x^3 - x + 1` nine-multiples target-origin control of
`research/xedni_target_origin_20261118` verbatim (relation with zero explicit
target coefficient certified under the target origin, rejected under the
known origin, recovering scalar 9 modulo 73 through the `(n_t + S)` channel),
plus the baseline-consistency control (the runner's recomputed baseline
selection equals the frozen `find_relation` output on the same inputs).

Decision rule: **a stage-level origin-channel improvement is observed if the
fresh panel has at least one origin-only recovery, strictly more
origin-only than baseline-only recoveries, and complete exact-check
accounting** (every `ok` row carries both arms' fields; every origin-arm
relation passed the exact lifted-cubic certificate and the independent
source-residue replay; zero internal errors). Certified counts per arm are
reported but are not required equal: the two origins define different
relation lattices, and any certification asymmetry must be reported. No
timing or asymptotic claim is made; the classical `O(1/p)` lift-success
obstruction is untouched.

## Prior evidence and sources checked

- `research/xedni_target_origin_20261118/README.md` + `control.py`: the
  derived channel, the fixed control, and the blocked natural-frequency row
  ("Measure natural-lift recovery rate — Blocked", checkpoint transport).
- `research/xedni_target_relation_20261118/RESULTS.md` (2026-12-02): the
  paired-panel pattern, the wrapper source-replay certificate, and the
  observed selection-stage gain.
- `research/xedni_plane_group_20261117/README.md` and `sweep.py`: the frozen
  lift path, chord-origin machinery, and `source_recovery` semantics.
- `research/xedni_phase2a_cb_t_cancellation_20261202/README.md`: the
  information-cancellation caution this protocol's recovery equation
  explicitly avoids (the origin channel constrains `t` through `m_O`, not
  through a forced all-ones relation). [pcc:unverified]
