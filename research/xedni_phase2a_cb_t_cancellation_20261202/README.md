# Phase-2a caution: the forced Cayley–Bacharach relation cancels the target

Date: 2026-12-02. Standing: producer-side analysis, `[pcc:unverified]`.

## Context

`research/xedni_scaling_20261118/README.md` preregisters Phase 2 hypothesis
(a): Cayley–Bacharach pencil-enforced lifting with
`dim ker_Q B(P_1..P_9) = 2` — choose `P_9` on the intersection of two lifted
cubics over `Z` so that `P_1 + ... + P_9 ~ 3H` over `Q` holds automatically,
and test whether lifting a mod-`p` Cayley–Bacharach 9-tuple can be solved
below the generic `O(sqrt(p))` cost. This note records an obstruction that
any protocol for that hypothesis must address before a natural run.

## Derivation of the cancellation

Over the source curve `E(F_p)` (the reduction of the lifted cubic at good
reduction), a divisor `D = Σ_{i=1..9} P_i` of nine points is cut out by a
plane cubic exactly when `D ~ 3H|_E`, which in the flex-origin group law is
the condition `Σ m_i ≡ 0 (mod ord)`. So nine source points form a
Cayley–Bacharach (complete-intersection) tuple exactly when their source
multipliers sum to zero, and then the ninth multiplier is **determined** by
the other eight: with the target among the first eight, `m_8 = t`,

```text
m_9 = -(m_1 + ... + m_7 + t)   (mod ord).
```

Substituting `m_9` into the shifted source equation for the all-ones
Cayley–Bacharach relation,

```text
Σ_{i=1..9} (m_i - m_O) = (Σ_{i=1..9} m_i) - 9 m_O ≡ -9 m_O ≡ 0,
```

the target `t` appears identically in `Σ m_i` and in `m_9` and cancels
exactly. The forced all-ones relation therefore reduces to the automatic
group-law identity and carries **no discrete-log information** by itself,
independent of the lift. The same cancellation applies to any integer
multiple of the all-ones vector.

## Consequences for a Phase-2a protocol

1. An arm that certifies only the forced all-ones relation will "succeed"
   vacuously; such rows must not be counted as relation yield or recovery.
2. The information can only come from a **second, independent** relation in
   the lifted relation lattice (the `dim ker_Q B(P_1..P_9) = 2` case): its
   coefficient vector must be shown to be non-parallel to the all-ones
   vector over `Q`, and its shifted source equation must constrain a
   planted unknown in a fixed control before any natural row is generated.
3. The remaining measurable content of the construction is structural: the
   height of the forced ninth lift (heuristically the sum of the eight
   input heights, versus the short-pool preselection heights in
   `research/xedni_scaling_20261118/SCALING_CONTROLS.json`) and the cost of
   the pencil construction itself.

## Required gate

Before any natural Phase-2a run: exhibit, on a fixed exact control, a
certified lifted relation whose coefficient vector is not a multiple of
`(1, ..., 1)` and whose shifted source equation recovers a planted target
scalar. Without that gate the arm is informationally empty under the
cancellation above.

Sources: `research/xedni_scaling_20261118/README.md` (Phase 2 hypotheses;
`dim ker_Q B = 2`); `research/xedni_target_relation_20261118/RESULTS.md`
(the shifted source equation and its recovery semantics);
`research/xedni_plane_group_20261117/README.md` (the chord-origin relation
equation `Σ n_i (m_i - m_O) ≡ 0`); classical Cayley–Bacharach / AF+BG
(Max Noether) as cited there. `[pcc:unverified]`
