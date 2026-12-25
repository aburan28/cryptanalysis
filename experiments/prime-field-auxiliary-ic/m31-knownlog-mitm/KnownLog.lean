import Mathlib

/-!
The algebraic contract of the public M31 known-log signed-pair solver.
`Module (ZMod n) A` states that the group has a scalar action modulo `n`.
The theorem applies to any indexed witness, including repeated basis entries
and either sign, and does not use the target's unknown scalar as input.
It does not assert that the Rust implementation produced a valid witness or
that any timed run is fast.
-/

namespace M31.KnownLog

variable {n m b : ℕ} {A : Type*} [AddCommGroup A] [Module (ZMod n) A]

/-- A checked signed decomposition yields the target scalar modulo the group
order when every basis point has the recorded known logarithm. -/
theorem recover (G Q : A) (base : Fin b → A) (known : Fin b → ZMod n)
    (index : Fin m → Fin b) (negative : Fin m → Bool) (shift : ZMod n)
    (hknown : ∀ j, base j = known j • G)
    (hwitness : Q + shift • G =
      ∑ i : Fin m, if negative i then -base (index i) else base (index i)) :
    Q = ((∑ i : Fin m,
      if negative i then -known (index i) else known (index i)) - shift) • G := by
  have hsum :
      (∑ i : Fin m, if negative i then -base (index i) else base (index i)) =
        (∑ i : Fin m,
          if negative i then -known (index i) else known (index i)) • G := by
    rw [Finset.sum_smul]
    apply Finset.sum_congr rfl
    intro i _
    by_cases hneg : negative i
    · simp [hneg, hknown, neg_smul]
    · simp [hneg, hknown]
  rw [hsum] at hwitness
  rw [sub_smul, ← hwitness]
  simp

#print axioms recover

end M31.KnownLog
