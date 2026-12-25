module

public import Mathlib.LinearAlgebra.Prod
public import Mathlib.LinearAlgebra.Span.Basic
public import Mathlib.Algebra.Field.Defs

/-!
A pivot block, with permuted rows, acts on coefficient vectors W by an
invertible top block T and an arbitrary bottom block B. The prefix may
contain zero and dependent columns. No space has a dimension restriction.
-/
@[expose] public section
namespace GridProfile
variable {K U V W : Type} [Field K]
    [AddCommGroup U] [Module K U] [AddCommGroup V] [Module K V]
    [AddCommGroup W] [Module K W]
variable (T : W ≃ₗ[K] U) (B : W →ₗ[K] V)

noncomputable section

def pivots : W →ₗ[K] U × V := T.toLinearMap.prod B

def residual : U × V →ₗ[K] V :=
  LinearMap.snd K U V - B.comp (T.symm.toLinearMap.comp (LinearMap.fst K U V))

/-- Elimination kills exactly the span of the left pivots. -/
theorem kernel (x : U × V) :
    residual T B x = 0 ↔ x ∈ LinearMap.range (pivots T B) := by
  change x.2 - B (T.symm x.1) = 0 ↔ _
  rw [sub_eq_zero]
  constructor
  · intro h
    exact ⟨T.symm x.1, Prod.ext (T.apply_symm_apply _) h.symm⟩
  · rintro ⟨c, rfl⟩
    change B c = B (T.symm (T c))
    rw [T.symm_apply_apply]

/-- Every right column has the same dependence decision after elimination.
The set S is the entire earlier prefix of the right block. -/
theorem prefixDecision (S : Set (U × V)) (x : U × V) :
    x ∈ LinearMap.range (pivots T B) ⊔ Submodule.span K S ↔
      residual T B x ∈ Submodule.span K (residual T B '' S) := by
  rw [← Submodule.map_span, Submodule.mem_map, Submodule.mem_sup]
  constructor
  · rintro ⟨y, hy, z, hz, rfl⟩
    refine ⟨z, hz, ?_⟩
    rw [map_add, (kernel T B y).mpr hy, zero_add]
  · rintro ⟨z, hz, he⟩
    refine ⟨x - z, (kernel T B _).mp ?_, z, hz, sub_add_cancel _ _⟩
    rw [map_sub, he, sub_self]

/-- Solving just the top system gives unique coefficients on every row. -/
theorem recover (x : U × V) (hx : x ∈ LinearMap.range (pivots T B)) (c : W) :
    pivots T B c = x ↔ c = T.symm x.1 := by
  obtain ⟨d, rfl⟩ := hx
  change pivots T B c = pivots T B d ↔ c = T.symm (T d)
  rw [T.symm_apply_apply]
  exact ⟨fun h => T.injective (congrArg Prod.fst h), fun h => congrArg _ h⟩

end
#print axioms kernel
#print axioms prefixDecision
#print axioms recover
end GridProfile
