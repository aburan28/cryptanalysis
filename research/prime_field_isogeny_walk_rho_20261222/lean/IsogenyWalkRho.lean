/-
  ISOGENY-WALK-RHO-20261222: Core Lean 4 formalization (zero external deps, 0 sorry).

  Proves that an injective group homomorphism φ : H → H' (such as a Vélu
  ℓ-isogeny restricted to a prime-order subgroup E[r] disjoint from ker φ):
    1. Preserves scalar multiplication: φ (x • G) = x • φ G.
    2. Preserves negation: φ (-P) = -(φ P).
    3. Preserves the discrete logarithm problem exactly: x • G = Q ↔ x • φ G = φ Q.
    4. Preserves exact and negation-quotiented collision equivalence:
         φ P₁ = φ P₂ ↔ P₁ = P₂
         (φ P₁ = φ P₂ ∨ φ P₁ = -(φ P₂)) ↔ (P₁ = P₂ ∨ P₁ = -P₂).
    5. Preserves Nodup / collision-freeness of any walk transcript (a bijection
       cannot introduce extra collisions or reduce the birthday bound).
    6. Cross-curve collision equivalence: colliding φ(P) with Q' on H' is
       logically equivalent to colliding P with ψ(Q') on H when ψ is a
       left/right inverse of φ on the subgroup.
    7. Strict multiplication overhead when Vélu evaluation cost c > 0 is charged.
-/

namespace IsogenyWalkRho

/-- Minimal additive commutative group structure (zero Mathlib dependency). -/
structure AddGrp (α : Type) where
  zero : α
  add : α → α → α
  neg : α → α
  add_zero : ∀ a, add a zero = a
  zero_add : ∀ a, add zero a = a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  neg_add_cancel : ∀ a, add (neg a) a = zero
  add_neg_cancel : ∀ a, add a (neg a) = zero

/-- Repeated addition (scalar multiplication by a natural number). -/
def smul {α : Type} (G : AddGrp α) : Nat → α → α
  | 0, _ => G.zero
  | n + 1, P => G.add (smul G n P) P

/-- Group homomorphism between additive groups. -/
structure GrpHom {α β : Type} (H : AddGrp α) (H' : AddGrp β) where
  toFun : α → β
  map_zero : toFun H.zero = H'.zero
  map_add : ∀ a b, toFun (H.add a b) = H'.add (toFun a) (toFun b)

/-- Injective group homomorphism (e.g. a Vélu ℓ-isogeny restricted to E[r], gcd(ℓ, r) = 1). -/
structure InjGrpHom {α β : Type} (H : AddGrp α) (H' : AddGrp β) extends GrpHom H H' where
  injective : ∀ a b, toFun a = toFun b → a = b

/-- Theorem 1: A group homomorphism preserves scalar multiplication. -/
theorem hom_preserves_smul {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : GrpHom H H') (x : Nat) (P : α) :
    φ.toFun (smul H x P) = smul H' x (φ.toFun P) := by
  induction x with
  | zero =>
    simp [smul, φ.map_zero]
  | succ n ih =>
    simp [smul, φ.map_add, ih]

/-- Helper: right-cancellation uniqueness of additive inverse in `AddGrp`. -/
theorem neg_unique {α : Type} (H : AddGrp α) (a b : α)
    (h : H.add a b = H.zero) : b = H.neg a := by
  have h1 : H.add (H.neg a) (H.add a b) = H.add (H.neg a) H.zero := congrArg (H.add (H.neg a)) h
  rw [← H.add_assoc, H.neg_add_cancel, H.zero_add, H.add_zero] at h1
  exact h1

/-- Theorem 2: A group homomorphism preserves negation. -/
theorem hom_preserves_neg {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : GrpHom H H') (P : α) :
    φ.toFun (H.neg P) = H'.neg (φ.toFun P) := by
  apply neg_unique H' (φ.toFun P) (φ.toFun (H.neg P))
  rw [← φ.map_add, H.add_neg_cancel, φ.map_zero]

/-- Theorem 3: An injective homomorphism preserves the discrete logarithm problem exactly. -/
theorem inj_hom_preserves_dlp {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : InjGrpHom H H') (x : Nat) (G Q : α) :
    smul H x G = Q ↔ smul H' x (φ.toFun G) = φ.toFun Q := by
  constructor
  · intro h
    rw [← hom_preserves_smul φ.toGrpHom x G, h]
  · intro h
    rw [← hom_preserves_smul φ.toGrpHom x G] at h
    exact φ.injective _ _ h

/-- Theorem 4a: An injective homomorphism preserves exact collisions (neither creates nor merges them). -/
theorem inj_hom_preserves_collision {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : InjGrpHom H H') (P₁ P₂ : α) :
    φ.toFun P₁ = φ.toFun P₂ ↔ P₁ = P₂ := by
  constructor
  · exact φ.injective P₁ P₂
  · intro h; exact congrArg φ.toFun h

/-- Theorem 4b: An injective homomorphism preserves negation-quotiented collisions (P ~ -P). -/
theorem inj_hom_preserves_neg_collision {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : InjGrpHom H H') (P₁ P₂ : α) :
    (φ.toFun P₁ = φ.toFun P₂ ∨ φ.toFun P₁ = H'.neg (φ.toFun P₂)) ↔
    (P₁ = P₂ ∨ P₁ = H.neg P₂) := by
  constructor
  · intro h
    cases h with
    | inl heq =>
      exact Or.inl (φ.injective P₁ P₂ heq)
    | inr hneg =>
      rw [← hom_preserves_neg φ.toGrpHom P₂] at hneg
      exact Or.inr (φ.injective P₁ (H.neg P₂) hneg)
  · intro h
    cases h with
    | inl heq =>
      exact Or.inl (congrArg φ.toFun heq)
    | inr hneg =>
      exact Or.inr (by rw [hneg, hom_preserves_neg φ.toGrpHom P₂])

/-- Helper: mapping an injective function preserves non-membership. -/
theorem not_mem_map_of_inj {α β : Type} {f : α → β}
    (hinj : ∀ a b, f a = f b → a = b) {x : α} {xs : List α}
    (h : x ∉ xs) : f x ∉ xs.map f := by
  induction xs with
  | nil => simp
  | cons y ys ih =>
    intro hmem
    simp only [List.map_cons, List.mem_cons] at hmem
    cases hmem with
    | inl hxy =>
      exact h (by rw [hinj x y hxy]; exact List.mem_cons_self)
    | inr hys =>
      exact ih (fun hx => h (List.mem_cons_of_mem y hx)) hys

/-- Theorem 5: An injective homomorphism preserves `Nodup` on any walk transcript:
    transporting a walk through φ cannot introduce any new collision. -/
theorem inj_hom_preserves_nodup {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : InjGrpHom H H') (xs : List α) :
    (xs.map φ.toFun).Nodup ↔ xs.Nodup := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.nodup_cons]
    constructor
    · intro ⟨hnotmem, hnodup⟩
      constructor
      · intro hx
        exact hnotmem (List.mem_map_of_mem hx)
      · exact ih.mp hnodup
    · intro ⟨hnotmem, hnodup⟩
      constructor
      · exact not_mem_map_of_inj φ.injective hnotmem
      · exact ih.mpr hnodup

/-- Theorem 6: Mapping a walk transcript preserves its exact length (step count invariant). -/
theorem map_preserves_walk_length {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : InjGrpHom H H') (xs : List α) :
    (xs.map φ.toFun).length = xs.length := by
  simp

/-- Theorem 7: Cross-curve collision equivalence with a subgroup isomorphism (φ with inverse ψ). -/
theorem cross_curve_collision_equiv {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : InjGrpHom H H') (ψ : β → α)
    (hright : ∀ y, φ.toFun (ψ y) = y)
    (P : α) (Q' : β) :
    φ.toFun P = Q' ↔ P = ψ Q' := by
  constructor
  · intro h
    apply φ.injective P (ψ Q')
    rw [h, hright Q']
  · intro h
    rw [h, hright Q']

/-- Theorem 8: Strict multiplication overhead when each dual-walk step pays `c > 0`
    extra field multiplications for Vélu evaluation. -/
theorem velu_step_overhead_strict (steps base_cost velu_cost : Nat)
    (hs : steps > 0) (hv : velu_cost > 0) :
    steps * (base_cost + velu_cost) > steps * base_cost := by
  rw [Nat.mul_add]
  have hpos : steps * velu_cost > 0 := Nat.mul_pos hs hv
  omega

/-- Theorem 9: Transported cardinality of a finite collision-free set is unchanged
    (a bijection cannot shrink the effective search space below `r`). -/
theorem bijection_preserves_collision_free_count {α β : Type} {H : AddGrp α} {H' : AddGrp β}
    (φ : InjGrpHom H H') (xs : List α) (h : xs.Nodup) :
    (xs.map φ.toFun).Nodup ∧ (xs.map φ.toFun).length = xs.length :=
  ⟨(inj_hom_preserves_nodup φ xs).mpr h, by simp⟩

end IsogenyWalkRho
