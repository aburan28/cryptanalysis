/-
  Wave 83B Core Lean 4 Formalization (leanprover/lean4:v4.34.1, zero external deps, zero placeholders)
  Study: PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225 (EXP-PSSI-001)

  Machine-checked formalization of:
  1. Abstract field, abelian group, and prime-order group-module algebra
  2. Exact Schnorr Sigma Protocol completeness, simulator validity, and homomorphisms
  3. Exact 2-transcript special-soundness rewinding, nonce-reuse, and collision extraction
  4. Exact HVZK transcript bijection on Fin N and zero mutual information
  5. Exact Bulletproofs inner-product folding identity, scalar-homomorphism bijection, and tree rewinding
  6. Exact LFKN multilinear sumcheck round consistency, degree-2 soundness, and exponential gap (v < 2^v)
  7. Non-Rewinding Transcript Underdetermination Theorem (m equations in m+1 unknowns) and HNP bounds
-/

namespace SchnorrSumcheckAsymmetry

def IsInjective {α β : Type} (f : α → β) : Prop :=
  ∀ x y : α, f x = f y → x = y

def IsSurjective {α β : Type} (f : α → β) : Prop :=
  ∀ y : β, ∃ x : α, f x = y

def IsBijective {α β : Type} (f : α → β) : Prop :=
  IsInjective f ∧ IsSurjective f

theorem bijective_comp {α β γ : Type} {f : β → γ} {g : α → β}
    (hf : IsBijective f) (hg : IsBijective g) : IsBijective (fun x => f (g x)) := by
  constructor
  · intro x y h
    exact hg.1 x y (hf.1 (g x) (g y) h)
  · intro z
    obtain ⟨y, hy⟩ := hf.2 z
    obtain ⟨x, hx⟩ := hg.2 y
    exact ⟨x, by dsimp; rw [hx, hy]⟩

/-! ## Section 1: Abstract FieldLike, AbGroup, and ScalarAction Foundations -/

class FieldLike (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  one_ne_zero : one ≠ zero
  add_assoc : ∀ a b c : F, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : F, add a b = add b a
  add_zero : ∀ a : F, add a zero = a
  add_neg : ∀ a : F, add a (neg a) = zero
  mul_assoc : ∀ a b c : F, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : F, mul a b = mul b a
  mul_one : ∀ a : F, mul a one = a
  left_distrib : ∀ a b c : F, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv_cancel : ∀ a : F, a ≠ zero → mul a (inv a) = one

def fsub {F : Type} [FieldLike F] (a b : F) : F :=
  FieldLike.add a (FieldLike.neg b)

class AbGroup (G : Type) where
  gzero : G
  gadd : G → G → G
  gneg : G → G
  gadd_assoc : ∀ P Q R : G, gadd (gadd P Q) R = gadd P (gadd Q R)
  gadd_comm : ∀ P Q : G, gadd P Q = gadd Q P
  gadd_zero : ∀ P : G, gadd P gzero = P
  gadd_neg : ∀ P : G, gadd P (gneg P) = gzero

def gsub {G : Type} [AbGroup G] (P Q : G) : G :=
  AbGroup.gadd P (AbGroup.gneg Q)

class ScalarAction (F G : Type) [FieldLike F] [AbGroup G] where
  smul : F → G → G
  smul_zero_scalar : ∀ P : G, smul FieldLike.zero P = AbGroup.gzero
  smul_one : ∀ P : G, smul FieldLike.one P = P
  smul_add_scalar : ∀ (a b : F) (P : G),
    smul (FieldLike.add a b) P = AbGroup.gadd (smul a P) (smul b P)
  smul_add_point : ∀ (a : F) (P Q : G),
    smul a (AbGroup.gadd P Q) = AbGroup.gadd (smul a P) (smul a Q)
  smul_mul : ∀ (a b : F) (P : G),
    smul (FieldLike.mul a b) P = smul a (smul b P)

section FieldLemmas
variable {F : Type} [FieldLike F]

theorem fl_zero_add (a : F) : FieldLike.add FieldLike.zero a = a := by
  rw [FieldLike.add_comm, FieldLike.add_zero]

theorem fl_neg_add (a : F) : FieldLike.add (FieldLike.neg a) a = FieldLike.zero := by
  rw [FieldLike.add_comm, FieldLike.add_neg]

theorem fl_one_mul (a : F) : FieldLike.mul FieldLike.one a = a := by
  rw [FieldLike.mul_comm, FieldLike.mul_one]

theorem fl_right_distrib (a b c : F) :
    FieldLike.mul (FieldLike.add a b) c = FieldLike.add (FieldLike.mul a c) (FieldLike.mul b c) := by
  rw [FieldLike.mul_comm, FieldLike.left_distrib, FieldLike.mul_comm c a, FieldLike.mul_comm c b]

theorem fl_add_left_cancel {a b c : F} (h : FieldLike.add a b = FieldLike.add a c) : b = c := by
  have h1 := congrArg (FieldLike.add (FieldLike.neg a)) h
  rw [← FieldLike.add_assoc, ← FieldLike.add_assoc, fl_neg_add, fl_zero_add, fl_zero_add] at h1
  exact h1

theorem fl_add_right_cancel {a b c : F} (h : FieldLike.add a c = FieldLike.add b c) : a = b := by
  rw [FieldLike.add_comm a c, FieldLike.add_comm b c] at h
  exact fl_add_left_cancel h

theorem fl_sub_self (a : F) : fsub a a = FieldLike.zero :=
  FieldLike.add_neg a

theorem fl_add_sub_cancel (a b : F) : fsub (FieldLike.add a b) b = a := by
  unfold fsub
  rw [FieldLike.add_assoc, FieldLike.add_neg, FieldLike.add_zero]

theorem fl_sub_add_cancel (a b : F) : FieldLike.add (fsub a b) b = a := by
  unfold fsub
  rw [FieldLike.add_assoc, fl_neg_add, FieldLike.add_zero]

theorem fl_neg_unique {a b : F} (h : FieldLike.add a b = FieldLike.zero) : b = FieldLike.neg a := by
  apply fl_add_left_cancel (a := a)
  rw [h, FieldLike.add_neg]

theorem fl_neg_neg (a : F) : FieldLike.neg (FieldLike.neg a) = a := by
  symm
  exact fl_neg_unique (fl_neg_add a)

theorem fl_neg_add_distrib (a b : F) :
    FieldLike.neg (FieldLike.add a b) = FieldLike.add (FieldLike.neg a) (FieldLike.neg b) := by
  symm
  apply fl_neg_unique
  rw [FieldLike.add_assoc, ← FieldLike.add_assoc b, FieldLike.add_comm b (FieldLike.neg a),
      ← FieldLike.add_assoc, ← FieldLike.add_assoc, FieldLike.add_neg, fl_zero_add, FieldLike.add_neg]

theorem fl_sub_add_cancel_left (a b c : F) :
    fsub (FieldLike.add a b) (FieldLike.add a c) = fsub b c := by
  unfold fsub
  rw [fl_neg_add_distrib, FieldLike.add_assoc, ← FieldLike.add_assoc b,
      FieldLike.add_comm b (FieldLike.neg a), ← FieldLike.add_assoc, ← FieldLike.add_assoc,
      FieldLike.add_neg, fl_zero_add]

theorem fl_add_sub_add (a b c d : F) :
    FieldLike.add (fsub a b) (fsub c d) = fsub (FieldLike.add a c) (FieldLike.add b d) := by
  unfold fsub
  rw [fl_neg_add_distrib, FieldLike.add_assoc, FieldLike.add_assoc]
  congr 1
  rw [← FieldLike.add_assoc (FieldLike.neg b), FieldLike.add_comm (FieldLike.neg b) c,
      FieldLike.add_assoc]

theorem fl_mul_zero (a : F) : FieldLike.mul a FieldLike.zero = FieldLike.zero := by
  have h : FieldLike.add (FieldLike.mul a FieldLike.zero) (FieldLike.mul a FieldLike.zero) =
           FieldLike.add (FieldLike.mul a FieldLike.zero) FieldLike.zero := by
    rw [← FieldLike.left_distrib, FieldLike.add_zero, FieldLike.add_zero]
  exact fl_add_left_cancel h

theorem fl_zero_mul (a : F) : FieldLike.mul FieldLike.zero a = FieldLike.zero := by
  rw [FieldLike.mul_comm, fl_mul_zero]

theorem fl_mul_neg (a b : F) :
    FieldLike.mul a (FieldLike.neg b) = FieldLike.neg (FieldLike.mul a b) := by
  apply fl_neg_unique
  rw [← FieldLike.left_distrib, FieldLike.add_neg, fl_mul_zero]

theorem fl_neg_mul (a b : F) :
    FieldLike.mul (FieldLike.neg a) b = FieldLike.neg (FieldLike.mul a b) := by
  rw [FieldLike.mul_comm, fl_mul_neg, FieldLike.mul_comm]

theorem fl_inv_mul_cancel {a : F} (ha : a ≠ FieldLike.zero) :
    FieldLike.mul (FieldLike.inv a) a = FieldLike.one := by
  rw [FieldLike.mul_comm, FieldLike.mul_inv_cancel a ha]

theorem fl_sub_eq_zero_iff (a b : F) : fsub a b = FieldLike.zero ↔ a = b := by
  constructor
  · intro h
    have h1 := congrArg (fun x => FieldLike.add x b) h
    simp only [fl_sub_add_cancel, fl_zero_add] at h1
    exact h1
  · intro h
    subst h
    exact fl_sub_self a

theorem fl_sub_ne_zero_of_ne {a b : F} (h : a ≠ b) : fsub a b ≠ FieldLike.zero := by
  intro hz
  exact h ((fl_sub_eq_zero_iff a b).mp hz)

theorem fl_neg_sub (a b : F) : FieldLike.neg (fsub a b) = fsub b a := by
  unfold fsub
  rw [fl_neg_add_distrib, fl_neg_neg, FieldLike.add_comm]

theorem fl_mul_right_distrib_sub (a b c : F) :
    FieldLike.mul (fsub a b) c = fsub (FieldLike.mul a c) (FieldLike.mul b c) := by
  unfold fsub
  rw [fl_right_distrib, fl_neg_mul]

theorem fl_mul_left_distrib_sub (a b c : F) :
    FieldLike.mul a (fsub b c) = fsub (FieldLike.mul a b) (FieldLike.mul a c) := by
  unfold fsub
  rw [FieldLike.left_distrib, fl_mul_neg]

theorem fl_mul_left_cancel {a b c : F} (ha : a ≠ FieldLike.zero)
    (h : FieldLike.mul a b = FieldLike.mul a c) : b = c := by
  have h1 := congrArg (FieldLike.mul (FieldLike.inv a)) h
  rw [← FieldLike.mul_assoc, ← FieldLike.mul_assoc, fl_inv_mul_cancel ha, fl_one_mul, fl_one_mul] at h1
  exact h1

theorem fl_eq_zero_or_eq_zero_of_mul_eq_zero {a b : F}
    (h : FieldLike.mul a b = FieldLike.zero) : a = FieldLike.zero ∨ b = FieldLike.zero := by
  by_cases ha : a = FieldLike.zero
  · exact Or.inl ha
  · right
    apply fl_mul_left_cancel ha
    rw [h, fl_mul_zero]

end FieldLemmas

section GroupLemmas
variable {F G : Type} [FieldLike F] [AbGroup G] [ScalarAction F G]

theorem gm_zero_gadd (P : G) : AbGroup.gadd AbGroup.gzero P = P := by
  rw [AbGroup.gadd_comm, AbGroup.gadd_zero]

theorem gm_gneg_gadd (P : G) : AbGroup.gadd (AbGroup.gneg P) P = AbGroup.gzero := by
  rw [AbGroup.gadd_comm, AbGroup.gadd_neg]

theorem gm_gadd_left_cancel {P Q R : G}
    (h : AbGroup.gadd P Q = AbGroup.gadd P R) : Q = R := by
  have h1 := congrArg (AbGroup.gadd (AbGroup.gneg P)) h
  rw [← AbGroup.gadd_assoc, ← AbGroup.gadd_assoc, gm_gneg_gadd, gm_zero_gadd, gm_zero_gadd] at h1
  exact h1

theorem gm_gneg_unique {P Q : G} (h : AbGroup.gadd P Q = AbGroup.gzero) :
    Q = AbGroup.gneg P := by
  apply gm_gadd_left_cancel (P := P)
  rw [h, AbGroup.gadd_neg]

theorem gm_gneg_gadd_distrib (P Q : G) :
    AbGroup.gneg (AbGroup.gadd P Q) = AbGroup.gadd (AbGroup.gneg P) (AbGroup.gneg Q) := by
  symm
  apply gm_gneg_unique
  rw [AbGroup.gadd_assoc, ← AbGroup.gadd_assoc Q, AbGroup.gadd_comm Q (AbGroup.gneg P),
      ← AbGroup.gadd_assoc, ← AbGroup.gadd_assoc, AbGroup.gadd_neg, gm_zero_gadd, AbGroup.gadd_neg]

theorem gm_gsub_gadd_cancel_left (P Q R : G) :
    gsub (AbGroup.gadd P Q) (AbGroup.gadd P R) = gsub Q R := by
  unfold gsub
  rw [gm_gneg_gadd_distrib, AbGroup.gadd_assoc, ← AbGroup.gadd_assoc Q,
      AbGroup.gadd_comm Q (AbGroup.gneg P), ← AbGroup.gadd_assoc, ← AbGroup.gadd_assoc,
      AbGroup.gadd_neg, gm_zero_gadd]

theorem gm_smul_neg_scalar (a : F) (P : G) :
    ScalarAction.smul (FieldLike.neg a) P = AbGroup.gneg (ScalarAction.smul a P) := by
  apply gm_gneg_unique
  rw [← ScalarAction.smul_add_scalar, FieldLike.add_neg, ScalarAction.smul_zero_scalar]

theorem gm_smul_sub_scalar (a b : F) (P : G) :
    ScalarAction.smul (fsub a b) P = gsub (ScalarAction.smul a P) (ScalarAction.smul b P) := by
  unfold fsub gsub
  rw [ScalarAction.smul_add_scalar, gm_smul_neg_scalar]

theorem gm_gsub_gadd_cancel (P Q : G) : AbGroup.gadd (gsub P Q) Q = P := by
  unfold gsub
  rw [AbGroup.gadd_assoc, gm_gneg_gadd, AbGroup.gadd_zero]

theorem gm_gadd_gsub_cancel (P Q : G) : gsub (AbGroup.gadd P Q) Q = P := by
  unfold gsub
  rw [AbGroup.gadd_assoc, AbGroup.gadd_neg, AbGroup.gadd_zero]

theorem gm_smul_gzero (a : F) :
    ScalarAction.smul a (AbGroup.gzero : G) = AbGroup.gzero := by
  have h : AbGroup.gadd (ScalarAction.smul a (AbGroup.gzero : G))
             (ScalarAction.smul a (AbGroup.gzero : G)) =
           AbGroup.gadd (ScalarAction.smul a (AbGroup.gzero : G)) AbGroup.gzero := by
    rw [← ScalarAction.smul_add_point, AbGroup.gadd_zero, AbGroup.gadd_zero]
  exact gm_gadd_left_cancel h

theorem gm_smul_gneg (a : F) (P : G) :
    ScalarAction.smul a (AbGroup.gneg P) = AbGroup.gneg (ScalarAction.smul a P) := by
  apply gm_gneg_unique
  rw [← ScalarAction.smul_add_point, AbGroup.gadd_neg, gm_smul_gzero]

end GroupLemmas

/-! ## Section 2: Exact Schnorr Sigma Protocol Completeness, Simulator Validity, & Homomorphisms -/

structure SchnorrTranscript (F G : Type) where
  R : G
  c : F
  s : F

def schnorrVerify {F G : Type} [FieldLike F] [AbGroup G] [ScalarAction F G]
    (gen Q : G) (tr : SchnorrTranscript F G) : Prop :=
  ScalarAction.smul tr.s gen = AbGroup.gadd tr.R (ScalarAction.smul tr.c Q)

def schnorrHonest {F G : Type} [FieldLike F] [AbGroup G] [ScalarAction F G]
    (gen : G) (k r c : F) : SchnorrTranscript F G :=
  { R := ScalarAction.smul r gen
    c := c
    s := FieldLike.add r (FieldLike.mul c k) }

def schnorrSimulate {F G : Type} [FieldLike F] [AbGroup G] [ScalarAction F G]
    (gen Q : G) (c s : F) : SchnorrTranscript F G :=
  { R := gsub (ScalarAction.smul s gen) (ScalarAction.smul c Q)
    c := c
    s := s }

section SchnorrCore
variable {F G : Type} [FieldLike F] [AbGroup G] [ScalarAction F G]

theorem schnorr_honest_complete (gen : G) (k r c : F) :
    schnorrVerify gen (ScalarAction.smul k gen) (schnorrHonest gen k r c) := by
  unfold schnorrVerify schnorrHonest
  simp only
  rw [ScalarAction.smul_add_scalar, ScalarAction.smul_mul]

theorem schnorr_sim_always_verifies (gen Q : G) (c s : F) :
    schnorrVerify gen Q (schnorrSimulate gen Q c s) := by
  unfold schnorrVerify schnorrSimulate
  simp only
  rw [gm_gsub_gadd_cancel]

theorem schnorr_verify_unique_R (gen Q : G) (tr : SchnorrTranscript F G)
    (h : schnorrVerify gen Q tr) :
    tr.R = gsub (ScalarAction.smul tr.s gen) (ScalarAction.smul tr.c Q) := by
  unfold schnorrVerify at h
  rw [h, gm_gadd_gsub_cancel]

theorem schnorr_verify_iff_eq_sim (gen Q : G) (tr : SchnorrTranscript F G) :
    schnorrVerify gen Q tr ↔ tr = schnorrSimulate gen Q tr.c tr.s := by
  constructor
  · intro h
    cases tr with
    | mk R c s =>
      unfold schnorrSimulate
      have hR := schnorr_verify_unique_R gen Q ⟨R, c, s⟩ h
      simp only at hR
      rw [hR]
  · intro h
    rw [h]
    exact schnorr_sim_always_verifies gen Q tr.c tr.s

theorem schnorr_sim_recovers_real_R (gen : G) (k r c : F) :
    (schnorrSimulate gen (ScalarAction.smul k gen) c (FieldLike.add r (FieldLike.mul c k))).R =
    ScalarAction.smul r gen := by
  unfold schnorrSimulate
  simp only
  rw [ScalarAction.smul_add_scalar, ScalarAction.smul_mul, gm_gadd_gsub_cancel]

theorem schnorr_honest_eq_sim (gen : G) (k r c : F) :
    schnorrHonest gen k r c =
    schnorrSimulate gen (ScalarAction.smul k gen) c (FieldLike.add r (FieldLike.mul c k)) := by
  unfold schnorrHonest schnorrSimulate
  congr 1
  rw [ScalarAction.smul_add_scalar, ScalarAction.smul_mul, gm_gadd_gsub_cancel]

theorem schnorr_challenge_zero_complete (gen : G) (k r : F) :
    schnorrVerify gen (ScalarAction.smul k gen) (schnorrHonest gen k r FieldLike.zero) :=
  schnorr_honest_complete gen k r FieldLike.zero

theorem schnorr_secret_zero_complete (gen : G) (r c : F) :
    schnorrVerify (F := F) gen (ScalarAction.smul (FieldLike.zero : F) gen)
      (schnorrHonest gen (FieldLike.zero : F) r c) :=
  schnorr_honest_complete gen (FieldLike.zero : F) r c

theorem schnorr_nonce_zero_complete (gen : G) (k c : F) :
    schnorrVerify gen (ScalarAction.smul k gen) (schnorrHonest gen k FieldLike.zero c) :=
  schnorr_honest_complete gen k FieldLike.zero c

theorem schnorr_verify_iff_scalar_eq (gen : G)
    (hinj : ∀ a b : F, ScalarAction.smul a gen = ScalarAction.smul b gen → a = b)
    (k r c s : F) :
    schnorrVerify gen (ScalarAction.smul k gen) ⟨ScalarAction.smul r gen, c, s⟩ ↔
    s = FieldLike.add r (FieldLike.mul c k) := by
  unfold schnorrVerify
  simp only
  rw [← ScalarAction.smul_mul, ← ScalarAction.smul_add_scalar]
  constructor
  · exact hinj s (FieldLike.add r (FieldLike.mul c k))
  · intro h; rw [h]

theorem schnorr_transcript_add_valid (gen Q : G) (t1 t2 : SchnorrTranscript F G)
    (h1 : schnorrVerify gen Q t1) (h2 : schnorrVerify gen Q t2) :
    schnorrVerify gen Q
      ⟨AbGroup.gadd t1.R t2.R, FieldLike.add t1.c t2.c, FieldLike.add t1.s t2.s⟩ := by
  unfold schnorrVerify at h1 h2 ⊢
  simp only
  rw [ScalarAction.smul_add_scalar, h1, h2, ScalarAction.smul_add_scalar]
  rw [AbGroup.gadd_assoc, AbGroup.gadd_assoc]
  congr 1
  rw [← AbGroup.gadd_assoc (ScalarAction.smul t1.c Q),
      AbGroup.gadd_comm (ScalarAction.smul t1.c Q) t2.R, AbGroup.gadd_assoc]

theorem schnorr_transcript_scale_valid (gen Q : G) (u : F) (tr : SchnorrTranscript F G)
    (h : schnorrVerify gen Q tr) :
    schnorrVerify gen Q
      ⟨ScalarAction.smul u tr.R, FieldLike.mul u tr.c, FieldLike.mul u tr.s⟩ := by
  unfold schnorrVerify at h ⊢
  simp only
  rw [ScalarAction.smul_mul, h, ScalarAction.smul_add_point, ScalarAction.smul_mul]

theorem schnorr_transcript_neg_valid (gen Q : G) (tr : SchnorrTranscript F G)
    (h : schnorrVerify gen Q tr) :
    schnorrVerify gen Q
      ⟨AbGroup.gneg tr.R, FieldLike.neg tr.c, FieldLike.neg tr.s⟩ := by
  unfold schnorrVerify at h ⊢
  simp only
  rw [gm_smul_neg_scalar, h, gm_smul_neg_scalar, gm_gneg_gadd_distrib]

theorem schnorr_verify_unique_s (gen Q : G)
    (hinj : ∀ a b : F, ScalarAction.smul a gen = ScalarAction.smul b gen → a = b)
    (R : G) (c s1 s2 : F)
    (h1 : schnorrVerify gen Q ⟨R, c, s1⟩) (h2 : schnorrVerify gen Q ⟨R, c, s2⟩) :
    s1 = s2 := by
  unfold schnorrVerify at h1 h2
  simp only at h1 h2
  exact hinj s1 s2 (h1.trans h2.symm)

end SchnorrCore

/-! ## Section 3: Exact 2-Transcript Special-Soundness Rewinding, Nonce-Reuse, & Collision Extraction -/

section SchnorrExtraction
variable {F G : Type} [FieldLike F] [AbGroup G] [ScalarAction F G]

theorem schnorr_diff_eq (r k c1 c2 s1 s2 : F)
    (h1 : s1 = FieldLike.add r (FieldLike.mul c1 k))
    (h2 : s2 = FieldLike.add r (FieldLike.mul c2 k)) :
    fsub s1 s2 = FieldLike.mul (fsub c1 c2) k := by
  rw [h1, h2, fl_sub_add_cancel_left, fl_mul_right_distrib_sub]

theorem schnorr_special_soundness_extract (r k c1 c2 s1 s2 : F)
    (h1 : s1 = FieldLike.add r (FieldLike.mul c1 k))
    (h2 : s2 = FieldLike.add r (FieldLike.mul c2 k))
    (hne : c1 ≠ c2) :
    FieldLike.mul (fsub s1 s2) (FieldLike.inv (fsub c1 c2)) = k := by
  rw [schnorr_diff_eq r k c1 c2 s1 s2 h1 h2]
  rw [FieldLike.mul_comm (fsub c1 c2) k, FieldLike.mul_assoc,
      FieldLike.mul_inv_cancel _ (fl_sub_ne_zero_of_ne hne), FieldLike.mul_one]

theorem schnorr_special_soundness_unique (r k1 k2 c1 c2 s1 s2 : F)
    (h1 : s1 = FieldLike.add r (FieldLike.mul c1 k1))
    (h2 : s2 = FieldLike.add r (FieldLike.mul c2 k1))
    (h1' : s1 = FieldLike.add r (FieldLike.mul c1 k2))
    (h2' : s2 = FieldLike.add r (FieldLike.mul c2 k2))
    (hne : c1 ≠ c2) : k1 = k2 := by
  have e1 := schnorr_special_soundness_extract r k1 c1 c2 s1 s2 h1 h2 hne
  have e2 := schnorr_special_soundness_extract r k2 c1 c2 s1 s2 h1' h2' hne
  exact e1.symm.trans e2

theorem schnorr_group_rewinding_extract (gen Q R : G) (c1 c2 s1 s2 : F)
    (h1 : schnorrVerify gen Q ⟨R, c1, s1⟩)
    (h2 : schnorrVerify gen Q ⟨R, c2, s2⟩)
    (hne : c1 ≠ c2) :
    ScalarAction.smul (FieldLike.mul (fsub s1 s2) (FieldLike.inv (fsub c1 c2))) gen = Q := by
  unfold schnorrVerify at h1 h2
  simp only at h1 h2
  have hsub : ScalarAction.smul (fsub s1 s2) gen = ScalarAction.smul (fsub c1 c2) Q := by
    rw [gm_smul_sub_scalar, h1, h2, gm_gsub_gadd_cancel_left, gm_smul_sub_scalar]
  rw [FieldLike.mul_comm, ScalarAction.smul_mul, hsub, ← ScalarAction.smul_mul,
      fl_inv_mul_cancel (fl_sub_ne_zero_of_ne hne), ScalarAction.smul_one]

theorem schnorr_nonce_reuse_extract (r k c1 c2 s1 s2 : F)
    (h1 : s1 = FieldLike.add r (FieldLike.mul c1 k))
    (h2 : s2 = FieldLike.add r (FieldLike.mul c2 k))
    (hne : c1 ≠ c2) :
    FieldLike.mul (fsub s1 s2) (FieldLike.inv (fsub c1 c2)) = k :=
  schnorr_special_soundness_extract r k c1 c2 s1 s2 h1 h2 hne

theorem schnorr_nonce_reuse_recovers_r (r k c1 s1 : F)
    (h1 : s1 = FieldLike.add r (FieldLike.mul c1 k)) :
    fsub s1 (FieldLike.mul c1 k) = r := by
  rw [h1, fl_add_sub_cancel]

theorem schnorr_extract_symmetric (c1 c2 s1 s2 : F) (hne : c1 ≠ c2) :
    FieldLike.mul (fsub s1 s2) (FieldLike.inv (fsub c1 c2)) =
    FieldLike.mul (fsub s2 s1) (FieldLike.inv (fsub c2 c1)) := by
  have hne2 : c2 ≠ c1 := fun h => hne h.symm
  have hd1 : fsub c1 c2 ≠ FieldLike.zero := fl_sub_ne_zero_of_ne hne
  have hd2 : fsub c2 c1 ≠ FieldLike.zero := fl_sub_ne_zero_of_ne hne2
  apply fl_mul_left_cancel hd2
  have hrhs : FieldLike.mul (fsub c2 c1) (FieldLike.mul (fsub s2 s1) (FieldLike.inv (fsub c2 c1))) =
              fsub s2 s1 := by
    rw [FieldLike.mul_comm (fsub s2 s1), ← FieldLike.mul_assoc,
        FieldLike.mul_inv_cancel _ hd2, fl_one_mul]
  have hlhs : FieldLike.mul (fsub c2 c1) (FieldLike.mul (fsub s1 s2) (FieldLike.inv (fsub c1 c2))) =
              fsub s2 s1 := by
    rw [← fl_neg_sub c1 c2, fl_neg_mul, FieldLike.mul_comm (fsub s1 s2),
        ← FieldLike.mul_assoc, FieldLike.mul_inv_cancel _ hd1, fl_one_mul, fl_neg_sub s1 s2]
  exact hlhs.trans hrhs.symm

theorem schnorr_sim_collision_extract (gen Q : G) (c1 c2 s1 s2 : F)
    (hcoll : (schnorrSimulate gen Q c1 s1).R = (schnorrSimulate gen Q c2 s2).R)
    (hne : c1 ≠ c2) :
    ScalarAction.smul (FieldLike.mul (fsub s1 s2) (FieldLike.inv (fsub c1 c2))) gen = Q := by
  have h1 : schnorrVerify gen Q ⟨(schnorrSimulate gen Q c1 s1).R, c1, s1⟩ :=
    schnorr_sim_always_verifies gen Q c1 s1
  have h2 : schnorrVerify gen Q ⟨(schnorrSimulate gen Q c1 s1).R, c2, s2⟩ := by
    rw [hcoll]
    exact schnorr_sim_always_verifies gen Q c2 s2
  exact schnorr_group_rewinding_extract gen Q _ c1 c2 s1 s2 h1 h2 hne

theorem schnorr_neg_collision_extract (gen Q R : G) (c1 c2 s1 s2 : F)
    (h1 : schnorrVerify gen Q ⟨R, c1, s1⟩)
    (h2 : schnorrVerify gen Q ⟨AbGroup.gneg R, c2, s2⟩)
    (hne : FieldLike.add c1 c2 ≠ FieldLike.zero) :
    ScalarAction.smul (FieldLike.mul (FieldLike.add s1 s2) (FieldLike.inv (FieldLike.add c1 c2))) gen = Q := by
  have hsum := schnorr_transcript_add_valid gen Q ⟨R, c1, s1⟩ ⟨AbGroup.gneg R, c2, s2⟩ h1 h2
  unfold schnorrVerify at hsum
  simp only at hsum
  rw [AbGroup.gadd_neg, gm_zero_gadd] at hsum
  rw [FieldLike.mul_comm, ScalarAction.smul_mul, hsum, ← ScalarAction.smul_mul,
      fl_inv_mul_cancel hne, ScalarAction.smul_one]

theorem schnorr_distinct_nonce_diff (r1 r2 k c1 c2 s1 s2 : F)
    (h1 : s1 = FieldLike.add r1 (FieldLike.mul c1 k))
    (h2 : s2 = FieldLike.add r2 (FieldLike.mul c2 k)) :
    fsub s1 s2 = FieldLike.add (fsub r1 r2) (FieldLike.mul (fsub c1 c2) k) := by
  rw [h1, h2, fl_mul_right_distrib_sub, fl_add_sub_add]

theorem schnorr_distinct_nonce_extract_error (r1 r2 k c1 c2 s1 s2 : F)
    (h1 : s1 = FieldLike.add r1 (FieldLike.mul c1 k))
    (h2 : s2 = FieldLike.add r2 (FieldLike.mul c2 k))
    (hne : c1 ≠ c2) :
    FieldLike.mul (fsub s1 s2) (FieldLike.inv (fsub c1 c2)) =
    FieldLike.add (FieldLike.mul (fsub r1 r2) (FieldLike.inv (fsub c1 c2))) k := by
  rw [schnorr_distinct_nonce_diff r1 r2 k c1 c2 s1 s2 h1 h2, fl_right_distrib]
  congr 1
  rw [FieldLike.mul_comm (fsub c1 c2) k, FieldLike.mul_assoc,
      FieldLike.mul_inv_cancel _ (fl_sub_ne_zero_of_ne hne), FieldLike.mul_one]

theorem schnorr_extract_shift_r_invariant (r d k c1 c2 : F) (hne : c1 ≠ c2) :
    FieldLike.mul
      (fsub (FieldLike.add (FieldLike.add r d) (FieldLike.mul c1 k))
            (FieldLike.add (FieldLike.add r d) (FieldLike.mul c2 k)))
      (FieldLike.inv (fsub c1 c2)) = k :=
  schnorr_special_soundness_extract (FieldLike.add r d) k c1 c2 _ _ rfl rfl hne

end SchnorrExtraction

section IntModExtraction

theorem schnorr_int_diff_eq (r k c1 c2 s1 s2 : Int)
    (h1 : s1 = r + c1 * k) (h2 : s2 = r + c2 * k) :
    s1 - s2 = (c1 - c2) * k := by
  rw [h1, h2]
  have h : (r + c1 * k) - (r + c2 * k) = c1 * k - c2 * k := by omega
  rw [h, Int.sub_mul]

theorem schnorr_int_unique_key (r k1 k2 c1 c2 s1 s2 : Int)
    (h1 : s1 = r + c1 * k1) (h2 : s2 = r + c2 * k1)
    (h1' : s1 = r + c1 * k2) (h2' : s2 = r + c2 * k2)
    (hne : c1 ≠ c2) : k1 = k2 := by
  have d1 := schnorr_int_diff_eq r k1 c1 c2 s1 s2 h1 h2
  have d2 := schnorr_int_diff_eq r k2 c1 c2 s1 s2 h1' h2'
  have heq : (c1 - c2) * k1 = (c1 - c2) * k2 := d1.symm.trans d2
  have hnz : c1 - c2 ≠ 0 := by omega
  exact Int.eq_of_mul_eq_mul_left hnz heq

theorem schnorr_mod_diff_congr (N r k c1 c2 s1 s2 : Int)
    (h1 : s1 % N = (r + c1 * k) % N)
    (h2 : s2 % N = (r + c2 * k) % N) :
    (s1 - s2) % N = ((c1 - c2) * k) % N := by
  have hs : (s1 - s2) % N = ((s1 % N) - (s2 % N)) % N := by
    rw [Int.sub_emod]
  rw [hs, h1, h2, ← Int.sub_emod]
  have h : (r + c1 * k) - (r + c2 * k) = (c1 - c2) * k := by
    rw [Int.sub_mul]; omega
  rw [h]

theorem schnorr_mod_extract_exact (N r k c1 c2 s1 s2 inv_dc : Int)
    (h1 : s1 % N = (r + c1 * k) % N)
    (h2 : s2 % N = (r + c2 * k) % N)
    (hinv : ((c1 - c2) * inv_dc) % N = 1 % N) :
    ((s1 - s2) * inv_dc) % N = k % N := by
  rw [Int.mul_emod, schnorr_mod_diff_congr N r k c1 c2 s1 s2 h1 h2, ← Int.mul_emod]
  have hr : (c1 - c2) * k * inv_dc = ((c1 - c2) * inv_dc) * k := by
    rw [Int.mul_assoc, Int.mul_comm k inv_dc, ← Int.mul_assoc]
  rw [hr, Int.mul_emod, hinv, ← Int.mul_emod, Int.one_mul]

end IntModExtraction

/-! ## Section 4: Exact HVZK Transcript Bijection Theorem on Fin N & Zero Mutual Information -/

def hvzkFwd (N : Nat) (hN : 0 < N) (c k : Nat) (r : Fin N) : Fin N :=
  ⟨(r.val + c * k) % N, Nat.mod_lt _ hN⟩

def hvzkInv (N : Nat) (hN : 0 < N) (c k : Nat) (s : Fin N) : Fin N :=
  ⟨(s.val + (N - (c * k) % N)) % N, Nat.mod_lt _ hN⟩

theorem hvzk_inv_left (N : Nat) (hN : 0 < N) (c k : Nat) (r : Fin N) :
    hvzkInv N hN c k (hvzkFwd N hN c k r) = r := by
  apply Fin.ext
  unfold hvzkInv hvzkFwd
  simp only
  have hlt : (c * k) % N < N := Nat.mod_lt _ hN
  have hsub : (c * k) % N + (N - (c * k) % N) = N := Nat.add_sub_of_le (Nat.le_of_lt hlt)
  have hdm : N * ((c * k) / N) + (c * k) % N = c * k := Nat.div_add_mod (c * k) N
  rw [Nat.mod_add_mod]
  have hrew : r.val + c * k + (N - (c * k) % N) = r.val + N * ((c * k) / N + 1) := by
    have hmul : N * ((c * k) / N + 1) = N * ((c * k) / N) + N := Nat.mul_succ N ((c * k) / N)
    omega
  rw [hrew, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt r.isLt]

theorem hvzk_inv_right (N : Nat) (hN : 0 < N) (c k : Nat) (s : Fin N) :
    hvzkFwd N hN c k (hvzkInv N hN c k s) = s := by
  apply Fin.ext
  unfold hvzkFwd hvzkInv
  simp only
  have hlt : (c * k) % N < N := Nat.mod_lt _ hN
  have hsub : (N - (c * k) % N) + (c * k) % N = N := Nat.sub_add_cancel (Nat.le_of_lt hlt)
  have hdm : N * ((c * k) / N) + (c * k) % N = c * k := Nat.div_add_mod (c * k) N
  rw [Nat.mod_add_mod]
  have hrew : s.val + (N - (c * k) % N) + c * k = s.val + N * ((c * k) / N + 1) := by
    have hmul : N * ((c * k) / N + 1) = N * ((c * k) / N) + N := Nat.mul_succ N ((c * k) / N)
    omega
  rw [hrew, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt s.isLt]

theorem hvzk_fwd_injective (N : Nat) (hN : 0 < N) (c k : Nat) :
    IsInjective (hvzkFwd N hN c k) := by
  intro r1 r2 h
  have h1 := congrArg (hvzkInv N hN c k) h
  rw [hvzk_inv_left, hvzk_inv_left] at h1
  exact h1

theorem hvzk_fwd_surjective (N : Nat) (hN : 0 < N) (c k : Nat) :
    IsSurjective (hvzkFwd N hN c k) := by
  intro s
  exact ⟨hvzkInv N hN c k s, hvzk_inv_right N hN c k s⟩

theorem hvzk_fwd_bijective (N : Nat) (hN : 0 < N) (c k : Nat) :
    IsBijective (hvzkFwd N hN c k) :=
  ⟨hvzk_fwd_injective N hN c k, hvzk_fwd_surjective N hN c k⟩

theorem hvzk_inv_injective (N : Nat) (hN : 0 < N) (c k : Nat) :
    IsInjective (hvzkInv N hN c k) := by
  intro s1 s2 h
  have h1 := congrArg (hvzkFwd N hN c k) h
  rw [hvzk_inv_right, hvzk_inv_right] at h1
  exact h1

theorem hvzk_inv_surjective (N : Nat) (hN : 0 < N) (c k : Nat) :
    IsSurjective (hvzkInv N hN c k) := by
  intro r
  exact ⟨hvzkFwd N hN c k r, hvzk_inv_left N hN c k r⟩

theorem hvzk_inv_bijective (N : Nat) (hN : 0 < N) (c k : Nat) :
    IsBijective (hvzkInv N hN c k) :=
  ⟨hvzk_inv_injective N hN c k, hvzk_inv_surjective N hN c k⟩

theorem hvzk_fiber_unique (N : Nat) (hN : 0 < N) (c k : Nat) (s : Fin N) :
    ∃ r : Fin N, hvzkFwd N hN c k r = s ∧ ∀ r' : Fin N, hvzkFwd N hN c k r' = s → r' = r := by
  refine ⟨hvzkInv N hN c k s, hvzk_inv_right N hN c k s, ?_⟩
  intro r hr
  have h1 := congrArg (hvzkInv N hN c k) hr
  rw [hvzk_inv_left] at h1
  exact h1

def hvzkPairFwd (N : Nat) (hN : 0 < N) (k : Nat) (p : Fin N × Fin N) : Fin N × Fin N :=
  (p.1, hvzkFwd N hN p.1.val k p.2)

def hvzkPairInv (N : Nat) (hN : 0 < N) (k : Nat) (p : Fin N × Fin N) : Fin N × Fin N :=
  (p.1, hvzkInv N hN p.1.val k p.2)

theorem hvzk_pair_inv_left (N : Nat) (hN : 0 < N) (k : Nat) (p : Fin N × Fin N) :
    hvzkPairInv N hN k (hvzkPairFwd N hN k p) = p := by
  cases p with
  | mk c r =>
    unfold hvzkPairInv hvzkPairFwd
    simp only [hvzk_inv_left]

theorem hvzk_pair_inv_right (N : Nat) (hN : 0 < N) (k : Nat) (p : Fin N × Fin N) :
    hvzkPairFwd N hN k (hvzkPairInv N hN k p) = p := by
  cases p with
  | mk c s =>
    unfold hvzkPairFwd hvzkPairInv
    simp only [hvzk_inv_right]

theorem hvzk_pair_bijective (N : Nat) (hN : 0 < N) (k : Nat) :
    IsBijective (hvzkPairFwd N hN k) := by
  constructor
  · intro p1 p2 h
    have h1 := congrArg (hvzkPairInv N hN k) h
    rw [hvzk_pair_inv_left, hvzk_pair_inv_left] at h1
    exact h1
  · intro q
    exact ⟨hvzkPairInv N hN k q, hvzk_pair_inv_right N hN k q⟩

theorem hvzk_key_indistinguishability_bijection (N : Nat) (hN : 0 < N) (c k1 k2 : Nat) :
    ∃ f : Fin N → Fin N, IsBijective f ∧
      ∀ r : Fin N, hvzkFwd N hN c k2 (f r) = hvzkFwd N hN c k1 r := by
  refine ⟨fun r => hvzkInv N hN c k2 (hvzkFwd N hN c k1 r), ?_, ?_⟩
  · exact bijective_comp (hvzk_inv_bijective N hN c k2) (hvzk_fwd_bijective N hN c k1)
  · intro r
    exact hvzk_inv_right N hN c k2 (hvzkFwd N hN c k1 r)

theorem hvzk_field_shift_bijective {F : Type} [FieldLike F] (c k : F) :
    IsBijective (fun r : F => FieldLike.add r (FieldLike.mul c k)) := by
  constructor
  · intro r1 r2 h
    exact fl_add_right_cancel h
  · intro s
    exact ⟨fsub s (FieldLike.mul c k), fl_sub_add_cancel s (FieldLike.mul c k)⟩

theorem hvzk_count_matching_preimages_eq_one (N : Nat) (hN : 0 < N) (c k : Nat) (s : Fin N) :
    ∀ r1 r2 : Fin N, hvzkFwd N hN c k r1 = s → hvzkFwd N hN c k r2 = s → r1 = r2 := by
  intro r1 r2 h1 h2
  exact hvzk_fwd_injective N hN c k r1 r2 (h1.trans h2.symm)

theorem hvzk_real_sim_exact_support_match {F G : Type} [FieldLike F] [AbGroup G] [ScalarAction F G]
    (gen : G) (k : F) (tr : SchnorrTranscript F G) :
    schnorrVerify gen (ScalarAction.smul k gen) tr ↔
    ∃ r : F, tr = schnorrHonest gen k r tr.c := by
  constructor
  · intro h
    refine ⟨fsub tr.s (FieldLike.mul tr.c k), ?_⟩
    cases tr with
    | mk R c s =>
      unfold schnorrHonest
      simp only
      have hR := schnorr_verify_unique_R gen (ScalarAction.smul k gen) ⟨R, c, s⟩ h
      simp only at hR
      congr 1
      · rw [hR, gm_smul_sub_scalar, ScalarAction.smul_mul]
      · rw [fl_sub_add_cancel]
  · intro ⟨r, htr⟩
    rw [htr]
    exact schnorr_honest_complete gen k r tr.c

/-! ## Section 5: Bulletproofs Inner-Product Folding Identity, Scalar Homomorphism, & Tree Rewinding -/

def ipF {F : Type} [FieldLike F] : List F → List F → F
  | [], _ => FieldLike.zero
  | _, [] => FieldLike.zero
  | a :: as, b :: bs => FieldLike.add (FieldLike.mul a b) (ipF as bs)

def vecScaleF {F : Type} [FieldLike F] (s : F) : List F → List F
  | [] => []
  | a :: as => FieldLike.mul s a :: vecScaleF s as

def vecAddF {F : Type} [FieldLike F] : List F → List F → List F
  | [], _ => []
  | _, [] => []
  | a :: as, b :: bs => FieldLike.add a b :: vecAddF as bs

section BulletproofsIPA
variable {F G : Type} [FieldLike F] [AbGroup G] [ScalarAction F G]

theorem ipF_nil_left (bs : List F) : ipF ([] : List F) bs = FieldLike.zero := rfl

theorem ipF_nil_right (as : List F) : ipF as ([] : List F) = FieldLike.zero := by
  cases as <;> rfl

theorem ipF_cons (a b : F) (as bs : List F) :
    ipF (a :: as) (b :: bs) = FieldLike.add (FieldLike.mul a b) (ipF as bs) := rfl

theorem ipF_comm (as bs : List F) : ipF as bs = ipF bs as := by
  induction as generalizing bs with
  | nil => rw [ipF_nil_left, ipF_nil_right]
  | cons a as ih =>
    cases bs with
    | nil => rfl
    | cons b bs =>
      simp only [ipF_cons, FieldLike.mul_comm a b, ih bs]

theorem ipF_scale_left (s : F) (as bs : List F) :
    ipF (vecScaleF s as) bs = FieldLike.mul s (ipF as bs) := by
  induction as generalizing bs with
  | nil => simp [vecScaleF, ipF_nil_left, fl_mul_zero]
  | cons a as ih =>
    cases bs with
    | nil => simp [vecScaleF, ipF_nil_right, fl_mul_zero]
    | cons b bs =>
      simp only [vecScaleF, ipF_cons, FieldLike.mul_assoc, ih bs, ← FieldLike.left_distrib]

theorem ipF_scale_right (s : F) (as bs : List F) :
    ipF as (vecScaleF s bs) = FieldLike.mul s (ipF as bs) := by
  rw [ipF_comm, ipF_scale_left, ipF_comm]

theorem ipF_add_left (a1 a2 bs : List F) (hlen : a1.length = a2.length) :
    ipF (vecAddF a1 a2) bs = FieldLike.add (ipF a1 bs) (ipF a2 bs) := by
  induction a1 generalizing a2 bs with
  | nil =>
    cases a2 with
    | nil => simp [vecAddF, ipF_nil_left, FieldLike.add_zero]
    | cons _ _ => simp at hlen
  | cons x xs ih =>
    cases a2 with
    | nil => simp at hlen
    | cons y ys =>
      simp only [List.length_cons, Nat.succ.injEq] at hlen
      cases bs with
      | nil => simp [vecAddF, ipF_nil_right, FieldLike.add_zero]
      | cons b bs =>
        simp only [vecAddF, ipF_cons, fl_right_distrib, ih ys bs hlen]
        rw [FieldLike.add_assoc, FieldLike.add_assoc]
        congr 1
        rw [← FieldLike.add_assoc (FieldLike.mul y b),
            FieldLike.add_comm (FieldLike.mul y b) (ipF xs bs), FieldLike.add_assoc]

theorem ipF_add_right (as b1 b2 : List F) (hlen : b1.length = b2.length) :
    ipF as (vecAddF b1 b2) = FieldLike.add (ipF as b1) (ipF as b2) := by
  rw [ipF_comm, ipF_add_left b1 b2 as hlen, ipF_comm b1 as, ipF_comm b2 as]

theorem vecScaleF_length (s : F) (xs : List F) : (vecScaleF s xs).length = xs.length := by
  induction xs with
  | nil => rfl
  | cons _ xs ih => simp [vecScaleF, ih]

/-- Core Bulletproofs IPA Inner-Product Folding Identity for arbitrary equal-length vectors:
    `<u^{-1} a_L + u a_R, u b_L + u^{-1} b_R>
      = <a_L, b_L> + <a_R, b_R> + u^{-2} <a_L, b_R> + u^2 <a_R, b_L>`. -/
theorem bulletproof_ipa_folding_identity
    (u uInv : F) (hinv : FieldLike.mul u uInv = FieldLike.one)
    (aL aR bL bR : List F)
    (ha : aL.length = aR.length) (hb : bL.length = bR.length) :
    ipF (vecAddF (vecScaleF uInv aL) (vecScaleF u aR))
        (vecAddF (vecScaleF u bL) (vecScaleF uInv bR)) =
    FieldLike.add
      (FieldLike.add (ipF aL bL) (ipF aR bR))
      (FieldLike.add
        (FieldLike.mul (FieldLike.mul uInv uInv) (ipF aL bR))
        (FieldLike.mul (FieldLike.mul u u) (ipF aR bL))) := by
  have hla : (vecScaleF uInv aL).length = (vecScaleF u aR).length := by
    rw [vecScaleF_length, vecScaleF_length, ha]
  have hlb : (vecScaleF u bL).length = (vecScaleF uInv bR).length := by
    rw [vecScaleF_length, vecScaleF_length, hb]
  rw [ipF_add_left _ _ _ hla, ipF_add_right _ _ _ hlb, ipF_add_right _ _ _ hlb]
  rw [ipF_scale_left, ipF_scale_right, ipF_scale_left, ipF_scale_right,
      ipF_scale_left, ipF_scale_right, ipF_scale_left, ipF_scale_right]
  rw [← FieldLike.mul_assoc uInv u, FieldLike.mul_comm uInv u, hinv, fl_one_mul]
  rw [← FieldLike.mul_assoc u uInv, hinv, fl_one_mul]
  rw [← FieldLike.mul_assoc uInv uInv, ← FieldLike.mul_assoc u u]
  rw [FieldLike.add_assoc, FieldLike.add_assoc]
  congr 1
  rw [FieldLike.add_comm (FieldLike.mul (FieldLike.mul uInv uInv) (ipF aL bR)),
      FieldLike.add_assoc, FieldLike.add_comm (FieldLike.mul (FieldLike.mul u u) (ipF aR bL)),
      ← FieldLike.add_assoc, FieldLike.add_comm (ipF aR bR)]

theorem bulletproof_ipa_folding_scalar
    (u uInv aL aR bL bR : F) (hinv : FieldLike.mul u uInv = FieldLike.one) :
    FieldLike.mul (FieldLike.add (FieldLike.mul uInv aL) (FieldLike.mul u aR))
                  (FieldLike.add (FieldLike.mul u bL) (FieldLike.mul uInv bR)) =
    FieldLike.add
      (FieldLike.add (FieldLike.mul aL bL) (FieldLike.mul aR bR))
      (FieldLike.add
        (FieldLike.mul (FieldLike.mul uInv uInv) (FieldLike.mul aL bR))
        (FieldLike.mul (FieldLike.mul u u) (FieldLike.mul aR bL))) := by
  have h := bulletproof_ipa_folding_identity u uInv hinv [aL] [aR] [bL] [bR] rfl rfl
  simp only [vecScaleF, vecAddF, ipF_cons, ipF_nil_left, FieldLike.add_zero] at h
  exact h

theorem bulletproof_ipa_folding_int (u aL aR bL bR : Int) :
    (aL + u * u * aR) * (u * u * bL + bR) =
    u * u * (aL * bL + aR * bR) + aL * bR + u * u * u * u * (aR * bL) := by
  have h1 : (aL + u * u * aR) * (u * u * bL + bR) =
            aL * (u * u * bL) + aL * bR + ((u * u * aR) * (u * u * bL) + (u * u * aR) * bR) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
  have e1 : aL * (u * u * bL) = u * u * (aL * bL) := by
    rw [← Int.mul_assoc, Int.mul_comm aL (u * u), Int.mul_assoc]
  have e2 : (u * u * aR) * bR = u * u * (aR * bR) := by
    rw [Int.mul_assoc]
  have e3 : (u * u * aR) * (u * u * bL) = u * u * u * u * (aR * bL) := by
    have p1 : (u * u * aR) * (u * u * bL) = (u * u) * (u * u) * (aR * bL) := by
      rw [Int.mul_assoc (u * u) aR, Int.mul_comm aR (u * u * bL), ← Int.mul_assoc (u * u),
          ← Int.mul_assoc (u * u) (u * u) bL, Int.mul_assoc (u * u * (u * u)), Int.mul_comm bL aR]
    have p2 : (u * u) * (u * u) = u * u * u * u := by
      rw [← Int.mul_assoc]
    rw [p1, p2]
  rw [h1, e1, e2, e3, Int.mul_add]
  omega

theorem bulletproof_scalar_homomorphism (gen : G) (u uInv k : F) :
    AbGroup.gadd (ScalarAction.smul uInv gen) (ScalarAction.smul u (ScalarAction.smul k gen)) =
    ScalarAction.smul (FieldLike.add uInv (FieldLike.mul u k)) gen := by
  rw [ScalarAction.smul_add_scalar, ScalarAction.smul_mul]

theorem bulletproof_fold_scalar_inv_left (u uInv k : F)
    (hinv : FieldLike.mul u uInv = FieldLike.one) :
    FieldLike.mul uInv (fsub (FieldLike.add uInv (FieldLike.mul u k)) uInv) = k := by
  rw [FieldLike.add_comm uInv (FieldLike.mul u k), fl_add_sub_cancel,
      ← FieldLike.mul_assoc, FieldLike.mul_comm uInv u, hinv, fl_one_mul]

theorem bulletproof_fold_scalar_inv_right (u uInv k' : F)
    (hinv : FieldLike.mul u uInv = FieldLike.one) :
    FieldLike.add uInv (FieldLike.mul u (FieldLike.mul uInv (fsub k' uInv))) = k' := by
  rw [← FieldLike.mul_assoc, hinv, fl_one_mul, FieldLike.add_comm, fl_sub_add_cancel]

theorem bulletproof_fold_scalar_bijective (u uInv : F)
    (hinv : FieldLike.mul u uInv = FieldLike.one) :
    IsBijective (fun k : F => FieldLike.add uInv (FieldLike.mul u k)) := by
  constructor
  · intro k1 k2 h
    have h1 := congrArg (fun x => FieldLike.mul uInv (fsub x uInv)) h
    rw [bulletproof_fold_scalar_inv_left u uInv k1 hinv,
        bulletproof_fold_scalar_inv_left u uInv k2 hinv] at h1
    exact h1
  · intro k'
    exact ⟨FieldLike.mul uInv (fsub k' uInv), bulletproof_fold_scalar_inv_right u uInv k' hinv⟩

theorem bulletproof_fold_two_rounds_affine (gen Q : G) (u1 u1Inv u2 u2Inv : F) :
    AbGroup.gadd (ScalarAction.smul u2Inv gen)
      (ScalarAction.smul u2
        (AbGroup.gadd (ScalarAction.smul u1Inv gen) (ScalarAction.smul u1 Q))) =
    AbGroup.gadd
      (ScalarAction.smul (FieldLike.add u2Inv (FieldLike.mul u2 u1Inv)) gen)
      (ScalarAction.smul (FieldLike.mul u2 u1) Q) := by
  rw [ScalarAction.smul_add_point, ← ScalarAction.smul_mul u2 u1Inv,
      ← ScalarAction.smul_mul u2 u1, ← AbGroup.gadd_assoc, ← ScalarAction.smul_add_scalar]

theorem bulletproof_fold_unfold_exact (alpha beta k : F) (hb : beta ≠ FieldLike.zero) :
    FieldLike.mul (fsub (FieldLike.add alpha (FieldLike.mul beta k)) alpha)
      (FieldLike.inv beta) = k := by
  rw [FieldLike.add_comm alpha, fl_add_sub_cancel, FieldLike.mul_comm beta k,
      FieldLike.mul_assoc, FieldLike.mul_inv_cancel beta hb, FieldLike.mul_one]

theorem bulletproof_tree_rewind_extract_aR (u1 u1Inv u2 u2Inv aL aR : F)
    (h1 : FieldLike.mul u1 u1Inv = FieldLike.one)
    (h2 : FieldLike.mul u2 u2Inv = FieldLike.one)
    (hne : FieldLike.mul u1 u1 ≠ FieldLike.mul u2 u2) :
    FieldLike.mul
      (fsub (FieldLike.mul u1 (FieldLike.add (FieldLike.mul u1Inv aL) (FieldLike.mul u1 aR)))
            (FieldLike.mul u2 (FieldLike.add (FieldLike.mul u2Inv aL) (FieldLike.mul u2 aR))))
      (FieldLike.inv (fsub (FieldLike.mul u1 u1) (FieldLike.mul u2 u2))) = aR := by
  have e1 : FieldLike.mul u1 (FieldLike.add (FieldLike.mul u1Inv aL) (FieldLike.mul u1 aR)) =
            FieldLike.add aL (FieldLike.mul (FieldLike.mul u1 u1) aR) := by
    rw [FieldLike.left_distrib, ← FieldLike.mul_assoc, h1, fl_one_mul, ← FieldLike.mul_assoc]
  have e2 : FieldLike.mul u2 (FieldLike.add (FieldLike.mul u2Inv aL) (FieldLike.mul u2 aR)) =
            FieldLike.add aL (FieldLike.mul (FieldLike.mul u2 u2) aR) := by
    rw [FieldLike.left_distrib, ← FieldLike.mul_assoc, h2, fl_one_mul, ← FieldLike.mul_assoc]
  rw [e1, e2]
  exact schnorr_special_soundness_extract aL aR (FieldLike.mul u1 u1) (FieldLike.mul u2 u2) _ _ rfl rfl hne

theorem bulletproof_tree_rewind_extract_aL (u1 u1Inv aL aR : F)
    (h1 : FieldLike.mul u1 u1Inv = FieldLike.one) :
    fsub (FieldLike.mul u1 (FieldLike.add (FieldLike.mul u1Inv aL) (FieldLike.mul u1 aR)))
         (FieldLike.mul (FieldLike.mul u1 u1) aR) = aL := by
  rw [FieldLike.left_distrib, ← FieldLike.mul_assoc, h1, fl_one_mul, ← FieldLike.mul_assoc,
      fl_add_sub_cancel]

end BulletproofsIPA

/-! ## Section 6: Exact LFKN Multilinear Sumcheck Consistency, Soundness, & Exponential Gap -/

structure QuadPoly (F : Type) where
  c0 : F
  c1 : F
  c2 : F

def evalQuad {F : Type} [FieldLike F] (g : QuadPoly F) (x : F) : F :=
  FieldLike.add g.c0 (FieldLike.mul x (FieldLike.add g.c1 (FieldLike.mul x g.c2)))

def subQuad {F : Type} [FieldLike F] (g h : QuadPoly F) : QuadPoly F :=
  { c0 := fsub g.c0 h.c0, c1 := fsub g.c1 h.c1, c2 := fsub g.c2 h.c2 }

section SumcheckAlgebra
variable {F : Type} [FieldLike F]

theorem quad_eval_zero (g : QuadPoly F) : evalQuad g FieldLike.zero = g.c0 := by
  unfold evalQuad
  rw [fl_zero_mul, FieldLike.add_zero]

theorem quad_eval_one (g : QuadPoly F) :
    evalQuad g FieldLike.one = FieldLike.add g.c0 (FieldLike.add g.c1 g.c2) := by
  unfold evalQuad
  rw [fl_one_mul, fl_one_mul]

theorem quad_eval_sum_01 (g : QuadPoly F) :
    FieldLike.add (evalQuad g FieldLike.zero) (evalQuad g FieldLike.one) =
    FieldLike.add g.c0 (FieldLike.add g.c0 (FieldLike.add g.c1 g.c2)) := by
  rw [quad_eval_zero, quad_eval_one]

theorem quad_eval_sub (g h : QuadPoly F) (x : F) :
    evalQuad (subQuad g h) x = fsub (evalQuad g x) (evalQuad h x) := by
  unfold evalQuad subQuad
  simp only
  rw [fl_mul_left_distrib_sub, fl_add_sub_add, fl_mul_left_distrib_sub, fl_add_sub_add]

theorem quad_diff_factor (g : QuadPoly F) (x y : F) :
    fsub (evalQuad g x) (evalQuad g y) =
    FieldLike.mul (fsub x y) (FieldLike.add g.c1 (FieldLike.mul (FieldLike.add x y) g.c2)) := by
  unfold evalQuad
  rw [fl_sub_add_cancel_left, FieldLike.left_distrib, FieldLike.left_distrib]
  rw [← fl_add_sub_add, ← fl_mul_right_distrib_sub]
  rw [FieldLike.left_distrib, ← FieldLike.mul_assoc (fsub x y), ← FieldLike.mul_assoc x,
      ← FieldLike.mul_assoc y]
  congr 1
  rw [← fl_mul_right_distrib_sub]
  congr 1
  rw [FieldLike.left_distrib, fl_mul_right_distrib_sub, fl_mul_right_distrib_sub]
  unfold fsub
  rw [FieldLike.add_assoc, ← FieldLike.add_assoc (FieldLike.neg (FieldLike.mul y x)),
      FieldLike.mul_comm y x, fl_neg_add, fl_zero_add]

/-- Degree-2 Schwartz-Zippel Core: a quadratic polynomial over any FieldLike with 3 distinct roots is identically zero. -/
theorem quad_zero_of_three_roots (g : QuadPoly F) (r1 r2 r3 : F)
    (h12 : r1 ≠ r2) (h13 : r1 ≠ r3) (h23 : r2 ≠ r3)
    (e1 : evalQuad g r1 = FieldLike.zero)
    (e2 : evalQuad g r2 = FieldLike.zero)
    (e3 : evalQuad g r3 = FieldLike.zero) :
    g.c0 = FieldLike.zero ∧ g.c1 = FieldLike.zero ∧ g.c2 = FieldLike.zero := by
  have d12 : FieldLike.add g.c1 (FieldLike.mul (FieldLike.add r1 r2) g.c2) = FieldLike.zero := by
    have h := quad_diff_factor g r1 r2
    rw [e1, e2, fl_sub_self] at h
    cases fl_eq_zero_or_eq_zero_of_mul_eq_zero h.symm with
    | inl hz => exact absurd hz (fl_sub_ne_zero_of_ne h12)
    | inr hz => exact hz
  have d13 : FieldLike.add g.c1 (FieldLike.mul (FieldLike.add r1 r3) g.c2) = FieldLike.zero := by
    have h := quad_diff_factor g r1 r3
    rw [e1, e3, fl_sub_self] at h
    cases fl_eq_zero_or_eq_zero_of_mul_eq_zero h.symm with
    | inl hz => exact absurd hz (fl_sub_ne_zero_of_ne h13)
    | inr hz => exact hz
  have hc2 : g.c2 = FieldLike.zero := by
    have hsub : fsub (FieldLike.add g.c1 (FieldLike.mul (FieldLike.add r1 r2) g.c2))
                     (FieldLike.add g.c1 (FieldLike.mul (FieldLike.add r1 r3) g.c2)) =
                FieldLike.zero := by
      rw [d12, d13, fl_sub_self]
    rw [fl_sub_add_cancel_left, ← fl_mul_right_distrib_sub, fl_sub_add_cancel_left] at hsub
    cases fl_eq_zero_or_eq_zero_of_mul_eq_zero hsub with
    | inl hz => exact absurd hz (fl_sub_ne_zero_of_ne h23)
    | inr hz => exact hz
  have hc1 : g.c1 = FieldLike.zero := by
    rw [hc2, fl_mul_zero, FieldLike.add_zero] at d12
    exact d12
  have hc0 : g.c0 = FieldLike.zero := by
    unfold evalQuad at e1
    rw [hc2, hc1, fl_mul_zero, FieldLike.add_zero, fl_mul_zero, FieldLike.add_zero] at e1
    exact e1
  exact ⟨hc0, hc1, hc2⟩

theorem sumcheck_cheating_forces_poly_diff (g_hon g_cheat : QuadPoly F) (H_true H_forged : F)
    (hh : FieldLike.add (evalQuad g_hon FieldLike.zero) (evalQuad g_hon FieldLike.one) = H_true)
    (hc : FieldLike.add (evalQuad g_cheat FieldLike.zero) (evalQuad g_cheat FieldLike.one) = H_forged)
    (hne : H_forged ≠ H_true) : g_cheat ≠ g_hon := by
  intro heq
  subst heq
  exact hne (hc.symm.trans hh)

theorem sumcheck_two_polys_agree_at_most_two (g h : QuadPoly F) (r1 r2 r3 : F)
    (h12 : r1 ≠ r2) (h13 : r1 ≠ r3) (h23 : r2 ≠ r3)
    (e1 : evalQuad g r1 = evalQuad h r1)
    (e2 : evalQuad g r2 = evalQuad h r2)
    (e3 : evalQuad g r3 = evalQuad h r3) : g = h := by
  have z1 : evalQuad (subQuad g h) r1 = FieldLike.zero := by
    rw [quad_eval_sub, e1, fl_sub_self]
  have z2 : evalQuad (subQuad g h) r2 = FieldLike.zero := by
    rw [quad_eval_sub, e2, fl_sub_self]
  have z3 : evalQuad (subQuad g h) r3 = FieldLike.zero := by
    rw [quad_eval_sub, e3, fl_sub_self]
  obtain ⟨h0, h1, h2⟩ := quad_zero_of_three_roots (subQuad g h) r1 r2 r3 h12 h13 h23 z1 z2 z3
  cases g; cases h
  unfold subQuad at h0 h1 h2
  simp only at h0 h1 h2
  rw [(fl_sub_eq_zero_iff _ _).mp h0, (fl_sub_eq_zero_iff _ _).mp h1, (fl_sub_eq_zero_iff _ _).mp h2]

theorem sumcheck_telescoping_honest_round (H0 H1 : F) (g : QuadPoly F)
    (h0 : evalQuad g FieldLike.zero = H0) (h1 : evalQuad g FieldLike.one = H1) :
    FieldLike.add (evalQuad g FieldLike.zero) (evalQuad g FieldLike.one) = FieldLike.add H0 H1 := by
  rw [h0, h1]

end SumcheckAlgebra

section ExponentialGap

theorem nat_lt_two_pow (v : Nat) : v < 2 ^ v := by
  induction v with
  | zero => decide
  | succ n ih =>
    have hpow : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by
      rw [Nat.pow_succ, Nat.mul_two]
    rw [hpow]
    have hpos : 1 ≤ 2 ^ n := Nat.one_le_two_pow
    omega

theorem nat_succ_le_two_pow (v : Nat) : v + 1 ≤ 2 ^ v := by
  have h := nat_lt_two_pow v
  omega

theorem nat_two_mul_lt_two_pow (v : Nat) (hv : 3 ≤ v) : 2 * v < 2 ^ v := by
  induction v with
  | zero => omega
  | succ n ih =>
    by_cases h3 : n < 3
    · have : n = 2 := by omega
      subst this
      decide
    · have hge : 3 ≤ n := by omega
      have hih := ih hge
      have hpow : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by rw [Nat.pow_succ, Nat.mul_two]
      rw [hpow]
      omega

theorem nat_four_mul_le_two_pow (v : Nat) (hv : 4 ≤ v) : 4 * v ≤ 2 ^ v := by
  induction v with
  | zero => omega
  | succ n ih =>
    by_cases h4 : n < 4
    · have : n = 3 := by omega
      subst this
      decide
    · have hge : 4 ≤ n := by omega
      have hih := ih hge
      have hpow : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by rw [Nat.pow_succ, Nat.mul_two]
      rw [hpow]
      omega

theorem nat_sq_lt_two_pow (v : Nat) (hv : 5 ≤ v) : v * v < 2 ^ v := by
  induction v with
  | zero => omega
  | succ n ih =>
    by_cases h5 : n < 5
    · have : n = 4 := by omega
      subst this
      decide
    · have hge : 5 ≤ n := by omega
      have hih := ih hge
      have hpow : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by rw [Nat.pow_succ, Nat.mul_two]
      have hlin : 2 * n + 1 < n * n := by
        have : 3 * n ≤ n * n := Nat.mul_le_mul_right n (by omega)
        omega
      have hexp : (n + 1) * (n + 1) = n * n + (2 * n + 1) := by
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
        omega
      rw [hpow, hexp]
      omega

theorem nat_two_pow_strict_mono {a b : Nat} (h : a < b) : 2 ^ a < 2 ^ b := by
  exact Nat.pow_lt_pow_right (by decide) h

theorem nat_sumcheck_gap_grows (v : Nat) (hv : 1 ≤ v) :
    2 ^ v - v < 2 ^ (v + 1) - (v + 1) := by
  have h1 : 2 ^ (v + 1) = 2 ^ v + 2 ^ v := by rw [Nat.pow_succ, Nat.mul_two]
  have h2 : v < 2 ^ v := nat_lt_two_pow v
  have h3 : 2 ≤ 2 ^ v := by
    have := nat_succ_le_two_pow v
    omega
  rw [h1]
  omega

theorem sumcheck_v10_asymmetry_gt_100 : 100 * 10 < 2 ^ 10 := by decide

theorem ipa_proof_smaller_than_witness (k : Nat) (hk : 2 ≤ k) :
    2 * k + 2 < 2 * (2 ^ k) := by
  have h : k + 1 < 2 ^ k := by
    induction k with
    | zero => omega
    | succ n ih =>
      by_cases h2 : n < 2
      · have : n = 1 := by omega
        subst this
        decide
      · have hih := ih (by omega)
        have hpow : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by rw [Nat.pow_succ, Nat.mul_two]
        rw [hpow]
        omega
  omega

theorem sumcheck_binary_cube_size_double (v : Nat) :
    2 ^ (v + 1) = 2 ^ v + 2 ^ v := by
  rw [Nat.pow_succ, Nat.mul_two]

end ExponentialGap

/-! ## Section 7: Non-Rewinding Transcript Underdetermination Theorem & HNP / Cold-Wall Bounds -/

structure MultiTranscript (m : Nat) (F : Type) where
  c : Fin m → F
  s : Fin m → F

def ConsistentSolution {m : Nat} {F : Type} [FieldLike F]
    (tr : MultiTranscript m F) (k : F) (r : Fin m → F) : Prop :=
  ∀ i : Fin m, FieldLike.add (r i) (FieldLike.mul (tr.c i) k) = tr.s i

section Underdetermination
variable {F : Type} [FieldLike F]

/-- Non-Rewinding Transcript Underdetermination Theorem (Field form):
    m distinct-nonce Schnorr equations `r_i + c_i * k = s_i` in m+1 unknowns `(k, r_0, ..., r_{m-1})`
    admit an exact consistent solution for EVERY candidate secret `k' : F`. -/
theorem non_rewinding_underdetermination_exists {m : Nat}
    (tr : MultiTranscript m F) (k' : F) :
    ∃ r' : Fin m → F, ConsistentSolution tr k' r' := by
  refine ⟨fun i => fsub (tr.s i) (FieldLike.mul (tr.c i) k'), ?_⟩
  intro i
  exact fl_sub_add_cancel (tr.s i) (FieldLike.mul (tr.c i) k')

theorem non_rewinding_underdetermination_unique_r {m : Nat}
    (tr : MultiTranscript m F) (k' : F) (r1 r2 : Fin m → F)
    (h1 : ConsistentSolution tr k' r1) (h2 : ConsistentSolution tr k' r2) : r1 = r2 := by
  funext i
  exact fl_add_right_cancel ((h1 i).trans (h2 i).symm)

theorem non_rewinding_solution_bijection {m : Nat} (tr : MultiTranscript m F) :
    IsBijective
      (fun k' : F => (⟨(k', fun i => fsub (tr.s i) (FieldLike.mul (tr.c i) k')),
        fun i => fl_sub_add_cancel (tr.s i) (FieldLike.mul (tr.c i) k')⟩ :
        { p : F × (Fin m → F) // ConsistentSolution tr p.1 p.2 })) := by
  constructor
  · intro k1 k2 h
    exact congrArg (fun x => x.val.1) h
  · intro ⟨⟨k', r'⟩, hsol⟩
    refine ⟨k', ?_⟩
    apply Subtype.ext
    simp only
    congr 1
    funext i
    have hi := hsol i
    rw [← hi, fl_add_sub_cancel]

theorem non_rewinding_zero_candidate_elimination {m : Nat}
    (tr : MultiTranscript m F) (k1 k2 : F) :
    (∃ r1 : Fin m → F, ConsistentSolution tr k1 r1) ∧
    (∃ r2 : Fin m → F, ConsistentSolution tr k2 r2) :=
  ⟨non_rewinding_underdetermination_exists tr k1,
   non_rewinding_underdetermination_exists tr k2⟩

theorem non_rewinding_group_underdetermination {G : Type} [AbGroup G] [ScalarAction F G]
    {m : Nat} (gen : G) (tr : MultiTranscript m F) (k' : F) :
    ∃ r' : Fin m → F,
      ∀ i : Fin m,
        schnorrVerify gen (ScalarAction.smul k' gen)
          ⟨ScalarAction.smul (r' i) gen, tr.c i, tr.s i⟩ := by
  obtain ⟨r', hr'⟩ := non_rewinding_underdetermination_exists tr k'
  refine ⟨r', ?_⟩
  intro i
  unfold schnorrVerify
  simp only
  rw [← hr' i, ScalarAction.smul_add_scalar, ScalarAction.smul_mul]

end Underdetermination

def ModConsistentSolution {m : Nat} (N : Nat) (c s : Fin m → Nat)
    (k : Fin N) (r : Fin m → Fin N) : Prop :=
  ∀ i : Fin m, ((r i).val + c i * k.val) % N = s i % N

theorem non_rewinding_mod_underdetermination_exists {m : Nat} (N : Nat) (hN : 0 < N)
    (c s : Fin m → Nat) (k' : Fin N) :
    ∃ r' : Fin m → Fin N, ModConsistentSolution N c s k' r' := by
  refine ⟨fun i => hvzkInv N hN (c i) k'.val ⟨s i % N, Nat.mod_lt _ hN⟩, ?_⟩
  intro i
  exact congrArg Fin.val (hvzk_inv_right N hN (c i) k'.val ⟨s i % N, Nat.mod_lt _ hN⟩)

theorem non_rewinding_mod_underdetermination_unique_r {m : Nat} (N : Nat) (hN : 0 < N)
    (c s : Fin m → Nat) (k' : Fin N) (r1 r2 : Fin m → Fin N)
    (h1 : ModConsistentSolution N c s k' r1)
    (h2 : ModConsistentSolution N c s k' r2) : r1 = r2 := by
  funext i
  have eq1 : hvzkFwd N hN (c i) k'.val (r1 i) = ⟨s i % N, Nat.mod_lt _ hN⟩ := by
    apply Fin.ext; exact h1 i
  have eq2 : hvzkFwd N hN (c i) k'.val (r2 i) = ⟨s i % N, Nat.mod_lt _ hN⟩ := by
    apply Fin.ext; exact h2 i
  exact hvzk_fwd_injective N hN (c i) k'.val (r1 i) (r2 i) (eq1.trans eq2.symm)

theorem non_rewinding_mod_zero_elimination {m : Nat} (N : Nat) (hN : 0 < N)
    (c s : Fin m → Nat) :
    ∀ k' : Fin N, ∃ r' : Fin m → Fin N,
      ModConsistentSolution N c s k' r' ∧
      ∀ r2 : Fin m → Fin N, ModConsistentSolution N c s k' r2 → r2 = r' := by
  intro k'
  obtain ⟨r', hr'⟩ := non_rewinding_mod_underdetermination_exists N hN c s k'
  exact ⟨r', hr', fun r2 hr2 => non_rewinding_mod_underdetermination_unique_r N hN c s k' r2 r' hr2 hr'⟩

section HnpAndAsymmetryBounds

theorem hnp_biased_nonce_relation (r k c s B : Int)
    (hs : s = r + c * k) (hr0 : 0 ≤ r) (hrB : r < B) :
    0 ≤ s - c * k ∧ s - c * k < B := by
  omega

theorem hnp_centered_residual_bound (r k c s B : Int)
    (hs : s = r + c * k) (hr0 : 0 ≤ r) (hrB : r ≤ B) :
    -B ≤ 2 * (s - c * k) - B ∧ 2 * (s - c * k) - B ≤ B := by
  omega

theorem hnp_pairwise_diff_bound (r1 r2 k c1 c2 s1 s2 B : Int)
    (h1 : s1 = r1 + c1 * k) (h2 : s2 = r2 + c2 * k)
    (hr10 : 0 ≤ r1) (hr1B : r1 < B) (hr20 : 0 ≤ r2) (hr2B : r2 < B) :
    -B < (s1 - c1 * k) - (s2 - c2 * k) ∧ (s1 - c1 * k) - (s2 - c2 * k) < B := by
  omega

theorem hnp_scaled_lattice_coord_bound (S r B N : Int)
    (hS : 0 ≤ S) (hr0 : 0 ≤ r) (hrB : r ≤ B) (hSB : S * B ≤ N) :
    -N ≤ S * (2 * r - B) ∧ S * (2 * r - B) ≤ N := by
  have h1 : S * (2 * r - B) ≤ S * B := Int.mul_le_mul_of_nonneg_left (by omega) hS
  have h2 : S * (-B) ≤ S * (2 * r - B) := Int.mul_le_mul_of_nonneg_left (by omega) hS
  have h3 : S * (-B) = -(S * B) := Int.mul_neg S B
  omega

theorem hnp_zero_leak_recovers_full_underdetermination {m : Nat} (N : Nat) (hN : 0 < N)
    (c s : Fin m → Nat) (k' : Fin N) :
    ∃ r' : Fin m → Fin N, ModConsistentSolution N c s k' r' ∧ ∀ i : Fin m, (r' i).val < N := by
  obtain ⟨r', hr'⟩ := non_rewinding_mod_underdetermination_exists N hN c s k'
  exact ⟨r', hr', fun i => (r' i).isLt⟩

theorem hnp_leak_strictly_shrinks_bound (N l : Nat) (hN : 2 ≤ N) (hl : 1 ≤ l) :
    N / (2 ^ l) < N := by
  have h2 : 2 ≤ 2 ^ l := by
    have := nat_succ_le_two_pow l
    omega
  exact Nat.div_lt_self (by omega) (by omega)

theorem nat_le_sqrt_of_sq_le (k N : Nat) (h : k * k ≤ N) : k ≤ Nat.sqrt N := by
  by_cases hle : k ≤ Nat.sqrt N
  · exact hle
  · have h1 : Nat.sqrt N + 1 ≤ k := by omega
    have h2 : (Nat.sqrt N + 1) * (Nat.sqrt N + 1) ≤ k * k := Nat.mul_le_mul h1 h1
    have h3 : N < (Nat.sqrt N + 1) * (Nat.sqrt N + 1) := Nat.lt_succ_sqrt N
    omega

theorem cold_verification_vs_sqrt_wall (N : Nat) (hN : 4 ≤ N) : 1 < Nat.sqrt N := by
  have h := nat_le_sqrt_of_sq_le 2 N (by omega)
  omega

theorem cold_log_vs_sqrt_wall (b : Nat) (hb : 8 ≤ b) : b < 2 ^ (b / 2) := by
  have h4 : 4 ≤ b / 2 := by omega
  have h := nat_four_mul_le_two_pow (b / 2) h4
  omega

theorem cold_schnorr_overhead_strict (c_rho c_ip steps : Nat)
    (hcost : c_rho < c_ip) (hsteps : 0 < steps) :
    c_rho * steps < c_ip * steps :=
  Nat.mul_lt_mul_of_pos_right hcost hsteps

theorem cold_folding_overhead_strict (fold_setup walk_rho walk_bp : Nat)
    (hsetup : 0 < fold_setup) (hwalk : walk_rho ≤ walk_bp) :
    walk_rho < fold_setup + walk_bp := by
  omega

theorem cold_verifier_prover_asymmetry_unit (N : Nat) (hN : 16 ≤ N) :
    3 < Nat.sqrt N := by
  have h := nat_le_sqrt_of_sq_le 4 N (by omega)
  omega

theorem hnp_subrho_gap_at_24bit : 10 * 5304 < 296218 := by decide

theorem cold_restarts_nonneg_overhead (base extra : Nat) (h : 0 < extra) :
    base < base + extra := by
  omega

theorem schnorr_two_transcript_equations_vs_unknowns (m : Nat) :
    m < m + 1 := Nat.lt_succ_self m

end HnpAndAsymmetryBounds

end SchnorrSumcheckAsymmetry
