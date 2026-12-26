/-
Wave 89D: Silverman's Xedni Calculus, JKSSST Height Blowup, Generic Rank-r
Independence Wall, & Mestre-Nagao Algebra (PRIME-SILVERMAN-XEDNI-CALCULUS-HEIGHT-RANK-WALL-20261225)

Zero external dependencies (core Lean 4 v4.34.1 only), 0 sorry, standard axioms only.
-/

namespace SilvermanXedniHeightRankWall

-- ============================================================================
-- SECTION 1: Modular Congruence & Exact Xedni Global-to-Mod-p Relation Soundness
-- ============================================================================

def CongMod (N : Nat) (a b : Int) : Prop := (N : Int) ∣ (a - b)

theorem congMod_refl (N : Nat) (a : Int) : CongMod N a a := by
  unfold CongMod
  rw [Int.sub_self]
  exact Int.dvd_zero _

theorem congMod_symm {N : Nat} {a b : Int} (h : CongMod N a b) : CongMod N b a := by
  rcases h with ⟨k, hk⟩
  refine ⟨-k, ?_⟩
  rw [Int.mul_neg]
  omega

theorem congMod_trans {N : Nat} {a b c : Int} (h1 : CongMod N a b) (h2 : CongMod N b c) :
    CongMod N a c := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  refine ⟨k1 + k2, ?_⟩
  have : a - c = (a - b) + (b - c) := by omega
  rw [this, hk1, hk2, Int.mul_add]

theorem congMod_add {N : Nat} {a b c d : Int} (h1 : CongMod N a b) (h2 : CongMod N c d) :
    CongMod N (a + c) (b + d) := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  refine ⟨k1 + k2, ?_⟩
  have : (a + c) - (b + d) = (a - b) + (c - d) := by omega
  rw [this, hk1, hk2, Int.mul_add]

theorem congMod_sub {N : Nat} {a b c d : Int} (h1 : CongMod N a b) (h2 : CongMod N c d) :
    CongMod N (a - c) (b - d) := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  refine ⟨k1 - k2, ?_⟩
  have : (a - c) - (b - d) = (a - b) - (c - d) := by omega
  rw [this, hk1, hk2, Int.mul_sub]

theorem congMod_neg {N : Nat} {a b : Int} (h : CongMod N a b) : CongMod N (-a) (-b) := by
  rcases h with ⟨k, hk⟩
  refine ⟨-k, ?_⟩
  rw [Int.mul_neg]
  omega

theorem congMod_mul_left {N : Nat} (c : Int) {a b : Int} (h : CongMod N a b) :
    CongMod N (c * a) (c * b) := by
  rcases h with ⟨k, hk⟩
  refine ⟨c * k, ?_⟩
  calc
    c * a - c * b = c * (a - b) := by rw [Int.mul_sub]
    _ = c * ((N : Int) * k) := by rw [hk]
    _ = (N : Int) * (c * k) := by rw [← Int.mul_assoc, Int.mul_comm c (N : Int), Int.mul_assoc]

theorem congMod_mul_right {N : Nat} {a b : Int} (c : Int) (h : CongMod N a b) :
    CongMod N (a * c) (b * c) := by
  rw [Int.mul_comm a c, Int.mul_comm b c]
  exact congMod_mul_left c h

theorem congMod_mul {N : Nat} {a b c d : Int} (h1 : CongMod N a b) (h2 : CongMod N c d) :
    CongMod N (a * c) (b * d) :=
  congMod_trans (congMod_mul_right c h1) (congMod_mul_left b h2)

theorem congMod_zero_iff (N : Nat) (a : Int) : CongMod N a 0 ↔ (N : Int) ∣ a := by
  unfold CongMod
  rw [Int.sub_zero]

theorem congMod_of_eq {N : Nat} {a b : Int} (h : a = b) : CongMod N a b := by
  rw [h]
  exact congMod_refl N b

theorem congMod_add_zero_iff (N : Nat) (a b : Int) :
    CongMod N (a + b) 0 ↔ CongMod N b (-a) := by
  unfold CongMod
  have h : (a + b) - 0 = b - (-a) := by omega
  rw [h]

theorem congMod_mul_inv_cancel {N : Nat} {w s x : Int} (hinv : CongMod N (w * s) 1) :
    CongMod N (w * (s * x)) x := by
  have h1 : CongMod N ((w * s) * x) (1 * x) := congMod_mul_right x hinv
  rw [Int.mul_assoc, Int.one_mul] at h1
  exact h1

def dotInt : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | m :: ms, x :: xs => m * x + dotInt ms xs

def xedniLinComb : List Int → List Int → List Int → Int → Int
  | [], _, _, _ => 0
  | _, [], _, _ => 0
  | _, _, [], _ => 0
  | m :: ms, u :: us, v :: vs, k => m * (u + v * k) + xedniLinComb ms us vs k

theorem dotInt_nil_left (xs : List Int) : dotInt [] xs = 0 := rfl

theorem dotInt_nil_right (ms : List Int) : dotInt ms [] = 0 := by
  cases ms <;> rfl

theorem dotInt_cons (m x : Int) (ms xs : List Int) :
    dotInt (m :: ms) (x :: xs) = m * x + dotInt ms xs := rfl

theorem xedniLinComb_eq_split :
    ∀ (ms us vs : List Int) (k : Int),
      ms.length = us.length →
      us.length = vs.length →
      xedniLinComb ms us vs k = dotInt ms us + dotInt ms vs * k
  | [], [], [], _, _, _ => by simp [xedniLinComb, dotInt]
  | m :: ms, u :: us, v :: vs, k, h1, h2 => by
      simp only [List.length_cons, Nat.succ.injEq] at h1 h2
      have ih := xedniLinComb_eq_split ms us vs k h1 h2
      simp only [xedniLinComb, dotInt, ih]
      have hdist : m * (u + v * k) = m * u + (m * v) * k := by
        rw [Int.mul_add, Int.mul_assoc]
      have hadd : (m * v + dotInt ms vs) * k = (m * v) * k + dotInt ms vs * k := by
        rw [Int.add_mul]
      omega
  | [], _ :: _, _, _, h1, _ => by simp at h1
  | _ :: _, [], _, _, h1, _ => by simp at h1
  | _ :: _, _ :: _, [], _, _, h2 => by simp at h2

theorem xedni_global_to_modp_recovery_sound
    {N : Nat} {ms us vs : List Int} {k w : Int}
    (hlen1 : ms.length = us.length)
    (hlen2 : us.length = vs.length)
    (hrel : CongMod N (xedniLinComb ms us vs k) 0)
    (hinv : CongMod N (w * dotInt ms vs) 1) :
    CongMod N k (-(w * dotInt ms us)) := by
  rw [xedniLinComb_eq_split ms us vs k hlen1 hlen2] at hrel
  have h1 : CongMod N (dotInt ms vs * k) (-(dotInt ms us)) :=
    (congMod_add_zero_iff N (dotInt ms us) (dotInt ms vs * k)).mp hrel
  have h2 : CongMod N (w * (dotInt ms vs * k)) (w * (-(dotInt ms us))) :=
    congMod_mul_left w h1
  have h3 : CongMod N (w * (dotInt ms vs * k)) k := congMod_mul_inv_cancel hinv
  have h4 : CongMod N k (w * (-(dotInt ms us))) := congMod_trans (congMod_symm h3) h2
  have hneg : w * (-(dotInt ms us)) = -(w * dotInt ms us) := Int.mul_neg w (dotInt ms us)
  rw [hneg] at h4
  exact h4

theorem xedni_recovery_unique_mod_N
    {N : Nat} {ms us vs : List Int} {k1 k2 w : Int}
    (hlen1 : ms.length = us.length)
    (hlen2 : us.length = vs.length)
    (h1 : CongMod N (xedniLinComb ms us vs k1) 0)
    (h2 : CongMod N (xedniLinComb ms us vs k2) 0)
    (hinv : CongMod N (w * dotInt ms vs) 1) :
    CongMod N k1 k2 := by
  have hk1 := xedni_global_to_modp_recovery_sound hlen1 hlen2 h1 hinv
  have hk2 := xedni_global_to_modp_recovery_sound hlen1 hlen2 h2 hinv
  exact congMod_trans hk1 (congMod_symm hk2)

theorem nat_bezout (a b : Nat) : ∃ x y : Int, (Nat.gcd a b : Int) = (a : Int) * x + (b : Int) * y := by
  induction b using Nat.strongRecOn generalizing a with
  | ind b ih =>
      cases b with
      | zero => exact ⟨1, 0, by simp⟩
      | succ k =>
          have hlt : a % (k + 1) < k + 1 := Nat.mod_lt a (Nat.succ_pos k)
          rcases ih (a % (k + 1)) hlt (k + 1) with ⟨x, y, hxy⟩
          have hgcd : Nat.gcd a (k + 1) = Nat.gcd (k + 1) (a % (k + 1)) := by
            rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
          refine ⟨y, x - ((a / (k + 1) : Nat) : Int) * y, ?_⟩
          rw [hgcd, hxy]
          have hd : (k + 1) * (a / (k + 1)) + a % (k + 1) = a := Nat.div_add_mod a (k + 1)
          have hmod : ((a % (k + 1) : Nat) : Int) =
              (a : Int) - ((k + 1 : Nat) : Int) * ((a / (k + 1) : Nat) : Int) := by
            have hcast : (((k + 1) * (a / (k + 1)) + a % (k + 1) : Nat) : Int) = (a : Int) :=
              congrArg Int.ofNat hd
            rw [Int.natCast_add, Int.natCast_mul] at hcast
            omega
          rw [hmod, Int.sub_mul, Int.mul_sub, Int.mul_assoc]
          omega

theorem coprime_exists_mod_inv {N : Nat} {s : Int} (hcop : Nat.gcd s.natAbs N = 1) :
    ∃ w : Int, CongMod N (w * s) 1 := by
  rcases nat_bezout s.natAbs N with ⟨x, y, hxy⟩
  rw [hcop] at hxy
  cases hs : s with
  | ofNat m =>
      rw [hs] at hxy
      refine ⟨x, ?_⟩
      unfold CongMod
      refine ⟨-y, ?_⟩
      have hna : (Int.ofNat m).natAbs = m := rfl
      rw [hna] at hxy
      have hcast : Int.ofNat m = (m : Int) := rfl
      rw [hcast]
      have hc : x * (m : Int) = (m : Int) * x := Int.mul_comm _ _
      rw [Int.mul_neg, hc]
      omega
  | negSucc m =>
      rw [hs] at hxy
      refine ⟨-x, ?_⟩
      unfold CongMod
      refine ⟨-y, ?_⟩
      have hna : (Int.negSucc m).natAbs = m + 1 := rfl
      rw [hna] at hxy
      have hns : (-x) * Int.negSucc m = ((m + 1 : Nat) : Int) * x := by
        have heq : Int.negSucc m = -((m + 1 : Nat) : Int) := rfl
        rw [heq, Int.neg_mul, Int.mul_neg, Int.neg_neg, Int.mul_comm]
      rw [Int.mul_neg, hns]
      omega

theorem xedni_recovery_from_coprime
    {N : Nat} {ms us vs : List Int} {k1 k2 : Int}
    (hlen1 : ms.length = us.length)
    (hlen2 : us.length = vs.length)
    (h1 : CongMod N (xedniLinComb ms us vs k1) 0)
    (h2 : CongMod N (xedniLinComb ms us vs k2) 0)
    (hcop : Nat.gcd (dotInt ms vs).natAbs N = 1) :
    CongMod N k1 k2 := by
  rcases coprime_exists_mod_inv hcop with ⟨w, hw⟩
  exact xedni_recovery_unique_mod_N hlen1 hlen2 h1 h2 hw

theorem xedni_planted_37a1_collinear_dot (u1 u2 u3 u4 : Int) :
    dotInt [1, 1, 1, 0] [u1, u2, u3, u4] = u1 + u2 + u3 := by
  simp [dotInt]
  omega

theorem xedni_planted_37a1_collinear_recovery
    {N : Nat} {u1 u2 u3 u4 v1 v2 v3 v4 k w : Int}
    (hrel : CongMod N (xedniLinComb [1, 1, 1, 0] [u1, u2, u3, u4] [v1, v2, v3, v4] k) 0)
    (hinv : CongMod N (w * (v1 + v2 + v3)) 1) :
    CongMod N k (-(w * (u1 + u2 + u3))) := by
  have h1 : dotInt [1, 1, 1, 0] [u1, u2, u3, u4] = u1 + u2 + u3 :=
    xedni_planted_37a1_collinear_dot u1 u2 u3 u4
  have h2 : dotInt [1, 1, 1, 0] [v1, v2, v3, v4] = v1 + v2 + v3 :=
    xedni_planted_37a1_collinear_dot v1 v2 v3 v4
  have hs := xedni_global_to_modp_recovery_sound (N := N) (k := k) (w := w)
    (ms := [1, 1, 1, 0]) (us := [u1, u2, u3, u4]) (vs := [v1, v2, v3, v4])
    rfl rfl hrel (by rw [h2]; exact hinv)
  rw [h1] at hs
  exact hs

theorem xedni_double_rel_recovery
    {N : Nat} {u1 u2 u3 u4 v1 v2 v3 v4 k w : Int}
    (hrel : CongMod N (xedniLinComb [0, 2, 0, 1] [u1, u2, u3, u4] [v1, v2, v3, v4] k) 0)
    (hinv : CongMod N (w * (2 * v2 + v4)) 1) :
    CongMod N k (-(w * (2 * u2 + u4))) := by
  have hu : dotInt [0, 2, 0, 1] [u1, u2, u3, u4] = 2 * u2 + u4 := by simp [dotInt]
  have hv : dotInt [0, 2, 0, 1] [v1, v2, v3, v4] = 2 * v2 + v4 := by simp [dotInt]
  have hs := xedni_global_to_modp_recovery_sound (N := N) (k := k) (w := w)
    (ms := [0, 2, 0, 1]) (us := [u1, u2, u3, u4]) (vs := [v1, v2, v3, v4])
    rfl rfl hrel (by rw [hv]; exact hinv)
  rw [hu] at hs
  exact hs

theorem xedni_scale_relation {N : Nat} {ms us vs : List Int} {k c : Int}
    (hrel : CongMod N (xedniLinComb ms us vs k) 0) :
    CongMod N (c * xedniLinComb ms us vs k) 0 := by
  have h := congMod_mul_left c hrel
  rw [Int.mul_zero] at h
  exact h

-- ============================================================================
-- SECTION 2: Good-Prime Local-Obstruction Witness Theorem
-- ============================================================================

structure AddGroupLike (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  add_left_neg : ∀ a, add (neg a) a = zero
  add_right_neg : ∀ a, add a (neg a) = zero

structure AddHomLike {G H : Type} (gG : AddGroupLike G) (gH : AddGroupLike H) where
  toFun : G → H
  map_zero : toFun gG.zero = gH.zero
  map_add : ∀ a b, toFun (gG.add a b) = gH.add (toFun a) (toFun b)
  map_neg : ∀ a, toFun (gG.neg a) = gH.neg (toFun a)

theorem addGroup_left_cancel {G : Type} (gG : AddGroupLike G) {a b c : G}
    (h : gG.add a b = gG.add a c) : b = c := by
  have h1 := congrArg (gG.add (gG.neg a)) h
  rw [← gG.add_assoc, ← gG.add_assoc, gG.add_left_neg, gG.zero_add, gG.zero_add] at h1
  exact h1

theorem addGroup_right_cancel {G : Type} (gG : AddGroupLike G) {a b c : G}
    (h : gG.add a c = gG.add b c) : a = b := by
  have h1 := congrArg (fun x => gG.add x (gG.neg c)) h
  rw [gG.add_assoc, gG.add_assoc, gG.add_right_neg, gG.add_zero, gG.add_zero] at h1
  exact h1

theorem addGroup_neg_zero {G : Type} (gG : AddGroupLike G) : gG.neg gG.zero = gG.zero := by
  apply addGroup_right_cancel gG (c := gG.zero)
  rw [gG.add_left_neg, gG.zero_add]

theorem addGroup_neg_neg {G : Type} (gG : AddGroupLike G) (a : G) :
    gG.neg (gG.neg a) = a := by
  apply addGroup_right_cancel gG (c := gG.neg a)
  rw [gG.add_left_neg, gG.add_right_neg]

theorem addGroup_eq_neg_of_add_eq_zero {G : Type} (gG : AddGroupLike G) {a b : G}
    (h : gG.add a b = gG.zero) : a = gG.neg b := by
  apply addGroup_right_cancel gG (c := b)
  rw [h, gG.add_left_neg]

def idHom {G : Type} (gG : AddGroupLike G) : AddHomLike gG gG where
  toFun := id
  map_zero := rfl
  map_add _ _ := rfl
  map_neg _ := rfl

def compHom {G H K : Type} {gG : AddGroupLike G} {gH : AddGroupLike H} {gK : AddGroupLike K}
    (f2 : AddHomLike gH gK) (f1 : AddHomLike gG gH) : AddHomLike gG gK where
  toFun x := f2.toFun (f1.toFun x)
  map_zero := by rw [f1.map_zero, f2.map_zero]
  map_add a b := by rw [f1.map_add, f2.map_add]
  map_neg a := by rw [f1.map_neg, f2.map_neg]

def nsmulG {G : Type} (gG : AddGroupLike G) : Nat → G → G
  | 0, _ => gG.zero
  | n + 1, x => gG.add x (nsmulG gG n x)

def zsmulG {G : Type} (gG : AddGroupLike G) : Int → G → G
  | Int.ofNat n, x => nsmulG gG n x
  | Int.negSucc n, x => gG.neg (nsmulG gG (n + 1) x)

def linCombG {G : Type} (gG : AddGroupLike G) : List Int → List G → G
  | [], _ => gG.zero
  | _, [] => gG.zero
  | m :: ms, p :: ps => gG.add (zsmulG gG m p) (linCombG gG ms ps)

theorem nsmulG_zero {G : Type} (gG : AddGroupLike G) (x : G) :
    nsmulG gG 0 x = gG.zero := rfl

theorem nsmulG_one {G : Type} (gG : AddGroupLike G) (x : G) :
    nsmulG gG 1 x = x := by
  simp [nsmulG, gG.add_zero]

theorem zsmulG_zero {G : Type} (gG : AddGroupLike G) (x : G) :
    zsmulG gG 0 x = gG.zero := rfl

theorem zsmulG_one {G : Type} (gG : AddGroupLike G) (x : G) :
    zsmulG gG 1 x = x := nsmulG_one gG x

theorem zsmulG_neg_one {G : Type} (gG : AddGroupLike G) (x : G) :
    zsmulG gG (-1) x = gG.neg x := by
  show gG.neg (nsmulG gG 1 x) = gG.neg x
  rw [nsmulG_one]

theorem nsmulG_zero_elem {G : Type} (gG : AddGroupLike G) :
    ∀ n : Nat, nsmulG gG n gG.zero = gG.zero
  | 0 => rfl
  | n + 1 => by simp [nsmulG, nsmulG_zero_elem gG n, gG.zero_add]

theorem zsmulG_zero_elem {G : Type} (gG : AddGroupLike G) (m : Int) :
    zsmulG gG m gG.zero = gG.zero := by
  cases m with
  | ofNat n => exact nsmulG_zero_elem gG n
  | negSucc n =>
      show gG.neg (nsmulG gG (n + 1) gG.zero) = gG.zero
      rw [nsmulG_zero_elem gG (n + 1), addGroup_neg_zero]

theorem hom_nsmulG {G H : Type} {gG : AddGroupLike G} {gH : AddGroupLike H}
    (f : AddHomLike gG gH) :
    ∀ (n : Nat) (x : G), f.toFun (nsmulG gG n x) = nsmulG gH n (f.toFun x)
  | 0, _ => f.map_zero
  | n + 1, x => by
      simp only [nsmulG]
      rw [f.map_add, hom_nsmulG f n x]

theorem hom_zsmulG {G H : Type} {gG : AddGroupLike G} {gH : AddGroupLike H}
    (f : AddHomLike gG gH) (m : Int) (x : G) :
    f.toFun (zsmulG gG m x) = zsmulG gH m (f.toFun x) := by
  cases m with
  | ofNat n => exact hom_nsmulG f n x
  | negSucc n =>
      show f.toFun (gG.neg (nsmulG gG (n + 1) x)) = gH.neg (nsmulG gH (n + 1) (f.toFun x))
      rw [f.map_neg, hom_nsmulG f (n + 1) x]

theorem hom_linCombG {G H : Type} {gG : AddGroupLike G} {gH : AddGroupLike H}
    (f : AddHomLike gG gH) :
    ∀ (ms : List Int) (ps : List G),
      f.toFun (linCombG gG ms ps) = linCombG gH ms (ps.map f.toFun)
  | [], _ => by simp [linCombG, f.map_zero]
  | _ :: _, [] => by simp [linCombG, f.map_zero]
  | m :: ms, p :: ps => by
      simp only [linCombG, List.map_cons]
      rw [f.map_add, hom_zsmulG f m p, hom_linCombG f ms ps]

/-- Core Good-Prime Local-Obstruction Witness Theorem:
    if `red_q(x) ≠ 0` in `E(F_q)`, then `x ≠ 0` in `E(Q)`. -/
theorem good_prime_local_obstruction_witness {G H : Type}
    {gG : AddGroupLike G} {gH : AddGroupLike H}
    (red_q : AddHomLike gG gH) {x : G}
    (hne : red_q.toFun x ≠ gH.zero) :
    x ≠ gG.zero := by
  intro hx
  apply hne
  rw [hx, red_q.map_zero]

theorem good_prime_lincomb_obstruction {G H : Type}
    {gG : AddGroupLike G} {gH : AddGroupLike H}
    (red_q : AddHomLike gG gH) {ms : List Int} {ps : List G}
    (hne : linCombG gH ms (ps.map red_q.toFun) ≠ gH.zero) :
    linCombG gG ms ps ≠ gG.zero := by
  apply good_prime_local_obstruction_witness red_q
  rw [hom_linCombG]
  exact hne

theorem good_prime_relation_reduces_zero {G H : Type}
    {gG : AddGroupLike G} {gH : AddGroupLike H}
    (red_q : AddHomLike gG gH) {ms : List Int} {ps : List G}
    (hrel : linCombG gG ms ps = gG.zero) :
    linCombG gH ms (ps.map red_q.toFun) = gH.zero := by
  rw [← hom_linCombG, hrel, red_q.map_zero]

theorem multi_prime_exists_witness_obstruction {G : Type} {gG : AddGroupLike G}
    {ms : List Int} {ps : List G}
    (hw : ∃ (H : Type) (gH : AddGroupLike H) (red_q : AddHomLike gG gH),
      linCombG gH ms (ps.map red_q.toFun) ≠ gH.zero) :
    linCombG gG ms ps ≠ gG.zero := by
  rcases hw with ⟨_, _, red_q, hne⟩
  exact good_prime_lincomb_obstruction red_q hne

theorem finite_box_multi_prime_certification {G : Type} {gG : AddGroupLike G}
    (box : List (List Int)) (ps : List G)
    (hcert : ∀ ms ∈ box,
      ∃ (H : Type) (gH : AddGroupLike H) (red_q : AddHomLike gG gH),
        linCombG gH ms (ps.map red_q.toFun) ≠ gH.zero) :
    ∀ ms ∈ box, linCombG gG ms ps ≠ gG.zero := by
  intro ms hmem
  exact multi_prime_exists_witness_obstruction (hcert ms hmem)

theorem good_prime_comp_witness {G H K : Type}
    {gG : AddGroupLike G} {gH : AddGroupLike H} {gK : AddGroupLike K}
    (f2 : AddHomLike gH gK) (f1 : AddHomLike gG gH) {x : G}
    (hne : (compHom f2 f1).toFun x ≠ gK.zero) :
    x ≠ gG.zero :=
  good_prime_local_obstruction_witness (compHom f2 f1) hne

theorem good_prime_zsmul_obstruction {G H : Type}
    {gG : AddGroupLike G} {gH : AddGroupLike H}
    (red_q : AddHomLike gG gH) {m : Int} {p : G}
    (hne : zsmulG gH m (red_q.toFun p) ≠ gH.zero) :
    zsmulG gG m p ≠ gG.zero := by
  apply good_prime_local_obstruction_witness red_q
  rw [hom_zsmulG]
  exact hne

theorem linCombG_nil_left {G : Type} (gG : AddGroupLike G) (ps : List G) :
    linCombG gG [] ps = gG.zero := rfl

theorem linCombG_nil_right {G : Type} (gG : AddGroupLike G) (ms : List Int) :
    linCombG gG ms [] = gG.zero := by
  cases ms <;> rfl

theorem linCombG_all_zero {G : Type} (gG : AddGroupLike G) :
    ∀ (ms : List Int) (ps : List G),
      (∀ m ∈ ms, m = 0) → linCombG gG ms ps = gG.zero
  | [], _, _ => rfl
  | _ :: _, [], _ => rfl
  | m :: ms, p :: ps, hall => by
      have hm : m = 0 := hall m (List.Mem.head _)
      have hms : ∀ x ∈ ms, x = 0 := fun x hx => hall x (List.Mem.tail _ hx)
      simp only [linCombG, hm, zsmulG_zero, gG.zero_add]
      exact linCombG_all_zero gG ms ps hms

-- ============================================================================
-- SECTION 3: Z-Linear Independence Zero-Relation Wall
-- ============================================================================

def ZLinIndep {G : Type} (gG : AddGroupLike G) (ps : List G) : Prop :=
  ∀ ms : List Int, ms.length = ps.length → linCombG gG ms ps = gG.zero → ∀ m ∈ ms, m = 0

theorem zlinindep_empty {G : Type} (gG : AddGroupLike G) : ZLinIndep gG [] := by
  intro ms hlen _ m hm
  cases ms with
  | nil => cases hm
  | cons _ _ => simp at hlen

theorem zlinindep_zero_relation_all_zero {G : Type} {gG : AddGroupLike G} {ps : List G}
    (hind : ZLinIndep gG ps) {ms : List Int}
    (hlen : ms.length = ps.length)
    (hrel : linCombG gG ms ps = gG.zero) :
    ∀ m ∈ ms, m = 0 :=
  hind ms hlen hrel

theorem dotInt_eq_zero_of_all_zero :
    ∀ (ms xs : List Int), (∀ m ∈ ms, m = 0) → dotInt ms xs = 0
  | [], _, _ => rfl
  | _ :: _, [], _ => rfl
  | m :: ms, x :: xs, hall => by
      have hm : m = 0 := hall m (List.Mem.head _)
      have hms : ∀ y ∈ ms, y = 0 := fun y hy => hall y (List.Mem.tail _ hy)
      simp only [dotInt, hm, Int.zero_mul, Int.zero_add]
      exact dotInt_eq_zero_of_all_zero ms xs hms

theorem xedniLinComb_eq_zero_of_all_zero :
    ∀ (ms us vs : List Int) (k : Int),
      (∀ m ∈ ms, m = 0) → xedniLinComb ms us vs k = 0
  | [], _, _, _, _ => rfl
  | _ :: _, [], _, _, _ => rfl
  | _ :: _, _ :: _, [], _, _ => rfl
  | m :: ms, u :: us, v :: vs, k, hall => by
      have hm : m = 0 := hall m (List.Mem.head _)
      have hms : ∀ y ∈ ms, y = 0 := fun y hy => hall y (List.Mem.tail _ hy)
      simp only [xedniLinComb, hm, Int.zero_mul, Int.zero_add]
      exact xedniLinComb_eq_zero_of_all_zero ms us vs k hms

theorem zlinindep_forces_sv_zero {G : Type} {gG : AddGroupLike G} {ps : List G}
    (hind : ZLinIndep gG ps) {ms vs : List Int}
    (hlen : ms.length = ps.length)
    (hrel : linCombG gG ms ps = gG.zero) :
    dotInt ms vs = 0 :=
  dotInt_eq_zero_of_all_zero ms vs (hind ms hlen hrel)

theorem zlinindep_forces_su_zero {G : Type} {gG : AddGroupLike G} {ps : List G}
    (hind : ZLinIndep gG ps) {ms us : List Int}
    (hlen : ms.length = ps.length)
    (hrel : linCombG gG ms ps = gG.zero) :
    dotInt ms us = 0 :=
  dotInt_eq_zero_of_all_zero ms us (hind ms hlen hrel)

theorem zlinindep_gcd_sv_eq_N {G : Type} {gG : AddGroupLike G} {ps : List G}
    (hind : ZLinIndep gG ps) {ms vs : List Int} (N : Nat)
    (hlen : ms.length = ps.length)
    (hrel : linCombG gG ms ps = gG.zero) :
    Nat.gcd (dotInt ms vs).natAbs N = N := by
  rw [zlinindep_forces_sv_zero hind hlen hrel]
  exact Nat.gcd_zero_left N

theorem zlinindep_not_coprime {G : Type} {gG : AddGroupLike G} {ps : List G}
    (hind : ZLinIndep gG ps) {ms vs : List Int} {N : Nat} (hN : 1 < N)
    (hlen : ms.length = ps.length)
    (hrel : linCombG gG ms ps = gG.zero) :
    Nat.gcd (dotInt ms vs).natAbs N ≠ 1 := by
  rw [zlinindep_gcd_sv_eq_N hind N hlen hrel]
  omega

theorem zlinindep_no_mod_inv {G : Type} {gG : AddGroupLike G} {ps : List G}
    (hind : ZLinIndep gG ps) {ms vs : List Int} {N : Nat} (hN : 1 < N)
    (hlen : ms.length = ps.length)
    (hrel : linCombG gG ms ps = gG.zero) :
    ¬ ∃ w : Int, CongMod N (w * dotInt ms vs) 1 := by
  rintro ⟨w, hw⟩
  rw [zlinindep_forces_sv_zero hind hlen hrel, Int.mul_zero] at hw
  rcases hw with ⟨q, hq⟩
  have h1 : (N : Int) * q = -1 := by omega
  have habs : ((N : Int) * q).natAbs = 1 := by rw [h1]; rfl
  rw [Int.natAbs_mul, Int.natAbs_natCast] at habs
  have hle : N ≤ N * q.natAbs := by
    cases hq0 : q.natAbs with
    | zero => rw [hq0, Nat.mul_zero] at habs; omega
    | succ k => exact Nat.le_mul_of_pos_right N (Nat.succ_pos k)
  omega

theorem zlinindep_zero_linear_equations_on_k {G : Type} {gG : AddGroupLike G} {ps : List G}
    (hind : ZLinIndep gG ps) {ms us vs : List Int} (N : Nat)
    (hlen : ms.length = ps.length)
    (hrel : linCombG gG ms ps = gG.zero) :
    ∀ k : Int, CongMod N (xedniLinComb ms us vs k) 0 := by
  intro k
  rw [xedniLinComb_eq_zero_of_all_zero ms us vs k (hind ms hlen hrel)]
  exact congMod_refl N 0

theorem zlinindep_no_nontrivial_relation {G : Type} {gG : AddGroupLike G} {ps : List G}
    (hind : ZLinIndep gG ps) {ms : List Int}
    (hlen : ms.length = ps.length)
    (hnontriv : ∃ m ∈ ms, m ≠ 0) :
    linCombG gG ms ps ≠ gG.zero := by
  intro hrel
  rcases hnontriv with ⟨m, hm, hne⟩
  exact hne (hind ms hlen hrel m hm)

theorem dependent_implies_not_zlinindep {G : Type} {gG : AddGroupLike G} {ps : List G}
    {ms : List Int} (hlen : ms.length = ps.length)
    (hrel : linCombG gG ms ps = gG.zero)
    (hnontriv : ∃ m ∈ ms, m ≠ 0) :
    ¬ ZLinIndep gG ps := by
  intro hind
  exact zlinindep_no_nontrivial_relation hind hlen hnontriv hrel

theorem zlinindep_tail {G : Type} {gG : AddGroupLike G} {p : G} {ps : List G}
    (hind : ZLinIndep gG (p :: ps)) : ZLinIndep gG ps := by
  intro ms hlen hrel m hm
  have h1 : (0 :: ms).length = (p :: ps).length := by simp [hlen]
  have h2 : linCombG gG (0 :: ms) (p :: ps) = gG.zero := by
    simp only [linCombG, zsmulG_zero, gG.zero_add]
    exact hrel
  exact hind (0 :: ms) h1 h2 m (List.Mem.tail 0 hm)

theorem zlinindep_head_nontorsion {G : Type} {gG : AddGroupLike G} {p : G} {ps : List G}
    (hind : ZLinIndep gG (p :: ps)) {m : Int} (hm : m ≠ 0) :
    zsmulG gG m p ≠ gG.zero := by
  intro hz
  let zeros : List Int := List.replicate ps.length 0
  have hz_all : ∀ x ∈ zeros, x = 0 := by
    intro x hx
    exact List.eq_of_mem_replicate hx
  have hlen : (m :: zeros).length = (p :: ps).length := by simp [zeros]
  have hcomb : linCombG gG (m :: zeros) (p :: ps) = gG.zero := by
    simp only [linCombG, hz, linCombG_all_zero gG zeros ps hz_all, gG.zero_add]
  exact hm (hind (m :: zeros) hlen hcomb m (List.Mem.head _))

theorem zlinindep_singleton_iff {G : Type} {gG : AddGroupLike G} {p : G} :
    ZLinIndep gG [p] ↔ ∀ m : Int, zsmulG gG m p = gG.zero → m = 0 := by
  constructor
  · intro hind m hz
    by_cases hm : m = 0
    · exact hm
    · exact False.elim (zlinindep_head_nontorsion hind hm hz)
  · intro h ms hlen hrel x hx
    cases ms with
    | nil => simp at hlen
    | cons m rest =>
        cases rest with
        | nil =>
            simp only [linCombG, gG.add_zero] at hrel
            have hm0 := h m hrel
            cases hx with
            | head => exact hm0
            | tail _ hnil => cases hnil
        | cons _ _ => simp at hlen

theorem zlinindep_of_hom_image {G H : Type} {gG : AddGroupLike G} {gH : AddGroupLike H}
    (f : AddHomLike gG gH) {ps : List G}
    (hind : ZLinIndep gH (ps.map f.toFun)) :
    ZLinIndep gG ps := by
  intro ms hlen hrel
  have hlen' : ms.length = (ps.map f.toFun).length := by simp [hlen]
  have hrel' : linCombG gH ms (ps.map f.toFun) = gH.zero :=
    good_prime_relation_reduces_zero f hrel
  exact hind ms hlen' hrel'

theorem zlinindep_pair_distinct {G : Type} {gG : AddGroupLike G} {p1 p2 : G}
    (hind : ZLinIndep gG [p1, p2]) : p1 ≠ p2 := by
  intro heq
  have hcomb : linCombG gG [1, -1] [p1, p2] = gG.zero := by
    simp only [linCombG, zsmulG_one, zsmulG_neg_one, gG.add_zero, heq, gG.add_right_neg]
  have h1 : (1 : Int) = 0 := hind [1, -1] rfl hcomb 1 (List.Mem.head _)
  omega

theorem zlinindep_pair_ne_neg {G : Type} {gG : AddGroupLike G} {p1 p2 : G}
    (hind : ZLinIndep gG [p1, p2]) : p1 ≠ gG.neg p2 := by
  intro heq
  have hcomb : linCombG gG [1, 1] [p1, p2] = gG.zero := by
    simp only [linCombG, zsmulG_one, gG.add_zero, heq, gG.add_left_neg]
  have h1 : (1 : Int) = 0 := hind [1, 1] rfl hcomb 1 (List.Mem.head _)
  omega

theorem zlinindep_head_ne_zero {G : Type} {gG : AddGroupLike G} {p : G} {ps : List G}
    (hind : ZLinIndep gG (p :: ps)) : p ≠ gG.zero := by
  have h := zlinindep_head_nontorsion hind (m := 1) (by omega)
  rw [zsmulG_one] at h
  exact h

-- ============================================================================
-- SECTION 4: General-Weierstrass Invariants & Exact Weight-12 Discriminant Scaling
-- ============================================================================

def b2 (a1 a2 : Int) : Int := a1 ^ 2 + 4 * a2

def b4 (a1 a3 a4 : Int) : Int := 2 * a4 + a1 * a3

def b6 (a3 a6 : Int) : Int := a3 ^ 2 + 4 * a6

def b8 (a1 a2 a3 a4 a6 : Int) : Int :=
  a1 ^ 2 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 ^ 2 - a4 ^ 2

def c4 (a1 a2 a3 a4 : Int) : Int := (b2 a1 a2) ^ 2 - 24 * b4 a1 a3 a4

def c6 (a1 a2 a3 a4 a6 : Int) : Int :=
  -(b2 a1 a2) ^ 3 + 36 * b2 a1 a2 * b4 a1 a3 a4 - 216 * b6 a3 a6

def disc (a1 a2 a3 a4 a6 : Int) : Int :=
  -(b2 a1 a2) ^ 2 * b8 a1 a2 a3 a4 a6
  - 8 * (b4 a1 a3 a4) ^ 3
  - 27 * (b6 a3 a6) ^ 2
  + 9 * b2 a1 a2 * b4 a1 a3 a4 * b6 a3 a6

def evalWeierstrass (a1 a2 a3 a4 a6 x y : Int) : Int :=
  y ^ 2 + a1 * x * y + a3 * y - (x ^ 3 + a2 * x ^ 2 + a4 * x + a6)

private theorem int_pow2 (x : Int) : x ^ 2 = x * x := by
  simp [Int.pow_succ, Int.pow_zero]

private theorem int_pow3 (x : Int) : x ^ 3 = x * x * x := by
  simp [Int.pow_succ, Int.pow_zero]

private theorem int_pow4 (x : Int) : x ^ 4 = x * x * x * x := by
  simp [Int.pow_succ, Int.pow_zero]

private theorem int_pow6 (x : Int) : x ^ 6 = x * x * x * x * x * x := by
  simp [Int.pow_succ, Int.pow_zero]

private theorem int_pow8 (x : Int) : x ^ 8 = x ^ 4 * x ^ 4 := by
  rw [← Int.pow_add]

private theorem int_pow12 (x : Int) : x ^ 12 = x ^ 4 * x ^ 8 := by
  rw [← Int.pow_add]

theorem int_mul_pow (a b : Int) : ∀ n : Nat, (a * b) ^ n = a ^ n * b ^ n
  | 0 => by simp
  | n + 1 => by
      rw [Int.pow_succ, int_mul_pow a b n, Int.pow_succ, Int.pow_succ]
      have h1 : a ^ n * b ^ n * (a * b) = (a ^ n * a) * (b ^ n * b) := by
        calc
          a ^ n * b ^ n * (a * b) = a ^ n * (b ^ n * (a * b)) := Int.mul_assoc _ _ _
          _ = a ^ n * ((b ^ n * a) * b) := by rw [← Int.mul_assoc (b ^ n) a b]
          _ = a ^ n * ((a * b ^ n) * b) := by rw [Int.mul_comm (b ^ n) a]
          _ = a ^ n * (a * (b ^ n * b)) := by rw [Int.mul_assoc a (b ^ n) b]
          _ = (a ^ n * a) * (b ^ n * b) := by rw [← Int.mul_assoc]
      exact h1

theorem int_pow_mul (a : Int) (m : Nat) : ∀ n : Nat, (a ^ m) ^ n = a ^ (m * n)
  | 0 => by simp
  | n + 1 => by
      rw [Int.pow_succ, int_pow_mul a m n, Nat.mul_succ, Int.pow_add]

theorem b2_scale (u a1 a2 : Int) :
    b2 (u * a1) (u ^ 2 * a2) = u ^ 2 * b2 a1 a2 := by
  unfold b2
  rw [int_mul_pow u a1 2, Int.mul_add]
  have h : 4 * (u ^ 2 * a2) = u ^ 2 * (4 * a2) := by
    rw [← Int.mul_assoc, Int.mul_comm 4 (u ^ 2), Int.mul_assoc]
  rw [h]

theorem b4_scale (u a1 a3 a4 : Int) :
    b4 (u * a1) (u ^ 3 * a3) (u ^ 4 * a4) = u ^ 4 * b4 a1 a3 a4 := by
  unfold b4
  rw [Int.mul_add]
  have h1 : 2 * (u ^ 4 * a4) = u ^ 4 * (2 * a4) := by
    rw [← Int.mul_assoc, Int.mul_comm 2 (u ^ 4), Int.mul_assoc]
  have h2 : u * a1 * (u ^ 3 * a3) = u ^ 4 * (a1 * a3) := by
    have hu : u * u ^ 3 = u ^ 4 := by
      rw [Int.mul_comm u (u ^ 3), ← Int.pow_succ]
    calc
      u * a1 * (u ^ 3 * a3) = u * (a1 * (u ^ 3 * a3)) := Int.mul_assoc _ _ _
      _ = u * ((a1 * u ^ 3) * a3) := by rw [← Int.mul_assoc a1 (u ^ 3) a3]
      _ = u * ((u ^ 3 * a1) * a3) := by rw [Int.mul_comm a1 (u ^ 3)]
      _ = u * (u ^ 3 * (a1 * a3)) := by rw [Int.mul_assoc (u ^ 3) a1 a3]
      _ = (u * u ^ 3) * (a1 * a3) := by rw [← Int.mul_assoc]
      _ = u ^ 4 * (a1 * a3) := by rw [hu]
  rw [h1, h2]

theorem b6_scale (u a3 a6 : Int) :
    b6 (u ^ 3 * a3) (u ^ 6 * a6) = u ^ 6 * b6 a3 a6 := by
  unfold b6
  rw [int_mul_pow (u ^ 3) a3 2, int_pow_mul u 3 2, Int.mul_add]
  have h : 4 * (u ^ 6 * a6) = u ^ 6 * (4 * a6) := by
    rw [← Int.mul_assoc, Int.mul_comm 4 (u ^ 6), Int.mul_assoc]
  rw [h]

theorem b8_scale (u a1 a2 a3 a4 a6 : Int) :
    b8 (u * a1) (u ^ 2 * a2) (u ^ 3 * a3) (u ^ 4 * a4) (u ^ 6 * a6) =
      u ^ 8 * b8 a1 a2 a3 a4 a6 := by
  unfold b8
  have t1 : (u * a1) ^ 2 * (u ^ 6 * a6) = u ^ 8 * (a1 ^ 2 * a6) := by
    rw [int_mul_pow u a1 2]
    have hu : u ^ 2 * u ^ 6 = u ^ 8 := by rw [← Int.pow_add]
    calc
      u ^ 2 * a1 ^ 2 * (u ^ 6 * a6) = u ^ 2 * (a1 ^ 2 * (u ^ 6 * a6)) := Int.mul_assoc _ _ _
      _ = u ^ 2 * ((a1 ^ 2 * u ^ 6) * a6) := by rw [← Int.mul_assoc (a1 ^ 2)]
      _ = u ^ 2 * ((u ^ 6 * a1 ^ 2) * a6) := by rw [Int.mul_comm (a1 ^ 2) (u ^ 6)]
      _ = u ^ 2 * (u ^ 6 * (a1 ^ 2 * a6)) := by rw [Int.mul_assoc (u ^ 6)]
      _ = (u ^ 2 * u ^ 6) * (a1 ^ 2 * a6) := by rw [← Int.mul_assoc]
      _ = u ^ 8 * (a1 ^ 2 * a6) := by rw [hu]
  have t2 : 4 * (u ^ 2 * a2) * (u ^ 6 * a6) = u ^ 8 * (4 * a2 * a6) := by
    have hu : u ^ 2 * u ^ 6 = u ^ 8 := by rw [← Int.pow_add]
    calc
      4 * (u ^ 2 * a2) * (u ^ 6 * a6) = (u ^ 2 * (4 * a2)) * (u ^ 6 * a6) := by
        rw [← Int.mul_assoc 4 (u ^ 2) a2, Int.mul_comm 4 (u ^ 2), Int.mul_assoc (u ^ 2) 4 a2]
      _ = u ^ 2 * ((4 * a2) * (u ^ 6 * a6)) := Int.mul_assoc _ _ _
      _ = u ^ 2 * (((4 * a2) * u ^ 6) * a6) := by rw [← Int.mul_assoc (4 * a2)]
      _ = u ^ 2 * ((u ^ 6 * (4 * a2)) * a6) := by rw [Int.mul_comm (4 * a2) (u ^ 6)]
      _ = u ^ 2 * (u ^ 6 * (4 * a2 * a6)) := by rw [Int.mul_assoc (u ^ 6)]
      _ = (u ^ 2 * u ^ 6) * (4 * a2 * a6) := by rw [← Int.mul_assoc]
      _ = u ^ 8 * (4 * a2 * a6) := by rw [hu]
  have t3 : (u * a1) * (u ^ 3 * a3) * (u ^ 4 * a4) = u ^ 8 * (a1 * a3 * a4) := by
    have h13 : u * a1 * (u ^ 3 * a3) = u ^ 4 * (a1 * a3) := by
      have hu : u * u ^ 3 = u ^ 4 := by rw [Int.mul_comm u (u ^ 3), ← Int.pow_succ]
      calc
        u * a1 * (u ^ 3 * a3) = u * (a1 * (u ^ 3 * a3)) := Int.mul_assoc _ _ _
        _ = u * ((a1 * u ^ 3) * a3) := by rw [← Int.mul_assoc a1]
        _ = u * ((u ^ 3 * a1) * a3) := by rw [Int.mul_comm a1 (u ^ 3)]
        _ = u * (u ^ 3 * (a1 * a3)) := by rw [Int.mul_assoc (u ^ 3)]
        _ = (u * u ^ 3) * (a1 * a3) := by rw [← Int.mul_assoc]
        _ = u ^ 4 * (a1 * a3) := by rw [hu]
    rw [h13]
    have hu : u ^ 4 * u ^ 4 = u ^ 8 := by rw [← Int.pow_add]
    calc
      u ^ 4 * (a1 * a3) * (u ^ 4 * a4) = u ^ 4 * ((a1 * a3) * (u ^ 4 * a4)) := Int.mul_assoc _ _ _
      _ = u ^ 4 * (((a1 * a3) * u ^ 4) * a4) := by rw [← Int.mul_assoc (a1 * a3)]
      _ = u ^ 4 * ((u ^ 4 * (a1 * a3)) * a4) := by rw [Int.mul_comm (a1 * a3) (u ^ 4)]
      _ = u ^ 4 * (u ^ 4 * (a1 * a3 * a4)) := by rw [Int.mul_assoc (u ^ 4)]
      _ = (u ^ 4 * u ^ 4) * (a1 * a3 * a4) := by rw [← Int.mul_assoc]
      _ = u ^ 8 * (a1 * a3 * a4) := by rw [hu]
  have t4 : (u ^ 2 * a2) * (u ^ 3 * a3) ^ 2 = u ^ 8 * (a2 * a3 ^ 2) := by
    rw [int_mul_pow (u ^ 3) a3 2, int_pow_mul u 3 2]
    have hu : u ^ 2 * u ^ 6 = u ^ 8 := by rw [← Int.pow_add]
    calc
      u ^ 2 * a2 * (u ^ 6 * a3 ^ 2) = u ^ 2 * (a2 * (u ^ 6 * a3 ^ 2)) := Int.mul_assoc _ _ _
      _ = u ^ 2 * ((a2 * u ^ 6) * a3 ^ 2) := by rw [← Int.mul_assoc a2]
      _ = u ^ 2 * ((u ^ 6 * a2) * a3 ^ 2) := by rw [Int.mul_comm a2 (u ^ 6)]
      _ = u ^ 2 * (u ^ 6 * (a2 * a3 ^ 2)) := by rw [Int.mul_assoc (u ^ 6)]
      _ = (u ^ 2 * u ^ 6) * (a2 * a3 ^ 2) := by rw [← Int.mul_assoc]
      _ = u ^ 8 * (a2 * a3 ^ 2) := by rw [hu]
  have t5 : (u ^ 4 * a4) ^ 2 = u ^ 8 * a4 ^ 2 := by
    rw [int_mul_pow (u ^ 4) a4 2, int_pow_mul u 4 2]
  rw [t1, t2, t3, t4, t5]
  rw [Int.mul_sub, Int.mul_add, Int.mul_sub, Int.mul_add]

theorem c4_scale (u a1 a2 a3 a4 : Int) :
    c4 (u * a1) (u ^ 2 * a2) (u ^ 3 * a3) (u ^ 4 * a4) = u ^ 4 * c4 a1 a2 a3 a4 := by
  unfold c4
  rw [b2_scale, b4_scale, int_mul_pow (u ^ 2) _ 2, int_pow_mul u 2 2, Int.mul_sub]
  have h : 24 * (u ^ 4 * b4 a1 a3 a4) = u ^ 4 * (24 * b4 a1 a3 a4) := by
    rw [← Int.mul_assoc, Int.mul_comm 24 (u ^ 4), Int.mul_assoc]
  rw [h]

theorem c6_scale (u a1 a2 a3 a4 a6 : Int) :
    c6 (u * a1) (u ^ 2 * a2) (u ^ 3 * a3) (u ^ 4 * a4) (u ^ 6 * a6) =
      u ^ 6 * c6 a1 a2 a3 a4 a6 := by
  unfold c6
  rw [b2_scale, b4_scale, b6_scale]
  have t1 : -((u ^ 2 * b2 a1 a2) ^ 3) = u ^ 6 * -(b2 a1 a2 ^ 3) := by
    rw [int_mul_pow (u ^ 2) _ 3, int_pow_mul u 2 3, Int.mul_neg]
  have t2 : 36 * (u ^ 2 * b2 a1 a2) * (u ^ 4 * b4 a1 a3 a4) =
      u ^ 6 * (36 * b2 a1 a2 * b4 a1 a3 a4) := by
    have hu : u ^ 2 * u ^ 4 = u ^ 6 := by rw [← Int.pow_add]
    calc
      36 * (u ^ 2 * b2 a1 a2) * (u ^ 4 * b4 a1 a3 a4)
          = (u ^ 2 * (36 * b2 a1 a2)) * (u ^ 4 * b4 a1 a3 a4) := by
              rw [← Int.mul_assoc 36 (u ^ 2), Int.mul_comm 36 (u ^ 2), Int.mul_assoc (u ^ 2) 36]
      _ = u ^ 2 * ((36 * b2 a1 a2) * (u ^ 4 * b4 a1 a3 a4)) := Int.mul_assoc _ _ _
      _ = u ^ 2 * (((36 * b2 a1 a2) * u ^ 4) * b4 a1 a3 a4) := by rw [← Int.mul_assoc (36 * b2 a1 a2)]
      _ = u ^ 2 * ((u ^ 4 * (36 * b2 a1 a2)) * b4 a1 a3 a4) := by rw [Int.mul_comm (36 * b2 a1 a2) (u ^ 4)]
      _ = u ^ 2 * (u ^ 4 * (36 * b2 a1 a2 * b4 a1 a3 a4)) := by rw [Int.mul_assoc (u ^ 4)]
      _ = (u ^ 2 * u ^ 4) * (36 * b2 a1 a2 * b4 a1 a3 a4) := by rw [← Int.mul_assoc]
      _ = u ^ 6 * (36 * b2 a1 a2 * b4 a1 a3 a4) := by rw [hu]
  have t3 : 216 * (u ^ 6 * b6 a3 a6) = u ^ 6 * (216 * b6 a3 a6) := by
    rw [← Int.mul_assoc, Int.mul_comm 216 (u ^ 6), Int.mul_assoc]
  rw [t1, t2, t3, Int.mul_sub, Int.mul_add]

/-- Core Weight-12 General-Weierstrass Discriminant Scaling Theorem over `Int`. -/
theorem disc_scale_weight12 (u a1 a2 a3 a4 a6 : Int) :
    disc (u * a1) (u ^ 2 * a2) (u ^ 3 * a3) (u ^ 4 * a4) (u ^ 6 * a6) =
      u ^ 12 * disc a1 a2 a3 a4 a6 := by
  unfold disc
  rw [b2_scale, b4_scale, b6_scale, b8_scale]
  have t1 : -(u ^ 2 * b2 a1 a2) ^ 2 * (u ^ 8 * b8 a1 a2 a3 a4 a6) =
      u ^ 12 * (-(b2 a1 a2) ^ 2 * b8 a1 a2 a3 a4 a6) := by
    rw [int_mul_pow (u ^ 2) _ 2, int_pow_mul u 2 2]
    have hu : u ^ 4 * u ^ 8 = u ^ 12 := by rw [← Int.pow_add]
    calc
      -(u ^ 4 * b2 a1 a2 ^ 2) * (u ^ 8 * b8 a1 a2 a3 a4 a6)
          = (u ^ 4 * -(b2 a1 a2 ^ 2)) * (u ^ 8 * b8 a1 a2 a3 a4 a6) := by rw [Int.mul_neg]
      _ = u ^ 4 * (-(b2 a1 a2 ^ 2) * (u ^ 8 * b8 a1 a2 a3 a4 a6)) := Int.mul_assoc _ _ _
      _ = u ^ 4 * ((-(b2 a1 a2 ^ 2) * u ^ 8) * b8 a1 a2 a3 a4 a6) := by rw [← Int.mul_assoc (-(b2 a1 a2 ^ 2))]
      _ = u ^ 4 * ((u ^ 8 * -(b2 a1 a2 ^ 2)) * b8 a1 a2 a3 a4 a6) := by rw [Int.mul_comm (-(b2 a1 a2 ^ 2)) (u ^ 8)]
      _ = u ^ 4 * (u ^ 8 * (-(b2 a1 a2 ^ 2) * b8 a1 a2 a3 a4 a6)) := by rw [Int.mul_assoc (u ^ 8)]
      _ = (u ^ 4 * u ^ 8) * (-(b2 a1 a2 ^ 2) * b8 a1 a2 a3 a4 a6) := by rw [← Int.mul_assoc]
      _ = u ^ 12 * (-(b2 a1 a2 ^ 2) * b8 a1 a2 a3 a4 a6) := by rw [hu]
  have t2 : 8 * (u ^ 4 * b4 a1 a3 a4) ^ 3 = u ^ 12 * (8 * b4 a1 a3 a4 ^ 3) := by
    rw [int_mul_pow (u ^ 4) _ 3, int_pow_mul u 4 3]
    rw [← Int.mul_assoc, Int.mul_comm 8 (u ^ 12), Int.mul_assoc]
  have t3 : 27 * (u ^ 6 * b6 a3 a6) ^ 2 = u ^ 12 * (27 * b6 a3 a6 ^ 2) := by
    rw [int_mul_pow (u ^ 6) _ 2, int_pow_mul u 6 2]
    rw [← Int.mul_assoc, Int.mul_comm 27 (u ^ 12), Int.mul_assoc]
  have t4 : 9 * (u ^ 2 * b2 a1 a2) * (u ^ 4 * b4 a1 a3 a4) * (u ^ 6 * b6 a3 a6) =
      u ^ 12 * (9 * b2 a1 a2 * b4 a1 a3 a4 * b6 a3 a6) := by
    have h24 : 9 * (u ^ 2 * b2 a1 a2) * (u ^ 4 * b4 a1 a3 a4) =
        u ^ 6 * (9 * b2 a1 a2 * b4 a1 a3 a4) := by
      have hu : u ^ 2 * u ^ 4 = u ^ 6 := by rw [← Int.pow_add]
      calc
        9 * (u ^ 2 * b2 a1 a2) * (u ^ 4 * b4 a1 a3 a4)
            = (u ^ 2 * (9 * b2 a1 a2)) * (u ^ 4 * b4 a1 a3 a4) := by
                rw [← Int.mul_assoc 9 (u ^ 2), Int.mul_comm 9 (u ^ 2), Int.mul_assoc (u ^ 2) 9]
        _ = u ^ 2 * ((9 * b2 a1 a2) * (u ^ 4 * b4 a1 a3 a4)) := Int.mul_assoc _ _ _
        _ = u ^ 2 * (((9 * b2 a1 a2) * u ^ 4) * b4 a1 a3 a4) := by rw [← Int.mul_assoc (9 * b2 a1 a2)]
        _ = u ^ 2 * ((u ^ 4 * (9 * b2 a1 a2)) * b4 a1 a3 a4) := by rw [Int.mul_comm (9 * b2 a1 a2) (u ^ 4)]
        _ = u ^ 2 * (u ^ 4 * (9 * b2 a1 a2 * b4 a1 a3 a4)) := by rw [Int.mul_assoc (u ^ 4)]
        _ = (u ^ 2 * u ^ 4) * (9 * b2 a1 a2 * b4 a1 a3 a4) := by rw [← Int.mul_assoc]
        _ = u ^ 6 * (9 * b2 a1 a2 * b4 a1 a3 a4) := by rw [hu]
    rw [h24]
    have hu : u ^ 6 * u ^ 6 = u ^ 12 := by rw [← Int.pow_add]
    calc
      u ^ 6 * (9 * b2 a1 a2 * b4 a1 a3 a4) * (u ^ 6 * b6 a3 a6)
          = u ^ 6 * ((9 * b2 a1 a2 * b4 a1 a3 a4) * (u ^ 6 * b6 a3 a6)) := Int.mul_assoc _ _ _
      _ = u ^ 6 * (((9 * b2 a1 a2 * b4 a1 a3 a4) * u ^ 6) * b6 a3 a6) := by
            rw [← Int.mul_assoc (9 * b2 a1 a2 * b4 a1 a3 a4)]
      _ = u ^ 6 * ((u ^ 6 * (9 * b2 a1 a2 * b4 a1 a3 a4)) * b6 a3 a6) := by
            rw [Int.mul_comm (9 * b2 a1 a2 * b4 a1 a3 a4) (u ^ 6)]
      _ = u ^ 6 * (u ^ 6 * (9 * b2 a1 a2 * b4 a1 a3 a4 * b6 a3 a6)) := by rw [Int.mul_assoc (u ^ 6)]
      _ = (u ^ 6 * u ^ 6) * (9 * b2 a1 a2 * b4 a1 a3 a4 * b6 a3 a6) := by rw [← Int.mul_assoc]
      _ = u ^ 12 * (9 * b2 a1 a2 * b4 a1 a3 a4 * b6 a3 a6) := by rw [hu]
  rw [t1, t2, t3, t4, Int.mul_add, Int.mul_sub, Int.mul_sub]

theorem four_b8_eq_b2_b6_sub_b4_sq (a1 a2 a3 a4 a6 : Int) :
    4 * b8 a1 a2 a3 a4 a6 = b2 a1 a2 * b6 a3 a6 - (b4 a1 a3 a4) ^ 2 := by
  unfold b8 b2 b4 b6
  simp only [int_pow2]
  have h1 : (a1 * a1 + 4 * a2) * (a3 * a3 + 4 * a6) =
      a1 * a1 * (a3 * a3) + a1 * a1 * (4 * a6) + 4 * a2 * (a3 * a3) + 4 * a2 * (4 * a6) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    omega
  have h2 : (2 * a4 + a1 * a3) * (2 * a4 + a1 * a3) =
      4 * (a4 * a4) + 4 * (a1 * a3 * a4) + a1 * a1 * (a3 * a3) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have ha : 2 * a4 * (2 * a4) = 4 * (a4 * a4) := by
      calc
        2 * a4 * (2 * a4) = 2 * (a4 * (2 * a4)) := Int.mul_assoc _ _ _
        _ = 2 * ((a4 * 2) * a4) := by rw [← Int.mul_assoc a4 2 a4]
        _ = 2 * ((2 * a4) * a4) := by rw [Int.mul_comm a4 2]
        _ = 2 * (2 * (a4 * a4)) := by rw [Int.mul_assoc 2 a4 a4]
        _ = (2 * 2) * (a4 * a4) := by rw [← Int.mul_assoc]
        _ = 4 * (a4 * a4) := rfl
    have hb : 2 * a4 * (a1 * a3) = 2 * (a1 * a3 * a4) := by
      calc
        2 * a4 * (a1 * a3) = 2 * (a4 * (a1 * a3)) := Int.mul_assoc _ _ _
        _ = 2 * (a1 * a3 * a4) := by rw [Int.mul_comm a4 (a1 * a3)]
    have hc : a1 * a3 * (2 * a4) = 2 * (a1 * a3 * a4) := by
      calc
        a1 * a3 * (2 * a4) = (a1 * a3 * 2) * a4 := by rw [← Int.mul_assoc]
        _ = (2 * (a1 * a3)) * a4 := by rw [Int.mul_comm (a1 * a3) 2]
        _ = 2 * (a1 * a3 * a4) := Int.mul_assoc _ _ _
    have hd : a1 * a3 * (a1 * a3) = a1 * a1 * (a3 * a3) := by
      calc
        a1 * a3 * (a1 * a3) = a1 * (a3 * (a1 * a3)) := Int.mul_assoc _ _ _
        _ = a1 * ((a3 * a1) * a3) := by rw [← Int.mul_assoc a3 a1 a3]
        _ = a1 * ((a1 * a3) * a3) := by rw [Int.mul_comm a3 a1]
        _ = a1 * (a1 * (a3 * a3)) := by rw [Int.mul_assoc a1 a3 a3]
        _ = a1 * a1 * (a3 * a3) := by rw [← Int.mul_assoc]
    rw [ha, hb, hc, hd]
    omega
  have h3 : a1 * a1 * (4 * a6) = 4 * (a1 * a1 * a6) := by
    rw [← Int.mul_assoc, Int.mul_comm (a1 * a1) 4, Int.mul_assoc]
  have h4 : 4 * a2 * (4 * a6) = 4 * (4 * a2 * a6) := by
    rw [← Int.mul_assoc, Int.mul_comm (4 * a2) 4, Int.mul_assoc]
  have h5 : 4 * a2 * (a3 * a3) = 4 * (a2 * (a3 * a3)) := Int.mul_assoc 4 a2 (a3 * a3)
  rw [h1, h2, h3, h4, h5]
  omega

theorem disc_short_weierstrass (A B : Int) :
    disc 0 0 0 A B = -16 * (4 * A ^ 3 + 27 * B ^ 2) := by
  unfold disc b2 b4 b6 b8
  simp only [int_pow2, int_pow3, Int.zero_mul, Int.mul_zero, Int.zero_add, Int.add_zero,
    Int.zero_sub, Int.sub_zero, Int.neg_zero]
  have ha : (2 * A) * (2 * A) * (2 * A) = 8 * (A * A * A) := by
    have h2 : (2 * A) * (2 * A) = 4 * (A * A) := by
      calc
        2 * A * (2 * A) = 2 * (A * (2 * A)) := Int.mul_assoc _ _ _
        _ = 2 * (2 * (A * A)) := by
              rw [← Int.mul_assoc A 2 A, Int.mul_comm A 2, Int.mul_assoc 2 A A]
        _ = (2 * 2) * (A * A) := by rw [← Int.mul_assoc]
        _ = 4 * (A * A) := rfl
    rw [h2]
    calc
      4 * (A * A) * (2 * A) = 4 * ((A * A) * (2 * A)) := Int.mul_assoc _ _ _
      _ = 4 * (2 * (A * A * A)) := by
            rw [← Int.mul_assoc (A * A) 2 A, Int.mul_comm (A * A) 2, Int.mul_assoc 2 (A * A) A]
      _ = (4 * 2) * (A * A * A) := by rw [← Int.mul_assoc]
      _ = 8 * (A * A * A) := rfl
  have hb : (4 * B) * (4 * B) = 16 * (B * B) := by
    calc
      4 * B * (4 * B) = 4 * (B * (4 * B)) := Int.mul_assoc _ _ _
      _ = 4 * (4 * (B * B)) := by rw [← Int.mul_assoc B 4 B, Int.mul_comm B 4, Int.mul_assoc 4 B B]
      _ = (4 * 4) * (B * B) := by rw [← Int.mul_assoc]
      _ = 16 * (B * B) := rfl
  rw [ha, hb]
  omega

theorem c4_short_weierstrass (A : Int) : c4 0 0 0 A = -48 * A := by
  unfold c4 b2 b4
  simp only [int_pow2, Int.mul_zero, Int.add_zero, Int.zero_sub]
  omega

theorem c6_short_weierstrass (A B : Int) : c6 0 0 0 A B = -864 * B := by
  unfold c6 b2 b4 b6
  simp only [int_pow2, int_pow3, Int.zero_mul, Int.mul_zero, Int.zero_add, Int.add_zero,
    Int.zero_sub, Int.neg_zero]
  omega

theorem weierstrass_1728_disc_from_b (B2 B4 B6 B8 : Int)
    (hrel : 4 * B8 = B2 * B6 - B4 ^ 2) :
    1728 * (-B2 ^ 2 * B8 - 8 * B4 ^ 3 - 27 * B6 ^ 2 + 9 * B2 * B4 * B6) =
      (B2 ^ 2 - 24 * B4) ^ 3 - (-B2 ^ 3 + 36 * B2 * B4 - 216 * B6) ^ 2 := by
  have hsub : 1728 * (-B2 ^ 2 * B8) = -432 * B2 ^ 2 * (4 * B8) := by
    calc
      1728 * (-B2 ^ 2 * B8) = -(1728 * (B2 ^ 2 * B8)) := by rw [Int.neg_mul, Int.mul_neg]
      _ = -((432 * 4) * (B2 ^ 2 * B8)) := rfl
      _ = -(432 * (4 * (B2 ^ 2 * B8))) := by rw [Int.mul_assoc 432 4]
      _ = -(432 * (B2 ^ 2 * (4 * B8))) := by
            rw [← Int.mul_assoc 4 (B2 ^ 2), Int.mul_comm 4 (B2 ^ 2), Int.mul_assoc (B2 ^ 2) 4]
      _ = -((432 * B2 ^ 2) * (4 * B8)) := by rw [← Int.mul_assoc 432 (B2 ^ 2)]
      _ = -432 * B2 ^ 2 * (4 * B8) := by rw [Int.neg_mul, Int.neg_mul]
  -- Reduce to polynomial identity in B2, B4, B6 by eliminating B8
  have hL : 1728 * (-B2 ^ 2 * B8 - 8 * B4 ^ 3 - 27 * B6 ^ 2 + 9 * B2 * B4 * B6) =
      -432 * B2 ^ 2 * (B2 * B6 - B4 ^ 2) - 13824 * B4 ^ 3 - 46656 * B6 ^ 2 + 15552 * (B2 * B4 * B6) := by
    rw [Int.mul_add, Int.mul_sub, Int.mul_sub, hsub, hrel]
    have h9 : 1728 * (9 * B2 * B4 * B6) = 15552 * (B2 * B4 * B6) := by
      calc
        1728 * (9 * B2 * B4 * B6) = 1728 * (9 * (B2 * B4 * B6)) := by
          rw [Int.mul_assoc 9 B2 B4, Int.mul_assoc 9 (B2 * B4) B6]
        _ = (1728 * 9) * (B2 * B4 * B6) := by rw [← Int.mul_assoc]
        _ = 15552 * (B2 * B4 * B6) := rfl
    rw [h9]
    omega
  -- Expand c4^3 = (X - 24 Y)^3 = X^3 - 72 X^2 Y + 1728 X Y^2 - 13824 Y^3
  have hc4 : (B2 ^ 2 - 24 * B4) ^ 3 =
      (B2 ^ 2) ^ 3 - 72 * ((B2 ^ 2) ^ 2 * B4) + 1728 * (B2 ^ 2 * B4 ^ 2) - 13824 * B4 ^ 3 := by
    have hcube : ∀ X Y : Int, (X - 24 * Y) ^ 3 = X ^ 3 - 72 * (X ^ 2 * Y) + 1728 * (X * Y ^ 2) - 13824 * Y ^ 3 := by
      intro X Y
      simp only [int_pow2, int_pow3]
      have hsq : (X - 24 * Y) * (X - 24 * Y) = X * X - 48 * (X * Y) + 576 * (Y * Y) := by
        rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
        have a1 : X * (24 * Y) = 24 * (X * Y) := by
          rw [← Int.mul_assoc, Int.mul_comm X 24, Int.mul_assoc]
        have a2 : 24 * Y * X = 24 * (X * Y) := by
          rw [Int.mul_assoc, Int.mul_comm Y X]
        have a3 : 24 * Y * (24 * Y) = 576 * (Y * Y) := by
          calc
            24 * Y * (24 * Y) = 24 * (Y * (24 * Y)) := Int.mul_assoc _ _ _
            _ = 24 * (24 * (Y * Y)) := by rw [← Int.mul_assoc Y 24 Y, Int.mul_comm Y 24, Int.mul_assoc 24 Y Y]
            _ = (24 * 24) * (Y * Y) := by rw [← Int.mul_assoc]
            _ = 576 * (Y * Y) := rfl
        rw [a1, a2, a3]; omega
      rw [hsq, Int.mul_sub, Int.add_mul, Int.sub_mul, Int.add_mul, Int.sub_mul]
      have b1 : 48 * (X * Y) * X = 48 * (X * X * Y) := by
        rw [Int.mul_assoc 48, Int.mul_comm (X * Y) X, ← Int.mul_assoc X X Y]
      have b2 : 576 * (Y * Y) * X = 576 * (X * (Y * Y)) := by
        rw [Int.mul_assoc 576, Int.mul_comm (Y * Y) X]
      have b3 : X * X * (24 * Y) = 24 * (X * X * Y) := by
        rw [← Int.mul_assoc (X * X) 24 Y, Int.mul_comm (X * X) 24, Int.mul_assoc 24]
      have b4 : 48 * (X * Y) * (24 * Y) = 1152 * (X * (Y * Y)) := by
        calc
          48 * (X * Y) * (24 * Y) = 48 * ((X * Y) * (24 * Y)) := Int.mul_assoc _ _ _
          _ = 48 * (24 * (X * (Y * Y))) := by
                rw [← Int.mul_assoc (X * Y) 24 Y, Int.mul_comm (X * Y) 24, Int.mul_assoc 24, Int.mul_assoc X Y Y]
          _ = (48 * 24) * (X * (Y * Y)) := by rw [← Int.mul_assoc]
          _ = 1152 * (X * (Y * Y)) := rfl
      have b5 : 576 * (Y * Y) * (24 * Y) = 13824 * (Y * Y * Y) := by
        calc
          576 * (Y * Y) * (24 * Y) = 576 * ((Y * Y) * (24 * Y)) := Int.mul_assoc _ _ _
          _ = 576 * (24 * (Y * Y * Y)) := by
                rw [← Int.mul_assoc (Y * Y) 24 Y, Int.mul_comm (Y * Y) 24, Int.mul_assoc 24]
          _ = (576 * 24) * (Y * Y * Y) := by rw [← Int.mul_assoc]
          _ = 13824 * (Y * Y * Y) := rfl
      rw [b1, b2, b3, b4, b5]
      omega
    exact hcube (B2 ^ 2) B4
  -- Expand c6^2 = (-B2^3 + 36 B2 B4 - 216 B6)^2
  have hc6 : (-B2 ^ 3 + 36 * B2 * B4 - 216 * B6) ^ 2 =
      (B2 ^ 3) ^ 2 - 72 * (B2 ^ 4 * B4) + 1296 * (B2 ^ 2 * B4 ^ 2)
      + 432 * (B2 ^ 3 * B6) - 15552 * (B2 * B4 * B6) + 46656 * B6 ^ 2 := by
    have hsq3 : ∀ U V W : Int, (-U + V - W) ^ 2 = U ^ 2 - 2 * U * V + V ^ 2 + 2 * U * W - 2 * V * W + W ^ 2 := by
      intro U V W
      rw [int_pow2, int_pow2, int_pow2, int_pow2]
      rw [Int.sub_mul, Int.add_mul, Int.mul_sub, Int.mul_sub, Int.mul_sub,
          Int.mul_add, Int.mul_add, Int.mul_add,
          Int.neg_mul, Int.neg_mul, Int.neg_mul, Int.mul_neg, Int.mul_neg, Int.mul_neg,
          Int.neg_neg]
      have c1 : V * U = U * V := Int.mul_comm V U
      have c2 : W * U = U * W := Int.mul_comm W U
      have c3 : W * V = V * W := Int.mul_comm W V
      rw [c1, c2, c3]
      have d1 : 2 * U * V = U * V + U * V := by rw [Int.mul_assoc]; omega
      have d2 : 2 * U * W = U * W + U * W := by rw [Int.mul_assoc]; omega
      have d3 : 2 * V * W = V * W + V * W := by rw [Int.mul_assoc]; omega
      rw [d1, d2, d3]
      omega
    rw [hsq3 (B2 ^ 3) (36 * B2 * B4) (216 * B6)]
    have e1 : 2 * B2 ^ 3 * (36 * B2 * B4) = 72 * (B2 ^ 4 * B4) := by
      have hp : B2 ^ 3 * B2 = B2 ^ 4 := by rw [← Int.pow_succ]
      calc
        2 * B2 ^ 3 * (36 * B2 * B4) = (2 * B2 ^ 3 * (36 * B2)) * B4 := by rw [← Int.mul_assoc]
        _ = (2 * (36 * (B2 ^ 3 * B2))) * B4 := by
              rw [Int.mul_assoc 2, ← Int.mul_assoc (B2 ^ 3) 36 B2, Int.mul_comm (B2 ^ 3) 36, Int.mul_assoc 36]
        _ = ((2 * 36) * B2 ^ 4) * B4 := by rw [hp, ← Int.mul_assoc 2 36]
        _ = 72 * (B2 ^ 4 * B4) := by rw [Int.mul_assoc]; rfl
    have e2 : (36 * B2 * B4) ^ 2 = 1296 * (B2 ^ 2 * B4 ^ 2) := by
      rw [int_mul_pow (36 * B2) B4 2, int_mul_pow 36 B2 2, Int.mul_assoc]
      rfl
    have e3 : 2 * B2 ^ 3 * (216 * B6) = 432 * (B2 ^ 3 * B6) := by
      calc
        2 * B2 ^ 3 * (216 * B6) = 2 * (B2 ^ 3 * (216 * B6)) := Int.mul_assoc _ _ _
        _ = 2 * (216 * (B2 ^ 3 * B6)) := by
              rw [← Int.mul_assoc (B2 ^ 3) 216 B6, Int.mul_comm (B2 ^ 3) 216, Int.mul_assoc 216]
        _ = (2 * 216) * (B2 ^ 3 * B6) := by rw [← Int.mul_assoc]
        _ = 432 * (B2 ^ 3 * B6) := rfl
    have e4 : 2 * (36 * B2 * B4) * (216 * B6) = 15552 * (B2 * B4 * B6) := by
      calc
        2 * (36 * B2 * B4) * (216 * B6) = (72 * (B2 * B4)) * (216 * B6) := by
              rw [Int.mul_assoc 36 B2 B4, ← Int.mul_assoc 2 36 (B2 * B4)]; rfl
        _ = 72 * ((B2 * B4) * (216 * B6)) := Int.mul_assoc _ _ _
        _ = 72 * (216 * (B2 * B4 * B6)) := by
              rw [← Int.mul_assoc (B2 * B4) 216 B6, Int.mul_comm (B2 * B4) 216, Int.mul_assoc 216]
        _ = (72 * 216) * (B2 * B4 * B6) := by rw [← Int.mul_assoc]
        _ = 15552 * (B2 * B4 * B6) := rfl
    have e5 : (216 * B6) ^ 2 = 46656 * B6 ^ 2 := by
      rw [int_mul_pow 216 B6 2]; rfl
    rw [e1, e2, e3, e4, e5]
  have hp6 : (B2 ^ 2) ^ 3 = (B2 ^ 3) ^ 2 := by
    rw [int_pow_mul B2 2 3, int_pow_mul B2 3 2]
  have hp4 : (B2 ^ 2) ^ 2 = B2 ^ 4 := by
    rw [int_pow_mul B2 2 2]
  have hdist : -432 * B2 ^ 2 * (B2 * B6 - B4 ^ 2) =
      -(432 * (B2 ^ 3 * B6)) + 432 * (B2 ^ 2 * B4 ^ 2) := by
    rw [Int.mul_sub]
    have m1 : -432 * B2 ^ 2 * (B2 * B6) = -(432 * (B2 ^ 3 * B6)) := by
      have hp : B2 ^ 2 * B2 = B2 ^ 3 := by rw [← Int.pow_succ]
      calc
        -432 * B2 ^ 2 * (B2 * B6) = -(432 * B2 ^ 2) * (B2 * B6) := by rw [Int.neg_mul]
        _ = -((432 * B2 ^ 2) * (B2 * B6)) := by rw [Int.neg_mul]
        _ = -(432 * (B2 ^ 2 * (B2 * B6))) := by rw [Int.mul_assoc 432]
        _ = -(432 * (B2 ^ 3 * B6)) := by rw [← Int.mul_assoc (B2 ^ 2) B2 B6, hp]
    have m2 : -432 * B2 ^ 2 * B4 ^ 2 = -(432 * (B2 ^ 2 * B4 ^ 2)) := by
      rw [Int.neg_mul, Int.neg_mul, Int.mul_assoc]
    rw [m1, m2]; omega
  rw [hL, hc4, hc6, hp6, hp4, hdist]
  omega

/-- Exact Classical Identity `1728 * Delta = c4^3 - c6^2` proved constructively over `Int`. -/
theorem weierstrass_1728_disc_eq_c4_cubed_sub_c6_sq (a1 a2 a3 a4 a6 : Int) :
    1728 * disc a1 a2 a3 a4 a6 = (c4 a1 a2 a3 a4) ^ 3 - (c6 a1 a2 a3 a4 a6) ^ 2 := by
  unfold disc c4 c6
  exact weierstrass_1728_disc_from_b
    (b2 a1 a2) (b4 a1 a3 a4) (b6 a3 a6) (b8 a1 a2 a3 a4 a6)
    (four_b8_eq_b2_b6_sub_b4_sq a1 a2 a3 a4 a6)

-- Concrete LMFDB Positive-Control Verifications
theorem disc_11a1 : disc 0 (-1) 1 (-10) (-20) = -161051 := by decide
theorem disc_37a1 : disc 0 0 1 (-1) 0 = 37 := by decide
theorem disc_37a1_short : disc 0 0 0 (-16) 16 = 151552 := by decide
theorem disc_37a1_short_eq_2pow12_mul_37 : disc 0 0 0 (-16) 16 = 2 ^ 12 * disc 0 0 1 (-1) 0 := by decide
theorem disc_389a1 : disc 0 1 1 (-2) 0 = 389 := by decide
theorem disc_5077a1 : disc 0 0 1 (-7) 6 = 5077 := by decide

theorem pt1_on_37a1 : evalWeierstrass 0 0 1 (-1) 0 0 0 = 0 := by decide
theorem pt2_on_37a1 : evalWeierstrass 0 0 1 (-1) 0 1 0 = 0 := by decide
theorem pt3_on_37a1 : evalWeierstrass 0 0 1 (-1) 0 (-1) 0 = 0 := by decide
theorem pt4_on_37a1 : evalWeierstrass 0 0 1 (-1) 0 2 2 = 0 := by decide

theorem pt1_on_37a1_short : evalWeierstrass 0 0 0 (-16) 16 0 4 = 0 := by decide
theorem pt2_on_37a1_short : evalWeierstrass 0 0 0 (-16) 16 4 4 = 0 := by decide
theorem pt3_on_37a1_short : evalWeierstrass 0 0 0 (-16) 16 (-4) 4 = 0 := by decide
theorem pt4_on_37a1_short : evalWeierstrass 0 0 0 (-16) 16 8 20 = 0 := by decide

theorem disc_scale_natAbs (u a1 a2 a3 a4 a6 : Int) :
    (disc (u * a1) (u ^ 2 * a2) (u ^ 3 * a3) (u ^ 4 * a4) (u ^ 6 * a6)).natAbs =
      u.natAbs ^ 12 * (disc a1 a2 a3 a4 a6).natAbs := by
  rw [disc_scale_weight12, Int.natAbs_mul, Int.natAbs_pow]

theorem disc_scale_nonzero_of_nonzero {u a1 a2 a3 a4 a6 : Int}
    (hu : u ≠ 0) (hd : disc a1 a2 a3 a4 a6 ≠ 0) :
    disc (u * a1) (u ^ 2 * a2) (u ^ 3 * a3) (u ^ 4 * a4) (u ^ 6 * a6) ≠ 0 := by
  rw [disc_scale_weight12]
  have hup : u ^ 12 ≠ 0 := by
    intro hz
    have hna : (u ^ 12).natAbs = 0 := by rw [hz]; rfl
    rw [Int.natAbs_pow] at hna
    have hu0 : u.natAbs = 0 := by
      cases hn : u.natAbs with
      | zero => rfl
      | succ k =>
          rw [hn] at hna
          have hpos : 0 < (k + 1) ^ 12 := Nat.pow_pos (Nat.succ_pos k)
          omega
    exact hu (Int.natAbs_eq_zero.mp hu0)
  exact Int.mul_ne_zero hup hd

theorem nat_pow_mono_base {a b : Nat} (h : a ≤ b) : ∀ n : Nat, a ^ n ≤ b ^ n
  | 0 => Nat.le_refl 1
  | n + 1 => by
      rw [Nat.pow_succ, Nat.pow_succ]
      exact Nat.mul_le_mul (nat_pow_mono_base h n) h

theorem disc_scale_height_lower_bound {u a1 a2 a3 a4 a6 : Int} {k : Nat}
    (hu : 2 ^ k ≤ u.natAbs) (hd : 1 ≤ (disc a1 a2 a3 a4 a6).natAbs) :
    2 ^ (12 * k) ≤ (disc (u * a1) (u ^ 2 * a2) (u ^ 3 * a3) (u ^ 4 * a4) (u ^ 6 * a6)).natAbs := by
  rw [disc_scale_natAbs]
  have h1 : (2 ^ k) ^ 12 ≤ u.natAbs ^ 12 := nat_pow_mono_base hu 12
  have h2 : (2 ^ k) ^ 12 = 2 ^ (12 * k) := by
    rw [← Nat.pow_mul, Nat.mul_comm]
  rw [h2] at h1
  calc
    2 ^ (12 * k) = 2 ^ (12 * k) * 1 := (Nat.mul_one _).symm
    _ ≤ u.natAbs ^ 12 * (disc a1 a2 a3 a4 a6).natAbs := Nat.mul_le_mul h1 hd

theorem disc_scale_strictly_grows {u a1 a2 a3 a4 a6 : Int}
    (hu : 1 < u.natAbs) (hd : disc a1 a2 a3 a4 a6 ≠ 0) :
    (disc a1 a2 a3 a4 a6).natAbs <
      (disc (u * a1) (u ^ 2 * a2) (u ^ 3 * a3) (u ^ 4 * a4) (u ^ 6 * a6)).natAbs := by
  rw [disc_scale_natAbs]
  have hd_pos : 0 < (disc a1 a2 a3 a4 a6).natAbs := Int.natAbs_pos.mpr hd
  have hu12 : 1 < u.natAbs ^ 12 := by
    have h2 : 2 ≤ u.natAbs := hu
    have hpow : 2 ^ 12 ≤ u.natAbs ^ 12 := nat_pow_mono_base h2 12
    omega
  calc
    (disc a1 a2 a3 a4 a6).natAbs = 1 * (disc a1 a2 a3 a4 a6).natAbs := (Nat.one_mul _).symm
    _ < u.natAbs ^ 12 * (disc a1 a2 a3 a4 a6).natAbs := Nat.mul_lt_mul_of_pos_right hu12 hd_pos

-- ============================================================================
-- SECTION 5: Xedni Congruence-Lift Residual & Mestre-Nagao Algebra
-- ============================================================================

theorem xedni_lift_residual_decomposition (p A B u1 u2 u3 u4 u6 X Y : Int) :
    evalWeierstrass (p * u1) (p * u2) (p * u3) (A + p * u4) (B + p * u6) X Y =
      (Y ^ 2 - (X ^ 3 + A * X + B))
      + p * (X * Y * u1 - X ^ 2 * u2 + Y * u3 - X * u4 - u6) := by
  unfold evalWeierstrass
  have t1 : p * u1 * X * Y = p * (X * Y * u1) := by
    calc
      p * u1 * X * Y = p * (u1 * (X * Y)) := by rw [Int.mul_assoc, Int.mul_assoc]
      _ = p * (X * Y * u1) := by rw [Int.mul_comm u1 (X * Y)]
  have t2 : p * u2 * X ^ 2 = p * (X ^ 2 * u2) := by
    rw [Int.mul_assoc, Int.mul_comm u2 (X ^ 2)]
  have t3 : p * u3 * Y = p * (Y * u3) := by
    rw [Int.mul_assoc, Int.mul_comm u3 Y]
  have t4 : (A + p * u4) * X = A * X + p * (X * u4) := by
    rw [Int.add_mul, Int.mul_assoc, Int.mul_comm u4 X]
  rw [t1, t2, t3, t4]
  rw [Int.mul_sub, Int.mul_sub, Int.mul_add, Int.mul_sub]
  omega

theorem xedni_lift_exact_implies_modp_on_curve {p A B u1 u2 u3 u4 u6 X Y : Int}
    (hzero : evalWeierstrass (p * u1) (p * u2) (p * u3) (A + p * u4) (B + p * u6) X Y = 0) :
    p ∣ (X ^ 3 + A * X + B - Y ^ 2) := by
  rw [xedni_lift_residual_decomposition] at hzero
  refine ⟨X * Y * u1 - X ^ 2 * u2 + Y * u3 - X * u4 - u6, ?_⟩
  omega

theorem xedni_lift_linear_equation_iff {p A B u1 u2 u3 u4 u6 X Y R : Int}
    (hp : p ≠ 0)
    (hres : X ^ 3 + A * X + B - Y ^ 2 = p * R) :
    evalWeierstrass (p * u1) (p * u2) (p * u3) (A + p * u4) (B + p * u6) X Y = 0 ↔
      X * Y * u1 - X ^ 2 * u2 + Y * u3 - X * u4 - u6 = R := by
  rw [xedni_lift_residual_decomposition]
  have h1 : Y ^ 2 - (X ^ 3 + A * X + B) = -(p * R) := by omega
  rw [h1]
  constructor
  · intro hz
    have hmul : p * (X * Y * u1 - X ^ 2 * u2 + Y * u3 - X * u4 - u6 - R) = 0 := by
      rw [Int.mul_sub]
      omega
    rcases Int.mul_eq_zero.mp hmul with hp0 | hd0
    · exact False.elim (hp hp0)
    · omega
  · intro heq
    rw [heq]
    omega

theorem xedni_lift_kernel_invariance {p A B u1 u2 u3 u4 u6 v1 v2 v3 v4 v6 X Y t : Int}
    (h0 : evalWeierstrass (p * u1) (p * u2) (p * u3) (A + p * u4) (B + p * u6) X Y = 0)
    (hker : X * Y * v1 - X ^ 2 * v2 + Y * v3 - X * v4 - v6 = 0) :
    evalWeierstrass
      (p * (u1 + t * v1)) (p * (u2 + t * v2)) (p * (u3 + t * v3))
      (A + p * (u4 + t * v4)) (B + p * (u6 + t * v6)) X Y = 0 := by
  rw [xedni_lift_residual_decomposition] at h0 ⊢
  have hlin :
      X * Y * (u1 + t * v1) - X ^ 2 * (u2 + t * v2) + Y * (u3 + t * v3)
        - X * (u4 + t * v4) - (u6 + t * v6) =
      (X * Y * u1 - X ^ 2 * u2 + Y * u3 - X * u4 - u6)
        + t * (X * Y * v1 - X ^ 2 * v2 + Y * v3 - X * v4 - v6) := by
    rw [Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_add]
    have a1 : X * Y * (t * v1) = t * (X * Y * v1) := by
      rw [← Int.mul_assoc, Int.mul_comm (X * Y) t, Int.mul_assoc]
    have a2 : X ^ 2 * (t * v2) = t * (X ^ 2 * v2) := by
      rw [← Int.mul_assoc, Int.mul_comm (X ^ 2) t, Int.mul_assoc]
    have a3 : Y * (t * v3) = t * (Y * v3) := by
      rw [← Int.mul_assoc, Int.mul_comm Y t, Int.mul_assoc]
    have a4 : X * (t * v4) = t * (X * v4) := by
      rw [← Int.mul_assoc, Int.mul_comm X t, Int.mul_assoc]
    rw [a1, a2, a3, a4, Int.mul_sub, Int.mul_sub, Int.mul_add, Int.mul_sub]
    omega
  rw [hlin, hker, Int.mul_zero, Int.add_zero]
  exact h0

theorem xedni_lift_reduces_modp_a1 (p u1 : Int) : p ∣ (p * u1) := ⟨u1, rfl⟩
theorem xedni_lift_reduces_modp_a2 (p u2 : Int) : p ∣ (p * u2) := ⟨u2, rfl⟩
theorem xedni_lift_reduces_modp_a3 (p u3 : Int) : p ∣ (p * u3) := ⟨u3, rfl⟩
theorem xedni_lift_reduces_modp_a4 (p A u4 : Int) : p ∣ ((A + p * u4) - A) := by
  refine ⟨u4, ?_⟩; omega
theorem xedni_lift_reduces_modp_a6 (p B u6 : Int) : p ∣ ((B + p * u6) - B) := by
  refine ⟨u6, ?_⟩; omega

-- Exact Mestre-Nagao Term Numerator & Monotonicity Theorems
def mestreNum (q aq : Int) : Int := (q + 1 - aq) - (q - 1)

theorem mestre_num_eq_two_sub_aq (q aq : Int) : mestreNum q aq = 2 - aq := by
  unfold mestreNum; omega

theorem mestre_num_pos_of_aq_lt_two {q aq : Int} (h : aq < 2) : 0 < mestreNum q aq := by
  rw [mestre_num_eq_two_sub_aq]; omega

theorem mestre_num_neg_of_aq_gt_two {q aq : Int} (h : 2 < aq) : mestreNum q aq < 0 := by
  rw [mestre_num_eq_two_sub_aq]; omega

theorem mestre_num_zero_at_two (q : Int) : mestreNum q 2 = 0 := by
  rw [mestre_num_eq_two_sub_aq]; omega

theorem mestre_term_cross_diff (q a1 a2 : Int) :
    mestreNum q a1 * (q + 1 - a2) - mestreNum q a2 * (q + 1 - a1) =
      (q - 1) * (a2 - a1) := by
  rw [mestre_num_eq_two_sub_aq, mestre_num_eq_two_sub_aq]
  rw [Int.sub_mul, Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_sub, Int.mul_sub]
  have hcomm : a1 * a2 = a2 * a1 := Int.mul_comm a1 a2
  have hq1 : a1 * (q + 1) = q * a1 + a1 := by
    rw [Int.mul_add, Int.mul_one, Int.mul_comm a1 q]
  have hq2 : a2 * (q + 1) = q * a2 + a2 := by
    rw [Int.mul_add, Int.mul_one, Int.mul_comm a2 q]
  have h2 : (q - 1) * (a2 - a1) = q * a2 - q * a1 - a2 + a1 := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.one_mul, Int.one_mul]; omega
  rw [hq1, hq2, hcomm, h2]
  omega

/-- Exact Mestre-Nagao Single-Prime Monotonicity:
    for any good prime `q >= 2`, strictly smaller Frobenius trace `a_q` (i.e. strictly larger `#E(F_q)`)
    strictly increases the Mestre-Nagao summand `(1 - (q-1)/#E(F_q))`. -/
theorem mestre_term_strict_mono_in_neg_aq {q a1 a2 : Int}
    (hq : 2 ≤ q) (ha : a1 < a2) :
    mestreNum q a2 * (q + 1 - a1) < mestreNum q a1 * (q + 1 - a2) := by
  have hdiff := mestre_term_cross_diff q a1 a2
  have hpos : 0 < (q - 1) * (a2 - a1) := Int.mul_pos (by omega) (by omega)
  omega

theorem nagao_term_cross_diff (q a1 a2 : Int) :
    (-a1) * (q + 1 - a2) - (-a2) * (q + 1 - a1) = (q + 1) * (a2 - a1) := by
  rw [Int.neg_mul, Int.neg_mul, Int.mul_sub, Int.mul_sub]
  have hcomm : a1 * a2 = a2 * a1 := Int.mul_comm a1 a2
  have hq1 : a1 * (q + 1) = (q + 1) * a1 := Int.mul_comm a1 (q + 1)
  have hq2 : a2 * (q + 1) = (q + 1) * a2 := Int.mul_comm a2 (q + 1)
  rw [hq1, hq2, hcomm, Int.mul_sub]
  omega

theorem nagao_term_strict_mono_in_neg_aq {q a1 a2 : Int}
    (hq : 2 ≤ q) (ha : a1 < a2) :
    (-a2) * (q + 1 - a1) < (-a1) * (q + 1 - a2) := by
  have hdiff := nagao_term_cross_diff q a1 a2
  have hpos : 0 < (q + 1) * (a2 - a1) := Int.mul_pos (by omega) (by omega)
  omega

theorem hasse_count_pos {q aq : Int} (h : aq < q + 1) : 0 < q + 1 - aq := by omega

theorem mestre_shift_eq_nagao_plus_two (q aq : Int) :
    mestreNum q aq = (-aq) + 2 := by
  rw [mestre_num_eq_two_sub_aq]; omega

-- ============================================================================
-- SECTION 6: Combinatorial Box Size & Multi-Prime Obstruction Accounting
-- ============================================================================

def boxCard (B r : Nat) : Nat := (2 * B + 1) ^ r

def canonicalBoxCard (B r : Nat) : Nat := ((2 * B + 1) ^ r - 1) / 2

theorem boxCard_r4_B3 : boxCard 3 4 = 2401 := by decide
theorem canonicalBoxCard_r4_B3 : canonicalBoxCard 3 4 = 1200 := by decide
theorem canonicalBoxCard_r4_B4 : canonicalBoxCard 4 4 = 3280 := by decide
theorem total_cold_candidates_280_lifts : 280 * canonicalBoxCard 3 4 = 336000 := by decide
theorem total_filtered_candidates_28_curves : 28 * canonicalBoxCard 4 4 = 91840 := by decide

theorem canonicalBoxCard_double_plus_one (B r : Nat) :
    2 * canonicalBoxCard B r + 1 = boxCard B r := by
  unfold canonicalBoxCard boxCard
  have hodd : (2 * B + 1) ^ r % 2 = 1 := by
    induction r with
    | zero => rfl
    | succ k ih =>
        rw [Nat.pow_succ, Nat.mul_mod, ih]
        omega
  have hge1 : 1 ≤ (2 * B + 1) ^ r := Nat.one_le_pow r (2 * B + 1) (by omega)
  omega

theorem boxCard_pos (B r : Nat) : 0 < boxCard B r :=
  Nat.pow_pos (by omega)

theorem boxCard_mono_B {B1 B2 : Nat} (h : B1 ≤ B2) (r : Nat) :
    boxCard B1 r ≤ boxCard B2 r :=
  nat_pow_mono_base (by omega) r

theorem boxCard_mono_r (B : Nat) {r1 r2 : Nat} (h : r1 ≤ r2) :
    boxCard B r1 ≤ boxCard B r2 :=
  Nat.pow_le_pow_right (by omega) h

theorem xedni_full_obstruction_summary {G : Type} {gG : AddGroupLike G}
    {ps : List G} {us vs : List Int} {N : Nat} (hN : 1 < N)
    (hind : ZLinIndep gG ps) :
    (∀ ms : List Int, ms.length = ps.length → linCombG gG ms ps = gG.zero →
      (∀ m ∈ ms, m = 0) ∧
      dotInt ms vs = 0 ∧
      Nat.gcd (dotInt ms vs).natAbs N = N ∧
      Nat.gcd (dotInt ms vs).natAbs N ≠ 1 ∧
      (∀ k : Int, CongMod N (xedniLinComb ms us vs k) 0)) := by
  intro ms hlen hrel
  exact ⟨hind ms hlen hrel,
         zlinindep_forces_sv_zero hind hlen hrel,
         zlinindep_gcd_sv_eq_N hind N hlen hrel,
         zlinindep_not_coprime hind hN hlen hrel,
         zlinindep_zero_linear_equations_on_k hind N hlen hrel⟩

end SilvermanXedniHeightRankWall

-- Standard-axiom verification (compile-time check)
#print axioms SilvermanXedniHeightRankWall.xedni_global_to_modp_recovery_sound
#print axioms SilvermanXedniHeightRankWall.xedni_recovery_from_coprime
#print axioms SilvermanXedniHeightRankWall.good_prime_local_obstruction_witness
#print axioms SilvermanXedniHeightRankWall.finite_box_multi_prime_certification
#print axioms SilvermanXedniHeightRankWall.zlinindep_no_mod_inv
#print axioms SilvermanXedniHeightRankWall.disc_scale_weight12
#print axioms SilvermanXedniHeightRankWall.weierstrass_1728_disc_eq_c4_cubed_sub_c6_sq
#print axioms SilvermanXedniHeightRankWall.xedni_lift_exact_implies_modp_on_curve
#print axioms SilvermanXedniHeightRankWall.mestre_term_strict_mono_in_neg_aq
#print axioms SilvermanXedniHeightRankWall.xedni_full_obstruction_summary
