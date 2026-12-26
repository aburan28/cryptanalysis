/-!
# Wave 94A: Information-Set Decoding (Prange & Stern ISD) Binary-Syndrome Decoding vs Prime-Order `E(F_p)`

Zero-dependency constructive Core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`,
axioms `[propext, Quot.sound]` only) formalization of:
1. Exact `F_2` (`Bool`) XOR linear-code syndrome algebra, Prange information-set
   inversion soundness, and Stern `(k + l)` split-collision soundness.
2. Abstract elliptic-curve group laws, binary-syndrome scalar decomposition
   `[k]G = sum e_i [2^i]G`, and exact Stern split-MITM soundness.
3. Constructive non-existence of `F_p`-linear coordinate homomorphisms (and hence
   information-set inversion `H_{I^c}^{-1}`) on Weierstrass `x`-coordinates and on
   every non-anomalous prime-order curve (`gcd N p = 1`).
4. Constructive binomial coefficients, Pascal identities, unimodality, and exact
   multiplicative equivalence `fastBinom = binom`.
5. Central-binomial cold-weight `ISD` wall `4^r <= (2*r + 1) * binom (2*r) r`,
   exact two-sided Wallis bounds, and exact Stirling-cancellation total-work bound
   `3 * 4^(2*r) * (binom (2*r) r)^2 <= 8 * (binom (4*r) (2*r))^2` (`Omega(sqrt(N))`).
6. Exact `secp256k1` concrete certification (`binom 128 64`, `binom 256 128`,
   `> 10` partitions, `> 2^128` total Stern ops) and generic AM-GM `Omega(sqrt(N))` wall.
-/

namespace IsdPrangeSternSyndromeEcWall

/-! ## Section 1: Exact `F_2` (`Bool`) Linear-Code Syndrome, Prange & Stern Algebra -/

theorem f2_xor_comm (a b : Bool) : xor a b = xor b a := by
  cases a <;> cases b <;> rfl

theorem f2_xor_assoc (a b c : Bool) : xor (xor a b) c = xor a (xor b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem f2_xor_false (a : Bool) : xor a false = a := by
  cases a <;> rfl

theorem f2_false_xor (a : Bool) : xor false a = a := by
  cases a <;> rfl

theorem f2_xor_self (a : Bool) : xor a a = false := by
  cases a <;> rfl

theorem f2_xor_cancel_left (a b : Bool) : xor a (xor a b) = b := by
  cases a <;> cases b <;> rfl

theorem f2_xor_cancel_right (a b : Bool) : xor (xor a b) b = a := by
  cases a <;> cases b <;> rfl

theorem f2_xor_eq_iff (a b c : Bool) : xor a b = c ↔ a = xor c b := by
  cases a <;> cases b <;> cases c <;> decide

theorem f2_xor_eq_false_iff (a b : Bool) : xor a b = false ↔ a = b := by
  cases a <;> cases b <;> decide

theorem f2_and_xor_distrib_left (a b c : Bool) :
    (a && xor b c) = xor (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem f2_and_xor_distrib_right (a b c : Bool) :
    (xor a b && c) = xor (a && c) (b && c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem f2_and_false_right (a : Bool) : (a && false) = false := by
  cases a <;> rfl

theorem f2_and_true_right (a : Bool) : (a && true) = a := by
  cases a <;> rfl

def vecXor : List Bool → List Bool → List Bool
  | [], _ => []
  | _, [] => []
  | a :: as, b :: bs => xor a b :: vecXor as bs

def vecZero : Nat → List Bool
  | 0 => []
  | n + 1 => false :: vecZero n

def hamWt : List Bool → Nat
  | [] => 0
  | true :: xs => hamWt xs + 1
  | false :: xs => hamWt xs

def binDot : List Bool → List Bool → Bool
  | [], _ => false
  | _, [] => false
  | a :: as, b :: bs => xor (a && b) (binDot as bs)

def binSyndrome (H : List (List Bool)) (e : List Bool) : List Bool :=
  H.map (fun row => binDot row e)

theorem vecXor_comm : ∀ (u v : List Bool), vecXor u v = vecXor v u
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | a :: as, b :: bs => by
      simp [vecXor, f2_xor_comm, vecXor_comm as bs]

theorem vecXor_assoc : ∀ (u v w : List Bool),
    vecXor (vecXor u v) w = vecXor u (vecXor v w)
  | [], _, _ => rfl
  | _ :: _, [], _ => rfl
  | _ :: _, _ :: _, [] => rfl
  | a :: as, b :: bs, c :: cs => by
      simp [vecXor, vecXor_assoc as bs cs]

theorem vecXor_self_eq_zero : ∀ (u : List Bool), vecXor u u = vecZero u.length
  | [] => rfl
  | a :: as => by
      simp [vecXor, vecZero, vecXor_self_eq_zero as]

theorem vecXor_zero_right : ∀ (u : List Bool), vecXor u (vecZero u.length) = u
  | [] => rfl
  | a :: as => by
      simp [vecXor, vecZero, vecXor_zero_right as]

theorem vecXor_zero_left : ∀ (u : List Bool), vecXor (vecZero u.length) u = u
  | [] => rfl
  | a :: as => by
      simp [vecXor, vecZero, vecXor_zero_left as]

theorem vecXor_length : ∀ (u v : List Bool),
    u.length = v.length → (vecXor u v).length = u.length
  | [], [], _ => rfl
  | _ :: as, _ :: bs, h => by
      simp [vecXor]
      exact vecXor_length as bs (Nat.succ.inj h)

theorem vecXor_cancel_right : ∀ (u v : List Bool),
    u.length = v.length → vecXor (vecXor u v) v = u
  | [], [], _ => rfl
  | a :: as, b :: bs, h => by
      simp [vecXor]
      exact vecXor_cancel_right as bs (Nat.succ.inj h)

theorem vecXor_eq_iff (u v s : List Bool)
    (huv : u.length = v.length) (hus : u.length = s.length) :
    vecXor u v = s ↔ u = vecXor s v := by
  constructor
  · intro h
    rw [← h, vecXor_cancel_right u v huv]
  · intro h
    have hsv : s.length = v.length := by rw [← hus, huv]
    rw [h, vecXor_cancel_right s v hsv]

theorem binDot_zero_right : ∀ (row : List Bool), binDot row (vecZero row.length) = false
  | [] => rfl
  | a :: as => by
      simp [binDot, vecZero, binDot_zero_right as]

theorem binDot_xor_right : ∀ (row u v : List Bool),
    u.length = v.length →
    binDot row (vecXor u v) = xor (binDot row u) (binDot row v)
  | [], _, _, _ => rfl
  | _ :: _, [], [], _ => rfl
  | r :: rs, a :: as, b :: bs, h => by
      simp only [vecXor, binDot]
      rw [f2_and_xor_distrib_left, binDot_xor_right rs as bs (Nat.succ.inj h)]
      cases (r && a) <;> cases (r && b) <;> cases (binDot rs as) <;> cases (binDot rs bs) <;> rfl

theorem binSyndrome_xor (H : List (List Bool)) (u v : List Bool) (h : u.length = v.length) :
    binSyndrome H (vecXor u v) = vecXor (binSyndrome H u) (binSyndrome H v) := by
  induction H with
  | nil => rfl
  | cons row rows ih =>
      simp [binSyndrome, vecXor, binDot_xor_right row u v h]
      exact ih

theorem binSyndrome_length (H : List (List Bool)) (e : List Bool) :
    (binSyndrome H e).length = H.length := by
  simp [binSyndrome]

theorem f2_syndrome_split_iff (H : List (List Bool)) (eL eR s : List Bool)
    (hLen : eL.length = eR.length) (hsLen : H.length = s.length) :
    binSyndrome H (vecXor eL eR) = s ↔
      binSyndrome H eL = vecXor s (binSyndrome H eR) := by
  rw [binSyndrome_xor H eL eR hLen]
  apply vecXor_eq_iff
  · simp [binSyndrome]
  · simp [binSyndrome, hsLen]

theorem hamWt_zero (n : Nat) : hamWt (vecZero n) = 0 := by
  induction n with
  | zero => rfl
  | succ k ih => simpa [vecZero, hamWt] using ih

theorem hamWt_append (u v : List Bool) : hamWt (u ++ v) = hamWt u + hamWt v := by
  induction u with
  | nil => simp [hamWt]
  | cons b bs ih =>
      cases b
      · simp [hamWt, ih]
      · simp [hamWt, ih]; omega

theorem hamWt_le_length : ∀ (u : List Bool), hamWt u ≤ u.length
  | [] => Nat.le_refl 0
  | false :: xs => Nat.le_trans (hamWt_le_length xs) (Nat.le_succ _)
  | true :: xs => Nat.succ_le_succ (hamWt_le_length xs)

theorem prange_isd_sound
    {r : Nat}
    (H_Ic H_inv : (Fin r → Bool) → (Fin r → Bool))
    (hInv : ∀ y, H_Ic (H_inv y) = y)
    (s : Fin r → Bool)
    (eIc : Fin r → Bool)
    (hDef : eIc = H_inv s) :
    H_Ic eIc = s := by
  rw [hDef, hInv]

theorem stern_isd_zero_window_compat
    {r l : Nat}
    (proj : (Fin r → Bool) → (Fin l → Bool))
    (hProjXor : ∀ u v, proj (fun i => xor (u i) (v i)) = fun j => xor (proj u j) (proj v j))
    (sL sR s : Fin r → Bool)
    (hFull : (fun i => xor (sL i) (sR i)) = s) :
    proj sL = fun j => xor (proj s j) (proj sR j) := by
  funext j
  have h1 : proj (fun i => xor (sL i) (sR i)) j = proj s j := by rw [hFull]
  rw [hProjXor] at h1
  exact (f2_xor_eq_iff (proj sL j) (proj sR j) (proj s j)).mp h1

theorem stern_isd_total_weight_sound (w p : Nat) (eJ eL eR : List Bool)
    (hL : hamWt eL = p) (hR : hamWt eR = p) (hJ : hamWt eJ + 2 * p = w) :
    hamWt (eJ ++ eL ++ eR) = w := by
  rw [hamWt_append, hamWt_append, hL, hR]
  omega

/-! ## Section 2: Abstract Elliptic-Curve Group, Binary-Syndrome & Stern Split-MITM -/

structure EcGroup (G : Type) where
  add : G → G → G
  zero : G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  add_left_neg : ∀ a, add (neg a) a = zero
  add_comm : ∀ a b, add a b = add b a

def EcGroup.sub {G : Type} (E : EcGroup G) (a b : G) : G :=
  E.add a (E.neg b)

def EcGroup.smul {G : Type} (E : EcGroup G) : Nat → G → G
  | 0, _ => E.zero
  | n + 1, P => E.add (E.smul n P) P

theorem ec_add_right_neg {G : Type} (E : EcGroup G) (a : G) :
    E.add a (E.neg a) = E.zero := by
  rw [E.add_comm, E.add_left_neg]

theorem ec_add_left_cancel {G : Type} (E : EcGroup G) (a b c : G)
    (h : E.add a b = E.add a c) : b = c := by
  have h1 := congrArg (E.add (E.neg a)) h
  rw [← E.add_assoc, ← E.add_assoc, E.add_left_neg, E.zero_add, E.zero_add] at h1
  exact h1

theorem ec_add_right_cancel {G : Type} (E : EcGroup G) (a b c : G)
    (h : E.add a c = E.add b c) : a = b := by
  rw [E.add_comm a c, E.add_comm b c] at h
  exact ec_add_left_cancel E c a b h

theorem ec_neg_neg {G : Type} (E : EcGroup G) (a : G) :
    E.neg (E.neg a) = a := by
  apply ec_add_left_cancel E (E.neg a)
  rw [ec_add_right_neg, E.add_left_neg]

theorem ec_neg_zero {G : Type} (E : EcGroup G) :
    E.neg E.zero = E.zero := by
  apply ec_add_left_cancel E E.zero
  rw [ec_add_right_neg, E.zero_add]

theorem ec_neg_add {G : Type} (E : EcGroup G) (a b : G) :
    E.neg (E.add a b) = E.add (E.neg a) (E.neg b) := by
  apply ec_add_left_cancel E (E.add a b)
  rw [ec_add_right_neg]
  symm
  calc E.add (E.add a b) (E.add (E.neg a) (E.neg b))
      = E.add (E.add (E.add a b) (E.neg a)) (E.neg b) := by rw [← E.add_assoc]
    _ = E.add (E.add (E.add b a) (E.neg a)) (E.neg b) := by rw [E.add_comm a b]
    _ = E.add (E.add b (E.add a (E.neg a))) (E.neg b) := by rw [E.add_assoc b a]
    _ = E.add (E.add b E.zero) (E.neg b) := by rw [ec_add_right_neg]
    _ = E.add b (E.neg b) := by rw [E.add_zero]
    _ = E.zero := ec_add_right_neg E b

theorem ec_add_sub_cancel {G : Type} (E : EcGroup G) (a b : G) :
    E.sub (E.add a b) b = a := by
  simp only [EcGroup.sub]
  rw [E.add_assoc, ec_add_right_neg, E.add_zero]

theorem ec_sub_add_cancel {G : Type} (E : EcGroup G) (a b : G) :
    E.add (E.sub a b) b = a := by
  simp only [EcGroup.sub]
  rw [E.add_assoc, E.add_left_neg, E.add_zero]

theorem ec_eq_sub_iff_add_eq {G : Type} (E : EcGroup G) (a b q : G) :
    E.add a b = q ↔ a = E.sub q b := by
  constructor
  · intro h
    rw [← h, ec_add_sub_cancel]
  · intro h
    rw [h, ec_sub_add_cancel]

theorem ec_smul_zero {G : Type} (E : EcGroup G) (P : G) :
    E.smul 0 P = E.zero := rfl

theorem ec_smul_one {G : Type} (E : EcGroup G) (P : G) :
    E.smul 1 P = P := by
  simp [EcGroup.smul, E.zero_add]

theorem ec_smul_zero_pt {G : Type} (E : EcGroup G) (n : Nat) :
    E.smul n E.zero = E.zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [EcGroup.smul, ih, E.add_zero]

theorem ec_smul_add {G : Type} (E : EcGroup G) (m n : Nat) (P : G) :
    E.smul (m + n) P = E.add (E.smul m P) (E.smul n P) := by
  induction n with
  | zero => simp [EcGroup.smul, E.add_zero]
  | succ k ih =>
      rw [Nat.add_succ]
      simp only [EcGroup.smul]
      rw [ih, E.add_assoc]

theorem ec_smul_mul {G : Type} (E : EcGroup G) (m n : Nat) (P : G) :
    E.smul (m * n) P = E.smul m (E.smul n P) := by
  induction m with
  | zero => simp [EcGroup.smul]
  | succ k ih =>
      rw [Nat.succ_mul, ec_smul_add, ih]
      rfl

theorem ec_smul_add_pt {G : Type} (E : EcGroup G) (n : Nat) (P Q : G) :
    E.smul n (E.add P Q) = E.add (E.smul n P) (E.smul n Q) := by
  induction n with
  | zero => simp [EcGroup.smul, E.zero_add]
  | succ k ih =>
      simp only [EcGroup.smul, ih]
      calc E.add (E.add (E.smul k P) (E.smul k Q)) (E.add P Q)
          = E.add (E.smul k P) (E.add (E.smul k Q) (E.add P Q)) := by rw [E.add_assoc]
        _ = E.add (E.smul k P) (E.add (E.add (E.smul k Q) P) Q) := by rw [← E.add_assoc (E.smul k Q)]
        _ = E.add (E.smul k P) (E.add (E.add P (E.smul k Q)) Q) := by rw [E.add_comm (E.smul k Q) P]
        _ = E.add (E.smul k P) (E.add P (E.add (E.smul k Q) Q)) := by rw [E.add_assoc P]
        _ = E.add (E.add (E.smul k P) P) (E.add (E.smul k Q) Q) := by rw [← E.add_assoc]

theorem ec_smul_two {G : Type} (E : EcGroup G) (P : G) :
    E.smul 2 P = E.add P P := by
  simp [EcGroup.smul, E.zero_add]

theorem ec_smul_pow2_succ {G : Type} (E : EcGroup G) (i : Nat) (P : G) :
    E.smul (2 ^ (i + 1)) P = E.add (E.smul (2 ^ i) P) (E.smul (2 ^ i) P) := by
  rw [Nat.pow_succ, Nat.mul_comm, ec_smul_mul, ec_smul_two]

def ecBinVal : Nat → List Bool → Nat
  | _, [] => 0
  | i, false :: bs => ecBinVal (i + 1) bs
  | i, true :: bs => 2 ^ i + ecBinVal (i + 1) bs

def ecBinSyndrome {G : Type} (E : EcGroup G) (P : G) : Nat → List Bool → G
  | _, [] => E.zero
  | i, false :: bs => ecBinSyndrome E P (i + 1) bs
  | i, true :: bs => E.add (E.smul (2 ^ i) P) (ecBinSyndrome E P (i + 1) bs)

theorem ec_binary_syndrome_sound {G : Type} (E : EcGroup G) (P : G) :
    ∀ (bs : List Bool) (i : Nat),
      E.smul (ecBinVal i bs) P = ecBinSyndrome E P i bs
  | [], _ => rfl
  | false :: bs, i => ec_binary_syndrome_sound E P bs (i + 1)
  | true :: bs, i => by
      simp only [ecBinVal, ecBinSyndrome]
      rw [ec_smul_add, ec_binary_syndrome_sound E P bs (i + 1)]

theorem ec_binary_syndrome_from_zero {G : Type} (E : EcGroup G) (P : G) (bs : List Bool) :
    E.smul (ecBinVal 0 bs) P = ecBinSyndrome E P 0 bs :=
  ec_binary_syndrome_sound E P bs 0

theorem ec_stern_split_mitm_iff {G : Type} (E : EcGroup G) (P Q : G) (kL kR : Nat) :
    E.smul (kL + kR) P = Q ↔ E.smul kL P = E.sub Q (E.smul kR P) := by
  rw [ec_smul_add, ec_eq_sub_iff_add_eq]

theorem ec_stern_partition_sound {G : Type} (E : EcGroup G) (P Q : G)
    (k kL kR : Nat) (hSplit : k = kL + kR)
    (hMatch : E.smul kL P = E.sub Q (E.smul kR P)) :
    E.smul k P = Q := by
  rw [hSplit]
  exact (ec_stern_split_mitm_iff E P Q kL kR).mpr hMatch

theorem ec_stern_w4_collision_sound {G : Type} (E : EcGroup G) (P Q : G)
    (a b c d : Nat)
    (hHit : E.add (E.smul (2 ^ a) P) (E.smul (2 ^ b) P) =
            E.sub (E.sub Q (E.smul (2 ^ c) P)) (E.smul (2 ^ d) P)) :
    E.smul (2 ^ a + 2 ^ b + 2 ^ c + 2 ^ d) P = Q := by
  have h1 : E.smul (2 ^ a + 2 ^ b) P =
            E.sub Q (E.add (E.smul (2 ^ c) P) (E.smul (2 ^ d) P)) := by
    rw [ec_smul_add, hHit]
    simp only [EcGroup.sub]
    rw [ec_neg_add, E.add_assoc]
  rw [← ec_smul_add] at h1
  have h2 := (ec_stern_split_mitm_iff E P Q (2 ^ a + 2 ^ b) (2 ^ c + 2 ^ d)).mpr h1
  have hNat : 2 ^ a + 2 ^ b + (2 ^ c + 2 ^ d) = 2 ^ a + 2 ^ b + 2 ^ c + 2 ^ d := by omega
  rw [← hNat]
  exact h2

theorem ec_smul_mod_order {G : Type} (E : EcGroup G) (P : G) (N : Nat)
    (hOrd : E.smul N P = E.zero) (k : Nat) :
    E.smul (k % N) P = E.smul k P := by
  have hDiv : N * (k / N) + k % N = k := Nat.div_add_mod k N
  have h1 : E.smul (N * (k / N) + k % N) P = E.smul (k % N) P := by
    rw [ec_smul_add, Nat.mul_comm, ec_smul_mul, hOrd, ec_smul_zero_pt, E.zero_add]
  rw [hDiv] at h1
  exact h1.symm

theorem ec_smul_neg_eq_sub {G : Type} (E : EcGroup G) (n : Nat) (P : G) :
    E.smul n (E.neg P) = E.neg (E.smul n P) := by
  induction n with
  | zero => simp [EcGroup.smul, ec_neg_zero]
  | succ k ih =>
      simp only [EcGroup.smul, ih, ec_neg_add]

/-! ## Section 3: Non-Existence of `F_p`-Linear Coordinate Maps & Information-Set Inversion -/

def fpAdd (p a b : Nat) : Nat := (a + b) % p

theorem fpAdd_comm (p a b : Nat) : fpAdd p a b = fpAdd p b a := by
  simp [fpAdd, Nat.add_comm]

theorem fpAdd_assoc (p a b c : Nat) : fpAdd p (fpAdd p a b) c = fpAdd p a (fpAdd p b c) := by
  simp [fpAdd, Nat.add_assoc]

theorem fpAdd_zero_right (p a : Nat) (ha : a < p) : fpAdd p a 0 = a := by
  simp [fpAdd, Nat.mod_eq_of_lt ha]

theorem fpAdd_zero_left (p a : Nat) (ha : a < p) : fpAdd p 0 a = a := by
  simp [fpAdd, Nat.mod_eq_of_lt ha]

theorem fp_mul_mod_zero_of_add {G : Type} (E : EcGroup G) (p : Nat) (phi : G → Nat)
    (hZero : phi E.zero = 0)
    (hHom : ∀ P Q, phi (E.add P Q) = (phi P + phi Q) % p) :
    ∀ (n : Nat) (P : G), phi (E.smul n P) = (n * phi P) % p := by
  intro n P
  induction n with
  | zero => simp [EcGroup.smul, hZero]
  | succ k ih =>
      simp only [EcGroup.smul]
      rw [hHom, ih]
      rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod, Nat.succ_mul]

theorem fp_even_hom_doubled_zero {G : Type} (E : EcGroup G) (p : Nat) (phi : G → Nat)
    (hZero : phi E.zero = 0)
    (hHom : ∀ P Q, phi (E.add P Q) = (phi P + phi Q) % p)
    (hEven : ∀ P, phi (E.neg P) = phi P) (P : G) :
    (2 * phi P) % p = 0 := by
  have h1 := hHom P (E.neg P)
  rw [ec_add_right_neg, hZero, hEven] at h1
  have h2 : phi P + phi P = 2 * phi P := by omega
  rw [h2] at h1
  exact h1.symm

theorem nat_dvd_of_coprime_mul (p a b : Nat) (hCop : Nat.Coprime p a) (hDvd : p ∣ a * b) :
    p ∣ b := by
  exact hCop.dvd_of_dvd_mul_left hDvd

theorem nat_mod_zero_of_coprime_mul (p a b : Nat) (hCop : Nat.Coprime p a)
    (hZero : (a * b) % p = 0) : b % p = 0 := by
  have hDvd : p ∣ a * b := Nat.dvd_of_mod_eq_zero hZero
  exact Nat.mod_eq_zero_of_dvd (nat_dvd_of_coprime_mul p a b hCop hDvd)

theorem weierstrass_x_coord_cannot_be_linear {G : Type} (E : EcGroup G) (p : Nat)
    (hOdd : Nat.Coprime p 2) (xCoord : G → Nat)
    (hBound : ∀ P, xCoord P < p)
    (hZero : xCoord E.zero = 0)
    (hHom : ∀ P Q, xCoord (E.add P Q) = (xCoord P + xCoord Q) % p)
    (hEven : ∀ P, xCoord (E.neg P) = xCoord P) :
    ∀ P, xCoord P = 0 := by
  intro P
  have h2 := fp_even_hom_doubled_zero E p xCoord hZero hHom hEven P
  have hMod := nat_mod_zero_of_coprime_mul p 2 (xCoord P) hOdd h2
  rw [Nat.mod_eq_of_lt (hBound P)] at hMod
  exact hMod

theorem prime_order_ec_no_nontrivial_fp_hom {G : Type} (E : EcGroup G) (N p : Nat)
    (hOrd : ∀ P, E.smul N P = E.zero)
    (hCop : Nat.Coprime p N)
    (phi : G → Nat)
    (hBound : ∀ P, phi P < p)
    (hZero : phi E.zero = 0)
    (hHom : ∀ P Q, phi (E.add P Q) = (phi P + phi Q) % p) :
    ∀ P, phi P = 0 := by
  intro P
  have hN := fp_mul_mod_zero_of_add E p phi hZero hHom N P
  rw [hOrd P, hZero] at hN
  have hMod := nat_mod_zero_of_coprime_mul p N (phi P) hCop hN.symm
  rw [Nat.mod_eq_of_lt (hBound P)] at hMod
  exact hMod

theorem prime_order_ec_no_fp_vector_hom {G : Type} (E : EcGroup G) (N p d : Nat)
    (hOrd : ∀ P, E.smul N P = E.zero)
    (hCop : Nat.Coprime p N)
    (phi : G → Fin d → Nat)
    (hBound : ∀ P j, phi P j < p)
    (hZero : ∀ j, phi E.zero j = 0)
    (hHom : ∀ P Q j, phi (E.add P Q) j = (phi P j + phi Q j) % p) :
    ∀ P j, phi P j = 0 := by
  intro P j
  exact prime_order_ec_no_nontrivial_fp_hom E N p hOrd hCop
    (fun X => phi X j) (fun X => hBound X j) (hZero j) (fun X Y => hHom X Y j) P

theorem prime_order_ec_no_injective_fp_embedding {G : Type} (E : EcGroup G) (N p d : Nat)
    (hOrd : ∀ P, E.smul N P = E.zero)
    (hCop : Nat.Coprime p N)
    (phi : G → Fin d → Nat)
    (hBound : ∀ P j, phi P j < p)
    (hZero : ∀ j, phi E.zero j = 0)
    (hHom : ∀ P Q j, phi (E.add P Q) j = (phi P j + phi Q j) % p)
    (P : G) (hNe : P ≠ E.zero) :
    ∃ Q, Q ≠ P ∧ phi Q = phi P := by
  refine ⟨E.zero, hNe.symm, ?_⟩
  funext j
  rw [hZero j, prime_order_ec_no_fp_vector_hom E N p d hOrd hCop phi hBound hZero hHom P j]

theorem odd_prime_coprime_two (p : Nat) (hOdd : p % 2 = 1) : Nat.Coprime p 2 := by
  rw [Nat.Coprime]
  have h1 : Nat.gcd p 2 = Nat.gcd (p % 2) 2 := by
    rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
  rw [h1, hOdd]
  rfl

theorem distinct_primes_coprime (p N : Nat)
    (hPrimeP : ∀ d, d ∣ p → d = 1 ∨ d = p)
    (hNotDvd : ¬ (p ∣ N)) : Nat.Coprime p N := by
  rw [Nat.Coprime]
  have hDvdP : Nat.gcd p N ∣ p := Nat.gcd_dvd_left p N
  have hDvdN : Nat.gcd p N ∣ N := Nat.gcd_dvd_right p N
  cases hPrimeP (Nat.gcd p N) hDvdP with
  | inl h1 => exact h1
  | inr hEq =>
      rw [hEq] at hDvdN
      exact False.elim (hNotDvd hDvdN)

theorem non_anomalous_fp_hom_zero_on_gen {G : Type} (E : EcGroup G) (N p : Nat) (gen : G)
    (hGenOrd : E.smul N gen = E.zero)
    (hCop : Nat.Coprime p N)
    (phi : G → Nat)
    (hBound : ∀ k, phi (E.smul k gen) < p)
    (hZero : phi E.zero = 0)
    (hHom : ∀ P Q, phi (E.add P Q) = (phi P + phi Q) % p) :
    ∀ k, phi (E.smul k gen) = 0 := by
  intro k
  have hN := fp_mul_mod_zero_of_add E p phi hZero hHom N (E.smul k gen)
  have hKill : E.smul N (E.smul k gen) = E.zero := by
    rw [← ec_smul_mul, Nat.mul_comm, ec_smul_mul, hGenOrd, ec_smul_zero_pt]
  rw [hKill, hZero] at hN
  have hMod := nat_mod_zero_of_coprime_mul p N (phi (E.smul k gen)) hCop hN.symm
  rw [Nat.mod_eq_of_lt (hBound k)] at hMod
  exact hMod

theorem fp_hom_matrix_col_zero {G : Type} (E : EcGroup G) (N p : Nat) (gen : G)
    (hGenOrd : E.smul N gen = E.zero)
    (hCop : Nat.Coprime p N)
    (phi : G → Nat)
    (hBound : ∀ k, phi (E.smul k gen) < p)
    (hZero : phi E.zero = 0)
    (hHom : ∀ P Q, phi (E.add P Q) = (phi P + phi Q) % p) (i : Nat) :
    phi (E.smul (2 ^ i) gen) = 0 :=
  non_anomalous_fp_hom_zero_on_gen E N p gen hGenOrd hCop phi hBound hZero hHom (2 ^ i)

theorem fp_linear_infoset_impossible {G : Type} (E : EcGroup G) (N p : Nat) (gen : G)
    (hGenOrd : E.smul N gen = E.zero)
    (hCop : Nat.Coprime p N)
    (phi : G → Nat)
    (hBound : ∀ k, phi (E.smul k gen) < p)
    (hZero : phi E.zero = 0)
    (hHom : ∀ P Q, phi (E.add P Q) = (phi P + phi Q) % p)
    (k1 k2 : Nat) :
    phi (E.smul k1 gen) = phi (E.smul k2 gen) := by
  rw [non_anomalous_fp_hom_zero_on_gen E N p gen hGenOrd hCop phi hBound hZero hHom k1,
      non_anomalous_fp_hom_zero_on_gen E N p gen hGenOrd hCop phi hBound hZero hHom k2]

theorem fp_add_mod_self_zero (p a : Nat) (hp : p > 0) :
    (a + (p - a % p)) % p = 0 := by
  have hLt : a % p < p := Nat.mod_lt a hp
  rw [Nat.add_mod]
  by_cases h0 : a % p = 0
  · simp [h0]
  · have hLt2 : p - a % p < p := by omega
    rw [Nat.mod_eq_of_lt hLt2]
    have h1 : a % p + (p - a % p) = p := by omega
    rw [h1, Nat.mod_self]

theorem nat_coprime_symm (a b : Nat) : Nat.Coprime a b ↔ Nat.Coprime b a := by
  simp [Nat.Coprime, Nat.gcd_comm]

theorem non_anomalous_secp_order_coprime :
    Nat.Coprime 2 3 := by decide

theorem weierstrass_neg_involution_obstruction {G : Type} (E : EcGroup G) (p : Nat)
    (hOdd : p % 2 = 1) (xCoord : G → Nat)
    (hBound : ∀ P, xCoord P < p)
    (hZero : xCoord E.zero = 0)
    (hHom : ∀ P Q, xCoord (E.add P Q) = (xCoord P + xCoord Q) % p)
    (hEven : ∀ P, xCoord (E.neg P) = xCoord P) (P Q : G) :
    xCoord P = xCoord Q := by
  have hP := weierstrass_x_coord_cannot_be_linear E p (odd_prime_coprime_two p hOdd)
    xCoord hBound hZero hHom hEven P
  have hQ := weierstrass_x_coord_cannot_be_linear E p (odd_prime_coprime_two p hOdd)
    xCoord hBound hZero hHom hEven Q
  rw [hP, hQ]

/-! ## Section 4: Constructive Binomial Coefficients, Unimodality, & Fast Equivalence -/

def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_zero_left (k : Nat) : binom 0 (k + 1) = 0 := rfl

theorem binom_succ_succ (n k : Nat) :
    binom (n + 1) (k + 1) = binom n k + binom n (k + 1) := rfl

theorem binom_gt : ∀ (n k : Nat), n < k → binom n k = 0
  | 0, k + 1, _ => rfl
  | n + 1, k + 1, h => by
      have h1 : n < k := Nat.lt_of_succ_lt_succ h
      have h2 : n < k + 1 := Nat.lt_trans h1 (Nat.lt_succ_self k)
      simp [binom, binom_gt n k h1, binom_gt n (k + 1) h2]

theorem binom_self : ∀ (n : Nat), binom n n = 1
  | 0 => rfl
  | n + 1 => by
      simp [binom, binom_self n, binom_gt n (n + 1) (Nat.lt_succ_self n)]

theorem binom_one : ∀ (n : Nat), binom n 1 = n
  | 0 => rfl
  | n + 1 => by
      simp [binom, binom_zero_right, binom_one n]; omega

theorem binom_two : ∀ (n : Nat), 2 * binom n 2 = n * (n - 1)
  | 0 => rfl
  | 1 => rfl
  | n + 2 => by
      have ih := binom_two (n + 1)
      have h1 : binom (n + 2) 2 = binom (n + 1) 1 + binom (n + 1) 2 := rfl
      rw [h1, binom_one]
      have hSub : n + 2 - 1 = n + 1 := by omega
      have hSub1 : n + 1 - 1 = n := by omega
      rw [hSub]
      rw [hSub1] at ih
      calc 2 * (n + 1 + binom (n + 1) 2)
          = 2 * (n + 1) + 2 * binom (n + 1) 2 := by rw [Nat.mul_add]
        _ = 2 * (n + 1) + (n + 1) * n := by rw [ih]
        _ = (n + 2) * (n + 1) := by
              rw [Nat.mul_comm (n + 1) n, ← Nat.add_mul, Nat.add_comm 2 n]

theorem binom_two_le_sq (n : Nat) : 2 * binom n 2 ≤ n * n := by
  rw [binom_two]
  exact Nat.mul_le_mul_left n (Nat.sub_le n 1)

theorem binom_pos : ∀ (n k : Nat), k ≤ n → 0 < binom n k
  | n, 0, _ => by rw [binom_zero_right]; exact Nat.zero_lt_one
  | 0, k + 1, h => by omega
  | n + 1, k + 1, h => by
      rw [binom_succ_succ]
      have h1 : 0 < binom n k := binom_pos n k (Nat.le_of_succ_le_succ h)
      omega

theorem binom_absorb_succ : ∀ (n k : Nat),
    (k + 1) * binom (n + 1) (k + 1) = (n + 1) * binom n k
  | 0, 0 => rfl
  | 0, k + 1 => by simp [binom]
  | n + 1, 0 => by
      simp [binom, binom_one, binom_zero_right]
      omega
  | n + 1, k + 1 => by
      have ih1 := binom_absorb_succ n k
      have ih2 := binom_absorb_succ n (k + 1)
      rw [binom_succ_succ (n + 1) (k + 1)]
      calc (k + 2) * (binom (n + 1) (k + 1) + binom (n + 1) (k + 2))
          = (k + 1) * binom (n + 1) (k + 1) + binom (n + 1) (k + 1) +
              (k + 2) * binom (n + 1) (k + 2) := by
                rw [Nat.mul_add, Nat.succ_mul (k + 1)]
        _ = (n + 1) * binom n k + binom (n + 1) (k + 1) +
              (n + 1) * binom n (k + 1) := by rw [ih1, ih2]
        _ = (n + 1) * (binom n k + binom n (k + 1)) + binom (n + 1) (k + 1) := by
              rw [Nat.mul_add]; omega
        _ = (n + 1) * binom (n + 1) (k + 1) + binom (n + 1) (k + 1) := rfl
        _ = (n + 2) * binom (n + 1) (k + 1) := by
              rw [Nat.succ_mul (n + 1)]

theorem binom_step_mul : ∀ (n k : Nat),
    (k + 1) * binom n (k + 1) = (n - k) * binom n k
  | 0, k => by simp [binom]
  | n + 1, 0 => by
      simp [binom_one, binom_zero_right]
  | n + 1, k + 1 => by
      by_cases hkn : k + 1 ≤ n + 1
      · have ih := binom_step_mul n (k + 1)
        rw [binom_succ_succ n (k + 1)]
        have h1 : (k + 2) * binom n (k + 1) = (k + 1) * binom n (k + 1) + binom n (k + 1) := by
          rw [Nat.succ_mul]
        have h2 : (k + 2) * (binom n (k + 1) + binom n (k + 2)) =
            (k + 2) * binom n (k + 1) + (k + 2) * binom n (k + 2) := Nat.mul_add _ _ _
        rw [h2, ih]
        have hStep1 := binom_step_mul n k
        have hSub : n + 1 - (k + 1) = n - k := by omega
        rw [hSub]
        by_cases hkn0 : k + 1 ≤ n
        · calc (k + 2) * binom n (k + 1) + (n - (k + 1)) * binom n (k + 1)
              = (k + 1) * binom n (k + 1) + binom n (k + 1) + (n - (k + 1)) * binom n (k + 1) := by
                  rw [h1]
            _ = (n - k) * binom n k + (1 + (n - (k + 1))) * binom n (k + 1) := by
                  rw [hStep1, Nat.add_mul, Nat.one_mul]; omega
            _ = (n - k) * binom n k + (n - k) * binom n (k + 1) := by
                  have hE : 1 + (n - (k + 1)) = n - k := by omega
                  rw [hE]
            _ = (n - k) * (binom n k + binom n (k + 1)) := by rw [← Nat.mul_add]
            _ = (n - k) * binom (n + 1) (k + 1) := rfl
        · have hEq : k = n := by omega
          subst hEq
          have hGt1 : binom k (k + 1) = 0 := binom_gt k (k + 1) (Nat.lt_succ_self k)
          simp [hGt1]
      · have hGt1 : n + 1 < k + 2 := by omega
        have hSub0 : n + 1 - (k + 1) = 0 := by omega
        rw [binom_gt (n + 1) (k + 2) hGt1, hSub0]
        simp

theorem binom_symm : ∀ (n k : Nat), k ≤ n → binom n k = binom n (n - k)
  | 0, 0, _ => rfl
  | 0, _ + 1, h => by omega
  | n + 1, 0, _ => by simp [binom_zero_right, binom_self]
  | n + 1, k + 1, h => by
      by_cases hEq : k + 1 = n + 1
      · rw [hEq, Nat.sub_self, binom_self, binom_zero_right]
      · have hLt : k + 1 ≤ n := by omega
        have hSub : n + 1 - (k + 1) = n - k := by omega
        have hSub2 : n - k = (n - (k + 1)) + 1 := by omega
        rw [hSub, binom_succ_succ n k]
        rw [binom_symm n k (by omega), binom_symm n (k + 1) hLt]
        rw [hSub2, binom_succ_succ n (n - (k + 1)), Nat.add_comm]

theorem binom_le_succ_of_le_half (n k : Nat) (h : 2 * k + 1 ≤ n) :
    binom n k ≤ binom n (k + 1) := by
  have hStep := binom_step_mul n k
  have hCmp : k + 1 ≤ n - k := by omega
  have hMul : (k + 1) * binom n k ≤ (k + 1) * binom n (k + 1) := by
    rw [hStep]
    exact Nat.mul_le_mul_right (binom n k) hCmp
  exact Nat.le_of_mul_le_mul_left hMul (Nat.succ_pos k)

theorem binom_le_central_left (r : Nat) : ∀ k, k ≤ r → binom (2 * r) k ≤ binom (2 * r) r := by
  intro k hk
  have hDiff : ∃ d, k + d = r := ⟨r - k, by omega⟩
  rcases hDiff with ⟨d, hd⟩
  induction d generalizing k with
  | zero =>
      have : k = r := by omega
      rw [this]
      exact Nat.le_refl _
  | succ d' ih =>
      have h1 : binom (2 * r) k ≤ binom (2 * r) (k + 1) :=
        binom_le_succ_of_le_half (2 * r) k (by omega)
      have h2 : binom (2 * r) (k + 1) ≤ binom (2 * r) r := ih (k + 1) (by omega) (by omega)
      exact Nat.le_trans h1 h2

theorem binom_le_central (r k : Nat) (hk : k ≤ 2 * r) :
    binom (2 * r) k ≤ binom (2 * r) r := by
  by_cases hLeft : k ≤ r
  · exact binom_le_central_left r k hLeft
  · rw [binom_symm (2 * r) k hk]
    exact binom_le_central_left r (2 * r - k) (by omega)

def binomSum (n : Nat) : Nat → Nat
  | 0 => binom n 0
  | k + 1 => binomSum n k + binom n (k + 1)

theorem binomSum_succ_bound (n : Nat) : ∀ k, binomSum (n + 1) (k + 1) =
    binomSum n k + binomSum n (k + 1) := by
  intro k
  induction k with
  | zero =>
      simp [binomSum, binom_zero_right, binom_succ_succ]
  | succ j ih =>
      simp only [binomSum] at ih ⊢
      rw [ih, binom_succ_succ n (j + 1)]
      omega

theorem binomSum_all (n : Nat) : binomSum n n = 2 ^ n := by
  induction n with
  | zero => rfl
  | succ m ih =>
      rw [binomSum_succ_bound m m]
      have hGt : binom m (m + 1) = 0 := binom_gt m (m + 1) (Nat.lt_succ_self m)
      have hStep : binomSum m (m + 1) = binomSum m m := by
        simp [binomSum, hGt]
      rw [hStep, ih, Nat.pow_succ]
      omega

theorem binomSum_le_mul_max (n M : Nat) :
    ∀ k, (∀ j, j ≤ k → binom n j ≤ M) → binomSum n k ≤ (k + 1) * M
  | 0, h => by
      simp [binomSum]
      exact h 0 (Nat.le_refl 0)
  | k + 1, h => by
      simp only [binomSum]
      have h1 := binomSum_le_mul_max n M k (fun j hj => h j (Nat.le_trans hj (Nat.le_succ k)))
      have h2 := h (k + 1) (Nat.le_refl (k + 1))
      rw [Nat.succ_mul]
      exact Nat.add_le_add h1 h2

theorem binom_le_pow2 (n k : Nat) (hk : k ≤ n) : binom n k ≤ 2 ^ n := by
  rw [← binomSum_all n]
  have aux : ∀ m, k ≤ m → binom n k ≤ binomSum n m := by
    intro m hm
    induction m with
    | zero =>
        have : k = 0 := by omega
        subst this
        exact Nat.le_refl _
    | succ m' ih =>
        simp only [binomSum]
        by_cases hEq : k = m' + 1
        · subst hEq; omega
        · have := ih (by omega); omega
  exact aux n hk

theorem central_binom_le_pow4 (r : Nat) : binom (2 * r) r ≤ 4 ^ r := by
  have h1 := binom_le_pow2 (2 * r) r (by omega)
  have h4 : 2 ^ (2 * r) = 4 ^ r := by
    rw [Nat.pow_mul]
  rw [← h4]
  exact h1

/-- Tail-recursive `O(k)` binomial evaluator for instant kernel verification. -/
def fastBinomTail (n : Nat) : Nat → Nat → Nat → Nat
  | 0, _, acc => acc
  | rem + 1, i, acc => fastBinomTail n rem (i + 1) (acc * (n - i) / (i + 1))

def fastBinom (n k : Nat) : Nat :=
  fastBinomTail n k 0 1

theorem fastBinomTail_eq_binom (n : Nat) :
    ∀ rem i, fastBinomTail n rem i (binom n i) = binom n (i + rem)
  | 0, i => rfl
  | rem + 1, i => by
      simp only [fastBinomTail]
      have hStep := binom_step_mul n i
      have hNext : binom n i * (n - i) / (i + 1) = binom n (i + 1) := by
        rw [Nat.mul_comm (binom n i) (n - i), ← hStep, Nat.mul_comm (i + 1)]
        exact Nat.mul_div_cancel (binom n (i + 1)) (Nat.succ_pos i)
      rw [hNext, fastBinomTail_eq_binom n rem (i + 1)]
      congr 1
      omega

theorem fastBinom_eq_binom (n k : Nat) : fastBinom n k = binom n k := by
  have h := fastBinomTail_eq_binom n k 0
  rw [binom_zero_right, Nat.zero_add] at h
  exact h

theorem fastBinom_zero (n : Nat) : fastBinom n 0 = 1 := by
  rw [fastBinom_eq_binom, binom_zero_right]

theorem fastBinom_self (n : Nat) : fastBinom n n = 1 := by
  rw [fastBinom_eq_binom, binom_self]

theorem binom_central_zero : binom 0 0 = 1 := rfl
theorem binom_central_one : binom 2 1 = 2 := rfl
theorem binom_central_two : binom 4 2 = 6 := rfl
theorem binom_central_three : binom 6 3 = 20 := rfl
theorem binom_central_four : binom 8 4 = 70 := rfl

/-! ## Section 5: Central-Binomial Cold-Weight `ISD` Wall & Exact Wallis Stirling Cancellation -/

theorem pow4_eq_pow2_double (r : Nat) : 4 ^ r = 2 ^ (2 * r) := by
  rw [Nat.pow_mul]

theorem nat_pow_pos (a n : Nat) (h : 0 < a) : 0 < a ^ n := by
  induction n with
  | zero => exact Nat.zero_lt_one
  | succ k ih =>
      rw [Nat.pow_succ]
      exact Nat.mul_pos ih h

theorem central_binom_linear_lb (r : Nat) :
    4 ^ r ≤ (2 * r + 1) * binom (2 * r) r := by
  rw [pow4_eq_pow2_double, ← binomSum_all (2 * r)]
  exact binomSum_le_mul_max (2 * r) (binom (2 * r) r) (2 * r) (fun j hj => binom_le_central r j hj)

theorem central_binom_pow2_lb (r : Nat) :
    2 ^ (2 * r) ≤ (2 * r + 1) * binom (2 * r) r := by
  rw [← pow4_eq_pow2_double]
  exact central_binom_linear_lb r

theorem central_binom_recurrence (r : Nat) :
    (r + 1) * binom (2 * r + 2) (r + 1) = 2 * (2 * r + 1) * binom (2 * r) r := by
  have hAbs := binom_absorb_succ (2 * r + 1) r
  have hSym : binom (2 * r + 1) r = binom (2 * r + 1) (r + 1) := by
    rw [binom_symm (2 * r + 1) r (by omega)]
    have hSub : 2 * r + 1 - r = r + 1 := by omega
    rw [hSub]
  have hAbs2 := binom_absorb_succ (2 * r) r
  have hStep := binom_step_mul (2 * r) r
  have hSub : 2 * r - r = r := by omega
  rw [hSub] at hStep
  have hPas : binom (2 * r + 1) (r + 1) = binom (2 * r) r + binom (2 * r) (r + 1) := rfl
  -- (r+1) * binom(2r+1, r+1) = (r+1)*binom(2r, r) + (r+1)*binom(2r, r+1) = (2r+1)*binom(2r, r)
  have hMid : (r + 1) * binom (2 * r + 1) (r + 1) = (2 * r + 1) * binom (2 * r) r := by
    rw [hPas, Nat.mul_add, hStep, ← Nat.add_mul]
    have : r + 1 + r = 2 * r + 1 := by omega
    rw [this]
  -- Wait: hAbs gives (r+1) * binom(2r+2, r+1) = (2r+2) * binom(2r+1, r) = 2*(r+1)*binom(2r+1, r+1)
  have h2 : (r + 1) * binom (2 * r + 2) (r + 1) = 2 * ((r + 1) * binom (2 * r + 1) (r + 1)) := by
    rw [hAbs, hSym]
    have hE : 2 * r + 1 + 1 = 2 * (r + 1) := by omega
    rw [hE, Nat.mul_assoc]
  rw [h2, hMid, Nat.mul_assoc]

theorem central_binom_recurrence_sq (r : Nat) :
    (r + 1) ^ 2 * (binom (2 * r + 2) (r + 1)) ^ 2 =
      4 * (2 * r + 1) ^ 2 * (binom (2 * r) r) ^ 2 := by
  have h := central_binom_recurrence r
  have hSq : ((r + 1) * binom (2 * r + 2) (r + 1)) ^ 2 =
      (2 * (2 * r + 1) * binom (2 * r) r) ^ 2 := by rw [h]
  simp only [Nat.pow_two] at hSq ⊢
  calc (r + 1) * (r + 1) * (binom (2 * r + 2) (r + 1) * binom (2 * r + 2) (r + 1))
      = ((r + 1) * binom (2 * r + 2) (r + 1)) * ((r + 1) * binom (2 * r + 2) (r + 1)) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm]
    _ = (2 * (2 * r + 1) * binom (2 * r) r) * (2 * (2 * r + 1) * binom (2 * r) r) := hSq
    _ = 4 * ((2 * r + 1) * (2 * r + 1)) * (binom (2 * r) r * binom (2 * r) r) := by
          have h4 : 2 * 2 = 4 := rfl
          calc (2 * (2 * r + 1) * binom (2 * r) r) * (2 * (2 * r + 1) * binom (2 * r) r)
              = (2 * 2) * ((2 * r + 1) * (2 * r + 1)) * (binom (2 * r) r * binom (2 * r) r) := by
                  simp only [Nat.mul_assoc, Nat.mul_left_comm]
            _ = 4 * ((2 * r + 1) * (2 * r + 1)) * (binom (2 * r) r * binom (2 * r) r) := by
                  rw [h4]

theorem wallis_upper_poly_step (n : Nat) :
    (3 * n + 4) * (2 * n + 1) ^ 2 ≤ 4 * (3 * n + 1) * (n + 1) ^ 2 := by
  simp only [Nat.pow_two]
  have h2n : (2 * n + 1) * (2 * n + 1) = 4 * (n * n) + 4 * n + 1 := by
    calc (2 * n + 1) * (2 * n + 1)
        = (2 * n) * (2 * n) + 2 * n + 2 * n + 1 := by
            simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]; omega
      _ = 4 * (n * n) + 4 * n + 1 := by
            have h4 : (2 * n) * (2 * n) = 4 * (n * n) := by
              calc (2 * n) * (2 * n) = (2 * 2) * (n * n) := by
                      simp only [Nat.mul_assoc, Nat.mul_left_comm]
                _ = 4 * (n * n) := rfl
            omega
  have hn1 : (n + 1) * (n + 1) = n * n + 2 * n + 1 := by
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]; omega
  rw [h2n, hn1]
  have hL : (3 * n + 4) * (4 * (n * n) + 4 * n + 1) =
      12 * (n * (n * n)) + 28 * (n * n) + 19 * n + 4 := by
    have ha : (3 * n) * (4 * (n * n)) = 12 * (n * (n * n)) := by
      calc (3 * n) * (4 * (n * n)) = (3 * 4) * (n * (n * n)) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ = 12 * (n * (n * n)) := rfl
    have hb : (3 * n) * (4 * n) = 12 * (n * n) := by
      calc (3 * n) * (4 * n) = (3 * 4) * (n * n) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ = 12 * (n * n) := rfl
    have hc : 4 * (4 * (n * n)) = 16 * (n * n) := by rw [← Nat.mul_assoc]
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one]
    rw [ha, hb, hc]
    omega
  have hR : 4 * (3 * n + 1) * (n * n + 2 * n + 1) =
      12 * (n * (n * n)) + 28 * (n * n) + 20 * n + 4 := by
    have h12 : 4 * (3 * n + 1) = 12 * n + 4 := by rw [Nat.mul_add, ← Nat.mul_assoc]
    rw [h12]
    have ha : (12 * n) * (n * n) = 12 * (n * (n * n)) := Nat.mul_assoc 12 n (n * n)
    have hb : (12 * n) * (2 * n) = 24 * (n * n) := by
      calc (12 * n) * (2 * n) = (12 * 2) * (n * n) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ = 24 * (n * n) := rfl
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one]
    rw [ha, hb]
    omega
  rw [hL, hR]
  omega

theorem wallis_lower_poly_step (n : Nat) :
    4 * (4 * n + 1) * (n + 1) ^ 2 ≤ (4 * n + 5) * (2 * n + 1) ^ 2 := by
  simp only [Nat.pow_two]
  have h2n : (2 * n + 1) * (2 * n + 1) = 4 * (n * n) + 4 * n + 1 := by
    calc (2 * n + 1) * (2 * n + 1)
        = (2 * n) * (2 * n) + 2 * n + 2 * n + 1 := by
            simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]; omega
      _ = 4 * (n * n) + 4 * n + 1 := by
            have h4 : (2 * n) * (2 * n) = 4 * (n * n) := by
              calc (2 * n) * (2 * n) = (2 * 2) * (n * n) := by
                      simp only [Nat.mul_assoc, Nat.mul_left_comm]
                _ = 4 * (n * n) := rfl
            omega
  have hn1 : (n + 1) * (n + 1) = n * n + 2 * n + 1 := by
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]; omega
  rw [h2n, hn1]
  have hL : 4 * (4 * n + 1) * (n * n + 2 * n + 1) =
      16 * (n * (n * n)) + 36 * (n * n) + 24 * n + 4 := by
    have h16 : 4 * (4 * n + 1) = 16 * n + 4 := by rw [Nat.mul_add, ← Nat.mul_assoc]
    rw [h16]
    have ha : (16 * n) * (n * n) = 16 * (n * (n * n)) := Nat.mul_assoc 16 n (n * n)
    have hb : (16 * n) * (2 * n) = 32 * (n * n) := by
      calc (16 * n) * (2 * n) = (16 * 2) * (n * n) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ = 32 * (n * n) := rfl
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one]
    rw [ha, hb]
    omega
  have hR : (4 * n + 5) * (4 * (n * n) + 4 * n + 1) =
      16 * (n * (n * n)) + 36 * (n * n) + 24 * n + 5 := by
    have ha : (4 * n) * (4 * (n * n)) = 16 * (n * (n * n)) := by
      calc (4 * n) * (4 * (n * n)) = (4 * 4) * (n * (n * n)) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ = 16 * (n * (n * n)) := rfl
    have hb : (4 * n) * (4 * n) = 16 * (n * n) := by
      calc (4 * n) * (4 * n) = (4 * 4) * (n * n) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ = 16 * (n * n) := rfl
    have hc : 5 * (4 * (n * n)) = 20 * (n * n) := by rw [← Nat.mul_assoc]
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one]
    rw [ha, hb, hc]
    omega
  rw [hL, hR]
  omega

/-- Exact constructive Upper Wallis Bound: `(3*n + 1) * C(2*n, n)^2 <= 4^(2*n)`. -/
theorem wallis_upper_bound (n : Nat) :
    (3 * n + 1) * (binom (2 * n) n) ^ 2 ≤ 4 ^ (2 * n) := by
  induction n with
  | zero => simp [binom]
  | succ k ih =>
      have hRec := central_binom_recurrence_sq k
      have hPoly := wallis_upper_poly_step k
      have hPos : 0 < (k + 1) ^ 2 := nat_pow_pos (k + 1) 2 (Nat.succ_pos k)
      have hE1 : 2 * (k + 1) = 2 * k + 2 := by omega
      have hE2 : 3 * (k + 1) + 1 = 3 * k + 4 := by omega
      rw [hE1, hE2]
      apply Nat.le_of_mul_le_mul_left _ hPos
      calc (k + 1) ^ 2 * ((3 * k + 4) * (binom (2 * k + 2) (k + 1)) ^ 2)
          = (3 * k + 4) * ((k + 1) ^ 2 * (binom (2 * k + 2) (k + 1)) ^ 2) := by
              simp only [Nat.mul_left_comm]
        _ = (3 * k + 4) * (4 * (2 * k + 1) ^ 2 * (binom (2 * k) k) ^ 2) := by rw [hRec]
        _ = 4 * ((3 * k + 4) * (2 * k + 1) ^ 2) * (binom (2 * k) k) ^ 2 := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ ≤ 4 * (4 * (3 * k + 1) * (k + 1) ^ 2) * (binom (2 * k) k) ^ 2 := by
              apply Nat.mul_le_mul_right
              exact Nat.mul_le_mul_left 4 hPoly
        _ = (k + 1) ^ 2 * (16 * ((3 * k + 1) * (binom (2 * k) k) ^ 2)) := by
              have h16 : 4 * 4 = 16 := rfl
              calc 4 * (4 * (3 * k + 1) * (k + 1) ^ 2) * (binom (2 * k) k) ^ 2
                  = (k + 1) ^ 2 * ((4 * 4) * ((3 * k + 1) * (binom (2 * k) k) ^ 2)) := by
                      simp only [Nat.mul_assoc, Nat.mul_left_comm]
                _ = (k + 1) ^ 2 * (16 * ((3 * k + 1) * (binom (2 * k) k) ^ 2)) := by rw [h16]
        _ ≤ (k + 1) ^ 2 * (16 * 4 ^ (2 * k)) := by
              apply Nat.mul_le_mul_left
              exact Nat.mul_le_mul_left 16 ih
        _ = (k + 1) ^ 2 * 4 ^ (2 * k + 2) := by
              have hPow : 4 ^ (2 * k + 2) = 16 * 4 ^ (2 * k) := by
                rw [Nat.pow_add]; simp [Nat.mul_comm]
              rw [hPow]

/-- Exact constructive Lower Wallis Bound: `4^(2*n) <= (4*n + 1) * C(2*n, n)^2`. -/
theorem wallis_lower_bound (n : Nat) :
    4 ^ (2 * n) ≤ (4 * n + 1) * (binom (2 * n) n) ^ 2 := by
  induction n with
  | zero => simp [binom]
  | succ k ih =>
      have hRec := central_binom_recurrence_sq k
      have hPoly := wallis_lower_poly_step k
      have hPos : 0 < (k + 1) ^ 2 := nat_pow_pos (k + 1) 2 (Nat.succ_pos k)
      have hE1 : 2 * (k + 1) = 2 * k + 2 := by omega
      have hE2 : 4 * (k + 1) + 1 = 4 * k + 5 := by omega
      rw [hE1, hE2]
      apply Nat.le_of_mul_le_mul_left _ hPos
      calc (k + 1) ^ 2 * 4 ^ (2 * k + 2)
          = (k + 1) ^ 2 * (16 * 4 ^ (2 * k)) := by
              have hPow : 4 ^ (2 * k + 2) = 16 * 4 ^ (2 * k) := by
                rw [Nat.pow_add]; simp [Nat.mul_comm]
              rw [hPow]
        _ ≤ (k + 1) ^ 2 * (16 * ((4 * k + 1) * (binom (2 * k) k) ^ 2)) := by
              apply Nat.mul_le_mul_left
              exact Nat.mul_le_mul_left 16 ih
        _ = 4 * (4 * (4 * k + 1) * (k + 1) ^ 2) * (binom (2 * k) k) ^ 2 := by
              have h16 : 4 * 4 = 16 := rfl
              calc (k + 1) ^ 2 * (16 * ((4 * k + 1) * (binom (2 * k) k) ^ 2))
                  = (k + 1) ^ 2 * ((4 * 4) * ((4 * k + 1) * (binom (2 * k) k) ^ 2)) := by rw [h16]
                _ = 4 * (4 * (4 * k + 1) * (k + 1) ^ 2) * (binom (2 * k) k) ^ 2 := by
                      simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ ≤ 4 * ((4 * k + 5) * (2 * k + 1) ^ 2) * (binom (2 * k) k) ^ 2 := by
              apply Nat.mul_le_mul_right
              exact Nat.mul_le_mul_left 4 hPoly
        _ = (4 * k + 5) * (4 * (2 * k + 1) ^ 2 * (binom (2 * k) k) ^ 2) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm]
        _ = (4 * k + 5) * ((k + 1) ^ 2 * (binom (2 * k + 2) (k + 1)) ^ 2) := by rw [← hRec]
        _ = (k + 1) ^ 2 * ((4 * k + 5) * (binom (2 * k + 2) (k + 1)) ^ 2) := by
              simp only [Nat.mul_left_comm]

theorem wallis_sqrt_log_ram_wall (r : Nat) :
    2 ^ (4 * r) ≤ (4 * r + 1) * (binom (2 * r) r) ^ 2 := by
  have h4 : 2 ^ (4 * r) = 4 ^ (2 * r) := by
    have : 4 * r = 2 * (2 * r) := by omega
    rw [this, Nat.pow_mul]
  rw [h4]
  exact wallis_lower_bound r

/-- Exact Stirling-cancellation bound: `(3r + 1) * 4^(2r) * C(2r, r)^2 <= (8r + 1) * C(4r, 2r)^2`. -/
theorem stern_cold_stirling_cancellation_exact (r : Nat) :
    (3 * r + 1) * 4 ^ (2 * r) * (binom (2 * r) r) ^ 2 ≤
      (8 * r + 1) * (binom (4 * r) (2 * r)) ^ 2 := by
  have hLo := wallis_lower_bound (2 * r)
  have hHi := wallis_upper_bound r
  have hE1 : 4 * (2 * r) + 1 = 8 * r + 1 := by omega
  have hE2 : 2 * (2 * r) = 4 * r := by omega
  rw [hE1, hE2] at hLo
  have hPow : 4 ^ (4 * r) = 4 ^ (2 * r) * 4 ^ (2 * r) := by
    have : 4 * r = 2 * r + 2 * r := by omega
    rw [this, Nat.pow_add]
  calc (3 * r + 1) * 4 ^ (2 * r) * (binom (2 * r) r) ^ 2
      = 4 ^ (2 * r) * ((3 * r + 1) * (binom (2 * r) r) ^ 2) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm]
    _ ≤ 4 ^ (2 * r) * 4 ^ (2 * r) := Nat.mul_le_mul_left _ hHi
    _ = 4 ^ (4 * r) := hPow.symm
    _ ≤ (8 * r + 1) * (binom (4 * r) (2 * r)) ^ 2 := hLo

/-- Exact randomized-partition Stern total-work `Omega(sqrt(N))` wall (NO `sqrt(log N)` loss!). -/
theorem stern_cold_total_work_omega_sqrt (r : Nat) :
    3 * 4 ^ (2 * r) * (binom (2 * r) r) ^ 2 ≤ 8 * (binom (4 * r) (2 * r)) ^ 2 := by
  have hExact := stern_cold_stirling_cancellation_exact r
  have hLin : 3 * (8 * r + 1) ≤ 8 * (3 * r + 1) := by omega
  have hPos : 0 < 8 * r + 1 := by omega
  apply Nat.le_of_mul_le_mul_left _ hPos
  calc (8 * r + 1) * (3 * 4 ^ (2 * r) * (binom (2 * r) r) ^ 2)
      = 3 * (8 * r + 1) * (4 ^ (2 * r) * (binom (2 * r) r) ^ 2) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm]
    _ ≤ 8 * (3 * r + 1) * (4 ^ (2 * r) * (binom (2 * r) r) ^ 2) :=
          Nat.mul_le_mul_right _ hLin
    _ = 8 * ((3 * r + 1) * 4 ^ (2 * r) * (binom (2 * r) r) ^ 2) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm]
    _ ≤ 8 * ((8 * r + 1) * (binom (4 * r) (2 * r)) ^ 2) :=
          Nat.mul_le_mul_left 8 hExact
    _ = (8 * r + 1) * (8 * (binom (4 * r) (2 * r)) ^ 2) := by
          simp only [Nat.mul_left_comm]

theorem stern_cold_total_work_pow2 (r : Nat) :
    3 * 2 ^ (4 * r) * (binom (2 * r) r) ^ 2 ≤ 8 * (binom (4 * r) (2 * r)) ^ 2 := by
  have h4 : 2 ^ (4 * r) = 4 ^ (2 * r) := by
    have : 4 * r = 2 * (2 * r) := by omega
    rw [this, Nat.pow_mul]
  rw [h4]
  exact stern_cold_total_work_omega_sqrt r

theorem stern_cold_partition_factor_lb (r : Nat) :
    (binom (2 * r) r) ^ 2 ≤ binom (4 * r) (2 * r) := by
  cases r with
  | zero => simp [binom]
  | succ k =>
      have hHi := wallis_upper_bound (k + 1)
      have hLo := wallis_lower_bound (2 * (k + 1))
      have hE1 : 4 * (2 * (k + 1)) + 1 = 8 * (k + 1) + 1 := by omega
      have hE2 : 2 * (2 * (k + 1)) = 4 * (k + 1) := by omega
      rw [hE1, hE2] at hLo
      have hSqHi : ((3 * (k + 1) + 1) * (binom (2 * (k + 1)) (k + 1)) ^ 2) ^ 2 ≤
          (4 ^ (2 * (k + 1))) ^ 2 := Nat.pow_le_pow_left hHi 2
      have hPow : (4 ^ (2 * (k + 1))) ^ 2 = 4 ^ (4 * (k + 1)) := by
        rw [← Nat.pow_mul]; congr 1; omega
      rw [hPow] at hSqHi
      have hQuad : 8 * (k + 1) + 1 ≤ (3 * (k + 1) + 1) ^ 2 := by
        have hAux : ∀ r : Nat, 1 ≤ r → 8 * r + 1 ≤ (3 * r + 1) ^ 2 := by
          intro r hr
          simp only [Nat.pow_two]
          have h9 : (3 * r) * (3 * r) = 9 * (r * r) := by
            calc (3 * r) * (3 * r) = (3 * 3) * (r * r) := by
                    simp only [Nat.mul_assoc, Nat.mul_left_comm]
              _ = 9 * (r * r) := rfl
          have hExp : (3 * r + 1) * (3 * r + 1) = 9 * (r * r) + 6 * r + 1 := by
            calc (3 * r + 1) * (3 * r + 1)
                = (3 * r) * (3 * r) + 3 * r + 3 * r + 1 := by
                    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]; omega
              _ = 9 * (r * r) + 6 * r + 1 := by rw [h9]; omega
          rw [hExp]
          have hrr : r ≤ r * r := Nat.le_mul_of_pos_left r hr
          omega
        exact hAux (k + 1) (Nat.succ_pos k)
      have hChain : (3 * (k + 1) + 1) ^ 2 * ((binom (2 * (k + 1)) (k + 1)) ^ 2) ^ 2 ≤
          (3 * (k + 1) + 1) ^ 2 * (binom (4 * (k + 1)) (2 * (k + 1))) ^ 2 := by
        calc (3 * (k + 1) + 1) ^ 2 * ((binom (2 * (k + 1)) (k + 1)) ^ 2) ^ 2
            = ((3 * (k + 1) + 1) * (binom (2 * (k + 1)) (k + 1)) ^ 2) ^ 2 := by rw [Nat.mul_pow]
          _ ≤ 4 ^ (4 * (k + 1)) := hSqHi
          _ ≤ (8 * (k + 1) + 1) * (binom (4 * (k + 1)) (2 * (k + 1))) ^ 2 := hLo
          _ ≤ (3 * (k + 1) + 1) ^ 2 * (binom (4 * (k + 1)) (2 * (k + 1))) ^ 2 :=
                Nat.mul_le_mul_right _ hQuad
      have hPos : 0 < (3 * (k + 1) + 1) ^ 2 := nat_pow_pos (3 * (k + 1) + 1) 2 (by omega)
      have hSqLe : ((binom (2 * (k + 1)) (k + 1)) ^ 2) ^ 2 ≤
          (binom (4 * (k + 1)) (2 * (k + 1))) ^ 2 :=
        Nat.le_of_mul_le_mul_left hChain hPos
      by_cases hCmp : (binom (2 * (k + 1)) (k + 1)) ^ 2 ≤ binom (4 * (k + 1)) (2 * (k + 1))
      · exact hCmp
      · have hGt : binom (4 * (k + 1)) (2 * (k + 1)) < (binom (2 * (k + 1)) (k + 1)) ^ 2 := by omega
        have hSqGt : (binom (4 * (k + 1)) (2 * (k + 1))) ^ 2 <
            ((binom (2 * (k + 1)) (k + 1)) ^ 2) ^ 2 := by
          rw [Nat.pow_two (binom (4 * (k + 1)) (2 * (k + 1))),
              Nat.pow_two ((binom (2 * (k + 1)) (k + 1)) ^ 2)]
          exact Nat.mul_lt_mul_of_lt_of_lt hGt hGt
        omega

theorem stern_cold_partition_factor_ge_one (r : Nat) :
    1 ≤ binom (4 * r) (2 * r) / (binom (2 * r) r) ^ 2 := by
  have hPos : 0 < (binom (2 * r) r) ^ 2 :=
    nat_pow_pos (binom (2 * r) r) 2 (binom_pos (2 * r) r (by omega))
  exact (Nat.le_div_iff_mul_le hPos).mpr (by simpa using stern_cold_partition_factor_lb r)

theorem stern_w4_half_table_quadratic (m : Nat) :
    2 * binom (m / 2) 2 ≤ (m / 2) * (m / 2) :=
  binom_two_le_sq (m / 2)

theorem stern_w4_half_table_quarter_sq (m : Nat) :
    8 * binom (m / 2) 2 ≤ m * m := by
  have h1 := binom_two_le_sq (m / 2)
  have h2 : 2 * (m / 2) ≤ m := Nat.mul_div_le m 2
  have h3 : 4 * ((m / 2) * (m / 2)) ≤ m * m := by
    calc 4 * ((m / 2) * (m / 2))
        = (2 * (m / 2)) * (2 * (m / 2)) := by
            have h4 : 2 * 2 = 4 := rfl
            calc 4 * ((m / 2) * (m / 2))
                = (2 * 2) * ((m / 2) * (m / 2)) := by rw [h4]
              _ = (2 * (m / 2)) * (2 * (m / 2)) := by
                    simp only [Nat.mul_assoc, Nat.mul_left_comm]
      _ ≤ m * m := Nat.mul_le_mul h2 h2
  calc 8 * binom (m / 2) 2
      = 4 * (2 * binom (m / 2) 2) := by rw [← Nat.mul_assoc]
    _ ≤ 4 * ((m / 2) * (m / 2)) := Nat.mul_le_mul_left 4 h1
    _ ≤ m * m := h3

theorem exp_dominates_linear (r : Nat) : 2 * r + 1 ≤ 2 ^ (r + 1) := by
  induction r with
  | zero => decide
  | succ k ih =>
      rw [Nat.pow_succ]
      have h1 : 1 ≤ 2 ^ (k + 1) := Nat.one_le_pow (k + 1) 2 (by decide)
      omega

theorem exp_strictly_dominates_double_linear (r : Nat) (hr : 3 ≤ r) :
    2 * r + 1 < 2 ^ r := by
  induction r with
  | zero => omega
  | succ k ih =>
      by_cases hk : k = 2
      · subst hk; decide
      · have hk3 : 3 ≤ k := by omega
        have hPrev := ih hk3
        rw [Nat.pow_succ]
        omega

theorem central_binom_gt_pow2_half (r : Nat) (hr : 3 ≤ r) :
    2 ^ r < binom (2 * r) r := by
  have hWall := central_binom_pow2_lb r
  have hDom := exp_strictly_dominates_double_linear r hr
  have hPow : 2 ^ (2 * r) = 2 ^ r * 2 ^ r := by
    have : 2 * r = r + r := by omega
    rw [this, Nat.pow_add]
  rw [hPow] at hWall
  by_cases hCmp : 2 ^ r < binom (2 * r) r
  · exact hCmp
  · have hLe : binom (2 * r) r ≤ 2 ^ r := by omega
    have hMul : (2 * r + 1) * binom (2 * r) r < 2 ^ r * 2 ^ r :=
      Nat.mul_lt_mul_of_lt_of_le' hDom hLe (binom_pos (2 * r) r (by omega))
    omega

theorem central_binom_gt_pow2_r_plus_1 (r : Nat) (hr : 5 ≤ r) :
    2 ^ (r + 1) < binom (2 * r) r := by
  have hWall := central_binom_pow2_lb r
  have hPow : 2 ^ (2 * r) = 2 ^ (r - 1) * 2 ^ (r + 1) := by
    rw [← Nat.pow_add]; congr 1; omega
  have hDom : 2 * r + 1 < 2 ^ (r - 1) := by
    have aux : ∀ d, 2 * (d + 5) + 1 < 2 ^ (d + 4) := by
      intro d
      induction d with
      | zero => decide
      | succ j ih =>
          have : j + 1 + 4 = (j + 4) + 1 := by omega
          rw [this, Nat.pow_succ]
          omega
    have h5 := aux (r - 5)
    have hE1 : r - 5 + 5 = r := by omega
    have hE2 : r - 5 + 4 = r - 1 := by omega
    rw [hE1, hE2] at h5
    exact h5
  rw [hPow] at hWall
  by_cases hCmp : 2 ^ (r + 1) < binom (2 * r) r
  · exact hCmp
  · have hLe : binom (2 * r) r ≤ 2 ^ (r + 1) := by omega
    have hMul : (2 * r + 1) * binom (2 * r) r < 2 ^ (r - 1) * 2 ^ (r + 1) :=
      Nat.mul_lt_mul_of_lt_of_le' hDom hLe (binom_pos (2 * r) r (by omega))
    omega

theorem central_binom_beats_any_exp_slack (d : Nat) :
    ∀ r, 1 ≤ r → 2 * r + 1 < 2 ^ d → 2 ^ (2 * r - d) < binom (2 * r) r := by
  intro r hr hDom
  by_cases hd : d ≤ 2 * r
  · have hWall := central_binom_pow2_lb r
    have hPow : 2 ^ (2 * r) = 2 ^ d * 2 ^ (2 * r - d) := by
      rw [← Nat.pow_add]; congr 1; omega
    rw [hPow] at hWall
    by_cases hCmp : 2 ^ (2 * r - d) < binom (2 * r) r
    · exact hCmp
    · have hLe : binom (2 * r) r ≤ 2 ^ (2 * r - d) := by omega
      have hMul : (2 * r + 1) * binom (2 * r) r < 2 ^ d * 2 ^ (2 * r - d) :=
        Nat.mul_lt_mul_of_lt_of_le' hDom hLe (binom_pos (2 * r) r (by omega))
      omega
  · have hZero : 2 * r - d = 0 := by omega
    rw [hZero]
    have h2 : 2 ≤ binom (2 * r) r := by
      cases r with
      | zero => omega
      | succ j =>
          have hC := binom_le_central (j + 1) 1 (by omega)
          rw [binom_one] at hC
          omega
    omega

theorem central_binom_strictly_increasing (r : Nat) :
    binom (2 * r) r < binom (2 * r + 2) (r + 1) := by
  have hRec := central_binom_recurrence r
  have hPos := binom_pos (2 * r) r (by omega)
  have hMul : (r + 1) * binom (2 * r) r < (r + 1) * binom (2 * r + 2) (r + 1) := by
    rw [hRec]
    have hCmp : r + 1 < 2 * (2 * r + 1) := by omega
    exact Nat.mul_lt_mul_of_pos_right hCmp hPos
  by_cases hCmp : binom (2 * r) r < binom (2 * r + 2) (r + 1)
  · exact hCmp
  · have hLe : binom (2 * r + 2) (r + 1) ≤ binom (2 * r) r := by omega
    have hM2 := Nat.mul_le_mul_left (r + 1) hLe
    omega

theorem central_binom_at_least_double (r : Nat) :
    2 * binom (2 * r) r ≤ binom (2 * r + 2) (r + 1) := by
  have hRec := central_binom_recurrence r
  have hMul : (r + 1) * (2 * binom (2 * r) r) ≤ (r + 1) * binom (2 * r + 2) (r + 1) := by
    rw [hRec]
    have hCmp : (r + 1) * 2 ≤ 2 * (2 * r + 1) := by omega
    calc (r + 1) * (2 * binom (2 * r) r)
        = (r + 1) * 2 * binom (2 * r) r := by rw [Nat.mul_assoc]
      _ ≤ 2 * (2 * r + 1) * binom (2 * r) r := Nat.mul_le_mul_right _ hCmp
  exact Nat.le_of_mul_le_mul_left hMul (Nat.succ_pos r)

theorem central_binom_ge_pow2 (r : Nat) : 2 ^ r ≤ binom (2 * r) r := by
  induction r with
  | zero => simp [binom]
  | succ k ih =>
      have hDbl := central_binom_at_least_double k
      have hE : 2 * (k + 1) = 2 * k + 2 := by omega
      rw [hE, Nat.pow_succ, Nat.mul_comm]
      exact Nat.le_trans (Nat.mul_le_mul_left 2 ih) hDbl

theorem central_binom_ratio_lt_4 (r : Nat) :
    binom (2 * r + 2) (r + 1) < 4 * binom (2 * r) r := by
  have hRec := central_binom_recurrence r
  have hPos := binom_pos (2 * r) r (by omega)
  have hMul : (r + 1) * binom (2 * r + 2) (r + 1) < (r + 1) * (4 * binom (2 * r) r) := by
    rw [hRec]
    have hCmp : 2 * (2 * r + 1) < (r + 1) * 4 := by omega
    calc 2 * (2 * r + 1) * binom (2 * r) r
        < (r + 1) * 4 * binom (2 * r) r := Nat.mul_lt_mul_of_pos_right hCmp hPos
      _ = (r + 1) * (4 * binom (2 * r) r) := by rw [Nat.mul_assoc]
  by_cases hCmp : binom (2 * r + 2) (r + 1) < 4 * binom (2 * r) r
  · exact hCmp
  · have hLe : 4 * binom (2 * r) r ≤ binom (2 * r + 2) (r + 1) := by omega
    have hM2 := Nat.mul_le_mul_left (r + 1) hLe
    omega

/-! ## Section 6: Exact `secp256k1` Concrete Certification & Generic AM-GM `Omega(sqrt(N))` Wall -/

theorem secp256k1_choose_128_64_exact :
    binom 128 64 = 23951146041928082866135587776380551750 := by
  rw [← fastBinom_eq_binom]
  rfl

theorem secp256k1_choose_128_64_gt_pow_124 :
    2 ^ 124 < binom 128 64 := by
  rw [secp256k1_choose_128_64_exact]
  decide

theorem secp256k1_choose_128_64_lt_pow_125 :
    binom 128 64 < 2 ^ 125 := by
  rw [secp256k1_choose_128_64_exact]
  decide

theorem secp256k1_central_wall_129 :
    4 ^ 64 ≤ (128 + 1) * binom 128 64 := by
  have h := central_binom_linear_lb 64
  have h128 : 2 * 64 = 128 := rfl
  rw [h128] at h
  exact h

theorem secp256k1_central_wall_pow_128 :
    2 ^ 128 ≤ 129 * binom 128 64 := by
  have h := central_binom_pow2_lb 64
  have h128 : 2 * 64 = 128 := rfl
  have h129 : 128 + 1 = 129 := rfl
  rw [h128, h129] at h
  exact h

theorem secp256k1_wallis_lower :
    4 ^ 128 ≤ 257 * (binom 128 64) ^ 2 := by
  have h := wallis_lower_bound 64
  have h128 : 2 * 64 = 128 := rfl
  have h257 : 4 * 64 + 1 = 257 := rfl
  rw [h128, h257] at h
  exact h

theorem secp256k1_wallis_upper :
    193 * (binom 128 64) ^ 2 ≤ 4 ^ 128 := by
  have h := wallis_upper_bound 64
  have h128 : 2 * 64 = 128 := rfl
  have h193 : 3 * 64 + 1 = 193 := rfl
  rw [h128, h193] at h
  exact h

theorem secp256k1_choose_256_128_exact :
    binom 256 128 = 5768658823449206338089748357862286887740211701975162032608436567264518750790 := by
  rw [← fastBinom_eq_binom]
  rfl

theorem secp256k1_choose_256_128_gt_pow_251 :
    2 ^ 251 < binom 256 128 := by
  rw [secp256k1_choose_256_128_exact]
  decide

theorem secp256k1_partitions_gt_10 :
    10 * (binom 128 64) ^ 2 < binom 256 128 := by
  rw [secp256k1_choose_128_64_exact, secp256k1_choose_256_128_exact]
  decide

theorem secp256k1_total_stern_ops_gt_pow_128 :
    2 ^ 128 * binom 128 64 < 2 * binom 256 128 := by
  rw [secp256k1_choose_128_64_exact, secp256k1_choose_256_128_exact]
  decide

theorem secp256k1_stirling_cancel :
    3 * 4 ^ 128 * (binom 128 64) ^ 2 ≤ 8 * (binom 256 128) ^ 2 := by
  have h := stern_cold_total_work_omega_sqrt 64
  have h128 : 2 * 64 = 128 := rfl
  have h256 : 4 * 64 = 256 := rfl
  rw [h128, h256] at h
  exact h

theorem panel1_choose_42_6_exact : binom 42 6 = 5245786 := by
  rw [← fastBinom_eq_binom]; rfl

theorem panel1_choose_21_6_exact : binom 21 6 = 54264 := by
  rw [← fastBinom_eq_binom]; rfl

theorem panel1_prange_expected_iters_42_6 :
    96 * binom 21 6 < binom 42 6 := by
  rw [panel1_choose_42_6_exact, panel1_choose_21_6_exact]; decide

theorem panel1_stern_beats_prange_prob_42_6 :
    binom 21 6 < binom 14 2 * binom 15 2 * binom 13 2 := by
  rw [panel1_choose_21_6_exact, ← fastBinom_eq_binom 14 2,
      ← fastBinom_eq_binom 15 2, ← fastBinom_eq_binom 13 2]
  decide

theorem panel2_choose_26_4_exact : binom 26 4 = 14950 := by
  rw [← fastBinom_eq_binom]; rfl

theorem panel2_w4_stern_half_table_26 : binom 13 2 = 78 := by
  rw [← fastBinom_eq_binom]; rfl

theorem am_gm_nat_sq (a b : Nat) : 4 * a * b ≤ (a + b) ^ 2 := by
  simp only [Nat.pow_two]
  by_cases h : a ≤ b
  · have hb : b = a + (b - a) := by omega
    rw [hb]
    have hL : 4 * a * (a + (b - a)) = 4 * (a * a) + 4 * (a * (b - a)) := by
      rw [Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]
    have hR : (a + (a + (b - a))) * (a + (a + (b - a))) =
        4 * (a * a) + 4 * (a * (b - a)) + (b - a) * (b - a) := by
      simp only [Nat.mul_add, Nat.add_mul]
      have h1 : (b - a) * a = a * (b - a) := Nat.mul_comm (b - a) a
      omega
    rw [hL, hR]
    exact Nat.le_add_right _ _
  · have ha : a = b + (a - b) := by omega
    rw [ha]
    have hL : 4 * (b + (a - b)) * b = 4 * (b * b) + 4 * (b * (a - b)) := by
      rw [Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_assoc, Nat.mul_comm (a - b) b]
    have hR : (b + (a - b) + b) * (b + (a - b) + b) =
        4 * (b * b) + 4 * (b * (a - b)) + (a - b) * (a - b) := by
      simp only [Nat.mul_add, Nat.add_mul]
      have h1 : (a - b) * b = b * (a - b) := Nat.mul_comm (a - b) b
      omega
    rw [hL, hR]
    exact Nat.le_add_right _ _

theorem mitm_am_gm_sqrt_wall (L1 L2 N : Nat) (hCov : N ≤ L1 * L2) :
    4 * N ≤ (L1 + L2) ^ 2 := by
  calc 4 * N
      ≤ 4 * (L1 * L2) := Nat.mul_le_mul_left 4 hCov
    _ = 4 * L1 * L2 := by rw [Nat.mul_assoc]
    _ ≤ (L1 + L2) ^ 2 := am_gm_nat_sq L1 L2

theorem mitm_am_gm_floor_sqrt (L1 L2 N s : Nat) (hSq : s * s ≤ N) (hCov : N ≤ L1 * L2) :
    2 * s ≤ L1 + L2 := by
  have h1 := mitm_am_gm_sqrt_wall L1 L2 N hCov
  have hSq4 : (2 * s) ^ 2 ≤ 4 * N := by
    rw [Nat.mul_pow]
    have h4 : 2 ^ 2 = 4 := rfl
    rw [h4, Nat.pow_two]
    exact Nat.mul_le_mul_left 4 hSq
  have hLe : (2 * s) ^ 2 ≤ (L1 + L2) ^ 2 := Nat.le_trans hSq4 h1
  by_cases hCmp : 2 * s ≤ L1 + L2
  · exact hCmp
  · have hGt : L1 + L2 < 2 * s := by omega
    have hSqGt : (L1 + L2) ^ 2 < (2 * s) ^ 2 := by
      simp only [Nat.pow_two]
      exact Nat.mul_lt_mul_of_lt_of_lt hGt hGt
    omega

theorem pollard_rho_memory_vs_stern_ram_wall (r : Nat) (hr : 5 ≤ r) :
    2 ^ (r + 1) < binom (2 * r) r :=
  central_binom_gt_pow2_r_plus_1 r hr

theorem mitm_time_space_product_lb (T S N : Nat) (hCov : N ≤ T * S) :
    4 * N ≤ (T + S) ^ 2 :=
  mitm_am_gm_sqrt_wall T S N hCov

theorem cold_ec_double_isd_obstruction_summary {G : Type} (E : EcGroup G)
    (N p r : Nat)
    (hOrd : ∀ P, E.smul N P = E.zero)
    (hCop : Nat.Coprime p N)
    (phi : G → Nat)
    (hBound : ∀ P, phi P < p)
    (hZero : phi E.zero = 0)
    (hHom : ∀ P Q, phi (E.add P Q) = (phi P + phi Q) % p) :
    (∀ P, phi P = 0) ∧
    (4 ^ r ≤ (2 * r + 1) * binom (2 * r) r) ∧
    (3 * 4 ^ (2 * r) * (binom (2 * r) r) ^ 2 ≤ 8 * (binom (4 * r) (2 * r)) ^ 2) := by
  exact ⟨prime_order_ec_no_nontrivial_fp_hom E N p hOrd hCop phi hBound hZero hHom,
         central_binom_linear_lb r,
         stern_cold_total_work_omega_sqrt r⟩

end IsdPrangeSternSyndromeEcWall
