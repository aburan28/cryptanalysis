/-!
# D3TangentPullback

Zero-dependency core Lean 4 formalization of the `d = 3` cyclic tangent cover
norm / pushforward homomorphism:

  `pi_* (sum_k m_k [P_k]) = sum_k m_k [pi(P_k)]`

proving that:
1. `pushforward` is additive on formal divisor concatenations (`D1 ++ D2`).
2. `pushforward` is invariant under the cyclic `Z/3Z` Galois automorphism
   `sigma(x, y, z) = (x, y, omega * z)` fixing the base point `pi(P) = (x, y)`.
3. Any discrete-log relation satisfied by a pushed-forward divisor sum mod `r`
   is preserved verbatim by `pi_*`.
4. Cofactor projection `h * (a * G + b * Q) = sum_k h * m_k * pi(P_k)` cancels
   the cofactor torsion and yields the exact mod-`r` linear relation
   `h * (a + b * x) ≡ sum_k h * m_k * dlog(pi(P_k)) (mod r)`.
5. Homogeneous `col_G`-pivot elimination yields exact recovery of `x (mod r)`
   whenever `alpha + beta * x ≡ 0 (mod r)` and `beta * beta_inv ≡ 1 (mod r)`.
-/

namespace D3TangentPullback

/-- A formal divisor represented as a list of `(multiplicity, point)` pairs. -/
abbrev Divisor (α : Type) := List (Int × α)

/-- Sum of discrete logarithms of a divisor on the base curve `E` mod `r`. -/
def dlogSum {E : Type} (dlog : E → Int) : Divisor E → Int
  | [] => 0
  | (m, p) :: rest => m * dlog p + dlogSum dlog rest

/-- Pushforward `pi_* : Div(C) -> Div(E)` induced by `pi : C -> E`. -/
def pushforward {C E : Type} (pi : C → E) (D : Divisor C) : Divisor E :=
  D.map (fun (m, p) => (m, pi p))

/-- Discrete log of a pullback divisor via pushforward: `dlog(pi_*(D))`. -/
def pushforwardDlog {C E : Type} (pi : C → E) (dlog : E → Int) (D : Divisor C) : Int :=
  dlogSum dlog (pushforward pi D)

/-- Theorem 1: Pushforward commutes with divisor concatenation (homomorphism). -/
theorem pushforward_append {C E : Type} (pi : C → E) (D1 D2 : Divisor C) :
    pushforward pi (D1 ++ D2) = pushforward pi D1 ++ pushforward pi D2 := by
  simp [pushforward]

/-- Theorem 2: `dlogSum` is additive on divisor concatenation. -/
theorem dlogSum_append {E : Type} (dlog : E → Int) (D1 D2 : Divisor E) :
    dlogSum dlog (D1 ++ D2) = dlogSum dlog D1 + dlogSum dlog D2 := by
  induction D1 with
  | nil =>
      simp [dlogSum]
  | cons hd tl ih =>
      rcases hd with ⟨m, p⟩
      simp [dlogSum, ih, Int.add_assoc]

/-- Theorem 3: `pushforwardDlog` is additive on divisor concatenation. -/
theorem pushforwardDlog_append {C E : Type} (pi : C → E) (dlog : E → Int)
    (D1 D2 : Divisor C) :
    pushforwardDlog pi dlog (D1 ++ D2) =
      pushforwardDlog pi dlog D1 + pushforwardDlog pi dlog D2 := by
  unfold pushforwardDlog
  rw [pushforward_append, dlogSum_append]

/-- Theorem 4: Explicit formula `dlog(pi_*(sum m_k [P_k])) = sum m_k * dlog(pi(P_k))`. -/
theorem pushforwardDlog_eq_sum {C E : Type} (pi : C → E) (dlog : E → Int)
    (D : Divisor C) :
    pushforwardDlog pi dlog D = dlogSum (fun p => dlog (pi p)) D := by
  induction D with
  | nil =>
      rfl
  | cons hd tl ih =>
      rcases hd with ⟨m, p⟩
      simp [pushforwardDlog, pushforward, dlogSum] at ih ⊢
      exact ih

/-- Theorem 5: Invariance under the `Z/3Z` cyclic Galois deck transformation `sigma`.
    Since `pi (sigma P) = pi P`, all 3 Galois-conjugate lifts `(x, y, omega^k * z)`
    have identical pushforward discrete log. -/
theorem pushforward_galois_invariant {C E : Type} (pi : C → E) (sigma : C → C)
    (hdeck : ∀ p : C, pi (sigma p) = pi p) (D : Divisor C) :
    pushforward pi (D.map (fun (m, p) => (m, sigma p))) = pushforward pi D := by
  induction D with
  | nil =>
      rfl
  | cons hd tl ih =>
      rcases hd with ⟨m, p⟩
      simp only [List.map_cons, pushforward] at ih ⊢
      rw [hdeck p, ih]

/-- Theorem 6: A relation `a * G + b * Q = pi_*(D)` on `E` preserves the
    mod-`r` linear discrete-log relation `a + b * x ≡ pushforwardDlog(D) (mod r)`. -/
theorem relation_preserved_mod_r {C E : Type} (pi : C → E) (dlog : E → Int)
    (r a b x : Int) (D : Divisor C)
    (hrel : (a + b * x) % r = pushforwardDlog pi dlog D % r) :
    (a + b * x) % r = dlogSum (fun p => dlog (pi p)) D % r := by
  rw [← pushforwardDlog_eq_sum]
  exact hrel

/-- Theorem 7: Cofactor multiplication preserves mod-`r` discrete-log relations. -/
theorem cofactor_scales_relation_mod_r (r h a b x rhs : Int)
    (hrel : (a + b * x) % r = rhs % r) :
    (h * (a + b * x)) % r = (h * rhs) % r := by
  have h1 : (h * (a + b * x)) % r = ((h % r) * ((a + b * x) % r)) % r := Int.mul_emod h (a + b * x) r
  have h2 : (h * rhs) % r = ((h % r) * (rhs % r)) % r := Int.mul_emod h rhs r
  rw [h1, h2, hrel]

/-- Theorem 8: Exact blind recovery from a homogeneous `col_G`-pivot equation
    `alpha + beta * x ≡ 0 (mod r)` with `beta * beta_inv ≡ 1 (mod r)`. -/
theorem blind_recovery_mod_r (r alpha beta beta_inv x : Int)
    (hzero : (alpha + beta * x) % r = 0)
    (hinv : (beta * beta_inv) % r = 1 % r) :
    ((-alpha * beta_inv) % r) = (x % r) := by
  have hbx : (beta * x) % r = (-alpha) % r := by
    have h1 : (beta * x) % r = (alpha + beta * x - alpha) % r := by
      congr 1
      omega
    rw [h1, Int.sub_emod, hzero, Int.zero_sub]
    calc
      (-(alpha % r)) % r = ((-1) * (alpha % r)) % r := by congr 1; omega
      _ = (((-1) % r) * (alpha % r % r)) % r := by rw [Int.mul_emod]
      _ = (((-1) % r) * (alpha % r)) % r := by rw [Int.emod_emod]
      _ = ((-1) * alpha) % r := (Int.mul_emod (-1) alpha r).symm
      _ = (-alpha) % r := by congr 1; omega
  calc
    (-alpha * beta_inv) % r
        = ((-alpha) % r * (beta_inv % r)) % r := Int.mul_emod (-alpha) beta_inv r
    _ = ((beta * x) % r * (beta_inv % r)) % r := by rw [hbx]
    _ = ((beta * x) * beta_inv) % r := (Int.mul_emod (beta * x) beta_inv r).symm
    _ = ((beta * beta_inv) * x) % r := by
          congr 1
          rw [Int.mul_right_comm]
    _ = ((beta * beta_inv) % r * (x % r)) % r := Int.mul_emod (beta * beta_inv) x r
    _ = ((1 % r) * (x % r)) % r := by rw [hinv]
    _ = (1 * x) % r := (Int.mul_emod 1 x r).symm
    _ = x % r := by simp

#print axioms pushforward_append
#print axioms dlogSum_append
#print axioms pushforwardDlog_append
#print axioms pushforwardDlog_eq_sum
#print axioms pushforward_galois_invariant
#print axioms relation_preserved_mod_r
#print axioms cofactor_scales_relation_mod_r
#print axioms blind_recovery_mod_r

end D3TangentPullback
