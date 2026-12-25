/-
  TorsorDeck.lean — Core Lean 4 (zero external dependencies) formalization of
  the Lagrange obstruction for k-torsion / deck-period homomorphisms on
  prime-order groups (and the k | r planted-control converse).

  Study ID: TORSOR-DECK-20261220 (LEAD-EXO-torsor-deck-period)
  Toolchain: leanprover/lean4:v4.34.1
-/

namespace TorsorDeck

/-- Modular integer helper: if `k ∣ (r * a)` and `Nat.Coprime r k`, then `k ∣ a`. -/
theorem dvd_of_coprime_mul {r k a : Nat} (hcop : Nat.Coprime r k) (hdvd : k ∣ r * a) :
    k ∣ a := by
  exact hcop.symm.dvd_of_dvd_mul_left hdvd

/-- Core Bezout/Lagrange modular lemma: if `(r * a) % k = 0` and `Nat.Coprime r k`,
    then `a % k = 0`. -/
theorem mod_eq_zero_of_mul_mod_eq_zero {r k a : Nat}
    (hcop : Nat.Coprime r k) (hmul : (r * a) % k = 0) : a % k = 0 := by
  have hdvd : k ∣ r * a := Nat.dvd_of_mod_eq_zero hmul
  have hda : k ∣ a := dvd_of_coprime_mul hcop hdvd
  exact Nat.mod_eq_zero_of_dvd hda

/-- Explicit Bezout identity version over `Int`: if `u * r + v * k = 1` and
    `(k : Int) ∣ (r : Int) * a`, then `(k : Int) ∣ a`. -/
theorem int_dvd_of_bezout {r k a u v : Int}
    (hbez : u * r + v * k = 1) (hdvd : k ∣ r * a) : k ∣ a := by
  rcases hdvd with ⟨q, hq⟩
  refine ⟨u * q + v * a, ?_⟩
  have h1 : a = (u * r + v * k) * a := by rw [hbez, Int.one_mul]
  calc
    a = (u * r + v * k) * a := h1
    _ = u * (r * a) + v * k * a := by
      rw [Int.add_mul, Int.mul_assoc]
    _ = u * (k * q) + v * k * a := by rw [hq]
    _ = k * (u * q + v * a) := by
      rw [Int.mul_add]
      have hleft : u * (k * q) = k * (u * q) := by
        rw [← Int.mul_assoc, Int.mul_comm u k, Int.mul_assoc]
      have hright : v * k * a = k * (v * a) := by
        rw [Int.mul_comm v k, Int.mul_assoc]
      rw [hleft, hright]

/-- Repeated addition (scalar multiplication `n • x`) in an additive structure. -/
def nsmul {G : Type} (zero : G) (add : G → G → G) : Nat → G → G
  | 0, _ => zero
  | n + 1, x => add (nsmul zero add n x) x

/-- Any additive homomorphism `f : G → Z/kZ` respects `nsmul` modulo `k`. -/
theorem hom_nsmul_mod {G : Type} {zero : G} {add : G → G → G} {k : Nat}
    (f : G → Nat)
    (hzero : f zero % k = 0)
    (hadd : ∀ x y : G, f (add x y) % k = (f x + f y) % k) :
    ∀ (n : Nat) (x : G), f (nsmul zero add n x) % k = (n * f x) % k := by
  intro n x
  induction n with
  | zero =>
    simp [nsmul, hzero]
  | succ n ih =>
    simp only [nsmul]
    rw [hadd, Nat.add_mod, ih, ← Nat.add_mod]
    have hsucc : n * f x + f x = (n + 1) * f x := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [hsucc]

/-- **Main Theorem (Abstract Lagrange Obstruction):**
    Let `(G, zero, add)` be any additive group of exponent dividing `r`
    (i.e. `nsmul zero add r x = zero` for every `x : G`), such as `E(F_p)` of
    prime order `r`. If `Nat.Coprime r k`, then every additive homomorphism
    `f : G → Z/kZ` is identically zero modulo `k`. -/
theorem hom_torsion_trivial {G : Type} {zero : G} {add : G → G → G} {r k : Nat}
    (htors : ∀ x : G, nsmul zero add r x = zero)
    (f : G → Nat)
    (hzero : f zero % k = 0)
    (hadd : ∀ x y : G, f (add x y) % k = (f x + f y) % k)
    (hcop : Nat.Coprime r k) :
    ∀ x : G, f x % k = 0 := by
  intro x
  have h1 : f (nsmul zero add r x) % k = (r * f x) % k :=
    hom_nsmul_mod f hzero hadd r x
  rw [htors x, hzero] at h1
  exact mod_eq_zero_of_mul_mod_eq_zero hcop h1.symm

/-- **Cyclic Group Form (`Z/rZ → Z/kZ`):**
    Any additive homomorphism `f : Nat → Nat` that is `r`-periodic modulo `k`
    (representing `Z/rZ → Z/kZ`) is identically zero modulo `k` whenever
    `Nat.Coprime r k`. -/
theorem zmod_hom_trivial {r k : Nat}
    (f : Nat → Nat)
    (hzero : f 0 % k = 0)
    (hadd : ∀ x y : Nat, f (x + y) % k = (f x + f y) % k)
    (hper : ∀ x : Nat, f (x + r) % k = f x % k)
    (hcop : Nat.Coprime r k) :
    ∀ x : Nat, f x % k = 0 := by
  intro x
  have hmul : ∀ n : Nat, f (n * x) % k = (n * f x) % k := by
    intro n
    induction n with
    | zero => simp [hzero]
    | succ n ih =>
      have hstep : (n + 1) * x = n * x + x := by rw [Nat.add_mul, Nat.one_mul]
      rw [hstep, hadd, Nat.add_mod, ih, ← Nat.add_mod]
      have hstep2 : n * f x + f x = (n + 1) * f x := by rw [Nat.add_mul, Nat.one_mul]
      rw [hstep2]
  have hper_mul : ∀ m : Nat, f (m * r) % k = 0 := by
    intro m
    induction m with
    | zero => simp [hzero]
    | succ m ih =>
      have hstep : (m + 1) * r = m * r + r := by rw [Nat.add_mul, Nat.one_mul]
      rw [hstep, hper, ih]
  have hr : (r * f x) % k = 0 := by
    have h1 := hmul r
    have h2 : f (r * x) % k = f (x * r) % k := by rw [Nat.mul_comm]
    rw [h2, hper_mul x] at h1
    exact h1.symm
  exact mod_eq_zero_of_mul_mod_eq_zero hcop hr

/-- **Planted-Control Converse (`k ∣ r`):**
    When `k ∣ r`, the canonical projection `x ↦ x % k` is a well-defined
    `r`-periodic additive homomorphism `Z/rZ → Z/kZ` (and nontrivial when `k ≥ 2`). -/
theorem zmod_projection_hom {r k : Nat} (hdvd : k ∣ r) :
    (0 % k) % k = 0 ∧
    (∀ x y : Nat, ((x + y) % k) % k = ((x % k) + (y % k)) % k) ∧
    (∀ x : Nat, ((x + r) % k) % k = (x % k) % k) := by
  refine ⟨by simp, ?_, ?_⟩
  · intro x y
    rw [Nat.mod_mod, Nat.add_mod]
  · intro x
    rcases hdvd with ⟨q, hq⟩
    rw [hq, Nat.mod_mod, Nat.mod_mod, Nat.add_mul_mod_self_left]

/-- Nontriviality witness for the planted-control projection when `k ≥ 2`. -/
theorem zmod_projection_nontrivial {k : Nat} (hk : 2 ≤ k) : (1 % k) ≠ 0 := by
  have hlt : 1 < k := Nat.lt_of_lt_of_le (by decide : 1 < 2) hk
  rw [Nat.mod_eq_of_lt hlt]
  decide

end TorsorDeck

#print axioms TorsorDeck.hom_torsion_trivial
#print axioms TorsorDeck.zmod_hom_trivial
#print axioms TorsorDeck.zmod_projection_hom
#print axioms TorsorDeck.zmod_projection_nontrivial
