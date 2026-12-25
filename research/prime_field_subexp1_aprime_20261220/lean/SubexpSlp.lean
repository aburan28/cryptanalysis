/-
  SubexpSlp.lean — Core Lean 4 (zero external dependencies) formalization for SUBEXP1-A.

  Proves:
  1. `hom_order_coprime_eq_zero`: Any homomorphism `φ` from a finite-order group `G`
     (every element satisfies `g^r = 1`) into `(Z / p Z, +)` with `gcd(r, p) = 1`
     is identically zero (`∀ g, (φ g).val = 0`).
  2. `fermat_little_mod` & `frobGate_eq_id`: For every prime `p`, Fermat's Little Theorem
     `x^p % p = x % p` holds for all `x : Nat`, so the `p`-th power Frobenius gate
     `frobGate p x := ⟨x.val ^ p % p, ...⟩` is semantically identical to the identity wire
     on all `F_p`-rational inputs `x : Fin p`.
  3. `evalSlp_elimFrob`: Eliminating every `Frob` gate in a straight-line program over `F_p`
     by replacing it with an identity wire preserves evaluation identically on all inputs.
-/

namespace SubexpSlp

/-- Addition modulo `p` on `Fin p`. -/
def addMod {p : Nat} (hp : 0 < p) (a b : Fin p) : Fin p :=
  ⟨(a.val + b.val) % p, Nat.mod_lt _ hp⟩

/-- Scalar multiplication `k • a` in `(Z / p Z, +)`. -/
def smulMod {p : Nat} (hp : 0 < p) (k : Nat) (a : Fin p) : Fin p :=
  ⟨(k * a.val) % p, Nat.mod_lt _ hp⟩

/-- Abstract group with a uniform exponent `r` (`pow g r = one`). -/
structure ExponentGroup (G : Type) (r : Nat) where
  mul : G → G → G
  one : G
  pow : G → Nat → G
  pow_zero : ∀ g, pow g 0 = one
  pow_succ : ∀ g k, pow g (k + 1) = mul (pow g k) g
  pow_r_eq_one : ∀ g, pow g r = one

/-- A group homomorphism from `(G, mul, one)` to `(Fin p, addMod)`. -/
structure AddModHom {G : Type} {r p : Nat} (grp : ExponentGroup G r) (hp : 0 < p) where
  toFun : G → Fin p
  map_one : (toFun grp.one).val = 0
  map_mul_mod : ∀ a b, (toFun (grp.mul a b)).val = ((toFun a).val + (toFun b).val) % p

theorem hom_pow_mod {G : Type} {r p : Nat} (grp : ExponentGroup G r) (hp : 0 < p)
    (φ : AddModHom grp hp) (g : G) :
    ∀ k : Nat, (φ.toFun (grp.pow g k)).val = (k * (φ.toFun g).val) % p
  | 0 => by
    rw [grp.pow_zero, φ.map_one]
    simp
  | k + 1 => by
    rw [grp.pow_succ, φ.map_mul_mod, hom_pow_mod grp hp φ g k]
    rw [Nat.mod_add_mod, Nat.succ_mul]

/-- Theorem 1: Any homomorphism from a group of exponent `r` into `(Z / p Z, +)`
    with `Nat.Coprime r p` is identically zero. -/
theorem hom_order_coprime_eq_zero {G : Type} {r p : Nat}
    (grp : ExponentGroup G r) (hp : 0 < p) (hcop : Nat.Coprime r p)
    (φ : AddModHom grp hp) (g : G) :
    (φ.toFun g).val = 0 := by
  have h1 : (φ.toFun (grp.pow g r)).val = (r * (φ.toFun g).val) % p :=
    hom_pow_mod grp hp φ g r
  rw [grp.pow_r_eq_one, φ.map_one] at h1
  have hdvd : p ∣ r * (φ.toFun g).val := Nat.dvd_of_mod_eq_zero h1.symm
  have hp_dvd_val : p ∣ (φ.toFun g).val := hcop.symm.dvd_of_dvd_mul_left hdvd
  exact Nat.eq_zero_of_dvd_of_lt hp_dvd_val (φ.toFun g).isLt

-- Part 2: Fermat's Little Theorem and Frobenius Gate Equivalence on F_p (core Lean 4, zero deps)

/-- Primality predicate in core Lean 4. -/
def IsPrime (p : Nat) : Prop :=
  1 < p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

theorem isPrime_pos {p : Nat} (hp : IsPrime p) : 0 < p :=
  Nat.lt_trans Nat.zero_lt_one hp.1

theorem coprime_of_prime_of_lt {p k : Nat} (hp : IsPrime p) (hk0 : 0 < k) (hkp : k < p) :
    Nat.Coprime k p := by
  have hdvd : Nat.gcd k p ∣ p := Nat.gcd_dvd_right k p
  cases hp.2 (Nat.gcd k p) hdvd with
  | inl h1 => exact h1
  | inr h2 =>
    have hle : Nat.gcd k p ≤ k := Nat.le_of_dvd hk0 (Nat.gcd_dvd_left k p)
    omega

/-- Binomial coefficient `choose n k`. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

theorem choose_self : ∀ n, choose n n = 1
  | 0 => rfl
  | n + 1 => by
    simp [choose, choose_self n, choose_eq_zero_of_lt (Nat.lt_succ_self n)]
where
  choose_eq_zero_of_lt : ∀ {n k}, n < k → choose n k = 0
  | 0, _ + 1, _ => rfl
  | n + 1, k + 1, h => by
    have h1 : n < k := Nat.lt_of_succ_lt_succ h
    have h2 : n < k + 1 := Nat.lt_trans h1 (Nat.lt_succ_self k)
    simp [choose, choose_eq_zero_of_lt h1, choose_eq_zero_of_lt h2]

theorem choose_one : ∀ n, choose n 1 = n
  | 0 => rfl
  | n + 1 => by
    simp only [choose, choose_one n]
    omega

theorem choose_mul_succ : ∀ n k, (k + 1) * choose (n + 1) (k + 1) = (n + 1) * choose n k
  | 0, 0 => rfl
  | 0, k + 1 => by simp [choose]
  | n + 1, 0 => by
    rw [choose_one (n + 1 + 1)]
    simp [choose]
  | n + 1, k + 1 => by
    have ih1 := choose_mul_succ n k
    have ih2 := choose_mul_succ n (k + 1)
    simp only [choose]
    calc
      (k + 2) * (choose (n + 1) (k + 1) + choose (n + 1) (k + 2))
          = (k + 1) * choose (n + 1) (k + 1) + choose (n + 1) (k + 1)
            + (k + 2) * choose (n + 1) (k + 2) := by
            rw [Nat.mul_add, Nat.succ_mul (k + 1)]
      _ = (n + 1) * choose n k + choose (n + 1) (k + 1) + (n + 1) * choose n (k + 1) := by
            rw [ih1, ih2]
      _ = (n + 1) * (choose n k + choose n (k + 1)) + choose (n + 1) (k + 1) := by
            rw [Nat.mul_add]
            omega
      _ = (n + 1) * choose (n + 1) (k + 1) + choose (n + 1) (k + 1) := rfl
      _ = (n + 2) * choose (n + 1) (k + 1) := by
            rw [Nat.succ_mul (n + 1)]

theorem prime_dvd_choose {p k : Nat} (hp : IsPrime p) (hk0 : 0 < k) (hkp : k < p) :
    p ∣ choose p k := by
  cases p with
  | zero => exact absurd hp.1 (by decide)
  | succ p' =>
    cases k with
    | zero => exact absurd hk0 (by decide)
    | succ k' =>
      have hmul := choose_mul_succ p' k'
      have hdvd : (p' + 1) ∣ (k' + 1) * choose (p' + 1) (k' + 1) :=
        ⟨choose p' k', hmul⟩
      have hcop : Nat.Coprime (k' + 1) (p' + 1) := coprime_of_prime_of_lt hp hk0 hkp
      exact hcop.symm.dvd_of_dvd_mul_left hdvd

/-- Sum `∑_{k=0}^{n} f k`. -/
def sumRange (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumRange f n + f n

theorem sumRange_add (f g : Nat → Nat) :
    ∀ n, sumRange (fun k => f k + g k) n = sumRange f n + sumRange g n
  | 0 => rfl
  | n + 1 => by
    simp only [sumRange, sumRange_add f g n]
    omega

theorem sumRange_mul_left (c : Nat) (f : Nat → Nat) :
    ∀ n, sumRange (fun k => c * f k) n = c * sumRange f n
  | 0 => by simp [sumRange]
  | n + 1 => by
    simp only [sumRange, sumRange_mul_left c f n, Nat.mul_add]

theorem sumRange_shift (f : Nat → Nat) :
    ∀ n, sumRange f (n + 1) = f 0 + sumRange (fun k => f (k + 1)) n
  | 0 => by simp [sumRange]
  | n + 1 => by
    change sumRange f (n + 1) + f (n + 1) = f 0 + (sumRange (fun k => f (k + 1)) n + f (n + 1))
    rw [sumRange_shift f n]
    omega

theorem sumRange_dvd {p : Nat} (f : Nat → Nat) :
    ∀ n, (∀ k, k < n → p ∣ f k) → p ∣ sumRange f n
  | 0, _ => Nat.dvd_zero p
  | n + 1, h => by
    simp only [sumRange]
    exact Nat.dvd_add
      (sumRange_dvd f n (fun k hk => h k (Nat.lt_trans hk (Nat.lt_succ_self n))))
      (h n (Nat.lt_succ_self n))

/-- Binomial theorem `(x + 1)^n = ∑_{k=0}^{n} choose n k * x^k`. -/
theorem binomial_one (x : Nat) :
    ∀ n, (x + 1) ^ n = sumRange (fun k => choose n k * x ^ k) (n + 1)
  | 0 => by simp [sumRange, choose]
  | n + 1 => by
    have ih := binomial_one x n
    rw [Nat.pow_succ, ih, Nat.mul_add, Nat.mul_one]
    have hR : sumRange (fun k => choose (n + 1) k * x ^ k) (n + 1 + 1)
        = 1 + sumRange (fun k => choose (n + 1) (k + 1) * x ^ (k + 1)) (n + 1) := by
      rw [sumRange_shift]
      simp only [choose, Nat.pow_zero, Nat.mul_one]
    rw [hR]
    have hsplit : sumRange (fun k => choose (n + 1) (k + 1) * x ^ (k + 1)) (n + 1)
        = sumRange (fun k => choose n k * x ^ (k + 1) + choose n (k + 1) * x ^ (k + 1)) (n + 1) := by
      congr 1; funext k; rw [choose, Nat.add_mul]
    rw [hsplit, sumRange_add]
    have hA : sumRange (fun k => choose n k * x ^ (k + 1)) (n + 1)
        = sumRange (fun k => choose n k * x ^ k) (n + 1) * x := by
      have h1 : sumRange (fun k => choose n k * x ^ (k + 1)) (n + 1)
          = sumRange (fun k => x * (choose n k * x ^ k)) (n + 1) := by
        congr 1; funext k; rw [Nat.pow_succ]; ac_rfl
      rw [h1, sumRange_mul_left, Nat.mul_comm]
    have hB : 1 + sumRange (fun k => choose n (k + 1) * x ^ (k + 1)) (n + 1)
        = sumRange (fun k => choose n k * x ^ k) (n + 1) := by
      have hlast : choose n (n + 1) = 0 := choose_self.choose_eq_zero_of_lt (Nat.lt_succ_self n)
      have hS := sumRange_shift (fun k => choose n k * x ^ k) n
      simp only [choose, Nat.pow_zero, Nat.mul_one] at hS
      have hpad : sumRange (fun k => choose n (k + 1) * x ^ (k + 1)) (n + 1)
          = sumRange (fun k => choose n (k + 1) * x ^ (k + 1)) n := by
        simp only [sumRange, hlast, Nat.zero_mul, Nat.add_zero]
      rw [hpad, hS]
    rw [hA]
    omega

/-- Freshman's dream mod prime `p`: `(x + 1)^p % p = (x^p + 1) % p`. -/
theorem succ_pow_prime_mod {p : Nat} (hp : IsPrime p) (x : Nat) :
    (x + 1) ^ p % p = (x ^ p + 1) % p := by
  rw [binomial_one x p]
  cases p with
  | zero => exact absurd hp.1 (by decide)
  | succ p' =>
    change (sumRange (fun k => choose (p' + 1) k * x ^ k) (p' + 1) +
            choose (p' + 1) (p' + 1) * x ^ (p' + 1)) % (p' + 1) = (x ^ (p' + 1) + 1) % (p' + 1)
    rw [sumRange_shift]
    have hdvd : p' + 1 ∣ sumRange (fun k => choose (p' + 1) (k + 1) * x ^ (k + 1)) p' := by
      apply sumRange_dvd
      intro k hk
      exact Nat.dvd_mul_right_of_dvd
        (prime_dvd_choose hp (Nat.succ_pos k) (Nat.succ_lt_succ hk)) _
    rcases hdvd with ⟨q, hq⟩
    rw [hq, choose_self]
    have h0 : choose (p' + 1) 0 * x ^ 0 = 1 := by simp [choose]
    rw [h0, Nat.one_mul]
    have hrew : 1 + (p' + 1) * q + x ^ (p' + 1) = (x ^ (p' + 1) + 1) + (p' + 1) * q := by omega
    rw [hrew, Nat.add_mul_mod_self_left]

/-- Theorem 2a (Fermat's Little Theorem): For every prime `p` and `x : Nat`, `x^p % p = x % p`. -/
theorem fermat_little_mod {p : Nat} (hp : IsPrime p) :
    ∀ x : Nat, x ^ p % p = x % p
  | 0 => by
    have hpos := isPrime_pos hp
    cases p with
    | zero => exact absurd hpos (by decide)
    | succ p' => simp [Nat.zero_pow (Nat.succ_pos p')]
  | x + 1 => by
    rw [succ_pow_prime_mod hp x]
    rw [Nat.add_mod, fermat_little_mod hp x, ← Nat.add_mod]

/-- The `p`-th power Frobenius gate on `Fin p`. -/
def frobGate {p : Nat} (hp : 0 < p) (x : Fin p) : Fin p :=
  ⟨x.val ^ p % p, Nat.mod_lt _ hp⟩

/-- Theorem 2b: On `F_p`, the `p`-th power Frobenius gate is identically equal to the identity wire. -/
theorem frobGate_eq_id {p : Nat} (hp : IsPrime p) (x : Fin p) :
    frobGate (isPrime_pos hp) x = x := by
  apply Fin.ext
  change x.val ^ p % p = x.val
  rw [fermat_little_mod hp x.val, Nat.mod_eq_of_lt x.isLt]

-- Part 3: Straight-line program Frobenius elimination theorem

inductive SlpGate (p : Nat) where
  | add (i j : Nat)
  | mul (i j : Nat)
  | addConst (i : Nat) (c : Fin p)
  | pow (i e : Nat)
  | frob (i : Nat)
  | copy (i : Nat)

def evalGate {p : Nat} (hp : 0 < p) (env : Nat → Fin p) : SlpGate p → Fin p
  | .add i j => ⟨((env i).val + (env j).val) % p, Nat.mod_lt _ hp⟩
  | .mul i j => ⟨((env i).val * (env j).val) % p, Nat.mod_lt _ hp⟩
  | .addConst i c => ⟨((env i).val + c.val) % p, Nat.mod_lt _ hp⟩
  | .pow i e => ⟨((env i).val ^ e) % p, Nat.mod_lt _ hp⟩
  | .frob i => frobGate hp (env i)
  | .copy i => env i

def elimFrobGate {p : Nat} : SlpGate p → SlpGate p
  | .frob i => .copy i
  | g => g

def evalSlpAux {p : Nat} (hp : 0 < p) : List (SlpGate p) → Nat → (Nat → Fin p) → Fin p
  | [], idx, env => env (idx - 1)
  | g :: gs, idx, env =>
    let v := evalGate hp env g
    let env' := fun k => if k = idx then v else env k
    evalSlpAux hp gs (idx + 1) env'

def evalSlp {p : Nat} (hp : 0 < p) (gates : List (SlpGate p)) (x y : Fin p) : Fin p :=
  let init := fun k => if k = 0 then x else y
  evalSlpAux hp gates 2 init

/-- Theorem 3: Replacing every `frob` gate by an identity `copy` wire preserves SLP evaluation
    identically for all `F_p`-rational inputs `(x, y)` whenever `p` is prime. -/
theorem evalSlp_elimFrob {p : Nat} (hp : IsPrime p) (gates : List (SlpGate p)) (x y : Fin p) :
    evalSlp (isPrime_pos hp) (gates.map elimFrobGate) x y = evalSlp (isPrime_pos hp) gates x y := by
  unfold evalSlp
  generalize (fun k => if k = 0 then x else y) = env
  generalize (2 : Nat) = idx
  induction gates generalizing idx env with
  | nil => rfl
  | cons g gs ih =>
    simp only [List.map_cons, evalSlpAux]
    have hg : evalGate (isPrime_pos hp) env (elimFrobGate g) = evalGate (isPrime_pos hp) env g := by
      cases g with
      | frob i => exact (frobGate_eq_id hp (env i)).symm
      | add i j => rfl
      | mul i j => rfl
      | addConst i c => rfl
      | pow i e => rfl
      | copy i => rfl
    rw [hg]
    exact ih _ _

#print axioms hom_order_coprime_eq_zero
#print axioms fermat_little_mod
#print axioms frobGate_eq_id
#print axioms evalSlp_elimFrob

end SubexpSlp
