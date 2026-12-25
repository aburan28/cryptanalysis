/-
  P1553DivisorKrylov.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  P1553-DIVISOR-KRYLOV-20261223 (LEAD-EXO-ideas-corpus-algebraic-transforms ->
  ECDLP-IDEA-012 / P1553 & ECDLP-IDEA-056):

  (a) Exterior-power binomial rank sequences for the 6-way campaign L(3O)/L(6O)
      determinant Nat.choose 6 s = [1, 6, 15, 20, 15, 6, 1] and target-pinned 5-way
      quotient determinant Nat.choose 5 s = [1, 5, 10, 10, 5, 1], palindromic symmetry,
      Leibniz CP upper bounds 6! = 720 and 5! = 120, and CP-rank sandwich bounds.
  (b) Self-contained ZMod p prime-field arithmetic with Fact (NatPrime p), first-principles
      proof of p | Nat.choose p k (0 < k < p), Frobenius additivity (a+1)^p ≡ a^p + 1 (mod p),
      Fermat's Little Theorem d^(p-1) % p = 1 (d % p != 0), and the exact Fermat zero-mask
      indicator 1 - d^(p-1) = if d = 0 then 1 else 0 (plus projector idempotence m^2 = m).
  (c) Schur-Hadamard symmetric-power rank growth Nat.choose (5 - 1 + d) d, closed-form
      quartic polynomial 24 * C(4+d, d) = (d+1)(d+2)(d+3)(d+4), universal exceedance
      B^2 < C(4 + (p-1), p-1) whenever p >= B + 2, and exact 5-fold arithmetic-progression
      sumset cardinality |5 * AP_B| = 5*B - 4 with blind target-miss trial bounds.
  (d) Deterministic Query2P1 5-colour subdeck bisection soundness, exact ceilLog2
      power-of-two sandwich 2^(ceilLog2 B - 1) < B <= 2^(ceilLog2 B), exact 5 * ceilLog2 B
      query count, Semaev S_3(x_1, z, x_2) chord-abscissa linear splitting over any
      CommRing (explaining dim_Krylov(L) = |Z_1| = Theta(L^2)), and ECDLP-IDEA-056
      complete-cost exponent bound lambda = max(delta + beta*alpha, 2*beta) >= 3/5 > 1/2
      whenever alpha >= 2 at (m = 4, beta = 1/5, delta = 1/5).
-/

namespace Nat

/-- Self-contained factorial `n!` in zero-dependency core Lean 4. -/
def factorial : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * factorial n

/-- Self-contained binomial coefficient `Nat.choose n k` via Pascal's recurrence. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

theorem choose_zero_right (n : Nat) : choose n 0 = 1 := by
  cases n <;> rfl

theorem choose_succ_succ (n k : Nat) :
    choose (n + 1) (k + 1) = choose n k + choose n (k + 1) := rfl

theorem choose_eq_zero_of_lt : ∀ {n k : Nat}, n < k → choose n k = 0
  | 0, k + 1, _ => rfl
  | n + 1, k + 1, hlt => by
    simp only [choose]
    have h1 : choose n k = 0 := choose_eq_zero_of_lt (by omega)
    have h2 : choose n (k + 1) = 0 := choose_eq_zero_of_lt (by omega)
    omega

theorem choose_self : ∀ (n : Nat), choose n n = 1
  | 0 => rfl
  | n + 1 => by
    simp only [choose]
    rw [choose_self n, choose_eq_zero_of_lt (Nat.lt_succ_self n)]

/-- Absorption identity `(k + 1) * choose (n + 1) (k + 1) = (n + 1) * choose n k`. -/
theorem add_one_mul_choose_eq : ∀ (n k : Nat),
    (k + 1) * choose (n + 1) (k + 1) = (n + 1) * choose n k
  | 0, 0 => rfl
  | 0, k + 1 => by simp [choose]
  | n + 1, 0 => by
    have h1 : ∀ m : Nat, choose m 1 = m := by
      intro m
      induction m with
      | zero => rfl
      | succ m ih => simp [choose, choose_zero_right, ih]; omega
    simp [choose, choose_zero_right, h1]
    omega
  | n + 1, k + 1 => by
    have ih1 := add_one_mul_choose_eq n k
    have ih2 := add_one_mul_choose_eq n (k + 1)
    have hstep1 : choose (n + 1 + 1) (k + 1 + 1) =
        choose (n + 1) (k + 1) + choose (n + 1) (k + 2) := rfl
    have hstep2 : choose (n + 1) (k + 1) = choose n k + choose n (k + 1) := rfl
    rw [hstep1, Nat.mul_add]
    have hsplit : (k + 1 + 1) * choose (n + 1) (k + 1) =
        (k + 1) * choose (n + 1) (k + 1) + choose (n + 1) (k + 1) := by
      have : k + 1 + 1 = (k + 1) + 1 := rfl
      rw [this, Nat.add_mul, Nat.one_mul]
    rw [hsplit, ih1, ih2]
    rw [hstep2]
    rw [Nat.add_mul (n + 1) 1 (choose n k + choose n (k + 1))]
    rw [Nat.mul_add (n + 1) (choose n k) (choose n (k + 1))]
    omega

end Nat

namespace P1553DivisorKrylov

open Lean.Grind

/-! ## Section 1: Exterior-Power Binomial TT Ranks & Leibniz CP Bounds (`ECDLP-IDEA-012` / `P1553`) -/

/-- Exact binomial rank sequence `[1, 6, 15, 20, 15, 6, 1]` of `Lambda^s(F_p^6)` (`0 <= s <= 6`). -/
theorem campaign_exterior_binomial_ranks :
    [0, 1, 2, 3, 4, 5, 6].map (Nat.choose 6) = [1, 6, 15, 20, 15, 6, 1] := by
  decide

/-- Exact interior TT unfolding rank vector `[6, 15, 20, 15, 6]` of the 6-way determinant `D`. -/
theorem campaign_tt_interior_ranks :
    [1, 2, 3, 4, 5].map (Nat.choose 6) = [6, 15, 20, 15, 6] := by
  decide

/-- Exact binomial rank sequence `[1, 5, 10, 10, 5, 1]` of `Lambda^s(F_p^6 / <v(-R)>)` (`0 <= s <= 5`). -/
theorem target_pinned_exterior_binomial_ranks :
    [0, 1, 2, 3, 4, 5].map (Nat.choose 5) = [1, 5, 10, 10, 5, 1] := by
  decide

/-- Exact interior TT unfolding rank vector `[5, 10, 10, 5]` of the 5-way target determinant `D_R`. -/
theorem target_pinned_tt_interior_ranks :
    [1, 2, 3, 4].map (Nat.choose 5) = [5, 10, 10, 5] := by
  decide

/-- Leibniz permutation expansion upper bounds `6! = 720` and `5! = 120`. -/
theorem leibniz_cp_upper_bounds :
    Nat.factorial 6 = 720 ∧ Nat.factorial 5 = 120 := by
  decide

/-- Campaign determinant CP-rank sandwich `20 <= rank_CP(D) <= 720` boundary values. -/
theorem campaign_cp_rank_sandwich :
    Nat.choose 6 3 = 20 ∧ Nat.factorial 6 = 720 ∧ Nat.choose 6 3 ≤ Nat.factorial 6 := by
  decide

/-- Target-pinned determinant CP-rank sandwich `10 <= rank_CP(D_R) <= 120` boundary values. -/
theorem target_cp_rank_sandwich :
    Nat.choose 5 2 = 10 ∧ Nat.factorial 5 = 120 ∧ Nat.choose 5 2 ≤ Nat.factorial 5 := by
  decide

/-- Exterior Hodge-duality symmetry `C(6, s) = C(6, 6 - s)` for all `s <= 6`. -/
theorem choose_symm_six (s : Nat) (hs : s ≤ 6) :
    Nat.choose 6 s = Nat.choose 6 (6 - s) := by
  match s with
  | 0 | 1 | 2 | 3 | 4 | 5 | 6 => decide
  | n + 7 => omega

/-- Target-quotient exterior duality symmetry `C(5, s) = C(5, 5 - s)` for all `s <= 5`. -/
theorem choose_symm_five (s : Nat) (hs : s ≤ 5) :
    Nat.choose 5 s = Nat.choose 5 (5 - s) := by
  match s with
  | 0 | 1 | 2 | 3 | 4 | 5 => decide
  | n + 6 => omega

/-! ## Section 2: Zero-Dep `ZMod p`, Fermat's Little Theorem & Fermat Zero-Mask Indicator -/

/-- Self-contained primality predicate on `Nat` (`p >= 2` and only `1` and `p` divide `p`). -/
def NatPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ m : Nat, m ∣ p → m = 1 ∨ m = p

/-- Typeclass wrapper `Fact P` matching standard `Fact (Nat.Prime p)` ergonomics in zero-dep Lean 4. -/
class Fact (P : Prop) : Prop where
  out : P

/-- Elements of `Z/pZ` represented canonically as `Fin p`. -/
abbrev ZMod (p : Nat) := Fin p

namespace ZMod

def zero (p : Nat) [Fact (NatPrime p)] : ZMod p :=
  ⟨0, by have h := (Fact.out (P := NatPrime p)).1; omega⟩

def one (p : Nat) [Fact (NatPrime p)] : ZMod p :=
  ⟨1, by have h := (Fact.out (P := NatPrime p)).1; omega⟩

def add {p : Nat} (a b : ZMod p) : ZMod p :=
  ⟨(a.val + b.val) % p, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

def neg {p : Nat} (a : ZMod p) : ZMod p :=
  ⟨(p - a.val) % p, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

def sub {p : Nat} (a b : ZMod p) : ZMod p :=
  add a (neg b)

def mul {p : Nat} (a b : ZMod p) : ZMod p :=
  ⟨(a.val * b.val) % p, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

def pow {p : Nat} [Fact (NatPrime p)] (a : ZMod p) (e : Nat) : ZMod p :=
  ⟨(a.val ^ e) % p, Nat.mod_lt _ (by have h := (Fact.out (P := NatPrime p)).1; omega)⟩

instance (p : Nat) [Fact (NatPrime p)] : OfNat (ZMod p) 0 := ⟨zero p⟩
instance (p : Nat) [Fact (NatPrime p)] : OfNat (ZMod p) 1 := ⟨one p⟩
instance (p : Nat) : Add (ZMod p) := ⟨add⟩
instance (p : Nat) : Sub (ZMod p) := ⟨sub⟩
instance (p : Nat) : Neg (ZMod p) := ⟨neg⟩
instance (p : Nat) : Mul (ZMod p) := ⟨mul⟩
instance (p : Nat) [Fact (NatPrime p)] : HPow (ZMod p) Nat (ZMod p) := ⟨pow⟩

end ZMod

/-- If `NatPrime p` and `!(p | a)`, then `Nat.gcd p a = 1`. -/
theorem NatPrime.gcd_eq_one {p a : Nat} (hp : NatPrime p) (ha : ¬ (p ∣ a)) :
    Nat.gcd p a = 1 := by
  have hdvd_p : Nat.gcd p a ∣ p := Nat.gcd_dvd_left p a
  have hdvd_a : Nat.gcd p a ∣ a := Nat.gcd_dvd_right p a
  cases hp.2 (Nat.gcd p a) hdvd_p with
  | inl h1 => exact h1
  | inr hpeq =>
    rw [hpeq] at hdvd_a
    exact False.elim (ha hdvd_a)

/-- Euclid's lemma in zero-dep core Lean 4: if `p` is prime and `p | a * b`, then `p | a` or `p | b`. -/
theorem NatPrime.dvd_mul {p a b : Nat} (hp : NatPrime p) (h : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · refine Or.inr ?_
    have hgcd : Nat.gcd p a = 1 := NatPrime.gcd_eq_one hp ha
    have hcop : Nat.Coprime p a := hgcd
    exact hcop.dvd_of_dvd_mul_left h

/-- Absorption identity `k * C(n, k) = n * C(n - 1, k - 1)` for `1 <= k` and `1 <= n`. -/
theorem mul_choose_eq (n k : Nat) (hn : 1 ≤ n) (hk : 1 ≤ k) :
    k * Nat.choose n k = n * Nat.choose (n - 1) (k - 1) := by
  match n, k with
  | 0, _ => omega
  | _, 0 => omega
  | n' + 1, k' + 1 =>
    simp only [Nat.add_sub_cancel]
    exact Nat.add_one_mul_choose_eq n' k'

/-- Prime divisibility of interior binomial coefficients: `p | C(p, k)` for `0 < k < p`. -/
theorem prime_dvd_choose {p k : Nat} (hp : NatPrime p) (hk0 : 0 < k) (hkp : k < p) :
    p ∣ Nat.choose p k := by
  have habs : k * Nat.choose p k = p * Nat.choose (p - 1) (k - 1) :=
    mul_choose_eq p k (by have := hp.1; omega) hk0
  have hdvd : p ∣ k * Nat.choose p k := ⟨Nat.choose (p - 1) (k - 1), habs⟩
  cases NatPrime.dvd_mul hp hdvd with
  | inl hpk =>
    have hle : p ≤ k := Nat.le_of_dvd hk0 hpk
    omega
  | inr hpchoose => exact hpchoose

/-- Pascal prefix sum `sum_{k=0}^{m-1} C(n, k) * a^k`. -/
def binomPolySum (n a : Nat) : Nat → Nat
  | 0 => 0
  | m + 1 => binomPolySum n a m + Nat.choose n m * (a ^ m)

theorem binomPolySum_succ_n (n a : Nat) :
    ∀ m : Nat,
      binomPolySum (n + 1) a (m + 1) =
        binomPolySum n a (m + 1) + a * binomPolySum n a m
  | 0 => by
    simp [binomPolySum, Nat.choose_zero_right]
  | m + 1 => by
    have ih := binomPolySum_succ_n n a m
    have htop : binomPolySum (n + 1) a (m + 2) =
        binomPolySum (n + 1) a (m + 1) + (Nat.choose n m + Nat.choose n (m + 1)) * (a ^ (m + 1)) := rfl
    have hr1 : binomPolySum n a (m + 2) =
        binomPolySum n a (m + 1) + Nat.choose n (m + 1) * (a ^ (m + 1)) := rfl
    have hr2 : binomPolySum n a (m + 1) =
        binomPolySum n a m + Nat.choose n m * (a ^ m) := rfl
    rw [htop, ih, hr1]
    conv => rhs; arg 2; rw [hr2]
    have hpow : a ^ (m + 1) = (a ^ m) * a := Nat.pow_succ a m
    rw [Nat.add_mul, Nat.mul_add, hpow]
    ac_rfl

/-- Binomial theorem on `Nat`: `(a + 1)^n = sum_{k=0}^{n} C(n, k) * a^k`. -/
theorem add_one_pow_eq_binomPolySum (a : Nat) :
    ∀ n : Nat, (a + 1) ^ n = binomPolySum n a (n + 1)
  | 0 => by simp [binomPolySum, Nat.choose_zero_right]
  | n + 1 => by
    rw [Nat.pow_succ, add_one_pow_eq_binomPolySum a n]
    have hstep := binomPolySum_succ_n n a (n + 1)
    have hzero : Nat.choose n (n + 1) = 0 := Nat.choose_eq_zero_of_lt (Nat.lt_succ_self n)
    have htop : binomPolySum n a (n + 2) = binomPolySum n a (n + 1) := by
      simp [binomPolySum, hzero]
    rw [hstep, htop]
    rw [Nat.mul_add, Nat.mul_one, Nat.mul_comm (binomPolySum n a (n + 1)) a, Nat.add_comm]

/-- Every interior prefix `binomPolySum p a (m + 1)` (`m < p`) equals `1 + p * q`. -/
theorem prime_dvd_binomPolySum_interior (a : Nat) {p : Nat} (hp : NatPrime p) :
    ∀ m : Nat, m < p → ∃ q : Nat, binomPolySum p a (m + 1) = 1 + p * q
  | 0, _ => ⟨0, by simp [binomPolySum, Nat.choose_zero_right]⟩
  | m + 1, hlt => by
    have ⟨q0, hq0⟩ := prime_dvd_binomPolySum_interior a hp m (by omega)
    have hdvd : p ∣ Nat.choose p (m + 1) := prime_dvd_choose hp (by omega) hlt
    have ⟨c, hc⟩ := hdvd
    refine ⟨q0 + c * (a ^ (m + 1)), ?_⟩
    change binomPolySum p a (m + 1) + Nat.choose p (m + 1) * (a ^ (m + 1)) =
      1 + p * (q0 + c * (a ^ (m + 1)))
    rw [hq0, hc, Nat.mul_add, Nat.mul_assoc]
    omega

/-- Freshman's Dream on `Nat` mod prime `p`: `(a + 1)^p % p = (a^p + 1) % p`. -/
theorem add_one_pow_mod_prime {p : Nat} (hp : NatPrime p) (a : Nat) :
    (a + 1) ^ p % p = (a ^ p + 1) % p := by
  rw [add_one_pow_eq_binomPolySum a p]
  have hp1 : 1 ≤ p := by have := hp.1; omega
  have hdecomp : binomPolySum p a (p + 1) = binomPolySum p a ((p - 1) + 1) + a ^ p := by
    cases p with
    | zero => omega
    | succ pm1 =>
      simp [binomPolySum, Nat.choose_self]
  rw [hdecomp]
  have ⟨q, hq⟩ := prime_dvd_binomPolySum_interior a hp (p - 1) (by omega)
  rw [hq]
  have harrange : 1 + p * q + a ^ p = (a ^ p + 1) + p * q := by omega
  rw [harrange, Nat.add_mul_mod_self_left]

/-- Fermat's Little Theorem (`d^p % p = d % p`) proved by induction from `add_one_pow_mod_prime`. -/
theorem fermat_little_nat_pow_p {p : Nat} (hp : NatPrime p) :
    ∀ d : Nat, d ^ p % p = d % p
  | 0 => by
    have hp0 : 0 < p := by have := hp.1; omega
    simp [Nat.zero_pow hp0]
  | d + 1 => by
    rw [add_one_pow_mod_prime hp d]
    have ih := fermat_little_nat_pow_p hp d
    rw [Nat.add_mod (d ^ p) 1 p, ih, ← Nat.add_mod d 1 p]

/-- Multiplicative Fermat's Little Theorem (`d^(p-1) % p = 1` when `d % p != 0`). -/
theorem fermat_little_nat_pow_pred {p d : Nat} (hp : NatPrime p) (hd : d % p ≠ 0) :
    d ^ (p - 1) % p = 1 := by
  have hp2 : 2 ≤ p := hp.1
  have hndvd : ¬ (p ∣ d) := by
    intro hdiv
    exact hd (Nat.mod_eq_zero_of_dvd hdiv)
  have hdpos : 0 < d := by
    cases d with
    | zero => simp at hd
    | succ _ => omega
  have hpow : d ^ p = d ^ (p - 1) * d := by
    cases p with
    | zero => omega
    | succ pm1 =>
      simp [Nat.pow_succ]
  have hflt := fermat_little_nat_pow_p hp d
  rw [hpow] at hflt
  have h1le : 1 ≤ d ^ (p - 1) := Nat.one_le_pow (p - 1) d hdpos
  have hdvd_diff : p ∣ (d ^ (p - 1) - 1) * d := by
    have hexp : (d ^ (p - 1) - 1) * d + d = d ^ (p - 1) * d := by
      rw [Nat.sub_mul, Nat.one_mul]
      have hle_mul : d ≤ d ^ (p - 1) * d := by
        simpa using Nat.mul_le_mul_right d h1le
      omega
    have hmod_eq : ((d ^ (p - 1) - 1) * d + d) % p = d % p := by
      rw [hexp, hflt]
    have hcop_mod : ((d ^ (p - 1) - 1) * d) % p = 0 := by
      let r := ((d ^ (p - 1) - 1) * d) % p
      let s := d % p
      have hr : r < p := Nat.mod_lt _ (by omega)
      have hs : s < p := Nat.mod_lt _ (by omega)
      have hm : (r + s) % p = s := by
        simpa [r, s, ← Nat.add_mod] using hmod_eq
      by_cases hsum : r + s < p
      · rw [Nat.mod_eq_of_lt hsum] at hm
        omega
      · have hbound : r + s - p < p := by omega
        have hsplit : r + s = (r + s - p) + p * 1 := by omega
        have hmod2 : (r + s) % p = r + s - p := by
          calc
            (r + s) % p = ((r + s - p) + p * 1) % p := congrArg (· % p) hsplit
            _ = (r + s - p) % p := Nat.add_mul_mod_self_left (r + s - p) p 1
            _ = r + s - p := Nat.mod_eq_of_lt hbound
        rw [hmod2] at hm
        omega
    exact Nat.dvd_of_mod_eq_zero hcop_mod
  have hdvd_left : p ∣ (d ^ (p - 1) - 1) := by
    cases NatPrime.dvd_mul hp hdvd_diff with
    | inl h => exact h
    | inr h => exact False.elim (hndvd h)
  have ⟨q, hq⟩ := hdvd_left
  have hval : d ^ (p - 1) = 1 + p * q := by omega
  rw [hval, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (by omega)]

/-- Exact Fermat zero-mask indicator over `ZMod p`: `1 - d^(p - 1) = if d = 0 then 1 else 0`. -/
theorem zmod_fermat_zero_mask {p : Nat} [Fact (NatPrime p)] (d : ZMod p) :
    (1 : ZMod p) - (d ^ (p - 1)) = (if d = 0 then (1 : ZMod p) else (0 : ZMod p)) := by
  have hp : NatPrime p := Fact.out
  have hp2 : 2 ≤ p := hp.1
  split
  · next hd0 =>
    subst hd0
    apply Fin.ext
    have hpos : 0 < p - 1 := by omega
    change (1 + (p - (0 ^ (p - 1)) % p) % p) % p = 1
    rw [Nat.zero_pow hpos]
    simp [Nat.mod_self, Nat.mod_eq_of_lt hp2]
  · next hd0 =>
    apply Fin.ext
    have hval_ne : d.val ≠ 0 := by
      intro hv
      apply hd0
      exact Fin.ext hv
    have hmod_ne : d.val % p ≠ 0 := by
      rw [Nat.mod_eq_of_lt d.isLt]
      exact hval_ne
    have hflt : d.val ^ (p - 1) % p = 1 := fermat_little_nat_pow_pred hp hmod_ne
    change (1 + (p - (d.val ^ (p - 1)) % p) % p) % p = 0
    rw [hflt]
    have hpm1 : (p - 1) % p = p - 1 := Nat.mod_eq_of_lt (by omega)
    rw [hpm1]
    have hsum : 1 + (p - 1) = p := by omega
    rw [hsum, Nat.mod_self]

/-- Idempotence of the Fermat relation-mask projector `m^2 = m` over `ZMod p`. -/
theorem zmod_fermat_mask_idempotent {p : Nat} [Fact (NatPrime p)] (d : ZMod p) :
    let m : ZMod p := (1 : ZMod p) - (d ^ (p - 1))
    m * m = m := by
  have hp : NatPrime p := Fact.out
  have hp2 : 2 ≤ p := hp.1
  dsimp only
  rw [zmod_fermat_zero_mask d]
  split
  · apply Fin.ext
    change (1 * 1) % p = 1
    simp [Nat.mod_eq_of_lt hp2]
  · apply Fin.ext
    change (0 * 0) % p = 0
    simp

/-! ## Section 3: Schur-Hadamard Symmetric-Power Rank Growth & AP-Deck Sumset Collapse -/

/-- Closed-form quartic polynomial `24 * C(4 + d, d) = (d + 1)(d + 2)(d + 3)(d + 4)`. -/
theorem schur_choose_four_closed_form :
    ∀ d : Nat, 24 * Nat.choose (4 + d) d = (d + 1) * (d + 2) * (d + 3) * (d + 4)
  | 0 => by decide
  | d + 1 => by
    have ih := schur_choose_four_closed_form d
    have hstep : (d + 1) * Nat.choose (4 + (d + 1)) (d + 1) = (5 + d) * Nat.choose (4 + d) d := by
      have heq1 : 4 + (d + 1) = (4 + d) + 1 := by omega
      have heq2 : 5 + d = (4 + d) + 1 := by omega
      rw [heq1, heq2]
      exact Nat.add_one_mul_choose_eq (4 + d) d
    have hmul : 24 * ((d + 1) * Nat.choose (4 + (d + 1)) (d + 1)) =
        (5 + d) * (24 * Nat.choose (4 + d) d) := by
      calc
        24 * ((d + 1) * Nat.choose (4 + (d + 1)) (d + 1)) =
            24 * ((5 + d) * Nat.choose (4 + d) d) := congrArg (24 * ·) hstep
        _ = (5 + d) * (24 * Nat.choose (4 + d) d) := by ac_rfl
    rw [ih] at hmul
    have hpoly : (5 + d) * ((d + 1) * (d + 2) * (d + 3) * (d + 4)) =
        (d + 1) * ((d + 2) * (d + 3) * (d + 4) * (d + 5)) := by
      have h5 : 5 + d = d + 5 := by omega
      rw [h5]
      ac_rfl
    rw [hpoly] at hmul
    have hassoc : 24 * ((d + 1) * Nat.choose (4 + (d + 1)) (d + 1)) =
        (d + 1) * (24 * Nat.choose (4 + (d + 1)) (d + 1)) := by ac_rfl
    rw [hassoc] at hmul
    exact Nat.eq_of_mul_eq_mul_left (by omega) hmul

/-- Monotonicity of Schur-Hadamard symmetric-power rank bound `C(4 + d_1, d_1) <= C(4 + d_2, d_2)`. -/
theorem schur_rank_monotone_in_d {d1 d2 : Nat} (hle : d1 ≤ d2) :
    Nat.choose (4 + d1) d1 ≤ Nat.choose (4 + d2) d2 := by
  have h1 := schur_choose_four_closed_form d1
  have h2 := schur_choose_four_closed_form d2
  have hm1 : d1 + 1 ≤ d2 + 1 := by omega
  have hm2 : d1 + 2 ≤ d2 + 2 := by omega
  have hm3 : d1 + 3 ≤ d2 + 3 := by omega
  have hm4 : d1 + 4 ≤ d2 + 4 := by omega
  have hp12 : (d1 + 1) * (d1 + 2) ≤ (d2 + 1) * (d2 + 2) := Nat.mul_le_mul hm1 hm2
  have hp123 : (d1 + 1) * (d1 + 2) * (d1 + 3) ≤ (d2 + 1) * (d2 + 2) * (d2 + 3) :=
    Nat.mul_le_mul hp12 hm3
  have hp1234 : (d1 + 1) * (d1 + 2) * (d1 + 3) * (d1 + 4) ≤
      (d2 + 1) * (d2 + 2) * (d2 + 3) * (d2 + 4) := Nat.mul_le_mul hp123 hm4
  rw [← h1, ← h2] at hp1234
  omega

/-- Universal Schur-Hadamard saturation theorem: `C(5 - 1 + d, d) > B^2` at `d = p - 1` whenever `p >= B + 2`. -/
theorem schur_rank_exceeds_B2_at_fermat (B p : Nat) (hbp : B + 2 ≤ p) :
    B ^ 2 < Nat.choose (5 - 1 + (p - 1)) (p - 1) := by
  have hd : B + 1 ≤ p - 1 := by omega
  have hmono : Nat.choose (4 + (B + 1)) (B + 1) ≤ Nat.choose (4 + (p - 1)) (p - 1) :=
    schur_rank_monotone_in_d hd
  have hcf := schur_choose_four_closed_form (B + 1)
  have h24 : 24 * (B ^ 2) < 24 * Nat.choose (4 + (B + 1)) (B + 1) := by
    rw [hcf]
    have hpow : B ^ 2 = B * B := Nat.pow_two B
    rw [hpow]
    cases B with
    | zero => decide
    | succ b =>
      have hge2 : 24 ≤ (b + 1 + 4) * (b + 1 + 5) := by
        have : 5 * 6 ≤ (b + 1 + 4) * (b + 1 + 5) := Nat.mul_le_mul (by omega) (by omega)
        omega
      have hlt1 : (b + 1) * (b + 1) < (b + 1 + 2) * (b + 1 + 3) := by
        have h_a : (b + 1) * (b + 1) < (b + 1) * (b + 1 + 3) :=
          Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
        have h_b : (b + 1) * (b + 1 + 3) ≤ (b + 1 + 2) * (b + 1 + 3) :=
          Nat.mul_le_mul_right (b + 1 + 3) (by omega)
        exact Nat.lt_of_lt_of_le h_a h_b
      have hmul : ((b + 1) * (b + 1)) * 24 < ((b + 1 + 2) * (b + 1 + 3)) * ((b + 1 + 4) * (b + 1 + 5)) := by
        have hstep1 : ((b + 1) * (b + 1)) * 24 < ((b + 1 + 2) * (b + 1 + 3)) * 24 :=
          Nat.mul_lt_mul_of_pos_right hlt1 (by omega)
        have hstep2 : ((b + 1 + 2) * (b + 1 + 3)) * 24 ≤
            ((b + 1 + 2) * (b + 1 + 3)) * ((b + 1 + 4) * (b + 1 + 5)) :=
          Nat.mul_le_mul_left _ hge2
        omega
      have hrhs : ((b + 1 + 2) * (b + 1 + 3)) * ((b + 1 + 4) * (b + 1 + 5)) =
          (b + 1 + 1 + 1) * (b + 1 + 1 + 2) * (b + 1 + 1 + 3) * (b + 1 + 1 + 4) := by
        have e1 : b + 1 + 2 = b + 1 + 1 + 1 := by omega
        have e2 : b + 1 + 3 = b + 1 + 1 + 2 := by omega
        have e3 : b + 1 + 4 = b + 1 + 1 + 3 := by omega
        have e4 : b + 1 + 5 = b + 1 + 1 + 4 := by omega
        rw [e1, e2, e3, e4]
        ac_rfl
      have hlhs : 24 * ((b + 1) * (b + 1)) = ((b + 1) * (b + 1)) * 24 := Nat.mul_comm _ _
      rw [hlhs, ← hrhs]
      exact hmul
  have hlt : B ^ 2 < Nat.choose (4 + (B + 1)) (B + 1) := by omega
  have hsimp : 5 - 1 + (p - 1) = 4 + (p - 1) := by omega
  rw [hsimp]
  omega

/-- Concrete Schur symmetric-power binomial table for `d in {1, 2, 3, 4}` (`C(4+d, d)` & `C(9+d, d)`). -/
theorem schur_binomial_table_d1_to_d4 :
    [1, 2, 3, 4].map (fun d => Nat.choose (4 + d) d) = [5, 15, 35, 70] ∧
    [1, 2, 3, 4].map (fun d => Nat.choose (9 + d) d) = [10, 55, 220, 715] ∧
    14 ^ 2 < Nat.choose (9 + 3) 3 := by
  decide

/-- Exact characterization of the 5-fold arithmetic-progression index sumset `{0, ..., B-1}^+5`. -/
theorem ap_fivefold_index_characterization {B k : Nat} (hB : 1 ≤ B) :
    (∃ i1 i2 i3 i4 i5 : Nat,
      i1 < B ∧ i2 < B ∧ i3 < B ∧ i4 < B ∧ i5 < B ∧
      i1 + i2 + i3 + i4 + i5 = k) ↔ k < 5 * B - 4 := by
  constructor
  · rintro ⟨i1, i2, i3, i4, i5, h1, h2, h3, h4, h5, rfl⟩
    omega
  · intro hk
    by_cases h1 : k ≤ B - 1
    · refine ⟨k, 0, 0, 0, 0, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> omega
    · by_cases h2 : k ≤ 2 * (B - 1)
      · refine ⟨B - 1, k - (B - 1), 0, 0, 0, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> omega
      · by_cases h3 : k ≤ 3 * (B - 1)
        · refine ⟨B - 1, B - 1, k - 2 * (B - 1), 0, 0, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> omega
        · by_cases h4 : k ≤ 4 * (B - 1)
          · refine ⟨B - 1, B - 1, B - 1, k - 3 * (B - 1), 0, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> omega
          · refine ⟨B - 1, B - 1, B - 1, B - 1, k - 4 * (B - 1), ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> omega

/-- Exact cardinality `|5 * AP_B| = 5*B - 4` of the canonical 5-fold AP sumset enumeration. -/
theorem ap_fivefold_sumset_card_exact (B : Nat) (hB : 1 ≤ B) :
    (List.range (5 * B - 4)).length = 5 * B - 4 ∧
    (∀ k, k ∈ List.range (5 * B - 4) ↔
      ∃ i1 i2 i3 i4 i5,
        i1 < B ∧ i2 < B ∧ i3 < B ∧ i4 < B ∧ i5 < B ∧
        i1 + i2 + i3 + i4 + i5 = k) := by
  refine ⟨List.length_range, ?_⟩
  intro k
  rw [List.mem_range, ap_fivefold_index_characterization hB]

/-- Blind target-miss trial lower bound `(N / (5*B)) <= (N / (5*B - 4))` and `5*B - 4 < B^5` (`B >= 2`). -/
theorem ap_target_miss_trial_bound (B N : Nat) (hB : 2 ≤ B) :
    5 * B - 4 < B ^ 5 ∧ N / (5 * B) ≤ N / (5 * B - 4) := by
  refine ⟨?_, Nat.div_le_div_left (by omega) (by omega)⟩
  have hpow : B ^ 5 = B * B * B * B * B := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  have h16 : 16 * B ≤ B * B * B * B * B := by
    have h2 : 2 ≤ B := hB
    have h4 : 4 ≤ B * B := Nat.mul_le_mul h2 h2
    have h8 : 8 ≤ (B * B) * B := Nat.mul_le_mul h4 h2
    have h16' : 16 ≤ ((B * B) * B) * B := Nat.mul_le_mul h8 h2
    exact Nat.mul_le_mul_right B h16'
  rw [hpow]
  omega

/-! ## Section 4: `Query2P1` `5 * ceil(log2 B)` Bisection, Semaev `S_3` Splitting & `IDEA-056` Exponent -/

/-- Structural fuel helper for `ceil(log2 B)` so kernel reduction (`rfl` / `decide`) is immediate. -/
def ceilLog2Fuel : Nat → Nat → Nat
  | 0, _ => 0
  | fuel + 1, B =>
    if B ≤ 1 then 0 else 1 + ceilLog2Fuel fuel ((B + 1) / 2)

/-- Exact computable ceiling binary logarithm `ceil(log2 B)`. -/
def ceilLog2 (B : Nat) : Nat :=
  ceilLog2Fuel B B

theorem ceilLog2Fuel_irrel : ∀ {f1 f2 B : Nat}, B ≤ f1 → B ≤ f2 →
    ceilLog2Fuel f1 B = ceilLog2Fuel f2 B
  | 0, 0, _, _, _ => rfl
  | 0, _ + 1, B, h1, _ => by
    have hB0 : B = 0 := by omega
    subst hB0
    rfl
  | _ + 1, 0, B, _, h2 => by
    have hB0 : B = 0 := by omega
    subst hB0
    rfl
  | f1 + 1, f2 + 1, B, h1, h2 => by
    simp only [ceilLog2Fuel]
    by_cases hb : B ≤ 1
    · simp [hb]
    · simp only [hb, ↓reduceIte]
      have hrec : ceilLog2Fuel f1 ((B + 1) / 2) = ceilLog2Fuel f2 ((B + 1) / 2) :=
        ceilLog2Fuel_irrel (by omega) (by omega)
      rw [hrec]

theorem ceilLog2_step {B : Nat} (hB : 1 < B) :
    ceilLog2 B = 1 + ceilLog2 ((B + 1) / 2) := by
  cases B with
  | zero => omega
  | succ b =>
    unfold ceilLog2
    simp only [ceilLog2Fuel]
    have hnot : ¬ (b + 1 ≤ 1) := by omega
    simp only [hnot, ↓reduceIte]
    have hirr : ceilLog2Fuel b ((b + 1 + 1) / 2) =
        ceilLog2Fuel ((b + 1 + 1) / 2) ((b + 1 + 1) / 2) :=
      ceilLog2Fuel_irrel (by omega) (Nat.le_refl _)
    rw [hirr]

/-- Upper power-of-two bound `B <= 2 ^ (ceilLog2 B)` for all `B >= 1`. -/
theorem le_pow2_ceilLog2 : ∀ (B : Nat), 1 ≤ B → B ≤ 2 ^ (ceilLog2 B) := by
  intro B
  induction B using Nat.strongRecOn with
  | ind B ih =>
    intro hB
    by_cases h1 : B = 1
    · subst h1; decide
    · have hgt1 : 1 < B := by omega
      rw [ceilLog2_step hgt1]
      have hrec : (B + 1) / 2 ≤ 2 ^ ceilLog2 ((B + 1) / 2) :=
        ih ((B + 1) / 2) (by omega) (by omega)
      have hpow : 2 ^ (1 + ceilLog2 ((B + 1) / 2)) = 2 * (2 ^ ceilLog2 ((B + 1) / 2)) := by
        rw [Nat.add_comm 1 _, Nat.pow_succ, Nat.mul_comm]
      rw [hpow]
      omega

/-- Strict lower power-of-two bound `2 ^ (ceilLog2 B - 1) < B` for all `B > 1` (proving exactness!). -/
theorem pow2_pred_ceilLog2_lt : ∀ (B : Nat), 1 < B → 2 ^ (ceilLog2 B - 1) < B := by
  intro B
  induction B using Nat.strongRecOn with
  | ind B ih =>
    intro hB
    by_cases h2 : B = 2
    · subst h2; decide
    · have hhalf : 1 < (B + 1) / 2 := by omega
      have hrec : 2 ^ (ceilLog2 ((B + 1) / 2) - 1) < (B + 1) / 2 :=
        ih ((B + 1) / 2) (by omega) hhalf
      have hpos : 1 ≤ ceilLog2 ((B + 1) / 2) := by
        rw [ceilLog2_step hhalf]; omega
      rw [ceilLog2_step hB]
      have hsub : 1 + ceilLog2 ((B + 1) / 2) - 1 = (ceilLog2 ((B + 1) / 2) - 1) + 1 := by omega
      rw [hsub, Nat.pow_succ]
      have hmul2 : 2 ^ (ceilLog2 ((B + 1) / 2) - 1) * 2 ≤ ((B + 1) / 2 - 1) * 2 :=
        Nat.mul_le_mul_right 2 (by omega)
      omega

/-- Total `Query2P1` existence queries across 5 colours of deck size `B`: `5 * ceilLog2 B`. -/
def fiveColourBisectQueries (B : Nat) : Nat :=
  5 * ceilLog2 B

/-- Exactness & concrete schedule of `fiveColourBisectQueries B` across `B in {6,8,10,12,14,16,32,64}`. -/
theorem five_colour_bisection_query_exactness (B : Nat) (hB : 1 < B) :
    fiveColourBisectQueries B = 5 * ceilLog2 B ∧
    2 ^ (ceilLog2 B - 1) < B ∧ B ≤ 2 ^ (ceilLog2 B) :=
  ⟨rfl, pow2_pred_ceilLog2_lt B hB, le_pow2_ceilLog2 B (by omega)⟩

theorem five_colour_bisection_table :
    [6, 8, 10, 12, 14, 16, 32, 64].map fiveColourBisectQueries =
      [15, 15, 20, 20, 20, 20, 25, 30] := by
  decide

/-- Single bisection step soundness: if `existsPred (left ++ right) = true` and `existsPred` is
    disjunctive over disjoint subdeck splits, querying `left` alone preserves a positive child. -/
theorem bisect_step_preserves_witness {α : Type}
    (existsPred : List α → Bool)
    (hdisj : ∀ l r : List α, existsPred (l ++ r) = (existsPred l || existsPred r))
    (left right : List α)
    (hparent : existsPred (left ++ right) = true) :
    existsPred (if existsPred left then left else right) = true := by
  rw [hdisj] at hparent
  cases hleft : existsPred left
  · rw [hleft] at hparent
    simpa [hleft] using hparent
  · simp [hleft]

/-- Third Semaev summation polynomial `S_3(x_1, z, x_2)` over any commutative ring `R`. -/
def semaev3 {R : Type u} [CommRing R] (a b x1 z x2 : R) : R :=
  (x1 - x2) ^ 2 * z ^ 2 -
    2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * z +
    (x1 * x2 - a) ^ 2 - 4 * b * (x1 + x2)

/-- Exact chord-abscissa linear splitting of `(x_1 - x_2)^2 * S_3(x_1, z, x_2)` over any `CommRing`
    whenever `(x_1, y_1)` and `(x_2, y_2)` lie on `y^2 = x^3 + a*x + b` (proving algebraically
    why every factor `S_3(x_i, z, x_j)` splits into linear factors `(z - x(P_i + P_j))(z - x(P_i - P_j))`
    over `F_p`, forcing `dim_Krylov(L) = |Z_1| = Theta(L^2)` in `ECDLP-IDEA-056`). -/
theorem semaev3_chord_linear_splitting {R : Type u} [CommRing R]
    (a b x1 y1 x2 y2 z : R)
    (hE1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (hE2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b) :
    ((x1 - x2) ^ 2 * z - ((y2 - y1) ^ 2 - (x1 + x2) * (x1 - x2) ^ 2)) *
    ((x1 - x2) ^ 2 * z - ((y2 + y1) ^ 2 - (x1 + x2) * (x1 - x2) ^ 2)) =
      (x1 - x2) ^ 2 * semaev3 a b x1 z x2 := by
  unfold semaev3
  grind

/-- `ECDLP-IDEA-056` complete time exponent `lambda = max(delta + beta * alpha, 2 * beta)`
    represented in exact `1/10000` units (`beta, delta, alpha` in `1/100` units). -/
def idea056LambdaBp (betaPct deltaPct alphaPct : Nat) : Nat :=
  Nat.max (100 * deltaPct + betaPct * alphaPct) (200 * betaPct)

/-- Exact `ECDLP-IDEA-056` focal exponent theorem (`m = 4, beta = 0.20, delta = 0.20`):
    whenever `alpha >= 2.00` (`alphaPct >= 200`), `lambda >= 0.60 > 0.50` (`6000 bp > 5000 bp`). -/
theorem idea056_focal_lambda_ge_060_gt_rho (alphaPct : Nat) (halpha : 200 ≤ alphaPct) :
    6000 ≤ idea056LambdaBp 20 20 alphaPct ∧ 5000 < idea056LambdaBp 20 20 alphaPct := by
  unfold idea056LambdaBp
  have h1 : 6000 ≤ 100 * 20 + 20 * alphaPct := by omega
  have hmax : 100 * 20 + 20 * alphaPct ≤ Nat.max (100 * 20 + 20 * alphaPct) (200 * 20) :=
    Nat.le_max_left _ _
  omega

/-- Exact `ECDLP-IDEA-056` promotion-gate characterization (`m = 4, beta = 0.20, delta = 0.20`):
    `lambda <= 0.45` (`4500 bp`) holds if and only if `alpha <= 1.25` (`alphaPct <= 125`). -/
theorem idea056_promotion_gate_iff_alpha_le_125 (alphaPct : Nat) :
    idea056LambdaBp 20 20 alphaPct ≤ 4500 ↔ alphaPct ≤ 125 := by
  unfold idea056LambdaBp
  rw [Nat.max_le]
  omega

/-- Exact arbitrary-precision rational (`Int` cross-multiplied) version of `IDEA-056` exponent bound:
    at `beta = 1/5, delta = 1/5`, for ANY rational `alpha = aNum / aDen >= 2` (`aDen > 0`),
    `lambda = max(1/5 + (1/5)*alpha, 2/5) >= 3/5 > 1/2`. -/
theorem idea056_rational_lambda_ge_three_fifths (aNum aDen : Int)
    (hden : 0 < aDen) (halpha : 2 * aDen ≤ aNum) :
    let lamNum5 := if aDen + aNum ≥ 2 * aDen then aDen + aNum else 2 * aDen
    5 * (3 * aDen) ≤ 5 * lamNum5 ∧ 2 * lamNum5 > 5 * aDen := by
  dsimp only
  split <;> omega

end P1553DivisorKrylov
