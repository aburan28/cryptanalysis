import Lean

/-!
# Faithfulness of the quotient-ring squaring-chain (`qrs`) presentation

Core Lean 4 (`leanprover/lean4:v4.35.0`), zero external dependencies, no
admitted goal, no custom axiom (the `#print axioms` audit closes the file; the
kernel-check receipt is `lean-receipt.json`).

The measured study (`research/prime_field_presentation_wall_20261214/`)
compares two presentations of one and the same factor-base set `V` of size
`N = 2 ^ t`, where `f_V(X) = prod_{v in V} (X - v) = X ^ N + sum_{k < N} c_k X ^ k`
is monic:

* `dense`: the single expanded equation `f_V(x) = 0`, of degree `N`;
* `qrs`: the squaring chain `y_1 = x ^ 2`, `y_2 = y_1 ^ 2`, ...,
  `y_{t-1} = y_{t-2} ^ 2` together with one closing equation
  `y_{t-1} ^ 2 + sum_{k < N} c_k * prod_{j in bits(k)} z_j = 0`, where
  `z_0 = x` and `z_j = y_j`.

The whole measurement rests on the two presentations describing the *same set*
(`x in V <=> the chain closes`), so that a difference in solving degree is a
presentation effect and not a different problem. That is what this file proves.
Write `s = t - 1` for the number of auxiliary variables.

1. `qrs_chain_pow`, `chain_determined`: the chain variables are exactly the
   iterated squares `x ^ (2 ^ j)`.
2. `bitProd_pow`: the bit-indexed product identity
   `prod_{j in bits(k)} x ^ (2 ^ j) = x ^ k` for every `k < 2 ^ t`.
3. `qrs_complete`: **chain faithfulness, both directions, every depth**.
   `exists z, chain z /\ closes z  <->  f_V(x) = 0`.
4. `kummer_collapse`: for `f_V = X ^ N - 1` the closing equation is
   `y_{t-1} ^ 2 - 1 = 0`, so `qrs` on `V = mu_N` *is* the
   Petit-Kosters-Messeng tower.
5. `closes_t2/t3/t4`: at the three measured levels (`t = 2, 3, 4`, `N = 4, 8, 16`)
   the general closing equation is spelled out as the explicit polynomial the
   instrument builds (`native/presentation-wall/src/present.rs`), and
   `qrs_closing_eq_t*`, `qrs_complete_t*`, `kummer_collapse_t*` restate items
   1-4 in those explicit terms.

Every statement is about an arbitrary `CommRing R`; `F_p` is an instance.
-/

namespace PresentationWall

open Lean.Grind

/-! ## 1. The chain variables are the iterated squares -/

/-- Iterated squaring: `sq x n = x ^ (2 ^ n)` (proved in `qrs_chain_pow`). -/
def sq {R : Type} [Mul R] (x : R) : Nat → R
  | 0 => x
  | n + 1 => sq x n * sq x n

/-- Each step of the chain is the square of the previous one. -/
theorem sq_succ {R : Type} [Mul R] (x : R) (n : Nat) :
    sq x (n + 1) = sq x n * sq x n := rfl

/-- The squaring chain computes the iterated squares, at every depth. -/
theorem qrs_chain_pow {R : Type} [CommSemiring R] (x : R) : ∀ n, sq x n = x ^ (2 ^ n)
  | 0 => by
    show x = x ^ (2 ^ 0)
    rw [Nat.pow_zero, Semiring.pow_one]
  | n + 1 => by rw [sq_succ, qrs_chain_pow x n, ← Semiring.pow_add, Nat.two_pow_succ]

/-- A chain assignment is determined by its first entry: if `y 0 = x` and every
    later entry is the square of the previous one, then `y j = x ^ (2 ^ j)` for
    every `j <= s`. -/
theorem chain_determined {R : Type} [CommSemiring R] (x : R) (y : Nat → R) (s : Nat)
    (h0 : y 0 = x) (hs : ∀ j, j < s → y (j + 1) = y j * y j) :
    ∀ j, j ≤ s → y j = x ^ (2 ^ j)
  | 0, _ => by
    show y 0 = x ^ (2 ^ 0)
    rw [h0, Nat.pow_zero, Semiring.pow_one]
  | j + 1, hj => by
    rw [hs j (by omega), chain_determined x y s h0 hs j (by omega), ← Semiring.pow_add,
      Nat.two_pow_succ]

/-! ## 2. The bit-indexed product -/

/-- `prod_{j < t} (if bit j of k then z j else 1)`, the bit of `k` at `j` being
    `k / 2 ^ j % 2`. The recursion consumes the bits of `k` from the bottom:
    bit `0` of `k` multiplies the same product for the shifted assignment
    `j ↦ z (j + 1)` over the bits of `k / 2`. -/
def bitProd {R : Type} [Mul R] [One R] (z : Nat → R) : Nat → Nat → R
  | 0, _ => 1
  | t + 1, k => (if k % 2 = 1 then z 0 else 1) * bitProd (fun j => z (j + 1)) t (k / 2)

theorem bitProd_succ {R : Type} [Mul R] [One R] (z : Nat → R) (t k : Nat) :
    bitProd z (t + 1) k = (if k % 2 = 1 then z 0 else 1) * bitProd (fun j => z (j + 1)) t (k / 2) :=
  rfl

/-- `bitProd` depends on `z 0, ..., z (t - 1)` only. -/
theorem bitProd_ext {R : Type} [Mul R] [One R] {z w : Nat → R} :
    ∀ (t k : Nat), (∀ j, j < t → z j = w j) → bitProd z t k = bitProd w t k
  | 0, _, _ => rfl
  | t + 1, k, h => by
    rw [bitProd_succ, bitProd_succ, bitProd_ext t (k / 2) (fun j hj => h (j + 1) (Nat.succ_lt_succ hj))]
    by_cases hb : k % 2 = 1
    · rw [ite_eq_left hb, ite_eq_left hb, h 0 (Nat.zero_lt_succ t)]
    · rw [ite_eq_right hb, ite_eq_right hb]

/-- The empty bit set contributes the factor `1`. -/
theorem bitProd_zero {R : Type} [CommSemiring R] : ∀ (z : Nat → R) (t : Nat), bitProd z t 0 = 1
  | _, 0 => rfl
  | z, t + 1 => by
    rw [bitProd_succ, Nat.zero_div, bitProd_zero _ t, ite_eq_right (by omega), Semiring.one_mul]

/-- `(x ^ 2) ^ n = x ^ (2 * n)`. -/
theorem sq_pow {R : Type} [CommSemiring R] (x : R) (n : Nat) : (x ^ 2) ^ n = x ^ (2 * n) := by
  rw [Semiring.pow_two, CommSemiring.mul_pow, ← Semiring.pow_add, Nat.two_mul]

theorem two_pow_succ' (j : Nat) : 2 ^ (j + 1) = 2 * 2 ^ j := by
  rw [Nat.two_pow_succ, Nat.two_mul]

/-- **The bit-indexed product identity.** For every depth `t` and every
    `k < 2 ^ t`: `prod_{j in bits(k)} x ^ (2 ^ j) = x ^ k`. -/
theorem bitProd_pow {R : Type} [CommSemiring R] :
    ∀ (t : Nat), ∀ (x : R) (k : Nat), k < 2 ^ t → bitProd (fun j => x ^ (2 ^ j)) t k = x ^ k
  | 0, x, k, hk => by
    rw [Nat.pow_zero] at hk
    have hk0 : k = 0 := by omega
    subst hk0
    show bitProd (fun j => x ^ (2 ^ j)) 0 0 = x ^ 0
    rw [Semiring.pow_zero]
    rfl
  | t + 1, x, k, hk => by
    have hdiv : k / 2 < 2 ^ t := Nat.div_lt_of_lt_mul (by rw [← two_pow_succ']; exact hk)
    have hshift : ∀ j, j < t → x ^ (2 ^ (j + 1)) = (x ^ 2) ^ (2 ^ j) := by
      intro j _
      rw [two_pow_succ', sq_pow]
    rw [bitProd_succ, bitProd_ext t (k / 2) hshift, bitProd_pow t (x ^ 2) (k / 2) hdiv]
    show (if k % 2 = 1 then x ^ (2 ^ 0) else 1) * (x ^ 2) ^ (k / 2) = x ^ k
    rw [Nat.pow_zero, Semiring.pow_one]
    rcases Nat.mod_two_eq_zero_or_one k with h0 | h1
    · rw [ite_eq_right (by omega), Semiring.one_mul, sq_pow]
      congr 1
      omega
    · have e1 : x ^ (1 + 2 * (k / 2)) = x * (x ^ 2) ^ (k / 2) := by
        rw [Semiring.pow_add, Semiring.pow_one, ← sq_pow]
      rw [ite_eq_left h1, ← e1]
      congr 1
      omega

/-! ## 3. Sums over the first `n` indices -/

/-- `sum_{k < n} c k * bitProd z t k`: the lower-order part of the closing
    equation. -/
def closingSum {R : Type} [CommSemiring R] (c : Nat → R) (z : Nat → R) (t : Nat) : Nat → R
  | 0 => 0
  | n + 1 => closingSum c z t n + c n * bitProd z t n

/-- `sum_{k < n} c k * x ^ k`: the lower-order part of the expanded polynomial. -/
def polySum {R : Type} [CommSemiring R] (c : Nat → R) (x : R) : Nat → R
  | 0 => 0
  | n + 1 => polySum c x n + c n * x ^ n

theorem closingSum_ext {R : Type} [CommSemiring R] (c : Nat → R) (t : Nat) {z w : Nat → R} :
    ∀ (n : Nat), (∀ j, j < t → z j = w j) → closingSum c z t n = closingSum c w t n
  | 0, _ => rfl
  | n + 1, h => by
    rw [closingSum, closingSum, closingSum_ext c t n h, bitProd_ext t n h]

/-- On a chain assignment the lower-order sum is the polynomial's. -/
theorem closingSum_eq_polySum {R : Type} [CommSemiring R] (c : Nat → R) (z : Nat → R) (t : Nat)
    (x : R) (hz : ∀ j, j < t → z j = x ^ (2 ^ j)) :
    ∀ (n : Nat), n ≤ 2 ^ t → closingSum c z t n = polySum c x n := by
  intro n
  induction n with
  | zero => intro _; rfl
  | succ n ih =>
    intro _
    rw [closingSum, polySum, ih (by omega), bitProd_ext t n hz, bitProd_pow t x n (by omega)]

/-- A coefficient sequence with only `c 0` nonzero contributes `c 0` alone. -/
theorem closingSum_const0 {R : Type} [CommSemiring R] (a : R) (z : Nat → R) (t : Nat) :
    ∀ n, 1 ≤ n → n ≤ 2 ^ t → closingSum (fun k => if k = 0 then a else 0) z t n = a := by
  intro n
  induction n with
  | zero => intro h; exact absurd h (Nat.not_succ_le_zero 0)
  | succ n ih =>
    intro _ h2
    rw [closingSum]
    by_cases h0 : n = 0
    · subst h0
      rw [ite_eq_left rfl, closingSum, bitProd_zero, Semiring.mul_one]
      grind
    · rw [ite_eq_right h0, Semiring.zero_mul, Semiring.add_zero]
      exact ih (by omega) (by omega)

/-! ## 4. Chain faithfulness, both directions, every depth -/

variable {R : Type} [CommRing R]

/-- The squaring chain with `s` auxiliary variables: `z 0 = x` and
    `z (j + 1) = z j * z j` for `j < s`. -/
def Chain (x : R) (z : Nat → R) (s : Nat) : Prop :=
  z 0 = x ∧ ∀ j, j < s → z (j + 1) = z j * z j

/-- The closing equation with `s` auxiliary variables (`N = 2 ^ (s + 1)`):
    `z s * z s + sum_{k < N} c k * prod_{j in bits(k)} z j = 0`. -/
def Closes (c : Nat → R) (z : Nat → R) (s : Nat) : Prop :=
  z s * z s + closingSum c z (s + 1) (2 ^ (s + 1)) = 0

/-- `x` is a root of `X ^ N + sum_{k < N} c k * X ^ k`, `N = 2 ^ (s + 1)`. -/
def Root (c : Nat → R) (x : R) (s : Nat) : Prop :=
  x ^ (2 ^ (s + 1)) + polySum c x (2 ^ (s + 1)) = 0

/-- On a chain assignment the closing expression is the polynomial's value at `x`. -/
theorem closes_value (c : Nat → R) (z : Nat → R) (s : Nat) (x : R) (hz : Chain x z s) :
    z s * z s + closingSum c z (s + 1) (2 ^ (s + 1))
      = x ^ (2 ^ (s + 1)) + polySum c x (2 ^ (s + 1)) := by
  obtain ⟨hz0, hz1⟩ := hz
  have hdet := chain_determined x z s hz0 hz1
  have htop : z s * z s = x ^ (2 ^ (s + 1)) := by
    rw [hdet s (Nat.le_refl s), ← Semiring.pow_add, Nat.two_pow_succ]
  rw [htop, closingSum_eq_polySum c z (s + 1) x (fun j hj => hdet j (by omega)) (2 ^ (s + 1))
    (Nat.le_refl _)]

/-- **Chain faithfulness (both directions, every depth).** The `qrs` chain of
    depth `s + 1` for the monic polynomial `c` has a solution with first
    coordinate `x` if and only if `x` is a root of that polynomial. So `qrs`
    presents `V = {roots}` and no other set. -/
theorem qrs_complete (c : Nat → R) (x : R) (s : Nat) :
    (∃ z : Nat → R, Chain x z s ∧ Closes c z s) ↔ Root c x s := by
  constructor
  · rintro ⟨z, hz, hcl⟩
    exact (closes_value c z s x hz).symm.trans hcl
  · intro hroot
    have hchain : Chain x (fun j => x ^ (2 ^ j)) s := by
      refine ⟨?_, ?_⟩
      · show x ^ (2 ^ 0) = x
        rw [Nat.pow_zero, Semiring.pow_one]
      · intro j _
        show x ^ (2 ^ (j + 1)) = x ^ (2 ^ j) * x ^ (2 ^ j)
        rw [Nat.two_pow_succ, Semiring.pow_add]
    exact ⟨fun j => x ^ (2 ^ j), hchain, (closes_value c _ s x hchain).trans hroot⟩

/-! ## 5. The Kummer collapse -/

/-- For `f = X ^ N - 1` (coefficient `-1` at `0`, zero elsewhere) the closing
    equation is `y_{t-1} ^ 2 - 1 = 0`: `qrs` on `V = mu_N` *is* the
    Petit-Kosters-Messeng tower. -/
theorem kummer_collapse (z : Nat → R) (s : Nat) :
    Closes (fun k => if k = 0 then (-1 : R) else 0) z s ↔ z s * z s - 1 = 0 := by
  have hsum := closingSum_const0 (-1 : R) z (s + 1) (2 ^ (s + 1)) (Nat.two_pow_pos _)
    (Nat.le_refl _)
  unfold Closes
  rw [hsum]
  grind

/-! ## 6. The three measured levels, in the instrument's explicit terms -/

/-- `t = 2` (`N = 4`, one auxiliary variable): the general closing equation is
    the explicit quartic closing equation of `present.rs`. -/
theorem closes_t2 (c : Nat → R) (z : Nat → R) :
    Closes c z 1 ↔
      z 1 * z 1 + (c 0 + c 1 * z 0 + c 2 * z 1 + c 3 * (z 0 * z 1)) = 0 := by
  simp only [Closes, closingSum, bitProd, Semiring.mul_one]
  grind

/-- `t = 3` (`N = 8`). -/
theorem closes_t3 (c : Nat → R) (z : Nat → R) :
    Closes c z 2 ↔
      z 2 * z 2 + (c 0 + c 1 * z 0 + c 2 * z 1 + c 3 * (z 0 * z 1)
        + c 4 * z 2 + c 5 * (z 0 * z 2) + c 6 * (z 1 * z 2) + c 7 * (z 0 * z 1 * z 2)) = 0 := by
  simp only [Closes, closingSum, bitProd, Semiring.mul_one]
  grind

/-- `t = 4` (`N = 16`). -/
theorem closes_t4 (c : Nat → R) (z : Nat → R) :
    Closes c z 3 ↔
      z 3 * z 3 + (c 0 + c 1 * z 0 + c 2 * z 1 + c 3 * (z 0 * z 1)
        + c 4 * z 2 + c 5 * (z 0 * z 2) + c 6 * (z 1 * z 2) + c 7 * (z 0 * z 1 * z 2)
        + c 8 * z 3 + c 9 * (z 0 * z 3) + c 10 * (z 1 * z 3) + c 11 * (z 0 * z 1 * z 3)
        + c 12 * (z 2 * z 3) + c 13 * (z 0 * z 2 * z 3) + c 14 * (z 1 * z 2 * z 3)
        + c 15 * (z 0 * z 1 * z 2 * z 3)) = 0 := by
  simp only [Closes, closingSum, bitProd, Semiring.mul_one]
  grind

/-- Under the chain equation `y1 = x ^ 2`, the `t = 2` closing expression equals
    the monic quartic `x ^ 4 + c3 x ^ 3 + c2 x ^ 2 + c1 x + c0`. -/
theorem qrs_closing_eq_t2 (x y1 c0 c1 c2 c3 : R) (h1 : y1 = x ^ 2) :
    y1 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1))
      = x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 := by
  subst h1
  grind

/-- Completeness at `t = 2`, in the instrument's explicit terms. -/
theorem qrs_complete_t2 (x c0 c1 c2 c3 : R) :
    (∃ y1 : R, y1 = x ^ 2 ∧
        y1 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)) = 0)
      ↔ x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 = 0 := by
  constructor
  · rintro ⟨y1, h1, h2⟩
    rw [← qrs_closing_eq_t2 x y1 c0 c1 c2 c3 h1]
    exact h2
  · intro h
    exact ⟨x ^ 2, rfl, by rw [qrs_closing_eq_t2 x _ c0 c1 c2 c3 rfl]; exact h⟩

/-- The Kummer collapse at `t = 2`. -/
theorem kummer_collapse_t2 (x y1 : R) :
    y1 ^ 2 + ((-1 : R) + (0 : R) * x + (0 : R) * y1 + (0 : R) * (x * y1))
      = y1 ^ 2 - 1 := by
  grind

/-- `t = 3`, `N = 8`: the closing expression equals the monic octic. -/
theorem qrs_closing_eq_t3 (x y1 y2 c0 c1 c2 c3 c4 c5 c6 c7 : R)
    (h1 : y1 = x ^ 2) (h2 : y2 = y1 ^ 2) :
    y2 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)
              + c4 * y2 + c5 * (x * y2) + c6 * (y1 * y2) + c7 * (x * y1 * y2))
      = x ^ 8 + c7 * x ^ 7 + c6 * x ^ 6 + c5 * x ^ 5 + c4 * x ^ 4
        + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 := by
  subst h1; subst h2
  grind

/-- Completeness at `t = 3`. -/
theorem qrs_complete_t3 (x c0 c1 c2 c3 c4 c5 c6 c7 : R) :
    (∃ y1 y2 : R, y1 = x ^ 2 ∧ y2 = y1 ^ 2 ∧
        y2 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)
                  + c4 * y2 + c5 * (x * y2) + c6 * (y1 * y2)
                  + c7 * (x * y1 * y2)) = 0)
      ↔ x ^ 8 + c7 * x ^ 7 + c6 * x ^ 6 + c5 * x ^ 5 + c4 * x ^ 4
          + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 = 0 := by
  constructor
  · rintro ⟨y1, y2, h1, h2, h3⟩
    rw [← qrs_closing_eq_t3 x y1 y2 c0 c1 c2 c3 c4 c5 c6 c7 h1 h2]
    exact h3
  · intro h
    refine ⟨x ^ 2, (x ^ 2) ^ 2, rfl, rfl, ?_⟩
    rw [qrs_closing_eq_t3 x _ _ c0 c1 c2 c3 c4 c5 c6 c7 rfl rfl]
    exact h

/-- The Kummer collapse at `t = 3`. -/
theorem kummer_collapse_t3 (x y1 y2 : R) :
    y2 ^ 2 + ((-1 : R) + (0 : R) * x + (0 : R) * y1 + (0 : R) * (x * y1)
              + (0 : R) * y2 + (0 : R) * (x * y2) + (0 : R) * (y1 * y2)
              + (0 : R) * (x * y1 * y2))
      = y2 ^ 2 - 1 := by
  grind

/-- `t = 4`, `N = 16`: the closing expression equals the monic degree-16
    polynomial. -/
theorem qrs_closing_eq_t4 (x y1 y2 y3 c0 c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 c11 c12 c13 c14 c15 : R)
    (h1 : y1 = x ^ 2) (h2 : y2 = y1 ^ 2) (h3 : y3 = y2 ^ 2) :
    y3 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)
              + c4 * y2 + c5 * (x * y2) + c6 * (y1 * y2) + c7 * (x * y1 * y2)
              + c8 * y3 + c9 * (x * y3) + c10 * (y1 * y3) + c11 * (x * y1 * y3)
              + c12 * (y2 * y3) + c13 * (x * y2 * y3) + c14 * (y1 * y2 * y3)
              + c15 * (x * y1 * y2 * y3))
      = x ^ 16 + c15 * x ^ 15 + c14 * x ^ 14 + c13 * x ^ 13 + c12 * x ^ 12
        + c11 * x ^ 11 + c10 * x ^ 10 + c9 * x ^ 9 + c8 * x ^ 8 + c7 * x ^ 7
        + c6 * x ^ 6 + c5 * x ^ 5 + c4 * x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2
        + c1 * x + c0 := by
  subst h1; subst h2; subst h3
  grind

/-- Completeness at `t = 4`. -/
theorem qrs_complete_t4 (x c0 c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 c11 c12 c13 c14 c15 : R) :
    (∃ y1 y2 y3 : R, y1 = x ^ 2 ∧ y2 = y1 ^ 2 ∧ y3 = y2 ^ 2 ∧
        y3 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)
                  + c4 * y2 + c5 * (x * y2) + c6 * (y1 * y2) + c7 * (x * y1 * y2)
                  + c8 * y3 + c9 * (x * y3) + c10 * (y1 * y3) + c11 * (x * y1 * y3)
                  + c12 * (y2 * y3) + c13 * (x * y2 * y3) + c14 * (y1 * y2 * y3)
                  + c15 * (x * y1 * y2 * y3)) = 0)
      ↔ x ^ 16 + c15 * x ^ 15 + c14 * x ^ 14 + c13 * x ^ 13 + c12 * x ^ 12
          + c11 * x ^ 11 + c10 * x ^ 10 + c9 * x ^ 9 + c8 * x ^ 8 + c7 * x ^ 7
          + c6 * x ^ 6 + c5 * x ^ 5 + c4 * x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2
          + c1 * x + c0 = 0 := by
  constructor
  · rintro ⟨y1, y2, y3, h1, h2, h3, h4⟩
    rw [← qrs_closing_eq_t4 x y1 y2 y3 c0 c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 c11 c12 c13 c14 c15 h1 h2 h3]
    exact h4
  · intro h
    refine ⟨x ^ 2, (x ^ 2) ^ 2, ((x ^ 2) ^ 2) ^ 2, rfl, rfl, rfl, ?_⟩
    rw [qrs_closing_eq_t4 x _ _ _ c0 c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 c11 c12 c13 c14 c15 rfl rfl rfl]
    exact h

/-- The Kummer collapse at `t = 4`. -/
theorem kummer_collapse_t4 (x y1 y2 y3 : R) :
    y3 ^ 2 + ((-1 : R) + (0 : R) * x + (0 : R) * y1 + (0 : R) * (x * y1)
              + (0 : R) * y2 + (0 : R) * (x * y2) + (0 : R) * (y1 * y2)
              + (0 : R) * (x * y1 * y2)
              + (0 : R) * y3 + (0 : R) * (x * y3) + (0 : R) * (y1 * y3)
              + (0 : R) * (x * y1 * y3)
              + (0 : R) * (y2 * y3) + (0 : R) * (x * y2 * y3)
              + (0 : R) * (y1 * y2 * y3) + (0 : R) * (x * y1 * y2 * y3))
      = y3 ^ 2 - 1 := by
  grind

end PresentationWall

#print axioms PresentationWall.qrs_chain_pow
#print axioms PresentationWall.chain_determined
#print axioms PresentationWall.bitProd_ext
#print axioms PresentationWall.bitProd_zero
#print axioms PresentationWall.sq_pow
#print axioms PresentationWall.bitProd_pow
#print axioms PresentationWall.closingSum_ext
#print axioms PresentationWall.closingSum_eq_polySum
#print axioms PresentationWall.closingSum_const0
#print axioms PresentationWall.closes_value
#print axioms PresentationWall.qrs_complete
#print axioms PresentationWall.kummer_collapse
#print axioms PresentationWall.closes_t2
#print axioms PresentationWall.closes_t3
#print axioms PresentationWall.closes_t4
#print axioms PresentationWall.qrs_closing_eq_t2
#print axioms PresentationWall.qrs_complete_t2
#print axioms PresentationWall.kummer_collapse_t2
#print axioms PresentationWall.qrs_closing_eq_t3
#print axioms PresentationWall.qrs_complete_t3
#print axioms PresentationWall.kummer_collapse_t3
#print axioms PresentationWall.qrs_closing_eq_t4
#print axioms PresentationWall.qrs_complete_t4
#print axioms PresentationWall.kummer_collapse_t4
