-- Zero-dependency core Lean 4 formalization of bilinearity-induced DLP transfer.
-- Uses only core Lean 4 primitives and standard axioms (0 sorry).

namespace PairingBilinearTransfer

/-- Abstract additive group G (representing E(F_p) subgroup <G>). -/
structure AddGrp (α : Type) where
  zero : α
  add  : α → α → α

/-- Abstract multiplicative monoid T (representing mu_r ⊆ F_{p^k}^*). -/
structure MulMon (β : Type) where
  one : β
  mul : β → β → β

/-- Repeated scalar multiplication [k]P in an additive group. -/
def nsmul {α : Type} (G : AddGrp α) : Nat → α → α
  | 0, _     => G.zero
  | n + 1, p => G.add p (nsmul G n p)

/-- Repeated exponentiation x^k in a multiplicative monoid. -/
def npow {β : Type} (T : MulMon β) : Nat → β → β
  | 0, _     => T.one
  | n + 1, x => T.mul x (npow T n x)

/-- A bilinear pairing in its first argument e(-, S) : α → β. -/
structure LeftBilinear {α β : Type} (G : AddGrp α) (T : MulMon β) where
  map      : α → β
  map_zero : map G.zero = T.one
  map_add  : ∀ p q : α, map (G.add p q) = T.mul (map p) (map q)

/-- Core DLP-transfer theorem: e([k]P, S) = e(P, S)^k for all k : Nat. -/
theorem pairing_nsmul_eq_npow
    {α β : Type} (G : AddGrp α) (T : MulMon β)
    (e : LeftBilinear G T) (P : α) (k : Nat) :
    e.map (nsmul G k P) = npow T k (e.map P) := by
  induction k with
  | zero =>
    simp [nsmul, npow, e.map_zero]
  | succ n ih =>
    simp [nsmul, npow, e.map_add, ih]

/-- If Q = [k]P in E(F_p), then e(Q, S) = e(P, S)^k in F_{p^k}^*. -/
theorem dlp_instance_transfers
    {α β : Type} (G : AddGrp α) (T : MulMon β)
    (e : LeftBilinear G T) (P Q : α) (k : Nat)
    (hQ : Q = nsmul G k P) :
    e.map Q = npow T k (e.map P) := by
  rw [hQ]
  exact pairing_nsmul_eq_npow G T e P k

/-- Modular soundness: if g has exact order r > 0 and g^k = g^k',
    assuming order property (∀ a b, npow T a g = npow T b g → a % r = b % r),
    any target-field DLP recovery k' matches the curve discrete log k mod r. -/
theorem recovered_exponent_mod_eq
    {α β : Type} (G : AddGrp α) (T : MulMon β)
    (e : LeftBilinear G T) (P Q : α) (r k k' : Nat)
    (hQ : Q = nsmul G k P)
    (hRec : npow T k' (e.map P) = e.map Q)
    (hOrd : ∀ a b : Nat, npow T a (e.map P) = npow T b (e.map P) → a % r = b % r) :
    k' % r = k % r := by
  have h1 : npow T k' (e.map P) = npow T k (e.map P) := by
    rw [hRec]
    exact dlp_instance_transfers G T e P Q k hQ
  exact hOrd k' k h1

/-- Non-degeneracy witness: if r divides order such that g^k = g^k' implies k ≡ k' (mod r),
    then two distinct exponents in [0, r) cannot collide. -/
theorem non_degenerate_injective_on_range
    {β : Type} (T : MulMon β) (g : β) (r a b : Nat)
    (ha : a < r) (hb : b < r)
    (hOrd : ∀ x y : Nat, npow T x g = npow T y g → x % r = y % r)
    (hEq : npow T a g = npow T b g) :
    a = b := by
  have hmod : a % r = b % r := hOrd a b hEq
  rw [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at hmod
  exact hmod

#print axioms pairing_nsmul_eq_npow
#print axioms dlp_instance_transfers
#print axioms recovered_exponent_mod_eq
#print axioms non_degenerate_injective_on_range

end PairingBilinearTransfer
