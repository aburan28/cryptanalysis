/-!
# Wave 69A (`PRIME-CAYLEY-EXPANDER-SPECTRAL-GAP-20261225`):
# Zero-Dependency Core Lean 4 Formalization of Regular-Graph Laplacians,
# Expander Mixing Lemma, Cheeger Conductance, S3 Edge-Count Cap,
# Symmetric r-Adding Cayley Walks, and the Omega(sqrt(N)) Birthday Floor.

Zero external dependencies (Lean 4 v4.34.1 `Init` only), `0 sorry`, `0` custom axioms.
-/

namespace CayleyExpanderSpectralGap

-- ============================================================================
-- Section 1: Integer Quadratic Helpers & Finite Sums over `Fin n`
-- ============================================================================

theorem mul_self_nonneg (a : Int) : 0 ≤ a * a := by
  cases Int.le_total 0 a with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hneg : 0 ≤ -a := by omega
    have hmul : 0 ≤ (-a) * (-a) := Int.mul_nonneg hneg hneg
    simpa [Int.neg_mul, Int.mul_neg] using hmul

theorem sq_le_sq_of_abs_le {a b : Int} (h1 : -b ≤ a) (h2 : a ≤ b) : a * a ≤ b * b := by
  have hba : 0 ≤ b - a := by omega
  have hba2 : 0 ≤ b + a := by omega
  have hprod : 0 ≤ (b - a) * (b + a) := Int.mul_nonneg hba hba2
  have hexp : (b - a) * (b + a) = b * b - a * a := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm a b]
    omega
  omega

theorem two_mul_le_sq_add_sq (a b : Int) : 2 * (a * b) ≤ a * a + b * b := by
  have h : 0 ≤ (a - b) * (a - b) := mul_self_nonneg (a - b)
  have hexp : (a - b) * (a - b) = a * a - 2 * (a * b) + b * b := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm b a]
    omega
  omega

theorem le_of_sq_le_sq {a b : Int} (hb : 0 ≤ b) (h : a * a ≤ b * b) : a ≤ b := by
  cases Int.le_total a b with
  | inl hle => exact hle
  | inr hgt =>
    have hpos : 0 ≤ a - b := by omega
    have hsum : 0 ≤ a + b := by omega
    have hprod : 0 ≤ (a - b) * (a + b) := Int.mul_nonneg hpos hsum
    have hexp : (a - b) * (a + b) = a * a - b * b := by
      rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm b a]
      omega
    have heq : (a - b) * (a + b) = 0 := by omega
    cases Int.mul_eq_zero.mp heq with
    | inl h0 => omega
    | inr h0 => omega

theorem neg_le_of_sq_le_sq {a b : Int} (hb : 0 ≤ b) (h : a * a ≤ b * b) : -b ≤ a := by
  have h' : (-a) * (-a) ≤ b * b := by simpa [Int.neg_mul, Int.mul_neg] using h
  have hle : -a ≤ b := le_of_sq_le_sq hb h'
  omega

theorem mul_le_mul_nonneg {a b c d : Int} (ha : 0 ≤ a) (hc : 0 ≤ c) (hab : a ≤ b) (hcd : c ≤ d) :
    a * c ≤ b * d := by
  have h1 : a * c ≤ b * c := Int.mul_le_mul_of_nonneg_right hab hc
  have hb : 0 ≤ b := Int.le_trans ha hab
  have h2 : b * c ≤ b * d := Int.mul_le_mul_of_nonneg_left hcd hb
  exact Int.le_trans h1 h2

/-- Finite sum over `Fin n`. -/
def sumFin : (n : Nat) → (Fin n → Int) → Int
  | 0, _ => 0
  | n + 1, f => sumFin n (fun i => f i.castSucc) + f (Fin.last n)

theorem sumFin_zero (n : Nat) : sumFin n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ k ih => simp [sumFin, ih]

theorem sumFin_ext {n : Nat} {f g : Fin n → Int} (h : ∀ i, f i = g i) :
    sumFin n f = sumFin n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumFin]
    rw [ih (fun i => h i.castSucc), h (Fin.last k)]

theorem sumFin_add {n : Nat} (f g : Fin n → Int) :
    sumFin n (fun i => f i + g i) = sumFin n f + sumFin n g := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih]
    omega

theorem sumFin_neg {n : Nat} (f : Fin n → Int) :
    sumFin n (fun i => -f i) = -sumFin n f := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih]
    omega

theorem sumFin_sub {n : Nat} (f g : Fin n → Int) :
    sumFin n (fun i => f i - g i) = sumFin n f - sumFin n g := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih]
    omega

theorem sumFin_scale {n : Nat} (c : Int) (f : Fin n → Int) :
    sumFin n (fun i => c * f i) = c * sumFin n f := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih, Int.mul_add]

theorem sumFin_scale_right {n : Nat} (c : Int) (f : Fin n → Int) :
    sumFin n (fun i => f i * c) = sumFin n f * c := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih, Int.add_mul]

theorem sumFin_const (n : Nat) (c : Int) :
    sumFin n (fun _ => c) = (n : Int) * c := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih]
    have hnat : ((k + 1 : Nat) : Int) = (k : Int) + 1 := by omega
    rw [hnat, Int.add_mul, Int.one_mul]

theorem sumFin_nonneg {n : Nat} {f : Fin n → Int} (h : ∀ i, 0 ≤ f i) :
    0 ≤ sumFin n f := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin]
    have h1 := ih (fun i => h i.castSucc)
    have h2 := h (Fin.last k)
    omega

theorem sumFin_mono {n : Nat} {f g : Fin n → Int} (h : ∀ i, f i ≤ g i) :
    sumFin n f ≤ sumFin n g := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin]
    have h1 := ih (fun i => h i.castSucc)
    have h2 := h (Fin.last k)
    omega

theorem sumFin_swap {m n : Nat} (f : Fin m → Fin n → Int) :
    sumFin m (fun i => sumFin n (fun j => f i j)) =
      sumFin n (fun j => sumFin m (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [sumFin]
    symm
    exact sumFin_zero n
  | succ k ih =>
    simp only [sumFin]
    rw [ih (fun i j => f i.castSucc j)]
    rw [← sumFin_add]

-- ============================================================================
-- Section 2: Inner Products, Norms, Cauchy-Schwarz & Orthogonal Decomposition
-- ============================================================================

def dot {n : Nat} (x y : Fin n → Int) : Int :=
  sumFin n (fun i => x i * y i)

def normSq {n : Nat} (x : Fin n → Int) : Int :=
  dot x x

theorem dot_comm {n : Nat} (x y : Fin n → Int) : dot x y = dot y x := by
  unfold dot
  exact sumFin_ext (fun i => Int.mul_comm (x i) (y i))

theorem dot_add_left {n : Nat} (x y z : Fin n → Int) :
    dot (fun i => x i + y i) z = dot x z + dot y z := by
  unfold dot
  rw [← sumFin_add]
  exact sumFin_ext (fun i => Int.add_mul (x i) (y i) (z i))

theorem dot_add_right {n : Nat} (x y z : Fin n → Int) :
    dot x (fun i => y i + z i) = dot x y + dot x z := by
  rw [dot_comm, dot_add_left, dot_comm y x, dot_comm z x]

theorem dot_sub_left {n : Nat} (x y z : Fin n → Int) :
    dot (fun i => x i - y i) z = dot x z - dot y z := by
  unfold dot
  rw [← sumFin_sub]
  exact sumFin_ext (fun i => Int.sub_mul (x i) (y i) (z i))

theorem dot_sub_right {n : Nat} (x y z : Fin n → Int) :
    dot x (fun i => y i - z i) = dot x y - dot x z := by
  rw [dot_comm, dot_sub_left, dot_comm y x, dot_comm z x]

theorem dot_scale_left {n : Nat} (c : Int) (x y : Fin n → Int) :
    dot (fun i => c * x i) y = c * dot x y := by
  unfold dot
  rw [← sumFin_scale]
  exact sumFin_ext (fun i => Int.mul_assoc c (x i) (y i))

theorem dot_scale_right {n : Nat} (c : Int) (x y : Fin n → Int) :
    dot x (fun i => c * y i) = c * dot x y := by
  rw [dot_comm, dot_scale_left, dot_comm]

theorem dot_const_right {n : Nat} (x : Fin n → Int) (c : Int) :
    dot x (fun _ => c) = sumFin n x * c := by
  unfold dot
  exact sumFin_scale_right c x

theorem dot_const_left {n : Nat} (c : Int) (x : Fin n → Int) :
    dot (fun _ => c) x = c * sumFin n x := by
  unfold dot
  exact sumFin_scale c x

theorem normSq_nonneg {n : Nat} (x : Fin n → Int) : 0 ≤ normSq x := by
  unfold normSq dot
  exact sumFin_nonneg (fun i => mul_self_nonneg (x i))

theorem normSq_scale {n : Nat} (c : Int) (x : Fin n → Int) :
    normSq (fun i => c * x i) = (c * c) * normSq x := by
  unfold normSq
  rw [dot_scale_left, dot_scale_right, Int.mul_assoc]

theorem normSq_add {n : Nat} (x y : Fin n → Int) :
    normSq (fun i => x i + y i) = normSq x + 2 * dot x y + normSq y := by
  unfold normSq
  rw [dot_add_left, dot_add_right, dot_add_right, dot_comm y x]
  omega

theorem normSq_sub {n : Nat} (x y : Fin n → Int) :
    normSq (fun i => x i - y i) = normSq x - 2 * dot x y + normSq y := by
  unfold normSq
  rw [dot_sub_left, dot_sub_right, dot_sub_right, dot_comm y x]
  omega

/-- Exact Lagrange identity: `||x||^2 ||y||^2 - <x, y>^2` equals half the double sum of `(x_i y_j - x_j y_i)^2`. -/
theorem lagrange_identity {n : Nat} (x y : Fin n → Int) :
    2 * (normSq x * normSq y - dot x y * dot x y) =
      sumFin n (fun i => sumFin n (fun j => (x i * y j - x j * y i) * (x i * y j - x j * y i))) := by
  have hinner : ∀ i : Fin n,
      sumFin n (fun j => (x i * y j - x j * y i) * (x i * y j - x j * y i)) =
        (x i * x i) * normSq y - 2 * (x i * y i) * dot x y + (y i * y i) * normSq x := by
    intro i
    have hexp : ∀ j : Fin n,
        (x i * y j - x j * y i) * (x i * y j - x j * y i) =
          (x i * x i) * (y j * y j) - (2 * (x i * y i)) * (x j * y j) + (y i * y i) * (x j * x j) := by
      intro j
      have h1 : (x i * y j) * (x i * y j) = (x i * x i) * (y j * y j) := by
        rw [Int.mul_assoc, ← Int.mul_assoc (y j) (x i) (y j), Int.mul_comm (y j) (x i),
            Int.mul_assoc (x i) (y j) (y j), ← Int.mul_assoc]
      have h2 : (x j * y i) * (x j * y i) = (y i * y i) * (x j * x j) := by
        rw [Int.mul_comm (x j) (y i), Int.mul_assoc, ← Int.mul_assoc (x j) (y i) (x j),
            Int.mul_comm (x j) (y i), Int.mul_assoc (y i) (x j) (x j), ← Int.mul_assoc]
      have h3 : (x i * y j) * (x j * y i) = (x i * y i) * (x j * y j) := by
        rw [Int.mul_assoc, ← Int.mul_assoc (y j) (x j) (y i), Int.mul_comm (y j) (x j),
            Int.mul_assoc (x j) (y j) (y i), Int.mul_comm (y j) (y i),
            ← Int.mul_assoc (x j) (y i) (y j), Int.mul_comm (x j) (y i),
            Int.mul_assoc (y i) (x j) (y j), ← Int.mul_assoc]
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, h1, h2, Int.mul_comm (x j * y i) (x i * y j), h3,
          Int.mul_assoc 2 (x i * y i) (x j * y j)]
      omega
    rw [sumFin_ext hexp, sumFin_add, sumFin_sub, sumFin_scale, sumFin_scale, sumFin_scale]
    rfl
  rw [sumFin_ext hinner, sumFin_add, sumFin_sub, sumFin_scale_right, sumFin_scale_right,
      sumFin_scale_right]
  have h2 : sumFin n (fun i => 2 * (x i * y i)) = 2 * dot x y := sumFin_scale 2 (fun i => x i * y i)
  rw [h2]
  change 2 * (normSq x * normSq y - dot x y * dot x y) =
    normSq x * normSq y - 2 * dot x y * dot x y + normSq y * normSq x
  rw [Int.mul_comm (normSq y) (normSq x), Int.mul_assoc 2 (dot x y) (dot x y)]
  omega

/-- Exact integer Cauchy-Schwarz inequality. -/
theorem cauchy_schwarz_int {n : Nat} (x y : Fin n → Int) :
    dot x y * dot x y ≤ normSq x * normSq y := by
  have hnn : 0 ≤ sumFin n (fun i => sumFin n (fun j =>
      (x i * y j - x j * y i) * (x i * y j - x j * y i))) :=
    sumFin_nonneg (fun i => sumFin_nonneg (fun j => mul_self_nonneg _))
  have hlag := lagrange_identity x y
  omega

/-- Scaled orthogonal component `N * f - (sum f) * 1`. -/
def orthPart {n : Nat} (f : Fin n → Int) : Fin n → Int :=
  fun i => (n : Int) * f i - sumFin n f

theorem orthPart_sum_zero {n : Nat} (f : Fin n → Int) :
    sumFin n (orthPart f) = 0 := by
  unfold orthPart
  rw [sumFin_sub, sumFin_scale, sumFin_const]
  omega

theorem orthPart_dot_const {n : Nat} (f : Fin n → Int) (c : Int) :
    dot (orthPart f) (fun _ => c) = 0 := by
  rw [dot_const_right, orthPart_sum_zero, Int.zero_mul]

theorem orthPart_normSq {n : Nat} (f : Fin n → Int) :
    normSq (orthPart f) = (n : Int) * ((n : Int) * normSq f - sumFin n f * sumFin n f) := by
  unfold orthPart
  rw [normSq_sub, normSq_scale, dot_scale_left, dot_const_right]
  have hc : normSq (fun _ : Fin n => sumFin n f) = (n : Int) * (sumFin n f * sumFin n f) := by
    unfold normSq dot
    exact sumFin_const n (sumFin n f * sumFin n f)
  rw [hc, Int.mul_sub, Int.mul_assoc]
  omega

theorem sumFin_sq_le_n_mul_normSq {n : Nat} (f : Fin n → Int) :
    sumFin n f * sumFin n f ≤ (n : Int) * normSq f := by
  have hcs := cauchy_schwarz_int f (fun _ => 1)
  have hd : dot f (fun _ => 1) = sumFin n f := by
    rw [dot_const_right, Int.mul_one]
  have h1 : normSq (fun _ : Fin n => (1 : Int)) = (n : Int) := by
    unfold normSq dot
    simpa using sumFin_const n 1
  rw [hd, h1, Int.mul_comm (normSq f) (n : Int)] at hcs
  exact hcs

-- ============================================================================
-- Section 3: Symmetric d-Regular Graph Adjacency & Laplacian Operators
-- ============================================================================

structure RegularGraph (n : Nat) (d : Int) where
  adj : Fin n → Fin n → Int
  symm : ∀ u v, adj u v = adj v u
  nonneg : ∀ u v, 0 ≤ adj u v
  row_sum : ∀ u, sumFin n (fun v => adj u v) = d

theorem regular_col_sum {n : Nat} {d : Int} (G : RegularGraph n d) (v : Fin n) :
    sumFin n (fun u => G.adj u v) = d := by
  rw [sumFin_ext (fun u => G.symm u v)]
  exact G.row_sum v

theorem regular_degree_nonneg {n : Nat} {d : Int} (G : RegularGraph n d) (hn : 0 < n) :
    0 ≤ d := by
  let u0 : Fin n := ⟨0, hn⟩
  rw [← G.row_sum u0]
  exact sumFin_nonneg (fun v => G.nonneg u0 v)

/-- Adjacency matrix-vector product `(A f)(u) = sum_v A(u, v) f(v)`. -/
def matVec {n : Nat} {d : Int} (G : RegularGraph n d) (f : Fin n → Int) : Fin n → Int :=
  fun u => sumFin n (fun v => G.adj u v * f v)

/-- Unnormalized graph Laplacian `(L f)(u) = d * f(u) - (A f)(u)`. -/
def lapVec {n : Nat} {d : Int} (G : RegularGraph n d) (f : Fin n → Int) : Fin n → Int :=
  fun u => d * f u - matVec G f u

theorem matVec_const {n : Nat} {d : Int} (G : RegularGraph n d) (c : Int) (u : Fin n) :
    matVec G (fun _ => c) u = d * c := by
  unfold matVec
  rw [sumFin_scale_right, G.row_sum u]

/-- Constant vector `1` is an eigenvector of `A` with eigenvalue `lambda_0 = d`. -/
theorem adj_const_eigenvector {n : Nat} {d : Int} (G : RegularGraph n d) :
    matVec G (fun _ => 1) = fun _ => d := by
  funext u
  rw [matVec_const, Int.mul_one]

theorem matVec_add {n : Nat} {d : Int} (G : RegularGraph n d) (f g : Fin n → Int) :
    matVec G (fun u => f u + g u) = fun u => matVec G f u + matVec G g u := by
  funext u
  unfold matVec
  rw [← sumFin_add]
  exact sumFin_ext (fun v => Int.mul_add (G.adj u v) (f v) (g v))

theorem matVec_sub {n : Nat} {d : Int} (G : RegularGraph n d) (f g : Fin n → Int) :
    matVec G (fun u => f u - g u) = fun u => matVec G f u - matVec G g u := by
  funext u
  unfold matVec
  rw [← sumFin_sub]
  exact sumFin_ext (fun v => Int.mul_sub (G.adj u v) (f v) (g v))

theorem matVec_scale {n : Nat} {d : Int} (G : RegularGraph n d) (c : Int) (f : Fin n → Int) :
    matVec G (fun u => c * f u) = fun u => c * matVec G f u := by
  funext u
  unfold matVec
  rw [← sumFin_scale]
  exact sumFin_ext (fun v => by rw [← Int.mul_assoc, Int.mul_comm (G.adj u v) c, Int.mul_assoc])

theorem adj_symm_bilinear {n : Nat} {d : Int} (G : RegularGraph n d) (f g : Fin n → Int) :
    dot (matVec G f) g = dot f (matVec G g) := by
  unfold dot matVec
  have hL : sumFin n (fun u => sumFin n (fun v => G.adj u v * f v) * g u) =
      sumFin n (fun u => sumFin n (fun v => G.adj u v * f v * g u)) :=
    sumFin_ext (fun u => (sumFin_scale_right (g u) (fun v => G.adj u v * f v)).symm)
  have hR : sumFin n (fun v => f v * sumFin n (fun u => G.adj v u * g u)) =
      sumFin n (fun v => sumFin n (fun u => f v * (G.adj v u * g u))) :=
    sumFin_ext (fun v => (sumFin_scale (f v) (fun u => G.adj v u * g u)).symm)
  rw [hL, hR, sumFin_swap]
  exact sumFin_ext (fun v => sumFin_ext (fun u => by
    rw [G.symm u v, Int.mul_comm (G.adj v u) (f v), Int.mul_assoc]))

theorem adj_preserves_sum {n : Nat} {d : Int} (G : RegularGraph n d) (f : Fin n → Int) :
    sumFin n (matVec G f) = d * sumFin n f := by
  have h1 : sumFin n (matVec G f) = dot (matVec G f) (fun _ => 1) := by
    rw [dot_const_right, Int.mul_one]
  rw [h1, adj_symm_bilinear, adj_const_eigenvector, dot_const_right, Int.mul_comm]

/-- Subspace `1^perp` is invariant under `A`. -/
theorem adj_preserves_orth {n : Nat} {d : Int} (G : RegularGraph n d) {f : Fin n → Int}
    (hf : sumFin n f = 0) : sumFin n (matVec G f) = 0 := by
  rw [adj_preserves_sum, hf, Int.mul_zero]

theorem lap_const_zero {n : Nat} {d : Int} (G : RegularGraph n d) (c : Int) :
    lapVec G (fun _ => c) = fun _ => 0 := by
  funext u
  dsimp only [lapVec]
  rw [matVec_const]
  omega

theorem lap_add {n : Nat} {d : Int} (G : RegularGraph n d) (f g : Fin n → Int) :
    lapVec G (fun u => f u + g u) = fun u => lapVec G f u + lapVec G g u := by
  funext u
  dsimp only [lapVec]
  rw [matVec_add]
  dsimp only
  rw [Int.mul_add]
  omega

theorem lap_sub {n : Nat} {d : Int} (G : RegularGraph n d) (f g : Fin n → Int) :
    lapVec G (fun u => f u - g u) = fun u => lapVec G f u - lapVec G g u := by
  funext u
  dsimp only [lapVec]
  rw [matVec_sub]
  dsimp only
  rw [Int.mul_sub]
  omega

theorem lap_scale {n : Nat} {d : Int} (G : RegularGraph n d) (c : Int) (f : Fin n → Int) :
    lapVec G (fun u => c * f u) = fun u => c * lapVec G f u := by
  funext u
  unfold lapVec
  rw [matVec_scale, Int.mul_sub, ← Int.mul_assoc, Int.mul_comm d c, Int.mul_assoc]

theorem lap_symm_bilinear {n : Nat} {d : Int} (G : RegularGraph n d) (f g : Fin n → Int) :
    dot f (lapVec G g) = dot (lapVec G f) g := by
  have h1 : dot f (lapVec G g) = d * dot f g - dot f (matVec G g) := by
    unfold lapVec
    rw [dot_sub_right, dot_scale_right]
  have h2 : dot (lapVec G f) g = d * dot f g - dot (matVec G f) g := by
    unfold lapVec
    rw [dot_sub_left, dot_scale_left]
  rw [h1, h2, adj_symm_bilinear]

theorem lap_preserves_orth {n : Nat} {d : Int} (G : RegularGraph n d) (f : Fin n → Int) :
    sumFin n (lapVec G f) = 0 := by
  unfold lapVec
  rw [sumFin_sub, sumFin_scale, adj_preserves_sum]
  omega

/-- Exact Laplacian quadratic form identity: `2 <f, L f> = sum_{u,v} A(u,v) (f(u) - f(v))^2`. -/
theorem lap_quad_form_identity {n : Nat} {d : Int} (G : RegularGraph n d) (f : Fin n → Int) :
    2 * dot f (lapVec G f) =
      sumFin n (fun u => sumFin n (fun v => G.adj u v * ((f u - f v) * (f u - f v)))) := by
  have hexp : ∀ u v : Fin n,
      G.adj u v * ((f u - f v) * (f u - f v)) =
        G.adj u v * (f u * f u) - 2 * (G.adj u v * f u * f v) + G.adj u v * (f v * f v) := by
    intro u v
    have hsq : (f u - f v) * (f u - f v) = f u * f u - 2 * (f u * f v) + f v * f v := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm (f v) (f u)]
      omega
    rw [hsq, Int.mul_add, Int.mul_sub, ← Int.mul_assoc (G.adj u v) 2 (f u * f v),
        Int.mul_comm (G.adj u v) 2, Int.mul_assoc 2 (G.adj u v) (f u * f v),
        ← Int.mul_assoc (G.adj u v) (f u) (f v)]
  rw [sumFin_ext (fun u => sumFin_ext (fun v => hexp u v))]
  rw [sumFin_ext (fun u => sumFin_add _ _), sumFin_add]
  rw [sumFin_ext (fun u => sumFin_sub _ _), sumFin_sub]
  have hA : sumFin n (fun u => sumFin n (fun v => G.adj u v * (f u * f u))) = d * normSq f := by
    have step : ∀ u : Fin n, sumFin n (fun v => G.adj u v * (f u * f u)) = d * (f u * f u) := by
      intro u
      rw [sumFin_scale_right, G.row_sum u]
    rw [sumFin_ext step, sumFin_scale]
    rfl
  have hC : sumFin n (fun u => sumFin n (fun v => G.adj u v * (f v * f v))) = d * normSq f := by
    rw [sumFin_swap]
    have step : ∀ v : Fin n, sumFin n (fun u => G.adj u v * (f v * f v)) = d * (f v * f v) := by
      intro v
      rw [sumFin_scale_right, regular_col_sum G v]
    rw [sumFin_ext step, sumFin_scale]
    rfl
  have hB : sumFin n (fun u => sumFin n (fun v => 2 * (G.adj u v * f u * f v))) =
      2 * dot f (matVec G f) := by
    have step : ∀ u : Fin n,
        sumFin n (fun v => 2 * (G.adj u v * f u * f v)) = 2 * (f u * matVec G f u) := by
      intro u
      rw [sumFin_scale]
      congr 1
      unfold matVec
      rw [← sumFin_scale]
      exact sumFin_ext (fun v => by
        rw [Int.mul_comm (G.adj u v) (f u), Int.mul_assoc])
    rw [sumFin_ext step, sumFin_scale]
    rfl
  rw [hA, hB, hC]
  have hL : dot f (lapVec G f) = d * normSq f - dot f (matVec G f) := by
    unfold lapVec
    rw [dot_sub_right, dot_scale_right]
    rfl
  rw [hL]
  omega

/-- Graph Laplacian is positive semidefinite: `0 <= <f, L f>`. -/
theorem lap_quad_form_nonneg {n : Nat} {d : Int} (G : RegularGraph n d) (f : Fin n → Int) :
    0 ≤ dot f (lapVec G f) := by
  have h := lap_quad_form_identity G f
  have hnn : 0 ≤ sumFin n (fun u => sumFin n (fun v =>
      G.adj u v * ((f u - f v) * (f u - f v)))) :=
    sumFin_nonneg (fun u => sumFin_nonneg (fun v =>
      Int.mul_nonneg (G.nonneg u v) (mul_self_nonneg _)))
  omega

theorem lap_quad_form_orth_invariance {n : Nat} {d : Int} (G : RegularGraph n d)
    (f : Fin n → Int) (c : Int) :
    dot (fun u => f u - c) (lapVec G (fun u => f u - c)) = dot f (lapVec G f) := by
  have h1 : lapVec G (fun u => f u - c) = lapVec G f := by
    funext u
    rw [lap_sub, lap_const_zero]
    dsimp only
    omega
  rw [h1, dot_sub_left]
  have h2 : dot (fun _ => c) (lapVec G f) = 0 := by
    rw [dot_const_left, lap_preserves_orth, Int.mul_zero]
  omega

-- ============================================================================
-- Section 4: Subset Indicators & Exact Expander Mixing Lemma (EML)
-- ============================================================================

def ind {n : Nat} (A : Fin n → Bool) : Fin n → Int :=
  fun u => if A u then 1 else 0

def card {n : Nat} (A : Fin n → Bool) : Int :=
  sumFin n (ind A)

def edgesBetween {n : Nat} {d : Int} (G : RegularGraph n d) (A B : Fin n → Bool) : Int :=
  dot (ind A) (matVec G (ind B))

theorem ind_sq {n : Nat} (A : Fin n → Bool) (u : Fin n) :
    ind A u * ind A u = ind A u := by
  unfold ind
  cases A u <;> rfl

theorem ind_nonneg {n : Nat} (A : Fin n → Bool) (u : Fin n) : 0 ≤ ind A u := by
  unfold ind
  cases A u <;> omega

theorem ind_le_one {n : Nat} (A : Fin n → Bool) (u : Fin n) : ind A u ≤ 1 := by
  unfold ind
  cases A u <;> omega

theorem card_nonneg {n : Nat} (A : Fin n → Bool) : 0 ≤ card A :=
  sumFin_nonneg (ind_nonneg A)

theorem card_le_n {n : Nat} (A : Fin n → Bool) : card A ≤ (n : Int) := by
  unfold card
  have h := sumFin_mono (ind_le_one A)
  rw [sumFin_const, Int.mul_one] at h
  exact h

theorem normSq_ind {n : Nat} (A : Fin n → Bool) : normSq (ind A) = card A := by
  unfold normSq dot card
  exact sumFin_ext (ind_sq A)

theorem edgesBetween_symm {n : Nat} {d : Int} (G : RegularGraph n d) (A B : Fin n → Bool) :
    edgesBetween G A B = edgesBetween G B A := by
  unfold edgesBetween
  rw [← adj_symm_bilinear, dot_comm]

theorem edgesBetween_nonneg {n : Nat} {d : Int} (G : RegularGraph n d) (A B : Fin n → Bool) :
    0 ≤ edgesBetween G A B := by
  unfold edgesBetween dot matVec
  exact sumFin_nonneg (fun u =>
    Int.mul_nonneg (ind_nonneg A u)
      (sumFin_nonneg (fun v => Int.mul_nonneg (G.nonneg u v) (ind_nonneg B v))))

/-- Exact orthogonal norm-squared of indicator vector: `||N * 1_A - |A| * 1||^2 = N * |A| * (N - |A|)`. -/
theorem orthPart_ind_normSq {n : Nat} (A : Fin n → Bool) :
    normSq (orthPart (ind A)) = (n : Int) * (card A * ((n : Int) - card A)) := by
  rw [orthPart_normSq, normSq_ind]
  change (n : Int) * ((n : Int) * card A - card A * card A) =
    (n : Int) * (card A * ((n : Int) - card A))
  rw [Int.mul_sub (card A) (n : Int) (card A), Int.mul_comm (card A) (n : Int)]

theorem orthPart_ind_normSq_le {n : Nat} (A : Fin n → Bool) :
    normSq (orthPart (ind A)) ≤ ((n : Int) * (n : Int)) * card A := by
  rw [orthPart_ind_normSq]
  have h0 : 0 ≤ card A := card_nonneg A
  have hn : 0 ≤ (n : Int) := Int.natCast_nonneg n
  have h1 : (n : Int) - card A ≤ (n : Int) := by omega
  have h2 : card A * ((n : Int) - card A) ≤ card A * (n : Int) :=
    Int.mul_le_mul_of_nonneg_left h1 h0
  have h3 : (n : Int) * (card A * ((n : Int) - card A)) ≤ (n : Int) * (card A * (n : Int)) :=
    Int.mul_le_mul_of_nonneg_left h2 hn
  have h4 : (n : Int) * (card A * (n : Int)) = ((n : Int) * (n : Int)) * card A := by
    rw [Int.mul_comm (card A) (n : Int), ← Int.mul_assoc]
  omega

/-- Exact bilinear decomposition of `e(A, B)` into uniform term `d*|A|*|B|/N` + orthogonal spectral residual. -/
theorem edgesBetween_orth_identity {n : Nat} {d : Int} (G : RegularGraph n d) (A B : Fin n → Bool) :
    (n : Int) * ((n : Int) * edgesBetween G A B - d * card A * card B) =
      dot (orthPart (ind A)) (matVec G (orthPart (ind B))) := by
  have horthB : matVec G (orthPart (ind B)) =
      fun u => (n : Int) * matVec G (ind B) u - d * card B := by
    funext u
    unfold orthPart
    rw [matVec_sub, matVec_scale]
    dsimp only
    rw [matVec_const]
    rfl
  rw [horthB]
  unfold orthPart
  rw [dot_sub_right, dot_scale_right, dot_sub_left, dot_scale_left, dot_const_left,
      adj_preserves_sum, dot_sub_left, dot_scale_left, dot_const_right, dot_const_right,
      sumFin_const]
  change (n : Int) * ((n : Int) * edgesBetween G A B - d * card A * card B) =
    (n : Int) * ((n : Int) * edgesBetween G A B - card A * (d * card B)) -
      ((n : Int) * (card A * (d * card B)) - (n : Int) * card A * (d * card B))
  have hcd : card A * (d * card B) = d * card A * card B := by
    rw [← Int.mul_assoc, Int.mul_comm (card A) d]
  rw [Int.mul_assoc (n : Int) (card A) (d * card B), hcd]
  omega

/-- Spectral operator-norm bound on `1^perp`: `||A x||^2 <= mu^2 ||x||^2` for all `x` with `sum x = 0`. -/
def SpectralBound {n : Nat} {d : Int} (G : RegularGraph n d) (mu : Int) : Prop :=
  0 ≤ mu ∧ ∀ x : Fin n → Int, sumFin n x = 0 → normSq (matVec G x) ≤ (mu * mu) * normSq x

theorem spectral_bilinear_sq_bound {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hspec : SpectralBound G mu) {x y : Fin n → Int} (hy : sumFin n y = 0) :
    dot x (matVec G y) * dot x (matVec G y) ≤ (mu * mu) * (normSq x * normSq y) := by
  have hcs := cauchy_schwarz_int x (matVec G y)
  have hny := hspec.2 y hy
  have hnx : 0 ≤ normSq x := normSq_nonneg x
  have hmul : normSq x * normSq (matVec G y) ≤ normSq x * ((mu * mu) * normSq y) :=
    Int.mul_le_mul_of_nonneg_left hny hnx
  have hre : normSq x * ((mu * mu) * normSq y) = (mu * mu) * (normSq x * normSq y) := by
    rw [← Int.mul_assoc, Int.mul_comm (normSq x) (mu * mu), Int.mul_assoc]
  exact Int.le_trans hcs (by rw [← hre]; exact hmul)

/-- **Tight Expander Mixing Lemma (Squared Integer Form)**:
    `(N * e(A, B) - d * |A| * |B|)^2 <= mu^2 * |A| * (N - |A|) * |B| * (N - |B|)`. -/
theorem expander_mixing_lemma_tight {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hn : 0 < n) (hspec : SpectralBound G mu) (A B : Fin n → Bool) :
    ((n : Int) * edgesBetween G A B - d * card A * card B) *
      ((n : Int) * edgesBetween G A B - d * card A * card B) ≤
      (mu * mu) * ((card A * ((n : Int) - card A)) * (card B * ((n : Int) - card B))) := by
  let D : Int := (n : Int) * edgesBetween G A B - d * card A * card B
  have hid := edgesBetween_orth_identity G A B
  have hsb := spectral_bilinear_sq_bound G hspec (x := orthPart (ind A)) (orthPart_sum_zero (ind B))
  rw [← hid, orthPart_ind_normSq A, orthPart_ind_normSq B] at hsb
  have hL : ((n : Int) * D) * ((n : Int) * D) = ((n : Int) * (n : Int)) * (D * D) := by
    rw [Int.mul_assoc, ← Int.mul_assoc D (n : Int) D, Int.mul_comm D (n : Int),
        Int.mul_assoc (n : Int) D D, ← Int.mul_assoc]
  have hR : (mu * mu) * (((n : Int) * (card A * ((n : Int) - card A))) *
      ((n : Int) * (card B * ((n : Int) - card B)))) =
      ((n : Int) * (n : Int)) *
        ((mu * mu) * ((card A * ((n : Int) - card A)) * (card B * ((n : Int) - card B)))) := by
    let X : Int := card A * ((n : Int) - card A)
    let Y : Int := card B * ((n : Int) - card B)
    show (mu * mu) * (((n : Int) * X) * ((n : Int) * Y)) =
      ((n : Int) * (n : Int)) * ((mu * mu) * (X * Y))
    rw [Int.mul_assoc (n : Int) X ((n : Int) * Y),
        ← Int.mul_assoc X (n : Int) Y, Int.mul_comm X (n : Int),
        Int.mul_assoc (n : Int) X Y, ← Int.mul_assoc (n : Int) (n : Int) (X * Y),
        ← Int.mul_assoc (mu * mu) ((n : Int) * (n : Int)) (X * Y),
        Int.mul_comm (mu * mu) ((n : Int) * (n : Int)), Int.mul_assoc]
  change ((n : Int) * D) * ((n : Int) * D) ≤ _ at hsb
  rw [hL, hR] at hsb
  have hn2 : (0 : Int) < (n : Int) * (n : Int) := by
    have hnpos : (0 : Int) < (n : Int) := by omega
    exact Int.mul_pos hnpos hnpos
  exact Int.le_of_mul_le_mul_left hsb hn2

/-- **Standard Expander Mixing Lemma**:
    `(N * e(A, B) - d * |A| * |B|)^2 <= N^2 * mu^2 * |A| * |B|`. -/
theorem expander_mixing_lemma {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hn : 0 < n) (hspec : SpectralBound G mu) (A B : Fin n → Bool) :
    ((n : Int) * edgesBetween G A B - d * card A * card B) *
      ((n : Int) * edgesBetween G A B - d * card A * card B) ≤
      ((n : Int) * (n : Int)) * ((mu * mu) * (card A * card B)) := by
  have ht := expander_mixing_lemma_tight G hn hspec A B
  have ha0 : 0 ≤ card A := card_nonneg A
  have hb0 : 0 ≤ card B := card_nonneg B
  have haN : 0 ≤ (n : Int) - card A := by have := card_le_n A; omega
  have hbN : 0 ≤ (n : Int) - card B := by have := card_le_n B; omega
  have hA : card A * ((n : Int) - card A) ≤ card A * (n : Int) :=
    Int.mul_le_mul_of_nonneg_left (by omega) ha0
  have hB : card B * ((n : Int) - card B) ≤ card B * (n : Int) :=
    Int.mul_le_mul_of_nonneg_left (by omega) hb0
  have hAB : (card A * ((n : Int) - card A)) * (card B * ((n : Int) - card B)) ≤
      (card A * (n : Int)) * (card B * (n : Int)) :=
    mul_le_mul_nonneg (Int.mul_nonneg ha0 haN) (Int.mul_nonneg hb0 hbN) hA hB
  have hmu2 : 0 ≤ mu * mu := mul_self_nonneg mu
  have hstep := Int.mul_le_mul_of_nonneg_left hAB hmu2
  have hre : (mu * mu) * ((card A * (n : Int)) * (card B * (n : Int))) =
      ((n : Int) * (n : Int)) * ((mu * mu) * (card A * card B)) := by
    rw [Int.mul_assoc (card A) (n : Int) (card B * (n : Int)),
        ← Int.mul_assoc (n : Int) (card B) (n : Int), Int.mul_comm (n : Int) (card B),
        Int.mul_assoc (card B) (n : Int) (n : Int),
        ← Int.mul_assoc (card A) (card B) ((n : Int) * (n : Int)),
        Int.mul_comm (card A * card B) ((n : Int) * (n : Int)),
        ← Int.mul_assoc (mu * mu) ((n : Int) * (n : Int)) (card A * card B),
        Int.mul_comm (mu * mu) ((n : Int) * (n : Int)), Int.mul_assoc]
  exact Int.le_trans ht (by rw [← hre]; exact hstep)

theorem eml_empty_left {n : Nat} {d : Int} (G : RegularGraph n d) (B : Fin n → Bool) :
    edgesBetween G (fun _ => false) B = 0 := by
  unfold edgesBetween dot ind
  simpa using sumFin_zero n

theorem eml_empty_right {n : Nat} {d : Int} (G : RegularGraph n d) (A : Fin n → Bool) :
    edgesBetween G A (fun _ => false) = 0 := by
  rw [edgesBetween_symm, eml_empty_left]

theorem eml_full_left {n : Nat} {d : Int} (G : RegularGraph n d) (B : Fin n → Bool) :
    edgesBetween G (fun _ => true) B = d * card B := by
  have h1 : ind (fun _ : Fin n => true) = fun _ => 1 := by
    funext u; rfl
  unfold edgesBetween card
  rw [h1, dot_const_left, Int.one_mul, adj_preserves_sum]

theorem eml_zero_mu_exact {n : Nat} {d : Int} (G : RegularGraph n d)
    (hn : 0 < n) (hspec : SpectralBound G 0) (A B : Fin n → Bool) :
    (n : Int) * edgesBetween G A B = d * card A * card B := by
  have h := expander_mixing_lemma G hn hspec A B
  simp only [Int.zero_mul, Int.mul_zero] at h
  have hnn := mul_self_nonneg ((n : Int) * edgesBetween G A B - d * card A * card B)
  have heq : ((n : Int) * edgesBetween G A B - d * card A * card B) *
      ((n : Int) * edgesBetween G A B - d * card A * card B) = 0 := by omega
  cases Int.mul_eq_zero.mp heq with
  | inl h0 => omega
  | inr h0 => omega

theorem eml_monotone_in_mu {n : Nat} {d : Int} (G : RegularGraph n d) {mu1 mu2 : Int}
    (h1 : SpectralBound G mu1) (hle : mu1 ≤ mu2) : SpectralBound G mu2 := by
  refine ⟨Int.le_trans h1.1 hle, fun x hx => ?_⟩
  have hsq : mu1 * mu1 ≤ mu2 * mu2 := mul_le_mul_nonneg h1.1 h1.1 hle hle
  exact Int.le_trans (h1.2 x hx) (Int.mul_le_mul_of_nonneg_right hsq (normSq_nonneg x))

-- ============================================================================
-- Section 5: Cheeger / Spectral-Gap Conductance Bound (`1 - lambda_2 <= 2 h(G)`)
-- ============================================================================

def compl (S : Fin n → Bool) : Fin n → Bool := fun u => !(S u)

theorem ind_compl {n : Nat} (S : Fin n → Bool) (u : Fin n) :
    ind (compl S) u = 1 - ind S u := by
  unfold ind compl
  cases S u <;> rfl

theorem card_compl {n : Nat} (S : Fin n → Bool) :
    card (compl S) = (n : Int) - card S := by
  unfold card
  rw [sumFin_ext (ind_compl S), sumFin_sub, sumFin_const, Int.mul_one]

/-- Cut edges `e(S, S^c)` leaving subset `S`. -/
def cutEdges {n : Nat} {d : Int} (G : RegularGraph n d) (S : Fin n → Bool) : Int :=
  edgesBetween G S (compl S)

theorem cutEdges_nonneg {n : Nat} {d : Int} (G : RegularGraph n d) (S : Fin n → Bool) :
    0 ≤ cutEdges G S := edgesBetween_nonneg G S (compl S)

theorem cutEdges_symm {n : Nat} {d : Int} (G : RegularGraph n d) (S : Fin n → Bool) :
    cutEdges G (compl S) = cutEdges G S := by
  unfold cutEdges
  have hcc : compl (compl S) = S := by
    funext u; unfold compl; cases S u <;> rfl
  rw [hcc, edgesBetween_symm]

/-- Exact identity: `<1_S, L 1_S> = e(S, S^c)`. -/
theorem lap_quad_ind_eq_cutEdges {n : Nat} {d : Int} (G : RegularGraph n d) (S : Fin n → Bool) :
    dot (ind S) (lapVec G (ind S)) = cutEdges G S := by
  unfold cutEdges edgesBetween
  have h1 : matVec G (ind (compl S)) = fun u => d - matVec G (ind S) u := by
    funext u
    have hsplit : ind (compl S) = fun v => 1 - ind S v := funext (ind_compl S)
    rw [hsplit, matVec_sub]
    dsimp only
    rw [matVec_const, Int.mul_one]
  rw [h1, dot_sub_right, dot_const_right, Int.mul_comm (sumFin n (ind S)) d]
  unfold lapVec
  rw [dot_sub_right, dot_scale_right]
  have hns : dot (ind S) (ind S) = sumFin n (ind S) := normSq_ind S
  rw [hns]

/-- Scaled orthogonal cut-indicator quadratic form: `<orth(1_S), L orth(1_S)> = N^2 * e(S, S^c)`. -/
theorem lap_quad_orth_ind_eq_cutEdges {n : Nat} {d : Int} (G : RegularGraph n d) (S : Fin n → Bool) :
    dot (orthPart (ind S)) (lapVec G (orthPart (ind S))) =
      ((n : Int) * (n : Int)) * cutEdges G S := by
  unfold orthPart
  rw [lap_quad_form_orth_invariance G (fun u => (n : Int) * ind S u) (sumFin n (ind S))]
  rw [lap_scale, dot_scale_left, dot_scale_right, Int.mul_assoc, lap_quad_ind_eq_cutEdges]

/-- Spectral-gap lower bound on `L` restricted to `1^perp`:
    `(d - mu2) * ||x||^2 <= <x, L x>` for all `x` with `sum x = 0`. -/
def SpectralGapLower {n : Nat} {d : Int} (G : RegularGraph n d) (mu2 : Int) : Prop :=
  ∀ x : Fin n → Int, sumFin n x = 0 → (d - mu2) * normSq x ≤ dot x (lapVec G x)

/-- Spectral operator bound `SpectralBound G mu` implies `SpectralGapLower G mu`. -/
theorem spectral_bound_implies_gap_lower {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hspec : SpectralBound G mu) : SpectralGapLower G mu := by
  intro x hx
  have hcs := spectral_bilinear_sq_bound G hspec (x := x) hx
  have hle : dot x (matVec G x) ≤ mu * normSq x := by
    have hnn : 0 ≤ mu * normSq x := Int.mul_nonneg hspec.1 (normSq_nonneg x)
    have hsq : (mu * normSq x) * (mu * normSq x) = (mu * mu) * (normSq x * normSq x) := by
      rw [Int.mul_assoc, ← Int.mul_assoc (normSq x) mu (normSq x), Int.mul_comm (normSq x) mu,
          Int.mul_assoc mu (normSq x) (normSq x), ← Int.mul_assoc]
    exact le_of_sq_le_sq hnn (by rw [hsq]; exact hcs)
  have hL : dot x (lapVec G x) = d * normSq x - dot x (matVec G x) := by
    unfold lapVec
    rw [dot_sub_right, dot_scale_right]
    rfl
  rw [hL, Int.sub_mul]
  omega

/-- **Exact Cut-Edge Expansion Lower Bound**:
    `(d - mu2) * |S| * (N - |S|) <= N * e(S, S^c)`. -/
theorem cut_expansion_lower_bound {n : Nat} {d : Int} (G : RegularGraph n d) {mu2 : Int}
    (hn : 0 < n) (hgap : SpectralGapLower G mu2) (S : Fin n → Bool) :
    (d - mu2) * (card S * ((n : Int) - card S)) ≤ (n : Int) * cutEdges G S := by
  have h := hgap (orthPart (ind S)) (orthPart_sum_zero (ind S))
  rw [orthPart_ind_normSq S, lap_quad_orth_ind_eq_cutEdges G S] at h
  have hL : (d - mu2) * ((n : Int) * (card S * ((n : Int) - card S))) =
      (n : Int) * ((d - mu2) * (card S * ((n : Int) - card S))) := by
    rw [← Int.mul_assoc, Int.mul_comm (d - mu2) (n : Int), Int.mul_assoc]
  have hR : ((n : Int) * (n : Int)) * cutEdges G S = (n : Int) * ((n : Int) * cutEdges G S) := by
    rw [Int.mul_assoc]
  rw [hL, hR] at h
  exact Int.le_of_mul_le_mul_left h (by omega : (0 : Int) < (n : Int))

/-- **Cheeger Conductance Bound (Easy Cheeger Inequality `1 - lambda_2 <= 2 * h(S)`)**:
    For every cut `S` with `2 * |S| <= N` and `mu2 <= d`,
    `(d - mu2) * |S| <= 2 * e(S, S^c)`, equivalently `(1 - mu2/d) <= 2 * (e(S, S^c) / (d * |S|))`. -/
theorem cheeger_easy_inequality {n : Nat} {d : Int} (G : RegularGraph n d) {mu2 : Int}
    (hn : 0 < n) (hgap : SpectralGapLower G mu2) (hmu : mu2 ≤ d)
    (S : Fin n → Bool) (hhalf : 2 * card S ≤ (n : Int)) :
    (d - mu2) * card S ≤ 2 * cutEdges G S := by
  have hcut := cut_expansion_lower_bound G hn hgap S
  have h1 : (n : Int) ≤ 2 * ((n : Int) - card S) := by omega
  have hpos : 0 ≤ (d - mu2) * card S := Int.mul_nonneg (by omega) (card_nonneg S)
  have h2 : (n : Int) * ((d - mu2) * card S) ≤ (2 * ((n : Int) - card S)) * ((d - mu2) * card S) :=
    Int.mul_le_mul_of_nonneg_right h1 hpos
  have hre : (2 * ((n : Int) - card S)) * ((d - mu2) * card S) =
      2 * ((d - mu2) * (card S * ((n : Int) - card S))) := by
    rw [Int.mul_assoc 2, Int.mul_comm ((n : Int) - card S) ((d - mu2) * card S),
        Int.mul_assoc (d - mu2) (card S) ((n : Int) - card S)]
  have h3 : 2 * ((d - mu2) * (card S * ((n : Int) - card S))) ≤ 2 * ((n : Int) * cutEdges G S) :=
    Int.mul_le_mul_of_nonneg_left hcut (by omega)
  have h4 : (n : Int) * ((d - mu2) * card S) ≤ (n : Int) * (2 * cutEdges G S) := by
    rw [← hre] at h3
    have hswap : 2 * ((n : Int) * cutEdges G S) = (n : Int) * (2 * cutEdges G S) := by
      rw [← Int.mul_assoc, Int.mul_comm 2 (n : Int), Int.mul_assoc]
    rw [hswap] at h3
    exact Int.le_trans h2 h3
  exact Int.le_of_mul_le_mul_left h4 (by omega : (0 : Int) < (n : Int))

/-- Volume-normalized Cheeger inequality: `(d - mu2) * (d * |S|) <= 2 * d * e(S, S^c)`. -/
theorem cheeger_volume_form {n : Nat} {d : Int} (G : RegularGraph n d) {mu2 : Int}
    (hn : 0 < n) (hgap : SpectralGapLower G mu2) (hmu : mu2 ≤ d)
    (S : Fin n → Bool) (hhalf : 2 * card S ≤ (n : Int)) :
    (d - mu2) * (d * card S) ≤ 2 * d * cutEdges G S := by
  have hd : 0 ≤ d := regular_degree_nonneg G hn
  have hch := cheeger_easy_inequality G hn hgap hmu S hhalf
  have hmul := Int.mul_le_mul_of_nonneg_left hch hd
  have hL : d * ((d - mu2) * card S) = (d - mu2) * (d * card S) := by
    rw [← Int.mul_assoc, Int.mul_comm d (d - mu2), Int.mul_assoc]
  have hR : d * (2 * cutEdges G S) = 2 * d * cutEdges G S := by
    rw [← Int.mul_assoc, Int.mul_comm d 2]
  rw [hL, hR] at hmul
  exact hmul

/-- **Coset/Community Partition Obstruction**: If `2 * cutEdges G S < (d - mu2) * |S|`,
    then `G` cannot have spectral gap `d - mu2` (no low-conductance communities exist in an expander). -/
theorem no_low_conductance_community {n : Nat} {d : Int} (G : RegularGraph n d) {mu2 : Int}
    (hn : 0 < n) (hgap : SpectralGapLower G mu2) (hmu : mu2 ≤ d)
    (S : Fin n → Bool) (hhalf : 2 * card S ≤ (n : Int)) :
    ¬ (2 * cutEdges G S < (d - mu2) * card S) := by
  have h := cheeger_easy_inequality G hn hgap hmu S hhalf
  omega

-- ============================================================================
-- Section 6: S3-Relation Dense Subgraph Edge-Count Cap
-- ============================================================================

/-- **S3-Relation Squared Discrepancy Cap**:
    `(N * e(B, B) - d * |B|^2)^2 <= N^2 * mu^2 * |B|^2`. -/
theorem s3_subgraph_edge_sq_cap {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hn : 0 < n) (hspec : SpectralBound G mu) (B : Fin n → Bool) :
    ((n : Int) * edgesBetween G B B - d * card B * card B) *
      ((n : Int) * edgesBetween G B B - d * card B * card B) ≤
      ((n : Int) * mu * card B) * ((n : Int) * mu * card B) := by
  have h := expander_mixing_lemma G hn hspec B B
  have hre : ((n : Int) * (n : Int)) * ((mu * mu) * (card B * card B)) =
      ((n : Int) * mu * card B) * ((n : Int) * mu * card B) := by
    let N : Int := (n : Int)
    let b : Int := card B
    show (N * N) * ((mu * mu) * (b * b)) = (N * mu * b) * (N * mu * b)
    have s1 : (N * mu * b) * (N * mu * b) = (N * mu) * (N * mu) * (b * b) := by
      rw [Int.mul_assoc (N * mu) b (N * mu * b), ← Int.mul_assoc b (N * mu) b,
          Int.mul_comm b (N * mu), Int.mul_assoc (N * mu) b b, ← Int.mul_assoc]
    have s2 : (N * mu) * (N * mu) = (N * N) * (mu * mu) := by
      rw [Int.mul_assoc N mu (N * mu), ← Int.mul_assoc mu N mu, Int.mul_comm mu N,
          Int.mul_assoc N mu mu, ← Int.mul_assoc]
    rw [s1, s2, ← Int.mul_assoc (N * N) (mu * mu) (b * b)]
  rw [hre] at h
  exact h

/-- **S3-Relation Subgraph Linear Edge-Count Cap**:
    `N * e(B, B) <= d * |B|^2 + N * mu * |B|` (forbids super-random dense `S_3` clusters!). -/
theorem s3_subgraph_edge_cap {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hn : 0 < n) (hspec : SpectralBound G mu) (B : Fin n → Bool) :
    (n : Int) * edgesBetween G B B ≤ d * card B * card B + (n : Int) * mu * card B := by
  have hsq := s3_subgraph_edge_sq_cap G hn hspec B
  have hnn : 0 ≤ (n : Int) * mu * card B :=
    Int.mul_nonneg (Int.mul_nonneg (Int.natCast_nonneg n) hspec.1) (card_nonneg B)
  have hle := le_of_sq_le_sq hnn hsq
  omega

/-- **S3-Relation Subgraph Edge-Count Lower Cap**:
    `d * |B|^2 - N * mu * |B| <= N * e(B, B)`. -/
theorem s3_subgraph_edge_lower_cap {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hn : 0 < n) (hspec : SpectralBound G mu) (B : Fin n → Bool) :
    d * card B * card B - (n : Int) * mu * card B ≤ (n : Int) * edgesBetween G B B := by
  have hsq := s3_subgraph_edge_sq_cap G hn hspec B
  have hnn : 0 ≤ (n : Int) * mu * card B :=
    Int.mul_nonneg (Int.mul_nonneg (Int.natCast_nonneg n) hspec.1) (card_nonneg B)
  have hle := neg_le_of_sq_le_sq hnn hsq
  omega

/-- **Tight S3-Relation Subgraph Cap**:
    `N * e(B, B) <= d * |B|^2 + mu * |B| * (N - |B|)`. -/
theorem s3_subgraph_edge_cap_tight {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hn : 0 < n) (hspec : SpectralBound G mu) (B : Fin n → Bool) :
    (n : Int) * edgesBetween G B B ≤ d * card B * card B + mu * (card B * ((n : Int) - card B)) := by
  have ht := expander_mixing_lemma_tight G hn hspec B B
  let X : Int := card B * ((n : Int) - card B)
  have hre : (mu * mu) * (X * X) = (mu * X) * (mu * X) := by
    rw [Int.mul_assoc mu X (mu * X), ← Int.mul_assoc X mu X, Int.mul_comm X mu,
        Int.mul_assoc mu X X, ← Int.mul_assoc mu mu (X * X)]
  change _ ≤ (mu * mu) * (X * X) at ht
  rw [hre] at ht
  have hX : 0 ≤ X := Int.mul_nonneg (card_nonneg B) (by have := card_le_n B; omega)
  have hle : (n : Int) * edgesBetween G B B - d * card B * card B ≤ mu * (card B * ((n : Int) - card B)) :=
    le_of_sq_le_sq (Int.mul_nonneg hspec.1 hX) ht
  omega

/-- **Hoffman-Style Independent-Set Cap**:
    If `B` has `0` internal edges (`e(B, B) = 0`), then `d * |B| * |B| <= mu * |B| * (N - |B|)`. -/
theorem independent_set_cap {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hn : 0 < n) (hspec : SpectralBound G mu) (B : Fin n → Bool)
    (hindep : edgesBetween G B B = 0) :
    d * card B * card B ≤ mu * (card B * ((n : Int) - card B)) := by
  have ht := expander_mixing_lemma_tight G hn hspec B B
  rw [hindep, Int.mul_zero, Int.zero_sub] at ht
  let X : Int := card B * ((n : Int) - card B)
  have hre : (mu * mu) * (X * X) = (mu * X) * (mu * X) := by
    rw [Int.mul_assoc mu X (mu * X), ← Int.mul_assoc X mu X, Int.mul_comm X mu,
        Int.mul_assoc mu X X, ← Int.mul_assoc mu mu (X * X)]
  change _ ≤ (mu * mu) * (X * X) at ht
  rw [hre] at ht
  have hX : 0 ≤ X := Int.mul_nonneg (card_nonneg B) (by have := card_le_n B; omega)
  have hle : -(mu * (card B * ((n : Int) - card B))) ≤ -(d * card B * card B) :=
    neg_le_of_sq_le_sq (Int.mul_nonneg hspec.1 hX) ht
  omega

-- ============================================================================
-- Section 7: Symmetric r-Adding Cayley Walks on Z/NZ & Rapid L^2 Contraction
-- ============================================================================

/-- Symmetric shift indicator `S : Fin n → Bool` on `Z/NZ` (`S(s) = S(-s mod N)`). -/
structure SymmetricShiftSet (n : Nat) where
  mem : Fin n → Bool
  symm : ∀ s : Fin n, mem s = mem ⟨(n - s.val) % n, Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) s.isLt)⟩

/-- Symmetric Abelian Cayley adjacency entry on `Z/NZ`: `1` iff `(v - u) mod N in S`. -/
def cayleyEntry {n : Nat} (hn : 0 < n) (S : SymmetricShiftSet n) (u v : Fin n) : Int :=
  if S.mem ⟨(v.val + n - u.val) % n, Nat.mod_lt _ hn⟩ then 1 else 0

theorem mod_diff_neg {n : Nat} (hn : 0 < n) (u v : Fin n) :
    (n - (v.val + n - u.val) % n) % n = (u.val + n - v.val) % n := by
  have hu := u.isLt
  have hv := v.isLt
  by_cases h : u.val ≤ v.val
  · have h1 : (v.val + n - u.val) % n = v.val - u.val := by
      have : v.val + n - u.val = (v.val - u.val) + n := by omega
      rw [this, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
    rw [h1]
    by_cases heq : u.val = v.val
    · rw [heq, Nat.sub_self, Nat.sub_zero, Nat.add_sub_cancel_left, Nat.mod_self]
    · have h2 : n - (v.val - u.val) = u.val + n - v.val := by omega
      rw [h2]
  · have h1 : (v.val + n - u.val) % n = v.val + n - u.val :=
      Nat.mod_eq_of_lt (by omega)
    rw [h1]
    have h2 : n - (v.val + n - u.val) = u.val - v.val := by omega
    have h3 : (u.val + n - v.val) % n = u.val - v.val := by
      have : u.val + n - v.val = (u.val - v.val) + n := by omega
      rw [this, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
    rw [h2, h3, Nat.mod_eq_of_lt (by omega)]

theorem cayleyEntry_symm {n : Nat} (hn : 0 < n) (S : SymmetricShiftSet n) (u v : Fin n) :
    cayleyEntry hn S u v = cayleyEntry hn S v u := by
  unfold cayleyEntry
  have hs := S.symm ⟨(v.val + n - u.val) % n, Nat.mod_lt _ hn⟩
  have hmod := mod_diff_neg hn u v
  have hfin : (⟨(n - (v.val + n - u.val) % n) % n, Nat.mod_lt _ hn⟩ : Fin n) =
      ⟨(u.val + n - v.val) % n, Nat.mod_lt _ hn⟩ := Fin.ext hmod
  rw [hs, hfin]

theorem cayleyEntry_nonneg {n : Nat} (hn : 0 < n) (S : SymmetricShiftSet n) (u v : Fin n) :
    0 ≤ cayleyEntry hn S u v := by
  unfold cayleyEntry
  split <;> omega

/-- `t`-step iterated adjacency operator `A^t f` (integer-scaled version of `d^t * P^t f`). -/
def iterAdj {n : Nat} {d : Int} (G : RegularGraph n d) : Nat → (Fin n → Int) → (Fin n → Int)
  | 0, f => f
  | t + 1, f => matVec G (iterAdj G t f)

theorem iterAdj_zero {n : Nat} {d : Int} (G : RegularGraph n d) (f : Fin n → Int) :
    iterAdj G 0 f = f := rfl

theorem iterAdj_succ {n : Nat} {d : Int} (G : RegularGraph n d) (t : Nat) (f : Fin n → Int) :
    iterAdj G (t + 1) f = matVec G (iterAdj G t f) := rfl

/-- Uniform distribution `1` is stationary under every step of a symmetric `d`-regular walk. -/
theorem uniform_stationary {n : Nat} {d : Int} (G : RegularGraph n d) (t : Nat) :
    iterAdj G t (fun _ => 1) = fun _ => d ^ t := by
  induction t with
  | zero =>
    funext u; simp [iterAdj]
  | succ k ih =>
    funext u
    simp only [iterAdj, ih]
    rw [matVec_const, Int.pow_succ, Int.mul_comm]

/-- Conservation of total probability mass under `t`-step `d`-regular walk. -/
theorem iterAdj_preserves_sum {n : Nat} {d : Int} (G : RegularGraph n d) (t : Nat) (f : Fin n → Int) :
    sumFin n (iterAdj G t f) = (d ^ t) * sumFin n f := by
  induction t with
  | zero => simp [iterAdj]
  | succ k ih =>
    simp only [iterAdj]
    rw [adj_preserves_sum, ih, Int.pow_succ, Int.mul_comm (d ^ k) d, Int.mul_assoc]

/-- Zero-mean (`1^perp`) subspace is preserved for all `t >= 0`. -/
theorem iterAdj_preserves_orth {n : Nat} {d : Int} (G : RegularGraph n d) (t : Nat)
    {f : Fin n → Int} (hf : sumFin n f = 0) : sumFin n (iterAdj G t f) = 0 := by
  rw [iterAdj_preserves_sum, hf, Int.mul_zero]

theorem int_pow_nonneg {a : Int} (ha : 0 ≤ a) (t : Nat) : 0 ≤ a ^ t := by
  induction t with
  | zero => simp
  | succ k ih =>
    rw [Int.pow_succ]
    exact Int.mul_nonneg ih ha

theorem int_pow_mono {a b : Int} (ha : 0 ≤ a) (hle : a ≤ b) (t : Nat) : a ^ t ≤ b ^ t := by
  induction t with
  | zero => simp
  | succ k ih =>
    rw [Int.pow_succ, Int.pow_succ]
    exact mul_le_mul_nonneg (int_pow_nonneg ha k) ha ih hle

theorem int_pow_strict_lt {a b : Int} (ha : 0 ≤ a) (hlt : a < b) :
    ∀ t : Nat, 0 < t → a ^ t < b ^ t := by
  intro t ht
  induction t with
  | zero => omega
  | succ k ih =>
    cases k with
    | zero =>
      rw [Int.pow_one, Int.pow_one]
      exact hlt
    | succ m =>
      have hk := ih (Nat.succ_pos m)
      have hb : 0 < b := by omega
      have h1 : a ^ (m + 1) * a ≤ a ^ (m + 1) * b :=
        Int.mul_le_mul_of_nonneg_left (by omega) (int_pow_nonneg ha (m + 1))
      have h2 : a ^ (m + 1) * b < b ^ (m + 1) * b :=
        Int.mul_lt_mul_of_pos_right hk hb
      have hlt_prod : a ^ (m + 1) * a < b ^ (m + 1) * b := Int.lt_of_le_of_lt h1 h2
      simpa [Int.pow_succ] using hlt_prod

/-- **Exact `t`-Step `L^2` Spectral Contraction**:
    For every zero-mean `f` (`sum f = 0`), `||A^t f||^2 <= (mu^2)^t * ||f||^2`. -/
theorem iterAdj_l2_contraction {n : Nat} {d : Int} (G : RegularGraph n d) {mu : Int}
    (hspec : SpectralBound G mu) (t : Nat) {f : Fin n → Int} (hf : sumFin n f = 0) :
    normSq (iterAdj G t f) ≤ ((mu * mu) ^ t) * normSq f := by
  induction t with
  | zero => simp [iterAdj]
  | succ k ih =>
    simp only [iterAdj]
    have hstep := hspec.2 (iterAdj G k f) (iterAdj_preserves_orth G k hf)
    have hmu2 : 0 ≤ mu * mu := mul_self_nonneg mu
    have hmul := Int.mul_le_mul_of_nonneg_left ih hmu2
    rw [Int.pow_succ, Int.mul_comm ((mu * mu) ^ k) (mu * mu), Int.mul_assoc]
    exact Int.le_trans hstep hmul

/-- **Strict Mixing Advantage of Larger Spectral Gap**:
    If `0 <= mu_fast < mu_slow <= d`, then after every `t >= 1` steps,
    the `L^2` contraction factor satisfies `(mu_fast^2)^t < (mu_slow^2)^t`. -/
theorem spectral_gap_faster_contraction {mu_fast mu_slow : Int}
    (hf : 0 ≤ mu_fast) (hlt : mu_fast < mu_slow) {t : Nat} (ht : 0 < t) :
    (mu_fast * mu_fast) ^ t < (mu_slow * mu_slow) ^ t := by
  have hsq_lt : mu_fast * mu_fast < mu_slow * mu_slow := by
    have h1 : mu_fast * mu_fast ≤ mu_fast * mu_slow :=
      Int.mul_le_mul_of_nonneg_left (by omega) hf
    have h2 : mu_fast * mu_slow < mu_slow * mu_slow :=
      Int.mul_lt_mul_of_pos_right hlt (by omega)
    omega
  exact int_pow_strict_lt (mul_self_nonneg mu_fast) hsq_lt t ht

-- ============================================================================
-- Section 8: Rapid-Mixing Omega(sqrt(N)) Birthday Collision Floor
-- ============================================================================

def pairCount (T : Nat) : Nat := T * (T - 1) / 2

theorem two_mul_pairCount (T : Nat) : 2 * pairCount T = T * (T - 1) := by
  unfold pairCount
  have heven : 2 ∣ T * (T - 1) := by
    cases T with
    | zero => exact ⟨0, rfl⟩
    | succ k =>
      simp only [Nat.succ_sub_one]
      have hmod : k % 2 = 0 ∨ k % 2 = 1 := by omega
      cases hmod with
      | inl h0 =>
        refine ⟨(k + 1) * (k / 2), ?_⟩
        have hk : k = 2 * (k / 2) := by omega
        calc (k + 1) * k = (k + 1) * (2 * (k / 2)) := by rw [← hk]
          _ = 2 * ((k + 1) * (k / 2)) := by
              rw [← Nat.mul_assoc, Nat.mul_comm (k + 1) 2, Nat.mul_assoc]
      | inr h1 =>
        refine ⟨((k + 1) / 2) * k, ?_⟩
        have hk : k + 1 = 2 * ((k + 1) / 2) := by omega
        calc (k + 1) * k = (2 * ((k + 1) / 2)) * k := by rw [← hk]
          _ = 2 * (((k + 1) / 2) * k) := by rw [Nat.mul_assoc]
  exact Nat.mul_div_cancel' heven

theorem pairCount_zero : pairCount 0 = 0 := rfl

theorem pairCount_one : pairCount 1 = 0 := rfl

theorem pairCount_succ (T : Nat) : pairCount (T + 1) = pairCount T + T := by
  have h1 := two_mul_pairCount (T + 1)
  have h2 := two_mul_pairCount T
  cases T with
  | zero => rfl
  | succ k =>
    have hprod : (k + 2) * (k + 1) = (k + 1) * k + 2 * (k + 1) := by
      have s1 : (k + 2) * (k + 1) = k * (k + 1) + 2 * (k + 1) := Nat.add_mul k 2 (k + 1)
      rw [s1, Nat.mul_comm k (k + 1)]
    have h1' : 2 * pairCount (k + 1 + 1) = (k + 2) * (k + 1) := h1
    have h2' : 2 * pairCount (k + 1) = (k + 1) * k := h2
    omega

theorem pairCount_mono {T1 T2 : Nat} (h : T1 ≤ T2) : pairCount T1 ≤ pairCount T2 := by
  have h1 := two_mul_pairCount T1
  have h2 := two_mul_pairCount T2
  have h3 : T1 * (T1 - 1) ≤ T2 * (T2 - 1) :=
    Nat.mul_le_mul h (Nat.sub_le_sub_right h 1)
  omega

theorem two_mul_pairCount_lt_sq {T : Nat} (hT : 0 < T) : 2 * pairCount T < T * T := by
  rw [two_mul_pairCount]
  exact Nat.mul_lt_mul_of_pos_left (Nat.sub_lt hT (Nat.zero_lt_one)) hT

/-- **Birthday Sub-Sqrt Collision Cap (50% Threshold)**:
    For any `T` with `0 < T` and `T^2 <= N`, the union-bound collision numerator
    satisfies `2 * pairCount T < N` (so `Pr[collision] <= pairCount(T) / N < 1/2`). -/
theorem birthday_collision_below_half {T N : Nat} (hT : 0 < T) (hle : T * T ≤ N) :
    2 * pairCount T < N :=
  Nat.lt_of_lt_of_le (two_mul_pairCount_lt_sq hT) hle

/-- **Birthday Constant-Fraction Collision Floor (`Omega(sqrt(N))`)**:
    Achieving union-bound collision mass `2 * pairCount T >= N` strictly requires `T^2 > N`. -/
theorem birthday_omega_sqrt_floor {T N : Nat} (hN : 0 < N) (hreach : N ≤ 2 * pairCount T) :
    N < T * T := by
  cases T with
  | zero =>
    simp [pairCount_zero] at hreach
    omega
  | succ k =>
    exact Nat.lt_of_le_of_lt hreach (two_mul_pairCount_lt_sq (Nat.succ_pos k))

/-- **Quarter-Sqrt Tight Cap**: If `4 * T^2 <= N`, then `8 * pairCount T < N` (prob `< 1/8`). -/
theorem birthday_quarter_sqrt_cap {T N : Nat} (hT : 0 < T) (hle : 4 * (T * T) ≤ N) :
    8 * pairCount T < N := by
  have hlt := two_mul_pairCount_lt_sq hT
  omega

/-- **Scale-Invariant Collision Floor**:
    For any constant `c >= 1`, reaching `2 * c * pairCount T >= N` requires `c * T^2 > N`. -/
theorem birthday_scaled_sqrt_floor {c T N : Nat} (hc : 0 < c) (hN : 0 < N)
    (hreach : N ≤ 2 * c * pairCount T) : N < c * (T * T) := by
  cases T with
  | zero =>
    simp [pairCount_zero] at hreach
    omega
  | succ k =>
    have hlt := two_mul_pairCount_lt_sq (Nat.succ_pos k)
    have hmul : c * (2 * pairCount (k + 1)) < c * ((k + 1) * (k + 1)) :=
      Nat.mul_lt_mul_of_pos_left hlt hc
    have hre : 2 * c * pairCount (k + 1) = c * (2 * pairCount (k + 1)) := by
      rw [Nat.mul_comm 2 c, Nat.mul_assoc]
    omega

/-- **Complete Spectral-Gap-to-Birthday Obstruction Synthesis**:
    Combines EML, Cheeger conductance, S3 edge cap, `L^2` contraction, and the `Omega(sqrt(N))` floor. -/
theorem expander_ecdlp_obstruction_summary {n : Nat} {d mu : Int} (G : RegularGraph n d)
    (hn : 0 < n) (hspec : SpectralBound G mu) (hmu_le : mu ≤ d)
    (S B : Fin n → Bool) (hhalf : 2 * card S ≤ (n : Int))
    (T : Nat) (hT : 0 < T) (hT_sub : T * T ≤ n) :
    ((n : Int) * edgesBetween G B B ≤ d * card B * card B + (n : Int) * mu * card B) ∧
    ((d - mu) * card S ≤ 2 * cutEdges G S) ∧
    (2 * pairCount T < n) := by
  refine ⟨s3_subgraph_edge_cap G hn hspec B, ?_, birthday_collision_below_half hT hT_sub⟩
  exact cheeger_easy_inequality G hn (spectral_bound_implies_gap_lower G hspec) hmu_le S hhalf

end CayleyExpanderSpectralGap
