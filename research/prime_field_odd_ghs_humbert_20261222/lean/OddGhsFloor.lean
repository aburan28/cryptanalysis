-- OddGhsFloor.lean
-- Zero-dependency Lean 4 formalization for ODD-GHS-AND-HUMBERT-G5-20261222:
--   (a) Odd-characteristic Riemann-Hurwitz genus formula for covers C -> E (g_0 = 1)
--   (b) Elementary abelian 2-cover (Kummer pullback) genus floors for n = 3, 5
--   (c) Exact Gaudry IC vs Pollard rho exponent crossover 2 - 2/g < n/2
--       encoded over Nat as 4 * (g - 1) < n * g
--   (d) V4-cover Kani-Rosen genus sum 1 + 1 + 3 = 5

namespace OddGhsFloor

/-- Tame Riemann-Hurwitz equation over an elliptic base curve (g_0 = 1):
    `2 * g - 2 = d * (2 * 1 - 2) + ram` simplifies to `2 * g = ram + 2`. -/
theorem riemann_hurwitz_elliptic_base (g d ram : Nat)
    (hg : g ≥ 1)
    (hrh : 2 * g - 2 = d * (2 * 1 - 2) + ram) :
    2 * g = ram + 2 := by
  omega

/-- For even total ramification degree `ram = 2 * k`, a tame cover C -> E has
    exact genus `g = 1 + k`. -/
theorem riemann_hurwitz_elliptic_even_ram (g d k : Nat)
    (hg : g ≥ 1)
    (hrh : 2 * g - 2 = d * (2 * 1 - 2) + 2 * k) :
    g = 1 + k := by
  omega

/-- Degree-2^k Kummer pullback genus over P^1 with `b` branch points of inertia order 2:
    `g_kummer(k, b) = 1 + 2^(k - 2) * (b - 4)` for `k >= 2, b >= 4`. -/
def kummerGenus (k b : Nat) : Nat :=
  1 + 2 ^ (k - 2) * (b - 4)

/-- For `n = 3` and full 2-torsion `(1,1,1)` (`|B| >= 6`), the full degree-2^3
    Kummer pullback cover has genus `>= 5`. -/
theorem kummer_floor_n3_ge5 (b : Nat) (hb : b ≥ 6) :
    kummerGenus 3 b ≥ 5 := by
  unfold kummerGenus
  omega

/-- For `n = 3` and `|B| = 6`, the exact full Kummer pullback genus is 5. -/
theorem kummer_n3_exact5 : kummerGenus 3 6 = 5 := by
  decide

/-- For `n = 3` and `(1,2)` 2-torsion (`|B| = 8`), the full Kummer genus is 9. -/
theorem kummer_n3_type12_exact9 : kummerGenus 3 8 = 9 := by
  decide

/-- For `n = 3` and `(3)` 2-torsion (`|B| = 10`), the full Kummer genus is 13. -/
theorem kummer_n3_type3_exact13 : kummerGenus 3 10 = 13 := by
  decide

/-- For `n = 5` and full 2-torsion `(1,1,1)` (`|B| >= 8`), the full degree-2^5
    Kummer pullback cover has genus `>= 33`. -/
theorem kummer_floor_n5_ge33 (b : Nat) (hb : b ≥ 8) :
    kummerGenus 5 b ≥ 33 := by
  unfold kummerGenus
  omega

/-- For `n = 5` and `|B| = 8`, the exact full Kummer pullback genus is 33. -/
theorem kummer_n5_exact33 : kummerGenus 5 8 = 33 := by
  decide

/-- Exact integer form of Gaudry IC vs Pollard rho exponent crossover:
    `2 - 2/g < n/2` iff `4 * (g - 1) < n * g` (for `g >= 1`). -/
def icBeatsRho (g n : Nat) : Prop :=
  4 * (g - 1) < n * g

/-- At `n = 3`, Gaudry IC beats Pollard rho iff `g <= 3`. -/
theorem crossover_n3_iff (g : Nat) (hg : g ≥ 1) :
    icBeatsRho g 3 ↔ g ≤ 3 := by
  unfold icBeatsRho
  omega

/-- At `n = 3, g = 3`, `E_IC = 4/3 < 3/2 = n/2` (strictly wins asymptotically). -/
theorem crossover_n3_g3 : icBeatsRho 3 3 := by
  unfold icBeatsRho
  decide

/-- At `n = 3, g = 4`, `E_IC = 3/2 = n/2` (exact tie). -/
theorem tie_n3_g4 : 4 * (4 - 1) = 3 * 4 := by
  decide

/-- At `n = 3, g = 5`, `E_IC = 8/5 > 3/2 = n/2` (full Kummer cover loses to rho). -/
theorem no_crossover_n3_g5 : ¬ icBeatsRho 5 3 := by
  unfold icBeatsRho
  decide

/-- Any full Kummer pullback cover at `n = 3` with `|B| >= 6` fails the rho crossover. -/
theorem kummer_n3_loses_to_rho (b : Nat) (hb : b ≥ 6) :
    ¬ icBeatsRho (kummerGenus 3 b) 3 := by
  have hge := kummer_floor_n3_ge5 b hb
  unfold icBeatsRho
  omega

/-- At `n = 5`, the asymptotic exponent inequality `4 * (g - 1) < 5 * g` holds
    for every `g >= 1`. -/
theorem crossover_n5_asymptotic_all_g (g : Nat) (hg : g ≥ 1) :
    icBeatsRho g 5 := by
  unfold icBeatsRho
  omega

/-- Twisted-Humbert / V4-cover genus decomposition:
    `g(C) = g(C_1) + g(C_2) + g(C_3) = 1 + 1 + 3 = 5`. -/
theorem humbert_v4_genus_sum : 1 + 1 + 3 = 5 := by
  decide

/-- Kani-Rosen Frobenius trace identity arithmetic check for V4 quotients:
    if `a_1(C_i) = (q + 1) - n_i` and `n_C = n_1 + n_2 + n_3 - 2 * (q + 1)`,
    then `a_1(C) = a_1(C_1) + a_1(C_2) + a_1(C_3)` over `Int`. -/
theorem kani_rosen_trace_int (q n1 n2 n3 : Int) :
    (q + 1) - (n1 + n2 + n3 - 2 * (q + 1)) =
      ((q + 1) - n1) + ((q + 1) - n2) + ((q + 1) - n3) := by
  omega

end OddGhsFloor
