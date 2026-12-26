import MultiPair

namespace Capacity
open MultiPair

abbrev Pairs := List (Nat × Nat)

def fits (c : Nat) (gs : List Batch) : Prop :=
  ∀ g ∈ gs, g.entries.length ≤ c

def minimum (B c n : Nat) : Prop :=
  (∃ gs, paid B gs ∧ fits c gs ∧ gs.length = n) ∧
  ∀ gs, paid B gs → fits c gs → n ≤ gs.length

theorem budget (gs : List Batch) (c : Nat) (f : fits c gs) :
    (gs.flatMap Batch.entries).length ≤ gs.length * c := by
  induction gs with
  | nil => simp
  | cons g gs ih =>
    have a := f g (by simp)
    have b := ih (fun t ht => f t (List.mem_cons_of_mem _ ht))
    simp only [List.flatMap_cons, List.length_append, List.length_cons, Nat.succ_mul]
    omega

-- Cut a triangular list into a prescribed number of batches.
theorem batch (ps : Pairs) (s : Slots) (n c : Nat) (room : ps.length ≤ n * c) :
    ∃ gs : List Batch, fits c gs ∧ gs.length = n ∧
      ∀ p ∈ ps, ∃ g ∈ gs, g.slots = s ∧ p ∈ g.entries := by
  induction n generalizing ps with
  | zero =>
    have e : ps = [] := List.eq_nil_of_length_eq_zero (by simpa using room)
    exact ⟨[], by simp [fits], rfl, by simp [e]⟩
  | succ n ih =>
    rw [Nat.succ_mul] at room
    obtain ⟨gs,f,l,h⟩ := ih (ps.drop c) (by rw [List.length_drop]; omega)
    refine ⟨⟨s,ps.take c⟩ :: gs, ?_, by simp [l], ?_⟩
    · intro g hg
      rcases List.mem_cons.mp hg with rfl | m
      · simp; omega
      · exact f g m
    intro p hp
    rw [← List.take_append_drop c ps] at hp
    rcases List.mem_append.mp hp with a | b
    · exact ⟨_,List.mem_cons_self,rfl,a⟩
    obtain ⟨g,m,r⟩ := h p b
    exact ⟨g,List.mem_cons_of_mem _ m,r⟩

def triangle (n : Nat) := grid Nat.succ n

theorem construction (B c cut l r : Nat)
    (a : (triangle cut).length ≤ l*c)
    (b : (triangle (B-2-cut)).length ≤ r*c) :
    ∃ gs, paid B gs ∧ fits c gs ∧ gs.length = l+r := by
  obtain ⟨L,fl,nl,left⟩ := batch _ .xy _ _ a
  let shift := fun p : Nat × Nat => (p.1+cut,p.2+cut)
  obtain ⟨R,fr,nr,right⟩ := batch ((triangle (B-2-cut)).map shift) .yz r c
    (by rw [List.length_map]; exact b)
  refine ⟨L ++ R,?_,?_,by simp [nl,nr]⟩
  · intro i j k ij jk kb
    by_cases h : j-1 < cut
    · obtain ⟨g,m,s,p⟩ := left (i,j-1) ((mem_grid _ _ _).mpr (by dsimp; omega))
      exact ⟨g,List.mem_append_left _ m, by simpa [hit,listed,s,pair] using p⟩
    · have m := (mem_grid Nat.succ (B-2-cut) (j-1-cut,k-2-cut)).mpr (by dsimp; omega)
      have e : shift (j-1-cut,k-2-cut) = (j-1,k-2) := by
        apply Prod.ext <;> simp [shift] <;> omega
      obtain ⟨g,u,s,p⟩ := right _ (List.mem_map.mpr ⟨_,m,e⟩)
      exact ⟨g,List.mem_append_right _ u, by simpa [hit,listed,s,pair] using p⟩
  intro g hg
  exact (List.mem_append.mp hg).elim (fl g) (fr g)

theorem nineteen : minimum 19 9 9 := by
  refine ⟨construction 19 9 8 4 5 (by decide) (by decide),?_⟩
  intro gs hc f
  have h := Nat.le_trans (expanded 19 (by decide) gs hc) (budget gs _ f)
  change 81 ≤ gs.length * 9 at h
  omega

theorem twentySeven : minimum 27 16 11 := by
  refine ⟨construction 27 16 12 5 6 (by decide) (by decide),?_⟩
  intro gs hc f
  have h := Nat.le_trans (expanded 27 (by decide) gs hc) (budget gs _ f)
  change 169 ≤ gs.length * 16 at h
  omega

-- Collect the three projections, counting even duplicates and out-of-range pairs.
def full (L R E : Pairs) : Prop :=
  ∀ x y z : Nat, x ≤ y → y ≤ z → z ≤ 10 →
    (x,y) ∈ L ∨ (y,z) ∈ R ∨ (x,z) ∈ E

theorem splitLists (gs : List Batch) (f : fits 4 gs) :
    ∃ (l r e : Nat) (L R E : Pairs),
      l+r+e = gs.length ∧ L.length ≤ 4*l ∧ R.length ≤ 4*r ∧ E.length ≤ 4*e ∧
      ∀ x y z, (∃ g ∈ gs, hit (listed g) x y z) →
        (x,y) ∈ L ∨ (y,z) ∈ R ∨ (x,z) ∈ E := by
  induction gs with
  | nil => exact ⟨0,0,0,[],[],[],by simp⟩
  | cons g gs ih =>
    have small := f g (by simp)
    obtain ⟨l,r,e,L,R,E,n,a,b,c,h⟩ := ih (fun t ht => f t (List.mem_cons_of_mem _ ht))
    have step : ∀ x y z, (∃ t ∈ g :: gs, hit (listed t) x y z) →
        hit (listed g) x y z ∨ (x,y) ∈ L ∨ (y,z) ∈ R ∨ (x,z) ∈ E := by
      rintro x y z ⟨t,ht,hh⟩
      rcases List.mem_cons.mp ht with rfl | ht
      · exact Or.inl hh
      · exact Or.inr (h x y z ⟨t,ht,hh⟩)
    cases s : g.slots with
    | xy =>
      refine ⟨l+1,r,e,g.entries ++ L,R,E,by simp; omega,by simp; omega,b,c,?_⟩
      intro x y z m
      simpa only [hit,listed,pair,s,List.mem_append,or_assoc] using step _ _ _ m
    | yz =>
      refine ⟨l,r+1,e,L,g.entries ++ R,E,by simp; omega,a,by simp; omega,c,?_⟩
      intro x y z m
      simpa only [hit,listed,pair,s,List.mem_append,or_assoc,or_left_comm,or_comm] using step _ _ _ m
    | xz =>
      refine ⟨l,r,e+1,L,R,g.entries ++ E,by simp; omega,a,b,by simp; omega,?_⟩
      intro x y z m
      simpa only [hit,listed,pair,s,List.mem_append,or_assoc,or_left_comm,or_comm] using step _ _ _ m

-- Each entry decodes to at most one progression. Send incompatible
-- entries to a point outside the packing.
def bad : Nat × Nat := (11,0)
def first (p : Nat × Nat) :=
  if 2*p.2 ≤ p.1+10 then (p.1,p.2-p.1) else bad
def last (p : Nat × Nat) :=
  if p.2 ≤ 2*p.1 then (2*p.1-p.2,p.2-p.1) else bad
def ends (p : Nat × Nat) :=
  if (p.1+p.2)%2 = 0 then (p.1,(p.2-p.1)/2) else bad

theorem saturated (L R E : Pairs) (cov : full L R E)
    (tight : L.length + R.length + E.length ≤ 36) :
    (∀ x y : Nat, (x,y) ∈ L → 2*y ≤ x+10) ∧
    (∀ y z : Nat, (y,z) ∈ R → z ≤ 2*y) ∧
    (∀ x z : Nat, (x,z) ∈ E → (x+z)%2 = 0) := by
  let ps := L.map first ++ R.map last ++ E.map ends
  have sub : pack 11 ⊆ ps := by
    rintro ⟨x,d⟩ hp
    have top := (packed _ _).mp hp
    change x + 2*d < 11 at top
    rcases cov x (x+d) (x+2*d) (by omega) (by omega) (by omega) with m | m | m
    · apply List.mem_append_left
      apply List.mem_append_left
      exact List.mem_map.mpr ⟨_,m,by simp [first,show 2*(x+d) ≤ x+10 by omega]⟩
    · apply List.mem_append_left
      apply List.mem_append_right
      exact List.mem_map.mpr ⟨_,m,by
        simp [last,show x+2*d ≤ 2*(x+d) by omega] <;> omega⟩
    · apply List.mem_append_right
      exact List.mem_map.mpr ⟨_,m,by
        simp [ends,show (x+(x+2*d))%2 = 0 by omega] <;> omega⟩
  have no : bad ∉ ps := by
    intro m
    have nd : (bad :: pack 11).Nodup :=
      List.nodup_cons.mpr ⟨by rw [packed]; decide,distinct _ _⟩
    have all : bad :: pack 11 ⊆ ps := by
      intro p hp
      rcases List.mem_cons.mp hp with rfl | hp
      · exact m
      · exact sub hp
    have le := nd.length_le_of_subset all
    simp only [List.length_cons, count, ps, List.length_append, List.length_map] at le
    change 36 + 1 ≤ _ at le
    omega
  refine ⟨?_,?_,?_⟩
  · intro x y m
    by_cases h : 2*y ≤ x+10
    · exact h
    exact False.elim (no (List.mem_append_left _ (List.mem_append_left _
      (List.mem_map.mpr ⟨_,m,by simp [first,h]⟩))))
  · intro y z m
    by_cases h : z ≤ 2*y
    · exact h
    exact False.elim (no (List.mem_append_left _ (List.mem_append_right _
      (List.mem_map.mpr ⟨_,m,by simp [last,h]⟩))))
  · intro x z m
    by_cases h : (x+z)%2 = 0
    · exact h
    exact False.elim (no (List.mem_append_right _
      (List.mem_map.mpr ⟨_,m,by simp [ends,h]⟩)))

-- A short list cannot contain both the forced pairs and all candidates.
theorem missing (ps forced extra : Pairs) (h : forced ⊆ ps)
    (nd : (forced ++ extra).Nodup)
    (short : ps.length < (forced ++ extra).length) :
    ∃ p ∈ extra, p ∉ ps := by
  classical
  by_cases sub : extra ⊆ ps
  · have both : forced ++ extra ⊆ ps := by
      intro p hp
      exact (List.mem_append.mp hp).elim (@h p) (@sub p)
    exact False.elim (Nat.not_le_of_lt short (nd.length_le_of_subset both))
  · exact Classical.byContradiction (fun no => sub (by
      intro p hp
      exact Classical.byContradiction (fun m => no ⟨p,hp,m⟩)))

def low := triangle 5
def high := low.map (fun p => (p.1+6,p.2+6))
def rows (xs : List Nat) := xs.map (fun x => (x,5))
def cols (zs : List Nat) := zs.map (fun z => (5,z))

theorem noNine (L R E : Pairs) (l r e : Nat) (cov : full L R E)
    (a : L.length ≤ 4*l) (b : R.length ≤ 4*r) (c : E.length ≤ 4*e)
    (n : l+r+e ≤ 9) : False := by
  obtain ⟨lc,rc,ec⟩ := saturated L R E cov (by omega)
  have left : low ⊆ L := by
    rintro ⟨x,y⟩ m
    obtain ⟨hy,hx⟩ := (mem_grid Nat.succ 5 _).mp m
    change y < 5 at hy
    change x < y+1 at hx
    let z := 9 + x%2
    rcases cov x y z (by omega) (by unfold z; omega) (by unfold z; omega) with h | h | h
    · exact h
    · have := rc _ _ h
      unfold z at this
      omega
    · have := ec _ _ h
      unfold z at this
      omega
  have right : high ⊆ R := by
    intro p hp
    obtain ⟨⟨y,z⟩,m,rfl⟩ := List.mem_map.mp hp
    obtain ⟨hz,hy⟩ := (mem_grid Nat.succ 5 _).mp m
    change z < 5 at hz
    change y < z+1 at hy
    let x := 1-z%2
    rcases cov x (y+6) (z+6) (by unfold x; omega) (by omega) (by omega) with h | h | h
    · have := lc _ _ h
      unfold x at this
      omega
    · exact h
    · have := ec _ _ h
      unfold x at this
      omega
  have ml : 15 ≤ L.length := (show low.Nodup by decide).length_le_of_subset left
  have mr : 15 ≤ R.length := (show high.Nodup by decide).length_le_of_subset right
  have row : ∀ x ≤ 5, (x,5) ∉ L → ∀ z, 5 ≤ z → z ≤ 10 → (5,z) ∉ R → (x,z) ∈ E := by
    intro x hx u z hz ht v
    exact ((cov x 5 z hx hz ht).resolve_left u).resolve_left v
  by_cases empty : e = 0
  · obtain ⟨p,mp,u⟩ := missing L low (rows [0,1,2,3,4,5]) left (by decide)
      (by change L.length < 21; omega)
    obtain ⟨q,mq,v⟩ := missing R high (cols [5,6,7,8,9,10]) right (by decide)
      (by change R.length < 21; omega)
    obtain ⟨x,hx,rfl⟩ := List.mem_map.mp mp
    obtain ⟨z,hz,rfl⟩ := List.mem_map.mp mq
    simp at hx hz
    have w := row x (by omega) u z (by omega) (by omega) v
    rw [List.eq_nil_of_length_eq_zero (show E.length = 0 by omega)] at w
    exact List.not_mem_nil w
  · obtain ⟨p,mp,u⟩ := missing L low (rows [0,2,4]) left (by decide)
      (by change L.length < 18; omega)
    obtain ⟨q,mq,v⟩ := missing R high (cols [5,7,9]) right (by decide)
      (by change R.length < 18; omega)
    obtain ⟨x,hx,rfl⟩ := List.mem_map.mp mp
    obtain ⟨z,hz,rfl⟩ := List.mem_map.mp mq
    simp at hx hz
    have := ec x z (row x (by omega) u z (by omega) (by omega) v)
    omega

theorem thirteen : minimum 13 4 10 := by
  refine ⟨construction 13 4 5 4 6 (by decide) (by decide),?_⟩
  intro gs hc f
  obtain ⟨l,r,e,L,R,E,n,a,b,c,m⟩ := splitLists gs f
  have cov : full L R E := by
    intro x y z xy yz top
    apply m
    simpa using hc x (y+1) (z+2) (by omega) (by omega) (by omega)
  by_cases h : 10 ≤ gs.length
  · exact h
  exact False.elim (noNine L R E l r e cov a b c (by omega))

#print axioms budget
#print axioms batch
#print axioms construction
#print axioms nineteen
#print axioms twentySeven
#print axioms splitLists
#print axioms saturated
#print axioms missing
#print axioms noNine
#print axioms thirteen
end Capacity
