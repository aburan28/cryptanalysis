import Init

namespace MultiPair

inductive Slots where
  | xy | xz | yz

structure Guard where
  slots : Slots
  contains : Nat → Nat → Prop

def pair (s : Slots) (x y z : Nat) : Nat × Nat :=
  match s with
  | .xy => (x,y)
  | .xz => (x,z)
  | .yz => (y,z)

def legal (h : Nat) (g : Guard) : Prop :=
  ∀ a b c d, g.contains a b → g.contains c d →
    a % h = c % h → b % h = d % h → a = c ∧ b = d

def hit (g : Guard) (x y z : Nat) : Prop :=
  let p := pair g.slots x y z
  g.contains p.1 p.2

def covers (B h : Nat) (gs : List Guard) : Prop :=
  (∀ g ∈ gs, legal h g) ∧
  ∀ i j k : Nat, i < j → j < k → k < B → ∃ g ∈ gs, hit g i (j-1) (k-2)

-- Grid lemmas adapted from #2749, PairCover.lean at 57b391cdf.
-- Store one row for every possible second coordinate.
def grid (width : Nat → Nat) : Nat → List (Nat × Nat)
  | 0 => []
  | n+1 => grid width n ++ (List.range (width n)).map (fun i => (i,n))

theorem mem_grid (w : Nat → Nat) (n : Nat) (p : Nat × Nat) :
    p ∈ grid w n ↔ p.2 < n ∧ p.1 < w p.2 := by
  obtain ⟨a,b⟩ := p
  induction n with
  | zero => simp [grid]
  | succ n ih =>
    simp [grid, ih]
    by_cases h : b = n
    · subst b; simp
    · simp [Ne.symm h, h, Nat.lt_succ_iff, Nat.le_iff_lt_or_eq]

theorem distinct (w : Nat → Nat) (n : Nat) : (grid w n).Nodup := by
  induction n with
  | zero => simp [grid]
  | succ n ih =>
    rw [grid, List.nodup_append]
    refine ⟨ih, ?_, ?_⟩
    · apply List.pairwise_map.mpr
      exact List.nodup_range.imp (by simp)
    · intro p hp q hq e
      have lt := ((mem_grid w n p).mp hp).1
      obtain ⟨i, _, rfl⟩ := List.mem_map.mp hq
      subst p
      exact Nat.lt_irrefl n lt


def pack (n : Nat) := grid (fun d => n-2*d) ((n+1)/2)

theorem packed (n : Nat) (p : Nat × Nat) :
    p ∈ pack n ↔ p.1 + 2*p.2 < n := by
  rw [pack, mem_grid]
  omega

theorem sumRows (n m : Nat) (h : 2*m ≤ n+1) :
    (grid (fun d => n-2*d) m).length + m*m = m*(n+1) := by
  induction m with
  | zero => simp [grid]
  | succ m ih =>
    specialize ih (by omega)
    simp only [grid, List.length_append, List.length_map, List.length_range,
      Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one] at ih ⊢
    omega

def cost (n : Nat) := ((n+1)/2)*((n+1)-(n+1)/2)

theorem count (n : Nat) : (pack n).length = cost n := by
  have e := sumRows n ((n+1)/2) (by omega)
  rw [pack, cost, Nat.mul_sub]
  omega

def line (h : Nat) (g : Guard) (p : Nat × Nat) : Prop :=
  let q := pair g.slots p.1 (p.1+p.2) (p.1+2*p.2)
  g.contains (q.1*h) (q.2*h)

theorem unique (h : Nat) (pos : 0 < h) (g : Guard) (ok : legal h g)
    (p q : Nat × Nat) (a : line h g p) (b : line h g q) : p=q := by
  unfold line at a b
  have e := ok _ _ _ _ a b (by simp) (by simp)
  have eu := congrArg (fun v => v / h) e.1
  have ev := congrArg (fun v => v / h) e.2
  apply Prod.ext <;> cases s : g.slots <;>
    simp [Nat.mul_div_cancel _ pos, s, pair] at eu ev <;> omega

theorem lower (B h : Nat) (big : 3 ≤ B) (pos : 0 < h)
    (gs : List Guard) (hc : covers B h gs) :
    cost ((B-3)/h+1) ≤ gs.length := by
  classical
  let pick (g : Guard) : Nat × Nat :=
    if e : ∃ p, line h g p then Classical.choose e else (0,0)
  have sub : pack ((B-3)/h+1) ⊆ gs.map pick := by
    intro p hp
    have k := (packed _ _).mp hp
    have top := Nat.le_trans (Nat.mul_le_mul_right h (Nat.le_of_lt_succ k))
      (Nat.div_mul_le_self (B-3) h)
    have a := Nat.mul_le_mul_right h (show p.1 ≤ p.1+p.2 by omega)
    have b := Nat.mul_le_mul_right h (show p.1+p.2 ≤ p.1+2*p.2 by omega)
    obtain ⟨g,hg,hits⟩ := hc.2 (p.1*h) ((p.1+p.2)*h+1) ((p.1+2*p.2)*h+2)
      (by omega) (by omega) (by omega)
    have l : line h g p := by
      cases s : g.slots <;> simpa [line, hit, s, pair] using hits
    have ex : ∃ q, line h g q := ⟨p,l⟩
    apply List.mem_map.mpr
    refine ⟨g,hg,?_⟩
    simp only [pick, dite_eq_left ex]
    exact unique h pos g (hc.1 g hg) _ _ (Classical.choose_spec ex) l
  rw [← count]
  have e := (distinct _ _).length_le_of_subset sub
  simpa [pack] using e

def tile (h : Nat) (s : Slots) (a b : Nat) : Guard :=
  ⟨s, fun u v => u/h=a ∧ v/h=b⟩

-- Each residue cell can independently choose a quotient pair.
def lift (h : Nat) (s : Slots) (f : Nat → Nat → Nat × Nat) : Guard :=
  ⟨s, fun u v => (u/h,v/h) = f (u%h) (v%h)⟩

theorem dispersed (h : Nat) (s : Slots) (f : Nat → Nat → Nat × Nat) :
    legal h (lift h s f) := by
  intro a b c d ha hb hu hv
  change (a/h,b/h) = f (a%h) (b%h) at ha
  change (c/h,d/h) = f (c%h) (d%h) at hb
  rw [hu,hv,← hb] at ha
  obtain ⟨u,v⟩ := Prod.mk.inj ha
  constructor
  · exact (Nat.mod_add_div a h).symm.trans (by rw [hu,u,Nat.mod_add_div])
  · exact (Nat.mod_add_div b h).symm.trans (by rw [hv,v,Nat.mod_add_div])

theorem valid (h : Nat) (s : Slots) (a b : Nat) : legal h (tile h s a b) := by
  intro u v w t ha hb hu hv
  simp only [tile] at ha hb
  constructor
  · simpa only [hu, ha.1, hb.1] using
      (Nat.mod_add_div u h).symm.trans (by rw [hu, ha.1, ← hb.1, Nat.mod_add_div])
  · simpa only [hv, ha.2, hb.2] using
      (Nat.mod_add_div v h).symm.trans (by rw [hv, ha.2, ← hb.2, Nat.mod_add_div])

def emit (n h : Nat) (p : Nat × Nat) : Guard :=
  if 2*(p.1+p.2) < n then tile h .xy p.1 (p.1+p.2)
  else tile h .yz (p.1+p.2) (p.1+2*p.2)

theorem upper (B h : Nat) :
    ∃ gs, covers B h gs ∧ gs.length = cost ((B-3)/h+1) := by
  let n := (B-3)/h+1
  refine ⟨(pack n).map (emit n h), ⟨?_,?_⟩, by rw [List.length_map, count]⟩
  · intro g hg
    obtain ⟨p, _, rfl⟩ := List.mem_map.mp hg
    unfold emit
    split <;> apply valid
  intro i j k hij hjk hk
  let a := i/h
  let b := (j-1)/h
  let c := (k-2)/h
  have ab : a ≤ b := Nat.div_le_div_right (by omega)
  have bc : b ≤ c := Nat.div_le_div_right (by omega)
  have cn : c < n := Nat.lt_succ_of_le (Nat.div_le_div_right (by omega))
  by_cases e : 2*b < n
  · have eq : a+(b-a)=b := Nat.add_sub_of_le ab
    have hp : (a,b-a) ∈ pack n := (packed _ _).mpr (by
      change a + 2*(b-a) < n
      rw [← eq] at e
      rw [Nat.mul_add] at e
      exact Nat.lt_of_le_of_lt (Nat.add_le_add_right (by rw [Nat.two_mul]; exact Nat.le_add_right _ _) _) e)
    refine ⟨_,List.mem_map_of_mem hp,?_⟩
    simp only [emit, eq, ite_eq_left e]
    exact ⟨rfl,rfl⟩
  · have hp : (2*b-c,c-b) ∈ pack n := (packed _ _).mpr (by dsimp; omega)
    refine ⟨_,List.mem_map_of_mem hp,?_⟩
    simp only [emit, show 2*b-c+(c-b)=b by omega, show 2*b-c+2*(c-b)=c by omega, ite_eq_right e]
    exact ⟨rfl,rfl⟩

-- Even without residue separation, the number of explicitly listed
-- pair entries has the singleton floor. The same pair may occur many times.
structure Batch where
  slots : Slots
  entries : List (Nat × Nat)

def listed (g : Batch) : Guard := ⟨g.slots, fun a b => (a,b) ∈ g.entries⟩

def paid (B : Nat) (gs : List Batch) : Prop :=
  ∀ i j k : Nat, i < j → j < k → k < B → ∃ g ∈ gs, hit (listed g) i (j-1) (k-2)

theorem expanded (B : Nat) (big : 3 ≤ B) (gs : List Batch) (hc : paid B gs) :
    cost (B-2) ≤ (gs.flatMap Batch.entries).length := by
  let expand := fun g : Batch => g.entries.map (fun p => tile 1 g.slots p.1 p.2)
  have cov : covers B 1 (gs.flatMap expand) := by
    constructor
    · intro guard guardmem
      obtain ⟨g,_,hg⟩ := List.mem_flatMap.mp guardmem
      obtain ⟨p,_,rfl⟩ := List.mem_map.mp hg
      apply valid
    intro i j k ij jk kb
    obtain ⟨g,hg,yes⟩ := hc i j k ij jk kb
    let p := pair g.slots i (j-1) (k-2)
    have mem : p ∈ g.entries := by simpa [hit,listed,p] using yes
    refine ⟨_,List.mem_flatMap.mpr ⟨g,hg,List.mem_map_of_mem mem⟩,?_⟩
    simp [hit,tile,p]
  have h := lower B 1 big (by decide) _ cov
  rw [Nat.div_one, show B-3+1=B-2 by omega] at h
  have le : (gs.flatMap expand).length = (gs.flatMap Batch.entries).length := by
    clear h cov hc
    induction gs with
    | nil => rfl
    | cons g gs ih =>
      simp only [List.flatMap_cons, List.length_append, ih]
      simp [expand]
  exact le ▸ h

theorem attained (B : Nat) :
    ∃ gs, paid B gs ∧ (gs.flatMap Batch.entries).length = cost (B-2) := by
  let n := B-2
  let batch := fun p : Nat × Nat =>
    if 2*(p.1+p.2) < n then Batch.mk .xy [(p.1,p.1+p.2)]
    else Batch.mk .yz [(p.1+p.2,p.1+2*p.2)]
  refine ⟨(pack n).map batch, ?_, ?_⟩
  · intro i j k hij hjk hk
    let b := j-1
    let c := k-2
    by_cases e : 2*b < n
    · have mem : (i,b-i) ∈ pack n := (packed _ _).mpr (by dsimp; omega)
      refine ⟨_,List.mem_map_of_mem mem,?_⟩
      simp only [batch, show i+(b-i)=b by omega, ite_eq_left e]
      exact List.mem_singleton.mpr rfl
    · have mem : (2*b-c,c-b) ∈ pack n := (packed _ _).mpr (by dsimp; omega)
      refine ⟨_,List.mem_map_of_mem mem,?_⟩
      simp only [batch, show 2*b-c+(c-b)=b by omega,
        show 2*b-c+2*(c-b)=c by omega, ite_eq_right e]
      exact List.mem_singleton.mpr rfl
  · suffices eq : ∀ xs : List (Nat × Nat),
        ((xs.map batch).flatMap Batch.entries).length = xs.length by
      rw [eq,count]
    intro xs
    induction xs with
    | nil => rfl
    | cons p ps ih =>
      simp only [List.map_cons, List.flatMap_cons, List.length_append, ih, List.length_cons]
      unfold batch
      split <;> simp [Nat.add_comm]

#print axioms attained
#print axioms expanded
#print axioms mem_grid
#print axioms distinct
#print axioms packed
#print axioms sumRows
#print axioms count
#print axioms unique
#print axioms lower
#print axioms valid
#print axioms dispersed
#print axioms upper
end MultiPair
