import Init
open Lean.Grind
namespace CM19
variable {R : Type} [CommRing R]

def letter (e:Bool) (p:R × R) : R × R :=
  if e then (3*p.1,5*p.1+p.2) else (p.1-p.2,3*p.2)

def adjLetter (e:Bool) (p:R × R) : R × R :=
  if e then (p.1,-5*p.1+3*p.2) else (3*p.1+p.2,p.2)

def diffStep (p:R × R) := (-2*p.1-p.2,-5*p.1+2*p.2)
def pairScale (a:R) (p:R × R) := (a*p.1,a*p.2)

theorem cancellation (e:Bool) (p:R × R) :
    adjLetter e (letter e p) = pairScale 3 p := by
  cases e <;> simp [letter,adjLetter,pairScale] <;> grind

theorem complementary (e:Bool) (p:R × R) :
    letter (!e) (diffStep (letter e p)) = pairScale 3 (diffStep p) := by
  cases e <;> simp [letter,diffStep,pairScale] <;> grind

theorem letterScale (e:Bool) (a:R) (p:R × R) :
    letter e (pairScale a p) = pairScale a (letter e p) := by
  cases e <;> simp [letter,pairScale] <;> grind

def forward : List Bool → R × R → R × R
  | [], p => p
  | e::es, p => forward es (letter e p)

-- The complemented first bit acts last.
def mirror : List Bool → R × R → R × R
  | [], p => p
  | e::es, p => letter (!e) (mirror es p)

theorem sandwich (es : List Bool) (p:R × R) :
    mirror es (diffStep (forward es p)) = pairScale ((3:R)^es.length) (diffStep p) := by
  induction es generalizing p with
  | nil =>
    simp only [forward, mirror, List.length_nil, pairScale]
    grind
  | cons e es ih =>
    rw [forward,mirror,ih,letterScale,complementary,List.length_cons,Semiring.pow_succ]
    simp only [pairScale,Prod.mk.injEq]
    grind

theorem twoFinal (a b : Bool) (p:R × R) :
    ∃ v:R × R, letter b (letter a (diffStep p)) = pairScale 9 v := by
  cases a <;> cases b
  · refine ⟨(2*p.1-p.2,-5*p.1+2*p.2),?_⟩
    simp [letter,diffStep,pairScale]; grind
  · refine ⟨(p.1-p.2,-p.2),?_⟩
    simp [letter,diffStep,pairScale]; grind
  · refine ⟨(p.1,-5*p.1-p.2),?_⟩
    simp [letter,diffStep,pairScale]; grind
  · refine ⟨(-2*p.1-p.2,-5*p.1-2*p.2),?_⟩
    simp [letter,diffStep,pairScale]; grind

#print axioms cancellation
#print axioms complementary
#print axioms letterScale
#print axioms sandwich
#print axioms twoFinal

def pairDiff (p q:R × R) := (p.1-q.1,p.2-q.2)

theorem stepDiff (e:Bool) (p q:R × R) :
    pairDiff (letter e p) (letter e q) = letter e (pairDiff p q) := by
  cases e <;> simp [pairDiff,letter] <;> grind

theorem mirrorDiff (es:List Bool) (p q:R × R) :
    pairDiff (mirror es p) (mirror es q) = mirror es (pairDiff p q) := by
  induction es with
  | nil => rfl
  | cons e es ih => rw [mirror,mirror,stepDiff,ih,mirror]

theorem boundaryEquality (es:List Bool) (a b:Bool) (p:R × R)
    (modulus : (3:R)^(es.length+2) = 0) :
    let run := fun e => letter b (letter a (mirror es (letter e (forward es p))))
    run false = run true := by
  have base (v:R × R) : pairDiff (letter false v) (letter true v) = diffStep v := by
    simp [pairDiff,letter,diffStep]
    grind
  have eq (v w:R × R) (h : pairDiff v w = pairScale 0 v) : v=w := by
    cases v; cases w
    simp only [pairDiff,pairScale,Prod.mk.injEq] at h ⊢
    grind
  dsimp
  apply eq
  rw [stepDiff,stepDiff,mirrorDiff,base,sandwich,letterScale,letterScale]
  obtain ⟨v,hv⟩ := twoFinal a b p
  rw [hv]
  rw [Semiring.pow_add] at modulus
  simp only [pairScale,Prod.mk.injEq]
  grind

#print axioms stepDiff
#print axioms mirrorDiff
#print axioms boundaryEquality

def five (alt e : Bool) (p:R × R) :=
  let f := if alt then !e else e
  forward [e,f,e,f,e] p

theorem fiveDiff (alt : Bool) (p:R × R) :
    pairDiff (five alt false p) (five alt true p) =
      pairScale (if alt then -11 else 121) (pairDiff (letter false p) (letter true p)) := by
  cases alt <;> simp [five,forward,letter,pairDiff,pairScale] <;> grind

theorem mirrorScale (es : List Bool) (x:R) (p:R × R) :
    mirror es (pairScale x p) = pairScale x (mirror es p) := by
  induction es generalizing p with
  | nil => rfl
  | cons e es ih => rw [mirror,ih,letterScale,mirror]

theorem jointDifference (es : List Bool) (a b alt : Bool) (p:R × R) :
    let wrap := fun v => letter b (letter a (mirror es v))
    let v := forward es p
    pairDiff (wrap (five alt false v)) (wrap (five alt true v)) =
      pairScale (if alt then -11 else 121)
        (pairDiff (wrap (letter false v)) (wrap (letter true v))) := by
  dsimp
  simp only [stepDiff,mirrorDiff,fiveDiff,mirrorScale,letterScale]

#print axioms fiveDiff
#print axioms mirrorScale
#print axioms jointDifference

-- Original coordinates. Neither w nor b needs to be a unit.
def project (w b:R) (e:Bool) (p:R × R) :=
  if e then (3*p.1,b*p.1+p.2) else (p.1-w*p.2,3*p.2)

def projectionDiff (w b:R) (p:R × R) :=
  pairDiff (project w b false p) (project w b true p)

def residual (w b:R) (x y:Bool) (p:R × R) : R × R :=
  match x,y with
  | false,false => (2*p.1-w*p.2,-b*p.1+2*p.2)
  | false,true => (p.1-w*p.2,-p.2)
  | true,false => (p.1,-b*p.1-p.2)
  | true,true => (-2*p.1-w*p.2,-b*p.1-2*p.2)

theorem originalPair (w b:R) (norm:w*b=5) (e:Bool) (p:R × R) :
    project w b (!e) (projectionDiff w b (project w b e p)) =
      pairScale 3 (projectionDiff w b p) := by
  cases e <;> simp [project,projectionDiff,pairDiff,pairScale] <;> grind

theorem originalTail (w b:R) (norm:w*b=5) (x y:Bool) (p:R × R) :
    project w b y (project w b x (projectionDiff w b p)) =
      pairScale 9 (residual w b x y p) := by
  cases x <;> cases y <;> simp [project,projectionDiff,pairDiff,pairScale,residual] <;> grind

theorem residualInverse (w b:R) (norm:w*b=5) (x y:Bool) (p:R × R) :
    residual w b (!y) (!x) (residual w b x y p) = p := by
  cases x <;> cases y <;> simp [residual,Prod.mk.injEq] <;> grind

#print axioms originalPair
#print axioms originalTail
#print axioms residualInverse

def history (w b:R) : List Bool → R × R → R × R
  | [], p => p
  | e::es, p => history w b es (project w b e p)

theorem historyCommutes (w b z:R) (es:List Bool) (p:R × R) :
    history w b es (pairScale z p) = pairScale z (history w b es p) := by
  have step (e:Bool) (v:R × R) :
      project w b e (pairScale z v) = pairScale z (project w b e v) := by
    cases e <;> simp [pairScale,project] <;> grind
  induction es generalizing p with
  | nil => rfl
  | cons e es ih => rw [history,step,ih,history]

theorem historyReflectsZero (w b:R) (es:List Bool) (p:R × R)
    (killed : pairScale 11 p = (0,0)) :
    history w b es p = (0,0) ↔ p = (0,0) := by
  induction es generalizing p with
  | nil => exact Iff.rfl
  | cons e es ih =>
    have next : pairScale 11 (project w b e p) = (0,0) := by
      cases e <;> simp [pairScale,project] at * <;> grind
    rw [history, ih _ next]
    have cancel (x:R) (hx:11*x=0) (ht:3*x=0) : x=0 := by
      calc
        x = 4*(3*x) - 11*x := by grind
        _ = 0 := by rw [ht,hx]; grind
    obtain ⟨x,y⟩ := p
    simp only [pairScale,Prod.mk.injEq] at killed
    cases e <;> simp [project]
    · constructor
      · intro h
        have hy := cancel y killed.2 h.2
        grind
      · grind
    · constructor
      · intro h
        have hx := cancel x killed.1 h.1
        grind
      · grind

theorem historyAdmission (w b tr:R) (es:List Bool) (p:R × R)
    (killed : pairScale 11 (pairScale tr p) = (0,0)) :
    pairScale tr (history w b es p) = (0,0) ↔ pairScale tr p = (0,0) := by
  rw [← historyCommutes]
  exact historyReflectsZero w b es _ killed

#print axioms historyCommutes
#print axioms historyReflectsZero
#print axioms historyAdmission

def word87 := [false,false,true,false,true,false,true,true,true]
def word258 := [true,false,false,false,false,false,false,true,false]

theorem firstLineDifference (p q:R) :
    pairDiff (forward word87 (p,q)) (forward word258 (p,q)) =
      (-286*p+946*q,15620*p+5434*q) := by
  simp [word87,word258,forward,letter,pairDiff]
  grind

theorem firstLineCriterion (p q:R) (hp:23*p=0) (hq:23*q=0) :
    forward word87 (p,q) = forward word258 (p,q) ↔ p+2*q=0 := by
  have zero (v w:R × R) : v=w ↔ pairDiff v w=(0,0) := by
    cases v; cases w
    simp only [Prod.mk.injEq,pairDiff]
    grind
  rw [zero,firstLineDifference,Prod.mk.injEq]
  constructor
  · intro h
    calc
      p+2*q = 8*(15620*p+5434*q)-5433*(23*p)-1890*(23*q) := by grind
      _ = 0 := by rw [h.2,hp,hq]; grind
  · intro h
    have eq : p= -2*q := by grind
    rw [eq]
    grind

#print axioms firstLineDifference
#print axioms firstLineCriterion

-- The determinant slices may be different types at successive lengths.
theorem fillLastGap {A B : Type} (f g : A → B) (miss:A) (seen:A → Prop)
    (others:∀ a, a ≠ miss → seen a)
    (ontoF:∀ y, ∃ a, f a=y) (ontoG:∀ y, ∃ a, g a=y)
    (different:f miss ≠ g miss) (y:B) :
    ∃ a, seen a ∧ (f a=y ∨ g a=y) := by
  obtain ⟨u,hu⟩ := ontoF y
  obtain ⟨v,hv⟩ := ontoG y
  by_cases h:u=miss
  · have ne : v ≠ miss := by
      intro hv'
      apply different
      rw [h] at hu
      rw [hv'] at hv
      exact hu.trans hv.symm
    exact ⟨v,others v ne,Or.inr hv⟩
  · exact ⟨u,others u h,Or.inl hu⟩

theorem cumulativeWindow (n:Nat) (lo:32 ≤ n) (hi:n ≤ 86) (j:Nat)
    (small:j < 32) (same:j%55=n%55) : n=j+55 := by omega

theorem lastReturn (n:Nat) (small:n < 86) (same:n%55=31) : n=31 := by omega

#print axioms fillLastGap
#print axioms cumulativeWindow
#print axioms lastReturn

def upper (x:R) (v:R × R) := (v.1+x*v.2,v.2)
def lower (y:R) (v:R × R) := (v.1,v.2+y*v.1)

theorem scaleUpper (k z x:R) (v:R × R) :
    let g := fun w:R × R => (w.1+z*w.2,k*w.2)
    g (upper (k*x) v) = upper x (g v) := by
  simp [upper]; grind

theorem scaleLower (k z x:R) (v:R × R) :
    let g := fun w:R × R => (k*w.1,w.2+z*w.1)
    g (lower (k*x) v) = lower x (g v) := by
  simp [lower]; grind

theorem threeShears (a b c d t:R) (det:a*d-b*c=1) (inv:c*t=1) (p q:R) :
    upper ((a-1)*t) (lower c (upper ((d-1)*t) (p,q))) =
    (a*p+b*q,c*p+d*q) := by
  have cross : b=(a*d-1)*t := by
    calc
      b=b*(c*t) := by rw [inv]; grind
      _=(a*d-1)*t := by grind
  simp only [upper,lower,Prod.mk.injEq]
  rw [cross]
  grind

theorem pivotShears (a b d:R) (det:a*d=1) (p q:R) :
    lower (-1) (upper ((a-1)*d) (lower a (upper ((b+d-1)*d) (p,q)))) =
    (a*p+b*q,d*q) := by
  rw [threeShears a b a (b+d) d (by grind) det]
  simp [lower]; grind

#print axioms scaleUpper
#print axioms scaleLower
#print axioms threeShears
#print axioms pivotShears

theorem returnColumn (r s W V h t:R)
    (two: 2*t=1) (scale: 9*s*W=5*(2*r+s-2))
    (middle: 2*h=2*r+(1-W)*s) (last: V*h=1) :
    (V*h, 5*t*(V-1)*h + W*s) = (1,0) := by
  have e : 2*(2*W*s-5*(h-1))=0 := by grind
  have f : 2*W*s-5*(h-1)=0 := by
    calc
      _ = t*(2*(2*W*s-5*(h-1))) := by grind
      _ = 0 := by rw [e]; grind
  simp only [Prod.mk.injEq]
  refine ⟨last, ?_⟩
  calc
    _ = t*(2*W*s-5*(h-1))+5*t*(V*h-1) := by grind
    _ = 0 := by rw [f,last]; grind

def exchange (v:R × R) := (v.2,-5*v.1)

theorem exchangeLetter (e:Bool) (v:R × R) :
    exchange (letter e v) = letter (!e) (exchange v) := by
  cases e <;> simp [exchange,letter] <;> grind

theorem exchangeShear (x:R) (v:R × R) :
    exchange (upper x v) = lower (-5*x) (exchange v) := by
  simp [exchange,upper,lower]; grind

#print axioms returnColumn
#print axioms exchangeLetter
#print axioms exchangeShear

theorem tailChoice (a c b d x y t:R) (cross:(a*d-b*c)*t=1)
    (nz:x≠0 ∨ y≠0) : a*y-c*x≠0 ∨ b*y-d*x≠0 := by
  apply Classical.byContradiction
  intro fail
  have h:a*y-c*x=0 := by grind
  have k:b*y-d*x=0 := by grind
  have hx:(a*d-b*c)*x=0 := by grind
  have hy:(a*d-b*c)*y=0 := by grind
  have zero (z:R) (e:(a*d-b*c)*z=0) : z=0 := by
    calc
      z=((a*d-b*c)*t)*z := by rw [cross]; grind
      _=t*((a*d-b*c)*z) := by grind
      _=0 := by rw [e]; grind
  exact nz.elim (fun n => n (zero x hx)) (fun n => n (zero y hy))

#print axioms tailChoice

theorem rowDivision (F : Int → Int → Int) (a b x y:Int)
    (hom:F (11*x) (11*y) % 121=11*F x y % 121)
    (killed:11*F x y % 121=0)
    (prescribed:F (11*x) (11*y) % 121=(11*(a*x+b*y))%121) :
    (a*x+b*y)%11=0 := by
  rw [hom,killed] at prescribed
  omega

theorem rowExtension (x y b s k:Int) (membership:x+b*y=11*s) :
    x+(b+11*k)*y=11*(s+k*y) := by grind

theorem liftSeparation (b k j:Int)
    (eq:(-b+(b+11*k)*1)%121=(-b+(b+11*j)*1)%121) :
    k%11=j%11 := by omega

theorem liftOnOffsets (b k x y:Int) :
    (11*x+(b+11*k)*(11*y))%121=(11*(x+b*y))%121 := by
  have h:11*x+(b+11*k)*(11*y)=11*(x+b*y)+121*(k*y) := by grind
  rw [h]
  omega

#print axioms rowDivision
#print axioms rowExtension
#print axioms liftSeparation
#print axioms liftOnOffsets

theorem exactDet (a b c d k:Int) :
    ((1+11*a)*(11*k+121*d)-121*b*(1+11*c))%121 = (11*k)%121 := by
  have h:(1+11*a)*(11*k+121*d)-121*b*(1+11*c) =
      11*k+121*(a*k+d+11*a*d-b*(1+11*c)) := by grind
  rw [h]
  omega

theorem determinantDisk (a b:Int) :
    4*(a*a-3*a*b+7*b*b)=(2*a-3*b)*(2*a-3*b)+19*b*b := by grind

theorem exactBasisBox (a b:Int) (row:(a+23*b)%121=11)
    (lo:-5≤b) (hi:b≤5) (left:-22≤2*a-3*b) (right:2*a-3*b≤22)
    (edge:b=5 → 2*a-3*b≤3) :
    a=11 ∧ b=0 := by
  have split : b = -5 ∨ b = -4 ∨ b = -3 ∨ b = -2 ∨ b = -1 ∨ b = 0 ∨
      b = 1 ∨ b = 2 ∨ b = 3 ∨ b = 4 ∨ b = 5 := by omega
  rcases split with h|h|h|h|h|h|h|h|h|h|h <;> subst b <;> omega

#print axioms exactDet
#print axioms determinantDisk
#print axioms exactBasisBox

theorem exactBasisDisk (a b:Int) (row:(a+23*b)%121=11)
    (disk:a*a-3*a*b+7*b*b≤121) : a=11 ∧ b=0 := by
  have norm := determinantDisk a b
  let x := 2*a-3*b
  have square (u:Int) : 0≤u*u := by
    by_cases h:0≤u
    · exact Int.mul_nonneg h h
    · have v:0≤ -u := by omega
      have w := Int.mul_nonneg v v
      rw [Int.neg_mul_neg] at w
      exact w
  have xx := square x
  have bb := square b
  have bounds : x*x+19*(b*b)≤484 := by
    have h:19*b*b=19*(b*b) := by grind
    rw [h] at norm
    change 4*_=x*x+19*(b*b) at norm
    omega
  apply exactBasisBox a b row
  · by_cases h:b≤ -6
    · have e := Int.mul_nonneg (show 0≤ -b-6 by omega) (show 0≤ -b+6 by omega)
      have k:(-b-6)*(-b+6)=b*b-36 := by grind
      omega
    · omega
  · by_cases h:6≤b
    · have e := Int.mul_nonneg (show 0≤ b-6 by omega) (show 0≤ b+6 by omega)
      have k:(b-6)*(b+6)=b*b-36 := by grind
      omega
    · omega
  · by_cases h:x≤ -23
    · have e := Int.mul_nonneg (show 0≤ -x-23 by omega) (show 0≤ -x+23 by omega)
      have k:(-x-23)*(-x+23)=x*x-529 := by grind
      omega
    · omega
  · by_cases h:23≤x
    · have e := Int.mul_nonneg (show 0≤ x-23 by omega) (show 0≤ x+23 by omega)
      have k:(x-23)*(x+23)=x*x-529 := by grind
      omega
    · omega
  · intro h
    have v:b*b=25 := by rw [h]; decide
    by_cases u:4≤x
    · have e := Int.mul_nonneg (show 0≤ x-4 by omega) (show 0≤ x+4 by omega)
      have k:(x-4)*(x+4)=x*x-16 := by grind
      omega
    · omega

#print axioms exactBasisDisk

theorem jointDeterminant (r s t:R) :
    r*((r*s-1)*t+s*(2-r*s)*t)-(r*s-1)*t*(r+(1-r*s))=t := by grind

theorem jointOutputs (r s x y:R)
    (fixedX:(r*s-1)*x=0) (fixedY:(r*s-1)*y=0) :
    let first := r*x+(r*s-1)*y
    (first,first+((1-r*s)*x+s*(2-r*s)*y)) = (r*x,r*x+s*y) := by
  simp only [Prod.mk.injEq]
  grind

theorem traceDeterminant (r u t:R) :
    (r*u)*(t*u) = (r*t)*(u*u) := by grind

#print axioms jointDeterminant
#print axioms jointOutputs
#print axioms traceDeterminant

def mixedNorm (x y X Y w b:R) := X*(3*x+w*y)+Y*(b*x+2*y)

theorem mixedSquares (x y X Y w b:R) (cm:w*b=5) :
    3*mixedNorm x y X Y w b=(3*X+b*Y)*(3*x+w*y)+Y*y ∧
    2*mixedNorm x y X Y w b=(2*Y+w*X)*(2*y+b*x)+X*x := by
  unfold mixedNorm
  grind

theorem secondColumn (a b c d f g h t:R)
    (length:f*a+g*c=h) (cross:f*b+g*d=t) :
    h*b=t*a-g*(a*d-b*c) ∧ h*d=t*c+f*(a*d-b*c) := by
  grind

#print axioms mixedSquares
#print axioms secondColumn

theorem columnAmbiguity (x y a c p q u v:R)
    (primitive:u*x+v*y=1) (same:a*y-c*x=p*y-q*x) :
    ∃ t:R, a-p=t*x ∧ c-q=t*y := by
  refine ⟨u*(a-p)+v*(c-q), ?_, ?_⟩
  · calc
      a-p=(a-p)*(u*x+v*y) := by rw [primitive]; grind
      _=_ := by grind
  · calc
      c-q=(c-q)*(u*x+v*y) := by rw [primitive]; grind
      _=_ := by grind

theorem killedAmbiguity (x y a c p q t f g:R)
    (h:a-p=t*x) (k:c-q=t*y) (kill:f*x+g*y=0) :
    f*a+g*c=f*p+g*q := by grind

theorem kernelPullback {X Y Z : Type} (C:X → Y) (A:Y → X)
    (F:X → Z) (D:Y → Z) (sx:X → X) (sz:Z → Z)
    (cancel:∀ p q, sz p=sz q → p=q)
    (adj:∀ p, A (C p)=sx p)
    (commute:∀ p, F (sx p)=sz (F p))
    (division:∀ q, F (A q)=sz (D q)) :
    ∀ p, D (C p)=F p := by
  intro p
  apply cancel
  rw [← division,adj,commute]

#print axioms columnAmbiguity
#print axioms killedAmbiguity
#print axioms kernelPullback

theorem mixedReflection (x y X Y w b:R) :
    mixedNorm x (-b*x-y) X (-w*X-Y) w b = mixedNorm x y X Y w b := by
  unfold mixedNorm
  grind

theorem signReflection (x y k:R) :
    (x,2*x-(x+k*y))=(x,x+(-k)*y) := by
  simp only [Prod.mk.injEq]
  grind

theorem factorThroughLine (x y a b c d:R)
    (h:a=x*c) (j:b=y*c) (u:R) (kill:u*x+d*y=0) :
    u*a+d*b=0 := by grind

#print axioms mixedReflection
#print axioms signReflection
#print axioms factorThroughLine

theorem perpendicularBasis (a b x y u v:R) (unit:a*u+b*v=1) :
    (x,y)=(u*(a*x+b*y)-b*(u*y-v*x),v*(a*x+b*y)+a*(u*y-v*x)) := by
  have p:x=(a*u+b*v)*x := by rw [unit]; grind
  have q:y=(a*u+b*v)*y := by rw [unit]; grind
  simp only [Prod.mk.injEq]
  grind

theorem perpendicularAction (a b c d t:R) :
    (a*(-b*t)+b*(a*t),c*(-b*t)+d*(a*t))=(0,(a*d-b*c)*t) := by
  simp only [Prod.mk.injEq]
  grind

theorem prefixMinor (a b c d x y z w:R) :
    (x*a+y*c)*(z*b+w*d)-(x*b+y*d)*(z*a+w*c)=(x*w-y*z)*(a*d-b*c) := by
  grind

#print axioms perpendicularBasis
#print axioms perpendicularAction
#print axioms prefixMinor

theorem normQuotient (x z t w:R) (h:x*t=z*t*w)
    (cancel:∀ a b:R, a*t=b*t → a=b) : x=z*w := by
  apply cancel
  grind

theorem stableRows (x y a c k:R) (h:11*x=0) :
    ((1+11*a)*x,(1+11*c)*x+11*k*y)=(x,x+11*k*y) := by
  simp only [Prod.mk.injEq]
  grind

theorem sharedAdjustment (x y a c k:R) (h:121*x=0) :
    ((1+11*a)*x,(1+11*c)*x+11*k*y)=
    (2*(28*x)+(a-5)*(22*(28*x)),
     2*(28*x)+(c-5)*(22*(28*x))+k*(11*y)) := by
  simp only [Prod.mk.injEq]
  grind

#print axioms normQuotient
#print axioms stableRows
#print axioms sharedAdjustment

theorem divideRight (a b c d x y u v:R)
    (left:a*u+b*v=1) (right:c*u+d*v=0) :
    (x*a+y*c)*u+(x*b+y*d)*v=x := by
  have h:x=x*(a*u+b*v) := by rw [left]; grind
  have g:y*(c*u+d*v)=0 := by rw [right]; grind
  grind

theorem padFive (x:R) (h:121*x=0) :
    (3:R)^5*x=x := by grind

theorem exactFirst (a x:R) (unit:∃ y:R,x*y=1)
    (agree:a*x=2*x) : a=2 := by
  obtain ⟨y,h⟩ := unit
  have u:a*(x*y)=2*(x*y) := by grind
  rw [h] at u
  grind

#print axioms divideRight
#print axioms padFive
#print axioms exactFirst

theorem orderDiskIdentity (a b:R) :
    4*(a*a-3*a*b+7*b*b)=(2*a-3*b)^2+19*b*b := by grind

def smallOrder : List (Int × Int) :=
  [(-2,-1),(-1,-1),(-2,0),(-1,0),(0,0),(1,0),(2,0),(1,1),(2,1)]

def orderDegree (x:Int × Int) : Int :=
  x.1*x.1-3*x.1*x.2+7*x.2*x.2

def differentialPairs (u v:Int) :=
  (smallOrder.flatMap fun x => smallOrder.map fun y => (x,y)).filter fun (x,y) =>
    x.1 % 7 == u && y.1 % 7 == v && orderDegree x + orderDegree y == 6

theorem originalRow : differentialPairs 1 2 = [((1,0),(2,1))] := by decide

theorem complementaryRow :
    (differentialPairs 1 1).filter (fun (x,_) => (x.1+x.2)%11 == 2) =
      [((1,1),(1,0))] := by decide

theorem quadraticCoordinates (x y b:R) :
    (b*x+2*y)-b*x=2*y := by grind

#print axioms orderDiskIdentity
#print axioms originalRow
#print axioms complementaryRow
#print axioms quadraticCoordinates

theorem oppositeDual (a b c d x y:R) (det:a*d-b*c=1) :
    (a*(-(b*x+d*y))+b*(a*x+c*y),c*(-(b*x+d*y))+d*(a*x+c*y))=(-y,x) := by
  have hx:(a*d-b*c)*x=x := by rw [det]; grind
  have hy:(a*d-b*c)*y=y := by rw [det]; grind
  simp only [Prod.mk.injEq]
  grind

theorem rotatedNorm (x y r s:R) :
    (-y)*(-s)+x*r=r*x+s*y := by grind

theorem rankOneSquare (x y r s u v:R) :
    r*(x*(r*u+s*v))+s*(y*(r*u+s*v))=(r*x+s*y)*(r*u+s*v) := by grind

#print axioms oppositeDual
#print axioms rotatedNorm
#print axioms rankOneSquare

theorem coverShearDet (x y r s:R) :
    (1+x*r)*(1+y*s)-(x*s)*(y*r)=1+r*x+s*y := by grind

theorem coverLiftDet (x y t:R) :
    (1-x*t*y)*(1+y*t*x)-(x*t*x)*(-y*t*y)=1 := by grind

#print axioms coverShearDet
#print axioms coverLiftDet

theorem mixedSplitRows (x y:R) (q:11*x=0) (r:11*y=0) :
    (x,x+6*(9*x+2*y))=(x,y) := by
  simp only [Prod.mk.injEq]
  grind

theorem signedAddition (a b c d x y:R) :
    (a*x+b*y)-(c*x+d*y)=(a-c)*x+(b-d)*y := by grind

theorem sharedFive (x y:R) (q:11*x=0) (r:11*y=0) :
    let s:=x+y
    let t:=s+y
    let u:=t+s
    let v:=u+t
    let w:=v+t
    (-v,-w)=(8*x+6*y,7*x+4*y) := by
  simp only [Prod.mk.injEq]
  grind

#print axioms mixedSplitRows
#print axioms signedAddition
#print axioms sharedFive

theorem signedCache (a b x y:R) :
    (-a)*x+(-b)*y= -(a*x+b*y) := by grind

theorem independentCoordinates (a b c d x y:R) :
    (d*(a*x+b*y)-b*(c*x+d*y),a*(c*x+d*y)-c*(a*x+b*y))=
    ((a*d-b*c)*x,(a*d-b*c)*y) := by
  simp only [Prod.mk.injEq]
  grind

theorem missingCost (spent lower left extra budget:Nat)
    (estimate:budget≤spent+lower*left) (need:left≤extra) :
    budget≤spent+lower*extra := by
  exact Nat.le_trans estimate (Nat.add_le_add_left (Nat.mul_le_mul_left lower need) spent)

#print axioms signedCache
#print axioms independentCoordinates
#print axioms missingCost

theorem rotateProjection (p r t:R) (a:(p-1)*r=2*t) (b:p*t=t) (j:R) :
    p*(r+j*t)=r+(j+2)*t := by grind

theorem sameAdmission (p r t:R) (b:p*t=t) (j:R) :
    (p-1)*(r+j*t)=(p-1)*r := by grind

theorem carryCap (m a b z c l:Int) (ha: -m ≤ a) (hb: -m ≤ b)
    (hz: -11 ≤ z) (hc:c=z+7*m+3*a+b) (bound:c≤l) :
    3*m≤l+11 := by omega

theorem doubledWeight (x y b:Nat) (p:x≤b) (q:y≤b) :
    x+y≤2*b := by omega

#print axioms rotateProjection
#print axioms sameAdmission
#print axioms carryCap
#print axioms doubledWeight

theorem shiftReassociate (a b c u v:R) :
    u*(a+b)+v*c=(v*c+u*a)+u*b := by grind

theorem signedSwap (a u v:R) (h:u*v=1) :
    u*(a+v*a)=a+u*a ∧ (-u)*(a-v*a)=a-u*a := by grind

theorem sevenPolynomial (p:R) :
    let x := 1+p^3
    let y := x-p^2*x
    let z := y+x
    let u := z-p
    let v := u-p^2*z
    let w := v-p*u
    (-(w-p^2*v))= -2+3*p+4*p^2-4*p^3-2*p^4+5*p^5-4*p^7+p^9 := by
  grind

#print axioms shiftReassociate
#print axioms signedSwap
#print axioms sevenPolynomial

theorem sevenReduction (p:R) (h:p^2+3*p+7=0) :
    -2+3*p+4*p^2-4*p^3-2*p^4+5*p^5-4*p^7+p^9=9070+776*p := by
  have z:(p^2+3*p+7)*(p^7-3*p^6-2*p^5+27*p^4-62*p^3-5*p^2+445*p-1296)=0 := by
    rw [h]
    grind
  grind

#print axioms sevenReduction

theorem sharedTwelve (x:R) (h:x^11=1) :
    (1+x^6)*(1+x+x^2)*(1+x^3)=
    1+(1+x+x^2+x^3+x^4+x^5+x^6+x^7+x^8+x^9+x^10) := by grind

theorem traceDifference (x y:R) :
    (x+y=0) ↔ (y= -x) := by
  constructor <;> intro h <;> grind

attribute [local instance] Semiring.natCast
theorem shiftedPrimary (s:R) (h:s^2=0) (n:Nat) :
    (1+s)^n=1+(n:R)*s := by
  induction n with
  | zero => grind
  | succ n ih =>
    rw [Lean.Grind.Semiring.pow_succ, ih]
    grind

#print axioms sharedTwelve
#print axioms traceDifference
#print axioms shiftedPrimary

theorem sharedEleven (x:R) :
    let v := (1+x^3)*(1+x+x^2)
    v+x^5*(v-1)=1+x+x^2+x^3+x^4+x^5+x^6+x^7+x^8+x^9+x^10 := by grind

theorem reuseComparison (u v a b c:R) (h:u+a*v=0) :
    b*u+c = c-b*a*v := by grind

theorem signedCancellation (a b u v s t:R) (hk:a+s*b=0)
    (hr:u+s*v=t) (ht:t*t=1) :
    t*(a+s*b)=0 ∧ t*(u+s*v)=1 := by
  rw [hk, hr]
  grind

#print axioms sharedEleven
#print axioms reuseComparison
#print axioms signedCancellation

theorem treeSplit (x y z w:R) :
    ((x+y)+z)+w=(x+z)+(y+w) := by grind

theorem treeExpansion (x u b:R) (h:x^11=1) :
    (b+x^2*b)-x^9*(b+x^2*u)=(1+x^2-x^9)*b-u := by grind

theorem treeComplement :
    let x : Int := 12424425
    let a := 249318+x^8*38899
    let b := a+x^7*1221577
    a%16341293=14234707 ∧ b%16341293=9006213 ∧
      ((b+x^2*b)-x^9*(b+x^2*38899))%16341293=0 := by decide

theorem treeRational :
    let a : Int := 3+5
    let b := a+9
    ((b+b)-(b+5))%11=1 := by decide

#print axioms treeSplit
#print axioms treeExpansion
#print axioms treeComplement
#print axioms treeRational

theorem thirdRotation (p r t:R) (h:(p-1)*r=2*t) (ht:p*t=t) :
    p^3*r=r+6*t := by grind

theorem unitIdempotent (e u:R) (hu:u*e=1) (he:e*e=e) :
    e=1 := by grind

theorem orthogonalComponents (e:R) (he:e*e=e) :
    (1-e)*(1-e)=1-e ∧ e*(1-e)=0 := by grind

theorem jointScalarLaw (e x y n:R) :
    (y=n*x) ↔ (e*y=n*(e*x) ∧ (1-e)*y=n*((1-e)*x)) := by
  constructor <;> intro h <;> grind

#print axioms thirdRotation
#print axioms unitIdempotent
#print axioms orthogonalComponents
#print axioms jointScalarLaw

theorem pairPrimary :
    let x : Int := 1973379585
    (922*x^3+388*x^6-16341293)%1977296453=0 := by decide

theorem pairOther :
    let x : Int := 1973379585
    (-1798*x^8-3757*x^9+16341292)%1977296453=0 := by decide

theorem pairWeights :
    2^10 < (1310:Nat) ∧ 1310 ≤ 2^11 ∧
    2^12 < (5555:Nat) ∧ 5555 ≤ 2^13 := by decide

theorem mixtureDifference (r k:Nat) :
    821*r+820*k+25*k = 730*r+845*k+91*r := by omega

#print axioms pairPrimary
#print axioms pairOther
#print axioms pairWeights
#print axioms mixtureDifference

theorem complementaryRecovery (e x:R) :
    x-(1-e)*x=e*x := by grind

theorem matrixSetupSaving (n:Nat) (h:2 ≤ n) :
    9*141+121*n < 6*141*n := by omega

theorem normBlocks (a b c d e f g h i j k:R) :
    let u := b*((c*d)*(e*f))
    let v := g*((h*i)*(j*k))
    a*(u*v)=a*b*c*d*e*f*g*h*i*j*k := by grind

theorem normInverse (x t v:R) (hn:x*t=v) (hu:v^6=1) :
    x*(v^5*t)=1 := by grind

#print axioms complementaryRecovery
#print axioms matrixSetupSaving
#print axioms normBlocks
#print axioms normInverse

theorem traceThree (x:R) (h:x^11=1) :
    let v := (1+x)*(1+x^2)*(1+x^3)*(1+x^4)
    v+x^2+x^5*v=3*(1+x+x^2+x^3+x^4+x^5+x^6+x^7+x^8+x^9+x^10) := by grind

theorem bridgeFormula (r t k l a b c d x y:R) (hr:r*t=t) (ht:t^2=0) :
    let p := r*x
    let q := p+k*t*y
    let z := r^2*(a+b)*x+b*k*t*y
    r*(a*p+b*q)=z ∧ r*(a*p+b*q)+l*t*(c*p+d*q)=z+l*(c+d)*t*x := by grind

theorem bridgeDeterminant (w b k l t:R) :
    w*(b*k)-(w+l*t)*(b*k)= -(b*k*l*t) := by grind

theorem bridgeRecovery (u v a b c x y:R) (ha:u*a=1) (hb:v*b=1) :
    let p := c*x+a*y
    let q := p+b*x
    v*(q-p)=x ∧ u*(p-c*(v*(q-p)))=y := by grind

#print axioms traceThree
#print axioms bridgeFormula
#print axioms bridgeDeterminant
#print axioms bridgeRecovery

theorem traceFactorization (t p a b:R) :
    t*a+(p-1)*t*b=t*(a+(p-1)*b) := by grind

theorem residualMultiplier (m n u v:R) (h₂:2*m=n*u) (h₃:3*m=n*v) :
    m=n*(v-u) := by grind

theorem recoverSecondColumn (a b c d f g x y z:R)
    (h:f*a+g*c=x) (hs:f*b+g*d=y) (hd:a*d-b*c=z) :
    x*b=y*a-g*z ∧ x*d=y*c+f*z := by grind

theorem multiplierValues :
    let t : Nat := 11*16341293
    21*t=3774838683 ∧ 67*t=12043532941 ∧
      36*3^22*t^2=36502979024838667730985070596 := by decide

#print axioms traceFactorization
#print axioms residualMultiplier
#print axioms recoverSecondColumn
#print axioms multiplierValues

theorem residualDetProduct (a b c d e f g h:R) :
    (a*e+b*g)*(c*f+d*h)-(a*f+b*h)*(c*e+d*g) =
    (a*d-b*c)*(e*h-f*g) := by grind

theorem residualRightDivision (a b c d x y u v k:R)
    (hu:a*u+b*v=k) (hv:c*u+d*v=0) :
    (x*a+y*c)*u+(x*b+y*d)*v=x*k := by grind

theorem residualLeftDivision (a b c d x y u v k:R)
    (hu:u*a+v*c=k) (hv:u*b+v*d=0) :
    u*(a*x+b*y)+v*(c*x+d*y)=k*x := by grind

theorem cubicResidueCycle :
    let z : Nat := 3
    z%11=3 ∧ z^2%11=9 ∧ z^3%11=5 ∧ z^4%11=4 ∧ z^5%11=1 := by decide

#print axioms residualDetProduct
#print axioms residualRightDivision
#print axioms residualLeftDivision
#print axioms cubicResidueCycle

theorem centralizerNorm (a b z:R) (hz:z*z=z-21) :
    (a+b*z)*(a+b*(1-z))=a*a+a*b+21*b*b := by grind

theorem centralizerBound (a b:R) :
    4*(a*a+a*b+21*b*b)=(2*a+b)^2+83*b*b := by grind

#print axioms centralizerNorm
#print axioms centralizerBound

theorem relationTransport (a b c d u v x y:R) :
    (u*d-v*c)*(a*x+b*y)+(v*a-u*b)*(c*x+d*y) =
    (a*d-b*c)*(u*x+v*y) := by grind

theorem twoIdeals (a b u v x y:R) (hc:u*a+v*b=1) (he:a*x=b*y) :
    a*x=a*b*(u*y+v*x) := by grind

theorem scalarProductReturn (a b c d x y u v l:R)
    (h₁:x*a+y*c=l) (h₂:x*b+y*d=0) (h₃:u*a+v*c=0) (h₄:u*b+v*d=l) :
    let t:=a*d-b*c
    t*x=l*d ∧ t*y= -l*b ∧ t*u= -l*c ∧ t*v=l*a := by grind

theorem scalarThreshold (n h r:Int) (hn:0<n) (hr:r^2≤36*h)
    (hb:36*h<n^2) (hd:n ∣ r) : r=0 := by
  obtain ⟨s,hs⟩:=hd
  have hh:r^2<n^2:=Int.lt_of_le_of_lt hr hb
  have hrn:r<n := by
    apply Classical.byContradiction
    intro h
    have he:=Int.mul_self_le_mul_self (Int.le_of_lt hn) (Int.le_of_not_gt h)
    grind
  have hl: -r<n := by
    apply Classical.byContradiction
    intro h
    have he:=Int.mul_self_le_mul_self (Int.le_of_lt hn) (Int.le_of_not_gt h)
    grind
  rcases Int.lt_trichotomy s 0 with h|h|h
  · have he:=Int.mul_le_mul_of_nonneg_left (show s≤ -1 by omega) (Int.le_of_lt hn)
    grind
  · grind
  · have he:=Int.mul_le_mul_of_nonneg_left (show 1≤s by omega) (Int.le_of_lt hn)
    grind

#print axioms relationTransport
#print axioms twoIdeals
#print axioms scalarProductReturn
#print axioms scalarThreshold

theorem primitiveDivision (a b c d u v w x l r p q s t:R)
    (h:u*a+v*b+w*c+x*d=1)
    (ha:l*a=r*p) (hb:l*b=r*q) (hc:l*c=r*s) (hd:l*d=r*t) :
    l=r*(u*p+v*q+w*s+x*t) := by grind

theorem contentReturn (a b c d g e:R) :
    (e*d)*(g*a)+(-e*b)*(g*c)=g*e*(a*d-b*c) ∧
    (e*d)*(g*b)+(-e*b)*(g*d)=0 := by grind

theorem reverseColumn (a b c d f g u v t:R)
    (h:f*b+g*d=u) (k:f*a+g*c=v) (hd:a*d-b*c=t) :
    u*a=v*b+g*t ∧ u*c=v*d-f*t := by grind

theorem nearestRadius (x y u v:Int)
    (h:u*u+v*v ≤ x*x+y*y) :
    (x-u)^2+(y-v)^2 ≤ 4*(x*x+y*y) := by
  have sq : ∀ a:Int, 0≤a*a := by
    intro a
    cases Int.le_total 0 a with
    | inl k => exact Int.mul_nonneg k k
    | inr k =>
      have ht:=Int.mul_nonneg (show 0≤ -a by omega) (show 0≤ -a by omega)
      grind
  have hp:=sq (x+u)
  have hq:=sq (y+v)
  grind

#print axioms primitiveDivision
#print axioms contentReturn
#print axioms reverseColumn
#print axioms nearestRadius

theorem scalarRelations (s t a b x y:R) (h:t*s=1) :
    a*(s*x)+b*(s*y)=0 ↔ a*x+b*y=0 := by
  constructor
  · intro k
    have j:=congrArg (fun z=>t*z) k
    grind
  · intro k
    grind

theorem fusedForward (x y p:R) :
    let z:=x+p*(y-x)
    z=(1-p)*x+p*y ∧ z+3*(3*x+p*x)=(10+2*p)*x+p*y := by grind

theorem fusedRound (x y p:R) (hp:p*p= -3*p-7) :
    let z:=x+p*(y-x)
    let w:=z+3*(3*x+p*x)
    p*(w-z)= -21*x ∧ z+p*(w-z)+3*(3*z+p*z)-w= -21*y := by grind

theorem shiftCongruence (a b s u x y:R) (hs:u*s=1)
    (hx:x=a*s) (hy:y=b*s) : u*x=a ∧ u*y=b := by grind

theorem diagonalKernel (x t:R) (hx:x+t=0) (ht:t=10*x) : 11*x=0 := by grind

theorem tameEleven (g r:Int) (hg:0≤g) (hr:0≤r)
    (he:18=11*(2*g-2)+10*r) : g=0 ∧ r=4 := by omega

theorem fourBranches (i j:Nat) (hi:i≤2) : i+5*j≠4 := by omega

theorem tangentOrbit (a b c d e f g h i j:Nat)
    (ha:a=b) (hb:b=c) (hc:c=d) (hd:d=e) (he:e=f)
    (hf:f=g) (hg:g=h) (hh:h=i) (hi:i=j) :
    a+b+c+d+e+f+g+h+i+j≠4 := by omega

#print axioms scalarRelations
#print axioms fusedForward
#print axioms fusedRound
#print axioms shiftCongruence
#print axioms diagonalKernel
#print axioms tameEleven
#print axioms fourBranches
#print axioms tangentOrbit

theorem fourBlockBound (a b c d e f : Nat) (ha:a≤1) (hb:b≤2)
    (hc:c≤2) (hd:d≤2) (he:e≤2) (hf:f=0) : a+b+c+d+e+f<10 := by omega

theorem graphArea (a b t x y u v:R) :
    (a*x-7*b*y)*(b*u+(a+t*b)*v)-(a*u-7*b*v)*(b*x+(a+t*b)*y)=
    (a*a+t*a*b+7*b*b)*(x*v-u*y) := by grind

theorem normFiber (a b t n:R) (h:a*a+t*a*b+7*b*b=n) :
    (2*a+t*b)^2=4*n+(t*t-28)*b*b := by grind

theorem planeNumerics :
    (3744:Nat)^2 % 19183=13946 ∧
    (8117+8485*13946:Nat)%19183=0 ∧ (19183:Nat)^2=367987489 := by decide

#print axioms fourBlockBound
#print axioms graphArea
#print axioms normFiber
#print axioms planeNumerics

theorem orbitSets (n m r:Nat) (h:n=2+11*m) (k:n=11*r) : False := by omega

theorem cosetSigns (n:Nat) (v:n%11=1)
    (t:n=2 ∨ n=4 ∨ n=8 ∨ n=16 ∨ n=32 ∨ n=64) : False := by omega

theorem eigenlineRatio {S:Type} [Ring S] (u x y:S)
    (h:(u*x=x*u ∧ u*y=y*u) ∨ (u*x= -(x*u) ∧ u*y= -(y*u))) :
    u*(x*y)=x*y*u := by
  rcases h with ⟨ha,hb⟩|⟨ha,hb⟩
  · rw [← Semiring.mul_assoc, ha, Semiring.mul_assoc, hb, ← Semiring.mul_assoc]
  · rw [← Semiring.mul_assoc, ha, Ring.neg_mul, Semiring.mul_assoc, hb, Ring.mul_neg, AddCommGroup.neg_neg, ← Semiring.mul_assoc]

theorem dualUnit (u v a b:R) (h:u*v=1) (k:a*b=1) :
    (u*a)*(b*v)=1 := by grind

theorem imaginaryInverse (x y:R) (hx:x*x= -19) (hy:y*y= -11) :
    (35*x+46*y)*(35*x-46*y)=1 := by grind

theorem rationalCorrection :
    (7*10*25:Nat)%11=1 ∧ (67722959*176311374:Nat)%179754223=1 := by decide

theorem polarizationDivision (d q x y:R) (h:d*q=11) (k:x=y*d) :
    x*q=11*y := by grind

theorem planeCorrection :
    (10541:Nat)^2%19183=4745 ∧ (17523+11118*4745:Nat)%19183=0 := by decide

#print axioms orbitSets
#print axioms cosetSigns
#print axioms eigenlineRatio
#print axioms dualUnit
#print axioms imaginaryInverse
#print axioms rationalCorrection
#print axioms polarizationDivision
#print axioms planeCorrection

theorem biquadraticPrime (p G:R) (hp:p*p= -3*p-7) (hG:G*G= -11) :
    ((-10+3*p)+(5+2*p)*G)*((-10+3*p)-(5+2*p)*G)=4+p := by grind

theorem biquadraticReal (p G:R) (hp:p*p= -3*p-7) (hG:G*G= -11) :
    ((-10+3*p)+(5+2*p)*G)*((-19-3*p)+(1+2*p)*G)=506-35*(2*p+3)*G := by grind

theorem classDivisibility :
    (6^2:Nat)%11=3 ∧ (6^4:Nat)%11=9 ∧ (6^5:Nat)%11=10 := by decide

theorem normTransitions :
    (4745*12732^2:Nat)%19183=13946 ∧
    (13946*12732^2:Nat)%19183=11165 ∧
    (11165*12732^2:Nat)%19183=1160 ∧
    (1160*12732^2:Nat)%19183=18307 ∧
    (18307*12732^2:Nat)%19183=13362 := by decide

theorem orbitPeriods :
    95920=5*19184 ∧ 95920=11*8720 ∧ 95920=22*4360 ∧
    95920*32295=8720*355245 := by decide

theorem planeLift (x y a b c d:R) (h:a*d-b*c=1) :
    d*(a*x+b*y)-b*(c*x+d*y)=x ∧ a*(c*x+d*y)-c*(a*x+b*y)=y := by grind

#print axioms biquadraticPrime
#print axioms biquadraticReal
#print axioms classDivisibility
#print axioms normTransitions
#print axioms orbitPeriods
#print axioms planeLift


theorem mixedCyclotomicInverse (a b c s:R) (h:a*b=s) (k:s*c=1) : a*(b*c)=1 := by grind

theorem correctionCount : (31:Nat)^4=923521 ∧ (31:Nat)^5=28629151 := by decide

theorem returnDegree :
    (11:Nat)^5*19183^4=21808687676139631262171 ∧
    (144232842*24748583:Nat)%179754223=1 := by decide

theorem matchedSavings :
    (33923066:Nat)-25884105=8038961 ∧ (33939809:Nat)-25900848=8038961 := by decide

theorem liftDifference (p q hq hp hd:R) (h:hq-hp=hd) (i:hp=p) (j:hd=0) :
    hq=p ∧ q-hq=q-p := by grind

theorem fiveTerms :
    (1+7^10+7^11:Nat)%11=(7^16+7^22:Nat)%11 ∧
    (1+5554^10+5554^11:Nat)%19183=(5554^16+5554^22:Nat)%19183 := by decide

theorem momentIdentity (a b x y:R) :
    (a*a*x+b*b*y)*(x+y)-(a*x+b*y)^2=x*y*(a-b)^2 := by grind

theorem scalarExtent : (11:Nat)*351=3861 ∧ 11*22=242 ∧ 11*3197=35167 := by decide

#print axioms mixedCyclotomicInverse
#print axioms correctionCount
#print axioms returnDegree
#print axioms matchedSavings
#print axioms liftDifference
#print axioms fiveTerms
#print axioms momentIdentity
#print axioms scalarExtent


theorem towerTwist : (7:Nat)^5+1-33=11*1525 ∧ 7^5%11=10 := by decide

theorem rotatePowers : (7:Nat)^11%11=7 ∧ 322%10=2 ∧ 351%10=1 ∧ 7^2%11=5 := by decide

theorem towerReturns :
    (7^2+7:Nat)%11=1 ∧ 7^3%11=2 ∧ 5554^3%19183=14804 := by decide

theorem towerPanel :
    (916400+713100:Nat)+257650=930500+956650 ∧
    458506+85731+199845+192960=937042 ∧ 937042-839542=97500 := by decide

theorem slotNumerator (n d m x a y u v:R)
    (h:m*d=n) (i:u=m*m-x-a) (j:v=m*(x-u)-y) :
    u*d^2=n^2-(x+a)*d^2 ∧ v*d^3=n*(x*d^2-u*d^2)-y*d^3 := by grind

theorem towerLine (x y a b h r:R) :
    (-y-b)*(h-a)=(r-b)*(x-a) ↔ a*y+b*x=h*(y+b)+r*(x-a) := by grind

theorem towerCounts : (295305:Nat)*141+14955*11=41802510 ∧
    46805*141+184170*11=8625375 := by decide

theorem coefficientCheck (u v w z:R) (h:u+v=w+z) : u-w=z-v := by grind

#print axioms towerTwist
#print axioms rotatePowers
#print axioms towerReturns
#print axioms towerPanel
#print axioms slotNumerator
#print axioms towerLine
#print axioms towerCounts
#print axioms coefficientCheck


theorem defectSplit (x:R) :
    1744*(11*x)-19183*x=x := by grind

theorem residueDeterminant (a b:R) :
    a*(a+10230*b)-b*(-7*b)=a*a+10230*a*b+7*b*b := by grind

theorem linearKernelCount :
    (19183:Nat)^3-19183^2=7058736013998 := by decide

theorem signatureKernelSize :
    (512:Nat)*2=1024 ∧ 22*872=19184 ∧ 11*1744=19184 := by decide

theorem relativeNormCount :
    (418:Nat)^4*55=1679066189680 ∧ 44*21296=2^6*11^4 := by decide

theorem deviationPair (x y z:R) :
    (x-y)^2+(x+y-2*z)^2=2*((x-z)^2+(y-z)^2) := by grind

theorem classCounts :
    (55:Nat)*1744=95920 ∧ 55*19184=1055120 ∧ 11*8720=95920 := by decide

theorem normProduct (x y a b:R) (h:x*y=a) : (x*b)*y=a*b := by grind

theorem compositeDegree :
    (23:Nat)^10*11=455691623350139 ∧ 8*11990=95920 := by decide

theorem unitRatioCancellation (r h:R) (t:r*h^2=1) (n:Nat) :
    r^n*(h^2)^n=1 := by
  induction n with
  | zero => grind
  | succ n ih => rw [Semiring.pow_succ, Semiring.pow_succ (h^2)]; grind

theorem cycleParity (m:Nat) (h:m=872) : 2*m=1744 := by grind

theorem smallerSteps :
    (2:Nat)^10>22 ∧ 3^5>22 ∧ 5^5>22 ∧ 7^10>22 ∧
    13^2>22 ∧ 17^2>22 ∧ 19^2>22 := by decide

#print axioms defectSplit
#print axioms residueDeterminant
#print axioms linearKernelCount
#print axioms signatureKernelSize
#print axioms relativeNormCount
#print axioms deviationPair
#print axioms classCounts
#print axioms normProduct
#print axioms compositeDegree
#print axioms unitRatioCancellation
#print axioms cycleParity
#print axioms smallerSteps

end CM19
