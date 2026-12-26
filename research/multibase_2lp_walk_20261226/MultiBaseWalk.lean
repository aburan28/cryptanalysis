import Mathlib.Tactic.Abel

variable {A : Type*} [AddCommGroup A]

theorem multibase_hit_coefficients
    (R WalkTarget BaseWalk HitBase LeftLp RightLp : A)
    (state : R = WalkTarget + BaseWalk)
    (hit : R = HitBase + LeftLp + RightLp) :
    WalkTarget = (HitBase - BaseWalk) + LeftLp + RightLp := by
  calc
    WalkTarget = (WalkTarget + BaseWalk) - BaseWalk := by abel
    _ = R - BaseWalk := by rw [← state]
    _ = (HitBase + LeftLp + RightLp) - BaseWalk := by rw [hit]
    _ = (HitBase - BaseWalk) + LeftLp + RightLp := by abel

#print axioms multibase_hit_coefficients
