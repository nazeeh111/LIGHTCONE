import Std

/- Exact realification of a finite complex system. A row is a sparse list of
   (coefficient, column) pairs. Repeated columns and empty rows are allowed.
   No numerical oracle is used by the proof. -/
namespace Lightcone

abbrev Row := List (Rat × Nat)

def dot : Row → (Nat → Rat) → Rat
  | [], _ => 0
  | (a,i) :: r, x => a * x i + dot r x

def weight : Row → Rat
  | [] => 0
  | (a,_) :: r => a.abs + weight r

theorem triangle (x y : Rat) : (x+y).abs ≤ x.abs+y.abs := by
  simp only [Rat.abs]
  split <;> split <;> split <;> grind

theorem productAbs (x y : Rat) : (x*y).abs = x.abs*y.abs := by
  have pos : 0 ≤ x.abs*y.abs := Rat.mul_nonneg Rat.abs_nonneg Rat.abs_nonneg
  have signs : (x*y = x.abs*y.abs) ∨ (x*y = -(x.abs*y.abs)) := by
    simp only [Rat.abs]
    split <;> split <;> grind
  cases signs with
  | inl h => rw [h, Rat.abs_of_nonneg pos]
  | inr h => rw [h, Rat.abs_neg, Rat.abs_of_nonneg pos]

theorem rowBound (x : Nat → Rat) (u : Rat) (h : ∀ i, (x i).abs ≤ u) (r : Row) :
    (dot r x).abs ≤ weight r * u := by
  induction r with
  | nil => simp [dot, weight]
  | cons entry r ih =>
    obtain ⟨a,i⟩ := entry
    simp only [dot,weight]
    apply Rat.le_trans (triangle _ _)
    rw [productAbs]
    have hp := Rat.mul_le_mul_of_nonneg_left (h i) (Rat.abs_nonneg (x := a))
    grind

/- e = exact current minus the trial, w = negative inverse times residual,
   E = I - R A. u is the maximum absolute real component of e. Finite
   arrays are extended by zeros. The bound is on each row of the *corrected*
   observation, including a row that mixes real and imaginary components. -/
theorem observationBound (e w : Nat → Rat) (E : Nat → Row) (u d rho : Rat)
    (nonnegative : 0 ≤ d) (contract : d < 1)
    (errorMax : ∀ i, (e i).abs ≤ u) (attains : ∃ i, (e i).abs = u)
    (defect : ∀ i, weight (E i) ≤ d)
    (residual : ∀ i, (w i).abs ≤ rho)
    (identity : ∀ i, e i = w i + dot (E i) e) (q : Row) :
    (dot q (fun i => e i - w i)).abs ≤ weight q * (d * (rho / (1-d))) := by
  obtain ⟨m,hm⟩ := attains
  have upos : 0 ≤ u := Rat.le_trans Rat.abs_nonneg (errorMax m)
  have each (i : Nat) : (dot (E i) e).abs ≤ d*u :=
    Rat.le_trans (rowBound e u errorMax (E i))
      (Rat.mul_le_mul_of_nonneg_right (defect i) upos)
  have h1 : u ≤ rho + d*u := by
    have h := triangle (w m) (dot (E m) e)
    rw [← identity m, hm] at h
    have hr := residual m
    have he := each m
    grind
  have hd : 0 < 1-d := by grind
  have hu : u ≤ rho / (1-d) := by
    apply Rat.le_of_mul_le_mul_right _ hd
    rw [Rat.div_mul_cancel (by grind)]
    grind
  apply rowBound
  intro i
  have diff : e i - w i = dot (E i) e := by
    have eq := identity i
    grind
  rw [diff]
  exact Rat.le_trans (each i) (Rat.mul_le_mul_of_nonneg_left hu nonnegative)

/- One scalar Gaussian elimination, including the recovered unknown.
   The guarded hypothesis supplies a checked inverse of the pivot. -/
theorem eliminate (a b c d f g inv y : Rat) (pivot : a*inv=1)
    (reduced : (d-c*inv*b)*y = g-c*inv*f) :
    let x := inv*(f-b*y)
    (a*x+b*y=f ∧ c*x+d*y=g) := by
  dsimp
  constructor
  · rw [← Rat.mul_assoc, pivot]
    grind
  · grind

/- U and V are one row and one column after a pivot. A signed border
   permits the reverse operation on a previously constrained coordinate. -/
theorem unpivot (a b c d i s t : Rat) (h : a*i=1) (hs : s*t=1) :
    (d-c*i*b) - (-c*i*s)*(-a*t*t)*(-s*i*b) = d := by
  have h1 : (-c*i*s)*(-a*t*t)*(-s*i*b) = -(c*i*b)*(a*i)*(s*t)*(s*t) := by grind
  rw [h1,h,hs]
  grind

#print axioms observationBound
#print axioms eliminate
#print axioms unpivot
end Lightcone
