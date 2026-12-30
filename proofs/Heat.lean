import Projection

namespace Lightcone

def neighbours : List Nat → (Nat → Rat) → Rat
  | [], _ => 0
  | i :: rest, x => x i + neighbours rest x

theorem neighbourBound (x v : Nat → Rat) (q : Rat)
    (h : ∀ i, (x i).abs ≤ q * v i) (row : List Nat) :
    (neighbours row x).abs ≤ q * neighbours row v := by
  induction row with
  | nil => simp [neighbours]
  | cons a rest ih =>
    simp only [neighbours]
    apply Rat.le_trans (triangle _ _)
    have ha := h a
    grind

/- A finite Dirichlet stencil with diagonal D and unit neighbour coefficients.
   v is a positive comparison function with A v ≥ 1. q is the largest ratio
   |x|/v on the finite grid. A bound on the source then bounds every cell. -/
theorem barrier (D x f v : Nat → Rat) (N : Nat → List Nat) (q F B : Rat)
    (qpos : 0 ≤ q) (bpos : 0 ≤ B)
    (positive : ∀ i, 0 ≤ D i) (majorant : ∀ i, D i * v i ≥ 1 + neighbours (N i) v)
    (bounded : ∀ i, v i ≤ B)
    (eq : ∀ i, D i * x i = f i + neighbours (N i) x)
    (rhs : ∀ i, (f i).abs ≤ F)
    (h : ∀ i, (x i).abs ≤ q * v i)
    (attained : ∃ i, (x i).abs = q * v i) : ∀ i, (x i).abs ≤ F * B := by
  obtain ⟨m,hm⟩ := attained
  have lhs := Rat.mul_le_mul_of_nonneg_left (majorant m) qpos
  have rhs1 := triangle (f m) (neighbours (N m) x)
  rw [← eq m,productAbs,Rat.abs_of_nonneg (positive m),hm] at rhs1
  have hn := neighbourBound x v q h (N m)
  have hf := rhs m
  have le : q ≤ F := by grind
  intro i
  have vi := Rat.mul_le_mul_of_nonneg_left (bounded i) qpos
  exact Rat.le_trans (h i) (Rat.le_trans vi (Rat.mul_le_mul_of_nonneg_right le bpos))

theorem probeBound (x : Nat → Rat) (radius observation estimate : Rat)
    (residual : Row) (h : ∀ i, (x i).abs ≤ radius)
    (identity : observation - estimate = dot residual x) :
    (observation - estimate).abs ≤ weight residual * radius := by
  rw [identity]
  exact rowBound x radius h residual

#print axioms barrier
#print axioms probeBound
end Lightcone
