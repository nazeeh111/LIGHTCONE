import Heat

namespace Lightcone

/- Compare a signed error with a constant plus q times a positive strict
   barrier. Boundary ghost contributions have already moved to the residual. -/
private theorem affineBound (x v : Nat → Rat) (b q : Rat)
    (h : ∀ i, (x i).abs ≤ b + q * v i) (row : List Nat) :
    (neighbours row x).abs ≤ neighbours row (fun _ => b) + q * neighbours row v := by
  induction row with
  | nil => simp [neighbours] <;> grind
  | cons a rest ih =>
    simp only [neighbours]
    have ht := triangle (x a) (neighbours rest x)
    have ha := h a
    grind

/- The source error on each row is bounded by b times the lost mass on
   that row (including absences at the boundary). No global lower bound
   on the mass is needed. q is the attained maximum of (|x|-b)/v. -/
theorem passiveExterior (diag x rhs v : Nat → Rat) (N : Nat → List Nat) (q b : Rat)
    (diagonal : ∀ i, 0 ≤ diag i)
    (positive : ∀ i, 0 < v i)
    (strict : ∀ i, diag i * v i ≥ 1 + neighbours (N i) v)
    (relation : ∀ i, diag i * x i = rhs i + neighbours (N i) x)
    (localBound : ∀ i, (rhs i).abs + neighbours (N i) (fun _ => b) ≤ diag i * b)
    (maximum : ∀ i, (x i).abs ≤ b + q * v i)
    (witness : ∃ i, (x i).abs = b + q * v i) :
    ∀ i, (x i).abs ≤ b := by
  obtain ⟨m,hm⟩ := witness
  have q0 : q ≤ 0 := by
    by_cases h : 0 ≤ q
    · have hh := Rat.mul_le_mul_of_nonneg_left (strict m) h
      have hn := affineBound x v b q maximum (N m)
      have tr := triangle (rhs m) (neighbours (N m) x)
      rw [← relation m, productAbs, Rat.abs_of_nonneg (diagonal m), hm] at tr
      have hl := localBound m
      grind
    · grind
  intro i
  have h := Rat.mul_le_mul_of_nonneg_right q0 (Rat.le_of_lt (positive i))
  have hi := maximum i
  grind

/- If an unknown loss sits on a known port, both errors are present.
   The sum is bounded by the total loss times the same radius. -/
theorem passiveOverlap (m extra a v b : Rat)
    (hm : 0 ≤ m) (hx : 0 ≤ extra) (hp : (a-v).abs ≤ b) (hv : v.abs ≤ b) :
    (m*(a-v) + extra*(-v)).abs ≤ (m+extra)*b := by
  apply Rat.le_trans (triangle _ _)
  rw [productAbs, productAbs, Rat.abs_of_nonneg hm, Rat.abs_of_nonneg hx, Rat.abs_neg]
  have h1 := Rat.mul_le_mul_of_nonneg_left hp hm
  have h2 := Rat.mul_le_mul_of_nonneg_left hv hx
  grind

/- A neutral group is controlled by variation about the anchor.
   This identity does not require equal signs or equal distances. -/
private theorem rebase (charges : Row) (g : Nat → Rat) (a : Rat) :
    dot charges g = dot charges (fun i => g i - a) + dot charges (fun _ => 1)*a := by
  induction charges with
  | nil => simp [dot] <;> grind
  | cons head rest ih =>
    obtain ⟨q,i⟩ := head
    simp only [dot]
    grind

theorem cancelledExterior (charges : Row) (g : Nat → Rat) (a d : Rat)
    (neutral : dot charges (fun _ => 1) = 0)
    (variation : ∀ i, (g i - a).abs ≤ d) :
    (dot charges g).abs ≤ weight charges * d := by
  rw [rebase charges g a,neutral]
  rw [Rat.zero_mul, Rat.add_zero]
  exact rowBound (fun i => g i - a) d variation charges

#print axioms passiveExterior
#print axioms passiveOverlap
#print axioms cancelledExterior
end Lightcone
