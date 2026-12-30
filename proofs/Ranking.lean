import Projection

namespace Lightcone

/- The split integer dot product keeps the high-high and the two high-low
   terms. x, y have already been scaled by powers of two. a, b are the
   integer parts and c, d are the corresponding low terms divided by 2^45. -/
private theorem absProductBound (x y b h : Rat)
    (hx : x.abs ≤ b) (hy : y.abs ≤ h) (bh : b*h ≤ 1) : (x*y).abs ≤ 1 := by
  rw [productAbs]
  have bp := Rat.le_trans Rat.abs_nonneg hx
  exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_right hx Rat.abs_nonneg)
    (Rat.le_trans (Rat.mul_le_mul_of_nonneg_left hy bp) bh)

theorem splitProduct (x y a b c d base inv : Rat)
    (unit : base*inv = 1)
    (aHigh : a.abs ≤ base) (bHigh : b.abs ≤ base)
    (aTail : (x-a).abs ≤ 1) (bTail : (y-b).abs ≤ 1)
    (aLow : (x-a-c).abs ≤ inv) (bLow : (y-b-d).abs ≤ inv) :
    (x*y - (a*b+a*d+c*b)).abs ≤ 3 := by
  have one : base*inv ≤ 1 := by grind
  have p := absProductBound _ _ _ _ aHigh bLow one
  have q := absProductBound _ _ _ _ bHigh aLow one
  have r := absProductBound _ _ _ _ aTail bTail (by grind)
  have identity : x*y - (a*b+a*d+c*b) =
      (a*(y-b-d)+b*(x-a-c))+(x-a)*(y-b) := by grind
  rw [identity]
  have inner := triangle (a*(y-b-d)) (b*(x-a-c))
  have outer := triangle (a*(y-b-d)+b*(x-a-c)) ((x-a)*(y-b))
  grind

/- Certify each leaf separately. The proof that cost intervals imply a
   strict ordering does not depend on the order of the search program. -/
theorem bestAmong {ι : Type} (winner : ι) (score lo hi : ι → Rat)
    (covers : ∀ j, lo j ≤ score j ∧ score j ≤ hi j)
    (margin : Rat) (positive : 0 < margin)
    (separated : ∀ j, j ≠ winner → hi winner + margin ≤ lo j) :
    ∀ j, j ≠ winner → score winner < score j := by
  intro j h
  have a := (covers winner).2
  have b := (covers j).1
  have c := separated j h
  grind

/- A witness for the inverse of a central matrix may be used against
   perturbations. This scalar contract is the final step after bounding the
   matrix norms. It also covers a new right-hand side. -/
theorem perturbation (error residual inverseBound defect uncertainty : Rat)
    (contraction : defect + inverseBound*uncertainty < 1)
    (identityBound : error ≤ inverseBound*residual +
                      (defect + inverseBound*uncertainty)*error) :
    error ≤ inverseBound*residual/(1-defect-inverseBound*uncertainty) := by
  have pos : 0 < 1-defect-inverseBound*uncertainty := by grind
  apply Rat.le_of_mul_le_mul_right _ pos
  rw [Rat.div_mul_cancel (by grind)]
  grind

#print axioms splitProduct
#print axioms bestAmong
#print axioms perturbation
end Lightcone
