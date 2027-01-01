import Projection

namespace Lightcone.Ratio

/- Entries of these two lists are rescaled coefficient errors. On a
   Chebyshev chart the basis products are bounded by one at every point.
   The proof is for rational values with explicit assumptions on the chart. -/
theorem series (row : Row) (basis : Nat → Rat)
    (bounded : ∀ i, (basis i).abs ≤ 1) : (dot row basis).abs ≤ weight row := by
  simpa using rowBound basis 1 bounded row

/- This applies both to a strictly positive denominator chart and to a
   second series with a positive denominator floor. The tolerance is
   supplied by the caller and must cover both error sources. -/
theorem quotient (p d u v cap ep ed tol : Rat)
    (positive : 0 < d) (bounded : (p / d).abs ≤ cap)
    (numerator : (u - p).abs ≤ ep*d) (denominator : (v - d).abs ≤ ed*d)
    (safe : ed < 1) (tpos : 0 ≤ tol)
    (budget : ep + cap*ed ≤ tol*(1-ed)) :
    0 < v ∧ (u/v - p/d).abs ≤ tol := by
  have delta : d-v ≤ ed*d := by
    simp only [Rat.abs] at denominator
    split at denominator <;> grind
  have vmin : (1-ed)*d ≤ v := by grind
  have lower := Rat.mul_pos (show 0 < 1-ed by grind) positive
  have vpos : 0 < v := by grind
  have r : p/d*d=p := Rat.div_mul_cancel (by grind)
  have rv : u/v*v=u := Rat.div_mul_cancel (by grind)
  have prod : (p/d*(v-d)).abs ≤ cap*(ed*d) := by
    rw [productAbs]
    exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_right bounded Rat.abs_nonneg)
      (Rat.mul_le_mul_of_nonneg_left denominator (Rat.le_trans Rat.abs_nonneg bounded))
  refine ⟨vpos,?_⟩
  apply Rat.le_of_mul_le_mul_right _ vpos
  have num : ((u/v - p/d)*v).abs ≤ ep*d + cap*(ed*d) := by
    rw [show (u/v - p/d)*v = (u-p) + -(p/d*(v-d)) from by grind]
    apply Rat.le_trans (triangle _ _)
    rw [Rat.abs_neg]
    grind
  rw [productAbs, Rat.abs_of_nonneg (show 0 ≤ v by grind)] at num
  have a := Rat.mul_le_mul_of_nonneg_right budget (show 0 ≤ d by grind)
  have b := Rat.mul_le_mul_of_nonneg_left vmin tpos
  grind

/- A uniform per-point error also bounds the difference between the
   maxima of the two response curves over any common finite grid. -/
theorem envelope {ι : Type} (a b : ι → Rat) (i j : ι) (eps : Rat)
    (first : ∀ k, a k ≤ a i) (second : ∀ k, b k ≤ b j)
    (difference : ∀ k, (a k-b k).abs ≤ eps) : (a i-b j).abs ≤ eps := by
  have x := first j
  have y := second i
  have c := difference i
  have d := difference j
  simp only [Rat.abs] at c d ⊢
  split at c <;> split at d <;> split <;> grind

#print axioms series
#print axioms quotient
#print axioms envelope
end Lightcone.Ratio
