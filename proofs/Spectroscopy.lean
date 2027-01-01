import Projection

namespace Lightcone.Spectroscopy

theorem square (x : Rat) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have neg : 0 ≤ -x := by grind
    have a := Rat.mul_nonneg neg neg
    grind

/- Real coordinates of the complex moment-disk inequality, cleared of
   divisions. S is the linewidth, x+i y is the Cauchy transform. -/
theorem disk (A B C E S x y : Rat) (a : 0 < A) (s : 0 < S)
    (projection : S*(A*(x*x+y*y)+2*B*x+2*C*y+E) ≤ y)
    (radius : S*(A*E-B*B-C*C) = -C) :
    0 ≤ S*(A*y+C) ∧ S*(A*y+C) ≤ 1 := by
  have inequality := Rat.mul_le_mul_of_nonneg_left projection
    (show 0 ≤ S*A from Rat.mul_nonneg (by grind) (by grind))
  have r := congrArg (fun z : Rat => S*z) radius
  have diskBound : (S*(A*x+B))*(S*(A*x+B))+(S*(A*y+C))*(S*(A*y+C)) ≤ S*(A*y+C) := by
    grind
  have re := square (S*(A*x+B))
  have im := square (S*(A*y+C))
  have nonnegative : 0 ≤ S*(A*y+C) := by grind
  refine ⟨nonnegative, ?_⟩
  have tail := square (S*(A*y+C)-1)
  grind

theorem vertical (A C S y : Rat) (a : 0 < A)
    (bound : 0 ≤ S*(A*y+C) ∧ S*(A*y+C) ≤ 1) :
    (-S*C)/A ≤ S*y ∧ S*y ≤ (1-S*C)/A := by
  constructor
  · apply Rat.le_of_mul_le_mul_right _ a
    rw [Rat.div_mul_cancel (by grind)]
    grind
  · apply Rat.le_of_mul_le_mul_right _ a
    rw [Rat.div_mul_cancel (by grind)]
    grind

/- A division-free strict exclusion suffices to locate every maximizer,
   even if the objective has more than one maximizer. -/
theorem locate {ι : Type} (response low high : ι → Rat) (winner witness : ι)
    (inside : ι → Prop) (threshold : Rat)
    (covers : ∀ x, low x ≤ response x ∧ response x ≤ high x)
    (peak : ∀ x, response x ≤ response winner)
    (sample : threshold < low witness)
    (exclude : ∀ x, ¬inside x → high x < threshold) : inside winner := by
  by_cases h : inside winner
  · exact h
  · have a := (covers witness).1
    have b := (covers winner).2
    have c := peak witness
    have d := exclude winner h
    grind

#print axioms disk
#print axioms vertical
#print axioms locate
end Lightcone.Spectroscopy
