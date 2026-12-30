import Projection

namespace Lightcone

/- Scalar majorants used after taking the absolute coefficient sum.
   The inverse bound is applied both to a trial solution and to a
   differentiated equation forced by the error of the original solve. -/
theorem spectralTail (a v residual x : Rat)
    (coercive : v < a)
    (majorant : a*x ≤ a*residual + v*x) :
    x ≤ a*residual/(a-v) := by
  have pos : 0 < a-v := by grind
  apply Rat.le_of_mul_le_mul_right _ pos
  rw [Rat.div_mul_cancel (by grind)]
  grind

theorem tangentTail (gap stateLimit stateError tangentResidual tangentError : Rat)
    (positive : 0 < gap) (state : stateError ≤ stateLimit)
    (tangent : gap * tangentError ≤ gap*tangentResidual + stateError) :
    tangentError ≤ tangentResidual + stateLimit/gap := by
  apply Rat.le_of_mul_le_mul_right _ positive
  rw [Rat.add_mul,Rat.div_mul_cancel (by grind)]
  grind

/- A perturbation of reaction can move energy between nominally
   invisible and visible modes. Include the whole source in the cap. -/
theorem physicalTail (gap perturb loadError fullState actualError : Rat)
    (positive : perturb < gap)
    (bound : gap*actualError ≤ loadError + perturb*(fullState+actualError)) :
    actualError ≤ (loadError+perturb*fullState)/(gap-perturb) := by
  have pos : 0 < gap-perturb := by grind
  apply Rat.le_of_mul_le_mul_right _ pos
  rw [Rat.div_mul_cancel (by grind)]
  grind

/- Each signed Fourier shift preserves a nodal class divisible by d.
   This applies separately to each coordinate and to derivative sources. -/
theorem nodalShift (d m n : Int) (a : d ∣ m) (b : d ∣ n) :
    d ∣ m+n ∧ d ∣ m-n ∧ d ∣ n-m := by
  exact ⟨Int.dvd_add a b,Int.dvd_sub a b,Int.dvd_sub b a⟩

#print axioms spectralTail
#print axioms tangentTail
#print axioms physicalTail
#print axioms nodalShift
end Lightcone
