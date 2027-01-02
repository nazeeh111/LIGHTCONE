import Projection

namespace Lightcone.Excitation

/- On the good event, t lower-bounds the component of the probe in
   one fixed least-response direction. No solver assumptions enter. -/
theorem stability (s t beta delta w : Rat)
    (good : beta < t) (residual : t ≤ s*w + delta)
    (gate : delta < beta) (norm : 0 ≤ w) :
    0 < s ∧ 1 ≤ s*(w/(beta-delta)) := by
  have d : 0 < beta-delta := by grind
  constructor
  · by_cases positive : 0 < s
    · exact positive
    · have h := Rat.mul_nonneg (show 0 ≤ -s by grind) norm
      grind
  · apply Rat.le_of_mul_le_mul_right _ d
    rw [Rat.mul_assoc, Rat.div_mul_cancel (by grind)]
    grind

/- This holds separately for each real component of a symmetric
   complex bilinear form. The load at x is B x, the trial is u,
   and e = x-u. No basis, orthogonality, or solve tolerance is used. -/
theorem reciprocity {V : Type} [Add V] (B : V → V → Rat)
    (symm : ∀ p q, B p q = B q p)
    (linear : ∀ p q r, B (p+q) r = B p r + B q r)
    (x u e : V) (trial : x = u+e) :
    B x x = 2*B x u - B u u + B e e := by
  rw [trial, linear, symm u (u+e), symm e (u+e), linear, linear, symm u e]
  grind

/- The material operator and port are allowed to move after certification
   if the change is bounded in operator and vector norm. -/
theorem continuation (M delta n rho : Rat)
    (small : M*delta < 1)
    (estimate : n ≤ M*(rho + delta*n)) :
    n ≤ M*rho/(1-M*delta) := by
  apply Rat.le_of_mul_le_mul_right _ (show 0 < 1-M*delta by grind)
  rw [Rat.div_mul_cancel (by grind)]
  grind

theorem correction (e norm u r M : Rat)
    (sub : e ≤ u + norm*r) (error : norm ≤ M*r) (positive : 0 ≤ r) :
    e ≤ u + M*r*r := by
  have := Rat.mul_le_mul_of_nonneg_right error positive
  grind

/- Centered-circle level test in the untransformed impedance plane. -/
theorem level (x y a b t : Rat) :
    (x+a-50)*(x+a-50)+(y+b)*(y+b) -
      t*((x+a+50)*(x+a+50)+(y+b)*(y+b)) =
    (1-t)*(x*x+y*y+2500+a*a+b*b)-100*(1+t)*x +
      2*(((1-t)*x-50*(1+t))*a + (1-t)*y*b) := by grind

/- This arithmetic uses rounded up bounds from the Taylor check in
   tools/verify_yee.py. It does not formalize the distributional theorem. -/
theorem aggregate : (10 : Rat) * (31/1000000000000 + 30/1000000000000 +
      (11/7)*(2/8192+1/16777216)*(2/8192+1/16777216)) < 1/1000000 := by grind

#print axioms stability
#print axioms reciprocity
#print axioms continuation
#print axioms correction
#print axioms level
#print axioms aggregate
end Lightcone.Excitation
