import Projection

/- Complementary bounds for the real and negative imaginary parts of a
solution. H is real self-adjoint. If H p + g q = b and H q = g p, the
sums of the two transfer terms vanish by symmetry. Each square inequality
below is a rational component identity independent of the solver. -/
namespace Lightcone.Periodic

theorem square (x : Rat) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have t := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
    grind

/- Lower trial v with h = H v. Transfer (H p) v to p (H v). -/
theorem lower (g p q v h : Rat) :
    2*g*(p*h+g*q*v) - g*g*v*v - h*h ≤ g*g*(p*p+q*q) := by
  have a := square (g*p-h)
  have b := square (g*q-g*v)
  grind

/- Upper trial u with r = b - H u. The summed term in parentheses
   is zero as <r,q> = <b,q> - g<u,p>. -/
theorem upper (g p q u r : Rat) :
    g*g*(p*p+q*q) ≤
      g*g*u*u+r*r+2*g*(g*(p*p+q*q)-g*u*p-r*q) := by
  have a := square (g*p-g*u)
  have b := square (g*q-r)
  grind

/- Price a shared scalar variation pointwise. The two rational matrix
   tests imply that P+J and P-J evaluate to nonnegative scalars. -/
theorem shared (P J delta radius : Rat)
    (plus : 0 ≤ P+J) (minus : 0 ≤ P-J)
    (lo : -radius ≤ delta) (hi : delta ≤ radius) : delta*J ≤ radius*P := by
  have a := Rat.mul_nonneg (show 0 ≤ radius-delta by grind) plus
  have b := Rat.mul_nonneg (show 0 ≤ radius+delta by grind) minus
  grind

theorem price (u r v h a b c q : Rat)
    (a2 : (a+b)*(a+b) ≤ q*q) (b2 : (a+c)*(a+c) ≤ q*q) :
    (r+(a+b)*u)*(r+(a+b)*u)+(h-(a+c)*v)*(h-(a+c)*v)
      ≤ r*r+h*h+a*(2*u*r-2*v*h)+2*b*u*r-2*c*v*h+q*q*(u*u+v*v) := by
  have x := Rat.mul_le_mul_of_nonneg_right a2 (square u)
  have y := Rat.mul_le_mul_of_nonneg_right b2 (square v)
  grind

theorem decide (P Q g trial expense base budget margin : Rat)
    (loss : 0 < g)
    (trials : trial-expense ≤ g*(P-Q))
    (control : expense ≤ base+budget)
    (gate : g*margin < trial-base-budget) : margin < P-Q := by
  by_cases h : margin < P-Q
  · exact h
  · have bad := Rat.mul_le_mul_of_nonneg_left (show P-Q ≤ margin by grind)
      (show 0 ≤ g by grind)
    grind

#print axioms lower
#print axioms upper
#print axioms shared
#print axioms price
#print axioms decide
end Lightcone.Periodic
