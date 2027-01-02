import Projection

namespace Lightcone.Scale

/- If each residual label fits in the balanced interval [-56,56],
   ordering the labels at 113 orders them for all larger integer carriers. -/
theorem labelOrder (a b c e K : Int)
    (bmin : -56 ≤ b) (bmax : b ≤ 56) (emin : -56 ≤ e) (emax : e ≤ 56)
    (base : a*113+b ≤ c*113+e) (large : 113 ≤ K) :
    a*K+b ≤ c*K+e := by
  have sign : 0 ≤ c-a := by omega
  have p := Int.mul_nonneg sign (show 0 ≤ K-113 by omega)
  grind

theorem distinct (a b c e K : Int)
    (bmin : -56 ≤ b) (bmax : b ≤ 56) (emin : -56 ≤ e) (emax : e ≤ 56)
    (large : 113 ≤ K) (collision : a*K+b=c*K+e) : a=c ∧ b=e := by
  by_cases lt : a < c
  · have diff := Int.mul_nonneg (show 0 ≤ c-a-1 by omega)
      (show 0 ≤ K by omega)
    grind
  · by_cases gt : c < a
    · have diff := Int.mul_nonneg (show 0 ≤ a-c-1 by omega)
        (show 0 ≤ K by omega)
      grind
    · have eq : a=c := by omega
      subst a
      grind

/- A moving longitudinal component vanishes under the double curl.
   x and y represent one row and any corresponding cross coordinate. -/
theorem longitudinal (a b c x y d : Rat) :
    a*(y+d*b*c)-b*(x+d*a*c)=a*y-b*x := by grind

theorem charge (x y t : Rat) (pos : 0 < t) :
    2*x*y ≤ t*x*x+(y*y)/t := by
  have sq : 0 ≤ (t*x-y)*(t*x-y) := by
    by_cases h : 0 ≤ t*x-y
    · exact Rat.mul_nonneg h h
    · have z : 0 ≤ -(t*x-y) := by grind
      have q := Rat.mul_nonneg z z
      grind
  apply Rat.le_of_mul_le_mul_right _ pos
  rw [Rat.add_mul, Rat.div_mul_cancel (by grind)]
  grind

def blend (t a b : Rat) := (1-t)*a+t*b

theorem step (t m a b : Rat) (lo : 0 ≤ t) (hi : t ≤ 1)
    (x : m ≤ a) (y : m ≤ b) : m ≤ blend t a b := by
  have p := Rat.mul_le_mul_of_nonneg_left x (show 0 ≤ 1-t by grind)
  have q := Rat.mul_le_mul_of_nonneg_left y lo
  unfold blend
  grind

theorem quartic (t m a b c d e : Rat) (lo : 0 ≤ t) (hi : t ≤ 1)
    (A : m ≤ a) (B : m ≤ b) (C : m ≤ c) (D : m ≤ d) (E : m ≤ e) :
    m ≤ a*(1-t)*(1-t)*(1-t)*(1-t)+4*b*t*(1-t)*(1-t)*(1-t)+
      6*c*t*t*(1-t)*(1-t)+4*d*t*t*t*(1-t)+e*t*t*t*t := by
  have s := step t m _ _ lo hi A B
  have u := step t m _ _ lo hi B C
  have v := step t m _ _ lo hi C D
  have w := step t m _ _ lo hi D E
  have s2 := step t m _ _ lo hi s u
  have u2 := step t m _ _ lo hi u v
  have v2 := step t m _ _ lo hi v w
  have s3 := step t m _ _ lo hi s2 u2
  have u3 := step t m _ _ lo hi u2 v2
  have s4 := step t m _ _ lo hi s3 u3
  unfold blend at s4
  grind

#print axioms labelOrder
#print axioms distinct
#print axioms longitudinal
#print axioms charge
#print axioms quartic
end Lightcone.Scale
