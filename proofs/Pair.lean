import Projection

/- Rational core of the complex pair comparison. Write the midpoint and
   half-chord as m,d, and perturb them by vectors c,h of radii r,s.
   We prove strict preservation. The sharpness argument over R is separate. -/
namespace Lightcone.Pair

theorem sq (x : Rat) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have t := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
    grind

theorem sqMono (x y : Rat) (a : 0 ≤ x) (h : x ≤ y) : x*x ≤ y*y := by
  have hy : 0 ≤ y := by grind
  have t := Rat.mul_le_mul_of_nonneg_right h a
  have u := Rat.mul_le_mul_of_nonneg_left h hy
  grind

theorem sqRev (x y : Rat) (b : 0 ≤ y) (h : x*x ≤ y*y) : x ≤ y := by
  by_cases t : x ≤ y
  · exact t
  · have a : 0 < x-y := by grind
    have c : 0 < x+y := by grind
    have k := Rat.mul_pos a c
    grind

theorem cauchy (x y a b : Rat) :
    (x*a+y*b)*(x*a+y*b) ≤ (x*x+y*y)*(a*a+b*b) := by
  have h := sq (x*b-y*a)
  grind

theorem leAbs (t : Rat) : t ≤ t.abs := by
  simp only [Rat.abs]
  split <;> grind

theorem product (x y r s w : Rat) (r0 : 0 ≤ r) (s0 : 0 ≤ s) (w0 : 0 ≤ w)
    (a : x*x ≤ w*(r*r)) (b : y*y ≤ w*(s*s)) :
    (x*y).abs ≤ w*r*s := by
  apply sqRev _ _ (Rat.mul_nonneg (Rat.mul_nonneg w0 r0) s0)
  have i := Rat.mul_le_mul_of_nonneg_right a (sq y)
  have j := Rat.mul_le_mul_of_nonneg_left b (Rat.mul_nonneg w0 (sq r))
  simp only [Rat.abs]
  split <;> grind

/- Only w, the shifted midpoint, is used as a frame. No normalization
   or square roots are needed. x is det(w,m), y is w dot d. -/
theorem frame (m n d e a b : Rat) :
    let w := a*a+b*b
    let x := a*n-b*m
    let y := a*d+b*e
    w*((m*d+n*e)*(m*d+n*e)) =
      x*x*(d*d+e*e)+y*y*(m*m+n*n)+2*(x*y)*(m*e-n*d) := by
  dsimp
  grind

theorem shield (m n d e a b f g r s : Rat)
    (r0 : 0 ≤ r) (s0 : 0 ≤ s)
    (shift : (a-m)*(a-m)+(b-n)*(b-n) ≤ r*r)
    (chord : f*f+g*g ≤ s*s)
    (sign : 0 < m*d+n*e)
    (gate : r*r*(d*d+e*e)+s*s*(m*m+n*n)+2*r*s*(m*e-n*d).abs <
              (m*d+n*e)*(m*d+n*e)) :
    0 < a*(d+f)+b*(e+g) := by
  have dd : 0 ≤ d*d+e*e := by have := sq d; have := sq e; grind
  have mm : 0 ≤ m*m+n*n := by have := sq m; have := sq n; grind
  have ww : 0 ≤ a*a+b*b := by have := sq a; have := sq b; grind
  have base : 0 < a*d+b*e := by
    by_cases p : 0 < a*d+b*e
    · exact p
    · have hh := cauchy (m-a) (n-b) d e
      have upper := Rat.mul_le_mul_of_nonneg_right shift dd
      have mid := sqMono (m*d+n*e) ((m-a)*d+(n-b)*e) (by grind) (by grind)
      have u := Rat.mul_nonneg (sq s) mm
      have z := Rat.mul_nonneg (Rat.mul_nonneg r0 s0) (Rat.abs_nonneg (x:=m*e-n*d))
      grind
  have wpos : 0 < a*a+b*b := by
    have p := cauchy a b d e
    have u := Rat.mul_pos base base
    by_cases eq : a*a+b*b = 0
    · rw [eq] at p
      grind
    · grind
  by_cases done : 0 < a*(d+f)+b*(e+g)
  · exact done
  · have x : (a*n-b*m)*(a*n-b*m) ≤ (a*a+b*b)*(r*r) := by
      have hx := cauchy a b (n-b) (a-m)
      have h := Rat.mul_le_mul_of_nonneg_left shift ww
      grind
    have y : (a*d+b*e)*(a*d+b*e) ≤ (a*a+b*b)*(s*s) := by
      have hy := cauchy a b f g
      have h := Rat.mul_le_mul_of_nonneg_left chord ww
      have u := sqMono (a*d+b*e) (-(a*f+b*g)) (by grind) (by grind)
      grind
    have xy := product _ _ _ _ _ r0 s0 ww x y
    have v := Rat.mul_le_mul_of_nonneg_right x dd
    have t := Rat.mul_le_mul_of_nonneg_right y mm
    have p := Rat.mul_le_mul_of_nonneg_right xy (Rat.abs_nonneg (x:=m*e-n*d))
    rw [← productAbs] at p
    have h := frame m n d e a b
    have z := Rat.mul_pos wpos (show 0 < (m*d+n*e)*(m*d+n*e) -
              (r*r*(d*d+e*e)+s*s*(m*m+n*n)+2*r*s*(m*e-n*d).abs) by grind)
    have v2 := Rat.le_trans (leAbs _) p
    dsimp only at h
    clear p xy x y shift chord done
    grind

#print axioms shield
end Lightcone.Pair
