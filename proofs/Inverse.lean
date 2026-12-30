import Spectral

namespace Lightcone

/- Orient the meter so that the output is increasing. All inequalities here
   are exact rational implications. The norm bounds and the existence of a
   continuous PDE response are separate analytic obligations. -/
theorem inverseSlope (s d drift residue : Rat)
    (strong : drift + residue < s)
    (error : s - d ≤ drift + residue) : 0 < d := by
  grind

theorem boundEndpoints (p q fa fb r y noise model u : Rat)
    (l : p ≤ y - noise - model - r)
    (h : y + noise + model + r ≤ q)
    (elo : fa - p ≤ r) (ehi : q - fb ≤ r)
    (lower : y - noise - model ≤ u)
    (upper : u ≤ y + noise + model) :
    fa ≤ u ∧ u ≤ fb := by
  grind

/- Once the scalar map is known to be strictly increasing on [-R,R],
   any admissible solution lies in the bracket, and is unique there and
   on the entire search interval. -/
theorem located (f : Rat → Rat) (R a b y t : Rat)
    (strict : ∀ x z, -R ≤ x → z ≤ R → x < z → f x < f z)
    (domain : -R ≤ a ∧ a ≤ b ∧ b ≤ R)
    (enclosed : f a ≤ y ∧ y ≤ f b)
    (root : -R ≤ t ∧ t ≤ R ∧ f t = y) :
    (a ≤ t ∧ t ≤ b) ∧ (∀ z, -R ≤ z → z ≤ R → f z = y → z = t) := by
  have al : a ≤ t := by
    have h := strict t a root.1 (by grind)
    grind
  have hb : t ≤ b := by
    have h := strict b t (by grind) root.2.1
    grind
  refine ⟨⟨al,hb⟩,?_⟩
  intro z lo hi hy
  have l := strict z t lo root.2.1
  have r := strict t z root.1 hi
  grind

theorem incompatible (population left right r y noise model u : Rat)
    (minObs : left - r ≤ population) (maxObs : population ≤ right + r)
    (measurement : y - noise - model ≤ u ∧ u ≤ y + noise + model)
    (separated : y + noise + model + r < left ∨ right < y - noise - model - r) :
    population ≠ u := by
  grind

#print axioms inverseSlope
#print axioms boundEndpoints
#print axioms located
#print axioms incompatible
end Lightcone
