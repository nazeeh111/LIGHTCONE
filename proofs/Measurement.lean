import Projection

namespace Lightcone.Measurement

/- Coordinates of two permissible basis functions can realize a shift at
   exactly half its length rounded up. -/
theorem bandwidth (h : Int) :
    let n := (h.natAbs + 1)/2
    let a := -(h/2)
    let b := a+h
    b-a=h ∧ a.natAbs ≤ n ∧ b.natAbs ≤ n ∧
    (∀ x y : Int, x-y=h → ∀ k : Nat, x.natAbs ≤ k → y.natAbs ≤ k → n ≤ k) := by
  dsimp
  refine ⟨?_, ?_, ?_, ?_⟩
  · omega
  · omega
  · omega
  · intro x y eq k low high
    omega

/- At a gap wider than twice the combined uncertainty the midpoint bit
   separates the two possibilities for every admissible reported value. -/
theorem separate (low high d y : Rat) (apart : 2*d < high-low) :
    (y ≤ low+d → y < (low+high)/2) ∧
    (high-d ≤ y → (low+high)/2 ≤ y) := by grind

theorem overlap (low high d : Rat) (order : low ≤ high) (near : high-low ≤ 2*d) :
    ∃ y, low-d ≤ y ∧ y ≤ low+d ∧ high-d ≤ y ∧ y ≤ high+d := by
  exact ⟨(low+high)/2,by grind⟩

/- For the revised worlds the right-hand design wins only when
   the left orientation is X and the right orientation is not X. -/
def outcome (leftX rightX : Bool) := leftX && !rightX

theorem twoTests (l r : Bool) :
    outcome l r = (if l then (!r) else false) := by cases l <;> simp [outcome]

theorem leftAloneFails (f : Bool → Bool) :
    f true ≠ outcome true true ∨ f true ≠ outcome true false := by
  cases h : f true <;> simp [outcome]

theorem rightAloneFails (f : Bool → Bool) :
    f false ≠ outcome true false ∨ f false ≠ outcome false false := by
  cases h : f false <;> simp [outcome]

#print axioms bandwidth
#print axioms separate
#print axioms overlap
#print axioms twoTests
#print axioms leftAloneFails
#print axioms rightAloneFails
end Lightcone.Measurement
