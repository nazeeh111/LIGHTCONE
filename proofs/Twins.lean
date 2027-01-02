import Projection

namespace Lightcone.Twins

/- Any two coordinates retained by a cubic cutoff can differ by at
   most twice the cutoff. The sign of the grating frequency is free. -/
theorem invisible (x y N K : Int)
    (xl : -N ≤ x) (xh : x ≤ N) (yl : -N ≤ y) (yh : y ≤ N)
    (outside : 2*N < K) :
    x - y ≠ K ∧ x - y ≠ -K := by omega

/- An arbitrary finite coarse history fits below some carrier. -/
theorem unrestricted (n : Nat) :
    ∃ K : Nat, 113 ≤ K ∧ (∀ N : Nat, N ≤ n → 2*N < K) := by
  refine ⟨2*n+113, ?_, ?_⟩
  · omega
  · intro N h
    omega

/- If the two valid answers differ, every rule using the same transcript
   must be wrong on one world, unless it can abstain. -/
theorem noRule {Evidence : Type} (f : Evidence → Bool) (u v : Evidence)
    (same : u = v) : f u ≠ true ∨ f v ≠ false := by
  subst v
  cases f u <;> simp

/- For a randomized rule with the same distribution on both inputs,
   forced-choice worst-case error is at least one half. -/
theorem randomized (p : Rat) : 1/2 ≤ p ∨ 1/2 ≤ 1-p := by grind

/- A common numerical prediction of the signed difference cannot be
   accurate on both inputs. Use doubled distances to avoid rounding. -/
theorem gap (a b x L R : Rat) (A : L < a) (B : b < -R) :
    L+R < 2*(a-x) ∨ L+R < 2*(x-b) := by grind

#print axioms invisible
#print axioms unrestricted
#print axioms noRule
#print axioms randomized
#print axioms gap
end Lightcone.Twins
