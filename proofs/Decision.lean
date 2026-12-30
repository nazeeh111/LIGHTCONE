import Std
/- An executable decision procedure over outward-rounded integer intervals.
   Each successive list entry corresponds to exactly one successive layout.
   The theorem concerns arbitrary exact rational scores inside those intervals.
   Input conversion and the production of the intervals are separate checks. -/
namespace Lightcone.Decision

abbrev Bound := Nat × Nat

def audit (winner cap gap : Nat) : Nat → List Bound → Bool
  | _, [] => true
  | i, (lo,hi) :: rest =>
    decide (lo ≤ hi) &&
    (if i = winner then decide (hi ≤ cap) else decide (cap + gap ≤ lo)) &&
    audit winner cap gap (i+1) rest

def accepts (rows : List Bound) (count winner cap gap : Nat) : Bool :=
  decide (rows.length = count) && decide (winner < count) && decide (0 < gap) &&
    audit winner cap gap 0 rows

def covers (x : Nat → Rat) (base : Nat) : List Bound → Prop
  | [] => True
  | (lo,hi) :: tail =>
    (lo : Rat) ≤ x base ∧ x base ≤ (hi : Rat) ∧ covers x (base+1) tail

theorem bounds (w cap gap base : Nat) (rows : List Bound) (x : Nat → Rat)
    (pass : audit w cap gap base rows = true)
    (data : covers x base rows)
    (i : Nat) (left : base ≤ i) (right : i < base + rows.length) :
    (i = w → x i ≤ (cap : Rat)) ∧ (i ≠ w → (↑(cap+gap : Nat) : Rat) ≤ x i) := by
  induction rows generalizing base with
  | nil => simp at right; omega
  | cons entry tail ih =>
    obtain ⟨lo,hi⟩ := entry
    simp only [audit,Bool.and_eq_true,decide_eq_true_eq] at pass
    simp only [covers] at data
    simp only [List.length_cons] at right
    by_cases first : base = i
    · subst i
      obtain ⟨⟨_,test⟩,_⟩ := pass
      obtain ⟨lb,ub,_⟩ := data
      constructor
      · intro same
        simp [same] at test
        exact Rat.le_trans ub (by exact_mod_cast test)
      · intro different
        simp [different] at test
        exact Rat.le_trans (by exact_mod_cast test) lb
    · exact ih (base+1) pass.2 data.2.2 (by omega) (by omega)

theorem sound (rows : List Bound) (count winner cap gap : Nat) (scores : Nat → Rat)
    (pass : accepts rows count winner cap gap = true) (data : covers scores 0 rows) :
    rows.length = count ∧ winner < count ∧ 0 < gap ∧
      ∀ i, i < count → i ≠ winner → scores winner + (gap : Rat) ≤ scores i := by
  simp only [accepts,Bool.and_eq_true,decide_eq_true_eq] at pass
  obtain ⟨⟨⟨len,inRange⟩,positive⟩,test⟩ := pass
  refine ⟨len,inRange,positive,?_⟩
  intro i less other
  have win := (bounds winner cap gap 0 rows scores test data winner (by omega) (by omega)).1 rfl
  have loses := (bounds winner cap gap 0 rows scores test data i (by omega) (by omega)).2 other
  rw [Rat.natCast_add] at loses
  grind

#print axioms sound
end Lightcone.Decision
