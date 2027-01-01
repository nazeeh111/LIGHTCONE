import Std

/- A rational sign certificate for a collection of closed intervals.

   On [lo,hi) a row is a polynomial in (x-lo)/(hi-x). At hi we
   check the leading coefficient. The positive scale that converts a
   physical inequality to this homogeneous chart is external to Lean. -/
namespace Lightcone.Robust

structure Tile where
  left : Nat
  right : Nat
  row : Nat
  coefficients : List Int

def signs : List Int → Bool
  | [] => false
  | a :: rest => decide (0 < a) && rest.all (fun b => decide (0 < b))

def eval (x : Rat) : List Int → Rat
  | [] => 0
  | a :: rest => a + x * eval x rest

def edge : List Int → Int
  | [] => 0
  | [a] => a
  | _ :: b :: rest => edge (b :: rest)

def holds (r : Tile) (x : Rat) : Prop :=
  r.left ≤ x ∧ x ≤ r.right ∧
    0 < (if x = r.right then (edge r.coefficients : Rat)
      else eval ((x - r.left) / (r.right - x)) r.coefficients)

def check (n stop : Nat) : Nat → List Tile → Bool
  | start, [] => decide (start = stop)
  | start, tile :: tail =>
    decide (tile.left = start) && decide (start < tile.right) &&
    decide (tile.row < n) && signs tile.coefficients && check n stop tile.right tail

theorem eval_nonneg (x : Rat) (hx : 0 ≤ x) (cs : List Int)
    (hc : cs.all (fun a => decide (0 < a)) = true) : 0 ≤ eval x cs := by
  induction cs with
  | nil => exact Rat.le_refl
  | cons a as ih =>
    simp only [List.all_cons,Bool.and_eq_true,decide_eq_true_eq] at hc
    have first : (0 : Rat) < a := by exact_mod_cast hc.1
    have rest := Rat.mul_nonneg hx (ih hc.2)
    simp only [eval]
    grind

theorem eval_pos (x : Rat) (hx : 0 ≤ x) (cs : List Int)
    (hc : signs cs = true) : 0 < eval x cs := by
  cases cs with
  | nil => simp [signs] at hc
  | cons a as =>
    simp only [signs,Bool.and_eq_true,decide_eq_true_eq] at hc
    have first : (0 : Rat) < a := by exact_mod_cast hc.1
    have rest := Rat.mul_nonneg hx (eval_nonneg x hx as hc.2)
    simp only [eval]
    grind

theorem edge_pos (cs : List Int) (hc : signs cs = true) : 0 < edge cs := by
  induction cs with
  | nil => simp [signs] at hc
  | cons a as ih =>
    cases as with
    | nil => simpa [edge,signs] using hc
    | cons b bs =>
      simp only [signs,Bool.and_eq_true,List.all_cons] at hc
      exact ih (by simp only [signs,Bool.and_eq_true]; exact hc.2)

theorem positive (tile : Tile) (h : signs tile.coefficients = true)
    (x : Rat) (lo : tile.left ≤ x) (hi : x ≤ tile.right) : holds tile x := by
  refine ⟨lo,hi,?_⟩
  split
  · exact_mod_cast edge_pos tile.coefficients h
  · apply eval_pos _ _ _ h
    have num : 0 ≤ x - (tile.left : Rat) := by grind
    have den : 0 < (tile.right : Rat) - x := by grind
    by_cases positive : 0 ≤ (x - tile.left) / (tile.right - x)
    · exact positive
    · have neg : 0 < -((x - tile.left) / (tile.right - x)) := by grind
      have impossible := Rat.mul_pos neg den
      rw [Rat.neg_mul, Rat.div_mul_cancel (by grind)] at impossible
      grind

def Covers (n start stop : Nat) (tiles : List Tile) : Prop :=
  ∀ x : Rat, start ≤ x → x ≤ stop → ∃ tile ∈ tiles, tile.row < n ∧ holds tile x

theorem coverage (n start stop : Nat) (tiles : List Tile)
    (nonempty : start < stop)
    (pass : check n stop start tiles = true) : Covers n start stop tiles := by
  intro x lo hi
  induction tiles generalizing start with
  | nil => simp [check] at pass; omega
  | cons head tail ih =>
    simp only [check,Bool.and_eq_true,decide_eq_true_eq] at pass
    obtain ⟨⟨⟨⟨same,step⟩,id⟩,hc⟩,done⟩ := pass
    by_cases first : x ≤ (head.right : Rat)
    · exact ⟨head, by simp, id, positive head hc x (by rw [same]; exact lo) first⟩
    · have gt : (head.right : Rat) < stop := by grind
      obtain ⟨tile,inside,row,h⟩ := ih head.right (by exact_mod_cast gt) done (by grind)
      exact ⟨tile,by simp [inside],row,h⟩

/- This is the precise implication used for every proposed upper and
   lower interval. The interpretation of each input polynomial is an
   explicit assumption, separate from coverage of the entire domain. -/
theorem interpret (n start stop : Nat) (tiles : List Tile)
    (covered : Covers n start stop tiles) (inequality : Nat → Rat → Prop)
    (meaning : ∀ r ∈ tiles, ∀ x, holds r x → inequality r.row x) :
    ∀ x : Rat, start ≤ x → x ≤ stop → ∃ i, i < n ∧ inequality i x := by
  intro x lo hi
  obtain ⟨r,inside,id,h⟩ := covered x lo hi
  exact ⟨r.row, id, meaning r inside x h⟩

#print axioms eval_pos
#print axioms coverage
#print axioms interpret
end Lightcone.Robust
