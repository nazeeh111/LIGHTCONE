import Projection

namespace Lightcone.Spin

/- If changing a Hamiltonian leaves each action on the generated prefix
   alone, no combination of those changes can affect a retained power.
   This works for any state type and any observable of that power. -/
def iter {α : Type} (A : α → α) (seed : α) : Nat → α
  | 0 => seed
  | k+1 => A (iter A seed k)

theorem samePrefix {α : Type} (A B : α → α) (seed : α) (m : Nat)
    (agree : ∀ j, j < m → A (iter A seed j) = B (iter A seed j)) :
    ∀ k, k ≤ m → iter A seed k = iter B seed k := by
  intro k
  induction k with
  | zero => intro _; rfl
  | succ j ih =>
    intro h
    simp only [iter]
    rw [agree j (by omega), ← ih (by omega)]

theorem sameMoments {α : Type} (A B : α → α) (seed : α) (m : Nat)
    (agree : ∀ j, j < m → A (iter A seed j) = B (iter A seed j))
    (weight : α → Rat) (k : Nat) (h : k ≤ m) :
    weight (iter A seed k) = weight (iter B seed k) := by
  rw [samePrefix A B seed m agree k h]

/- Finite rational form of the quadrature remainder. The assumptions
   separate positive weights, a pointwise Hermite envelope, polynomial
   exactness and interpolation at the quadrature nodes. -/
def integral (w f : Nat → Rat) : List Nat → Rat
  | [] => 0
  | i :: rest => w i * f i + integral w f rest

theorem envelope (w f p err : Nat → Rat) (indices : List Nat) (K : Rat)
    (positive : ∀ i, i ∈ indices → 0 ≤ w i)
    (localError : ∀ i, i ∈ indices → (f i-p i).abs ≤ K * err i) :
    (integral w f indices - integral w p indices).abs ≤ K * integral w err indices := by
  induction indices with
  | nil =>
    change ((0 : Rat) - 0).abs ≤ K * 0
    rw [Rat.abs_of_nonneg (by grind)]
    grind
  | cons i rest ih =>
    have pos := positive i (by simp)
    have step := Rat.mul_le_mul_of_nonneg_left (localError i (by simp)) pos
    have tail := ih (fun j hj => positive j (by simp [hj]))
                    (fun j hj => localError j (by simp [hj]))
    have head : (w i*(f i-p i)).abs ≤ w i * (K * err i) := by
      rw [productAbs, Rat.abs_of_nonneg pos]
      exact step
    have combine := triangle (w i*(f i-p i)) (integral w f rest - integral w p rest)
    simp only [integral]
    rw [show w i*f i + integral w f rest - (w i*p i + integral w p rest) =
          w i*(f i-p i) + (integral w f rest-integral w p rest) from by grind]
    grind

theorem quadrature (w v f p err : Nat → Rat) (spectrum nodes : List Nat) (K : Rat)
    (positive : ∀ i, i ∈ spectrum → 0 ≤ w i)
    (localError : ∀ i, i ∈ spectrum → (f i-p i).abs ≤ K*err i)
    (moments : integral w p spectrum = integral v p nodes)
    (values : ∀ i, i ∈ nodes → f i = p i) :
    (integral w f spectrum - integral v f nodes).abs ≤ K*integral w err spectrum := by
  have interp : ∀ a : List Nat, (∀ i, i ∈ a → f i = p i) →
      integral v f a = integral v p a := by
    intro a
    induction a with
    | nil => intro _; rfl
    | cons i rest ih =>
      intro h
      simp only [integral]
      rw [h i (by simp), ih (fun j hj => h j (by simp [hj]))]
  rw [interp nodes values, ← moments]
  exact envelope w f p err spectrum K positive localError

theorem decreasing (slope t second fourth : Rat)
    (time : 0 < t) (safe : fourth * t * t < 6 * second)
    (estimate : 6*slope ≤ t*(fourth*t*t-6*second)) : slope < 0 := by
  have h : 0 < 6*second-fourth*t*t := by grind
  have a := Rat.mul_pos time h
  grind

#print axioms samePrefix
#print axioms sameMoments
#print axioms quadrature
#print axioms decreasing
end Lightcone.Spin
