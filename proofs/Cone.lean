import Std

namespace Lightcone

/- Two-register time updates. The orbit at a cell depends on the preceding
   state of that cell and its neighbours. The type of the local state is
   arbitrary, so it can include the previous pressure sample. -/
theorem backwardCone {Site State : Type}
    (reach : Nat → Site → Prop) (adj : Site → Site → Prop)
    (full reduced : Nat → Site → State)
    (closed : ∀ t i, reach (t+1) i → ∀ j, adj i j → reach t j)
    (sameInitial : ∀ i, reach 0 i → full 0 i = reduced 0 i)
    (sameStep : ∀ t i, reach (t+1) i →
      (∀ j, adj i j → full t j = reduced t j) → full (t+1) i = reduced (t+1) i) :
    ∀ t i, reach t i → full t i = reduced t i := by
  intro t
  induction t with
  | zero => exact sameInitial
  | succ t ih =>
    intro i needed
    exact sameStep t i needed (fun j neighbor => ih j (closed t i needed j neighbor))

/- Distances satisfy a unit propagation inequality on each neighbour pair.
   If a cell can still influence the observation by horizon T, then all
   its immediate predecessors could have done so at the previous step. -/
theorem diamondClosed {Site : Type} (d : Site → Nat) (adj : Site → Site → Prop)
    (lip : ∀ i j, adj i j → d j ≤ d i + 1) (T t : Nat)
    (i : Site) (h : t+1+d i ≤ T) (j : Site) (a : adj i j) : t+d j ≤ T := by
  have := lip i j a
  omega

/- An initially localized impulse cannot travel more than one edge each step.
   The source is injected at step 1. -/
theorem forwardZero {Site State : Type}
    (zero : State) (d : Site → Nat) (adj : Site → Site → Prop)
    (lip : ∀ i j, adj i j → d i ≤ d j + 1)
    (u : Nat → Site → State)
    (init : ∀ i, u 0 i = zero)
    (locality : ∀ t i, t+1 ≤ d i → (∀ j, adj i j → u t j = zero) → u (t+1) i = zero) :
    ∀ t i, t ≤ d i → u t i = zero := by
  intro t
  induction t with
  | zero => exact fun i _ => init i
  | succ t ih =>
    intro i far
    apply locality t i far
    intro j a
    have := lip i j a
    apply ih j
    omega

#print axioms backwardCone
#print axioms diamondClosed
#print axioms forwardZero
end Lightcone
