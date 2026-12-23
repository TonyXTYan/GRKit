/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Matrix.Mul
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases

/-!
# Dormand–Prince 5(4): the order conditions

GRKit integrates geodesics with Dormand–Prince 5(4) (`grkit-metric/src/ode.rs`). The method is a table of fractions, and
"fifth order" is a finite list of polynomial identities on that table: the 17 rooted-tree conditions of Butcher's theory.
`dormandPrince_order5` checks them for `B5`, `dormandPrince_order4` the 8 up to fourth order for `B4`, and
`dormandPrince_B4_not_order5` that the two really differ in order, so their difference estimates the error of the lower one.
`dormandPrince_fsal` : the last stage may be reused as the next first stage.

What is *not* proved here: Butcher's theorem itself (that these conditions give a local error `O(h⁶)`; Hairer, Nørsett and
Wanner, *Solving ODEs I*, §II.2), and anything about the adaptive step control. The fractions are exact here; the code rounds
each to `f64`.
-/

namespace GRKitChecks.Integrators

open Matrix

/-! ### Dormand–Prince 5(4) -/

/-- `A`, copied from `ode.rs` (with the unused seventh column). -/
def dpA : Matrix (Fin 7) (Fin 7) ℚ :=
  !![0, 0, 0, 0, 0, 0, 0;
     1/5, 0, 0, 0, 0, 0, 0;
     3/40, 9/40, 0, 0, 0, 0, 0;
     44/45, -56/15, 32/9, 0, 0, 0, 0;
     19372/6561, -25360/2187, 64448/6561, -212/729, 0, 0, 0;
     9017/3168, -355/33, 46732/5247, 49/176, -5103/18656, 0, 0;
     35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]

/-- `C`. -/
def dpC : Fin 7 → ℚ := ![0, 1/5, 3/10, 4/5, 8/9, 1, 1]

/-- `B5`. -/
def dpB5 : Fin 7 → ℚ := ![35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]

/-- `B4`. -/
def dpB4 : Fin 7 → ℚ :=
  ![5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40]

/-- The conditions up to order 4 on weights `b`, matrix `A` and nodes `c`: one for each rooted tree with
at most four vertices. -/
def Order4 (A : Matrix (Fin 7) (Fin 7) ℚ) (b c : Fin 7 → ℚ) : Prop :=
  b ⬝ᵥ 1 = 1 ∧
  b ⬝ᵥ c = 1/2 ∧
  b ⬝ᵥ (c * c) = 1/3 ∧ b ⬝ᵥ A *ᵥ c = 1/6 ∧
  b ⬝ᵥ (c * c * c) = 1/4 ∧ b ⬝ᵥ (c * A *ᵥ c) = 1/8 ∧ b ⬝ᵥ A *ᵥ (c * c) = 1/12 ∧
    b ⬝ᵥ A *ᵥ A *ᵥ c = 1/24

/-- The nine conditions of order 5. -/
def Order5 (A : Matrix (Fin 7) (Fin 7) ℚ) (b c : Fin 7 → ℚ) : Prop :=
  b ⬝ᵥ (c * c * c * c) = 1/5 ∧
  b ⬝ᵥ (c * c * A *ᵥ c) = 1/10 ∧
  b ⬝ᵥ (c * A *ᵥ (c * c)) = 1/15 ∧
  b ⬝ᵥ (c * A *ᵥ A *ᵥ c) = 1/30 ∧
  b ⬝ᵥ (A *ᵥ c * A *ᵥ c) = 1/20 ∧
  b ⬝ᵥ A *ᵥ (c * c * c) = 1/20 ∧
  b ⬝ᵥ A *ᵥ (c * A *ᵥ c) = 1/40 ∧
  b ⬝ᵥ A *ᵥ A *ᵥ (c * c) = 1/60 ∧
  b ⬝ᵥ A *ᵥ A *ᵥ A *ᵥ c = 1/120

instance (A b c) : Decidable (Order4 A b c) := by unfold Order4; infer_instance
instance (A b c) : Decidable (Order5 A b c) := by unfold Order5; infer_instance

/-- Each stage's node is the sum of its row, as the autonomous form of the conditions needs. -/
theorem dormandPrince_rowSum : dpA *ᵥ 1 = dpC := by decide +kernel

/-- Each stage uses only earlier ones: the method is explicit. -/
theorem dormandPrince_explicit : ∀ i j : Fin 7, i ≤ j → dpA i j = 0 := by
  intro i j h
  fin_cases i <;> fin_cases j <;> first | rfl | exact absurd h (by decide)

/-- The propagated solution satisfies all 17 conditions up to order 5. -/
theorem dormandPrince_order5 : Order4 dpA dpB5 dpC ∧ Order5 dpA dpB5 dpC := by decide +kernel

/-- The embedded solution satisfies the 8 conditions up to order 4 … -/
theorem dormandPrince_order4 : Order4 dpA dpB4 dpC := by decide +kernel

/-- … and fails at order 5, so the difference of the two is a genuine fifth-order-in-`h` estimate. -/
theorem dormandPrince_B4_not_order5 : dpB4 ⬝ᵥ (dpC * dpC * dpC * dpC) ≠ 1/5 := by decide +kernel

/-- First same as last: the last row of `A` is `B5`, so the last stage is `f` at the new point. -/
theorem dormandPrince_fsal : dpA 6 = dpB5 := by decide +kernel

end GRKitChecks.Integrators
