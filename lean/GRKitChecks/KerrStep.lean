/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Data.Matrix.Mul

/-!
# The Kerr orbit of GRKit's precision tests (`grkit-prec/problems.rs`)

In Mino time `r' = p_r`, `p_r' = R'(r)/2` and `z' = p_z`, `p_z' = Z'(z)/2` for `z = cos θ`, with the potentials of
`KerrC::rr` and `KerrC::zz`, and the classical Runge–Kutta step.
-/

namespace GRKitChecks.KerrStep

open Matrix

section Potentials
variable (a E L Q : ℝ)

/-- `R(r)`, as `rr` forms it (mass 1) -/
def R (r : ℝ) : ℝ := (E * (r ^ 2 + a ^ 2) - a * L) ^ 2 - (r ^ 2 - 2 * r + a ^ 2) * (r ^ 2 + (L - a * E) ^ 2 + Q)
/-- `R'(r)` -/
def R' (r : ℝ) : ℝ :=
  4 * E * r * (E * (r ^ 2 + a ^ 2) - a * L) - (2 * r - 2) * (r ^ 2 + (L - a * E) ^ 2 + Q) - 2 * r * (r ^ 2 - 2 * r + a ^ 2)
/-- `Z(z)`, as `zz` forms it -/
def Z (z : ℝ) : ℝ := Q - z ^ 2 * (Q + L ^ 2 + a ^ 2 * (1 - E ^ 2)) + a ^ 2 * (1 - E ^ 2) * z ^ 2 * z ^ 2
/-- `Z'(z)` -/
def Z' (z : ℝ) : ℝ := 4 * (a ^ 2 * (1 - E ^ 2)) * z ^ 2 * z - 2 * (Q + L ^ 2 + a ^ 2 * (1 - E ^ 2)) * z

theorem R_deriv (r : ℝ) : HasDerivAt (R a E L Q) (R' a E L Q r) r := by
  have h := hasDerivAt_id' r
  have h2 : HasDerivAt (fun r : ℝ => r ^ 2) (2 * r) r := by simpa using h.fun_pow 2
  have p := (((h2.add_const (a ^ 2)).const_mul E).sub_const (a * L)).fun_pow 2
  have d := ((h2.sub (h.const_mul 2)).add_const (a ^ 2)).mul ((h2.add_const ((L - a * E) ^ 2)).add_const Q)
  refine (p.sub d).congr_deriv ?_
  unfold R'; simp only [Pi.sub_apply]; push_cast; ring

theorem Z_deriv (z : ℝ) : HasDerivAt (Z a E L Q) (Z' a E L Q z) z := by
  have h := hasDerivAt_id' z
  have h2 : HasDerivAt (fun z : ℝ => z ^ 2) (2 * z) z := by simpa using h.fun_pow 2
  refine (((h2.mul_const (Q + L ^ 2 + a ^ 2 * (1 - E ^ 2))).const_sub Q).add
    ((h2.const_mul (a ^ 2 * (1 - E ^ 2))).mul h2)).congr_deriv ?_
  unfold Z'; ring

/-- `Z` is the usual polar potential times `sin²θ`: `Q(1 − z²) − z²(a²(1 − E²)(1 − z²) + L²)`. -/
theorem Z_eq (z : ℝ) : Z a E L Q z = Q * (1 - z ^ 2) - z ^ 2 * (a ^ 2 * (1 - E ^ 2) * (1 - z ^ 2) + L ^ 2) := by
  unfold Z; ring

/-- **`kerr_constraints`** stay constant along the exact orbit, and are 0 from **`kerr_initial`** when `r₀` is a turning
point: `p_r² − R(r)` and `p_z² − Z(z)`. -/
theorem constraints {r z pr pz : ℝ → ℝ} (hr : ∀ τ, HasDerivAt r (pr τ) τ) (hz : ∀ τ, HasDerivAt z (pz τ) τ)
    (hpr : ∀ τ, HasDerivAt pr (1 / 2 * R' a E L Q (r τ)) τ) (hpz : ∀ τ, HasDerivAt pz (1 / 2 * Z' a E L Q (z τ)) τ)
    (hQ : 0 ≤ Q) (h0 : R a E L Q (r 0) = 0) (i1 : z 0 = 0) (i2 : pr 0 = 0) (i3 : pz 0 = √Q) (τ : ℝ) :
    pr τ ^ 2 - R a E L Q (r τ) = 0 ∧ pz τ ^ 2 - Z a E L Q (z τ) = 0 := by
  have c : ∀ {F F' y p : ℝ → ℝ}, (∀ x, HasDerivAt F (F' x) x) → (∀ τ, HasDerivAt y (p τ) τ) →
      (∀ τ, HasDerivAt p (1 / 2 * F' (y τ)) τ) → p τ ^ 2 - F (y τ) = p 0 ^ 2 - F (y 0) := fun {F F' y p} hF hy hp => by
    have hd : ∀ τ, HasDerivAt (fun τ => p τ ^ 2 - F (y τ)) 0 τ := fun τ => by
      refine (((hp τ).fun_pow 2).sub ((hF _).comp τ (hy τ))).congr_deriv ?_
      push_cast; ring
    exact is_const_of_deriv_eq_zero (fun x => (hd x).differentiableAt) (fun x => (hd x).deriv) τ 0
  constructor
  · rw [c (R_deriv a E L Q) hr hpr, h0, i2]; ring
  · rw [c (Z_deriv a E L Q) hz hpz, i1, i3, Real.sq_sqrt hQ]; unfold Z; ring

end Potentials

/-! ### `kerr_rk4` -/

/-- The classical table -/
def A : Matrix (Fin 4) (Fin 4) ℚ := !![0, 0, 0, 0; 1/2, 0, 0, 0; 0, 1/2, 0, 0; 0, 0, 1, 0]
@[inherit_doc A] def b : Fin 4 → ℚ := ![1/6, 1/3, 1/3, 1/6]
@[inherit_doc A] def c : Fin 4 → ℚ := ![0, 1/2, 1/2, 1]

/-- **`kerr_rk4`'s weights meet all eight conditions of order 4** (Butcher's), and not the first of order 5. -/
theorem rk4_order : A *ᵥ 1 = c ∧ (b ⬝ᵥ 1 = 1 ∧ b ⬝ᵥ c = 1/2 ∧ b ⬝ᵥ (c * c) = 1/3 ∧ b ⬝ᵥ A *ᵥ c = 1/6 ∧
    b ⬝ᵥ (c * c * c) = 1/4 ∧ b ⬝ᵥ (c * A *ᵥ c) = 1/8 ∧ b ⬝ᵥ A *ᵥ (c * c) = 1/12 ∧ b ⬝ᵥ A *ᵥ A *ᵥ c = 1/24) ∧
    b ⬝ᵥ (c * c * c * c) ≠ 1/5 := by decide +kernel

end GRKitChecks.KerrStep
