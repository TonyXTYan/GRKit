/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination

/-!
# Warp bubbles, a toy geometry (`grkit-warp`)

`ds² = −dt² + |dx − β dt|²` with a prescribed flow `β`; the matter is whatever Einstein's equations then ask for. A bubble's profile `f` is
a function of `u = r²`, and `X = x − vt`, `ρ² = y² + z²`:

* Alcubierre: `β = v f x̂`;
* Natário: `β = v (f + f_u ρ², −f_u X y, −f_u X z)`.

That a flat slice's energy density is `(θ² − θ_ij θ_ij)/16π` (Gauss) is SymPy's (`oracle/cas`, `WRP-2`), as is the Einstein tensor.
-/

namespace GRKitChecks.Warp

open Real Finset

/-! ### The metric -/

section Metric
variable (β : Fin 3 → ℝ)

/-- `covariant` -/
def g : Fin 4 → Fin 4 → ℝ := ![![β 0 * β 0 + β 1 * β 1 + β 2 * β 2 - 1, -β 0, -β 1, -β 2], ![-β 0, 1, 0, 0], ![-β 1, 0, 1, 0],
  ![-β 2, 0, 0, 1]]
/-- `contravariant` -/
def gi : Fin 4 → Fin 4 → ℝ := ![![-1, -β 0, -β 1, -β 2], ![-β 0, 1 - β 0 * β 0, -(β 0 * β 1), -(β 0 * β 2)],
  ![-β 1, -(β 1 * β 0), 1 - β 1 * β 1, -(β 1 * β 2)], ![-β 2, -(β 2 * β 0), -(β 2 * β 1), 1 - β 2 * β 2]]

/-- `inverse_components` is the inverse, for any flow at all: there is no singular point. -/
theorem inverse_metric (i k : Fin 4) : ∑ j, g β i j * gi β j k = if i = k then 1 else 0 := by
  fin_cases i <;> fin_cases k <;> simp [Fin.sum_univ_four, g, gi] <;> ring

/-- `null_momentum` -/
def p (n : Fin 3 → ℝ) (ω : ℝ) : Fin 4 → ℝ := ![-ω * (1 + (β 0 * n 0 + β 1 * n 1 + β 2 * n 2)), ω * n 0, ω * n 1, ω * n 2]

/-- **`null_momentum`** is null for a unit direction `n`, and the Eulerian observer `n^μ = (1, β)` finds the frequency `ω` in it, so
`E = −p_t = ω (1 + β·n)`: with the wind `β − v x̂` for `β` this is the law from which every shift in the crate follows. -/
theorem null_momentum (n : Fin 3 → ℝ) (ω : ℝ) (hn : n 0 ^ 2 + n 1 ^ 2 + n 2 ^ 2 = 1) :
    ∑ a, ∑ b, gi β a b * p β n ω a * p β n ω b = 0 ∧
      -(p β n ω 0 + β 0 * p β n ω 1 + β 1 * p β n ω 2 + β 2 * p β n ω 3) = ω := by
  constructor
  · simp [Fin.sum_univ_four, gi, p]; linear_combination ω ^ 2 * hn
  · simp [p]; ring

/-- `ω_centre = ω_far (1 − v n_x)`: `E` is the same at the centre, where the wind is 0, and far off, where it is `−v x̂`. `sight`'s shift
is this with the direction the light came from, `from = −n`. -/
theorem centre_shift (n : Fin 3 → ℝ) (v ω₀ ω : ℝ) (h : p ![0, 0, 0] n ω₀ 0 = p ![-v, 0, 0] n ω 0) : ω₀ = ω * (1 - v * n 0) := by
  simp [p] at h; linear_combination h

end Metric

/-! ### The flows -/

section Flow
variable {f f' : ℝ → ℝ} {X y z v f'' : ℝ}

/-- Natário's flow; Alcubierre's is `v f` in its first component and 0 in the others. -/
def natario (v : ℝ) (f f' : ℝ → ℝ) (X y z : ℝ) : Fin 3 → ℝ :=
  let u := X * X + y * y + z * z
  ![v * (f u + f' u * (y * y + z * z)), -(v * f' u * X) * y, -(v * f' u * X) * z]

lemma along {F u : ℝ → ℝ} {x c d : ℝ} (hF : HasDerivAt F c (u x)) (hu : HasDerivAt u d x) : HasDerivAt (fun x => F (u x)) (c * d) x :=
  hF.comp x hu

/-- **Natário's flow has no divergence**: with `a = f_u`, `b = f_uu` the three diagonal rates of strain are these, and add up to 0. -/
theorem divergence_free (hf : HasDerivAt f (f' (X * X + y * y + z * z)) (X * X + y * y + z * z))
    (hf' : HasDerivAt f' f'' (X * X + y * y + z * z)) :
    let a := f' (X * X + y * y + z * z)
    HasDerivAt (fun X => natario v f f' X y z 0) (2 * v * X * (a + f'' * (y * y + z * z))) X ∧
    HasDerivAt (fun y => natario v f f' X y z 1) (-(v * X) * (a + 2 * f'' * y ^ 2)) y ∧
    HasDerivAt (fun z => natario v f f' X y z 2) (-(v * X) * (a + 2 * f'' * z ^ 2)) z ∧
    2 * v * X * (a + f'' * (y * y + z * z)) + -(v * X) * (a + 2 * f'' * y ^ 2) + -(v * X) * (a + 2 * f'' * z ^ 2) = 0 := by
  intro a
  have uX : HasDerivAt (fun X => X * X + y * y + z * z) (2 * X) X :=
    ((((hasDerivAt_id' X).mul (hasDerivAt_id' X)).add_const (y * y)).add_const (z * z)).congr_deriv (by ring)
  have uy : HasDerivAt (fun y => X * X + y * y + z * z) (2 * y) y :=
    ((((hasDerivAt_id' y).mul (hasDerivAt_id' y)).const_add (X * X)).add_const (z * z)).congr_deriv (by ring)
  have uz : HasDerivAt (fun z => X * X + y * y + z * z) (2 * z) z :=
    (((hasDerivAt_id' z).mul (hasDerivAt_id' z)).const_add (X * X + y * y)).congr_deriv (by ring)
  have h1 := along (u := fun X => X * X + y * y + z * z) hf uX
  have h2 := along (u := fun X => X * X + y * y + z * z) hf' uX
  have h3 := along (u := fun y => X * X + y * y + z * z) hf' uy
  have h4 := along (u := fun z => X * X + y * y + z * z) hf' uz
  refine ⟨?_, ?_, ?_, by ring⟩
  · show HasDerivAt (fun X => v * (f (X * X + y * y + z * z) + f' (X * X + y * y + z * z) * (y * y + z * z))) _ X
    exact ((h1.add (h2.mul_const (y * y + z * z))).const_mul v).congr_deriv (by ring)
  · show HasDerivAt (fun y => -(v * f' (X * X + y * y + z * z) * X) * y) _ y
    exact (((h3.const_mul v).mul_const X).fun_neg.fun_mul (hasDerivAt_id' y)).congr_deriv (by ring)
  · show HasDerivAt (fun z => -(v * f' (X * X + y * y + z * z) * X) * z) _ z
    exact (((h4.const_mul v).mul_const X).fun_neg.fun_mul (hasDerivAt_id' z)).congr_deriv (by ring)

/-- The rest of `strain` for Natário's flow, off the diagonal: `θ_Xy`, `θ_Xz` halved sums of these, and `θ_yz`. -/
theorem shear (hf : HasDerivAt f (f' (X * X + y * y + z * z)) (X * X + y * y + z * z))
    (hf' : HasDerivAt f' f'' (X * X + y * y + z * z)) :
    let a := f' (X * X + y * y + z * z)
    HasDerivAt (fun y => natario v f f' X y z 0) (2 * v * y * (2 * a + f'' * (y * y + z * z))) y ∧
    HasDerivAt (fun X => natario v f f' X y z 1) (-(v * y) * (a + 2 * f'' * X ^ 2)) X ∧
    HasDerivAt (fun z => natario v f f' X y z 1) (-(2 * v * X * y * z * f'')) z := by
  intro a
  have uX : HasDerivAt (fun X => X * X + y * y + z * z) (2 * X) X :=
    ((((hasDerivAt_id' X).mul (hasDerivAt_id' X)).add_const (y * y)).add_const (z * z)).congr_deriv (by ring)
  have uy : HasDerivAt (fun y => X * X + y * y + z * z) (2 * y) y :=
    ((((hasDerivAt_id' y).mul (hasDerivAt_id' y)).const_add (X * X)).add_const (z * z)).congr_deriv (by ring)
  have uz : HasDerivAt (fun z => X * X + y * y + z * z) (2 * z) z :=
    (((hasDerivAt_id' z).mul (hasDerivAt_id' z)).const_add (X * X + y * y)).congr_deriv (by ring)
  have h1 := along (u := fun y => X * X + y * y + z * z) hf uy
  have h2 := along (u := fun X => X * X + y * y + z * z) hf' uX
  have h3 := along (u := fun y => X * X + y * y + z * z) hf' uy
  have h4 := along (u := fun z => X * X + y * y + z * z) hf' uz
  have q : HasDerivAt (fun y => y * y + z * z) (2 * y) y :=
    (((hasDerivAt_id' y).fun_mul (hasDerivAt_id' y)).add_const (z * z)).congr_deriv (by ring)
  refine ⟨?_, ?_, ?_⟩
  · show HasDerivAt (fun y => v * (f (X * X + y * y + z * z) + f' (X * X + y * y + z * z) * (y * y + z * z))) _ y
    exact ((h1.fun_add (h3.fun_mul q)).const_mul v).congr_deriv (by ring)
  · show HasDerivAt (fun X => -(v * f' (X * X + y * y + z * z) * X) * y) _ X
    exact (((h2.const_mul v).fun_mul (hasDerivAt_id' X)).fun_neg.mul_const y).congr_deriv (by ring)
  · show HasDerivAt (fun z => -(v * f' (X * X + y * y + z * z) * X) * y) _ z
    exact (((h4.const_mul v).mul_const X).fun_neg.mul_const y).congr_deriv (by ring)

/-- **`energy_density`**, `½(θ² − θ_ij θ_ij) = 8πρ`, from those rates. With `f′ = 2ra`, `f″ = 2a + 4r²b`, `c = X/r`, `s² = ρ²/r²`:
Alcubierre's is `−¼v² f′² s²` and Natário's `−¼v² [3f′²c² + (f′ + ½rf″)² s²]`. Neither is ever positive. -/
theorem energy_density {r a b : ℝ} (hr : r ≠ 0) (h : r ^ 2 = X ^ 2 + y ^ 2 + z ^ 2) :
    let ρ2 := y ^ 2 + z ^ 2
    let f₁ := 2 * r * a
    let f₂ := 2 * a + 4 * r ^ 2 * b
    -- Alcubierre: `θ_XX = 2vXa`, `θ_Xy = v y a`, `θ_Xz = v z a`
    (((2 * v * X * a) ^ 2 - ((2 * v * X * a) ^ 2 + 2 * (v * y * a) ^ 2 + 2 * (v * z * a) ^ 2)) / 2 =
      -(v ^ 2 / 4) * (f₁ ^ 2 * (ρ2 / r ^ 2))) ∧
    -- Natário
    (0 ^ 2 - ((2 * v * X * (a + b * ρ2)) ^ 2 + (v * X * (a + 2 * b * y ^ 2)) ^ 2 + (v * X * (a + 2 * b * z ^ 2)) ^ 2 +
        2 * ((2 * v * y * (2 * a + b * ρ2) - v * y * (a + 2 * b * X ^ 2)) / 2) ^ 2 +
        2 * ((2 * v * z * (2 * a + b * ρ2) - v * z * (a + 2 * b * X ^ 2)) / 2) ^ 2 + 2 * (2 * v * X * y * z * b) ^ 2)) / 2 =
      -(v ^ 2 / 4) * (3 * f₁ ^ 2 * (X ^ 2 / r ^ 2) + (f₁ + r * f₂ / 2) ^ 2 * (ρ2 / r ^ 2)) := by
  intro ρ2 f₁ f₂
  constructor
  · simp only [f₁, ρ2]; field_simp; ring
  · have hx : X ^ 2 = r ^ 2 - (y ^ 2 + z ^ 2) := by linear_combination -h
    simp only [f₁, f₂, ρ2]
    have e1 : 3 * (2 * r * a) ^ 2 * (X ^ 2 / r ^ 2) = 12 * a ^ 2 * X ^ 2 := by field_simp; ring
    have e2 : (2 * r * a + r * (2 * a + 4 * r ^ 2 * b) / 2) ^ 2 * ((y ^ 2 + z ^ 2) / r ^ 2) =
        (3 * a + 2 * r ^ 2 * b) ^ 2 * (y ^ 2 + z ^ 2) := by field_simp; ring
    rw [e1, e2, h]; ring

theorem never_positive (v k : ℝ) (hk : 0 ≤ k) : -v * v / (32 * π) * k ≤ 0 := by
  have : 0 ≤ v * v / (32 * π) * k := mul_nonneg (div_nonneg (mul_self_nonneg v) (by positivity)) hk
  linarith [show -v * v / (32 * π) * k = -(v * v / (32 * π) * k) by ring]

/-- **`total_energy`**: over a sphere `∫ c² dΩ = 4π/3`, `∫ s² dΩ = 8π/3`, so a shell holds `−v²/12 r²f′²`, and for Natário besides
`−v²/48 r⁴f″²` and `−v²/24 (r³f′²)′`, which adds up to nothing over the whole wall. -/
theorem shell {f₁ : ℝ → ℝ} {r f₂ : ℝ} (h : HasDerivAt f₁ f₂ r) :
    HasDerivAt (fun r => r ^ 3 * f₁ r ^ 2) (3 * r ^ 2 * f₁ r ^ 2 + 2 * r ^ 3 * f₁ r * f₂) r ∧
    -v ^ 2 / (32 * π) * (f₁ r ^ 2 * (8 * π / 3)) * r ^ 2 = -(v ^ 2 / 12) * (r ^ 2 * f₁ r ^ 2) ∧
    -v ^ 2 / (32 * π) * (3 * f₁ r ^ 2 * (4 * π / 3) + (f₁ r + r * f₂ / 2) ^ 2 * (8 * π / 3)) * r ^ 2 =
      -(v ^ 2 / 12) * (r ^ 2 * f₁ r ^ 2) - v ^ 2 / 48 * (r ^ 4 * f₂ ^ 2) -
        v ^ 2 / 24 * (3 * r ^ 2 * f₁ r ^ 2 + 2 * r ^ 3 * f₁ r * f₂) := by
  refine ⟨((hasDerivAt_pow 3 r).mul (h.pow 2)).congr_deriv (by push_cast; simp only [Pi.pow_apply]; ring), ?_, ?_⟩ <;> field_simp <;> ring

/-- **`null_energy_axial`**: the two senses add up to `−v²f′²s²/4π`, so where the profile changes across the axis one of them is
negative, at any speed but 0. -/
theorem null_energy_axial {f₁ s2 lap : ℝ} (hv : v ≠ 0) (hf : f₁ ≠ 0) (hs : 0 < s2) :
    (-v * v * f₁ * f₁ * s2 + v * lap) / (8 * π) < 0 ∨ (-v * v * f₁ * f₁ * s2 - v * lap) / (8 * π) < 0 := by
  have h : 0 < v * v * (f₁ * f₁) * s2 := mul_pos (mul_pos (mul_self_pos.mpr hv) (mul_self_pos.mpr hf)) hs
  by_contra hc
  push Not at hc
  have h1 := mul_nonneg hc.1 (show (0 : ℝ) ≤ 8 * π by positivity)
  have h2 := mul_nonneg hc.2 (show (0 : ℝ) ≤ 8 * π by positivity)
  rw [div_mul_cancel₀ _ (by positivity)] at h1 h2
  linarith [show -v * v * f₁ * f₁ * s2 = -(v * v * (f₁ * f₁) * s2) by ring]

end Flow

/-! ### The profiles -/

section Profile
variable {σ R r : ℝ}

/-- **`Tanh::f`**: Alcubierre's profile is `1/(1 + sinh²σr/cosh²σR)`, with nothing subtracted, and `gap` is 1 less it. -/
theorem tanh_profile (h : σ * R ≠ 0) :
    (tanh (σ * (r + R)) - tanh (σ * (r - R))) / (2 * tanh (σ * R)) = 1 / (1 + sinh (σ * r) ^ 2 / cosh (σ * R) ^ 2) ∧
    1 - 1 / (1 + sinh (σ * r) ^ 2 / cosh (σ * R) ^ 2) = sinh (σ * r) ^ 2 / (cosh (σ * R) ^ 2 + sinh (σ * r) ^ 2) := by
  have hS : sinh (σ * R) ≠ 0 := by rwa [Ne, sinh_eq_zero]
  have c1 := cosh_pos (σ * R)
  have c2 := cosh_pos (σ * (r + R))
  have c3 := cosh_pos (σ * (r - R))
  have e1 := cosh_sq (σ * R)
  have e2 := cosh_sq (σ * r)
  have hp : cosh (σ * (r + R)) * cosh (σ * (r - R)) = cosh (σ * R) ^ 2 + sinh (σ * r) ^ 2 := by
    rw [mul_add, mul_sub, cosh_add, cosh_sub]
    linear_combination cosh (σ * R) ^ 2 * e2 - sinh (σ * r) ^ 2 * (cosh_sq (σ * R) - cosh_sq (σ * R)) + sinh (σ * r) ^ 2 * e1
  have hs : sinh (σ * (r + R)) * cosh (σ * (r - R)) - cosh (σ * (r + R)) * sinh (σ * (r - R)) =
      2 * sinh (σ * R) * cosh (σ * R) := by
    rw [← sinh_two_mul, ← sinh_sub]; congr 1; ring
  constructor
  · rw [tanh_eq_sinh_div_cosh, tanh_eq_sinh_div_cosh, tanh_eq_sinh_div_cosh, div_sub_div _ _ c2.ne' c3.ne', hs, hp]
    have : 0 < cosh (σ * R) ^ 2 + sinh (σ * r) ^ 2 := by positivity
    field_simp
  · have : 0 < cosh (σ * R) ^ 2 + sinh (σ * r) ^ 2 := by positivity
    field_simp; ring

/-- `sinh2`: its doubling rule, for the function and for its reciprocal `c`; and the ratio of its series' terms, `(4w)ᵏ/(2(2k)!)`. -/
theorem sinh2 (y : ℝ) :
    sinh (2 * y) ^ 2 = 4 * sinh y ^ 2 * (1 + sinh y ^ 2) ∧
    (sinh y ≠ 0 → 1 / sinh (2 * y) ^ 2 = 1 / sinh y ^ 2 * (1 / sinh y ^ 2) * (1 / 4) / (1 + 1 / sinh y ^ 2)) ∧
    ∀ (k : ℕ) (w : ℝ), (4 * w) ^ (k + 1) / (2 * (2 * (k + 1)).factorial) =
      (4 * w) ^ k / (2 * (2 * k).factorial) * w / ((2 * k + 1) * (1 / 2 * k + 1 / 2)) := by
  have h : sinh (2 * y) ^ 2 = 4 * sinh y ^ 2 * (1 + sinh y ^ 2) := by
    rw [sinh_two_mul]; linear_combination 4 * sinh y ^ 2 * cosh_sq y
  refine ⟨h, fun hs => ?_, fun k w => ?_⟩
  · have : 0 < 1 + sinh y ^ 2 := by positivity
    rw [h]; field_simp; ring
  · rw [show 2 * (k + 1) = 2 * k + 1 + 1 by ring, Nat.factorial_succ, Nat.factorial_succ]
    push_cast
    have := Nat.cast_ne_zero (R := ℝ).mpr (Nat.factorial_ne_zero (2 * k))
    field_simp; ring

/-- `Wall::f` as a polynomial in `q = (outer − r)/(outer − inner)` -/
def wall (q : ℝ) : ℝ := q ^ 4 * (35 - 84 * q + 70 * q ^ 2 - 20 * q ^ 3)

/-- **`Wall`**: the slope is `140 q³(1 − q)³` in `q`, so three derivatives vanish at both ends; it goes from 0 to 1; and `gap` is the same
polynomial from the other side. -/
theorem wall_spec (q : ℝ) :
    HasDerivAt wall (140 * (q * (1 - q)) ^ 3) q ∧ wall 0 = 0 ∧ wall 1 = 1 ∧ 1 - wall q = wall (1 - q) := by
  refine ⟨?_, by norm_num [wall], by norm_num [wall], by unfold wall; ring⟩
  unfold wall
  refine ((hasDerivAt_pow 4 q).mul ((((hasDerivAt_id' q).const_mul 84).const_sub 35 |>.add ((hasDerivAt_pow 2 q).const_mul 70)).sub
    ((hasDerivAt_pow 3 q).const_mul 20))).congr_deriv ?_
  simp only [Pi.add_apply, Pi.sub_apply]; push_cast; ring

/-- `gap`'s argument: `(r − inner)/(outer − inner)` from `e = r² − inner²`, with nothing subtracted. -/
theorem gap_argument {a b e : ℝ} (hr : r ^ 2 = a ^ 2 + e) (h : r + a ≠ 0) : e / (r + a) / (b - a) = (r - a) / (b - a) := by
  rw [show e = (r - a) * (r + a) by linear_combination -hr, mul_div_cancel_right₀ _ h]

/-- **`wall_integral`** in closed form: `∫ r² f′² dr` over the wall, `r = a + w p`, `f′ = −140 p³(1 − p)³/w`. -/
theorem wall_integral {a w : ℝ} (hw : w ≠ 0) :
    ∫ p in (0 : ℝ)..1, (a + w * p) ^ 2 * (140 * (p * (1 - p)) ^ 3 / w) ^ 2 * w =
      19600 / w * ((a * a + a * w) / 12012 + w * w / 45045) := by
  have d : ∀ p : ℝ, HasDerivAt (fun p : ℝ => 19600 / w *
      (a ^ 2 * (p ^ 7 / 7 - 6 * p ^ 8 / 8 + 15 * p ^ 9 / 9 - 20 * p ^ 10 / 10 + 15 * p ^ 11 / 11 - 6 * p ^ 12 / 12 + p ^ 13 / 13) +
        2 * a * w * (p ^ 8 / 8 - 6 * p ^ 9 / 9 + 15 * p ^ 10 / 10 - 20 * p ^ 11 / 11 + 15 * p ^ 12 / 12 - 6 * p ^ 13 / 13 + p ^ 14 / 14) +
        w ^ 2 * (p ^ 9 / 9 - 6 * p ^ 10 / 10 + 15 * p ^ 11 / 11 - 20 * p ^ 12 / 12 + 15 * p ^ 13 / 13 - 6 * p ^ 14 / 14 + p ^ 15 / 15)))
      ((a + w * p) ^ 2 * (140 * (p * (1 - p)) ^ 3 / w) ^ 2 * w) p := by
    intro p
    have m : ∀ n : ℕ, HasDerivAt (fun p : ℝ => p ^ (n + 1) / ((n + 1 : ℕ) : ℝ)) (p ^ n) p := fun n =>
      ((hasDerivAt_pow (n + 1) p).div_const _).congr_deriv (by
        have : ((n + 1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr n.succ_ne_zero
        rw [Nat.add_sub_cancel]; field_simp)
    have six : ∀ n : ℕ, HasDerivAt (fun p : ℝ => p ^ (n + 1) / ((n + 1 : ℕ) : ℝ) - 6 * (p ^ (n + 2) / ((n + 2 : ℕ) : ℝ)) +
        15 * (p ^ (n + 3) / ((n + 3 : ℕ) : ℝ)) - 20 * (p ^ (n + 4) / ((n + 4 : ℕ) : ℝ)) + 15 * (p ^ (n + 5) / ((n + 5 : ℕ) : ℝ)) -
        6 * (p ^ (n + 6) / ((n + 6 : ℕ) : ℝ)) + p ^ (n + 7) / ((n + 7 : ℕ) : ℝ)) (p ^ n * (1 - p) ^ 6) p := fun n =>
      (((((((m n).sub ((m (n + 1)).const_mul 6)).add ((m (n + 2)).const_mul 15)).sub ((m (n + 3)).const_mul 20)).add
        ((m (n + 4)).const_mul 15)).sub ((m (n + 5)).const_mul 6)).add (m (n + 6))).congr_deriv (by ring)
    refine ((((((six 6).const_mul (a ^ 2)).add ((six 7).const_mul (2 * a * w))).add ((six 8).const_mul (w ^ 2))).const_mul
      (19600 / w)).congr_of_eventuallyEq (Filter.Eventually.of_forall fun p => ?_)).congr_deriv ?_
    · simp only [Pi.add_apply]; push_cast; ring
    · field_simp; ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun p _ => d p) (Continuous.intervalIntegrable (by fun_prop) _ _)]
  field_simp; ring

end Profile

/-! ### Light along the axis, and the horizon -/

section Axis
variable {f : ℝ → ℝ} {v x f₁ : ℝ}

/-- **`horizon_radius`**: a forward ray on the axis moves at `1 − v(1 − f)`, so it stands still where `f = 1 − 1/v`; and there `g_tt = 0`
for the wind `v(f − 1)`. -/
theorem horizon (hv : v ≠ 0) (F : ℝ) : (1 - v * (1 - F) = 0 ↔ F = 1 - 1 / v) ∧ (F = 1 - 1 / v → (v * (F - 1)) ^ 2 - 1 = 0) := by
  constructor
  · constructor
    · intro h; field_simp; linear_combination h
    · rintro rfl; field_simp; ring
  · rintro rfl; field_simp; ring

/-- **`horizon_rate`**: near it the ray's speed is `−κ (X − r_H)` to first order, `κ = v |f′|`, for a profile that falls. -/
theorem horizon_rate (h : HasDerivAt f f₁ x) (hf : f₁ ≤ 0) (hv : 0 < v) :
    HasDerivAt (fun x => 1 - v * (1 - f x)) (-(v * |f₁|)) x := by
  refine (((h.const_sub 1).const_mul v).const_sub 1).congr_deriv ?_
  rw [abs_of_nonpos hf]

/-- **`axis_lead`** and **`dust_drag`**: in the lab light on the axis gains `v f dt` on light beside it, `dt = dX/(1 − v(1 − f))`, and a
grain that the flow carries, `dX/dt = −v(1 − f)` seen from the bubble, moves `v f dt = f/(1 − f) |dX|`, whatever `v`. The lead is
positive for any `0 < v < 1`. -/
theorem carried {F : ℝ} (hv : 0 < v) (hF : F ≠ 1) :
    v * F * (1 / (v * (1 - F))) = F / (1 - F) ∧ (v < 1 → 0 < F → F < 1 → 0 < v * F / (1 - v * (1 - F))) := by
  have h : 1 - F ≠ 0 := sub_ne_zero.mpr hF.symm
  refine ⟨by field_simp, fun h1 h2 h3 => div_pos (mul_pos hv h2) ?_⟩
  nlinarith

/-- `dust_drag`'s variable: with `r² = X² + ρ²`, `near² = ρ² − inner²`, `X = near sinh t`, `gap` takes `r² − inner² = (near cosh t)²`. -/
theorem drag_variable {n ρ i t : ℝ} (hn : n ^ 2 = (ρ - i) * (ρ + i)) :
    (n * sinh t) ^ 2 + ρ ^ 2 - i ^ 2 = (n * cosh t) * (n * cosh t) := by
  linear_combination (-1 : ℝ) * hn - n ^ 2 * cosh_sq t

/-- **`mach_cone`**: near the stagnation point `y′ = q + by`, `q′ = −ay − (b + κ)q`; `λ` is the growing rate, `q = (λ − b) y` its
direction, and on `δX = −½(λ − b) y²` the energy `½q² + (−κ δX·(−1)) …` vanishes to second order in `y`: `½q² + ½κqy + ½ay² + bqy = 0`. -/
theorem mach_cone {a b κ s l : ℝ} (hs : s ^ 2 = κ ^ 2 + 4 * b * (b + κ) - 4 * a) (hl : l = 1 / 2 * (s - κ)) (y : ℝ) :
    let q := (l - b) * y
    q + b * y = l * y ∧ -a * y - (b + κ) * q = l * q ∧ q ^ 2 / 2 + κ * q * y / 2 + a * y ^ 2 / 2 + b * q * y = 0 := by
  intro q
  have h : l ^ 2 + κ * l - b * (b + κ) + a = 0 := by rw [hl]; linear_combination hs / 4
  refine ⟨by simp only [q]; ring, ?_, ?_⟩
  · simp only [q]; linear_combination (-y) * h
  · simp only [q]; linear_combination y ^ 2 / 2 * h

/-- The cone beyond the bubble: `E = 0` is `n_x = 1/v`, and such a ray, moving at `n − v x̂`, keeps `n·X`: it slides along a cone of
half-angle `arcsin(1/v)`. -/
theorem mach_angle {nx ny : ℝ} (hn : nx ^ 2 + ny ^ 2 = 1) (hE : 1 + -v * nx = 0) : nx * (nx - v) + ny * ny = 0 := by
  linear_combination hn + hE

end Axis

end GRKitChecks.Warp
