/-
Copyright (c) 2027 Tony Yan.
-/
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-!
# Gas that falls round two holes (`grkit-methods`, `nested.rs` and `falling.rs`)

* `jacobi_constant`: a body keeps `H − Ω (x p_y − y p_x)` if its Hamiltonian is the same for somebody who turns along at the rate `Ω`.
* `mass_shell`: the Hamiltonian of `Nested::flow` is the `−p_t` of a body of mass 1.
* `boosted_*`: lapse, shift and space part of a lonely hole that moves are the closed forms of `nested.rs`.
* `in_an_even_field_*`: a hole with the masses `m^ψ` and `m^N` beside an even field is a lonely hole of mass `m`, by clocks that go slower and rulers that are longer.
* `drag_deriv`, `circumference`, `lost`: the small formulas in the code.

That two such holes at a finite distance solve Einstein's equations only approximately is no theorem: `tests/nested.rs` measures it.
-/

namespace GRKitChecks.Falling

open Real

/-! ### Jacobi's constant -/

section Jacobi

/-- Time, place and momentum: `(t, x, y, p_x, p_y)`. -/
abbrev Phase := ℝ × ℝ × ℝ × ℝ × ℝ

/-- A turn by the angle `Ω s` of place and momentum, while the time goes on by `s`. -/
noncomputable def turned (Ω : ℝ) (q : Phase) (s : ℝ) : Phase :=
  (q.1 + s, cos (Ω * s) * q.2.1 - sin (Ω * s) * q.2.2.1, sin (Ω * s) * q.2.1 + cos (Ω * s) * q.2.2.1,
    cos (Ω * s) * q.2.2.2.1 - sin (Ω * s) * q.2.2.2.2, sin (Ω * s) * q.2.2.2.1 + cos (Ω * s) * q.2.2.2.2)

/-- How `turned` begins. -/
lemma turned_deriv (Ω : ℝ) (q : Phase) :
    HasDerivAt (turned Ω q) (1, -(Ω * q.2.2.1), Ω * q.2.1, -(Ω * q.2.2.2.2), Ω * q.2.2.2.1) 0 := by
  have h : HasDerivAt (fun s : ℝ => Ω * s) Ω 0 := ((hasDerivAt_id (0 : ℝ)).const_mul Ω).congr_deriv (mul_one Ω)
  have hc : HasDerivAt (fun s => cos (Ω * s)) 0 0 := h.cos.congr_deriv (by simp)
  have hs : HasDerivAt (fun s => sin (Ω * s)) Ω 0 := h.sin.congr_deriv (by simp)
  have one (a b : ℝ) : HasDerivAt (fun s => cos (Ω * s) * a - sin (Ω * s) * b) (-(Ω * b)) 0 :=
    ((hc.mul_const a).sub (hs.mul_const b)).congr_deriv (by ring)
  have two (a b : ℝ) : HasDerivAt (fun s => sin (Ω * s) * a + cos (Ω * s) * b) (Ω * a) 0 :=
    ((hs.mul_const a).add (hc.mul_const b)).congr_deriv (by ring)
  exact ((hasDerivAt_id (0 : ℝ)).const_add q.1).prodMk
    ((one _ _).prodMk ((two _ _).prodMk ((one _ _).prodMk (two _ _))))

/-- **Jacobi's constant.** Let `H` be the same after every time `s` for somebody who has turned by `Ω s` with the holes, as it is when these are held on a circle. Then a body that moves by
Hamilton's equations keeps `H − Ω (x p_y − y p_x)`, which is `−p_t − Ω p_φ`. -/
theorem jacobi_constant {H : Phase → ℝ} {Ω : ℝ} (hH : Differentiable ℝ H) (hsym : ∀ q s, H (turned Ω q s) = H q) {q : ℝ → Phase}
    (hq : ∀ τ, HasDerivAt q (1, fderiv ℝ H (q τ) (0, 0, 0, 1, 0), fderiv ℝ H (q τ) (0, 0, 0, 0, 1), -fderiv ℝ H (q τ) (0, 1, 0, 0, 0),
      -fderiv ℝ H (q τ) (0, 0, 1, 0, 0)) τ) (τ₁ τ₂ : ℝ) :
    H (q τ₁) - Ω * ((q τ₁).2.1 * (q τ₁).2.2.2.2 - (q τ₁).2.2.1 * (q τ₁).2.2.2.1) =
      H (q τ₂) - Ω * ((q τ₂).2.1 * (q τ₂).2.2.2.2 - (q τ₂).2.2.1 * (q τ₂).2.2.2.1) := by
  have split (L : Phase →L[ℝ] ℝ) (a b c d e : ℝ) : L (a, b, c, d, e) =
      a * L (1, 0, 0, 0, 0) + b * L (0, 1, 0, 0, 0) + c * L (0, 0, 1, 0, 0) + d * L (0, 0, 0, 1, 0) + e * L (0, 0, 0, 0, 1) := by
    have : ((a, b, c, d, e) : Phase) = a • (1, 0, 0, 0, 0) + b • (0, 1, 0, 0, 0) + c • (0, 0, 1, 0, 0) + d • (0, 0, 0, 1, 0) + e • (0, 0, 0, 0, 1) := by
      simp
    rw [this]; simp only [map_add, map_smul, smul_eq_mul]
  have key (τ : ℝ) : HasDerivAt (fun τ => H (q τ) - Ω * ((q τ).2.1 * (q τ).2.2.2.2 - (q τ).2.2.1 * (q τ).2.2.2.1)) 0 τ := by
    -- what the symmetry says at `s = 0`
    have at0 : turned Ω (q τ) 0 = q τ := by simp [turned]
    have hs := (hH (turned Ω (q τ) 0)).hasFDerivAt.comp_hasDerivAt (0 : ℝ) (turned_deriv Ω (q τ))
    rw [at0] at hs
    have hc : HasDerivAt (H ∘ turned Ω (q τ)) 0 0 := by
      have : H ∘ turned Ω (q τ) = fun _ => H (q τ) := funext fun s => hsym (q τ) s
      rw [this]; exact hasDerivAt_const _ _
    have sym := hs.unique hc
    have hp := (hq τ).hasFDerivAt
    have h1 := (hH (q τ)).hasFDerivAt.comp_hasDerivAt τ (hq τ)
    have hx : HasDerivAt (fun τ => (q τ).2.1) (fderiv ℝ H (q τ) (0, 0, 0, 1, 0)) τ := hp.snd.fst.hasDerivAt.congr_deriv (by simp)
    have hy : HasDerivAt (fun τ => (q τ).2.2.1) (fderiv ℝ H (q τ) (0, 0, 0, 0, 1)) τ := hp.snd.snd.fst.hasDerivAt.congr_deriv (by simp)
    have hu : HasDerivAt (fun τ => (q τ).2.2.2.1) (-fderiv ℝ H (q τ) (0, 1, 0, 0, 0)) τ := hp.snd.snd.snd.fst.hasDerivAt.congr_deriv (by simp)
    have hv : HasDerivAt (fun τ => (q τ).2.2.2.2) (-fderiv ℝ H (q τ) (0, 0, 1, 0, 0)) τ := hp.snd.snd.snd.snd.hasDerivAt.congr_deriv (by simp)
    refine (h1.sub (((hx.mul hv).sub (hy.mul hu)).const_mul Ω)).congr_deriv ?_
    have s1 := split (fderiv ℝ H (q τ)) 1 (-(Ω * (q τ).2.2.1)) (Ω * (q τ).2.1) (-(Ω * (q τ).2.2.2.2)) (Ω * (q τ).2.2.2.1)
    have s2 := split (fderiv ℝ H (q τ)) 1 (fderiv ℝ H (q τ) (0, 0, 0, 1, 0)) (fderiv ℝ H (q τ) (0, 0, 0, 0, 1))
      (-fderiv ℝ H (q τ) (0, 1, 0, 0, 0)) (-fderiv ℝ H (q τ) (0, 0, 1, 0, 0))
    linear_combination s2 + sym - s1
  exact is_const_of_deriv_eq_zero (fun τ => (key τ).differentiableAt) (fun τ => (key τ).deriv) τ₁ τ₂

end Jacobi

/-! ### The space round the holes -/

/-- `E = α √(1 + K) − β·p` solves the mass shell `g^{μν} p_μ p_ν = −1` for `p_t = −E`, where `g^{tt} = −1/α²`, `g^{ti} = β^i/α²` and `g^{ij} p_i p_j = K − (β·p)²/α²`. -/
theorem mass_shell {α K b E : ℝ} (hα : α ≠ 0) (hK : 0 ≤ 1 + K) (hE : E = α * √(1 + K) - b) :
    -(1 / α ^ 2 * (-E) ^ 2) + 2 * (b / α ^ 2) * (-E) + (K - b ^ 2 / α ^ 2) = -1 := by
  have h := sq_sqrt hK
  have hE2 : (E + b) ^ 2 = α ^ 2 * (1 + K) := by rw [hE]; linear_combination α ^ 2 * h
  have hi : α ^ 2 * (1 / α ^ 2) = 1 := by field_simp
  linear_combination (-(1 / α ^ 2)) * hE2 - (1 + K) * hi

section Boost
variable {N P γ2 s C V2 : ℝ}

/-! A hole at rest has `g⁻¹ = P η − (1/N² − P) u⊗u` with `P = ψ⁻⁴` and its own four-velocity `u`. So a hole that moves at `V` has the same with `u = γ (1, V)`. Here `γ2 = γ²`, `V2 = V²`,
`4 s = 1 − N² P` and `C = 4 γ² s/(1 + 4 γ² s V²)`. -/

/-- `lapse² = −1/g^{tt} = N² (1 − C V²)` -/
theorem boosted_lapse (hN : N ≠ 0) (hγ : γ2 * (1 - V2) = 1) (hs : 4 * s = 1 - N ^ 2 * P) (hd : 1 + 4 * γ2 * s * V2 ≠ 0)
    (hC : C = 4 * γ2 * s / (1 + 4 * γ2 * s * V2)) :
    -1 / (-P - (1 / N ^ 2 - P) * γ2) = N ^ 2 * (1 - C * V2) := by
  have h : -P - (1 / N ^ 2 - P) * γ2 = -(1 + 4 * γ2 * s * V2) / N ^ 2 := by
    field_simp
    linear_combination (-(1 - N ^ 2 * P)) * hγ + γ2 * V2 * hs
  rw [h, hC]
  field_simp
  ring

/-- `shift = g^{ti} · lapse² = −C V`: `g^{ti} = −(1/N² − P) γ² V^i`. -/
theorem boosted_shift {V : ℝ} (hN : N ≠ 0) (hs : 4 * s = 1 - N ^ 2 * P) (hd : 1 + 4 * γ2 * s * V2 ≠ 0)
    (hC : C = 4 * γ2 * s / (1 + 4 * γ2 * s * V2)) :
    -(1 / N ^ 2 - P) * γ2 * V * (N ^ 2 * (1 - C * V2)) = -(C * V) := by
  have h : (1 / N ^ 2 - P) * N ^ 2 = 4 * s := by field_simp; linear_combination -hs
  have h1 : 1 - C * V2 = 1 / (1 + 4 * γ2 * s * V2) := by rw [hC]; field_simp; ring
  calc -(1 / N ^ 2 - P) * γ2 * V * (N ^ 2 * (1 - C * V2)) = -((1 / N ^ 2 - P) * N ^ 2) * γ2 * V * (1 - C * V2) := by ring
    _ = -(C * V) := by rw [h, h1, hC]; ring

/-- The inverse of the space part, `g^{ij} + β^i β^j/lapse² = P (δ^{ij} − C V^i V^j)`, for any two directions. -/
theorem boosted_space {V W δ : ℝ} (hN : N ≠ 0) (hγ : γ2 * (1 - V2) = 1) (hs : 4 * s = 1 - N ^ 2 * P) (hd : 1 + 4 * γ2 * s * V2 ≠ 0)
    (hC : C = 4 * γ2 * s / (1 + 4 * γ2 * s * V2)) :
    P * δ - (1 / N ^ 2 - P) * γ2 * V * W + C * V * (C * W) / (N ^ 2 * (1 - C * V2)) = P * (δ - C * V * W) := by
  have h1 : 1 - C * V2 = 1 / (1 + 4 * γ2 * s * V2) := by rw [hC]; field_simp; ring
  have h2 : P = (1 - 4 * s) / N ^ 2 := by rw [eq_div_iff (pow_ne_zero 2 hN)]; linear_combination hs
  have h3 : 1 + 4 * γ2 * s * V2 - 4 * γ2 * s = 1 - 4 * s := by linear_combination (-4 * s) * hγ
  have h4 : C * (1 + 4 * γ2 * s * V2) = 4 * γ2 * s := by rw [hC, div_mul_cancel₀ _ hd]
  have h5 : C * V * (C * W) / (N ^ 2 * (1 / (1 + 4 * γ2 * s * V2))) = C * (C * (1 + 4 * γ2 * s * V2)) * V * W / N ^ 2 := by
    rw [mul_one_div, div_div_eq_mul_div]; ring
  rw [h1, h5, h4, h2]
  linear_combination V * W / N ^ 2 * h4 - V * W / N ^ 2 * C * h3

end Boost

section Even
variable {m u r : ℝ}

/-- `ψ` of a hole with the mass `m^ψ = m/(1 + u)` beside an even field `u = Φ/2` is that field's `1 + u` times the `ψ` of a lonely hole of mass `m`, where rulers are `(1 + u)²` times as long. -/
theorem in_an_even_field_psi (hr : r ≠ 0) (hu : 1 + u ≠ 0) : 1 + u + m / (1 + u) / (2 * r) = (1 + u) * (1 + m / (2 * ((1 + u) ^ 2 * r))) := by
  field_simp

/-- And `N ψ` with `m^N = m (1 − u)/(1 + u)²` is `1 − u` times that of the lonely hole: together, its clocks go `(1 − u)/(1 + u)` as fast as they would without the field. -/
theorem in_an_even_field_lapse (hr : r ≠ 0) (hu : 1 + u ≠ 0) :
    1 - u - m * (1 - u) / (1 + u) ^ 2 / (2 * r) = (1 - u) * (1 - m / (2 * ((1 + u) ^ 2 * r))) := by
  field_simp

end Even

/-! ### Small formulas -/

/-- `drag`: the second number that it gives is the first one's derivative by `ln r`, which for `q = m/2r` is `−q d/dq`. -/
theorem drag_deriv {q : ℝ} (hq : 1 + q ≠ 0) :
    HasDerivAt (fun q => 1 / 4 * (1 - (1 - q) ^ 2 / (1 + q) ^ 6)) (1 / 2 * (1 - q) / (1 + q) ^ 6 + 3 / 2 * (1 - q) ^ 2 / (1 + q) ^ 7) q ∧
      -q * (1 / 2 * (1 - q) / (1 + q) ^ 6 + 3 / 2 * (1 - q) ^ 2 / (1 + q) ^ 7) = -(1 / 2) * q * (1 - q) / (1 + q) ^ 6 * (1 + 3 * (1 - q) / (1 + q)) := by
  constructor
  · have a : HasDerivAt (fun q : ℝ => (1 - q) ^ 2) (-2 * (1 - q)) q :=
      (((hasDerivAt_id q).const_sub 1).pow 2).congr_deriv (by norm_num [id] <;> ring)
    have b : HasDerivAt (fun q : ℝ => (1 + q) ^ 6) (6 * (1 + q) ^ 5) q :=
      (((hasDerivAt_id q).const_add 1).pow 6).congr_deriv (by norm_num [id] <;> ring)
    refine (((a.div b (pow_ne_zero 6 hq)).const_sub 1).const_mul (1 / 4)).congr_deriv ?_
    field_simp <;> ring
  · field_simp <;> ring

/-- `isotropic`: the circle of that radius round a lonely hole is `2πρ` long, `r (1 + m/2r)² = ρ`. -/
theorem circumference {m ρ : ℝ} (hm : 0 < m) (hρ : 2 * m ≤ ρ) :
    let r := (ρ - m + √(ρ * (ρ - 2 * m))) / 2
    r * (1 + m / (2 * r)) ^ 2 = ρ := by
  intro r
  have h := sq_sqrt (show 0 ≤ ρ * (ρ - 2 * m) by nlinarith)
  have hr : 0 < r := by have := sqrt_nonneg (ρ * (ρ - 2 * m)); simp only [r]; linarith
  have h2 : r ^ 2 + (m - ρ) * r + m ^ 2 / 4 = 0 := by simp only [r]; linear_combination (1 / 4) * h
  field_simp
  linear_combination 4 * h2

/-- `LOST`, `(3 + √5)/2`: at so many times `m/2` the circle is `2π · 2.5 m` long, inside light's orbit at `3m`. -/
theorem lost {m : ℝ} (hm : 0 < m) :
    let r := (3 + √5) / 2 * (m / 2)
    r * (1 + m / (2 * r)) ^ 2 = 5 / 2 * m := by
  intro r
  have h := sq_sqrt (show (0 : ℝ) ≤ 5 by norm_num)
  have hr : 0 < r := by have := sqrt_nonneg (5 : ℝ); simp only [r]; positivity
  have h2 : r ^ 2 - 3 / 2 * m * r + m ^ 2 / 4 = 0 := by simp only [r]; linear_combination m ^ 2 / 16 * h
  field_simp
  linear_combination 4 * h2

end GRKitChecks.Falling
