/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.KerrRays

/-!
# One leg of a light ray between two radii (`grkit-schwarzschild`, `sweep_leg`)

The azimuth between two radii is not the difference of two sweeps from the periapsis when the leg is short and far out: the two
agree to all their digits. The code takes one Carlson integral between the two ends instead, DLMF 19.29.4 for a cubic under the
root:

    ∫₀^d du/√(s₁ s₂ s₃) = 2 R_F(U₁₂², U₁₃², U₂₃²),   U_ij = (√(s_i s_j) √c_k + √(c_i c_j) √s_k)/d,

`s_i(u) = c_i + b_i u`, `c_i` its value at the outer end and `s_i` in `U_ij` that at the inner one.

**Why.** With `r = 1/u` each factor becomes `c_i (r − r_i)/r`, and the half-line `r > 1/d` is that of `mino_four`, with 0 as the fourth
root. `rf_leg` is the integral, `sweep_leg` the azimuth of a ray with its three roots.
-/

namespace GRKitChecks.Legs

open Real Set MeasureTheory Carlson KerrRays

/-- `r = 1/u − 1/d` -/
lemma reciprocal {d : ℝ} (hd : 0 < d) : Down (fun u => 1 / u - 1 / d) (fun u => 1 / u ^ 2) 0 d where
  lt := hd
  cont := (ContinuousOn.div continuousOn_const continuousOn_id fun u (hu : u ∈ Ioc 0 d) => (ne_of_gt hu.1)).sub continuousOn_const
  stop := sub_self _
  deriv u hu := by
    have : u ≠ 0 := ne_of_gt hu.1
    refine (((hasDerivAt_const u (1 : ℝ)).div (hasDerivAt_id' u) this).sub_const (1 / d)).congr_deriv ?_
    field_simp; ring
  pos u hu := by have := hu.1; positivity
  unbounded z := by
    refine ⟨1 / (|z| + 1 / d), ⟨by positivity, ?_⟩, ?_⟩
    · rw [div_le_iff₀ (by positivity)]; have := abs_nonneg z
      have e : d * (|z| + 1 / d) = d * |z| + 1 := by field_simp
      rw [e]; nlinarith [mul_nonneg hd.le this]
    · rw [one_div_one_div]; have := le_abs_self z; linarith

/-- One factor's root in the new variable, `√(1/d + b/c) = √(c + b d)/(√c √d)` -/
lemma factor {b c d : ℝ} (hc : 0 < c) (hd : 0 < d) (h : 0 ≤ c + b * d) :
    √(1 / d - -(b / c)) = √(c + b * d) / (√c * √d) := by
  rw [show 1 / d - -(b / c) = (c + b * d) / (c * d) by field_simp; ring, sqrt_div h, sqrt_mul hc.le]

variable {b₁ b₂ b₃ c₁ c₂ c₃ d : ℝ}

/-- **The integral between two ordinary points.** The inner end may be a root, where a ray turns. -/
theorem rf_leg (hd : 0 < d) (h1 : 0 < c₁) (h2 : 0 < c₂) (h3 : 0 < c₃)
    (k1 : 0 ≤ c₁ + b₁ * d) (k2 : 0 ≤ c₂ + b₂ * d) (k3 : 0 ≤ c₃ + b₃ * d) :
    ∫ u in Ioo 0 d, 1 / √((c₁ + b₁ * u) * (c₂ + b₂ * u) * (c₃ + b₃ * u)) =
      2 * RF (((√(c₁ + b₁ * d) * √(c₂ + b₂ * d) * √c₃ + √c₁ * √c₂ * √(c₃ + b₃ * d)) / d) ^ 2)
        (((√(c₁ + b₁ * d) * √(c₃ + b₃ * d) * √c₂ + √c₁ * √c₃ * √(c₂ + b₂ * d)) / d) ^ 2)
        (((√(c₂ + b₂ * d) * √(c₃ + b₃ * d) * √c₁ + √c₂ * √c₃ * √(c₁ + b₁ * d)) / d) ^ 2) := by
  have root : ∀ {b c : ℝ}, 0 < c → 0 ≤ c + b * d → -(b / c) ≤ 1 / d := fun {b c} hc h => by
    have : 1 / d - -(b / c) = (c + b * d) / (c * d) := by field_simp; ring
    have h' : 0 ≤ (c + b * d) / (c * d) := by positivity
    linarith
  have hC : 0 < c₁ * c₂ * c₃ := by positivity
  have hsC : 0 < √(c₁ * c₂ * c₃) := sqrt_pos.mpr hC
  have key := mino_four (r₄ := 0) (root h1 k1) (root h2 k2) (root h3 k3) (by positivity)
  simp only [factor h1 hd k1, factor h2 hd k2, factor h3 hd k3, sub_zero, sqrt_div zero_le_one, sqrt_one] at key
  -- scale the three arguments by `c₁ c₂ c₃`
  have p1 := sqrt_pos.mpr h1; have p2 := sqrt_pos.mpr h2; have p3 := sqrt_pos.mpr h3; have pd := sqrt_pos.mpr hd
  have q1 := sq_sqrt h1.le; have q2 := sq_sqrt h2.le; have q3 := sq_sqrt h3.le; have qd := sq_sqrt hd.le
  have hs := rf_scale hC ((√(c₁ + b₁ * d) / (√c₁ * √d) * (√(c₂ + b₂ * d) / (√c₂ * √d)) + √(c₃ + b₃ * d) / (√c₃ * √d) * (1 / √d)) ^ 2)
    ((√(c₁ + b₁ * d) / (√c₁ * √d) * (√(c₃ + b₃ * d) / (√c₃ * √d)) + √(c₂ + b₂ * d) / (√c₂ * √d) * (1 / √d)) ^ 2)
    ((√(c₁ + b₁ * d) / (√c₁ * √d) * (1 / √d) + √(c₂ + b₂ * d) / (√c₂ * √d) * (√(c₃ + b₃ * d) / (√c₃ * √d))) ^ 2)
  have a1 : c₁ * c₂ * c₃ * (√(c₁ + b₁ * d) / (√c₁ * √d) * (√(c₂ + b₂ * d) / (√c₂ * √d)) + √(c₃ + b₃ * d) / (√c₃ * √d) * (1 / √d)) ^ 2 =
      ((√(c₁ + b₁ * d) * √(c₂ + b₂ * d) * √c₃ + √c₁ * √c₂ * √(c₃ + b₃ * d)) / d) ^ 2 := by
    generalize √(c₁ + b₁ * d) = x; generalize √(c₂ + b₂ * d) = y; generalize √(c₃ + b₃ * d) = z
    rw [← q1, ← q2, ← q3, ← qd]
    simp only [sqrt_sq p1.le, sqrt_sq p2.le, sqrt_sq p3.le, sqrt_sq pd.le]
    field_simp
  have a2 : c₁ * c₂ * c₃ * (√(c₁ + b₁ * d) / (√c₁ * √d) * (√(c₃ + b₃ * d) / (√c₃ * √d)) + √(c₂ + b₂ * d) / (√c₂ * √d) * (1 / √d)) ^ 2 =
      ((√(c₁ + b₁ * d) * √(c₃ + b₃ * d) * √c₂ + √c₁ * √c₃ * √(c₂ + b₂ * d)) / d) ^ 2 := by
    generalize √(c₁ + b₁ * d) = x; generalize √(c₂ + b₂ * d) = y; generalize √(c₃ + b₃ * d) = z
    rw [← q1, ← q2, ← q3, ← qd]
    simp only [sqrt_sq p1.le, sqrt_sq p2.le, sqrt_sq p3.le, sqrt_sq pd.le]
    field_simp
  have a3 : c₁ * c₂ * c₃ * (√(c₁ + b₁ * d) / (√c₁ * √d) * (1 / √d) + √(c₂ + b₂ * d) / (√c₂ * √d) * (√(c₃ + b₃ * d) / (√c₃ * √d))) ^ 2 =
      ((√(c₂ + b₂ * d) * √(c₃ + b₃ * d) * √c₁ + √c₂ * √c₃ * √(c₁ + b₁ * d)) / d) ^ 2 := by
    generalize √(c₁ + b₁ * d) = x; generalize √(c₂ + b₂ * d) = y; generalize √(c₃ + b₃ * d) = z
    rw [← q1, ← q2, ← q3, ← qd]
    simp only [sqrt_sq p1.le, sqrt_sq p2.le, sqrt_sq p3.le, sqrt_sq pd.le]
    field_simp; ring
  rw [a1, a2, a3] at hs
  rw [hs, mul_div_assoc', ← key, eq_div_iff hsC.ne', ← integral_mul_const]
  -- and change the variable
  have shift : Onto (fun t => t + 1 / d) (fun _ => 1) 0 (1 / d) :=
    ⟨by fun_prop, zero_add _, fun t _ => (hasDerivAt_id' t).add_const _, fun _ _ => one_pos,
      fun y => ⟨max 0 y, le_max_left _ _, by have := le_max_right 0 y; have : 0 < 1 / d := by positivity
                                             linarith⟩⟩
  rw [shift.integral, (reciprocal hd).integral]
  refine setIntegral_congr_fun measurableSet_Ioo fun u hu => ?_
  have h0 : 0 < u := hu.1
  have pos : ∀ {b c : ℝ}, 0 < c → 0 ≤ c + b * d → 0 < c + b * u := fun {b c} hc h => by
    have := hu.2
    rcases le_or_gt 0 b with hb | hb
    · positivity
    · nlinarith
  have s1 := pos h1 k1; have s2 := pos h2 k2; have s3 := pos h3 k3
  have e : (1 / u - 1 / d + 1 / d - -(b₁ / c₁)) * (1 / u - 1 / d + 1 / d - -(b₂ / c₂)) * (1 / u - 1 / d + 1 / d - -(b₃ / c₃)) *
      (1 / u - 1 / d + 1 / d) = (c₁ + b₁ * u) * (c₂ + b₂ * u) * (c₃ + b₃ * u) / (c₁ * c₂ * c₃) / (u ^ 2) ^ 2 := by
    field_simp; ring
  rw [e, sqrt_div (by positivity), sqrt_sq (by positivity), sqrt_div (by positivity)]
  have : 0 < √((c₁ + b₁ * u) * (c₂ + b₂ * u) * (c₃ + b₃ * u)) := sqrt_pos.mpr (by positivity)
  field_simp

/-- **`sweep_leg`.** `P(u) = 2mu³ − u² + 1/b² = (u − u₁)(u₂ − u)(c + 2m(u₂ − u))`, `c = 2m(u₃ − u₂)`, from `u₀` at the outer end (0 at
infinity) to `v ≤ u₂` at the inner one: the ray's azimuth `∫ du/√P` is the closed form of the code. -/
theorem sweep_leg {m c u₁ u₂ u₀ v : ℝ} {P : ℝ → ℝ} (hP : ∀ u, P u = (u - u₁) * (u₂ - u) * (c + 2 * m * (u₂ - u)))
    (hm : 0 ≤ m) (hc : 0 < c) (h1 : u₁ < u₀) (h0 : u₀ < v) (h2 : v ≤ u₂) :
    let s₁ := fun u => √(u - u₁)
    let s₂ := fun u => √(u₂ - u)
    let s₃ := fun u => √(c + 2 * m * (u₂ - u))
    ∫ u in Ioo u₀ v, 1 / √(P u) =
      2 * RF (((s₁ v * s₂ v * s₃ u₀ + s₁ u₀ * s₂ u₀ * s₃ v) / (v - u₀)) ^ 2)
        (((s₁ v * s₃ v * s₂ u₀ + s₁ u₀ * s₃ u₀ * s₂ v) / (v - u₀)) ^ 2)
        (((s₂ v * s₃ v * s₁ u₀ + s₂ u₀ * s₃ u₀ * s₁ v) / (v - u₀)) ^ 2) := by
  intro s₁ s₂ s₃
  have hd : 0 < v - u₀ := by linarith
  have key := rf_leg (b₁ := 1) (b₂ := -1) (b₃ := -(2 * m)) (c₁ := u₀ - u₁) (c₂ := u₂ - u₀) (c₃ := c + 2 * m * (u₂ - u₀)) hd
    (by linarith) (by linarith) (by have : 0 ≤ u₂ - u₀ := by linarith
                                    positivity) (by linarith) (by linarith)
    (by have : 0 ≤ 2 * m * (u₂ - v) := by have : 0 ≤ u₂ - v := by linarith
                                          positivity
        linarith)
  rw [show u₀ - u₁ + 1 * (v - u₀) = v - u₁ by ring, show u₂ - u₀ + -1 * (v - u₀) = u₂ - v by ring,
    show c + 2 * m * (u₂ - u₀) + -(2 * m) * (v - u₀) = c + 2 * m * (u₂ - v) by ring] at key
  rw [← key, ← integral_Ioc_eq_integral_Ioo, ← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le h0.le,
    ← intervalIntegral.integral_of_le hd.le]
  have := intervalIntegral.integral_comp_add_left (a := 0) (b := v - u₀) (fun u => 1 / √(P u)) u₀
  rw [add_zero, add_sub_cancel] at this
  rw [← this]
  refine intervalIntegral.integral_congr fun u _ => ?_
  simp only [hP]
  congr 2; ring

end GRKitChecks.Legs
