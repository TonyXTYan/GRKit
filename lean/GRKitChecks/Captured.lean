/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Images
import GRKitChecks.Legs
import Mathlib.Analysis.SpecialFunctions.Arsinh

/-!
# The leg of a captured ray (`grkit-schwarzschild`, `captured_leg`)

For `b ≤ b_c` the azimuth between two radii is integrated in `s`, `1/r − 1/3m = w sinh s`, where the photon sphere's peak is flat. The
integral runs over the distance from the leg's outer end, whose length `asinh_gap` finds from `radii_gap`, with nothing subtracted: a
short leg keeps its digits. `captured_leg`: what is integrated is the azimuth `∫ du/√P`.
-/

namespace GRKitChecks.Captured

open Real MeasureTheory Images

variable {m b : ℝ}

/-- `reciprocal_gap`, and the ends' distances from the photon sphere, from the radii -/
theorem radii_gap {lo hi : ℝ} (hm : m ≠ 0) (h1 : lo ≠ 0) (h2 : hi ≠ 0) :
    (hi - lo) / hi / lo = 1 / lo - 1 / hi ∧ (3 * m - lo) / lo * (1 / (3 * m)) = 1 / lo - 1 / (3 * m) := by
  constructor <;> field_simp

/-- `asinh_gap`: `asinh y − asinh x` without the subtraction, in the form for ends on one side of 0 and in the other. -/
theorem asinh_gap (x y : ℝ) :
    arsinh (if 0 < x * y then (y - x) * (x + y) / (y * √(1 + x ^ 2) + x * √(1 + y ^ 2)) else y * √(1 + x ^ 2) - x * √(1 + y ^ 2)) =
      arsinh y - arsinh x := by
  have hx : 0 < √(1 + x ^ 2) := by positivity
  have hy : 0 < √(1 + y ^ 2) := by positivity
  have qx := sq_sqrt (by positivity : 0 ≤ 1 + x ^ 2)
  have qy := sq_sqrt (by positivity : 0 ≤ 1 + y ^ 2)
  have key : arsinh (y * √(1 + x ^ 2) - x * √(1 + y ^ 2)) = arsinh y - arsinh x := by
    rw [← arsinh_sinh (arsinh y - arsinh x), sinh_sub, sinh_arsinh, sinh_arsinh, cosh_arsinh, cosh_arsinh]
    congr 1; ring
  split_ifs with h
  · rw [← key]
    congr 1
    have : y * √(1 + x ^ 2) + x * √(1 + y ^ 2) ≠ 0 := by
      rcases pos_and_pos_or_neg_and_neg_of_mul_pos h with ⟨a, c⟩ | ⟨a, c⟩
      · positivity
      · have := mul_neg_of_neg_of_pos c hx; have := mul_neg_of_neg_of_pos a hy; linarith
    rw [div_eq_iff this]
    linear_combination x ^ 2 * qy - y ^ 2 * qx
  · exact key

/-- **`captured_leg` is the azimuth of the leg.** Over the distance `t` from the outer end in `s`, `d = w sinh s`, with any width `w > 0`
(the code's is `√(1/b² − 1/b_c²)`, which makes the integrand flat). -/
theorem captured_leg (hm : 0 < m) (hb : b ≠ 0) {bc w lo hi : ℝ} (hbc : bc ^ 2 = 27 * m ^ 2) (hw : 0 < w)
    (hP : ∀ u ∈ Set.uIcc (1 / hi) (1 / lo), 0 < 1 / b ^ 2 - u ^ 2 + 2 * m * u ^ 3) :
    let A := (bc - b) * (bc + b) / (b * bc) ^ 2
    let s₀ := arsinh ((1 / hi - 1 / (3 * m)) / w)
    let d := fun t => w * sinh (s₀ + t)
    ∫ t in (0)..(arsinh ((1 / lo - 1 / (3 * m)) / w) - s₀), w * cosh (s₀ + t) / √(A + 2 * m * d t * d t * (d t + 1 / (2 * m))) =
      ∫ u in (1 / hi)..(1 / lo), 1 / √(1 / b ^ 2 - u ^ 2 + 2 * m * u ^ 3) := by
  intro A s₀ d
  have hbc0 : bc ≠ 0 := by rintro rfl; have : 0 < 27 * m ^ 2 := by positivity
                           norm_num at hbc; exact hm.ne' hbc
  set f := fun t => 1 / (3 * m) + d t with hf
  have f0 : f 0 = 1 / hi := by simp only [hf, d, s₀, add_zero, sinh_arsinh]; field_simp; ring
  have f1 : f (arsinh ((1 / lo - 1 / (3 * m)) / w) - s₀) = 1 / lo := by
    simp only [hf, d, add_sub_cancel, sinh_arsinh]; field_simp; ring
  have df : ∀ t, HasDerivAt f (w * cosh (s₀ + t)) t := fun t => by
    exact ((((hasDerivAt_id' t).const_add s₀).sinh.const_mul w).const_add (1 / (3 * m))).congr_deriv (by ring)
  have mono : StrictMono f := strictMono_of_hasDerivAt_pos df fun t => by have := cosh_pos (s₀ + t); positivity
  have im : f '' Set.uIcc 0 (arsinh ((1 / lo - 1 / (3 * m)) / w) - s₀) ⊆ Set.uIcc (1 / hi) (1 / lo) := by
    have := mono.monotone.image_uIcc_subset (a := 0) (b := arsinh ((1 / lo - 1 / (3 * m)) / w) - s₀)
    rwa [f0, f1] at this
  have hg : ContinuousOn (fun u : ℝ => 1 / √(1 / b ^ 2 - u ^ 2 + 2 * m * u ^ 3)) (Set.uIcc (1 / hi) (1 / lo)) :=
    continuousOn_const.div (by fun_prop) fun u hu => (sqrt_pos.mpr (hP u hu)).ne'
  have key := intervalIntegral.integral_comp_mul_deriv' (a := 0) (b := arsinh ((1 / lo - 1 / (3 * m)) / w) - s₀) (f := f)
    (f' := fun t => w * cosh (s₀ + t)) (g := fun u => 1 / √(1 / b ^ 2 - u ^ 2 + 2 * m * u ^ 3)) (fun t _ => df t) (by fun_prop)
    (hg.mono im)
  rw [f0, f1] at key
  rw [← key]
  refine intervalIntegral.integral_congr fun t _ => ?_
  simp only [Function.comp, hf]
  rw [captured_P hm hb hbc hbc0]
  ring

end GRKitChecks.Captured
