/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.Analysis.SpecialFunctions.Arsinh
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Artanh
import Mathlib.Tactic.LinearCombination

/-!
# Static spacetimes, and SRKit's gravity patch as GRKit writes it

`grkit-metric/spherical.rs`, `circular.rs`, `grkit-schwarzschild`, `grkit-match`.

`grkit-match` compares general relativity with SRKit's patch, flat space with a refractive index `1 + 2m/ρ`. The
patch is a gravity patch to special relativity, not general relativity, and the theorems on it are about its own
rays only.
-/

namespace GRKitChecks.Statics

open Real

/-! ### Circular orbits of `ds² = −A dt² + dr²/A + r² dΩ²` -/

/-- A circular orbit sits where `A (1 + L²/r²)` is stationary: `L² = r³ A'/(2A − r A')`. -/
theorem circular_L2 {A A' L2 r : ℝ} (hr : r ≠ 0) (h : 2 * A - r * A' ≠ 0) :
    A' * (1 + L2 / r ^ 2) - 2 * A * L2 / r ^ 3 = 0 ↔ L2 = r ^ 3 * A' / (2 * A - r * A') := by
  rw [eq_div_iff h]
  constructor
  · intro h1; field_simp at h1; linear_combination -h1
  · intro h1; field_simp; linear_combination -h1

/-- Light circles where `r²/A` is stationary: `2A = r A'`. -/
theorem photon_condition {A A' r : ℝ} (hr : r ≠ 0) (hA : A ≠ 0) :
    (2 * r * A - r ^ 2 * A') / A ^ 2 = 0 ↔ 2 * A - r * A' = 0 := by
  rw [div_eq_zero_iff, or_iff_left (pow_ne_zero 2 hA), show 2 * r * A - r ^ 2 * A' = r * (2 * A - r * A') by ring,
    mul_eq_zero, or_iff_right hr]

section RN
variable {M Q r : ℝ}

lemma rn_deriv (hr : r ≠ 0) :
    HasDerivAt (fun r => 1 - 2 * M / r + Q ^ 2 / r ^ 2) (2 * M / r ^ 2 - 2 * Q ^ 2 / r ^ 3) r := by
  refine ((((hasDerivAt_const r (2 * M)).div (hasDerivAt_id' r) hr).const_sub 1).add
    ((hasDerivAt_const r (Q ^ 2)).div (hasDerivAt_pow 2 r) (pow_ne_zero 2 hr))).congr_deriv ?_
  push_cast; field_simp; ring

/-- Reissner–Nordström `photon_sphere`: `2A − rA' = 0` is `r² − 3Mr + 2Q² = 0`, solved by
`(3M + √(9M² − 8Q²))/2`. -/
theorem rn_photon (hr : r ≠ 0) :
    (2 * (1 - 2 * M / r + Q ^ 2 / r ^ 2) - r * (2 * M / r ^ 2 - 2 * Q ^ 2 / r ^ 3)) * r ^ 2 =
      2 * (r ^ 2 - 3 * M * r + 2 * Q ^ 2) ∧
    ∀ R, R ^ 2 = 9 * M * M - 8 * Q * Q →
      (1 / 2 * (3 * M + R)) ^ 2 - 3 * M * (1 / 2 * (3 * M + R)) + 2 * Q ^ 2 = 0 := by
  constructor
  · field_simp; ring
  · intro R hR; linear_combination (1 / 4) * hR

/-- Reissner–Nordström `horizons` -/
theorem rn_horizons {R : ℝ} (hR : R ^ 2 = M * M - Q * Q) (hp : M + R ≠ 0) (hr : r ≠ 0) :
    1 - 2 * M / r + Q ^ 2 / r ^ 2 = (r - (M + R)) * (r - Q * Q / (M + R)) / r ^ 2 := by
  have h : Q * Q / (M + R) = M - R := by rw [div_eq_iff hp]; linear_combination hR
  rw [h]; field_simp; linear_combination hR

/-- Reissner–Nordström `isco_residual`: `L²(r) = r²(Mr − Q²)/(r² − 3Mr + 2Q²)`, and its rate vanishes with
`Mr³ − 6M²r² + 9MQ²r − 4Q⁴`. -/
theorem rn_isco (hr : r ≠ 0) (hd : r ^ 2 - 3 * M * r + 2 * Q ^ 2 ≠ 0) :
    r ^ 3 * (2 * M / r ^ 2 - 2 * Q ^ 2 / r ^ 3) =
        r ^ 2 * (M * r - Q ^ 2) / (r ^ 2 - 3 * M * r + 2 * Q ^ 2) *
          (2 * (1 - 2 * M / r + Q ^ 2 / r ^ 2) - r * (2 * M / r ^ 2 - 2 * Q ^ 2 / r ^ 3)) ∧
      HasDerivAt (fun r => r ^ 2 * (M * r - Q ^ 2) / (r ^ 2 - 3 * M * r + 2 * Q ^ 2))
        (r * (M * r * r * r - 6 * M * M * r * r + 9 * M * (Q * Q) * r - 4 * (Q * Q) * (Q * Q)) /
          (r ^ 2 - 3 * M * r + 2 * Q ^ 2) ^ 2) r := by
  constructor
  · have e : 2 * (1 - 2 * M / r + Q ^ 2 / r ^ 2) - r * (2 * M / r ^ 2 - 2 * Q ^ 2 / r ^ 3) =
        2 * (r ^ 2 - 3 * M * r + 2 * Q ^ 2) / r ^ 2 := by field_simp; ring
    rw [e]; generalize r ^ 2 - 3 * M * r + 2 * Q ^ 2 = d at *; field_simp
  · have h1 : HasDerivAt (fun r => r ^ 2 * (M * r - Q ^ 2)) (3 * M * r ^ 2 - 2 * Q ^ 2 * r) r :=
      ((hasDerivAt_pow 2 r).mul (((hasDerivAt_id' r).const_mul M).sub_const (Q ^ 2))).congr_deriv
        (by push_cast; ring)
    have h2 : HasDerivAt (fun r => r ^ 2 - 3 * M * r + 2 * Q ^ 2) (2 * r - 3 * M) r :=
      (((hasDerivAt_pow 2 r).sub ((hasDerivAt_id' r).const_mul (3 * M))).add_const _).congr_deriv
        (by push_cast; ring)
    refine (h1.div h2 hd).congr_deriv ?_
    congr 1; ring

end RN

section Kottler
variable {M l r : ℝ}

/-- Kottler `photon_sphere`: `r = 3M` for any `Λ`. -/
theorem kottler_photon (hr : r ≠ 0) :
    (2 * (1 - 2 * M / r - l / 3 * r ^ 2) - r * (2 * M / r ^ 2 - 2 * l * r / 3)) * r = 2 * (r - 3 * M) := by
  field_simp; ring

/-- `static_radius`: `A' = 0` at `r³ = 3M/Λ`. -/
theorem kottler_static (hr : r ≠ 0) (hl : l ≠ 0) :
    2 * M / r ^ 2 - 2 * l * r / 3 = 0 ↔ r ^ 3 = 3 * M / l := by
  rw [eq_div_iff hl]
  constructor
  · intro h; field_simp at h; linear_combination (-1 / 2) * h
  · intro h; field_simp; linear_combination (-2) * h

/-- Kottler `horizons`: both trigonometric values are roots of `Λr³ − 3r + 6M`, which is `−3r A(r)`, and the Newton
step that polishes them leaves a root where it is. -/
theorem kottler_horizons {s : ℝ} (hs : 0 < s) (h1 : 3 * M * s ≤ 1) (h2 : -1 ≤ 3 * M * s) (k : ℤ) :
    let r := 2 / s * cos (arccos (-(3 * M * s)) / 3 - k * (2 * π / 3))
    s ^ 2 * r ^ 3 - 3 * r + 6 * M = 0 := by
  intro r
  set y := arccos (-(3 * M * s)) / 3 - k * (2 * π / 3) with hy
  have h3 : cos (3 * y) = -(3 * M * s) := by
    rw [show 3 * y = arccos (-(3 * M * s)) - k * (2 * π) by simp only [hy]; ring, cos_sub_int_mul_two_pi,
      cos_arccos (by linarith) (by linarith)]
  rw [cos_three_mul] at h3
  simp only [r]; rw [← hy]; clear_value y; field_simp; linear_combination 2 * h3

theorem kottler_lapse (hr : r ≠ 0) :
    -3 * r * (1 - 2 * M / r - l / 3 * r ^ 2) = l * r * r * r - 3 * r + 6 * M := by field_simp; ring

/-- Kottler `isco_residual`: `L² = r²(M − Λr³/3)/(r − 3M)`, and its rate vanishes with the residual. -/
theorem kottler_isco (hd : r - 3 * M ≠ 0) :
    HasDerivAt (fun r => r ^ 2 * (M - l * r ^ 3 / 3) / (r - 3 * M))
      (r * (M * (r - 6 * M) + 5 * l * M * r * r * r - 4 / 3 * l * r * r * r * r) / (r - 3 * M) ^ 2) r := by
  have h1 : HasDerivAt (fun r => r ^ 2 * (M - l * r ^ 3 / 3)) (2 * M * r - 5 * l * r ^ 4 / 3) r :=
    ((hasDerivAt_pow 2 r).mul ((((hasDerivAt_pow 3 r).const_mul l).div_const 3).const_sub M)).congr_deriv
      (by push_cast; ring)
  refine (h1.div ((hasDerivAt_id' r).sub_const (3 * M)) hd).congr_deriv ?_
  congr 1; ring

end Kottler

/-- Ellis wormhole `throat`: `C/A = l² + b₀²` is least at `l = 0`. -/
theorem ellis_throat (b l : ℝ) : b ^ 2 ≤ l ^ 2 + b ^ 2 ∧ (l ^ 2 + b ^ 2 = b ^ 2 ↔ l = 0) := by
  constructor
  · nlinarith [sq_nonneg l]
  · constructor
    · intro h; exact pow_eq_zero_iff (two_ne_zero) |>.mp (by linarith)
    · intro h; rw [h]; ring

/-! ### Schwarzschild -/

section Schw
variable {m r ρ : ℝ}

/-- `areal_radius`, `isotropic_index`: with `r = ρ(1 + m/2ρ)²` the lapse is `(1 − m/2ρ)/(1 + m/2ρ)`, space is
conformally flat, and light sees the index `(1 + m/2ρ)³/(1 − m/2ρ)`. -/
theorem isotropic (hρ : 0 < ρ) (hm : 0 ≤ m) (h : m / 2 < ρ) :
    let k := 1 + m / (2 * ρ)
    let j := 1 - m / (2 * ρ)
    let r := ρ * k ^ 2
    1 - 2 * m / r = (j / k) ^ 2 ∧
      HasDerivAt (fun ρ => ρ * (1 + m / (2 * ρ)) ^ 2) (k * j) ρ ∧
      (k * j) ^ 2 / (1 - 2 * m / r) = k ^ 4 ∧ k ^ 2 / (j / k) = k ^ 3 / j := by
  intro k j r
  have hk : 0 < k := by simp only [k]; positivity
  have hj : 0 < j := by simp only [j]; rw [sub_pos, div_lt_one (by positivity)]; linarith
  have h1 : 1 - 2 * m / r = (j / k) ^ 2 := by simp only [r, k, j]; field_simp; ring
  refine ⟨h1, ?_, by rw [h1]; field_simp, by field_simp⟩
  have h2 : HasDerivAt (fun ρ => 1 + m / (2 * ρ)) (-(m / (2 * ρ ^ 2))) ρ :=
    (((hasDerivAt_const ρ m).div ((hasDerivAt_id' ρ).const_mul 2) (by positivity)).const_add 1).congr_deriv
      (by field_simp; ring)
  refine ((hasDerivAt_id' ρ).mul (h2.fun_pow 2)).congr_deriv ?_
  push_cast; simp only [k, j]; field_simp; ring

/-- `impact_parameter`: the local angle's `b = r sin ψ/√(1 − 2m/r)` is the isotropic `n ρ sin ψ`. -/
theorem impact_isotropic {k j : ℝ} (hk : 0 < k) (hj : 0 < j) (ρ s : ℝ) :
    ρ * k ^ 2 * s / √((j / k) ^ 2) = k ^ 3 / j * ρ * s := by
  rw [sqrt_sq (by positivity)]; field_simp

/-- `isotropic_radius`: `ρ = (r − m + √(r(r − 2m)))/2` inverts it. -/
theorem isotropic_inverse {T : ℝ} (hT : T ^ 2 = r * (r - 2 * m)) (hρ : (r - m + T) / 2 ≠ 0) :
    let ρ := (r - m + T) / 2
    ρ * (1 + m / (2 * ρ)) ^ 2 = r := by
  intro ρ
  have h : ρ ≠ 0 := hρ
  have e : ρ * (1 + m / (2 * ρ)) ^ 2 - r = (ρ ^ 2 - (r - m) * ρ + m ^ 2 / 4) / ρ := by field_simp; ring
  have : ρ ^ 2 - (r - m) * ρ + m ^ 2 / 4 = 0 := by simp only [ρ]; linear_combination (1 / 4) * hT
  rw [this, zero_div] at e; linarith

end Schw

/-! ### SRKit's patch: flat space with index `1 + 2m/ρ` (`grkit-match`) -/

section Patch
variable {m b : ℝ}

/-- `turning_radius`, `impact_parameter`, `capture_impact_parameter`: `(ρ + 2m) sin ψ = b` is kept along a ray, so it
turns at `ρ = b − 2m`, and meets a body of radius `R` exactly when `b < R + 2m` (or `= `, grazing). -/
theorem patch_turning {ρ : ℝ} (hρ : 0 < ρ + 2 * m) (hb : 0 ≤ b) :
    (∃ s, 0 ≤ s ∧ s ≤ 1 ∧ (ρ + 2 * m) * s = b) ↔ b - 2 * m ≤ ρ := by
  constructor
  · rintro ⟨s, _, h1, h2⟩; nlinarith
  · intro h
    exact ⟨b / (ρ + 2 * m), by positivity, by rw [div_le_one hρ]; linarith, by field_simp⟩

/-- `sweep_from_turning`: in `x = 1/ρ` the closed form has the ray's slope `−b/√Q`, `Q = 1 + 4mx − (b² − 4m²)x²`. -/
theorem patch_sweep {x : ℝ} (hm : 0 ≤ m) (hb : 2 * m < b) (hx0 : 0 ≤ x) (hx : x * (b - 2 * m) < 1) :
    let ra := √((b - 2 * m) * (b + 2 * m))
    let S := fun x => (b + 2 * m) * (1 - (b - 2 * m) * x) / (2 * b)
    HasDerivAt (fun x => 2 * b / ra * arcsin √(S x)) (-(b / √(1 + 4 * m * x + (4 * m * m - b * b) * x * x))) x := by
  intro ra S
  have hb0 : 0 < b := by linarith
  have ha : 0 < (b - 2 * m) * (b + 2 * m) := mul_pos (by linarith) (by linarith)
  have hra : 0 < ra := sqrt_pos.mpr ha
  have hra2 : ra ^ 2 = (b - 2 * m) * (b + 2 * m) := sq_sqrt ha.le
  have hS0 : 0 < S x := div_pos (mul_pos (by linarith) (by linarith)) (by linarith)
  have h1S : 1 - S x = (b - 2 * m) * (1 + (b + 2 * m) * x) / (2 * b) := by simp only [S]; field_simp; ring
  have hS1 : 0 < 1 - S x := by
    rw [h1S]; exact div_pos (mul_pos (by linarith) (by have := mul_nonneg (show 0 ≤ b + 2 * m by linarith) hx0; linarith)) (by linarith)
  have hQ : 1 + 4 * m * x + (4 * m * m - b * b) * x * x = (2 * b / ra) ^ 2 * (S x * (1 - S x)) := by
    have a1 : b - 2 * m ≠ 0 := by linarith
    have a2 : b + 2 * m ≠ 0 := by linarith
    rw [h1S, div_pow, hra2]; simp only [S]
    have a3 : (2 * b) ^ 2 / ((b - 2 * m) * (b + 2 * m)) * ((b + 2 * m) * (1 - (b - 2 * m) * x) / (2 * b) *
        ((b - 2 * m) * (1 + (b + 2 * m) * x) / (2 * b))) = (1 - (b - 2 * m) * x) * (1 + (b + 2 * m) * x) := by
      generalize b - 2 * m = p at *; generalize b + 2 * m = q at *; field_simp
    rw [a3]; ring
  have hsqQ : √(1 + 4 * m * x + (4 * m * m - b * b) * x * x) = 2 * b / ra * (√(S x) * √(1 - S x)) := by
    rw [hQ, sqrt_mul (sq_nonneg _), sqrt_sq (by positivity), sqrt_mul hS0.le]
  have hdS : HasDerivAt S (-(ra ^ 2 / (2 * b))) x := by
    refine ((((((hasDerivAt_id' x).const_mul (b - 2 * m)).const_sub 1).const_mul (b + 2 * m)).div_const
      (2 * b))).congr_deriv ?_
    rw [hra2]; ring
  have hs0 : 0 < √(S x) := sqrt_pos.mpr hS0
  have hs1 : 0 < √(1 - S x) := sqrt_pos.mpr hS1
  have hsq : √(S x) ^ 2 = S x := sq_sqrt hS0.le
  have hlt : √(S x) < 1 := by rw [sqrt_lt' one_pos]; linarith
  have h := ((hasDerivAt_arcsin (by linarith : √(S x) ≠ -1) hlt.ne).comp x (hdS.sqrt hS0.ne')).const_mul (2 * b / ra)
  refine h.congr_deriv ?_
  rw [hsqQ, hsq]; field_simp

/-- `time_from_turning`: with `X = ρ + 2m` and `W = √(X² − b²)`, the closed form's rate is the optical path
`X²/((X − 2m) W)`, given the sweep's rate `b/(ρ W)`. -/
theorem patch_time {ρ : ℝ} {φ : ℝ → ℝ} (hρ : 0 < ρ) (hb : 0 < b) (hX : b < ρ + 2 * m)
    (hφ : HasDerivAt φ (b / (ρ * √((ρ + 2 * m) ^ 2 - b ^ 2))) ρ) :
    HasDerivAt (fun ρ => √((ρ + 2 * m) ^ 2 - b ^ 2) + 2 * m * arsinh (√((ρ + 2 * m) ^ 2 - b ^ 2) / b) +
      4 * m * m / b * φ ρ) ((ρ + 2 * m) ^ 2 / (ρ * √((ρ + 2 * m) ^ 2 - b ^ 2))) ρ := by
  have hW2 : 0 < (ρ + 2 * m) ^ 2 - b ^ 2 := by nlinarith
  have hW := sqrt_pos.mpr hW2
  have hWsq := sq_sqrt hW2.le
  have h1 : HasDerivAt (fun ρ => √((ρ + 2 * m) ^ 2 - b ^ 2)) ((ρ + 2 * m) / √((ρ + 2 * m) ^ 2 - b ^ 2)) ρ := by
    have := ((((hasDerivAt_id' ρ).add_const (2 * m)).fun_pow 2).sub_const (b ^ 2)).sqrt hW2.ne'
    refine this.congr_deriv ?_
    push_cast; field_simp
  have h2 : HasDerivAt (fun ρ => arsinh (√((ρ + 2 * m) ^ 2 - b ^ 2) / b)) (1 / √((ρ + 2 * m) ^ 2 - b ^ 2)) ρ := by
    refine (h1.div_const b).arsinh.congr_deriv ?_
    have : √(1 + (√((ρ + 2 * m) ^ 2 - b ^ 2) / b) ^ 2) = (ρ + 2 * m) / b := by
      rw [div_pow, hWsq, show 1 + ((ρ + 2 * m) ^ 2 - b ^ 2) / b ^ 2 = ((ρ + 2 * m) / b) ^ 2 by field_simp; ring]
      exact sqrt_sq (by have : 0 < ρ + 2 * m := by linarith
                        positivity)
    rw [this]
    have : 0 < ρ + 2 * m := by linarith
    simp only [smul_eq_mul]; field_simp
  refine ((h1.add (h2.const_mul (2 * m))).add (hφ.const_mul (4 * m * m / b))).congr_deriv ?_
  field_simp; ring

/-- The two half-angle forms of the arcsine. -/
lemma arcsin_half {y : ℝ} (h0 : -1 ≤ y) (h1 : y ≤ 1) : 2 * arcsin √((1 + y) / 2) = π / 2 + arcsin y := by
  set t := arcsin √((1 + y) / 2) with ht
  have hs : sin t = √((1 + y) / 2) :=
    sin_arcsin (by have := sqrt_nonneg ((1 + y) / 2); linarith) (sqrt_le_one.mpr (by linarith))
  have ht0 : 0 ≤ t := arcsin_nonneg.mpr (sqrt_nonneg _)
  have ht1 : t ≤ π / 2 := arcsin_le_pi_div_two _
  have : arcsin y = 2 * t - π / 2 := by
    apply arcsin_eq_of_sin_eq
    · rw [sin_sub_pi_div_two, cos_two_mul, cos_sq', hs, sq_sqrt (by linarith)]; ring
    · constructor <;> linarith
  rw [this]; ring

/-- `deflection`: twice the sweep to infinity, less `π`, in the form without cancellation. -/
theorem patch_deflection (hm : 0 ≤ m) (hb : 2 * m < b) :
    let ra := √((b - 2 * m) * (b + 2 * m))
    2 * (2 * b / ra * arcsin √((b + 2 * m) / (2 * b))) - π =
      π * 4 * m * m / (ra * (b + ra)) + 2 * b / ra * arcsin (2 * m / b) := by
  intro ra
  have hb0 : 0 < b := by linarith
  have ha : 0 < (b - 2 * m) * (b + 2 * m) := mul_pos (by linarith) (by linarith)
  have hra : 0 < ra := sqrt_pos.mpr ha
  have hra2 : ra ^ 2 = (b - 2 * m) * (b + 2 * m) := sq_sqrt ha.le
  have h := arcsin_half (y := 2 * m / b) (by have : 0 ≤ 2 * m / b := by positivity
                                             linarith) (by rw [div_le_one hb0]; exact hb.le)
  rw [show (1 + 2 * m / b) / 2 = (b + 2 * m) / (2 * b) by field_simp] at h
  rw [show 2 * (2 * b / ra * arcsin √((b + 2 * m) / (2 * b))) =
    2 * b / ra * (2 * arcsin √((b + 2 * m) / (2 * b))) by ring, h]
  have h2 : b + ra ≠ 0 := by positivity
  field_simp
  linear_combination (-π) * hra2

/-- `born_bend`: `(2m/d) cot(θ/2)` is `(2m/b)(1 + s/d)` for the straight line with `b = d sin θ`, `s = d cos θ`. -/
theorem born_bend {d θ : ℝ} (hd : d ≠ 0) (hs : sin θ ≠ 0) :
    2 * m / (d * tan (1 / 2 * θ)) = 2 * m / (d * sin θ) * (1 + d * cos θ / d) := by
  have e1 : sin θ = 2 * sin (1 / 2 * θ) * cos (1 / 2 * θ) := by rw [← sin_two_mul]; ring_nf
  have e2 : cos θ = 2 * cos (1 / 2 * θ) ^ 2 - 1 := by rw [← cos_two_mul]; ring_nf
  have h1 : sin (1 / 2 * θ) ≠ 0 := fun h => hs (by rw [e1, h]; ring)
  have h2 : cos (1 / 2 * θ) ≠ 0 := fun h => hs (by rw [e1, h]; ring)
  rw [e1, e2, tan_eq_sin_div_cos]; generalize 1 / 2 * θ = y at *; field_simp; ring

end Patch

end GRKitChecks.Statics
