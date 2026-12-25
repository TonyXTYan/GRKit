/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Arsinh
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.Tactic.LinearCombination

/-!
# Radial fall with charge (`grkit-bridges/radial.rs`)

`ṙ² = E² − A`, `A = 1 − 2M/r + Q²/r²`. With `k = E² − 1`, `S = √(M² + kQ²)`, `r = r₀ + x²`, `r₀ = Q²/(M + S)` the inner turn, and `c = 2S`,
`r² ṙ² = x² (c + k x²)`, so `dτ = 2 (r₀ + x²) dx/√(c + k x²)`. The code writes the integral as `2√(x²/c) (r₀ s + x² g)` with
`s = ∫₀¹ du/√(1 + zu²)`, `g = ∫₀¹ u² du/√(1 + zu²)`, `z = kx²/c`.
-/

namespace GRKitChecks.RadialFall

open Real

section Turn
variable {M Q k S r : ℝ}

/-- **`turning_radius`** is where `ṙ` vanishes, and above it `r² ṙ² = x² (c + k x²)` with `x² = r − r₀`. -/
theorem turning_radius (hS : S ^ 2 = M ^ 2 + k * Q ^ 2) (h : M + S ≠ 0) :
    let r₀ := Q ^ 2 / (M + S)
    k * r₀ ^ 2 + 2 * M * r₀ - Q ^ 2 = 0 ∧
      k * r ^ 2 + 2 * M * r - Q ^ 2 = (r - r₀) * (2 * S + k * (r - r₀)) := by
  intro r₀
  have h0 : r₀ * (M + S) = Q ^ 2 := div_mul_cancel₀ _ h
  -- `Q² (S − M) = k Q² r₀`, so either there is no charge or `k r₀ = S − M`
  have h1 : k * r₀ = S - M ∨ Q = 0 := by
    by_cases hQ : Q = 0
    · exact Or.inr hQ
    · refine Or.inl (mul_right_cancel₀ (pow_ne_zero 2 hQ) ?_)
      calc k * r₀ * Q ^ 2 = r₀ * (k * Q ^ 2) := by ring
        _ = r₀ * (M + S) * (S - M) := by linear_combination (-r₀) * hS
        _ = _ := by rw [h0]; ring
  rcases h1 with h1 | h1
  · constructor
    · linear_combination r₀ * h1 + h0
    · linear_combination (2 * r - r₀) * h1 + h0
  · have h2 : r₀ = 0 := by simp [r₀, h1]
    have h3 : (S - M) * (S + M) = 0 := by rw [h1] at hS; linear_combination hS
    have h4 : S = M := by
      rcases mul_eq_zero.mp h3 with h | h'
      · linarith
      · exact absurd (by linarith) h
    rw [h2, h1, h4]
    constructor <;> ring

/-- And that is `r² (E² − A)`. -/
theorem radicand {E : ℝ} (hr : r ≠ 0) :
    r ^ 2 * (E ^ 2 - (1 - 2 * M / r + Q ^ 2 / r ^ 2)) = (E ^ 2 - 1) * r ^ 2 + 2 * M * r - Q ^ 2 := by
  field_simp; ring

end Turn

section Time
variable {r₀ c x : ℝ}

/-- `proper_time` at `r = r₀ + x²`: `2√(x²/c) (r₀ s + x² g)`. -/
noncomputable def time (r₀ c x s g : ℝ) : ℝ := 2 * (x / √c) * (r₀ * s + x ^ 2 * g)

/-- `legs`, `g` out of `s`: `(√(1 + z) − s)/(2z)`. -/
noncomputable def second (z s : ℝ) : ℝ := (√(1 + z) - s) / (2 * z)

/-- **`proper_time` for a free body** (`E > 1`): its rate with `x` is `2 (r₀ + x²)/√(c + k x²)`, which is `(dr/dx)/|ṙ|`; with `w = √z` and
`s = arsinh w / w`. It vanishes at `x = 0`. -/
theorem free {q : ℝ} (hc : 0 < c) (hq : 0 < q) (hx : 0 < x) :
    HasDerivAt (fun x => time r₀ c x (arsinh (q * x / √c) / (q * x / √c)) (second ((q * x / √c) ^ 2) (arsinh (q * x / √c) / (q * x / √c))))
      (2 * (r₀ + x ^ 2) / √(c + q ^ 2 * x ^ 2)) x := by
  have hs : 0 < √c := sqrt_pos.mpr hc
  have hsc := sq_sqrt hc.le
  -- away from `x = 0` the time is `2 (r₀ − c/2q²)/q · arsinh w + x √(c + q²x²)/q²`
  have e : ∀ᶠ y in nhds x, 2 * (r₀ - c / (2 * q ^ 2)) / q * arsinh (q / √c * y) + y * √(c + q ^ 2 * y ^ 2) / q ^ 2 =
      time r₀ c y (arsinh (q * y / √c) / (q * y / √c)) (second ((q * y / √c) ^ 2) (arsinh (q * y / √c) / (q * y / √c))) := by
    filter_upwards [lt_mem_nhds hx] with y hy
    have h1 : √(1 + (q * y / √c) ^ 2) = √(c + q ^ 2 * y ^ 2) / √c := by
      rw [← sqrt_div' _ hc.le]; congr 1; rw [div_pow, hsc]; field_simp
    unfold time second
    rw [h1, show q / √c * y = q * y / √c by ring]
    generalize arsinh (q * y / √c) = L
    generalize √(c + q ^ 2 * y ^ 2) = R
    field_simp
    rw [show √c ^ 2 = c from hsc]
    ring
  refine HasDerivAt.congr_of_eventuallyEq ?_ (e.mono fun _ h => h.symm)
  have h0 : 0 < c + q ^ 2 * x ^ 2 := by positivity
  have hR := sq_sqrt h0.le
  have hRp := sqrt_pos.mpr h0
  have h1 : √(1 + (q / √c * x) ^ 2) = √(c + q ^ 2 * x ^ 2) / √c := by
    rw [← sqrt_div' _ hc.le]; congr 1; rw [mul_pow, div_pow, hsc]; field_simp
  have a := (((hasDerivAt_id' x).const_mul (q / √c)).arsinh).const_mul (2 * (r₀ - c / (2 * q ^ 2)) / q)
  have b := (((hasDerivAt_id' x).mul ((((hasDerivAt_pow 2 x).const_mul (q ^ 2)).const_add c).sqrt h0.ne')).div_const (q ^ 2))
  refine (a.add b).congr_deriv ?_
  rw [h1]
  push_cast [smul_eq_mul]
  generalize √(c + q ^ 2 * x ^ 2) = R at *
  field_simp
  linear_combination hR

/-- **`proper_time` for a bound body** (`E < 1`), up to its highest point `q²x² = c`: the same with `s = arcsin w / w`. -/
theorem bound {q : ℝ} (hc : 0 < c) (hq : 0 < q) (hx : 0 < x) (hb : q ^ 2 * x ^ 2 < c) :
    HasDerivAt (fun x => time r₀ c x (arcsin (q * x / √c) / (q * x / √c)) (second (-(q * x / √c) ^ 2) (arcsin (q * x / √c) / (q * x / √c))))
      (2 * (r₀ + x ^ 2) / √(c - q ^ 2 * x ^ 2)) x := by
  have hs : 0 < √c := sqrt_pos.mpr hc
  have hsc := sq_sqrt hc.le
  have e : ∀ᶠ y in nhds x, 2 * (r₀ + c / (2 * q ^ 2)) / q * arcsin (q / √c * y) - y * √(c - q ^ 2 * y ^ 2) / q ^ 2 =
      time r₀ c y (arcsin (q * y / √c) / (q * y / √c)) (second (-(q * y / √c) ^ 2) (arcsin (q * y / √c) / (q * y / √c))) := by
    filter_upwards [lt_mem_nhds hx] with y hy
    have h1 : √(1 + -(q * y / √c) ^ 2) = √(c - q ^ 2 * y ^ 2) / √c := by
      rw [← sqrt_div' _ hc.le]; congr 1; rw [div_pow, hsc]; field_simp; ring
    unfold time second
    rw [h1, show q / √c * y = q * y / √c by ring]
    generalize arcsin (q * y / √c) = L
    generalize √(c - q ^ 2 * y ^ 2) = R
    field_simp
    rw [show √c ^ 2 = c from hsc]
    ring
  refine HasDerivAt.congr_of_eventuallyEq ?_ (e.mono fun _ h => h.symm)
  have h0 : 0 < c - q ^ 2 * x ^ 2 := by linarith
  have hR := sq_sqrt h0.le
  have hRp := sqrt_pos.mpr h0
  have hw : (q / √c * x) ^ 2 < 1 := by
    rw [mul_pow, div_pow, hsc, div_mul_eq_mul_div, div_lt_one hc]; exact hb
  have hw' := abs_lt.mp ((sq_lt_one_iff_abs_lt_one _).mp hw)
  have h1 : √(1 - (q / √c * x) ^ 2) = √(c - q ^ 2 * x ^ 2) / √c := by
    rw [← sqrt_div' _ hc.le]; congr 1; rw [mul_pow, div_pow, hsc]; field_simp
  have a := ((hasDerivAt_arcsin hw'.1.ne' hw'.2.ne).comp x ((hasDerivAt_id' x).const_mul (q / √c))).const_mul
    (2 * (r₀ + c / (2 * q ^ 2)) / q)
  have b := (((hasDerivAt_id' x).mul ((((hasDerivAt_pow 2 x).const_mul (q ^ 2)).const_sub c).sqrt h0.ne')).div_const (q ^ 2))
  refine (a.sub b).congr_deriv ?_
  rw [h1]
  push_cast
  generalize √(c - q ^ 2 * x ^ 2) = R at *
  field_simp
  linear_combination (-1 : ℝ) * hR

/-- The series for `g` near `z = 0`: its terms obey the ratio of `C(−½, n)`, `cₙ₊₁/cₙ = −z(2n + 1)/(2n + 2)`. -/
theorem second_ratio (n : ℕ) : (-(1 / 2 : ℝ) - n) / (n + 1) = -((2 * n + 1) / (2 * n + 2)) := by
  have : (n : ℝ) + 1 ≠ 0 := by positivity
  field_simp; ring

/-- `E = 1`: `τ = (Mr + Q²)√(2Mr − Q²)/3M²`, whose rate is `r/√(2Mr − Q²) = 1/|ṙ|`. -/
theorem just_bound {M Q r : ℝ} (hM : M ≠ 0) (h : 0 < 2 * M * r - Q ^ 2) :
    HasDerivAt (fun r => (M * r + Q ^ 2) * √(2 * M * r - Q ^ 2) / (3 * M ^ 2)) (r / √(2 * M * r - Q ^ 2)) r := by
  have hR := sq_sqrt h.le
  have hRp := sqrt_pos.mpr h
  have a := (((hasDerivAt_id' r).const_mul M).add_const (Q ^ 2)).mul ((((hasDerivAt_id' r).const_mul (2 * M)).sub_const (Q ^ 2)).sqrt h.ne')
  refine (a.div_const (3 * M ^ 2)).congr_deriv ?_
  generalize √(2 * M * r - Q ^ 2) = R at *
  field_simp
  linear_combination hR

/-- **`bounce_period`**: twice the time from the inner turn to the top, `z = −1`, where `s = π/2` and `g = π/4`, is `2πM/(−k)^{3/2}`: the
charge drops out, because `r₀ + r_max = 2M/(−k)`. Here `q² = −k = 1 − E²`, `c = 2S`, and at the top `x² = c/q²`. -/
theorem bounce_period {M S q : ℝ} (hS : 0 < S) (hq : 0 < q) (h : q ^ 2 * r₀ = M - S) (hx : x = √(2 * S) / q) :
    second (-1) (π / 2) = π / 4 ∧ 2 * time r₀ (2 * S) x (π / 2) (π / 4) = 2 * π * M / (q ^ 2 * q) := by
  constructor
  · unfold second; norm_num; ring
  · have h1 : 0 < √(2 * S) := sqrt_pos.mpr (by positivity)
    have h2 := sq_sqrt (show (0 : ℝ) ≤ 2 * S by positivity)
    unfold time
    rw [hx]
    field_simp
    rw [show √(2 * S) ^ 2 = 2 * S from h2]
    linear_combination 4 * h

end Time

section Horizon
variable {A E w κ : ℝ}

/-- **`light_shift`**: the two families' frequencies `(E + ṙ)/A` and `(E − ṙ)/A` have the product `1/A`, so each may be formed from the
other, the way that does not cancel. -/
theorem light_shift (hA : A ≠ 0) (h : (E + w) * (E - w) = A) :
    (E + w) / A * ((E - w) / A) = 1 / A ∧ (E - w) / A = 1 / (E + w) ∧ (E + w) / A = 1 / (E - w) := by
  have h1 : E + w ≠ 0 := by rintro h0; rw [h0, zero_mul] at h; exact hA h.symm
  have h2 : E - w ≠ 0 := by rintro h0; rw [h0, mul_zero] at h; exact hA h.symm
  refine ⟨?_, ?_, ?_⟩ <;> field_simp <;> linear_combination h

/-- **`surface_gravity`** of Reissner–Nordström's horizons, `½A′`: `(r₊ − r₋)/2r₊²` outside and `−(r₊ − r₋)/2r₋²` inside. -/
theorem surface_gravity {p m : ℝ} (hp : p ≠ 0) (hm : m ≠ 0) :
    HasDerivAt (fun r : ℝ => (r - p) * (r - m) / r ^ 2) (2 * ((p - m) / (2 * p ^ 2))) p ∧
      HasDerivAt (fun r : ℝ => (r - p) * (r - m) / r ^ 2) (2 * (-(p - m) / (2 * m ^ 2))) m := by
  have d : ∀ r : ℝ, r ≠ 0 → HasDerivAt (fun r : ℝ => (r - p) * (r - m) / r ^ 2)
      (((1 * (r - m) + (r - p) * 1) * r ^ 2 - (r - p) * (r - m) * (2 * r)) / (r ^ 2) ^ 2) r := fun r hr =>
    ((((hasDerivAt_id' r).sub_const p).mul ((hasDerivAt_id' r).sub_const m)).div (hasDerivAt_pow 2 r)
      (pow_ne_zero 2 hr)).congr_deriv (by simp only [Pi.mul_apply]; push_cast; ring)
  constructor
  · exact (d p hp).congr_deriv (by field_simp; ring)
  · exact (d m hm).congr_deriv (by field_simp; ring)

/-- The blueshift met on a horizon, `1/(|κ| Δτ)`: along `A = 2κ|E|Δτ`, with `|E ± ṙ| → 2|E|`. -/
theorem blueshift {Δ : ℝ} (hE : E ≠ 0) (hκ : κ ≠ 0) (hΔ : Δ ≠ 0) : 2 * E / (2 * κ * E * Δ) = 1 / (κ * Δ) := by
  field_simp

end Horizon

end GRKitChecks.RadialFall
