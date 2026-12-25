/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.LinearCombination

/-!
# Throats (`grkit-bridges/wormhole.rs`)

`ds² = −e^{2Φ} dt² + dl² + R² dΩ²`, with `l` the proper distance: Morris and Thorne's metric. The matter is what Einstein's equations ask
for. That these are its components is SymPy's (`oracle/cas`, `BRI-4`, from the Riemann tensor); here they are shown to be conserved
(`balance`), which ties the three together and would fail for a slip in any one, and to break the null energy condition wherever the
sphere is smallest.
-/

namespace GRKitChecks.Throats

open Real

/-! ### The matter -/

section Matter

/-- `8πρ`, `8πp_l`, `8πp_t` of `matter`, from `R, R′, R″, Φ′, Φ″` -/
noncomputable def rho (R R₁ R₂ : ℝ) : ℝ := (1 - R₁ * R₁) / (R * R) - 2 * (R₂ / R)
noncomputable def pl (R R₁ f₁ : ℝ) : ℝ := 2 * (f₁ * R₁ / R) - (1 - R₁ * R₁) / (R * R)
noncomputable def pt (R R₁ R₂ f₁ f₂ : ℝ) : ℝ := f₂ + f₁ * f₁ + f₁ * R₁ / R + R₂ / R

variable {R R₁ R₂ f₁ f₂ : ℝ}

/-- **`Shape::null_energy`** is `8π(ρ + p_l)`; at a throat (`R′ = 0`, `R″ > 0`) it is negative whatever the clocks do. -/
theorem null_energy (hR : 0 < R) :
    rho R R₁ R₂ + pl R R₁ f₁ = -2 * (R₂ - f₁ * R₁) / R ∧ (R₁ = 0 → 0 < R₂ → rho R R₁ R₂ + pl R R₁ f₁ < 0) := by
  have h : rho R R₁ R₂ + pl R R₁ f₁ = -2 * (R₂ - f₁ * R₁) / R := by unfold rho pl; field_simp; ring
  refine ⟨h, fun h1 h2 => ?_⟩
  rw [h, h1, mul_zero, sub_zero]
  exact div_neg_of_neg_of_pos (by linarith) hR

/-- **`shape_function`**: with `b = R(1 − R′²)`, `8πρ = b′(l)/(R′R²)`, Morris and Thorne's `b′(R)/R²`, and `b = R` at a throat. -/
theorem shape_function {F F₁ : ℝ → ℝ} {l F₂ : ℝ} (h0 : HasDerivAt F (F₁ l) l) (h1 : HasDerivAt F₁ F₂ l) (hF : F l ≠ 0)
    (hF₁ : F₁ l ≠ 0) :
    HasDerivAt (fun l => F l * (1 - F₁ l * F₁ l)) (rho (F l) (F₁ l) F₂ * (F₁ l * F l ^ 2)) l ∧
      ∀ R : ℝ, R * (1 - 0 * 0) = R := by
  refine ⟨(h0.mul ((h1.mul h1).const_sub 1)).congr_deriv ?_, fun R => by ring⟩
  simp only [Pi.mul_apply]; unfold rho; field_simp; ring

/-- **The matter is conserved**: `p_l′ = −(ρ + p_l)Φ′ − 2(p_l − p_t)R′/R`, the radial part of `∇·T = 0`, holds for any `R(l)`, `Φ(l)`. -/
theorem balance {F F₁ G₁ : ℝ → ℝ} {l F₂ G₂ : ℝ} (h0 : HasDerivAt F (F₁ l) l) (h1 : HasDerivAt F₁ F₂ l)
    (hG : HasDerivAt G₁ G₂ l) (hF : F l ≠ 0) :
    HasDerivAt (fun l => pl (F l) (F₁ l) (G₁ l))
      (-(rho (F l) (F₁ l) F₂ + pl (F l) (F₁ l) (G₁ l)) * G₁ l -
        2 * (pl (F l) (F₁ l) (G₁ l) - pt (F l) (F₁ l) F₂ (G₁ l) G₂) * (F₁ l / F l)) l := by
  have a := (((hG.mul h1).div h0 hF).const_mul 2).sub (((h1.mul h1).const_sub 1).div (h0.mul h0) (mul_ne_zero hF hF))
  refine a.congr_deriv ?_
  simp only [Pi.mul_apply]
  unfold rho pl pt; field_simp; ring

/-- **`tide`**: at rest the lateral tide is `−Φ′R′/R`; the boost mixes in the curvature `R″/R` along the way, with `γ²v²` and `γ²`,
whose difference is 1. With no matter (`ρ = p = 0`) the three tides add up to nothing, as in vacuum. -/
theorem tide {v : ℝ} (hR : R ≠ 0) (hv : v ^ 2 ≠ 1) :
    (v * v * R₂ - f₁ * R₁) / (R * (1 - v) * (1 + v)) = 1 / (1 - v ^ 2) * (v ^ 2 * (R₂ / R) - f₁ * R₁ / R) ∧
      (rho R R₁ R₂ = 0 → pl R R₁ f₁ = 0 → pt R R₁ R₂ f₁ f₂ = 0 → -(f₂ + f₁ * f₁) + 2 * (-(f₁ * R₁) / R) = 0) := by
  constructor
  · have h : 1 - v ^ 2 ≠ 0 := fun h => hv (by linarith)
    have h' : (1 - v) * (1 + v) ≠ 0 := by rw [show (1 - v) * (1 + v) = 1 - v ^ 2 by ring]; exact h
    rw [mul_assoc R, show (1 - v) * (1 + v) = 1 - v ^ 2 by ring]; field_simp
  · intro a b c
    have e : -(f₂ + f₁ * f₁) + 2 * (-(f₁ * R₁) / R) =
        -(rho R R₁ R₂ / 2 + pl R R₁ f₁ / 2 + pt R R₁ R₂ f₁ f₂) := by unfold rho pl pt; field_simp; ring
    rw [e, a, b, c]; ring

/-- The chain rule of `shape`: with `dl = √B dr`, `R_ll = (R″ − R′ B′/2B)/B`. -/
theorem shape {F₁ B : ℝ → ℝ} {r F₂ B₁ : ℝ} (h1 : HasDerivAt F₁ F₂ r) (hB : HasDerivAt B B₁ r) (h : 0 < B r) :
    HasDerivAt (fun r => F₁ r / √(B r)) (√(B r) * ((F₂ - F₁ r * (B₁ / (2 * B r))) / B r)) r := by
  have hs := sq_sqrt h.le
  have hp := sqrt_pos.mpr h
  refine (h1.div (hB.sqrt h.ne') hp.ne').congr_deriv ?_
  generalize √(B r) = s at *
  rw [← hs]; field_simp

end Matter

/-! ### The integral along a ray -/

/-- **`null_energy` integrated, by parts**: `8π(ρ + p_l) e^{−Φ}` is the rate of `−2 e^{−Φ} R′/R` less `2 e^{−Φ} (R′/R)²`. Between two flat
ends, where `R′/R → 0`, only the second is left, and it is negative: the average fails too. -/
theorem by_parts {F F₁ G G₁ : ℝ → ℝ} {l F₂ : ℝ} (h0 : HasDerivAt F (F₁ l) l) (h1 : HasDerivAt F₁ F₂ l) (hG : HasDerivAt G (G₁ l) l)
    (hF : F l ≠ 0) :
    HasDerivAt (fun l => -2 * exp (-G l) * (F₁ l / F l))
      (-2 * (F₂ - G₁ l * F₁ l) / F l * exp (-G l) + 2 * exp (-G l) * (F₁ l / F l) ^ 2) l := by
  refine ((hG.neg.exp.const_mul (-2)).mul (h1.div h0 hF)).congr_deriv ?_
  simp only [Pi.neg_apply, Pi.div_apply]; field_simp; ring

/-- **Ellis's throat, and the black bounce, to `±L`**: `∫ −2a²/(l² + a²)² dl = −2(L/(L² + a²) + arctan(L/a)/a)`, which goes to `−π/a`. -/
theorem bounce_integral {a : ℝ} (ha : a ≠ 0) (L : ℝ) :
    ∫ l in (-L)..L, -2 * a ^ 2 / (l ^ 2 + a ^ 2) ^ 2 = -2 * (L / (L ^ 2 + a ^ 2) + arctan (L / a) / a) := by
  have hp : ∀ l : ℝ, 0 < l ^ 2 + a ^ 2 := fun l => by positivity
  have d : ∀ l : ℝ, HasDerivAt (fun l => -(l / (l ^ 2 + a ^ 2) + arctan (l / a) / a)) (-2 * a ^ 2 / (l ^ 2 + a ^ 2) ^ 2) l := by
    intro l
    have h := (hp l).ne'
    have h' : 1 + (l / a) ^ 2 ≠ 0 := by positivity
    refine ((((hasDerivAt_id' l).div ((hasDerivAt_pow 2 l).add_const (a ^ 2)) h).add
      ((((hasDerivAt_id' l).div_const a).arctan).div_const a)).neg).congr_deriv ?_
    push_cast
    rw [show 1 + (l / a) ^ 2 = (l ^ 2 + a ^ 2) / a ^ 2 by field_simp; ring]
    field_simp; ring
  have c : Continuous fun l : ℝ => (l ^ 2 + a ^ 2) ^ 2 := by fun_prop
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun l _ => d l)
    ((continuous_const.div c fun l => pow_ne_zero 2 (hp l).ne').intervalIntegrable _ _)]
  simp only [neg_div, arctan_neg]; ring

/-- `horizon`: `A = 1 − 2M/√(r² + a²)` vanishes at `r² = (2M − a)(2M + a)`. -/
theorem horizon {M a r : ℝ} (hM : 0 < M) (h : r ^ 2 = (2 * M - a) * (2 * M + a)) : 1 - 2 * M / √(r ^ 2 + a ^ 2) = 0 := by
  rw [show r ^ 2 + a ^ 2 = (2 * M) ^ 2 by linear_combination h, sqrt_sq (by positivity)]
  field_simp; ring

/-! ### The compact throat -/

section Compact
variable {a b x : ℝ}

/-- `c` of `CompactThroat`, its root, for `|l| ≤ a` -/
noncomputable def R (a b l : ℝ) : ℝ := b + a / 16 * (l / a) ^ 2 * (15 - (l / a) ^ 2 * (5 - (l / a) ^ 2))
/-- Its first two derivatives -/
noncomputable def R' (a l : ℝ) : ℝ := 15 / 8 * (l / a - 2 / 3 * (l / a) ^ 3 + 1 / 5 * (l / a) ^ 5)
noncomputable def R'' (a l : ℝ) : ℝ := 15 / (8 * a) * (1 - (l / a) ^ 2) ^ 2

/-- `R′`, `R″` are the derivatives; `R″ ≥ 0`; and at the edge everything joins flat space: `R = b₀ + 11a/16`, `R′ = 1`, `R″ = 0`. -/
theorem compact (ha : 0 < a) (l : ℝ) :
    HasDerivAt (R a b) (R' a l) l ∧ HasDerivAt (R' a) (R'' a l) l ∧ 0 ≤ R'' a l ∧
      R a b a = b + 11 / 16 * a ∧ R' a a = 1 ∧ R'' a a = 0 := by
  have hx : HasDerivAt (fun l : ℝ => l / a) (1 / a) l := (hasDerivAt_id' l).div_const a
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · refine ((((hx.pow 2).const_mul (a / 16)).mul (((hx.pow 2).mul ((hx.pow 2).const_sub 5)).const_sub 15)).const_add b
      |>.congr_deriv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun y => by simp only [R, Pi.mul_apply, Pi.pow_apply])
    simp only [R', Pi.mul_apply, Pi.pow_apply]; push_cast; field_simp; ring
  · refine (((hx.sub ((hx.pow 3).const_mul (2 / 3))).add ((hx.pow 5).const_mul (1 / 5))).const_mul (15 / 8)
      |>.congr_deriv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun y => by simp [R'])
    simp only [R'']; push_cast; field_simp; ring
  · unfold R''; positivity
  · unfold R; rw [div_self ha.ne']; ring
  · unfold R'; rw [div_self ha.ne']; ring
  · unfold R''; rw [div_self ha.ne']; ring

theorem positive (ha : 0 < a) (hb : 0 < b) (l : ℝ) : 0 < R a b l := by
  unfold R
  have h : 0 < 15 - (l / a) ^ 2 * (5 - (l / a) ^ 2) := by nlinarith [sq_nonneg ((l / a) ^ 2 - 5 / 2)]
  positivity

/-- **`energy`**: `∫ 4πR²ρ dl = −2b₀ + (355/1848) a` over the matter. -/
theorem energy (ha : 0 < a) (hb : 0 < b) :
    ∫ l in (-a)..a, R a b l ^ 2 * rho (R a b l) (R' a l) (R'' a l) / 2 = -2 * b + 355 / 1848 * a := by
  have hx : ∀ l : ℝ, HasDerivAt (fun l : ℝ => l / a) (1 / a) l := fun l => (hasDerivAt_id' l).div_const a
  have d : ∀ l : ℝ, HasDerivAt (fun l => a * (1 / 2 * (l / a) - 75 / 64 * (l / a) ^ 3 + 165 / 128 * (l / a) ^ 5 -
      145 / 224 * (l / a) ^ 7 + 55 / 384 * (l / a) ^ 9 - 3 / 176 * (l / a) ^ 11) - b * R' a l)
      (R a b l ^ 2 * rho (R a b l) (R' a l) (R'' a l) / 2) l := by
    intro l
    have hR := (positive ha hb l).ne'
    have e : R a b l ^ 2 * rho (R a b l) (R' a l) (R'' a l) / 2 = (1 - R' a l ^ 2) / 2 - R a b l * R'' a l := by
      unfold rho; field_simp
    rw [e]
    have h := ((((((hx l).const_mul (1 / 2)).sub (((hx l).pow 3).const_mul (75 / 64))).add (((hx l).pow 5).const_mul (165 / 128))).sub
      (((hx l).pow 7).const_mul (145 / 224))).add (((hx l).pow 9).const_mul (55 / 384))).sub (((hx l).pow 11).const_mul (3 / 176))
    refine ((h.const_mul a).sub ((compact (b := b) ha l).2.1.const_mul b)).congr_deriv ?_
    unfold R R' R''; push_cast; field_simp; ring
  have c : Continuous fun l => R a b l ^ 2 * rho (R a b l) (R' a l) (R'' a l) / 2 := by
    have h1 : Continuous (R a b) := by unfold R; fun_prop
    have h2 : Continuous (R' a) := by unfold R'; fun_prop
    have h3 : Continuous (R'' a) := by unfold R''; fun_prop
    unfold rho
    refine ((h1.pow 2).mul (((continuous_const.sub (h2.mul h2)).div (h1.mul h1) fun l => ?_).sub
      (continuous_const.mul (h3.div h1 fun l => (positive ha hb l).ne')))).div_const 2
    exact mul_ne_zero (positive ha hb l).ne' (positive ha hb l).ne'
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun l _ => d l) (c.intervalIntegrable _ _)]
  unfold R'
  rw [neg_div, div_self ha.ne']; ring

end Compact

/-! ### Crossing -/

/-- `cross_freely`: `dτ = √(AB/(e² − A)) dr`, `dt = (e/A) dτ` is the free radial motion: `A ṫ = e` and `−Aṫ² + Bṙ² = −1`. -/
theorem free {A B e rd : ℝ} (hA : A ≠ 0) (h : rd ^ 2 * (A * B) = e ^ 2 - A) : -A * (e / A) ^ 2 + B * rd ^ 2 = -1 := by
  field_simp; linear_combination h

/-- **`light_angle`**: from the null condition, `E = Aṫ` and `L = bE = Cφ̇`, `(dφ/dr)² = (b/C)² B/(1/A − b²/C)`. -/
theorem light_angle {A B C E b rd : ℝ} (hA : A ≠ 0) (hC : C ≠ 0) (hE : E ≠ 0) (hr : rd ≠ 0)
    (h : -A * (E / A) ^ 2 + B * rd ^ 2 + C * (b * E / C) ^ 2 = 0) :
    (b * E / C / rd) ^ 2 * (1 / A - b ^ 2 / C) = (b / C) ^ 2 * B := by
  have h' : E ^ 2 * (1 / A - b ^ 2 / C) = B * rd ^ 2 := by field_simp at h ⊢; linear_combination -h
  calc _ = (b / C) ^ 2 / rd ^ 2 * (E ^ 2 * (1 / A - b ^ 2 / C)) := by field_simp
    _ = _ := by rw [h']; field_simp

/-- **`ellis_through_angle`**: with `l = b₀ tan θ` the rate of `light_angle` in Ellis's wormhole, `C = l² + b₀²`, becomes
`k/√(1 − k² cos²θ)`, `k = b/b₀`, whose integral over `(−π/2, π/2)` is `2k K(k)`. -/
theorem ellis_angle {b₀ b θ : ℝ} (hb : 0 < b₀) (hc : 0 < cos θ) :
    let l := b₀ * tan θ
    b / (l ^ 2 + b₀ ^ 2) * √(1 / (1 - b ^ 2 / (l ^ 2 + b₀ ^ 2))) * (b₀ / cos θ ^ 2) =
      b / b₀ * √(1 / (1 - (b / b₀) ^ 2 * cos θ ^ 2)) := by
  intro l
  have h : l ^ 2 + b₀ ^ 2 = b₀ ^ 2 / cos θ ^ 2 := by
    simp only [l, tan_eq_sin_div_cos]; field_simp; linear_combination sin_sq_add_cos_sq θ
  rw [h]
  have e : b ^ 2 / (b₀ ^ 2 / cos θ ^ 2) = (b / b₀) ^ 2 * cos θ ^ 2 := by field_simp
  rw [e]; field_simp

end GRKitChecks.Throats
