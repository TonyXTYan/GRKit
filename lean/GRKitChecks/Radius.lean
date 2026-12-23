/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Theta
import Mathlib.Analysis.Calculus.LogDeriv

/-!
# The radius at a disc crossing, and Jacobi's functions without arcsines (GRKit `grkit-render/kerr`)

`Radial::radius` inverts the radial Mino time `G(r) = ∫_r^∞ dr/√R` in closed form. For each kind of root set the function it returns is
shown to obey `(dr/dτ)² = R(r)`, `R` the product over the roots, and to start in the right place:

* `four`: four real roots, from the largest;
* `two`: two real roots and a pair, from the larger real one;
* `none`: two pairs, from infinity (`none_start`).

`correction_order`: the second-derivative estimate that decides whether the one Newton step after it is the last, with `R′/R` from the roots (`log_deriv`).

`Jac::sncndn_red` climbs the levels of the arithmetic–geometric mean with divisions only (Bulirsch 1965): `level` is one level, `sn_from_cs` the end.
-/

namespace GRKitChecks.Radius

open Real Jacobi

section Orbit
variable {m κ : ℝ} {s c d : ℝ → ℝ} (h : SnCnDn m s c d)
include h

/-- **Four real roots.** `κ = ½√(r₃₁r₄₂)`, `m = r₃₂r₄₁/(r₃₁r₄₂)`. -/
theorem four {r₁ r₂ r₃ r₄ : ℝ} (h31 : r₃ - r₁ ≠ 0) (h42 : r₄ - r₂ ≠ 0) (hm : m = (r₃ - r₂) * (r₄ - r₁) / ((r₃ - r₁) * (r₄ - r₂)))
    (hκ : κ ^ 2 = (r₃ - r₁) * (r₄ - r₂) / 4) (τ : ℝ) (hne : (r₃ - r₁) - (r₄ - r₁) * s (κ * τ) ^ 2 ≠ 0) :
    let r := fun τ => r₄ + (r₄ - r₃) * (r₄ - r₁) * s (κ * τ) ^ 2 / ((r₃ - r₁) - (r₄ - r₁) * s (κ * τ) ^ 2)
    let v := 2 * κ * (r₄ - r₃) * (r₄ - r₁) * (r₃ - r₁) * s (κ * τ) * c (κ * τ) * d (κ * τ) / ((r₃ - r₁) - (r₄ - r₁) * s (κ * τ) ^ 2) ^ 2
    HasDerivAt r v τ ∧ v ^ 2 = (r τ - r₁) * (r τ - r₂) * (r τ - r₃) * (r τ - r₄) := by
  intro r v
  have hk : HasDerivAt (fun τ => κ * τ) κ τ := by simpa using (hasDerivAt_id' τ).const_mul κ
  have hs : HasDerivAt (fun τ => s (κ * τ) ^ 2) (2 * s (κ * τ) * (c (κ * τ) * d (κ * τ) * κ)) τ := by
    simpa [Function.comp] using ((h.ds _).comp τ hk).fun_pow 2
  constructor
  · refine (((hs.const_mul ((r₄ - r₃) * (r₄ - r₁))).div ((hs.const_mul (r₄ - r₁)).const_sub (r₃ - r₁)) hne).const_add r₄).congr_deriv ?_
    simp only [v]; field_simp; ring
  · have hc : c (κ * τ) ^ 2 = 1 - s (κ * τ) ^ 2 := by linarith [h.sc (κ * τ)]
    have e1 : v ^ 2 = 4 * κ ^ 2 * ((r₄ - r₃) * (r₄ - r₁) * (r₃ - r₁)) ^ 2 * s (κ * τ) ^ 2 * (1 - s (κ * τ) ^ 2) * (1 - m * s (κ * τ) ^ 2) /
        ((r₃ - r₁) - (r₄ - r₁) * s (κ * τ) ^ 2) ^ 4 := by
      simp only [v]; rw [div_pow, ← pow_mul, ← h.sd, ← hc]; ring
    rw [e1, hκ, hm]
    simp only [r]
    generalize s (κ * τ) ^ 2 = S at *
    field_simp
    ring

/-- **Two real roots and a pair `p ± iq`.** `A`, `B` are the distances of the pair from `r₂` and `r₁`, `κ² = AB`. -/
theorem two {r₁ r₂ p q A B : ℝ} (hA : A ^ 2 = (p - r₂) ^ 2 + q ^ 2) (hB : B ^ 2 = (p - r₁) ^ 2 + q ^ 2) (hA0 : A ≠ 0) (hB0 : B ≠ 0)
    (h21 : r₂ - r₁ ≠ 0) (hm : m = ((A + B) ^ 2 - (r₂ - r₁) ^ 2) / (4 * A * B)) (hκ : κ ^ 2 = A * B) (τ : ℝ)
    (hne : (B - A) + (B + A) * c (κ * τ) ≠ 0) :
    let r := fun τ => r₂ + A * (r₂ - r₁) * (1 - c (κ * τ)) / ((B - A) + (B + A) * c (κ * τ))
    let v := 2 * κ * A * B * (r₂ - r₁) * s (κ * τ) * d (κ * τ) / ((B - A) + (B + A) * c (κ * τ)) ^ 2
    HasDerivAt r v τ ∧ v ^ 2 = (r τ - r₁) * (r τ - r₂) * ((r τ - p) ^ 2 + q ^ 2) := by
  intro r v
  have hk : HasDerivAt (fun τ => κ * τ) κ τ := by simpa using (hasDerivAt_id' τ).const_mul κ
  have hc : HasDerivAt (fun τ => c (κ * τ)) (-(s (κ * τ) * d (κ * τ)) * κ) τ := by
    exact (h.dc (κ * τ)).comp τ hk
  constructor
  · refine ((((hc.const_sub 1).const_mul (A * (r₂ - r₁))).div ((hc.const_mul (B + A)).const_add (B - A)) hne).const_add r₂).congr_deriv ?_
    simp only [v]; field_simp; ring
  · have hs : s (κ * τ) ^ 2 = 1 - c (κ * τ) ^ 2 := by linarith [h.sc (κ * τ)]
    have e1 : v ^ 2 = 4 * κ ^ 2 * (A * B * (r₂ - r₁)) ^ 2 * (1 - c (κ * τ) ^ 2) * (1 - m * (1 - c (κ * τ) ^ 2)) / ((B - A) + (B + A) * c (κ * τ)) ^ 4 := by
      simp only [v]; rw [div_pow, ← pow_mul, ← hs, ← h.sd]; ring
    -- the pair's factor, about `r₂`
    have hp : 2 * (r₂ - p) * (r₂ - r₁) = (r₂ - r₁) ^ 2 - (B ^ 2 - A ^ 2) := by rw [hA, hB]; ring
    have e2 : ∀ x, (x - p) ^ 2 + q ^ 2 = (x - r₂) ^ 2 + (x - r₂) * ((r₂ - r₁) ^ 2 - (B ^ 2 - A ^ 2)) / (r₂ - r₁) + A ^ 2 := fun x => by
      rw [← hp, hA]; field_simp; ring
    rw [e1, hκ, hm, e2]
    simp only [r]
    generalize c (κ * τ) = C at *
    obtain ⟨e, he⟩ : ∃ e, e = r₂ - r₁ := ⟨_, rfl⟩
    have h1 : r₁ = r₂ - e := by rw [he]; ring
    rw [← he] at h21 ⊢
    rw [show ∀ y, r₂ + y - r₁ = y + e from fun y => by rw [h1]; ring, show ∀ y, r₂ + y - r₂ = y from fun y => by ring]
    clear h1 he e1 e2 hp hA hB hm hκ
    obtain ⟨D, hD⟩ : ∃ D, D = B - A + (B + A) * C := ⟨_, rfl⟩
    rw [← hD] at hne ⊢
    field_simp
    rw [hD]; ring

/-- **Two pairs**, `b ± iw` and `−b ± ia`. The code centres on the pair with the larger imaginary part; `P = C₁C₂` with
`C₁² = (a − w)² + 4b²`, `C₂² = (a + w)² + 4b²`, `κ = ½(C₁ + C₂)`, and `g` is its `g0`. -/
theorem none {a b w g P M : ℝ} (hM : M = w ^ 2 - a ^ 2 - 4 * b ^ 2) (hP : P ^ 2 = M ^ 2 + 16 * b ^ 2 * w ^ 2) (hPM : P - M ≠ 0)
    (hg : g = -(4 * b * w) / (P - M)) (hκ : κ ^ 2 = (2 * (a ^ 2 + w ^ 2) + 8 * b ^ 2 + 2 * P) / 4) (hκ0 : κ ≠ 0) (hm : m = P / κ ^ 2)
    (τ : ℝ) (hne : c (κ * τ) + g * s (κ * τ) ≠ 0) :
    let r := fun τ => b + w * (s (κ * τ) - g * c (κ * τ)) / (c (κ * τ) + g * s (κ * τ))
    let v := κ * w * (1 + g ^ 2) * d (κ * τ) / (c (κ * τ) + g * s (κ * τ)) ^ 2
    HasDerivAt r v τ ∧ v ^ 2 = ((r τ - b) ^ 2 + w ^ 2) * ((r τ + b) ^ 2 + a ^ 2) := by
  intro r v
  have hk : HasDerivAt (fun τ => κ * τ) κ τ := by simpa using (hasDerivAt_id' τ).const_mul κ
  have hc : HasDerivAt (fun τ => c (κ * τ)) (-(s (κ * τ) * d (κ * τ)) * κ) τ := (h.dc (κ * τ)).comp τ hk
  have hs : HasDerivAt (fun τ => s (κ * τ)) (c (κ * τ) * d (κ * τ) * κ) τ := (h.ds (κ * τ)).comp τ hk
  have sc := h.sc (κ * τ)
  constructor
  · refine ((((hs.fun_sub (hc.const_mul g)).const_mul w).fun_div (hc.fun_add (hs.const_mul g)) hne).const_add b).congr_deriv ?_
    simp only [v]
    generalize s (κ * τ) = S at *; generalize c (κ * τ) = C at *; generalize d (κ * τ) = d' at *
    rw [div_eq_div_iff (pow_ne_zero 2 hne) (pow_ne_zero 2 hne)]
    linear_combination (g ^ 2 + 1) * w * d' * κ * (C + g * S) ^ 2 * sc
  · -- the second pair's factor is a multiple of `d²`
    have k1 : g * (P - M) = -(4 * b * w) := by rw [hg]; field_simp
    have k2 : g ^ 2 * (P - M) = P + M := by
      have : g ^ 2 * (P - M) * (P - M) = (P + M) * (P - M) := by
        rw [show g ^ 2 * (P - M) * (P - M) = (g * (P - M)) ^ 2 by ring, k1]; linear_combination -hP
      exact mul_right_cancel₀ hPM this
    have hd : d (κ * τ) ^ 2 * κ ^ 2 = κ ^ 2 - P * s (κ * τ) ^ 2 := by
      rw [h.sd, hm]; field_simp
    have e1 : v ^ 2 = w ^ 2 * (1 + g ^ 2) ^ 2 * (κ ^ 2 - P * s (κ * τ) ^ 2) / (c (κ * τ) + g * s (κ * τ)) ^ 4 := by
      simp only [v]; rw [div_pow, ← pow_mul, ← hd]; ring
    rw [e1, hκ]
    simp only [r]
    have f1 : (b + w * (s (κ * τ) - g * c (κ * τ)) / (c (κ * τ) + g * s (κ * τ)) - b) ^ 2 + w ^ 2 =
        w ^ 2 * (1 + g ^ 2) / (c (κ * τ) + g * s (κ * τ)) ^ 2 := by
      generalize s (κ * τ) = S at *; generalize c (κ * τ) = C at *
      rw [add_sub_cancel_left, eq_div_iff (pow_ne_zero 2 hne), add_mul, ← mul_pow, div_mul_cancel₀ _ hne]
      linear_combination w ^ 2 * (1 + g ^ 2) * sc
    have f2 : (b + w * (s (κ * τ) - g * c (κ * τ)) / (c (κ * τ) + g * s (κ * τ)) + b) ^ 2 + a ^ 2 =
        (1 + g ^ 2) * ((2 * (a ^ 2 + w ^ 2) + 8 * b ^ 2 + 2 * P) / 4 - P * s (κ * τ) ^ 2) / (c (κ * τ) + g * s (κ * τ)) ^ 2 := by
      generalize s (κ * τ) = S at *; generalize c (κ * τ) = C at *
      rw [eq_div_iff (pow_ne_zero 2 hne)]
      have : ((b + w * (S - g * C) / (C + g * S) + b) ^ 2 + a ^ 2) * (C + g * S) ^ 2 =
          (2 * b * (C + g * S) + w * (S - g * C)) ^ 2 + a ^ 2 * (C + g * S) ^ 2 := by
        rw [add_mul, ← mul_pow, show (b + w * (S - g * C) / (C + g * S) + b) * (C + g * S) =
          2 * b * (C + g * S) + w * (S - g * C) / (C + g * S) * (C + g * S) by ring, div_mul_cancel₀ _ hne]
      rw [this]
      subst hM
      linear_combination (g * (S ^ 2 - C ^ 2) + (1 - g ^ 2) * (S * C)) * k1 + (-(S ^ 2 - C ^ 2) / 2 + g * (S * C)) * k2 +
        (1 + g ^ 2) * ((2 * (a ^ 2 + w ^ 2) + 8 * b ^ 2 + 2 * P) / 4) * sc
    rw [f1, f2]; field_simp

omit h in
/-- At `am = π/2 + atan g`, where `none` starts, the radius is infinite. -/
theorem none_start (g : ℝ) : cos (π / 2 + arctan g) + g * sin (π / 2 + arctan g) = 0 := by
  rw [cos_add, sin_add, cos_pi_div_two, sin_pi_div_two]
  have : sin (arctan g) = g * cos (arctan g) := by
    have h := tan_arctan g; rw [tan_eq_sin_div_cos] at h
    exact (div_eq_iff (cos_arctan_pos g).ne').mp h
  rw [this]; ring

end Orbit

/-- The code's `g0² = (4w² − (C₁ − C₂)²)/((C₁ + C₂)² − 4w²)` is the `g²` of `none`. -/
theorem g0_sq {a b w C₁ C₂ : ℝ} (h1 : C₁ ^ 2 = (a - w) ^ 2 + 4 * b ^ 2) (h2 : C₂ ^ 2 = (a + w) ^ 2 + 4 * b ^ 2)
    (hd : (C₁ + C₂) ^ 2 - 4 * w ^ 2 ≠ 0) :
    let P := C₁ * C₂
    let M := w ^ 2 - a ^ 2 - 4 * b ^ 2
    P ^ 2 = M ^ 2 + 16 * b ^ 2 * w ^ 2 ∧ (C₁ + C₂) ^ 2 - 4 * w ^ 2 = 2 * (P - M) ∧
      (-(4 * b * w) / (P - M)) ^ 2 = (4 * w ^ 2 - (C₁ - C₂) ^ 2) / ((C₁ + C₂) ^ 2 - 4 * w ^ 2) := by
  intro P M
  have e1 : P ^ 2 = M ^ 2 + 16 * b ^ 2 * w ^ 2 := by simp only [P, M]; rw [mul_pow, h1, h2]; ring
  have e2 : (C₁ + C₂) ^ 2 - 4 * w ^ 2 = 2 * (P - M) := by simp only [P, M]; linear_combination h1 + h2
  have e3 : 4 * w ^ 2 - (C₁ - C₂) ^ 2 = 2 * (P + M) := by simp only [P, M]; linear_combination -h1 - h2
  refine ⟨e1, e2, ?_⟩
  rw [e2] at hd ⊢
  have : P - M ≠ 0 := fun h => hd (by rw [h, mul_zero])
  rw [e3]; field_simp; linear_combination -e1

/-! ### When one Newton step is enough -/

/-- `G′ = dG/dx = r²/√R` in `x = 1/r`, and `G″/G′ = ½ r² R′/R − 2r`: a step `δ` leaves `½ |G″/G′| δ²`. -/
theorem correction_order {R R' : ℝ → ℝ} {x : ℝ} (hx : 0 < x) (hR : HasDerivAt R (R' (1 / x)) (1 / x)) (hp : 0 < R (1 / x)) :
    HasDerivAt (fun x => (1 / x) ^ 2 / √(R (1 / x)))
      ((1 / x) ^ 2 / √(R (1 / x)) * (1 / 2 * (1 / x) ^ 2 * (R' (1 / x) / R (1 / x)) - 2 * (1 / x))) x := by
  have hi : HasDerivAt (fun x : ℝ => 1 / x) (-(1 / x) ^ 2) x := by
    have := hasDerivAt_inv hx.ne'
    simp only [one_div]; exact this.congr_deriv (by rw [inv_pow])
  have hs := (hR.comp x hi).sqrt hp.ne'
  have q := sqrt_pos.mpr hp
  have q2 := sq_sqrt hp.le
  refine ((hi.fun_pow 2).div hs q.ne').congr_deriv ?_
  simp only [Function.comp]
  generalize 1 / x = r at *
  generalize R r = P at *; generalize R' r = P' at *
  generalize √P = Q at *
  rw [← q2]; push_cast; field_simp; ring

/-- `sqrt_r`: `R′/R` from the roots, real ones `x i` and pairs `p j ± i q j` -/
theorem log_deriv {ι κ : Type*} (S : Finset ι) (T : Finset κ) (x : ι → ℝ) (p q : κ → ℝ) {r : ℝ} (hx : ∀ i ∈ S, r - x i ≠ 0)
    (hq : ∀ j ∈ T, (r - p j) ^ 2 + q j ^ 2 ≠ 0) :
    logDeriv (fun r => (∏ i ∈ S, (r - x i)) * ∏ j ∈ T, ((r - p j) ^ 2 + q j ^ 2)) r =
      ∑ i ∈ S, 1 / (r - x i) + ∑ j ∈ T, 2 * (r - p j) / ((r - p j) ^ 2 + q j ^ 2) := by
  have d1 : ∀ i, HasDerivAt (fun r => r - x i) 1 r := fun i => (hasDerivAt_id' r).sub_const _
  have d2 : ∀ j, HasDerivAt (fun r => (r - p j) ^ 2 + q j ^ 2) (2 * (r - p j)) r := fun j =>
    ((((hasDerivAt_id' r).sub_const (p j)).fun_pow 2).add_const _).congr_deriv (by push_cast; ring)
  have e1 := logDeriv_prod (s := S) (f := fun i r => r - x i) (x := r) hx fun i _ => (d1 i).differentiableAt
  have e2 := logDeriv_prod (s := T) (f := fun j r => (r - p j) ^ 2 + q j ^ 2) (x := r) hq fun j _ => (d2 j).differentiableAt
  have f1 : (∏ i ∈ S, fun r => r - x i) = fun r => ∏ i ∈ S, (r - x i) := by ext; simp
  have f2 : (∏ j ∈ T, fun r => (r - p j) ^ 2 + q j ^ 2) = fun r => ∏ j ∈ T, ((r - p j) ^ 2 + q j ^ 2) := by ext; simp
  rw [f1] at e1; rw [f2] at e2
  refine (logDeriv_mul r (Finset.prod_ne_zero_iff.mpr hx) (Finset.prod_ne_zero_iff.mpr hq)
    (DifferentiableAt.fun_finsetProd fun i _ => (d1 i).differentiableAt) (DifferentiableAt.fun_finsetProd fun j _ => (d2 j).differentiableAt)).trans ?_
  rw [e1, e2]
  congr 1
  · exact Finset.sum_congr rfl fun i _ => by rw [logDeriv_apply, (d1 i).deriv]
  · exact Finset.sum_congr rfl fun j _ => by rw [logDeriv_apply, (d2 j).deriv]

/-! ### Jacobi's functions from the top of the mean down -/

section Down
open Theta
variable {a b s : ℝ}

/-- The step of the amplitude that the code never forms: `s ↦ 2a s/((a + b) + (a − b)s²)` -/
noncomputable def upS (a b s : ℝ) : ℝ := gauss ((a - b) / (a + b)) s

/-- **One level.** With `s` the sine at the level `a₁ = ½(a + b)`, `b₁ = √(ab)`, `t₁ = a₁ cot` and `d₁` its `dn`, the code forms
`x = t₁²/a₁`, `t = t₁ d₁`, `d = (b + x)/(a + x)`: they are `a cot` and `dn` one level up, where the integral has the same value. -/
theorem level (hb : 0 < b) (hba : b ≤ a) (s0 : 0 < s) (s1 : s ≤ 1) :
    let a₁ := (a + b) / 2
    let b₁ := √(a * b)
    let t₁ := a₁ * (√(1 - s ^ 2) / s)
    let d₁ := √(1 - (1 - b₁ ^ 2 / a₁ ^ 2) * s ^ 2)
    let S := upS a b s
    0 < S ∧ S ≤ 1 ∧ a * (√(1 - S ^ 2) / S) = t₁ * d₁ ∧ √(1 - (1 - b ^ 2 / a ^ 2) * S ^ 2) = (b + t₁ ^ 2 / a₁) / (a + t₁ ^ 2 / a₁) ∧
      J a b (arcsin S) = J a₁ b₁ (arcsin s) := by
  intro a₁ b₁ t₁ d₁ S
  have ha : 0 < a := hb.trans_le hba
  obtain ⟨k, hk⟩ : ∃ k, k = (a - b) / (a + b) := ⟨_, rfl⟩
  have k0 : 0 ≤ k := by rw [hk]; exact div_nonneg (by linarith) (by positivity)
  have k1 : k < 1 := by rw [hk, div_lt_one (by positivity)]; linarith
  have A0 : 0 < a₁ := by simp only [a₁]; positivity
  have ea : a = a₁ * (1 + k) := by simp only [a₁]; rw [hk]; field_simp; ring
  have eb : b = a₁ * (1 - k) := by simp only [a₁]; rw [hk]; field_simp; ring
  have b2 : b₁ ^ 2 = a₁ ^ 2 * (1 - k ^ 2) := by
    simp only [b₁]; rw [sq_sqrt (by positivity)]; nth_rewrite 1 [ea]; rw [eb]; ring
  have hD : 0 < 1 + k * s ^ 2 := by positivity
  have eS : S = (1 + k) * s / (1 + k * s ^ 2) := by simp only [S, upS]; rw [← hk]; rfl
  obtain ⟨-, S1, -⟩ := gauss_mem k0 k1 s0.le s1
  have S1 : S ≤ 1 := by rw [eS]; exact S1
  have S0 : 0 < S := by rw [eS]; positivity
  have q : 0 ≤ 1 - s ^ 2 := by nlinarith
  have q' : 0 < 1 - k ^ 2 * s ^ 2 := by nlinarith [mul_nonneg k0 s0.le, mul_le_mul k1.le s1 s0.le zero_le_one]
  have e1 : 1 - S ^ 2 = (√(1 - s ^ 2) * √(1 - k ^ 2 * s ^ 2) / (1 + k * s ^ 2)) ^ 2 := by
    rw [div_pow, mul_pow, sq_sqrt q, sq_sqrt q'.le, eS]; field_simp; ring
  have e2 : √(1 - S ^ 2) = √(1 - s ^ 2) * √(1 - k ^ 2 * s ^ 2) / (1 + k * s ^ 2) := by rw [e1]; exact sqrt_sq (by positivity)
  have ed : d₁ = √(1 - k ^ 2 * s ^ 2) := by
    simp only [d₁]; congr 1; rw [b2]; field_simp; ring
  have et : t₁ ^ 2 = a₁ ^ 2 * ((1 - s ^ 2) / s ^ 2) := by simp only [t₁]; rw [mul_pow, div_pow (√(1 - s ^ 2)) s, sq_sqrt q]
  refine ⟨S0, S1, ?_, ?_, ?_⟩
  · rw [e2, ed, eS]; simp only [t₁]; nth_rewrite 1 [ea]; field_simp
  · have f1 : 1 - (1 - b ^ 2 / a ^ 2) * S ^ 2 = ((1 - k * s ^ 2) / (1 + k * s ^ 2)) ^ 2 := by
      have : b ^ 2 / a ^ 2 = (1 - k) ^ 2 / (1 + k) ^ 2 := by rw [ea, eb]; field_simp
      rw [this, eS]; field_simp; ring
    have f2 : 0 < 1 - k * s ^ 2 := by nlinarith
    rw [f1, sqrt_sq (by positivity), et, ea, eb]
    have f3 : a₁ * (1 + k) + a₁ ^ 2 * ((1 - s ^ 2) / s ^ 2) / a₁ = a₁ * (1 + k * s ^ 2) / s ^ 2 := by field_simp; ring
    have f4 : a₁ * (1 - k) + a₁ ^ 2 * ((1 - s ^ 2) / s ^ 2) / a₁ = a₁ * (1 - k * s ^ 2) / s ^ 2 := by field_simp; ring
    rw [f3, f4]; field_simp
  · -- Gauss's transformation, in the scale of `a` and `a₁`
    have scale : ∀ {A B : ℝ}, 0 < A → 0 < B → ∀ φ, J A B φ = 1 / A * J 1 (B / A) φ := fun {A B} hA hB φ => by
      unfold J
      rw [← intervalIntegral.integral_const_mul]
      refine intervalIntegral.integral_congr fun θ _ => ?_
      have : w A B θ = A * w 1 (B / A) θ := by
        unfold w
        rw [show A ^ 2 * cos θ ^ 2 + B ^ 2 * sin θ ^ 2 = A ^ 2 * (1 ^ 2 * cos θ ^ 2 + (B / A) ^ 2 * sin θ ^ 2) by field_simp,
          sqrt_mul (sq_nonneg A), sqrt_sq hA.le]
      rw [this]; field_simp
    have B0 : 0 < b₁ := sqrt_pos.mpr (by positivity)
    obtain ⟨K, hK⟩ : ∃ K, K = √(1 - (b / a) ^ 2) := ⟨_, rfl⟩
    have ba : b / a ≤ 1 := (div_le_one ha).mpr hba
    have ba0 : 0 < b / a := by positivity
    have K2 : K ^ 2 = 1 - (b / a) ^ 2 := by rw [hK]; exact sq_sqrt (by nlinarith)
    have K0 : 0 ≤ K := by rw [hK]; exact sqrt_nonneg _
    have K1 : K < 1 := by nlinarith
    have g := gauss_J k0 k1 K0 K1 (by rw [K2, ea, eb]; field_simp; ring) s0.le s1
    have r1 : √(1 - K ^ 2) = b / a := by rw [K2, show 1 - (1 - (b / a) ^ 2) = (b / a) ^ 2 by ring, sqrt_sq ba0.le]
    have r2 : √(1 - k ^ 2) = b₁ / a₁ := by
      rw [← sqrt_sq (by positivity : 0 ≤ b₁ / a₁)]; congr 1; rw [div_pow, b2]; field_simp
    rw [r1, r2] at g
    rw [scale ha hb, scale A0 B0]
    simp only [S, upS]; rw [← hk, g]
    nth_rewrite 1 [ea]; field_simp

/-- At the bottom, where the two means agree, the integral is `φ/a`: the code starts from `sin` and `cos` of `mean · u`. -/
theorem bottom (ha : 0 < a) (φ : ℝ) : J a a φ = φ / a := by
  have hw : ∀ θ, w a a θ = a := fun θ => by
    unfold w; rw [← mul_add, cos_sq_add_sin_sq, mul_one, sqrt_sq ha.le]
  unfold J; simp only [hw]; rw [intervalIntegral.integral_const, smul_eq_mul]; ring

/-- At the top, where `a = 1`, `t` is `cot φ`, so `sn = 1/√(t² + 1)` and `cn = t sn`. -/
theorem sn_from_cs (s0 : 0 < s) (s1 : s ≤ 1) : 1 / √((√(1 - s ^ 2) / s) ^ 2 + 1) = s ∧ √(1 - s ^ 2) / s * s = √(1 - s ^ 2) := by
  have q : 0 ≤ 1 - s ^ 2 := by nlinarith
  constructor
  · have : (√(1 - s ^ 2) / s) ^ 2 + 1 = (1 / s) ^ 2 := by rw [div_pow, sq_sqrt q]; field_simp; ring
    rw [this, sqrt_sq (by positivity)]; field_simp
  · field_simp

end Down

/-! ### How far a quadrature panel may reach -/

/-- **`reach`**: the panel `[0, L]`, `L = 2(κ|p| − Re p)/(κ² − 1)`, is the one for which the singular point `p` lies on the ellipse
`|z| + |z − L| = κL` about its ends; a shorter one keeps `p` outside. -/
theorem reach {κ x y : ℝ} (hκ : 1 < κ) (hp : x ^ 2 + y ^ 2 ≠ 0) {L : ℝ} (hL : 0 < L) :
    L ≤ 2 * (κ * √(x ^ 2 + y ^ 2) - x) / (κ * κ - 1) ↔ κ * L ≤ √(x ^ 2 + y ^ 2) + √((x - L) ^ 2 + y ^ 2) := by
  have k1 : 0 < κ * κ - 1 := by nlinarith
  obtain ⟨r, hr⟩ : ∃ r, r = √(x ^ 2 + y ^ 2) := ⟨_, rfl⟩
  have r2 : r ^ 2 = x ^ 2 + y ^ 2 := by rw [hr]; exact sq_sqrt (by positivity)
  have r0 : 0 < r := by rw [hr]; exact sqrt_pos.mpr (lt_of_le_of_ne (by positivity) (Ne.symm hp))
  have xr : |x| ≤ r := abs_le_of_sq_le_sq (by nlinarith [sq_nonneg y]) r0.le
  obtain ⟨x1, x2⟩ := abs_le.mp xr
  rw [← hr, le_div_iff₀ k1]
  -- `√((x − L)² + y²) ≥ κL − r`, squared
  have key : (κ * L - r) ^ 2 ≤ (x - L) ^ 2 + y ^ 2 ↔ L * (κ * κ - 1) ≤ 2 * (κ * r - x) := by
    have : (x - L) ^ 2 + y ^ 2 - (κ * L - r) ^ 2 = L * (2 * (κ * r - x) - L * (κ * κ - 1)) := by linear_combination -r2
    constructor
    · intro h
      have : 0 ≤ L * (2 * (κ * r - x) - L * (κ * κ - 1)) := by linarith
      have := nonneg_of_mul_nonneg_right this hL; linarith
    · intro h
      have := mul_nonneg hL.le (sub_nonneg.mpr h); linarith
  rw [← key]
  constructor
  · intro h
    have := le_sqrt_of_sq_le h; linarith
  · intro h
    have h : κ * L - r ≤ √((x - L) ^ 2 + y ^ 2) := by linarith
    rcases le_or_gt 0 (κ * L - r) with h0 | h0
    · exact (le_sqrt h0 (by positivity)).mp h
    · -- `L < r/κ`: then the inequality holds anyway
      rw [key]
      have h1 := mul_le_mul_of_nonneg_right (by linarith : κ * L ≤ r) (by linarith : 0 ≤ κ - 1)
      have h2 := mul_le_mul_of_nonneg_right hκ.le (mul_nonneg hL.le (by linarith : 0 ≤ κ - 1))
      linarith

end GRKitChecks.Radius
