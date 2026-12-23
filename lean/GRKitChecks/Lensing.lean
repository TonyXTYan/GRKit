/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Statics
import SRKitChecks.Roots
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-!
# Finding a ray, and what the observer sees (GRKit `grkit-match`, `grkit-metric/spherical.rs`)

`Patch::image` finds the ray between two radii by bisecting on its impact parameter `b`. That needs the angle swept
to be monotone in `b` on each branch, which the kit tests; it is proved here for SRKit's patch, a gravity patch to
special relativity.
-/

namespace GRKitChecks.Lensing

open Real

section Patch
variable {m : ℝ}

/-- **On the turning branch the sweep falls as `b` grows** (`patch_turning_sweep`), here from the turning point out to
`x = 1/ρ`; `x = 0` is infinity. -/
theorem turning_mono {x b b' : ℝ} (hm : 0 ≤ m) (hb : 2 * m < b) (hbb : b < b') (hx : 0 ≤ x) (hx' : x * (b' - 2 * m) ≤ 1) :
    2 * b' / √((b' - 2 * m) * (b' + 2 * m)) * arcsin √((b' + 2 * m) * (1 - (b' - 2 * m) * x) / (2 * b')) ≤
      2 * b / √((b - 2 * m) * (b + 2 * m)) * arcsin √((b + 2 * m) * (1 - (b - 2 * m) * x) / (2 * b)) := by
  have hb0 : 0 < b := by linarith
  have hb1 : 0 < b' := by linarith
  have p1 : 0 < (b - 2 * m) * (b + 2 * m) := mul_pos (by linarith) (by linarith)
  have p2 : 0 < (b' - 2 * m) * (b' + 2 * m) := mul_pos (by linarith) (by linarith)
  have e : ∀ b : ℝ, 0 < b → (b + 2 * m) * (1 - (b - 2 * m) * x) / (2 * b) =
      (1 / 2 + m / b) * (1 - (b - 2 * m) * x) := fun b hb => by field_simp
  refine mul_le_mul ?_ (arcsin_le_arcsin (sqrt_le_sqrt ?_)) (arcsin_nonneg.mpr (sqrt_nonneg _)) (by positivity)
  · rw [div_le_div_iff₀ (sqrt_pos.mpr p2) (sqrt_pos.mpr p1)]
    refine le_of_sq_le_sq ?_ (by positivity)
    rw [mul_pow (2 * b'), mul_pow (2 * b), sq_sqrt p1.le, sq_sqrt p2.le]
    nlinarith [mul_nonneg (sq_nonneg m) (show 0 ≤ b' ^ 2 - b ^ 2 by nlinarith)]
  · rw [e b' hb1, e b hb0]
    have h1 : m / b' ≤ m / b := div_le_div_of_nonneg_left hm hb0 hbb.le
    have h2 : (b - 2 * m) * x ≤ (b' - 2 * m) * x := mul_le_mul_of_nonneg_right (by linarith) hx
    exact mul_le_mul (by linarith) (by linarith) (by linarith) (by positivity)

/-- **On the direct branch it rises**: every bit of the sweep, `b/√(1 + 4mx + (4m² − b²)x²) dx`, does. -/
theorem between_mono {x₀ x₁ b b' : ℝ} (hb : 0 ≤ b) (hbb : b ≤ b') (h0 : 0 ≤ x₀) (h01 : x₀ ≤ x₁)
    (hQ : 0 < 1 + 4 * m * x₁ + (4 * m * m - b' * b') * x₁ * x₁) (hm : 0 ≤ m) :
    ∫ x in x₀..x₁, b / √(1 + 4 * m * x + (4 * m * m - b * b) * x * x) ≤
      ∫ x in x₀..x₁, b' / √(1 + 4 * m * x + (4 * m * m - b' * b') * x * x) := by
  have hb' := hb.trans hbb
  have f : ∀ b x : ℝ, 1 + 4 * m * x + (4 * m * m - b * b) * x * x = (1 + 2 * m * x) ^ 2 - (b * x) ^ 2 := fun b x => by ring
  have hx1 := h0.trans h01
  have hlt : b' * x₁ < 1 + 2 * m * x₁ := by
    rw [f] at hQ; exact lt_of_pow_lt_pow_left₀ 2 (by positivity) (by linarith)
  have pos : ∀ x ∈ Set.Icc x₀ x₁, 0 < 1 + 4 * m * x + (4 * m * m - b' * b') * x * x := fun x hx => by
    have hx0 := h0.trans hx.1
    have : b' * x < 1 + 2 * m * x := by
      rcases le_total b' (2 * m) with h | h
      · nlinarith
      · nlinarith [hx.2, mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hx.2)]
    rw [f]; nlinarith [mul_nonneg hb' hx0]
  have le : ∀ x, 0 ≤ x → 1 + 4 * m * x + (4 * m * m - b' * b') * x * x ≤ 1 + 4 * m * x + (4 * m * m - b * b) * x * x :=
    fun x hx => by nlinarith [mul_nonneg hx hx, mul_self_le_mul_self hb hbb]
  have ci : ∀ c : ℝ, (∀ x ∈ Set.Icc x₀ x₁, 0 < 1 + 4 * m * x + (4 * m * m - c * c) * x * x) →
      IntervalIntegrable (fun x => c / √(1 + 4 * m * x + (4 * m * m - c * c) * x * x)) MeasureTheory.volume x₀ x₁ :=
    fun c hc => ContinuousOn.intervalIntegrable (by
      rw [Set.uIcc_of_le h01]
      exact continuousOn_const.div (by fun_prop) fun x hx => (sqrt_pos.mpr (hc x hx)).ne')
  refine intervalIntegral.integral_mono_on h01 (ci b fun x hx => (pos x hx).trans_le (le x (h0.trans hx.1))) (ci b' pos)
    fun x hx => ?_
  exact div_le_div₀ hb' hbb (sqrt_pos.mpr (pos x hx)) (sqrt_le_sqrt (le x (h0.trans hx.1)))

/-- **Bisection on a monotone function finds the crossing**: whatever the steps, the angle wanted lies between the
values at the bracket's ends, and any other `b` with that value is in the bracket too. -/
theorem bisect_monotone {f : ℝ → ℝ} {lo hi y : ℝ} (hf : StrictMonoOn f (Set.Icc lo hi)) (h : lo ≤ hi) (h1 : f lo ≤ y)
    (h2 : ¬ f hi ≤ y) (n : ℕ) [DecidablePred fun b => f b ≤ y] {b : ℝ} (hb : b ∈ Set.Icc lo hi) (hy : f b = y) :
    let I := (SRKitChecks.Roots.half fun b => f b ≤ y)^[n] (lo, hi)
    I.1 ≤ b ∧ b ≤ I.2 ∧ I.2 - I.1 = (hi - lo) / 2 ^ n := by
  obtain ⟨a, c, d, e, g⟩ := SRKitChecks.Roots.bisect_bracket (fun b => f b ≤ y) h h1 h2 n
  intro I
  have w : 0 ≤ (hi - lo) / 2 ^ n := div_nonneg (by linarith) (by positivity)
  have hl : I.1 ∈ Set.Icc lo hi := ⟨d, by linarith⟩
  have hr : I.2 ∈ Set.Icc lo hi := ⟨by linarith, e⟩
  refine ⟨(hf.le_iff_le hl hb).mp (by rw [hy]; exact a), ?_, g⟩
  exact ((hf.lt_iff_lt hb hr).mp (by rw [hy]; exact not_le.mp c)).le

end Patch

/-! ### The dark disc and the ring -/

/-- **`dark_disc`, `view`**: with `b = B sin θ`, `B` the largest `b` at the observer, rays inside the angle
`asin(e/B)` have `b < e` and so end on the body. -/
theorem dark_edge {B e θ : ℝ} (hB : 0 < B) (he : 0 ≤ e) (heB : e ≤ B) (h0 : 0 ≤ θ) (h1 : θ ≤ π / 2) :
    B * sin θ < e ↔ θ < arcsin (e / B) := by
  rw [lt_arcsin_iff_sin_lt ⟨by linarith [pi_pos], h1⟩ ⟨by have := div_nonneg he hB.le; linarith, by rw [div_le_one hB]; exact heB⟩,
    lt_div_iff₀ hB, mul_comm]

/-- Inside the photon sphere the rays that get out point away from the hole within `asin(e/B)`, so the shadow's
edge is at `π − asin(e/B)`: more than half the sky. -/
theorem dark_edge_inside {B e θ : ℝ} (hB : 0 < B) (he : 0 ≤ e) (heB : e ≤ B) (h0 : π / 2 ≤ θ) (h1 : θ ≤ π) :
    B * sin θ < e ↔ π - arcsin (e / B) < θ := by
  have h := dark_edge hB he heB (show 0 ≤ π - θ by linarith) (by linarith)
  rw [sin_pi_sub] at h
  rw [h]; constructor <;> intro <;> linarith

/-- `seen_bend`: a source behind the straight line at angle `π − sweep` from the body appears at `θ`; the ring is
where the sweep is exactly `π`, that is where the bend equals `θ`. -/
theorem ring_iff (sweep θ : ℝ) : sweep = π ↔ sweep + θ - π = θ := by constructor <;> intro <;> linarith

/-! ### Ellis's wormhole: `deflection`'s substitution -/

/-- **`Ellis::deflection`**: along `l² + b₀² = b²/sin²ψ` the bend `b dl/(C √(1 − b²/C))`, `C = l² + b₀²`, becomes
`dψ/√(1 − k² sin²ψ)`, `k = b₀/b`: so the sweep is `2K(b₀/b)` (`Elliptic.ellip_k` for the mean that computes it). -/
theorem ellis_sweep {b b₀ ψ : ℝ} (h0 : 0 < b₀) (hb : b₀ < b) (h1 : 0 < ψ) (h2 : ψ < π / 2) :
    let l := fun ψ => √((b / sin ψ) ^ 2 - b₀ ^ 2)
    let C := l ψ ^ 2 + b₀ ^ 2
    ∃ l', HasDerivAt l l' ψ ∧ b / (C * √(1 - b ^ 2 / C)) * -l' = 1 / √(1 - (b₀ / b) ^ 2 * sin ψ ^ 2) := by
  intro l C
  have hb0 : 0 < b := h0.trans hb
  have hs : 0 < sin ψ := sin_pos_of_pos_of_lt_pi h1 (by linarith [pi_pos])
  have hc : 0 < cos ψ := cos_pos_of_mem_Ioo ⟨by linarith [pi_pos], h2⟩
  have hs1 : sin ψ ≤ 1 := sin_le_one ψ
  have hle : b ≤ b / sin ψ := by rw [le_div_iff₀ hs]; nlinarith
  have hp : 0 < (b / sin ψ) ^ 2 - b₀ ^ 2 := by nlinarith
  have hl := sqrt_pos.mpr hp
  have hl2 := sq_sqrt hp.le
  have hC : C = (b / sin ψ) ^ 2 := by simp only [C, l]; rw [hl2]; ring
  have hd := ((((hasDerivAt_const ψ b).div (hasDerivAt_sin ψ) hs.ne').fun_pow 2).sub_const (b₀ ^ 2)).sqrt hp.ne'
  refine ⟨_, hd, ?_⟩
  have e1 : √(1 - b ^ 2 / C) = cos ψ := by
    rw [hC, show 1 - b ^ 2 / (b / sin ψ) ^ 2 = cos ψ ^ 2 by rw [cos_sq']; field_simp]; exact sqrt_sq hc.le
  have e2 : √(1 - (b₀ / b) ^ 2 * sin ψ ^ 2) = sin ψ / b * √((b / sin ψ) ^ 2 - b₀ ^ 2) := by
    rw [← sqrt_sq (show 0 ≤ sin ψ / b by positivity), ← sqrt_mul (sq_nonneg _)]; congr 1
    field_simp
  rw [e1, e2, hC]
  simp only [Pi.div_apply]
  generalize √((b / sin ψ) ^ 2 - b₀ ^ 2) = q at *
  push_cast; field_simp; ring

end GRKitChecks.Lensing
