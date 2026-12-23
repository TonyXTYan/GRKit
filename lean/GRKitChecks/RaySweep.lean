/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts
import PhysLibRelativity.GR.SchwarzschildRadialNull

/-!
# GRKit's light rays between two static points: only one of each order

`grkit-arrival` decides whether light has arrived through a Schwarzschild field by bracketing the ray
that sweeps the asked-for azimuth. Its documentation proves that the bracket holds *a* ray and lists what
is left: "Assumed (checked in GRKit's tests, not proved): that ray is the only one of its order, that is,
the sweep is monotone in the impact parameter on each branch." `grkit-schwarzschild` bisects on the same
premise. This file proves it, for ends outside the photon sphere (`r > 3m`), which is the code's domain.

**Why it is true.** With `b² = r_p³/(r_p - 2m)` and `y = r_p/r`, the azimuth from the periapsis out to `r` is

  `φ = ∫_{r_p/r}^1 dy / √(1 - y² - ε (1 - y³))`,  `ε = 2m/r_p`.

Lower the periapsis: the range of `y` grows, and `ε` grows, which shrinks the root and raises the integrand
at every `y`. Both push the sweep up. No derivative of an elliptic integral is needed. On the branch that
does not turn, `dφ/dr = b/√(r Q)` rises with `b` at every `r`.

* `sweepTurning_strictAnti`, `sweepDirect_strictMono` : the two monotonicities.
* `ray_unique` : over both branches together, two rays with the same sweep are the same ray.
* `legCode_eq` : the integral the code evaluates (its substitution `r = r_p + σ²(r_e - r_p)`, with `W`) is
  this `φ`; `cubic_factor`, `W_pos` : its factorisation and that nothing vanishes.
* `periapsis_root`, `periapsis_gt`, `periapsis_above`, `periapsis_unique` : the closed-form periapsis in
  `Roots::new`.
* `sweep_integrand_null` : `b/√(r Q)` is `dφ/dr` of a null geodesic.

Units `G = c = 1`. The interval arithmetic of the crate is in `CertifiedArrival.lean`.
-/

namespace GRKitChecks.RaySweep

open Real MeasureTheory intervalIntegral Set PhysLibRelativity.GR

/-! ### The integrand -/

/-- `dφ/dy` for a ray turning at `r_p`, with `y = r_p/r` and `ε = 2m/r_p`. -/
noncomputable def turnIntegrand (ε y : ℝ) : ℝ := 1 / √(1 - y ^ 2 - ε * (1 - y ^ 3))

lemma turn_factor (ε y : ℝ) :
    1 - y ^ 2 - ε * (1 - y ^ 3) = (1 - y) * (1 + y - ε * (1 + y + y ^ 2)) := by ring

/-- Outside the photon sphere (`ε < 2/3`) the second factor stays away from zero. -/
lemma turn_second_ge {ε y : ℝ} (hε : ε < 2 / 3) (h0 : 0 ≤ y) (h1 : y ≤ 1) :
    2 / 3 - ε ≤ 1 + y - ε * (1 + y + y ^ 2) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h1) (by linarith : (0 : ℝ) ≤ 1 + 2 * y),
    mul_nonneg (sub_pos.mpr hε).le (by positivity : 0 ≤ y + y ^ 2)]

lemma turn_radicand_pos {ε y : ℝ} (hε : ε < 2 / 3) (h0 : 0 ≤ y) (h1 : y < 1) :
    0 < 1 - y ^ 2 - ε * (1 - y ^ 3) := by
  rw [turn_factor]
  exact mul_pos (by linarith) (lt_of_lt_of_le (by linarith) (turn_second_ge hε h0 h1.le))

lemma turnIntegrand_nonneg (ε y : ℝ) : 0 ≤ turnIntegrand ε y := by unfold turnIntegrand; positivity

lemma turnIntegrand_pos {ε y : ℝ} (hε : ε < 2 / 3) (h0 : 0 ≤ y) (h1 : y < 1) :
    0 < turnIntegrand ε y := by
  unfold turnIntegrand
  have := turn_radicand_pos hε h0 h1
  positivity

/-- More mass per periapsis bends more, at every `y`. -/
lemma turnIntegrand_mono {ε₁ ε₂ y : ℝ} (h : ε₁ ≤ ε₂) (hε : ε₂ < 2 / 3) (h0 : 0 ≤ y) (h1 : y ≤ 1) :
    turnIntegrand ε₁ y ≤ turnIntegrand ε₂ y := by
  rcases h1.eq_or_lt with rfl | h1
  · simp [turnIntegrand]
  unfold turnIntegrand
  have h2 := turn_radicand_pos hε h0 h1
  have hy3 : y ^ 3 ≤ 1 := pow_le_one₀ h0 h1.le
  apply one_div_le_one_div_of_le (sqrt_pos.mpr h2)
  apply sqrt_le_sqrt
  nlinarith

lemma turnIntegrand_le {ε y : ℝ} (hε : ε < 2 / 3) (h0 : 0 ≤ y) (h1 : y < 1) :
    turnIntegrand ε y ≤ 1 / √(2 / 3 - ε) * (1 - y) ^ (-(1 / 2) : ℝ) := by
  have hδ : 0 < 2 / 3 - ε := by linarith
  have hy : 0 < 1 - y := by linarith
  rw [rpow_neg hy.le, ← sqrt_eq_rpow, ← one_div, one_div_mul_one_div, ← sqrt_mul hδ.le]
  unfold turnIntegrand
  apply one_div_le_one_div_of_le (sqrt_pos.mpr (by positivity))
  apply sqrt_le_sqrt
  rw [turn_factor, mul_comm]
  exact mul_le_mul_of_nonneg_left (turn_second_ge hε h0 h1.le) hy.le

/-- The end singularity at the periapsis is integrable. -/
lemma turnIntegrand_integrable {ε y₀ : ℝ} (hε : ε < 2 / 3) (h0 : 0 ≤ y₀) (h1 : y₀ ≤ 1) :
    IntervalIntegrable (turnIntegrand ε) volume y₀ 1 := by
  have hg : IntervalIntegrable (fun y : ℝ => 1 / √(2 / 3 - ε) * (1 - y) ^ (-(1 / 2) : ℝ)) volume y₀ 1 := by
    have h := (intervalIntegrable_rpow' (a := 1 - y₀) (b := 1 - 1) (r := (-(1 / 2) : ℝ))
      (by norm_num)).comp_sub_left 1
    simp only [sub_sub_cancel] at h
    exact h.const_mul _
  refine hg.mono_fun ?_ ?_
  · refine Measurable.aestronglyMeasurable ?_
    unfold turnIntegrand
    fun_prop
  · rw [uIoc_of_le h1]
    have hne : ∀ᵐ y ∂(volume.restrict (Ioc y₀ 1)), y ≠ 1 :=
      ae_restrict_of_ae (Measure.ae_ne volume 1)
    filter_upwards [ae_restrict_mem measurableSet_Ioc, hne] with y hy hy1
    have hlt : y < 1 := lt_of_le_of_ne hy.2 hy1
    rw [norm_of_nonneg (turnIntegrand_nonneg _ _), norm_of_nonneg (by
      have : 0 ≤ 1 - y := by linarith
      positivity)]
    exact turnIntegrand_le hε (h0.trans hy.1.le) hlt

/-! ### Turning rays -/

/-- Azimuth from the periapsis `r_p` out to `r`. -/
noncomputable def sweepTurning (m rp r : ℝ) : ℝ := ∫ y in (rp / r)..1, turnIntegrand (2 * m / rp) y

lemma eps_lt {m rp : ℝ} (hrp0 : 0 < rp) (hrp : 3 * m < rp) : 2 * m / rp < 2 / 3 := by
  rw [div_lt_iff₀ hrp0]; linarith

/-- **The sweep falls as the periapsis rises.** -/
theorem sweepTurning_strictAnti {m r : ℝ} (hm : 0 ≤ m) :
    StrictAntiOn (fun rp => sweepTurning m rp r) (Ioc (3 * m) r) := by
  rintro p₁ ⟨h1, h1r⟩ p₂ ⟨h2, h2r⟩ hlt
  have hp1 : 0 < p₁ := by linarith
  have hp2 : 0 < p₂ := by linarith
  have hr : 0 < r := by linarith
  have hε1 := eps_lt hp1 h1
  have hε2 := eps_lt hp2 h2
  have hε : 2 * m / p₂ ≤ 2 * m / p₁ := by gcongr
  have hy1 : 0 ≤ p₁ / r := by positivity
  have hy2 : 0 ≤ p₂ / r := by positivity
  have hy12 : p₁ / r < p₂ / r := by gcongr
  have hy21 : p₂ / r ≤ 1 := (div_le_one hr).mpr h2r
  simp only [sweepTurning]
  have hint1 := turnIntegrand_integrable hε1 hy1 (hy12.le.trans hy21)
  have hintA : IntervalIntegrable (turnIntegrand (2 * m / p₁)) volume (p₁ / r) (p₂ / r) :=
    hint1.mono_set (by rw [uIcc_of_le hy12.le, uIcc_of_le (hy12.le.trans hy21)]; exact Icc_subset_Icc_right hy21)
  have hintB := turnIntegrand_integrable hε1 hy2 hy21
  rw [← integral_add_adjacent_intervals hintA hintB]
  have hA : 0 < ∫ y in (p₁ / r)..(p₂ / r), turnIntegrand (2 * m / p₁) y :=
    intervalIntegral_pos_of_pos_on hintA
      (fun y hy => turnIntegrand_pos hε1 (hy1.trans hy.1.le) (lt_of_lt_of_le hy.2 hy21)) hy12
  have hB : ∫ y in (p₂ / r)..1, turnIntegrand (2 * m / p₂) y ≤
      ∫ y in (p₂ / r)..1, turnIntegrand (2 * m / p₁) y :=
    integral_mono_on hy21 (turnIntegrand_integrable hε2 hy2 hy21) hintB
      fun y hy => turnIntegrand_mono hε hε1 (hy2.trans hy.1) hy.2
  linarith

/-- A ray that turns at the end itself sweeps nothing on that leg. -/
lemma sweepTurning_self {m r : ℝ} (hr : r ≠ 0) : sweepTurning m r r = 0 := by
  rw [sweepTurning, div_self hr, integral_same]

/-- The whole ray, in to the periapsis and out again. -/
noncomputable def turningTotal (m near far rp : ℝ) : ℝ := sweepTurning m rp near + sweepTurning m rp far

theorem turningTotal_strictAnti {m near far : ℝ} (hm : 0 ≤ m) (h : near ≤ far) :
    StrictAntiOn (turningTotal m near far) (Ioc (3 * m) near) := fun _ h₁ _ h₂ hlt =>
  add_lt_add (sweepTurning_strictAnti hm h₁ h₂ hlt)
    (sweepTurning_strictAnti hm ⟨h₁.1, h₁.2.trans h⟩ ⟨h₂.1, h₂.2.trans h⟩ hlt)

/-! ### Rays that do not turn -/

/-- `Q = r³ - b² r + 2m b²`. -/
def cubicQ (m b r : ℝ) : ℝ := r ^ 3 - b ^ 2 * r + 2 * m * b ^ 2

/-- Azimuth along a leg from `near` to `far` on which `r` rises throughout: `sweep_between`. -/
noncomputable def sweepDirect (m near far b : ℝ) : ℝ := ∫ r in near..far, b / √(r * cubicQ m b r)

/-- The impact parameter squared of the ray that turns at `r`. -/
noncomputable def edgeSq (m r : ℝ) : ℝ := r ^ 3 / (r - 2 * m)

/-- `Q` is positive outside `near` for every `b` below the grazing one. -/
lemma cubicQ_pos {m near b r : ℝ} (hn0 : 0 < near) (hn : 3 * m < near)
    (hb : b ^ 2 < edgeSq m near) (hr : near ≤ r) : 0 < cubicQ m b r := by
  have h2 : 0 < near - 2 * m := by linarith
  have hr2 : 0 < r - 2 * m := by linarith
  have hb' : b ^ 2 * (near - 2 * m) < near ^ 3 := by rwa [edgeSq, lt_div_iff₀ h2] at hb
  -- r³/(r - 2m) rises beyond 3m
  have hmono : near ^ 3 * (r - 2 * m) ≤ r ^ 3 * (near - 2 * m) := by
    have e : r ^ 3 * (near - 2 * m) - near ^ 3 * (r - 2 * m) =
        (r - near) * (r * near * (r + near) - 2 * m * (r ^ 2 + r * near + near ^ 2)) := by ring
    have h3 : 0 ≤ r * near * (r + near) - 2 * m * (r ^ 2 + r * near + near ^ 2) := by
      have hr0 : 0 < r := by linarith
      have : 2 * m * (r ^ 2 + r * near + near ^ 2) ≤ 2 / 3 * near * (r ^ 2 + r * near + near ^ 2) := by
        exact mul_le_mul_of_nonneg_right (by linarith) (by positivity)
      have e2 : r * near * (r + near) - 2 / 3 * near * (r ^ 2 + r * near + near ^ 2) =
          near / 3 * ((r - near) * (r + 2 * near)) := by ring
      have : 0 ≤ near / 3 * ((r - near) * (r + 2 * near)) := by
        have : 0 ≤ r - near := by linarith
        positivity
      linarith
    nlinarith [mul_nonneg (sub_nonneg.mpr hr) h3]
  have h4 : 0 < (near - 2 * m) * cubicQ m b r := by
    have e : (near - 2 * m) * cubicQ m b r =
        r ^ 3 * (near - 2 * m) - b ^ 2 * (near - 2 * m) * (r - 2 * m) := by unfold cubicQ; ring
    have := mul_lt_mul_of_pos_right hb' hr2
    rw [e]; linarith
  exact (mul_pos_iff_of_pos_left h2).mp h4

/-- At each `r`, `dφ/dr` rises with `b`. -/
lemma direct_integrand_lt {m near b₁ b₂ r : ℝ} (hn0 : 0 < near) (hn : 3 * m < near)
    (h0 : 0 ≤ b₁) (hlt : b₁ < b₂) (hb : b₂ ^ 2 < edgeSq m near) (hr : near ≤ r) :
    b₁ / √(r * cubicQ m b₁ r) < b₂ / √(r * cubicQ m b₂ r) := by
  have hr0 : 0 < r := by linarith
  have hsq : b₁ ^ 2 ≤ b₂ ^ 2 := by gcongr
  have hQ1 := cubicQ_pos hn0 hn (lt_of_le_of_lt hsq hb) hr
  have hQ2 := cubicQ_pos hn0 hn hb hr
  have hle : cubicQ m b₂ r ≤ cubicQ m b₁ r := by
    unfold cubicQ; nlinarith [mul_nonneg (sub_nonneg.mpr hsq) (by linarith : 0 ≤ r - 2 * m)]
  have hs2 : 0 < √(r * cubicQ m b₂ r) := sqrt_pos.mpr (mul_pos hr0 hQ2)
  calc b₁ / √(r * cubicQ m b₁ r) ≤ b₁ / √(r * cubicQ m b₂ r) := by gcongr
    _ < b₂ / √(r * cubicQ m b₂ r) := by gcongr

lemma direct_continuousOn {m near far b : ℝ} (hn0 : 0 < near) (hn : 3 * m < near)
    (hb : b ^ 2 < edgeSq m near) :
    ContinuousOn (fun r => b / √(r * cubicQ m b r)) (Icc near far) := by
  refine ContinuousOn.div continuousOn_const ?_ fun r hr => ?_
  · unfold cubicQ; fun_prop
  · exact (sqrt_pos.mpr (mul_pos (by linarith [hr.1]) (cubicQ_pos hn0 hn hb hr.1))).ne'

/-- **The sweep rises with the impact parameter** on the branch that does not turn. -/
theorem sweepDirect_strictMono {m near far : ℝ} (hn0 : 0 < near) (hn : 3 * m < near)
    (hnf : near < far) : StrictMonoOn (sweepDirect m near far) {b | 0 ≤ b ∧ b ^ 2 < edgeSq m near} := by
  rintro b₁ ⟨h0, hb1⟩ b₂ ⟨_, hb2⟩ hlt
  exact integral_lt_integral_of_continuousOn_of_le_of_exists_lt hnf
    (direct_continuousOn hn0 hn hb1) (direct_continuousOn hn0 hn hb2)
    (fun r hr => (direct_integrand_lt hn0 hn h0 hlt hb2 hr.1.le).le)
    ⟨near, left_mem_Icc.mpr hnf.le, direct_integrand_lt hn0 hn h0 hlt hb2 le_rfl⟩

/-! ### The two branches meet at the grazing ray -/

lemma eps_edge {m near : ℝ} (hn0 : 0 < near) (h2 : 2 * m < near) :
    1 - 2 * m / near = near ^ 2 / edgeSq m near := by
  have : near - 2 * m ≠ 0 := by linarith
  unfold edgeSq; field_simp

/-- In `y = near/r` the integrand of the direct leg. -/
lemma direct_subst {m near b r : ℝ} (hn0 : 0 < near) (hr : 0 < r) (hb : 0 < b) (hQ : 0 < cubicQ m b r) :
    b / √(r * cubicQ m b r) =
      1 / √(near ^ 2 / b ^ 2 - (near / r) ^ 2 + 2 * m / near * (near / r) ^ 3) * (near / r ^ 2) := by
  have hrad : near ^ 2 / b ^ 2 - (near / r) ^ 2 + 2 * m / near * (near / r) ^ 3 =
      (r * cubicQ m b r) * (near / (b * r ^ 2)) ^ 2 := by
    unfold cubicQ; field_simp
  have hs : 0 < √(r * cubicQ m b r) := sqrt_pos.mpr (mul_pos hr hQ)
  rw [hrad, sqrt_mul (mul_pos hr hQ).le, sqrt_sq (by positivity)]
  field_simp

lemma sweepDirect_eq {m near far b : ℝ} (hn0 : 0 < near) (hn : 3 * m < near)
    (hnf : near ≤ far) (hb0 : 0 < b) (hb : b ^ 2 < edgeSq m near) :
    sweepDirect m near far b =
      ∫ y in (near / far)..1, 1 / √(near ^ 2 / b ^ 2 - y ^ 2 + 2 * m / near * y ^ 3) := by
  have hpos : ∀ r ∈ uIcc near far, 0 < r := fun r hr => by
    rw [uIcc_of_le hnf] at hr; linarith [hr.1]
  have hQ : ∀ r ∈ uIcc near far, 0 < cubicQ m b r := fun r hr => by
    rw [uIcc_of_le hnf] at hr; exact cubicQ_pos hn0 hn hb hr.1
  have hderiv : ∀ r ∈ uIcc near far, HasDerivAt (fun r => near / r) (-(near / r ^ 2)) r := fun r hr => by
    have h := (hasDerivAt_const r near).div (hasDerivAt_id' r) (hpos r hr).ne'
    refine h.congr_deriv ?_
    ring
  have hcont : ContinuousOn (fun r : ℝ => -(near / r ^ 2)) (uIcc near far) := by
    have h2 : ContinuousOn (fun r : ℝ => r ^ 2) (uIcc near far) := (continuous_pow 2).continuousOn
    exact (ContinuousOn.div continuousOn_const h2 fun r hr => (pow_pos (hpos r hr) 2).ne').neg
  have hrad : ∀ r ∈ uIcc near far,
      0 < near ^ 2 / b ^ 2 - (near / r) ^ 2 + 2 * m / near * (near / r) ^ 3 := fun r hr => by
    have hr0 := hpos r hr
    have : near ^ 2 / b ^ 2 - (near / r) ^ 2 + 2 * m / near * (near / r) ^ 3 =
        (r * cubicQ m b r) * (near / (b * r ^ 2)) ^ 2 := by unfold cubicQ; field_simp
    rw [this]
    have := hQ r hr
    positivity
  have hg : ContinuousOn (fun y => 1 / √(near ^ 2 / b ^ 2 - y ^ 2 + 2 * m / near * y ^ 3))
      ((fun r => near / r) '' uIcc near far) := by
    refine ContinuousOn.div continuousOn_const (by fun_prop) ?_
    rintro y ⟨r, hr, rfl⟩
    exact (sqrt_pos.mpr (hrad r hr)).ne'
  have h := integral_comp_mul_deriv' hderiv hcont hg
  rw [div_self hn0.ne', integral_symm (near / far) 1, ← neg_eq_iff_eq_neg, ← intervalIntegral.integral_neg] at h
  rw [← h, sweepDirect]
  refine integral_congr fun r hr => ?_
  simp only [Function.comp]
  rw [direct_subst hn0 (hpos r hr) hb0 (hQ r hr)]
  ring

/-- Every ray that does not turn sweeps less than the grazing ray, which turns at the nearer end. -/
theorem sweepDirect_lt_grazing {m near far b : ℝ} (hn0 : 0 < near) (hn : 3 * m < near)
    (hnf : near < far) (hb0 : 0 ≤ b) (hb : b ^ 2 < edgeSq m near) :
    sweepDirect m near far b < sweepTurning m near far := by
  -- compare with a larger impact parameter still below the edge
  have hE : 0 < edgeSq m near := lt_of_le_of_lt (sq_nonneg b) hb
  obtain ⟨b', hbb', hb'⟩ : ∃ b', b < b' ∧ b' ^ 2 < edgeSq m near := by
    refine ⟨(b + √(edgeSq m near)) / 2, ?_, ?_⟩
    · have := lt_sqrt_of_sq_lt hb; linarith
    · have h1 := lt_sqrt_of_sq_lt hb
      have h2 := sq_sqrt hE.le
      have : (b + √(edgeSq m near)) / 2 < √(edgeSq m near) := by linarith
      calc ((b + √(edgeSq m near)) / 2) ^ 2 < √(edgeSq m near) ^ 2 := by gcongr
        _ = _ := h2
  have hb'0 : 0 < b' := lt_of_le_of_lt hb0 hbb'
  refine lt_of_lt_of_le (sweepDirect_strictMono hn0 hn hnf ⟨hb0, hb⟩ ⟨hb'0.le, hb'⟩ hbb') ?_
  have hε := eps_lt hn0 hn
  have hfar : 0 < far := by linarith
  have hy0 : 0 ≤ near / far := by positivity
  have hy1 : near / far ≤ 1 := (div_le_one hfar).mpr hnf.le
  have hk : 1 - 2 * m / near < near ^ 2 / b' ^ 2 := by
    rw [eps_edge hn0 (by linarith)]; gcongr
  have hrad : ∀ y, 0 ≤ y → y ≤ 1 → 0 < near ^ 2 / b' ^ 2 - y ^ 2 + 2 * m / near * y ^ 3 := by
    intro y h0 h1
    have : 0 ≤ 1 - y ^ 2 - 2 * m / near * (1 - y ^ 3) := by
      rcases h1.eq_or_lt with rfl | h1
      · simp
      · exact (turn_radicand_pos hε h0 h1).le
    nlinarith
  rw [sweepDirect_eq hn0 hn hnf.le hb'0 hb', sweepTurning]
  refine integral_mono_on_of_le_Ioo hy1 ?_ (turnIntegrand_integrable hε hy0 hy1) fun y hy => ?_
  · refine ContinuousOn.intervalIntegrable ?_
    rw [uIcc_of_le hy1]
    exact ContinuousOn.div continuousOn_const (by fun_prop) fun y hy =>
      (sqrt_pos.mpr (hrad y (hy0.trans hy.1) hy.2)).ne'
  · have h0 := hy0.trans hy.1.le
    unfold turnIntegrand
    apply one_div_le_one_div_of_le (sqrt_pos.mpr (turn_radicand_pos hε h0 hy.2))
    apply sqrt_le_sqrt
    linarith

/-- A ray between static points at `near < far`, both outside the photon sphere: it either turns at a
periapsis or does not. -/
inductive Ray (m near : ℝ)
  | turning (rp : ℝ) (h : rp ∈ Ioc (3 * m) near)
  | direct (b : ℝ) (h : 0 ≤ b ∧ b ^ 2 < edgeSq m near)

/-- The azimuth it sweeps. -/
noncomputable def Ray.sweep {m near : ℝ} (far : ℝ) : Ray m near → ℝ
  | .turning rp _ => turningTotal m near far rp
  | .direct b _ => sweepDirect m near far b

/-- **One ray per sweep.** The images of successive orders sweep `Δφ`, `2π - Δφ`, `2π + Δφ`, …; each of those
is swept by at most one ray, so the ray the code brackets is the ray. -/
theorem ray_unique {m near far : ℝ} (hm : 0 ≤ m) (hn0 : 0 < near) (hn : 3 * m < near) (hnf : near < far) :
    Function.Injective (Ray.sweep far : Ray m near → ℝ) := by
  have cross : ∀ (rp b : ℝ), rp ∈ Ioc (3 * m) near → (0 ≤ b ∧ b ^ 2 < edgeSq m near) →
      sweepDirect m near far b < turningTotal m near far rp := fun rp b hrp hb => by
    refine lt_of_lt_of_le (sweepDirect_lt_grazing hn0 hn hnf hb.1 hb.2) ?_
    have := (turningTotal_strictAnti hm hnf.le).antitoneOn hrp ⟨hn, le_rfl⟩ hrp.2
    simpa only [turningTotal, sweepTurning_self hn0.ne', zero_add] using this
  rintro (⟨p₁, h₁⟩ | ⟨b₁, h₁⟩) (⟨p₂, h₂⟩ | ⟨b₂, h₂⟩) h <;> simp only [Ray.sweep] at h
  · obtain rfl := (turningTotal_strictAnti hm hnf.le).injOn h₁ h₂ h; rfl
  · exact absurd h (cross p₁ b₂ h₁ h₂).ne'
  · exact absurd h (cross p₂ b₁ h₂ h₁).ne
  · obtain rfl := (sweepDirect_strictMono hn0 hn hnf).injOn h₁ h₂ h; rfl

/-- The hypotheses are met: a hole of mass 1 seen between radii 4 and 10. -/
example : Function.Injective (Ray.sweep 10 : Ray 1 4 → ℝ) :=
  ray_unique (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-! ### The integral as the code writes it -/

/-- `W = s²(r + 2r_p) + 2r_p²(r_p - 3m)/(r_p - 2m)`, `s² = r - r_p`. -/
noncomputable def codeW (m rp r : ℝ) : ℝ :=
  (r - rp) * (r + 2 * rp) + 2 * rp ^ 2 * (rp - 3 * m) / (rp - 2 * m)

/-- `r³ - b² r + 2m b² = (r - r_p) W` when `b² = r_p³/(r_p - 2m)`. -/
theorem cubic_factor {m rp : ℝ} (h : rp - 2 * m ≠ 0) {b : ℝ} (hb : b ^ 2 = edgeSq m rp) (r : ℝ) :
    cubicQ m b r = (r - rp) * codeW m rp r := by
  unfold cubicQ codeW; rw [hb, edgeSq]; field_simp; ring

lemma W_pos {m rp r : ℝ} (h0 : 0 < rp) (hrp : 3 * m < rp) (hr : rp ≤ r) :
    0 < codeW m rp r := by
  have h2 : 0 < rp - 2 * m := by linarith
  have h3 : 0 < rp - 3 * m := by linarith
  have h4 : 0 ≤ r - rp := by linarith
  have h5 : 0 < r := by linarith
  unfold codeW; positivity

/-- `leg_from_periapsis` with `time = false`: `dφ = 2b √(r_e - r_p) dσ/(√r √W)`, `r = r_p + σ²(r_e - r_p)`. -/
noncomputable def legCode (m rp re : ℝ) : ℝ :=
  ∫ σ in (0 : ℝ)..1, 2 * √(edgeSq m rp) * √(re - rp) /
    (√(rp + σ ^ 2 * (re - rp)) * √(codeW m rp (rp + σ ^ 2 * (re - rp))))

/-- The two integrands agree under `y = r_p/r`, `r = r_p + σ²(r_e - r_p)`. -/
lemma leg_pointwise {m rp re σ r : ℝ} (h0 : 0 < rp) (hrp : 3 * m < rp) (hre : rp < re) (hσ : 0 < σ)
    (hrσ : r = rp + σ ^ 2 * (re - rp)) :
    2 * √(edgeSq m rp) * √(re - rp) / (√r * √(codeW m rp r)) =
      turnIntegrand (2 * m / rp) (rp / r) * (rp * (2 * σ * (re - rp)) / r ^ 2) := by
  have hd : 0 < re - rp := by linarith
  have h2 : 0 < rp - 2 * m := by linarith
  have hE : 0 < edgeSq m rp := by unfold edgeSq; positivity
  have hσr : (re - rp) * σ ^ 2 = r - rp := by rw [hrσ]; ring
  have hrr : rp < r := by nlinarith [mul_pos hd (pow_pos hσ 2)]
  have hr : 0 < r := h0.trans hrr
  have hW := W_pos h0 hrp hrr.le
  have hrad : 1 - (rp / r) ^ 2 - 2 * m / rp * (1 - (rp / r) ^ 3) =
      (re - rp) * (r * codeW m rp r) * (σ * rp / r ^ 2) ^ 2 / edgeSq m rp := by
    have : (re - rp) * (r * codeW m rp r) * (σ * rp / r ^ 2) ^ 2 =
        (r - rp) * codeW m rp r * rp ^ 2 / r ^ 3 := by
      rw [← hσr]; field_simp
    rw [this, codeW, edgeSq]
    field_simp
    ring
  unfold turnIntegrand
  rw [hrad, sqrt_div (by positivity), sqrt_mul (by positivity), sqrt_sq (by positivity),
    sqrt_mul hd.le, sqrt_mul hr.le]
  have e1 := sqrt_pos.mpr hE
  have e2 := sqrt_pos.mpr hd
  have e3 := sqrt_pos.mpr hr
  have e4 := sqrt_pos.mpr hW
  have e5 := sq_sqrt hd.le
  field_simp
  rw [e5]

/-- The code's integral is the sweep of this file. -/
theorem legCode_eq {m rp re : ℝ} (h0 : 0 < rp) (hrp : 3 * m < rp) (hre : rp < re) :
    legCode m rp re = sweepTurning m rp re := by
  have hd : 0 < re - rp := by linarith
  have hre0 : 0 < re := by linarith
  have h2 : 0 < rp - 2 * m := by linarith
  have hE : 0 < edgeSq m rp := by unfold edgeSq; positivity
  set ρ : ℝ → ℝ := fun σ => rp + σ ^ 2 * (re - rp) with hρ
  have hρpos : ∀ σ, 0 < ρ σ := fun σ => by simp only [hρ]; positivity
  have hderiv : ∀ σ, HasDerivAt (fun σ => rp / ρ σ) (-(rp * (2 * σ * (re - rp)) / ρ σ ^ 2)) σ := fun σ => by
    have h1 : HasDerivAt ρ (2 * σ * (re - rp)) σ := by
      have := (((hasDerivAt_id' σ).pow 2).mul_const (re - rp)).const_add rp
      refine this.congr_deriv ?_
      simp
    refine ((hasDerivAt_const σ rp).div h1 (hρpos σ).ne').congr_deriv ?_
    ring
  have hρc : Continuous ρ := continuous_const.add ((continuous_pow 2).mul continuous_const)
  have key := fun σ (hσ : 0 < σ) => leg_pointwise h0 hrp hre hσ (r := ρ σ) rfl
  have hε := eps_lt h0 hrp
  have hy0 : 0 ≤ rp / re := by positivity
  have hy1 : rp / re ≤ 1 := (div_le_one hre0).mpr hre.le
  have hρle : ∀ σ ∈ Icc (0 : ℝ) 1, rp ≤ ρ σ ∧ ρ σ ≤ re := fun σ hσ => by
    have h1 : σ ^ 2 ≤ 1 := pow_le_one₀ hσ.1 hσ.2
    simp only [hρ]
    constructor <;> nlinarith [mul_nonneg (sq_nonneg σ) hd.le]
  have himg : (fun σ => rp / ρ σ) '' uIcc 0 1 ⊆ Icc (rp / re) 1 := by
    rintro _ ⟨σ, hσ, rfl⟩
    rw [uIcc_of_le zero_le_one] at hσ
    obtain ⟨h1, h3⟩ := hρle σ hσ
    exact ⟨div_le_div_of_nonneg_left h0.le (hρpos σ) h3, (div_le_one (hρpos σ)).mpr h1⟩
  have hcont : ContinuousOn (turnIntegrand (2 * m / rp))
      ((fun σ => rp / ρ σ) '' Ioo (min 0 1) (max 0 1)) := by
    rw [min_eq_left zero_le_one, max_eq_right zero_le_one]
    refine ContinuousOn.div continuousOn_const (by fun_prop) ?_
    rintro _ ⟨σ, hσ, rfl⟩
    refine (sqrt_pos.mpr (turn_radicand_pos hε (div_pos h0 (hρpos σ)).le ?_)).ne'
    rw [div_lt_one (hρpos σ)]
    simp only [hρ]
    nlinarith [mul_pos (pow_pos hσ.1 2) hd]
  have hcode : ContinuousOn (fun σ => 2 * √(edgeSq m rp) * √(re - rp) /
      (√(ρ σ) * √(codeW m rp (ρ σ)))) (uIcc 0 1) := by
    refine ContinuousOn.div continuousOn_const ?_ fun σ hσ => ?_
    · have hWc : Continuous fun σ => codeW m rp (ρ σ) :=
        ((hρc.sub continuous_const).mul (hρc.add continuous_const)).add continuous_const
      exact ((continuous_sqrt.comp hρc).mul (continuous_sqrt.comp hWc)).continuousOn
    · rw [uIcc_of_le zero_le_one] at hσ
      exact (mul_pos (sqrt_pos.mpr (hρpos σ))
        (sqrt_pos.mpr (W_pos h0 hrp (hρle σ hσ).1))).ne'
  have hg1 : IntegrableOn (turnIntegrand (2 * m / rp)) ((fun σ => rp / ρ σ) '' uIcc 0 1) volume :=
    ((intervalIntegrable_iff_integrableOn_Icc_of_le hy1).mp
      (turnIntegrand_integrable hε hy0 hy1)).mono_set himg
  have hae : ∀ᵐ σ ∂(volume.restrict (uIcc (0 : ℝ) 1)),
      -(2 * √(edgeSq m rp) * √(re - rp) / (√(ρ σ) * √(codeW m rp (ρ σ)))) =
        (turnIntegrand (2 * m / rp) ∘ fun σ => rp / ρ σ) σ *
          -(rp * (2 * σ * (re - rp)) / ρ σ ^ 2) := by
    have hne : ∀ᵐ σ ∂(volume.restrict (uIcc (0 : ℝ) 1)), σ ≠ 0 :=
      ae_restrict_of_ae (Measure.ae_ne volume 0)
    filter_upwards [ae_restrict_mem measurableSet_uIcc, hne] with σ hσ hσ0
    rw [uIcc_of_le zero_le_one] at hσ
    rw [key σ (lt_of_le_of_ne hσ.1 (Ne.symm hσ0)), Function.comp, mul_neg]
  have hg2 : IntegrableOn (fun σ => (turnIntegrand (2 * m / rp) ∘ fun σ => rp / ρ σ) σ *
      -(rp * (2 * σ * (re - rp)) / ρ σ ^ 2)) (uIcc 0 1) volume :=
    (hcode.neg.integrableOn_compact isCompact_uIcc).congr hae
  have h := integral_comp_mul_deriv''' (f := fun σ => rp / ρ σ)
    (fun σ _ => (hderiv σ).continuousAt.continuousWithinAt)
    (fun σ _ => (hderiv σ).hasDerivWithinAt) hcont hg1 hg2
  have e0 : rp / ρ 0 = 1 := by
    simp only [hρ]; rw [zero_pow two_ne_zero, zero_mul, add_zero, div_self h0.ne']
  have e1 : rp / ρ 1 = rp / re := by simp only [hρ]; congr 1; ring
  rw [e0, e1, integral_symm (rp / re) 1] at h
  rw [sweepTurning, ← neg_inj, ← h, legCode, ← intervalIntegral.integral_neg]
  refine integral_congr_ae ?_
  rw [uIoc_of_le zero_le_one]
  have h01 := hae
  rw [uIcc_of_le zero_le_one] at h01
  exact (ae_restrict_iff' measurableSet_Ioc).mp
    (ae_restrict_of_ae_restrict_of_subset Ioc_subset_Icc_self h01)

/-! ### `b/√(r Q)` is the azimuth of light -/

/-- For light with conserved `E ≠ 0` and `L = bE`, `ṙ² = E² - f L²/r²` and `φ̇ = L/r²` give
`(dφ/dr)² = b²/(r Q)`. -/
theorem sweep_integrand_null {m b E r : ℝ} (hr : 0 < r) (hE : E ≠ 0) (hQ : 0 < cubicQ m b r) :
    (b * E / r ^ 2) ^ 2 / (E ^ 2 - lapse m r * ((b * E) ^ 2 / r ^ 2)) = (b / √(r * cubicQ m b r)) ^ 2 := by
  rw [div_pow b, sq_sqrt (by positivity)]
  have h : E ^ 2 - lapse m r * ((b * E) ^ 2 / r ^ 2) = E ^ 2 * cubicQ m b r / r ^ 3 := by
    unfold lapse cubicQ; field_simp; ring
  rw [h]
  field_simp

/-! ### The closed-form periapsis -/

section Periapsis

variable {m b : ℝ}

/-- `δ = (b - b_c)/b`. -/
noncomputable def relExcess (m b : ℝ) : ℝ := (b - 3 * √3 * m) / b

/-- `x = 2s/3`, `s = asin √(δ/2)`. -/
noncomputable def rootAngle (m b : ℝ) : ℝ := 2 * arcsin √(relExcess m b / 2) / 3

/-- `r_p = (2b/√3) cos(π/3 - x)`. -/
noncomputable def periapsis (m b : ℝ) : ℝ := 2 * b / √3 * cos (π / 3 - rootAngle m b)

lemma relExcess_mem (hm : 0 ≤ m) (hb : 3 * √3 * m < b) : 0 < relExcess m b ∧ relExcess m b ≤ 1 := by
  have h3 : 0 ≤ 3 * √3 * m := by positivity
  have hb0 : 0 < b := by linarith
  unfold relExcess
  exact ⟨div_pos (by linarith) hb0, (div_le_one hb0).mpr (by linarith)⟩

lemma cos_three_rootAngle (hm : 0 ≤ m) (hb : 3 * √3 * m < b) :
    cos (3 * rootAngle m b) = 3 * √3 * m / b := by
  obtain ⟨h0, h1⟩ := relExcess_mem hm hb
  have hb0 : b ≠ 0 := by
    have : 0 ≤ 3 * √3 * m := by positivity
    linarith
  have hs : sin (arcsin √(relExcess m b / 2)) = √(relExcess m b / 2) :=
    sin_arcsin (by linarith [sqrt_nonneg (relExcess m b / 2)]) (sqrt_le_one.mpr (by linarith))
  rw [rootAngle, show 3 * (2 * arcsin √(relExcess m b / 2) / 3) = 2 * arcsin √(relExcess m b / 2) by ring,
    cos_two_mul, cos_sq', hs, sq_sqrt (by linarith)]
  unfold relExcess; field_simp; ring

/-- It is a root of the cubic: the ray turns there. -/
theorem periapsis_root (hm : 0 ≤ m) (hb : 3 * √3 * m < b) : cubicQ m b (periapsis m b) = 0 := by
  have hb0 : b ≠ 0 := by
    have : 0 ≤ 3 * √3 * m := by positivity
    linarith
  have h3 : √3 ^ 2 = 3 := sq_sqrt (by norm_num)
  have h30 : √3 ≠ 0 := by positivity
  have hc : 4 * cos (π / 3 - rootAngle m b) ^ 3 - 3 * cos (π / 3 - rootAngle m b) = -(3 * √3 * m / b) := by
    rw [← cos_three_mul, ← cos_three_rootAngle hm hb, ← cos_pi_sub]; congr 1; ring
  set C := cos (π / 3 - rootAngle m b)
  have e : cubicQ m b (periapsis m b) =
      2 * b ^ 3 / (3 * √3) * (4 * C ^ 3 - 3 * C) + 2 * m * b ^ 2 := by
    rw [show periapsis m b = 2 * b / √3 * C from rfl]
    unfold cubicQ
    have h33 : √3 ^ 3 = 3 * √3 := by rw [pow_succ, h3]
    rw [mul_pow, div_pow, h33]; field_simp; ring
  rw [e, hc]; field_simp; ring

/-- `r_p - 3m = (b/√3)(√3 sin x - 2 sin²(x/2) + δ)`, the form without cancellation. -/
theorem periapsis_above (hm : 0 ≤ m) (hb : 3 * √3 * m < b) :
    periapsis m b - 3 * m = b / √3 *
      (√3 * sin (rootAngle m b) - 2 * sin (rootAngle m b / 2) ^ 2 + relExcess m b) := by
  have hb0 : b ≠ 0 := by
    have : 0 ≤ 3 * √3 * m := by positivity
    linarith
  have h3 : √3 ^ 2 = 3 := sq_sqrt (by norm_num)
  have h30 : √3 ≠ 0 := by positivity
  have hh : 2 * sin (rootAngle m b / 2) ^ 2 = 1 - cos (rootAngle m b) := by
    have h := cos_two_mul (rootAngle m b / 2)
    rw [mul_div_cancel₀ _ (two_ne_zero)] at h
    linarith [sin_sq_add_cos_sq (rootAngle m b / 2)]
  rw [hh]
  unfold periapsis relExcess
  rw [cos_sub, cos_pi_div_three, sin_pi_div_three]
  field_simp
  ring

/-- It lies outside the photon sphere. -/
theorem periapsis_gt (hm : 0 ≤ m) (hb : 3 * √3 * m < b) : 3 * m < periapsis m b := by
  obtain ⟨h0, h1⟩ := relExcess_mem hm hb
  have hb0 : 0 < b := by
    have : 0 ≤ 3 * √3 * m := by positivity
    linarith
  rw [← sub_pos, periapsis_above hm hb]
  have hs0 : 0 < arcsin √(relExcess m b / 2) := arcsin_pos.mpr (sqrt_pos.mpr (by linarith))
  have hs1 : arcsin √(relExcess m b / 2) ≤ π / 2 := arcsin_le_pi_div_two _
  have hx0 : 0 < rootAngle m b := by unfold rootAngle; positivity
  have hx1 : rootAngle m b ≤ π / 3 := by unfold rootAngle; linarith
  have hpi := pi_pos
  -- 2 sin²(x/2) = tan(x/2) sin x ≤ √3 sin x, since x/2 ≤ π/6
  have hsin : 0 < sin (rootAngle m b) := sin_pos_of_pos_of_lt_pi hx0 (by linarith)
  have hcos : 1 / 2 ≤ cos (rootAngle m b) := by
    rw [← cos_pi_div_three]
    exact cos_le_cos_of_nonneg_of_le_pi hx0.le (by linarith) hx1
  have h2 : 2 * sin (rootAngle m b / 2) ^ 2 ≤ √3 * sin (rootAngle m b) := by
    have hh : 2 * sin (rootAngle m b / 2) ^ 2 = 1 - cos (rootAngle m b) := by
      have h := cos_two_mul (rootAngle m b / 2)
      rw [mul_div_cancel₀ _ (two_ne_zero)] at h
      linarith [sin_sq_add_cos_sq (rootAngle m b / 2)]
    rw [hh]
    have h13 : 1 ≤ √3 := one_le_sqrt.mpr (by norm_num)
    have hsc := sin_sq_add_cos_sq (rootAngle m b)
    have : 1 - cos (rootAngle m b) ≤ sin (rootAngle m b) := by
      have hc1 := cos_le_one (rootAngle m b)
      by_contra hc
      push Not at hc
      nlinarith
    nlinarith
  have : 0 < √3 * sin (rootAngle m b) - 2 * sin (rootAngle m b / 2) ^ 2 + relExcess m b := by linarith
  positivity

/-- And it is the only root out there, so it is the periapsis (the largest root). -/
theorem periapsis_unique {r₁ r₂ : ℝ} (h01 : 0 < r₁) (h1 : 3 * m < r₁) (h02 : 0 < r₂)
    (h2 : 3 * m < r₂) (hr₁ : cubicQ m b r₁ = 0) (hr₂ : cubicQ m b r₂ = 0) : r₁ = r₂ := by
  wlog hle : r₁ ≤ r₂ generalizing r₁ r₂
  · exact (this h02 h2 h01 h1 hr₂ hr₁ (not_le.mp hle).le).symm
  by_contra hne
  have hlt : r₁ < r₂ := lt_of_le_of_ne hle hne
  have hm1 : r₁ - 2 * m ≠ 0 := by linarith
  have hb : b ^ 2 = edgeSq m r₁ := by
    rw [edgeSq, eq_div_iff hm1]; unfold cubicQ at hr₁; linarith
  rw [cubic_factor hm1 hb] at hr₂
  have := W_pos h01 h1 hlt.le
  have : 0 < (r₂ - r₁) * codeW m r₁ r₂ := mul_pos (by linarith) this
  linarith

end Periapsis

end GRKitChecks.RaySweep
