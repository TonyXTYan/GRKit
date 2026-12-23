/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Carlson
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-!
# Legendre's integrals, the AGM, and the sweep of a light ray (GRKit)

`legendre_k`, `legendre_f` (`grkit-num`), `ellip_k` and the Ellis deflection (`grkit-metric/spherical.rs`), `ec`, `e_inc`,
`pi_inc`, `pi_c` (`grkit-prec/ell.rs`, `grkit-render/kerr/ell.rs`), and the closed form of the Schwarzschild sweep
(`grkit-schwarzschild`). Each is an integral that one substitution turns into Carlson's.
-/

namespace GRKitChecks.Carlson

open Real Set MeasureTheory

/-- A decreasing map of `(a, b)` onto the half-line -/
structure Down (s s' : ℝ → ℝ) (a b : ℝ) : Prop where
  lt : a < b
  cont : ContinuousOn s (Ioc a b)
  stop : s b = 0
  deriv : ∀ t ∈ Ioo a b, HasDerivAt s (-s' t) t
  pos : ∀ t ∈ Ioo a b, 0 < s' t
  unbounded : ∀ y, ∃ t ∈ Ioc a b, y ≤ s t

namespace Down
variable {s s' : ℝ → ℝ} {a b : ℝ} (h : Down s s' a b)
include h

lemma anti : StrictAntiOn s (Ioc a b) := by
  refine strictAntiOn_of_deriv_neg (convex_Ioc a b) h.cont fun t ht => ?_
  rw [interior_Ioc] at ht
  rw [(h.deriv t ht).deriv]; exact neg_neg_of_pos (h.pos t ht)

lemma image : s '' Ioo a b = Ioi 0 := by
  have hb : b ∈ Ioc a b := ⟨h.lt, le_rfl⟩
  ext y
  constructor
  · rintro ⟨t, ht, rfl⟩
    rw [mem_Ioi, ← h.stop]; exact h.anti (Ioo_subset_Ioc_self ht) hb ht.2
  · intro hy
    have hy : 0 < y := hy
    obtain ⟨T, hT, hyT⟩ := h.unbounded y
    obtain ⟨t, ht, rfl⟩ := intermediate_value_Icc' hT.2 (h.cont.mono fun u hu => ⟨lt_of_lt_of_le hT.1 hu.1, hu.2⟩)
      ⟨by rw [h.stop]; exact hy.le, hyT⟩
    refine ⟨t, ⟨lt_of_lt_of_le hT.1 ht.1, lt_of_le_of_ne ht.2 fun e => ?_⟩, rfl⟩
    rw [e, h.stop] at hy; exact lt_irrefl _ hy

/-- `∫₀^∞ g(s) ds = ∫_a^b |s'(t)| g(s(t)) dt` -/
theorem integral (g : ℝ → ℝ) : ∫ x in Ioi 0, g x = ∫ t in Ioo a b, s' t * g (s t) := by
  rw [← h.image, integral_image_eq_integral_abs_deriv_smul measurableSet_Ioo
    (fun t ht => (h.deriv t ht).hasDerivWithinAt) (h.anti.injOn.mono Ioo_subset_Ioc_self)]
  refine setIntegral_congr_fun measurableSet_Ioo fun t ht => ?_
  simp only [abs_neg, abs_of_pos (h.pos t ht), smul_eq_mul]

theorem integrable (g : ℝ → ℝ) : IntegrableOn g (Ioi 0) ↔ IntegrableOn (fun t => s' t * g (s t)) (Ioo a b) := by
  rw [← h.image, integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioo
    (fun t ht => (h.deriv t ht).hasDerivWithinAt) (h.anti.injOn.mono Ioo_subset_Ioc_self)]
  refine integrableOn_congr_fun (fun t ht => ?_) measurableSet_Ioo
  simp only [abs_neg, abs_of_pos (h.pos t ht), smul_eq_mul]

end Down

/-! ### Legendre's forms -/

section Legendre
variable {φ m n : ℝ}

/-- `F(φ | m)` -/
noncomputable def F (φ m : ℝ) : ℝ := ∫ θ in Ioo 0 φ, 1 / √(1 - m * sin θ ^ 2)
/-- `E(φ | m)` -/
noncomputable def E (φ m : ℝ) : ℝ := ∫ θ in Ioo 0 φ, √(1 - m * sin θ ^ 2)
/-- `Π(n; φ | m)` -/
noncomputable def Pi (n φ m : ℝ) : ℝ := ∫ θ in Ioo 0 φ, 1 / ((1 - n * sin θ ^ 2) * √(1 - m * sin θ ^ 2))

lemma sin_pos_of {θ : ℝ} (hφ : φ ≤ π / 2) (hθ : θ ∈ Ioc 0 φ) : 0 < sin θ :=
  sin_pos_of_pos_of_lt_pi hθ.1 (by linarith [hθ.2, pi_pos])

/-- `t = sin²φ/sin²θ − 1` -/
theorem legendre_down (h0 : 0 < φ) (hφ : φ ≤ π / 2) :
    Down (fun θ => sin φ ^ 2 / sin θ ^ 2 - 1) (fun θ => 2 * sin φ ^ 2 * cos θ / sin θ ^ 3) 0 φ where
  lt := h0
  cont := by
    refine ContinuousOn.sub (ContinuousOn.div continuousOn_const (continuous_sin.pow 2).continuousOn fun θ hθ => ?_)
      continuousOn_const
    exact (pow_pos (sin_pos_of hφ hθ) 2).ne'
  stop := by have := sin_pos_of hφ ⟨h0, le_rfl⟩; field_simp; ring
  deriv θ hθ := by
    have hs := sin_pos_of hφ (Ioo_subset_Ioc_self hθ)
    refine (((hasDerivAt_const θ (sin φ ^ 2)).div ((hasDerivAt_sin θ).fun_pow 2) (by positivity)).sub_const 1).congr_deriv ?_
    push_cast; field_simp; ring
  pos θ hθ := by
    have hs := sin_pos_of hφ (Ioo_subset_Ioc_self hθ)
    have hc : 0 < cos θ := cos_pos_of_mem_Ioo ⟨by linarith [hθ.1, pi_pos], by linarith [hθ.2]⟩
    have hS := sin_pos_of hφ ⟨h0, le_rfl⟩
    positivity
  unbounded y := by
    have hS := sin_pos_of hφ ⟨h0, le_rfl⟩
    set k := max 1 (|y| + 1) with hk
    have hk1 : 1 ≤ k := le_max_left _ _
    have hk2 : |y| + 1 ≤ k := le_max_right _ _
    refine ⟨arcsin (sin φ / k), ⟨arcsin_pos.mpr (by positivity), ?_⟩, ?_⟩
    · have h1 : sin φ / k ≤ sin φ := div_le_self hS.le hk1
      calc arcsin (sin φ / k) ≤ arcsin (sin φ) := monotone_arcsin h1
        _ = φ := arcsin_sin (by linarith [pi_pos]) hφ
    · have h1 : sin φ / k ≤ 1 := (div_le_self hS.le hk1).trans (sin_le_one φ)
      have h2 : 0 ≤ sin φ / k := by positivity
      rw [sin_arcsin (by linarith) h1]
      have : sin φ ^ 2 / (sin φ / k) ^ 2 - 1 = k ^ 2 - 1 := by field_simp
      rw [this]
      have := le_abs_self y
      nlinarith

/-- The three factors at `t`, in terms of `θ` -/
lemma legendre_roots {θ : ℝ} (hφ : φ ≤ π / 2) (hθ : θ ∈ Ioo 0 φ) (hm : m * sin φ ^ 2 < 1) :
    √(sin φ ^ 2 / sin θ ^ 2 - 1 + cos φ ^ 2) = sin φ * cos θ / sin θ ∧
      √(sin φ ^ 2 / sin θ ^ 2 - 1 + (1 - m * sin φ ^ 2)) = sin φ * √(1 - m * sin θ ^ 2) / sin θ ∧
      √(sin φ ^ 2 / sin θ ^ 2 - 1 + 1) = sin φ / sin θ ∧ 0 < 1 - m * sin θ ^ 2 := by
  have hs := sin_pos_of hφ (Ioo_subset_Ioc_self hθ)
  have hS : 0 < sin φ := sin_pos_of hφ ⟨hθ.1.trans hθ.2, le_rfl⟩
  have hc : 0 < cos θ := cos_pos_of_mem_Ioo ⟨by linarith [hθ.1, pi_pos], by linarith [hθ.2]⟩
  have hlt : sin θ < sin φ := sin_lt_sin_of_lt_of_le_pi_div_two (by linarith [hθ.1, pi_pos]) hφ hθ.2
  have hd : 0 < 1 - m * sin θ ^ 2 := by
    rcases le_or_gt m 0 with h | h
    · nlinarith [mul_nonneg (neg_nonneg.mpr h) (sq_nonneg (sin θ))]
    · have : m * sin θ ^ 2 ≤ m * sin φ ^ 2 := by gcongr
      linarith
  refine ⟨?_, ?_, ?_, hd⟩
  · rw [show sin φ ^ 2 / sin θ ^ 2 - 1 + cos φ ^ 2 = (sin φ * cos θ / sin θ) ^ 2 by
      rw [cos_sq' φ, div_pow, mul_pow, cos_sq' θ]; field_simp; ring]
    exact sqrt_sq (by positivity)
  · rw [show sin φ ^ 2 / sin θ ^ 2 - 1 + (1 - m * sin φ ^ 2) = (sin φ / sin θ) ^ 2 * (1 - m * sin θ ^ 2) by
      field_simp; ring, sqrt_mul (sq_nonneg _), sqrt_sq (by positivity)]
    ring
  · rw [sub_add_cancel, ← div_pow]; exact sqrt_sq (by positivity)

/-- **`legendre_f`, `legendre_k`**: `F(φ | m) = sin φ R_F(cos²φ, 1 − m sin²φ, 1)`; `φ = π/2` gives
`K(m) = R_F(0, 1 − m, 1)`. -/
theorem legendre_F (h0 : 0 < φ) (hφ : φ ≤ π / 2) (hm : m * sin φ ^ 2 < 1) :
    F φ m = sin φ * RF (cos φ ^ 2) (1 - m * sin φ ^ 2) 1 := by
  unfold RF F
  rw [(legendre_down h0 hφ).integral, ← mul_assoc, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioo fun θ hθ => ?_
  obtain ⟨r1, r2, r3, hd⟩ := legendre_roots hφ hθ hm
  have hs := sin_pos_of hφ (Ioo_subset_Ioc_self hθ)
  have hS : 0 < sin φ := sin_pos_of hφ ⟨h0, le_rfl⟩
  have hc : 0 < cos θ := cos_pos_of_mem_Ioo ⟨by linarith [hθ.1, pi_pos], by linarith [hθ.2]⟩
  have hq := sqrt_pos.mpr hd
  beta_reduce
  rw [r1, r2, r3]
  field_simp

theorem legendre_K (hm : m < 1) : F (π / 2) m = RF 0 (1 - m) 1 := by
  rw [legendre_F (by positivity) le_rfl (by simpa)]; simp

/-- **The integral behind `E` and `Π`**: `∫ sin²θ/((1 − n sin²θ) √(1 − m sin²θ)) = ⅓ sin³φ R_J(c², d², 1, 1 − n sin²φ)`. -/
theorem legendre_J (h0 : 0 < φ) (hφ : φ ≤ π / 2) (hm : m * sin φ ^ 2 < 1) (hn : n * sin φ ^ 2 < 1) :
    ∫ θ in Ioo 0 φ, sin θ ^ 2 / ((1 - n * sin θ ^ 2) * √(1 - m * sin θ ^ 2)) =
      1 / 3 * sin φ ^ 3 * RJ (cos φ ^ 2) (1 - m * sin φ ^ 2) 1 (1 - n * sin φ ^ 2) := by
  unfold RJ
  rw [(legendre_down h0 hφ).integral, ← mul_assoc, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioo fun θ hθ => ?_
  obtain ⟨r1, r2, r3, hd⟩ := legendre_roots hφ hθ hm
  obtain ⟨-, -, -, hd'⟩ := legendre_roots hφ hθ hn
  have hs := sin_pos_of hφ (Ioo_subset_Ioc_self hθ)
  have hS : 0 < sin φ := sin_pos_of hφ ⟨h0, le_rfl⟩
  have hc : 0 < cos θ := cos_pos_of_mem_Ioo ⟨by linarith [hθ.1, pi_pos], by linarith [hθ.2]⟩
  have hq := sqrt_pos.mpr hd
  have r4 : sin φ ^ 2 / sin θ ^ 2 - 1 + (1 - n * sin φ ^ 2) = sin φ ^ 2 * (1 - n * sin θ ^ 2) / sin θ ^ 2 := by
    field_simp; ring
  beta_reduce
  rw [r1, r2, r3, r4]
  field_simp

lemma legendre_integrable (h0 : 0 < φ) (hφ : φ ≤ π / 2) (hm : m * sin φ ^ 2 < 1) :
    IntegrableOn (fun θ => 1 / √(1 - m * sin θ ^ 2)) (Ioo 0 φ) := by
  have h := (rf_integrable (sq_nonneg (cos φ)) (by linarith : 0 < 1 - m * sin φ ^ 2) one_pos)
  rw [(legendre_down h0 hφ).integrable] at h
  have h' := h.const_mul (sin φ * (1 / 2))
  refine IntegrableOn.congr_fun h' (fun θ hθ => ?_) measurableSet_Ioo
  obtain ⟨r1, r2, r3, hd⟩ := legendre_roots hφ hθ hm
  have hs := sin_pos_of hφ (Ioo_subset_Ioc_self hθ)
  have hS : 0 < sin φ := sin_pos_of hφ ⟨h0, le_rfl⟩
  have hc : 0 < cos θ := cos_pos_of_mem_Ioo ⟨by linarith [hθ.1, pi_pos], by linarith [hθ.2]⟩
  have hq := sqrt_pos.mpr hd
  beta_reduce
  rw [r1, r2, r3]
  field_simp

lemma legendre_integrable_J (h0 : 0 < φ) (hφ : φ ≤ π / 2) (hm : m * sin φ ^ 2 < 1) (hn : n * sin φ ^ 2 < 1) :
    IntegrableOn (fun θ => sin θ ^ 2 / ((1 - n * sin θ ^ 2) * √(1 - m * sin θ ^ 2))) (Ioo 0 φ) := by
  have h := (rj_integrable (sq_nonneg (cos φ)) (by linarith : 0 < 1 - m * sin φ ^ 2) one_pos
    (by linarith : 0 < 1 - n * sin φ ^ 2))
  rw [(legendre_down h0 hφ).integrable] at h
  have h' := h.const_mul (sin φ ^ 3 * (1 / 2))
  refine IntegrableOn.congr_fun h' (fun θ hθ => ?_) measurableSet_Ioo
  obtain ⟨r1, r2, r3, hd⟩ := legendre_roots hφ hθ hm
  obtain ⟨-, -, -, hd'⟩ := legendre_roots hφ hθ hn
  have hs := sin_pos_of hφ (Ioo_subset_Ioc_self hθ)
  have hS : 0 < sin φ := sin_pos_of hφ ⟨h0, le_rfl⟩
  have hc : 0 < cos θ := cos_pos_of_mem_Ioo ⟨by linarith [hθ.1, pi_pos], by linarith [hθ.2]⟩
  have hq := sqrt_pos.mpr hd
  have r4 : sin φ ^ 2 / sin θ ^ 2 - 1 + (1 - n * sin φ ^ 2) = sin φ ^ 2 * (1 - n * sin θ ^ 2) / sin θ ^ 2 := by
    field_simp; ring
  beta_reduce
  rw [r1, r2, r3, r4]
  field_simp

/-- **`pi_inc`, `pi_c`**: `Π = F + (n/3) sin³φ R_J(cos²φ, 1 − m sin²φ, 1, 1 − n sin²φ)`. -/
theorem legendre_Pi (h0 : 0 < φ) (hφ : φ ≤ π / 2) (hm : m * sin φ ^ 2 < 1) (hn : n * sin φ ^ 2 < 1) :
    Pi n φ m = F φ m + n / 3 * sin φ ^ 3 * RJ (cos φ ^ 2) (1 - m * sin φ ^ 2) 1 (1 - n * sin φ ^ 2) := by
  have e : n / 3 * sin φ ^ 3 * RJ (cos φ ^ 2) (1 - m * sin φ ^ 2) 1 (1 - n * sin φ ^ 2) =
    n * (1 / 3 * sin φ ^ 3 * RJ (cos φ ^ 2) (1 - m * sin φ ^ 2) 1 (1 - n * sin φ ^ 2)) := by ring
  rw [e, ← legendre_J h0 hφ hm hn, ← integral_const_mul, F, Pi,
    ← integral_add (legendre_integrable h0 hφ hm) ((legendre_integrable_J h0 hφ hm hn).const_mul n)]
  refine setIntegral_congr_fun measurableSet_Ioo fun θ hθ => ?_
  obtain ⟨-, -, -, hd⟩ := legendre_roots hφ hθ hm
  obtain ⟨-, -, -, hd'⟩ := legendre_roots hφ hθ hn
  have hq := sqrt_pos.mpr hd
  beta_reduce
  field_simp; ring

/-- **`e_inc`, `ec`**: `E = F − (m/3) sin³φ R_D(cos²φ, 1 − m sin²φ, 1)`. -/
theorem legendre_E (h0 : 0 < φ) (hφ : φ ≤ π / 2) (hm : m * sin φ ^ 2 < 1) :
    E φ m = F φ m - m / 3 * sin φ ^ 3 * RD (cos φ ^ 2) (1 - m * sin φ ^ 2) 1 := by
  have hj := legendre_J (n := 0) h0 hφ hm (by simp)
  have hi := legendre_integrable_J (n := 0) h0 hφ hm (by simp)
  simp only [zero_mul, sub_zero, one_mul] at hj hi
  have e : m / 3 * sin φ ^ 3 * RD (cos φ ^ 2) (1 - m * sin φ ^ 2) 1 =
    m * (1 / 3 * sin φ ^ 3 * RJ (cos φ ^ 2) (1 - m * sin φ ^ 2) 1 1) := by rw [RD]; ring
  rw [e, ← hj, ← integral_const_mul, F, E, ← integral_sub (legendre_integrable h0 hφ hm) (hi.const_mul m)]
  refine setIntegral_congr_fun measurableSet_Ioo fun θ hθ => ?_
  obtain ⟨-, -, -, hd⟩ := legendre_roots hφ hθ hm
  have hq := sqrt_pos.mpr hd
  have hq2 := sq_sqrt hd.le
  beta_reduce
  field_simp; linear_combination hq2

end Legendre

/-! ### The arithmetic–geometric mean -/

section AGM
variable {a b : ℝ}

/-- `∫₀^∞ dv/√((v² + a²)(v² + b²))` -/
noncomputable def G (a b : ℝ) : ℝ := ∫ v in Ioi 0, 1 / (√(v ^ 2 + a ^ 2) * √(v ^ 2 + b ^ 2))

lemma square_onto : Onto (fun v => v ^ 2) (fun v => 2 * v) 0 0 :=
  ⟨by fun_prop, by simp, fun t _ => by simpa using hasDerivAt_pow 2 t, fun t ht => by positivity,
    fun y => ⟨max 1 y, by positivity, by
      have h1 := le_max_left 1 y
      have h2 := le_max_right 1 y
      nlinarith⟩⟩

theorem G_eq (a b : ℝ) : G a b = RF 0 (a ^ 2) (b ^ 2) := by
  unfold RF G
  rw [square_onto.integral (fun t => 1 / (√(t + 0) * √(t + a ^ 2) * √(t + b ^ 2))), ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioi fun v hv => ?_
  have hv : 0 < v := hv
  have h1 : 0 < √(v ^ 2 + a ^ 2) := sqrt_pos.mpr (by positivity)
  have h2 : 0 < √(v ^ 2 + b ^ 2) := sqrt_pos.mpr (by positivity)
  beta_reduce
  rw [add_zero, sqrt_sq hv.le]; field_simp

/-- The roots at `v` and at `ab/v` -/
lemma agm_flip (ha : 0 < a) (hb : 0 < b) {v : ℝ} (hv : 0 < v) :
    √((a * b / v) ^ 2 + a ^ 2) * √((a * b / v) ^ 2 + b ^ 2) =
      a * b / v ^ 2 * (√(v ^ 2 + a ^ 2) * √(v ^ 2 + b ^ 2)) := by
  rw [show (a * b / v) ^ 2 + a ^ 2 = (a / v) ^ 2 * (v ^ 2 + b ^ 2) by field_simp; ring,
    show (a * b / v) ^ 2 + b ^ 2 = (b / v) ^ 2 * (v ^ 2 + a ^ 2) by field_simp; ring,
    sqrt_mul (sq_nonneg _), sqrt_mul (sq_nonneg _), sqrt_sq (by positivity), sqrt_sq (by positivity)]
  field_simp

lemma G_integrable (ha : 0 < a) (hb : 0 < b) :
    IntegrableOn (fun v => 1 / (√(v ^ 2 + a ^ 2) * √(v ^ 2 + b ^ 2))) (Ioi 0) := by
  have h := rf_integrable le_rfl (by positivity : 0 < a ^ 2) (by positivity : 0 < b ^ 2)
  rw [square_onto.integrable] at h
  refine IntegrableOn.congr_fun (h.const_mul (1 / 2)) (fun v hv => ?_) measurableSet_Ioi
  have hv : 0 < v := hv
  have h1 : 0 < √(v ^ 2 + a ^ 2) := sqrt_pos.mpr (by positivity)
  have h2 : 0 < √(v ^ 2 + b ^ 2) := sqrt_pos.mpr (by positivity)
  beta_reduce
  rw [add_zero, sqrt_sq hv.le]; field_simp

/-- `v ↦ ab/v` exchanges the two sides of `√(ab)`, so each holds half. -/
theorem G_half (ha : 0 < a) (hb : 0 < b) :
    G a b = 2 * ∫ v in Ioi √(a * b), 1 / (√(v ^ 2 + a ^ 2) * √(v ^ 2 + b ^ 2)) := by
  set c := √(a * b) with hc
  have hc0 : 0 < c := sqrt_pos.mpr (by positivity)
  have hc2 : c ^ 2 = a * b := sq_sqrt (by positivity)
  have himg : (fun v => a * b / v) '' Ioi c = Ioo 0 c := by
    ext y; constructor
    · rintro ⟨v, hv, rfl⟩
      have hv : c < v := hv
      have hv0 : 0 < v := hc0.trans hv
      exact ⟨by positivity, by beta_reduce; rw [div_lt_iff₀ hv0, ← hc2]; nlinarith⟩
    · rintro ⟨h1, h2⟩
      exact ⟨a * b / y, by rw [mem_Ioi, lt_div_iff₀ h1, ← hc2]; nlinarith, by field_simp⟩
  have hinj : InjOn (fun v => a * b / v) (Ioi c) := fun u hu v hv e => by
    have hu : 0 < u := hc0.trans hu
    have hv : 0 < v := hc0.trans hv
    beta_reduce at e; field_simp at e; exact e.symm
  have e1 : ∫ v in Ioo 0 c, 1 / (√(v ^ 2 + a ^ 2) * √(v ^ 2 + b ^ 2)) =
      ∫ v in Ioi c, 1 / (√(v ^ 2 + a ^ 2) * √(v ^ 2 + b ^ 2)) := by
    rw [← himg, integral_image_eq_integral_abs_deriv_smul (f' := fun v => -(a * b / v ^ 2)) measurableSet_Ioi ?_ hinj]
    · refine setIntegral_congr_fun measurableSet_Ioi fun v hv => ?_
      have hv : 0 < v := hc0.trans hv
      have h1 : 0 < √(v ^ 2 + a ^ 2) := sqrt_pos.mpr (by positivity)
      have h2 : 0 < √(v ^ 2 + b ^ 2) := sqrt_pos.mpr (by positivity)
      beta_reduce
      rw [agm_flip ha hb hv, abs_neg, abs_of_pos (by positivity), smul_eq_mul]; field_simp
    · intro v hv
      have hv : 0 < v := hc0.trans hv
      refine (((hasDerivAt_const v (a * b)).div (hasDerivAt_id' v) hv.ne').congr_deriv ?_).hasDerivWithinAt
      ring
  have hi := G_integrable ha hb
  have hU : Ioi (0 : ℝ) = Ioc 0 c ∪ Ioi c := (Ioc_union_Ioi_eq_Ioi hc0.le).symm
  rw [G, hU, setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi
    (hi.mono_set (by rw [hU]; exact subset_union_left)) (hi.mono_set (by rw [hU]; exact subset_union_right)),
    integral_Ioc_eq_integral_Ioo, e1]
  ring

/-- `u = ½(v − ab/v)` takes `(√(ab), ∞)` to the half-line. -/
theorem agm_onto (ha : 0 < a) (hb : 0 < b) :
    Onto (fun v => 1 / 2 * (v - a * b / v)) (fun v => 1 / 2 * (1 + a * b / v ^ 2)) √(a * b) 0 := by
  have hc0 : 0 < √(a * b) := sqrt_pos.mpr (by positivity)
  have hc2 : √(a * b) ^ 2 = a * b := sq_sqrt (by positivity)
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · refine continuousOn_const.mul (continuousOn_id.sub (continuousOn_const.div continuousOn_id fun v hv => ?_))
    exact (hc0.trans_le hv).ne'
  · generalize √(a * b) = c at *; rw [← hc2]; field_simp; ring
  · intro v hv
    have hv : 0 < v := hc0.trans hv
    refine (((hasDerivAt_id' v).sub ((hasDerivAt_const v (a * b)).div (hasDerivAt_id' v) hv.ne')).const_mul
      (1 / 2)).congr_deriv ?_
    ring
  · intro v hv
    have hv : 0 < v := hc0.trans hv
    positivity
  · intro y
    refine ⟨max √(a * b) (2 * |y| + √(a * b)), le_max_left _ _, ?_⟩
    have h1 := le_max_left √(a * b) (2 * |y| + √(a * b))
    have h2 := le_max_right √(a * b) (2 * |y| + √(a * b))
    generalize max √(a * b) (2 * |y| + √(a * b)) = v at *
    generalize √(a * b) = c at *
    have hv : 0 < v := hc0.trans_le h1
    have : a * b / v ≤ c := by rw [div_le_iff₀ hv, ← hc2]; nlinarith
    have := le_abs_self y
    linarith

/-- **`ellip_k`: an AGM step leaves the integral unchanged**, `R_F(0, a², b²) = R_F(0, ((a + b)/2)², ab)`. -/
theorem agm_step (ha : 0 < a) (hb : 0 < b) : G ((a + b) / 2) √(a * b) = G a b := by
  rw [G_half ha hb, G, (agm_onto ha hb).integral, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioi fun v hv => ?_
  have hv : 0 < v := (sqrt_pos.mpr (by positivity)).trans hv
  have h1 : 0 < √(v ^ 2 + a ^ 2) := sqrt_pos.mpr (by positivity)
  have h2 : 0 < √(v ^ 2 + b ^ 2) := sqrt_pos.mpr (by positivity)
  have e1 : (1 / 2 * (v - a * b / v)) ^ 2 + ((a + b) / 2) ^ 2 =
      (1 / (2 * v)) ^ 2 * ((v ^ 2 + a ^ 2) * (v ^ 2 + b ^ 2)) := by field_simp; ring
  have e2 : (1 / 2 * (v - a * b / v)) ^ 2 + √(a * b) ^ 2 = (1 / 2 * (v + a * b / v)) ^ 2 := by
    rw [sq_sqrt (by positivity)]; field_simp; ring
  beta_reduce
  rw [e1, e2, sqrt_mul (sq_nonneg _), sqrt_sq (by positivity), sqrt_sq (by positivity),
    sqrt_mul (by positivity)]
  field_simp

lemma G_self (ha : 0 < a) : G a a = π / (2 * a) := by
  have h : Onto (fun u => a * u) (fun _ => a) 0 0 :=
    ⟨by fun_prop, by simp, fun t _ => by simpa using (hasDerivAt_id' t).const_mul a, fun _ _ => ha,
      fun y => ⟨max 0 (y / a), le_max_left _ _, by
        have := le_max_right 0 (y / a); rwa [div_le_iff₀' ha] at this⟩⟩
  unfold G
  rw [h.integral, setIntegral_congr_fun (g := fun u => 1 / a * (1 + u ^ 2)⁻¹) measurableSet_Ioi fun u _ => ?_,
    integral_const_mul, integral_Ioi_inv_one_add_sq]
  · simp; field_simp
  · beta_reduce
    rw [mul_self_sqrt (by positivity)]
    have : 0 < 1 + u ^ 2 := by positivity
    field_simp; ring

/-- It falls as either argument grows. -/
lemma G_anti {a' b' : ℝ} (ha : 0 < a) (hb : 0 < b) (h1 : a ≤ a') (h2 : b ≤ b') : G a' b' ≤ G a b := by
  refine setIntegral_mono_on (G_integrable (ha.trans_le h1) (hb.trans_le h2)) (G_integrable ha hb) measurableSet_Ioi
    fun v hv => ?_
  have h3 : 0 < √(v ^ 2 + a ^ 2) := sqrt_pos.mpr (by positivity)
  have h4 : 0 < √(v ^ 2 + b ^ 2) := sqrt_pos.mpr (by positivity)
  exact one_div_le_one_div_of_le (by positivity) (by gcongr)

/-- One pass of the loop -/
noncomputable def agm (p : ℝ × ℝ) : ℝ × ℝ := ((p.1 + p.2) / 2, √(p.1 * p.2))

/-- **`ellip_k`**: after any number of steps `K = R_F(0, g², 1)` lies between `π/(2a_n)`, which the code returns, and
`π/(2g_n)`; where the loop stops the two are one number. -/
theorem ellip_k {k : ℝ} (hk0 : 0 ≤ k) (hk : k < 1) (N : ℕ) :
    let p := agm^[N] (1, √((1 - k) * (1 + k)))
    π / (2 * p.1) ≤ F (π / 2) (k ^ 2) ∧ F (π / 2) (k ^ 2) ≤ π / (2 * p.2) := by
  intro p
  have hg0 : 0 < (1 - k) * (1 + k) := mul_pos (by linarith) (by linarith)
  have hg : 0 < √((1 - k) * (1 + k)) := sqrt_pos.mpr hg0
  have hg1 : √((1 - k) * (1 + k)) ≤ 1 := sqrt_le_one.mpr (by nlinarith)
  have key : ∀ N, let p := agm^[N] (1, √((1 - k) * (1 + k)))
      0 < p.2 ∧ p.2 ≤ p.1 ∧ G p.1 p.2 = G 1 √((1 - k) * (1 + k)) := fun N => by
    induction N with
    | zero => exact ⟨hg, hg1, rfl⟩
    | succ N ih =>
      simp only [Function.iterate_succ_apply'] at ih ⊢
      obtain ⟨h1, h2, h3⟩ := ih
      generalize agm^[N] (1, √((1 - k) * (1 + k))) = q at *
      have h0 : 0 < q.1 := h1.trans_le h2
      refine ⟨sqrt_pos.mpr (by positivity), ?_, by rw [agm, agm_step h0 h1, h3]⟩
      simp only [agm]
      exact (sqrt_le_left (by positivity)).mpr (by nlinarith [sq_nonneg (q.1 - q.2)])
  obtain ⟨h1, h2, h3⟩ := key N
  have hK : F (π / 2) (k ^ 2) = G p.1 p.2 := by
    have hk2 : k ^ 2 < 1 := by nlinarith
    rw [h3, legendre_K hk2, G_eq, sq_sqrt hg0.le, one_pow]
    unfold RF; congr 1
    refine setIntegral_congr_fun measurableSet_Ioi fun t _ => ?_
    beta_reduce
    rw [show (1 - k) * (1 + k) = 1 - k ^ 2 by ring]; congr 1; ring
  have h0 : 0 < p.1 := h1.trans_le h2
  rw [hK]
  exact ⟨by rw [← G_self h0]; exact G_anti h0 h1 le_rfl h2, by rw [← G_self h1]; exact G_anti h1 h1 h2 le_rfl⟩

end AGM

/-! ### A light ray's sweep -/

section Sweep
variable {y p c μ : ℝ}

/-- `t = p c (y/w − 1)` -/
theorem sweep_down (hy : 0 < y) (hp : 0 < p) (hc : 0 < c) :
    Down (fun w => p * c * (y / w - 1)) (fun w => p * c * y / w ^ 2) 0 y where
  lt := hy
  cont := continuousOn_const.mul ((ContinuousOn.div continuousOn_const continuousOn_id
    fun w (hw : w ∈ Ioc 0 y) => (ne_of_gt hw.1)).sub continuousOn_const)
  stop := by field_simp; ring
  deriv w hw := by
    have : w ≠ 0 := ne_of_gt hw.1
    refine ((((hasDerivAt_const w y).div (hasDerivAt_id' w) this).sub_const 1).const_mul (p * c)).congr_deriv ?_
    field_simp; ring
  pos w hw := by have := hw.1; positivity
  unbounded z := by
    have h1 : 0 ≤ |z| / (p * c) := by positivity
    refine ⟨y / (|z| / (p * c) + 1), ⟨by positivity, div_le_self hy.le (by linarith)⟩, ?_⟩
    have : p * c * (y / (y / (|z| / (p * c) + 1)) - 1) = |z| := by field_simp; ring
    rw [this]; exact le_abs_self z

/-- **`sweep_from_periapsis`**: with `w = u₂ − u`, `p = u₂ − u₁`, `c = 2m(u₃ − u₂)`, `μ = 2m`,

    ∫₀^y dw/√(w (p − w)(c + μw)) = 2√y R_F((p − y)c, pc, (c + μy)p). -/
theorem sweep_closed (hy : 0 < y) (hyp : y ≤ p) (hc : 0 < c) (hμ : 0 ≤ μ) :
    ∫ w in Ioo 0 y, 1 / √(w * (p - w) * (c + μ * w)) = 2 * √y * RF ((p - y) * c) (p * c) ((c + μ * y) * p) := by
  have hp : 0 < p := hy.trans_le hyp
  unfold RF
  rw [(sweep_down hy hp hc).integral, ← mul_assoc, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioo fun w hw => ?_
  have h0 : 0 < w := hw.1
  have h1 : 0 < p - w := by linarith [hw.2]
  have h2 : 0 < c + μ * w := by positivity
  have hsy := sqrt_pos.mpr hy
  have e : p * c * (y / w - 1) + (p - y) * c = y * c * (p - w) / w := by field_simp; ring
  have e' : p * c * (y / w - 1) + p * c = p * c * y / w := by field_simp; ring
  have e'' : p * c * (y / w - 1) + (c + μ * y) * p = p * y * (c + μ * w) / w := by field_simp; ring
  have key : √(y * c * (p - w) / w) * √(p * c * y / w) * √(p * y * (c + μ * w) / w) =
      p * c * y * √y * √(w * (p - w) * (c + μ * w)) / w ^ 2 := by
    rw [← sqrt_mul (by positivity), ← sqrt_mul (by positivity),
      show y * c * (p - w) / w * (p * c * y / w) * (p * y * (c + μ * w) / w) =
        (p * c * y / w ^ 2) ^ 2 * (y * (w * (p - w) * (c + μ * w))) by field_simp,
      sqrt_mul (sq_nonneg _), sqrt_sq (by positivity), sqrt_mul hy.le]
    ring
  have hQ : 0 < √(w * (p - w) * (c + μ * w)) := sqrt_pos.mpr (by positivity)
  beta_reduce
  rw [e, e', e'', key]
  field_simp

/-- The cubic it stands for: `P(u) = 2mu³ − u² + 1/b²` with roots `u₁, u₂, u₃`, at `u = u₂ − w`. -/
theorem sweep_cubic {m B u₁ u₂ u₃ : ℝ} (hP : ∀ u, 2 * m * u ^ 3 - u ^ 2 + B = 2 * m * (u - u₁) * (u - u₂) * (u - u₃))
    (w : ℝ) : 2 * m * (u₂ - w) ^ 3 - (u₂ - w) ^ 2 + B =
      w * ((u₂ - u₁) - w) * (2 * m * (u₃ - u₂) + 2 * m * w) := by
  rw [hP]; ring

end Sweep

end GRKitChecks.Carlson
