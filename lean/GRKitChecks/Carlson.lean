/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.LinearCombination

/-!
# Carlson's elliptic integrals: duplication (GRKit)

`grkit-num/lib.rs`, `grkit-prec/ell.rs`, `grkit-render/kerr/ell.rs`. Mathlib has no elliptic integrals, so they are
defined here as the integrals they are,

    R_F(x, y, z)    = ½ ∫₀^∞ dt / √((t+x)(t+y)(t+z)),
    R_J(x, y, z, p) = (3/2) ∫₀^∞ dt / (√((t+x)(t+y)(t+z)) (t+p)),
    R_C(x, y)       = ½ ∫₀^∞ dt / (√(t+x) (t+y)).

The algorithm halves nothing and approximates nothing until its last line: each step replaces the arguments by
`(x + λ)/4`, `λ = √x√y + √y√z + √z√x`. The reason it is exact is one substitution. With `X = √(t+x)` and so on, put
`s = t + XY + YZ + ZX`. Then `s + x = (X + Y)(X + Z)`, so the new root `√((s+x)(s+y)(s+z))` is `(X+Y)(Y+Z)(Z+X)`,
which is also `2XYZ ds/dt`.
-/

namespace GRKitChecks.Carlson

open Real Set MeasureTheory

/-- Carlson's `R_F` -/
noncomputable def RF (x y z : ℝ) : ℝ := 1 / 2 * ∫ t in Ioi 0, 1 / (√(t + x) * √(t + y) * √(t + z))
/-- Carlson's `R_J` -/
noncomputable def RJ (x y z p : ℝ) : ℝ := 3 / 2 * ∫ t in Ioi 0, 1 / (√(t + x) * √(t + y) * √(t + z) * (t + p))
/-- Carlson's `R_D` -/
noncomputable def RD (x y z : ℝ) : ℝ := RJ x y z z
/-- Carlson's `R_C` -/
noncomputable def RC (x y : ℝ) : ℝ := 1 / 2 * ∫ t in Ioi 0, 1 / (√(t + x) * (t + y))

/-! ### Changing variables on a half-line -/

/-- An increasing map of one half-line onto another -/
structure Onto (s s' : ℝ → ℝ) (a b : ℝ) : Prop where
  cont : ContinuousOn s (Ici a)
  start : s a = b
  deriv : ∀ t, a < t → HasDerivAt s (s' t) t
  pos : ∀ t, a < t → 0 < s' t
  unbounded : ∀ y, ∃ t, a ≤ t ∧ y ≤ s t

namespace Onto
variable {s s' : ℝ → ℝ} {a b : ℝ} (h : Onto s s' a b)
include h

lemma mono : StrictMonoOn s (Ici a) := by
  refine strictMonoOn_of_deriv_pos (convex_Ici a) h.cont fun t ht => ?_
  rw [interior_Ici] at ht
  rw [(h.deriv t ht).deriv]; exact h.pos t ht

lemma image : s '' Ioi a = Ioi b := by
  ext y
  constructor
  · rintro ⟨t, ht, rfl⟩
    rw [mem_Ioi, ← h.start]; exact h.mono self_mem_Ici (mem_Ici.mpr (le_of_lt ht)) ht
  · intro hy
    obtain ⟨T, hT, hyT⟩ := h.unbounded y
    obtain ⟨t, ht, rfl⟩ := intermediate_value_Icc hT (h.cont.mono Icc_subset_Ici_self)
      ⟨by rw [h.start]; exact le_of_lt hy, hyT⟩
    refine ⟨t, lt_of_le_of_ne ht.1 fun e => ?_, rfl⟩
    rw [← e, h.start] at hy; exact lt_irrefl _ (mem_Ioi.mp hy)

lemma inj : InjOn s (Ioi a) := h.mono.injOn.mono Ioi_subset_Ici_self

/-- `∫_b^∞ g(s) ds = ∫_a^∞ s'(t) g(s(t)) dt` -/
theorem integral (g : ℝ → ℝ) : ∫ x in Ioi b, g x = ∫ t in Ioi a, s' t * g (s t) := by
  rw [← h.image, integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi
    (fun t ht => (h.deriv t ht).hasDerivWithinAt) h.inj]
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  simp only [abs_of_pos (h.pos t ht), smul_eq_mul]

theorem integrable (g : ℝ → ℝ) : IntegrableOn g (Ioi b) ↔ IntegrableOn (fun t => s' t * g (s t)) (Ioi a) := by
  rw [← h.image, integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi
    (fun t ht => (h.deriv t ht).hasDerivWithinAt) h.inj]
  refine integrableOn_congr_fun (fun t ht => ?_) measurableSet_Ioi
  simp only [abs_of_pos (h.pos t ht), smul_eq_mul]

end Onto

lemma hasDerivAt_root {x t : ℝ} (h : 0 < t + x) : HasDerivAt (fun t => √(t + x)) (1 / (2 * √(t + x))) t :=
  ((hasDerivAt_id' t).add_const x).sqrt h.ne'

/-! ### The duplication substitution -/

section Dup
variable {x y z : ℝ}

/-- `λ` -/
noncomputable def lam (x y z : ℝ) : ℝ := √x * √y + √y * √z + √z * √x

lemma lam_nonneg (x y z : ℝ) : 0 ≤ lam x y z := by unfold lam; positivity

/-- `s = (t + XY + YZ + ZX − λ)/4` runs over the same half-line. -/
theorem dup_onto (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    Onto (fun t => (t + lam (t + x) (t + y) (t + z) - lam x y z) / 4)
      (fun t => (√(t + x) + √(t + y)) * (√(t + y) + √(t + z)) * (√(t + z) + √(t + x)) /
        (8 * (√(t + x) * √(t + y) * √(t + z)))) 0 0 where
  cont := by unfold lam; fun_prop
  start := by simp
  deriv t ht := by
    have h1 := hasDerivAt_root (x := x) (t := t) (by linarith)
    have h2 := hasDerivAt_root (x := y) (t := t) (by linarith)
    have h3 := hasDerivAt_root (x := z) (t := t) (by linarith)
    have a1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
    have a2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
    have a3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
    refine ((((hasDerivAt_id' t).add (((h1.mul h2).add (h2.mul h3)).add (h3.mul h1))).sub_const
      (lam x y z)).div_const 4).congr_deriv ?_
    field_simp; ring
  pos t ht := by
    have a1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
    have a2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
    have a3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
    positivity
  unbounded y' := by
    refine ⟨max 0 (4 * y' + lam x y z), le_max_left _ _, ?_⟩
    have := le_max_right 0 (4 * y' + lam x y z)
    have := lam_nonneg (max 0 (4 * y' + lam x y z) + x) (max 0 (4 * y' + lam x y z) + y)
      (max 0 (4 * y' + lam x y z) + z)
    linarith

/-- `s + (x + λ)/4 = (X + Y)(X + Z)/4` -/
lemma dup_factor {t u v w : ℝ} (hu : 0 ≤ t + u) (L : ℝ) :
    (t + lam (t + u) (t + v) (t + w) - L) / 4 + (u + L) / 4 =
      (√(t + u) + √(t + v)) * (√(t + u) + √(t + w)) / 4 := by
  unfold lam; linear_combination (-1 / 4) * sq_sqrt hu

/-- The product of the three new roots -/
lemma dup_product {A B C : ℝ} (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) :
    √((A + B) * (A + C) / 4) * √((B + A) * (B + C) / 4) * √((C + A) * (C + B) / 4) =
      (A + B) * (B + C) * (C + A) / 8 := by
  rw [← sqrt_mul (by positivity), ← sqrt_mul (by positivity),
    show (A + B) * (A + C) / 4 * ((B + A) * (B + C) / 4) * ((C + A) * (C + B) / 4) =
      ((A + B) * (B + C) * (C + A) / 8) ^ 2 by ring]
  exact sqrt_sq (by positivity)

/-- **`carlson_rf`, `rf`: a duplication step leaves `R_F` unchanged.** -/
theorem rf_duplication (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    RF ((x + lam x y z) / 4) ((y + lam x y z) / 4) ((z + lam x y z) / 4) = RF x y z := by
  unfold RF
  rw [(dup_onto hx hy hz).integral]
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  have ht : 0 < t := ht
  have a1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
  have a2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
  have a3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
  have p : lam (t + x) (t + y) (t + z) = lam (t + y) (t + x) (t + z) := by unfold lam; ring
  have q : lam (t + x) (t + y) (t + z) = lam (t + z) (t + x) (t + y) := by unfold lam; ring
  rw [dup_factor (by linarith : 0 ≤ t + x)]
  nth_rewrite 1 [p]
  rw [dup_factor (by linarith : 0 ≤ t + y), q, dup_factor (by linarith : 0 ≤ t + z), dup_product a1 a2 a3]
  field_simp

/-- `Homogeneous of degree −½` -/
theorem rf_scale {c : ℝ} (hc : 0 < c) (x y z : ℝ) : RF (c * x) (c * y) (c * z) = RF x y z / √c := by
  have h : Onto (fun t => c * t) (fun _ => c) 0 0 :=
    ⟨by fun_prop, by simp, fun t _ => by simpa using (hasDerivAt_id' t).const_mul c, fun _ _ => hc,
      fun y => ⟨max 0 (y / c), le_max_left _ _, by
        have := le_max_right 0 (y / c); rwa [div_le_iff₀' hc] at this⟩⟩
  unfold RF
  rw [h.integral, mul_div_assoc, ← integral_div]
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun t _ => ?_
  simp only [← mul_add, sqrt_mul hc.le]
  have := sq_sqrt hc.le
  have h0 := sqrt_pos.mpr hc
  rw [show √c * √(t + x) * (√c * √(t + y)) * (√c * √(t + z)) =
    √c ^ 2 * √c * (√(t + x) * √(t + y) * √(t + z)) by ring, this]
  field_simp

end Dup

/-! ### Integrability -/

/-- `1/(√t (t + m))`, which bounds every integrand here -/
theorem integrable_bound {m : ℝ} (hm : 0 < m) : IntegrableOn (fun t => 1 / (√t * (t + m))) (Ioi 0) := by
  have h : Onto (fun u => m * u ^ 2) (fun u => 2 * m * u) 0 0 :=
    ⟨by fun_prop, by simp, fun t _ => ((hasDerivAt_pow 2 t).const_mul m).congr_deriv (by push_cast; ring),
      fun t ht => by positivity, fun y => ⟨max 1 (y / m), by positivity, by
        have h1 := le_max_left 1 (y / m)
        have h2 := le_max_right 1 (y / m)
        rw [div_le_iff₀' hm] at h2
        nlinarith [mul_le_mul_of_nonneg_left h1 (by positivity : 0 ≤ m * max 1 (y / m))]⟩⟩
  rw [h.integrable]
  have h2 := (integrable_inv_one_add_sq.const_mul (2 / √m)).integrableOn (s := Ioi 0)
  refine h2.congr_fun (fun u hu => ?_) measurableSet_Ioi
  have hu : 0 < u := hu
  have := sqrt_pos.mpr hm
  have e := sq_sqrt hm.le
  simp only
  rw [sqrt_mul hm.le, sqrt_sq hu.le]
  have : 0 < 1 + u ^ 2 := by positivity
  field_simp
  ring

lemma measurable_rf (x y z : ℝ) : Measurable fun t : ℝ => 1 / (√(t + x) * √(t + y) * √(t + z)) := by fun_prop

/-- The integrand of `R_F` under that bound: `x ≥ 0`, and the other two at least `m > 0` -/
lemma rf_le {x y z m t : ℝ} (hx : 0 ≤ x) (hm : 0 < m) (hy : m ≤ y) (hz : m ≤ z) (ht : 0 < t) :
    1 / (√(t + x) * √(t + y) * √(t + z)) ≤ 1 / (√t * (t + m)) := by
  have h1 : √t ≤ √(t + x) := sqrt_le_sqrt (by linarith)
  have h2 : √(t + m) ≤ √(t + y) := sqrt_le_sqrt (by linarith)
  have h3 : √(t + m) ≤ √(t + z) := sqrt_le_sqrt (by linarith)
  have h0 : 0 < √t := sqrt_pos.mpr ht
  have h4 : 0 < √(t + m) := sqrt_pos.mpr (by linarith)
  have h5 : √(t + m) * √(t + m) = t + m := mul_self_sqrt (by linarith)
  refine one_div_le_one_div_of_le (by positivity) ?_
  rw [← h5, ← mul_assoc]; gcongr

theorem rf_integrable {x y z : ℝ} (hx : 0 ≤ x) (hy : 0 < y) (hz : 0 < z) :
    IntegrableOn (fun t => 1 / (√(t + x) * √(t + y) * √(t + z))) (Ioi 0) := by
  refine Integrable.mono' (integrable_bound (lt_min hy hz)) (measurable_rf x y z).aestronglyMeasurable ?_
  refine (ae_restrict_iff' measurableSet_Ioi).mpr (Filter.Eventually.of_forall fun t ht => ?_)
  rw [norm_of_nonneg (by positivity)]
  exact rf_le hx (lt_min hy hz) (min_le_left _ _) (min_le_right _ _) ht

theorem rj_integrable {x y z p : ℝ} (hx : 0 ≤ x) (hy : 0 < y) (hz : 0 < z) (hp : 0 < p) :
    IntegrableOn (fun t => 1 / (√(t + x) * √(t + y) * √(t + z) * (t + p))) (Ioi 0) := by
  refine Integrable.mono' ((rf_integrable hx hy hz).const_mul (1 / p)) (by fun_prop : Measurable _).aestronglyMeasurable ?_
  refine (ae_restrict_iff' measurableSet_Ioi).mpr (Filter.Eventually.of_forall fun t ht => ?_)
  have ht : 0 < t := ht
  rw [norm_of_nonneg (by positivity)]
  have h1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
  have h2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
  have h3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
  rw [one_div_mul_one_div]
  refine one_div_le_one_div_of_le (by positivity) ?_
  rw [mul_comm p]; gcongr; linarith

/-! ### `R_C` and the correction in `R_J` -/

/-- `∫_a^∞ du/(u² + δ)`, of which `R_C` is an instance for either sign of `δ` -/
noncomputable def Q (a δ : ℝ) : ℝ := ∫ u in Ioi a, 1 / (u ^ 2 + δ)

/-- `R_C(a², a² + δ) = ∫_a^∞ du/(u² + δ)` -/
theorem rc_eq {a : ℝ} (ha : 0 < a) (δ : ℝ) : RC (a ^ 2) (a ^ 2 + δ) = Q a δ := by
  have h : Onto (fun t => √(t + a ^ 2)) (fun t => 1 / (2 * √(t + a ^ 2))) 0 a :=
    ⟨by fun_prop, by simp [sqrt_sq ha.le], fun t ht => hasDerivAt_root (by positivity),
      fun t ht => by have : 0 < √(t + a ^ 2) := sqrt_pos.mpr (by positivity)
                     positivity,
      fun y => ⟨y ^ 2, sq_nonneg y, by
        refine le_trans (le_abs_self y) (abs_le_sqrt (by nlinarith))⟩⟩
  unfold RC Q
  rw [h.integral, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  have ht : 0 < t := ht
  rw [sq_sqrt (by positivity), one_div_mul_one_div, one_div_mul_one_div]
  congr 1; ring

/-- `u = ½(v − δ/v)`, `v = c w` -/
theorem half_onto {c δ : ℝ} (hc : 0 < c) (hp : 0 < c ^ 2 + δ) :
    Onto (fun w => 1 / 2 * (c * w - δ / (c * w))) (fun w => 1 / 2 * (c + δ / (c * w ^ 2))) 1
      (1 / 2 * (c - δ / c)) where
  cont := by
    refine continuousOn_const.mul (ContinuousOn.sub (continuousOn_const.mul continuousOn_id) ?_)
    refine continuousOn_const.div (continuousOn_const.mul continuousOn_id) fun w hw => ?_
    have : (1 : ℝ) ≤ w := hw
    have : 0 < w := by linarith
    exact (mul_pos hc this).ne'
  start := by simp only [mul_one]
  deriv w hw := by
    have hw0 : 0 < w := by linarith
    have h1 : HasDerivAt (fun w => c * w) c w := by simpa using (hasDerivAt_id' w).const_mul c
    refine ((h1.sub ((hasDerivAt_const w δ).div h1 (by positivity))).const_mul (1 / 2)).congr_deriv ?_
    field_simp; ring
  pos w hw := by
    have hw0 : 0 < w := by linarith
    have e : c + δ / (c * w ^ 2) = (c ^ 2 * w ^ 2 + δ) / (c * w ^ 2) := by field_simp
    rw [e]
    have : 0 < c ^ 2 * w ^ 2 + δ := by nlinarith [mul_pos (mul_pos hc hc) (by nlinarith : 0 < w ^ 2 - 1)]
    positivity
  unbounded y := by
    refine ⟨max 1 ((2 * |y| + |δ| / c) / c), le_max_left _ _, ?_⟩
    have h1 : 1 ≤ max 1 ((2 * |y| + |δ| / c) / c) := le_max_left _ _
    have h2 := le_max_right 1 ((2 * |y| + |δ| / c) / c)
    rw [div_le_iff₀' hc] at h2
    generalize max 1 ((2 * |y| + |δ| / c) / c) = w at *
    have hw0 : 0 < w := by linarith
    have h3 : δ / (c * w) ≤ |δ| / c := by
      refine le_trans (div_le_div_of_nonneg_right (le_abs_self δ) (by positivity)) ?_
      exact div_le_div_of_nonneg_left (abs_nonneg δ) hc (by nlinarith)
    have := le_abs_self y
    linarith

/-- `R_C(α², β²) = 2/(α + β) R_C(1, 1 + e)`, `e = (β² − α²)/(α + β)²`: how `grkit-render` writes the correction. -/
theorem rc_half {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    RC (a ^ 2) (b ^ 2) = 2 / (a + b) * RC 1 (1 + (b ^ 2 - a ^ 2) / (a + b) ^ 2) := by
  have h1 := rc_eq ha (b ^ 2 - a ^ 2)
  have h2 := rc_eq one_pos ((b ^ 2 - a ^ 2) / (a + b) ^ 2)
  rw [add_sub_cancel] at h1
  rw [one_pow] at h2
  rw [h1, h2]
  set δ := b ^ 2 - a ^ 2 with hδ
  have hs : 0 < a + b := by positivity
  have hp : 0 < (a + b) ^ 2 + δ := by rw [hδ]; nlinarith [mul_pos ha hb, sq_nonneg b, mul_pos hb hb]
  have h := half_onto hs hp
  rw [show 1 / 2 * ((a + b) - δ / (a + b)) = a by rw [hδ]; field_simp; ring] at h
  unfold Q
  rw [h.integral, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioi fun w hw => ?_
  have hw : 1 < w := hw
  have hw0 : 0 < w := by linarith
  generalize a + b = c at *
  have h2 : 0 < c ^ 2 * w ^ 2 + δ := by nlinarith [mul_pos (mul_pos hs hs) (by nlinarith : 0 < w ^ 2 - 1)]
  have e1 : (1 / 2 * (c * w - δ / (c * w))) ^ 2 + δ = ((c ^ 2 * w ^ 2 + δ) / (2 * (c * w))) ^ 2 := by
    field_simp; ring
  have e2 : w ^ 2 + δ / c ^ 2 = (c ^ 2 * w ^ 2 + δ) / c ^ 2 := by field_simp
  have e3 : c + δ / (c * w ^ 2) = (c ^ 2 * w ^ 2 + δ) / (c * w ^ 2) := by field_simp
  rw [e1, e2, e3]
  field_simp

section RJ
variable {x y z p : ℝ}

/-- `α = p(√x + √y + √z) + √x√y√z` -/
noncomputable def alpha (x y z p : ℝ) : ℝ := p * (√x + √y + √z) + √x * √y * √z
/-- `β = √p (p + λ)` -/
noncomputable def beta (x y z p : ℝ) : ℝ := √p * (p + lam x y z)

/-- `β² − α² = (p − x)(p − y)(p − z)`: it does not change along `t`, and each step divides it by 64. -/
theorem beta_sq (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) (hp : 0 ≤ p) :
    beta x y z p ^ 2 = alpha x y z p ^ 2 + (p - x) * (p - y) * (p - z) := by
  unfold alpha beta lam
  have h1 := sq_sqrt hx
  have h2 := sq_sqrt hy
  have h3 := sq_sqrt hz
  have h4 := sq_sqrt hp
  generalize √x = X at *; generalize √y = Y at *; generalize √z = Z at *; generalize √p = P at *
  subst h1 h2 h3 h4; ring

/-- `d = (√p + √x)(√p + √y)(√p + √z)` in `grkit-render` is `α + β`. -/
theorem alpha_add_beta (hp : 0 ≤ p) :
    alpha x y z p + beta x y z p = (√p + √x) * (√p + √y) * (√p + √z) := by
  unfold alpha beta lam
  have h4 := sq_sqrt hp
  generalize √p = P at *; subst h4; ring

/-- `α(t)` runs from `α` to infinity at the rate `σ(P² + σ)/(2XYZ)`, `σ = XY + YZ + ZX`. -/
theorem alpha_onto (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) (hp : 0 ≤ p) :
    Onto (fun t => alpha (t + x) (t + y) (t + z) (t + p))
      (fun t => lam (t + x) (t + y) (t + z) * (t + p + lam (t + x) (t + y) (t + z)) /
        (2 * (√(t + x) * √(t + y) * √(t + z)))) 0 (alpha x y z p) where
  cont := by unfold alpha; fun_prop
  start := by simp
  deriv t ht := by
    have h1 := hasDerivAt_root (x := x) (t := t) (by linarith)
    have h2 := hasDerivAt_root (x := y) (t := t) (by linarith)
    have h3 := hasDerivAt_root (x := z) (t := t) (by linarith)
    have a1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
    have a2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
    have a3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
    refine ((((hasDerivAt_id' t).add_const p).mul ((h1.add h2).add h3)).add ((h1.mul h2).mul h3)).congr_deriv ?_
    simp only [Pi.add_apply, Pi.mul_apply]
    unfold lam
    field_simp; ring
  pos t ht := by
    have a1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
    have a2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
    have a3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
    unfold lam; positivity
  unbounded y' := by
    refine ⟨max 1 y', by positivity, ?_⟩
    set t := max 1 y'
    have h1 : 1 ≤ t := le_max_left _ _
    have h2 : y' ≤ t := le_max_right _ _
    have a1 : 1 ≤ √(t + x) := by rw [one_le_sqrt]; linarith
    have a2 := sqrt_nonneg (t + y)
    have a3 := sqrt_nonneg (t + z)
    have h3 : t * 1 ≤ (t + p) * (√(t + x) + √(t + y) + √(t + z)) := by gcongr <;> linarith
    have h4 : 0 ≤ √(t + x) * √(t + y) * √(t + z) := by positivity
    unfold alpha; linarith

/-- **`rj`: a duplication step**, `R_J(x, y, z, p) = ¼ R_J(x', y', z', p') + 3 R_C(α², β²)`. -/
theorem rj_duplication (hx : 0 ≤ x) (hy : 0 < y) (hz : 0 < z) (hp : 0 < p) :
    RJ x y z p = 1 / 4 * RJ ((x + lam x y z) / 4) ((y + lam x y z) / 4) ((z + lam x y z) / 4) ((p + lam x y z) / 4) +
      3 * RC (alpha x y z p ^ 2) (beta x y z p ^ 2) := by
  have hα : 0 < alpha x y z p := by
    have := sqrt_pos.mpr hy
    unfold alpha; positivity
  rw [beta_sq hx hy.le hz.le hp.le, rc_eq hα, Q, (alpha_onto hx hy.le hz.le hp.le).integral, RJ, RJ,
    (dup_onto hx hy.le hz.le).integral (fun s => 1 / (√(s + (x + lam x y z) / 4) * √(s + (y + lam x y z) / 4) *
      √(s + (z + lam x y z) / 4) * (s + (p + lam x y z) / 4)))]
  -- the integrand of the reduced `R_J`, back in `t`
  have e1 : ∀ t ∈ Ioi (0 : ℝ), (√(t + x) + √(t + y)) * (√(t + y) + √(t + z)) * (√(t + z) + √(t + x)) /
        (8 * (√(t + x) * √(t + y) * √(t + z))) *
      (1 / (√((t + lam (t + x) (t + y) (t + z) - lam x y z) / 4 + (x + lam x y z) / 4) *
        √((t + lam (t + x) (t + y) (t + z) - lam x y z) / 4 + (y + lam x y z) / 4) *
        √((t + lam (t + x) (t + y) (t + z) - lam x y z) / 4 + (z + lam x y z) / 4) *
        ((t + lam (t + x) (t + y) (t + z) - lam x y z) / 4 + (p + lam x y z) / 4))) =
      4 * (1 / (√(t + x) * √(t + y) * √(t + z) * (t + p + lam (t + x) (t + y) (t + z)))) := fun t ht => by
    have ht : 0 < t := ht
    have a1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
    have a2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
    have a3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
    have q1 : lam (t + x) (t + y) (t + z) = lam (t + y) (t + x) (t + z) := by unfold lam; ring
    have q2 : lam (t + x) (t + y) (t + z) = lam (t + z) (t + x) (t + y) := by unfold lam; ring
    have f1 := dup_factor (v := y) (w := z) (by linarith : 0 ≤ t + x) (lam x y z)
    have f2 := dup_factor (v := x) (w := z) (by linarith : 0 ≤ t + y) (lam x y z)
    have f3 := dup_factor (v := x) (w := y) (by linarith : 0 ≤ t + z) (lam x y z)
    rw [← q1] at f2; rw [← q2] at f3
    have f4 : (t + lam (t + x) (t + y) (t + z) - lam x y z) / 4 + (p + lam x y z) / 4 =
      (t + p + lam (t + x) (t + y) (t + z)) / 4 := by ring
    rw [f1, f2, f3, f4, dup_product a1 a2 a3]
    have := lam_nonneg (t + x) (t + y) (t + z)
    have : 0 < t + p + lam (t + x) (t + y) (t + z) := by linarith
    field_simp
  rw [setIntegral_congr_fun measurableSet_Ioi e1]
  have e2 : ∀ t ∈ Ioi (0 : ℝ), lam (t + x) (t + y) (t + z) * (t + p + lam (t + x) (t + y) (t + z)) /
        (2 * (√(t + x) * √(t + y) * √(t + z))) *
      (1 / (alpha (t + x) (t + y) (t + z) (t + p) ^ 2 + (p - x) * (p - y) * (p - z))) =
      1 / 2 * (1 / (√(t + x) * √(t + y) * √(t + z) * (t + p)) -
        1 / (√(t + x) * √(t + y) * √(t + z) * (t + p + lam (t + x) (t + y) (t + z)))) := fun t ht => by
    have ht : 0 < t := ht
    have a1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
    have a2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
    have a3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
    have a4 : 0 < t + p := by linarith
    have b := beta_sq (x := t + x) (y := t + y) (z := t + z) (p := t + p) (by linarith) (by linarith) (by linarith) a4.le
    have b2 : beta (t + x) (t + y) (t + z) (t + p) ^ 2 = (t + p) * (t + p + lam (t + x) (t + y) (t + z)) ^ 2 := by
      unfold beta; rw [mul_pow, sq_sqrt a4.le]
    rw [show (p - x) * (p - y) * (p - z) = (t + p - (t + x)) * (t + p - (t + y)) * (t + p - (t + z)) by ring, ← b, b2]
    have := lam_nonneg (t + x) (t + y) (t + z)
    generalize lam (t + x) (t + y) (t + z) = l at *
    have : 0 < t + p + l := by linarith
    field_simp; ring
  rw [setIntegral_congr_fun measurableSet_Ioi e2, integral_const_mul, integral_const_mul, integral_sub]
  · ring
  · exact rj_integrable hx hy hz hp
  · refine Integrable.mono' (rj_integrable hx hy hz hp) (by unfold lam; fun_prop : Measurable _).aestronglyMeasurable ?_
    refine (ae_restrict_iff' measurableSet_Ioi).mpr (Filter.Eventually.of_forall fun t ht => ?_)
    have ht : 0 < t := ht
    have a1 : 0 < √(t + x) := sqrt_pos.mpr (by linarith)
    have a2 : 0 < √(t + y) := sqrt_pos.mpr (by linarith)
    have a3 : 0 < √(t + z) := sqrt_pos.mpr (by linarith)
    have := lam_nonneg (t + x) (t + y) (t + z)
    rw [norm_of_nonneg (by positivity)]
    exact one_div_le_one_div_of_le (by positivity) (mul_le_mul_of_nonneg_left (by linarith) (by positivity))

end RJ

end GRKitChecks.Carlson
