/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.KerrPanels
import Mathlib.Analysis.Calculus.Taylor
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

/-! Error of a radial azimuth panel after the affine change of variable to [−1,1]. -/

namespace GRKitChecks.KerrPanels

open Set MeasureTheory

theorem poly_integral (c : Fin 32 → ℝ) :
    (∫ x in (-1:ℝ)..1, poly c x) = ∑ j, c j * moment j := by
  unfold poly
  rw [intervalIntegral.integral_finsetSum fun j _ => by
    apply Continuous.intervalIntegrable; fun_prop]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [intervalIntegral.integral_const_mul, integral_pow, one_pow]
  rfl

/-- The function f includes any change of variable and Jacobian except
the half-width h. A degree-31 polynomial must approximate it to ε
uniformly. The arithmetic budget η includes moving the nodes to the
physical panel, sampling the integrand, summing and scaling. The bound
is conditional on both budgets, including on a forced final panel. -/
theorem panel_error {f : ℝ → ℝ} {h ε η y : ℝ} (c : Fin 32 → ℝ)
    (hh : 0 ≤ h) (he : 0 ≤ ε) (hf : IntervalIntegrable f volume (-1) 1)
    (err : ∀ x, -1 ≤ x → x ≤ 1 → |f x - poly c x| ≤ ε)
    (rounding : |h*rule f - y| ≤ η) :
    |h*(∫ x in (-1:ℝ)..1, f x) - y| ≤
      h*((4 + 31/10^18)*ε + (31/10^18)*∑ j, |c j|) + η := by
  apply scaled_error c hh he (poly_integral c) _ err rounding
  have hp : Continuous (poly c) := by unfold poly; fun_prop
  rw [← intervalIntegral.integral_sub hf (hp.intervalIntegrable _ _)]
  have h₀ := intervalIntegral.norm_integral_le_of_norm_le_const
    (a := (-1 : ℝ)) (b := 1) (f := fun x => f x - poly c x) (C := ε) (by
      intro x hx
      rw [uIoc_of_le (by norm_num : (-1:ℝ) ≤ 1)] at hx
      rw [Real.norm_eq_abs]
      exact err x hx.1.le hx.2)
  norm_num [Real.norm_eq_abs] at h₀
  linarith

/-- A physical panel [μ−h, μ+h] pulled back to [−1,1]. -/
noncomputable def coefficients (g : ℝ → ℝ) (μ h : ℝ) (j : Fin 32) : ℝ :=
  (iteratedDeriv j.val g μ / (Nat.factorial j.val : ℝ)) * h^j.val

private theorem panel_mem {μ h x : ℝ} (hh : 0 ≤ h) (hx : x ∈ Icc (-1:ℝ) 1) :
    μ+h*x ∈ Icc (μ-h) (μ+h) := by
  constructor <;> linarith [mul_le_mul_of_nonneg_left hx.1 hh,
    mul_le_mul_of_nonneg_left hx.2 hh]

/-- One way to discharge the approximation premise of panel_error.
M bounds the absolute 32nd Taylor coefficient everywhere on this panel.
Use Mathlib's two-sided Lagrange formula in the physical coordinate. -/
theorem taylor_envelope {g : ℝ → ℝ} {μ h M : ℝ} (hh : 0 < h) (hm : 0 ≤ M)
    (hg : ∀ y ∈ Icc (μ-h) (μ+h), ContDiffAt ℝ 32 g y)
    (hb : ∀ y ∈ Icc (μ-h) (μ+h), |iteratedDeriv 32 g y / (Nat.factorial 32 : ℝ)| ≤ M)
    (x : ℝ) (hx : -1 ≤ x) (hx' : x ≤ 1) :
    |g (μ+h*x) - poly (coefficients g μ h) x| ≤ M*h^32 := by
  have hμ : μ ∈ Icc (μ-h) (μ+h) := ⟨by linarith, by linarith⟩
  have hy := panel_mem (μ := μ) hh.le (show x ∈ Icc (-1:ℝ) 1 from ⟨hx,hx'⟩)
  have hsub := uIcc_subset_Icc hμ hy
  rcases eq_or_ne μ (μ+h*x) with hz0 | hne
  · have hz : x = 0 := (mul_eq_zero.mp (by linarith : h * x = (0:ℝ))).resolve_left hh.ne'
    subst x
    simp [poly, coefficients, Fin.sum_univ_succ]
    positivity
  have hcd : ContDiffOn ℝ ((31 : ℕ) + 1) g (uIcc μ (μ+h*x)) :=
    fun y hmem => (hg y (hsub hmem)).contDiffWithinAt
  obtain ⟨ξ, hξ, he⟩ := taylor_mean_remainder_lagrange_iteratedDeriv hne hcd
  rw [taylor_within_apply, ← Fin.sum_univ_eq_sum_range] at he
  have hp : poly (coefficients g μ h) x =
      ∑ j : Fin 32, ((Nat.factorial j.val : ℝ)⁻¹ * (μ+h*x-μ)^j.val) •
        iteratedDerivWithin j.val g (uIcc μ (μ+h*x)) μ := by
    refine Finset.sum_congr rfl fun j _ => ?_
    have hj : ContDiffAt ℝ j.val g μ :=
      (hg μ hμ).of_le (by exact_mod_cast j.isLt.le)
    rw [iteratedDerivWithin_eq_iteratedDeriv (uniqueDiffOn_uIcc hne) hj left_mem_uIcc,
      smul_eq_mul, add_sub_cancel_left, mul_pow]
    unfold coefficients
    ring
  rw [hp, he, mul_div_right_comm, abs_mul, abs_pow]
  have hdist : |μ+h*x-μ| ≤ h := abs_le.mpr ⟨by linarith [hy.1], by linarith [hy.2]⟩
  exact mul_le_mul (hb ξ (hsub (Ioo_subset_Icc_self hξ)))
    (pow_le_pow_left₀ (abs_nonneg _) hdist _) (by positivity) hm

/-- With the same derivative bound M, the truncation contribution is
proportional to h^33 per panel. Subdivision also changes the coefficient
sum and the arithmetic errors. No smoothness across a pole is assumed. -/
theorem smooth_panel_error {g : ℝ → ℝ} {μ h M η y : ℝ} (hh : 0 < h) (hm : 0 ≤ M)
    (hg : ∀ z ∈ Icc (μ-h) (μ+h), ContDiffAt ℝ 32 g z)
    (hb : ∀ z ∈ Icc (μ-h) (μ+h), |iteratedDeriv 32 g z / (Nat.factorial 32 : ℝ)| ≤ M)
    (rounding : |h*rule (fun x => g (μ+h*x)) - y| ≤ η) :
    |(∫ z in μ-h..μ+h, g z) - y| ≤
      h*((4 + 31/10^18)*(M*h^32) + (31/10^18)*∑ j, |coefficients g μ h j|) + η := by
  have changeOfVariable :
      h*(∫ x in (-1:ℝ)..1, g (μ+h*x)) = ∫ z in μ-h..μ+h, g z := by
    simpa only [smul_eq_mul, mul_neg_one, mul_one, sub_eq_add_neg] using
      intervalIntegral.smul_integral_comp_add_mul (a := (-1:ℝ)) (b := 1) g h μ
  rw [← changeOfVariable]
  refine panel_error _ hh.le (by positivity) ?_ (taylor_envelope hh hm hg hb) rounding
  have hc : ContinuousOn g (Icc (μ-h) (μ+h)) :=
    fun z hz => (hg z hz).continuousAt.continuousWithinAt
  apply ContinuousOn.intervalIntegrable
  rw [uIcc_of_le (by norm_num : (-1:ℝ) ≤ 1)]
  exact hc.comp (f := fun x => μ+h*x) (by fun_prop) (fun _ hx => panel_mem hh.le hx)

/-- Accumulation over a leg, with multiplicities for repeated panels.
The final summation has its own absolute error α. -/
theorem leg_error {ι : Type*} [Fintype ι] {actual estimate bound : ι → ℝ} {y α : ℝ}
    (visits : ι → ℝ) (localError : ∀ i, |actual i - estimate i| ≤ bound i)
    (sumError : |∑ i, visits i * estimate i - y| ≤ α) :
    |∑ i, visits i * actual i - y| ≤ (∑ i, |visits i| * bound i) + α := by
  refine (abs_sub_le _ _ _).trans (add_le_add ?_ sumError)
  rw [← Finset.sum_sub_distrib]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => ?_)
  rw [← mul_sub, abs_mul]
  exact mul_le_mul_of_nonneg_left (localError i) (abs_nonneg _)

/-- Split a panel of half-width h into n equal pieces. With a common
derivative bound M, the truncation contribution falls by n^32. The
remaining budgets b cover the moment defects and arithmetic on each
piece. The final addition error α is separate. Fine mode uses n = 4. -/
theorem subdivision_error {n : ℕ} (hn : 0 < n)
    {actual estimate b : Fin n → ℝ} {M h y α : ℝ}
    (localError : ∀ i, |actual i - estimate i| ≤
      h/n * ((4 + 31/10^18) * (M*(h/n)^32)) + b i)
    (sumError : |∑ i, estimate i - y| ≤ α) :
    |∑ i, actual i - y| ≤
      (4 + 31/10^18)*M*h^33/(n:ℝ)^32 + (∑ i, b i) + α := by
  have r := leg_error (actual := actual) (estimate := estimate) (y := y) (α := α)
    (fun _ => 1) localError (by simpa using sumError)
  simp only [one_mul, abs_one, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul] at r
  have hp : (n:ℝ) ≠ 0 := by exact_mod_cast hn.ne'
  rw [show (n:ℝ) * (h/n * ((4 + 31/10^18) * (M*(h/n)^32))) =
      (4 + 31/10^18)*M*h^33/(n:ℝ)^32 by
    rw [div_pow]
    field_simp] at r
  exact r

end GRKitChecks.KerrPanels
