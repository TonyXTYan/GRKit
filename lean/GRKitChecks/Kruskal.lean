/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Tactic.LinearCombination

/-!
# Maximal Schwarzschild in null Kruskal–Szekeres coordinates (`grkit-bridges/kruskal.rs`)

`ds² = −F dU dV + r² dΩ²`, `F = (32M³/r) e^{−r/2M}`, `(r/2M − 1) e^{r/2M} = −UV`. Throughout `y = r/2M`, so `F = 16M² e^{−y}/y`.

The chart comes from Schwarzschild's (`pullback`), so it solves the vacuum equations because that does; that Schwarzschild's metric
solves them is SymPy's here (`oracle/cas`, `CUR-2`, and `BRI-1` for this chart itself).
-/

namespace GRKitChecks.Kruskal

open Real Set

/-! ### The areal radius -/

/-- `(y − 1) eʸ` -/
noncomputable def P (y : ℝ) : ℝ := (y - 1) * exp y

lemma hasDerivAt_P (y : ℝ) : HasDerivAt P (y * exp y) y :=
  (((hasDerivAt_id' y).sub_const 1).mul (hasDerivAt_exp y)).congr_deriv (by ring)

lemma continuous_P : Continuous P := by unfold P; fun_prop

theorem strictMonoOn_P : StrictMonoOn P (Ici 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ici 0) continuous_P.continuousOn fun y hy => ?_
  rw [interior_Ici] at hy
  rw [(hasDerivAt_P y).deriv]
  exact mul_pos hy (exp_pos y)

/-- **`areal_ratio`**: for `s ≥ −1` there is exactly one `y ≥ 0` with `(y − 1) eʸ = s`, and for `s < −1` none: `UV = 1` is the
singularity. -/
theorem areal_ratio (s : ℝ) : (-1 ≤ s → ∃! y, 0 ≤ y ∧ P y = s) ∧ (s < -1 → ∀ y, 0 ≤ y → P y ≠ s) := by
  have h0 : P 0 = -1 := by simp [P]
  constructor
  · intro hs
    have hb : s ≤ P (|s| + 2) := by
      have h1 : 1 ≤ exp (|s| + 2) := one_le_exp (by positivity)
      have h2 : |s| + 1 ≤ (|s| + 2 - 1) * exp (|s| + 2) := by nlinarith [abs_nonneg s]
      exact (le_abs_self s).trans (by unfold P; linarith)
    obtain ⟨y, hy, e⟩ := intermediate_value_Icc (by positivity : (0 : ℝ) ≤ |s| + 2) continuous_P.continuousOn
      ⟨h0.trans_le hs, hb⟩
    exact ⟨y, ⟨hy.1, e⟩, fun z hz => strictMonoOn_P.injOn hz.1 hy.1 (hz.2.trans e.symm)⟩
  · intro hs y hy e
    have := strictMonoOn_P.monotoneOn (mem_Ici.mpr le_rfl) hy hy
    linarith

/-- The two functions whose zero Newton's method seeks have that root and no other, and the slopes that the code divides by:
`h = (y − 1) − s e^{−y}`, whose slope is `y − h`, and far out `y + ln(y − 1) − ln s`, whose slope is `y/(y − 1)`. -/
theorem newton_forms (s y : ℝ) :
    ((y - 1 - s * exp (-y) = 0 ↔ P y = s) ∧
      HasDerivAt (fun y => y - 1 - s * exp (-y)) (y - (y - 1 - s * exp (-y))) y) ∧
    (1 < y → 0 < s → ((y + log (y - 1) - log s = 0 ↔ P y = s) ∧
      HasDerivAt (fun y => y + log (y - 1) - log s) (y / (y - 1)) y)) := by
  refine ⟨⟨?_, ?_⟩, fun hy hs => ⟨?_, ?_⟩⟩
  · have h : exp y * exp (-y) = 1 := by rw [← exp_add]; simp
    unfold P
    constructor
    · intro e; linear_combination exp y * e + s * h
    · intro e; linear_combination exp (-y) * e - (y - 1) * h
  · exact (((hasDerivAt_id' y).sub_const 1).sub (((hasDerivAt_id' y).neg.exp).const_mul s)).congr_deriv
      (by simp only [Pi.neg_apply]; ring)
  · have h1 : 0 < y - 1 := by linarith
    have h2 : 0 < P y := mul_pos h1 (exp_pos y)
    have h3 : log (P y) = log (y - 1) + y := by rw [P, log_mul h1.ne' (exp_pos y).ne', log_exp]
    rw [← log_injOn_pos.eq_iff (mem_Ioi.mpr h2) (mem_Ioi.mpr hs), h3]
    constructor <;> intro e <;> linarith
  · have h1 : y - 1 ≠ 0 := by intro h; linarith
    exact (((hasDerivAt_id' y).add (((hasDerivAt_id' y).sub_const 1).log h1)).sub_const _).congr_deriv
      (by field_simp; ring)

/-- The error estimate in the documentation: a change of `s` moves `y` by `dy/ds = e^{−y}/y`. -/
theorem sensitivity {f : ℝ → ℝ} {s : ℝ} (h : ∀ᶠ t in nhds s, P (f t) = t) (h0 : f s ≠ 0) (hf : ContinuousAt f s) :
    HasDerivAt f (exp (-f s) / f s) s := by
  have h1 := (hasDerivAt_P (f s)).of_local_left_inverse hf (mul_ne_zero h0 (exp_pos _).ne') h
  convert h1 using 1
  rw [exp_neg]; field_simp

/-! ### The chart -/

section Chart
variable {M t r : ℝ}

/-- `conformal_factor`, `F = 16M² e^{−y}/y = (32M³/r) e^{−r/2M}` -/
noncomputable def F (M y : ℝ) : ℝ := 16 * M ^ 2 * exp (-y) / y

theorem F_eq (hM : M ≠ 0) (hr : r ≠ 0) : F M (r / (2 * M)) = 32 * M ^ 3 / r * exp (-(r / (2 * M))) := by
  unfold F; field_simp; ring

/-- `from_static`: `V` for `e = 1` and `U` for `e = −1`. -/
noncomputable def null (M e t r : ℝ) : ℝ := e * √(r / (2 * M) - 1) * exp ((r + e * t) / (4 * M))

/-- `−UV = (y − 1) eʸ` at any static time. -/
theorem from_static (hM : 0 < M) (hr : 2 * M ≤ r) : -(null M (-1) t r * null M 1 t r) = P (r / (2 * M)) := by
  have h : 0 ≤ r / (2 * M) - 1 := by rw [sub_nonneg, le_div_iff₀ (by positivity)]; linarith
  have e : exp ((r + -1 * t) / (4 * M)) * exp ((r + 1 * t) / (4 * M)) = exp (r / (2 * M)) := by
    rw [← exp_add]; congr 1; field_simp; ring
  unfold null P
  linear_combination (exp ((r + -1 * t) / (4 * M)) * exp ((r + 1 * t) / (4 * M))) * mul_self_sqrt h +
    (r / (2 * M) - 1) * e

/-- How `U` and `V` change with static time and with radius. -/
theorem null_deriv (e : ℝ) (hM : 0 < M) (hr : 2 * M < r) :
    HasDerivAt (fun t => null M e t r) (e / (4 * M) * null M e t r) t ∧
      HasDerivAt (fun r => null M e t r) (r / (4 * M * (r - 2 * M)) * null M e t r) r := by
  have h : 0 < r / (2 * M) - 1 := by rw [sub_pos, lt_div_iff₀ (by positivity)]; linarith
  have h1 : r - 2 * M ≠ 0 := by intro h; linarith
  constructor
  · exact ((((((hasDerivAt_id' t).const_mul e).const_add r).div_const (4 * M)).exp).const_mul
      (e * √(r / (2 * M) - 1))).congr_deriv (by unfold null; ring)
  · have a := ((((hasDerivAt_id' r).div_const (2 * M)).sub_const 1).sqrt h.ne').const_mul e
    have b := (((hasDerivAt_id' r).add_const (e * t)).div_const (4 * M)).exp
    refine (a.mul b).congr_deriv ?_
    have hs : √(r / (2 * M) - 1) ≠ 0 := (sqrt_pos.mpr h).ne'
    have hq := sq_sqrt h.le
    have hr' : r = 2 * M * (√(r / (2 * M) - 1) ^ 2 + 1) := by rw [hq]; field_simp; ring
    unfold null
    set q := √(r / (2 * M) - 1)
    have h2 : r - 2 * M = 2 * M * q ^ 2 := by linear_combination hr'
    rw [h2]
    generalize exp ((r + e * t) / (4 * M)) = E
    field_simp
    linear_combination (-2 * e * E) * hr'

lemma pullback_algebra {a b : ℝ} (hM : M ≠ 0) (hr : r ≠ 0) (h : r - 2 * M ≠ 0) :
    -(16 * M ^ 2 / (r / (2 * M))) * (r / (2 * M) - 1) * 1 *
        ((-1 / (4 * M) * a + r / (4 * M * (r - 2 * M)) * b) * (1 / (4 * M) * a + r / (4 * M * (r - 2 * M)) * b)) =
      (r - 2 * M) / r * a ^ 2 - b ^ 2 / ((r - 2 * M) / r) := by
  obtain ⟨d, rfl⟩ : ∃ d, r = d + 2 * M := ⟨r - 2 * M, by ring⟩
  rw [add_sub_cancel_right] at h ⊢
  field_simp; ring

/-- **The metric is Schwarzschild's**: `F dU dV = A dt² − dr²/A` along any displacement `(a, b)` in `(t, r)`. -/
theorem pullback (hM : 0 < M) (hr : 2 * M < r) (a b : ℝ) :
    let U := null M (-1) t r
    let V := null M 1 t r
    let k := r / (4 * M * (r - 2 * M))
    F M (r / (2 * M)) * ((-1 / (4 * M) * U * a + k * U * b) * (1 / (4 * M) * V * a + k * V * b)) =
      (1 - 2 * M / r) * a ^ 2 - b ^ 2 / (1 - 2 * M / r) := by
  intro U V k
  have hr0 : 0 < r := by linarith
  have h1 : r - 2 * M ≠ 0 := by intro h; linarith
  have hUV : U * V = -((r / (2 * M) - 1) * exp (r / (2 * M))) := by
    have := from_static (t := t) hM hr.le; unfold P at this; linear_combination -this
  have hx : exp (-(r / (2 * M))) * exp (r / (2 * M)) = 1 := by rw [← exp_add]; simp
  have hA : 1 - 2 * M / r = (r - 2 * M) / r := by field_simp
  calc _ = 16 * M ^ 2 * exp (-(r / (2 * M))) / (r / (2 * M)) * (U * V) *
        ((-1 / (4 * M) * a + k * b) * (1 / (4 * M) * a + k * b)) := by unfold F; ring
    _ = -(16 * M ^ 2 / (r / (2 * M))) * (r / (2 * M) - 1) * (exp (-(r / (2 * M))) * exp (r / (2 * M))) *
        ((-1 / (4 * M) * a + k * b) * (1 / (4 * M) * a + k * b)) := by rw [hUV]; ring
    _ = _ := by rw [hx, hA]; exact pullback_algebra hM.ne' hr0.ne' h1

end Chart

/-! ### Motion -/

section Motion
variable {M y U V : ℝ}

/-- **`energy` is conserved** along every geodesic: the metric depends on `U` and `V` only through `UV`. `F'` and `G'` are the rates
of `F` and of `r²` with `UV`, `w` is `Ω̇²`, `u` and `v` are `U̇` and `V̇`; `p_U = −½F V̇`, `ṗ_U = ½ ∂_U g_ab ẋᵃẋᵇ`. -/
theorem energy_conserved (F F' G' u v w : ℝ) :
    let pU := -(F / 2) * v
    let pV := -(F / 2) * u
    let dpU := (-(V * F') * u * v + V * G' * w) / 2
    let dpV := (-(U * F') * u * v + U * G' * w) / 2
    u * pU + U * dpU - (v * pV + V * dpV) = 0 := by
  intros; ring

/-- **`radial_velocity`**. With `r² ṙ² = E² − μ²A` split as the code does, both forms are one velocity, whose energy is `E`, whose
norm is `−μ²` and whose radius changes at the rate `w = ṙ`. `F U̇V̇ = μ²` and `(F/8M)(V U̇ − U V̇) = E`; the rate of `r` is that of
`−UV = (y − 1) eʸ`. -/
theorem radial_velocity {E w m2 : ℝ} (hM : M ≠ 0) (hy : y ≠ 0) (hU : U ≠ 0) (hV : V ≠ 0) (hUV : -(U * V) = P y)
    (hw : (E - w) * (E + w) = m2 * (1 - 1 / y)) :
    (E + w ≠ 0 → -U * m2 / (4 * M * (E + w)) = 4 * M * (E - w) / (F M y * V)) ∧
    (E - w ≠ 0 → V * m2 / (4 * M * (E - w)) = -(4 * M * (E + w)) / (F M y * U)) ∧
    let u := 4 * M * (E - w) / (F M y * V)
    let v := -(4 * M * (E + w)) / (F M y * U)
    F M y / (8 * M) * (V * u - U * v) = E ∧ F M y * u * v = m2 ∧
      -(u * V + U * v) = y * exp y * (w / (2 * M)) := by
  have he : exp y * exp (-y) = 1 := by rw [← exp_add]; simp
  have hF : F M y ≠ 0 := by unfold F; exact div_ne_zero (mul_ne_zero (by positivity) (exp_pos _).ne') hy
  have hFP : F M y * P y = 16 * M ^ 2 * (1 - 1 / y) := by
    unfold F P; field_simp; linear_combination (y - 1) * he
  have hFe : F M y * (y * exp y) = 16 * M ^ 2 := by unfold F; field_simp; linear_combination he
  have key : F M y * (-(U * V)) = 16 * M ^ 2 * (1 - 1 / y) := by rw [hUV, hFP]
  refine ⟨fun h => ?_, fun h => ?_, ?_, ?_, ?_⟩
  · rw [div_eq_div_iff (mul_ne_zero (mul_ne_zero four_ne_zero hM) h) (mul_ne_zero hF hV)]
    linear_combination m2 * key - 16 * M ^ 2 * hw
  · rw [div_eq_div_iff (mul_ne_zero (mul_ne_zero four_ne_zero hM) h) (mul_ne_zero hF hU)]
    linear_combination (-m2) * key + 16 * M ^ 2 * hw
  · field_simp; ring
  · have h2 : 1 - 1 / y ≠ 0 := by
      intro h0
      rw [h0, mul_zero] at key
      exact mul_ne_zero hF (neg_ne_zero.mpr (mul_ne_zero hU hV)) key
    have : F M y * (4 * M * (E - w) / (F M y * V)) * (-(4 * M * (E + w)) / (F M y * U)) =
        16 * M ^ 2 * ((E - w) * (E + w)) / (F M y * (-(U * V))) := by field_simp; ring
    have h3 : y - 1 ≠ 0 := fun h => h2 (by rw [sub_eq_zero.mp h]; norm_num)
    rw [this, hw, key]; field_simp
  · have : -(4 * M * (E - w) / (F M y * V) * V + U * (-(4 * M * (E + w)) / (F M y * U))) =
        8 * M * w / F M y := by field_simp; ring
    rw [this, div_eq_iff hF]
    field_simp
    linear_combination (-w) * hFe

/-- A future causal step (`F U̇V̇ ≥ 0`, and time `T = ½(U + V)` growing) never lowers `U` or `V`. -/
theorem causal_step {F u v : ℝ} (hF : 0 < F) (h : 0 ≤ F * u * v) (ht : 0 < u + v) : 0 ≤ u ∧ 0 ≤ v := by
  have h1 : 0 ≤ u * v := by rw [mul_assoc] at h; exact nonneg_of_mul_nonneg_right h hF
  constructor <;> by_contra hn <;> push Not at hn <;> nlinarith

/-- **No causal curve joins the two exteriors, and none leaves the black hole or enters the white one** (`region`): along
functions `U`, `V` that never fall, region I (`U < 0 ≤ V`) is not reached from III (`0 ≤ U`, `V < 0`) nor III from I, what has
both signs `+` keeps them, and what comes to have both signs `−` had them before. -/
theorem regions {U V : ℝ → ℝ} (hU : Monotone U) (hV : Monotone V) {s t : ℝ} (h : s ≤ t) :
    (0 ≤ U s → V s < 0 → ¬ (U t < 0 ∧ 0 ≤ V t)) ∧ (U s < 0 → 0 ≤ V s → ¬ (0 ≤ U t ∧ V t < 0)) ∧
    (0 ≤ U s → 0 ≤ V s → 0 ≤ U t ∧ 0 ≤ V t) ∧ (U t < 0 → V t < 0 → U s < 0 ∧ V s < 0) := by
  have hu := hU h
  have hv := hV h
  refine ⟨fun a _ c => ?_, fun _ b c => ?_, fun a b => ⟨a.trans hu, b.trans hv⟩, fun a b => ⟨hu.trans_lt a, hv.trans_lt b⟩⟩
  · linarith [c.1]
  · linarith [c.2]

/-- **`bridge_radius`**: on the slice `T = const` with `|T| ≤ 1` the sphere at `X = 0` is the smallest, because
`−UV = X² − T²`. It has `(1 − y) eʸ = T²`, so it is `2M` at `T = 0` and gone at `T = ±1`. -/
theorem bridge {T X a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (h0 : P a = -(T * T)) (h : P b = -((T - X) * (T + X))) :
    a ≤ b ∧ (1 - a) * exp a = T ^ 2 ∧ (T = 0 → a = 1) ∧ (T ^ 2 = 1 → a = 0) := by
  refine ⟨?_, ?_, fun hT => ?_, fun hT => ?_⟩
  · exact (strictMonoOn_P.le_iff_le ha hb).mp (by rw [h0, h]; nlinarith [sq_nonneg X])
  · unfold P at h0; linear_combination -h0
  · exact strictMonoOn_P.injOn ha (mem_Ici.mpr zero_le_one) (by rw [h0, hT]; simp [P])
  · exact strictMonoOn_P.injOn ha (mem_Ici.mpr le_rfl) (by rw [h0]; simp [P]; linarith)

end Motion

/-! ### A body out of the white hole and into the black one (`Cycloid`) -/

section Cycloid
variable {M R α η : ℝ}

/-- `r` -/
noncomputable def radius (R η : ℝ) : ℝ := R * cos (η / 2) ^ 2
/-- `V` for `e = 1`, `−U` for `e = −1` -/
noncomputable def branch (M R α e η : ℝ) : ℝ :=
  (α * cos (η / 2) + e * sin (η / 2)) *
    exp (radius R η / (4 * M) + e * (α / 2 * (η + R / (4 * M) * (η + sin η))))

lemma sin_half (η : ℝ) : sin η = 2 * sin (η / 2) * cos (η / 2) := by
  rw [← sin_two_mul]; congr 1; ring
lemma cos_half (η : ℝ) : cos η = 2 * cos (η / 2) ^ 2 - 1 := by
  rw [← cos_two_mul]; congr 1; ring

lemma hasDerivAt_radius : HasDerivAt (radius R) (-(R * cos (η / 2) * sin (η / 2))) η := by
  have h := (((hasDerivAt_id' η).div_const 2).cos.pow 2).const_mul R
  refine h.congr_deriv ?_
  push_cast; ring

/-- `at` is on the chart: `V · (−U) = (r/2M − 1) e^{r/2M}` with `α² = R/2M − 1`, on both sides of the horizons and at them. -/
theorem cycloid_radius (hM : M ≠ 0) (hα : α ^ 2 = R / (2 * M) - 1) :
    branch M R α 1 η * branch M R α (-1) η = P (radius R η / (2 * M)) := by
  have e : ∀ c d : ℝ, exp (c + 1 * d) * exp (c + -1 * d) = exp (2 * c) := fun c d => by rw [← exp_add]; congr 1; ring
  have h2 : 2 * (radius R η / (4 * M)) = radius R η / (2 * M) := by field_simp; ring
  have h3 := sin_sq_add_cos_sq (η / 2)
  have h4 := e (radius R η / (4 * M)) (α / 2 * (η + R / (4 * M) * (η + sin η)))
  rw [h2] at h4
  have h5 : (α * cos (η / 2) + 1 * sin (η / 2)) * (α * cos (η / 2) + -1 * sin (η / 2)) = radius R η / (2 * M) - 1 := by
    unfold radius
    linear_combination cos (η / 2) ^ 2 * hα - h3
  unfold branch P
  rw [← h5, ← h4]; ring

/-- **It falls freely**: with `τ' = √(R³/8M)(1 + cos η)`, `ṙ² = E² − (1 − 2M/r)`, `E² = 1 − 2M/R` (`energy`). `κ` is the square
root. -/
theorem cycloid_fall {κ : ℝ} (hM : M ≠ 0) (hR : R ≠ 0) (hκ : κ ^ 2 = R ^ 3 / (8 * M)) (hc : cos (η / 2) ≠ 0) :
    HasDerivAt (fun η => κ * (η + sin η)) (κ * (2 * cos (η / 2) ^ 2)) η ∧
    (-(R * cos (η / 2) * sin (η / 2)) / (κ * (2 * cos (η / 2) ^ 2))) ^ 2 =
      (1 - 2 * M / R) - (1 - 2 * M / radius R η) := by
  constructor
  · exact (((hasDerivAt_id' η).add (hasDerivAt_sin η)).const_mul κ).congr_deriv (by rw [cos_half]; ring)
  · have h3 := sin_sq_add_cos_sq (η / 2)
    have h8 : κ ^ 2 * (8 * M) = R ^ 3 := by rw [hκ]; field_simp
    have hκ0 : κ ≠ 0 := by rintro rfl; apply hR; simpa using h8.symm
    unfold radius
    rw [div_pow, div_eq_iff (by positivity)]
    field_simp
    linear_combination (-(sin (η / 2) ^ 2)) * h8 + (8 * M * κ ^ 2) * h3

/-- And it moves as a body of energy `E` does: `V̇/V = (E + ṙ)/(4MA)`, `U̇/U = (ṙ − E)/(4MA)`, with `E = α/β`, `β² = 1 + α²`,
`dτ/dη = 2Mβ³ cos²(η/2)`, `ṙ = −tan(η/2)/β`, wherever it is not on a horizon. With `cycloid_radius` this is `radial_velocity`. -/
theorem cycloid_null {β e : ℝ} (he : e ^ 2 = 1) (hM : M ≠ 0) (hR : R = 2 * M * β ^ 2) (hβ : β ^ 2 = 1 + α ^ 2) (hβ0 : β ≠ 0)
    (hc : cos (η / 2) ≠ 0) (hb : α * cos (η / 2) + e * sin (η / 2) ≠ 0) (hb' : α * cos (η / 2) - e * sin (η / 2) ≠ 0) :
    HasDerivAt (branch M R α e) (branch M R α e η * ((e * (α / β) - sin (η / 2) / (β * cos (η / 2))) /
      (4 * M * (1 - 2 * M / radius R η)) * (2 * M * β ^ 3 * cos (η / 2) ^ 2))) η := by
  have h3 := sin_sq_add_cos_sq (η / 2)
  have hs : HasDerivAt (fun η => sin (η / 2)) (cos (η / 2) / 2) η :=
    ((hasDerivAt_id' η).div_const 2).sin.congr_deriv (by ring)
  have hk : HasDerivAt (fun η => cos (η / 2)) (-(sin (η / 2) / 2)) η :=
    ((hasDerivAt_id' η).div_const 2).cos.congr_deriv (by ring)
  have hsin : HasDerivAt sin (2 * cos (η / 2) ^ 2 - 1) η := (hasDerivAt_sin η).congr_deriv (cos_half η)
  have a := (hk.const_mul α).add (hs.const_mul e)
  have x := ((hasDerivAt_radius (R := R) (η := η)).div_const (4 * M)).add
    ((((hasDerivAt_id' η).add (((hasDerivAt_id' η).add hsin).const_mul (R / (4 * M)))).const_mul (α / 2)).const_mul e)
  refine (a.mul x.exp).congr_deriv ?_
  have hA : 1 - 2 * M / radius R η =
      (α * cos (η / 2) + e * sin (η / 2)) * (α * cos (η / 2) - e * sin (η / 2)) / (β ^ 2 * cos (η / 2) ^ 2) := by
    unfold radius
    rw [hR]; field_simp
    linear_combination cos (η / 2) ^ 2 * hβ + h3 + sin (η / 2) ^ 2 * he
  have hq : R / (4 * M) = β ^ 2 / 2 := by rw [hR]; field_simp; ring
  have hq' : -(R * cos (η / 2) * sin (η / 2)) / (4 * M) = -(β ^ 2 / 2 * cos (η / 2) * sin (η / 2)) := by
    rw [← hq]; ring
  have rate : (α * cos (η / 2) + e * sin (η / 2)) * ((e * (α / β) - sin (η / 2) / (β * cos (η / 2))) /
      (4 * M * (1 - 2 * M / radius R η)) * (2 * M * β ^ 3 * cos (η / 2) ^ 2)) = e * β ^ 4 * cos (η / 2) ^ 3 / 2 := by
    rw [hA]; field_simp; linear_combination 4 * sin (η / 2) * he
  unfold branch
  simp only [Pi.add_apply, hq']
  rw [mul_right_comm _ (exp _) (_ / _ * _), rate, hq]
  generalize exp (radius R η / (4 * M) + e * (α / 2 * (η + β ^ 2 / 2 * (η + sin η)))) = X
  generalize sin (η / 2) = s at *
  generalize cos (η / 2) = c at *
  linear_combination X / 2 * ((α * s + α * β ^ 2 * c ^ 2 * s) * he - e * β ^ 2 * c * h3 - (e * c + e * β ^ 2 * c ^ 3) * hβ)

/-- `angle`: the radius at that angle is `r`. -/
theorem angle {r : ℝ} (hR : 0 < R) (h0 : 0 ≤ r) (h1 : r ≤ R) : radius R (2 * arccos √(r / R)) = r := by
  have h2 : √(r / R) ≤ 1 := sqrt_le_iff.mpr ⟨zero_le_one, by rw [one_pow, div_le_one hR]; exact h1⟩
  unfold radius
  rw [mul_div_cancel_left₀ _ two_ne_zero, cos_arccos (by linarith [sqrt_nonneg (r / R)]) h2, sq_sqrt (by positivity)]
  field_simp

end Cycloid

end GRKitChecks.Kruskal
