/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Elliptic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Periodic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv

/-!
# Jacobi's functions and what the Kerr ray tracer does with them (GRKit `grkit-render/kerr`)

`sn u = sin φ` where `u = F(φ | m)`. The code goes from `u` to `φ` by Landen's transformation. With `(a, b)` one step
of the arithmetic–geometric mean and `c = (a − b)/2`,

    φ₀ = ½(φ₁ + asin((c₁/a₁) sin φ₁))   ⟹   J(φ₀; a₀, b₀) = ½ J(φ₁; a₁, b₁),
    J(φ; a, b) = ∫₀^φ dθ/√(a² cos²θ + b² sin²θ),

and once `a = b`, `J = φ/a`. So the loop is exact up to where it starts.
-/

namespace GRKitChecks.Jacobi

open Real MeasureTheory intervalIntegral

/-- The integrand -/
noncomputable def w (a b θ : ℝ) : ℝ := √(a ^ 2 * cos θ ^ 2 + b ^ 2 * sin θ ^ 2)
/-- `J(φ; a, b)`; `F(φ | m) = J(φ; 1, √(1 − m))` -/
noncomputable def J (a b φ : ℝ) : ℝ := ∫ θ in (0 : ℝ)..φ, 1 / w a b θ

section Basics
variable {a b : ℝ}

lemma w_pos (ha : 0 < a) (hb : 0 < b) (θ : ℝ) : 0 < w a b θ := by
  refine sqrt_pos.mpr ?_
  have h := cos_sq_add_sin_sq θ
  rcases (sq_nonneg (cos θ)).lt_or_eq with h1 | h1
  · positivity
  · rw [← h1] at h ⊢; rw [zero_add] at h; rw [h]; positivity

lemma w_cont (a b : ℝ) : Continuous (w a b) := by unfold w; fun_prop

lemma J_cont (ha : 0 < a) (hb : 0 < b) : Continuous fun θ => 1 / w a b θ :=
  continuous_const.div (w_cont a b) fun θ => (w_pos ha hb θ).ne'

theorem J_deriv (ha : 0 < a) (hb : 0 < b) (φ : ℝ) : HasDerivAt (J a b) (1 / w a b φ) φ :=
  integral_hasDerivAt_right ((J_cont ha hb).intervalIntegrable _ _)
    ((J_cont ha hb).stronglyMeasurableAtFilter _ _) (J_cont ha hb).continuousAt

lemma J_strictMono (ha : 0 < a) (hb : 0 < b) : StrictMono (J a b) :=
  strictMono_of_deriv_pos fun φ => by
    rw [(J_deriv ha hb φ).deriv]; exact one_div_pos.mpr (w_pos ha hb φ)

/-- The last level: `φ/a ≤ J ≤ φ/b` for `b ≤ a`, one number when they agree. -/
theorem J_last (hb : 0 < b) (hba : b ≤ a) {φ : ℝ} (hφ : 0 ≤ φ) : φ / a ≤ J a b φ ∧ J a b φ ≤ φ / b := by
  have ha : 0 < a := hb.trans_le hba
  have hw : ∀ θ, b ≤ w a b θ ∧ w a b θ ≤ a := fun θ => by
    have h := cos_sq_add_sin_sq θ
    have h2 : b ^ 2 ≤ a ^ 2 := by gcongr
    constructor
    · refine le_sqrt_of_sq_le ?_
      nlinarith [mul_nonneg (sub_nonneg.mpr h2) (sq_nonneg (cos θ))]
    · refine (sqrt_le_left ha.le).mpr ?_
      nlinarith [mul_nonneg (sub_nonneg.mpr h2) (sq_nonneg (sin θ))]
  have hi := (J_cont ha hb).intervalIntegrable (μ := volume) 0 φ
  constructor
  · have := integral_mono_on hφ (_root_.intervalIntegrable_const (c := 1 / a)) hi fun θ _ =>
      one_div_le_one_div_of_le (w_pos ha hb θ) (hw θ).2
    rw [intervalIntegral.integral_const, smul_eq_mul, sub_zero] at this
    rw [J]; convert this using 1; ring
  · have := integral_mono_on hφ hi (_root_.intervalIntegrable_const (c := 1 / b)) fun θ _ =>
      one_div_le_one_div_of_le hb (hw θ).1
    rw [intervalIntegral.integral_const, smul_eq_mul, sub_zero] at this
    rw [J]; convert this using 1; ring

/-- **`f`, `reduce`: whole half-periods come out**, `J(φ + πj) = J(φ) + j J(π)`. -/
theorem J_shift (ha : 0 < a) (hb : 0 < b) (φ : ℝ) (j : ℤ) : J a b (φ + j * π) = J a b φ + j * J a b π := by
  have hp : Function.Periodic (fun θ => 1 / w a b θ) π := fun θ => by simp [w, cos_add_pi, sin_add_pi]
  have hi : ∀ x y, IntervalIntegrable (fun θ => 1 / w a b θ) volume x y := fun x y =>
    (J_cont ha hb).intervalIntegrable x y
  rw [J, ← integral_add_adjacent_intervals (hi 0 φ) (hi φ (φ + j * π))]
  congr 1
  have := hp.intervalIntegral_add_zsmul_eq j φ (fun x y => hi x y)
  rw [zsmul_eq_mul, zsmul_eq_mul] at this
  rw [this, J, hp.intervalIntegral_add_eq φ 0, zero_add]

/-- and `J(π) = 2 J(π/2)`: `F(φ + π) = F(φ) + 2K`. -/
theorem J_pi (ha : 0 < a) (hb : 0 < b) : J a b π = 2 * J a b (π / 2) := by
  have hi : ∀ x y, IntervalIntegrable (fun θ => 1 / w a b θ) volume x y := fun x y =>
    (J_cont ha hb).intervalIntegrable x y
  have h1 : ∫ θ in (π / 2)..π, 1 / w a b θ = ∫ θ in (0 : ℝ)..(π / 2), 1 / w a b θ := by
    have := integral_comp_sub_left (fun θ => 1 / w a b θ) π (a := 0) (b := π / 2)
    simp only [sub_zero] at this
    rw [show π - π / 2 = π / 2 by ring] at this
    rw [← this]
    exact integral_congr fun θ _ => by simp [w, cos_pi_sub, sin_pi_sub]
  rw [J, ← integral_add_adjacent_intervals (hi 0 (π / 2)) (hi (π / 2) π), h1, J]; ring

end Basics

/-! ### Landen's step -/

section Landen
variable {a b : ℝ}

/-- The amplitude one level up -/
noncomputable def up (k φ : ℝ) : ℝ := 1 / 2 * (φ + arcsin (k * sin φ))

lemma k_sin {k : ℝ} (h0 : 0 ≤ k) (h1 : k < 1) (φ : ℝ) : -1 < k * sin φ ∧ k * sin φ < 1 := by
  have := neg_one_le_sin φ; have := sin_le_one φ
  constructor <;> nlinarith

lemma up_deriv {k : ℝ} (h0 : 0 ≤ k) (h1 : k < 1) (φ : ℝ) :
    HasDerivAt (up k) (1 / 2 * (1 + 1 / √(1 - (k * sin φ) ^ 2) * (k * cos φ))) φ := by
  obtain ⟨s1, s2⟩ := k_sin h0 h1 φ
  have h : HasDerivAt (fun φ => arcsin (k * sin φ)) (1 / √(1 - (k * sin φ) ^ 2) * (k * cos φ)) φ :=
    HasDerivAt.comp φ (h₂ := arcsin) (h := fun φ => k * sin φ) (hasDerivAt_arcsin s1.ne' s2.ne)
      ((hasDerivAt_sin φ).const_mul k)
  have h2 : HasDerivAt (fun φ => 1 / 2 * (φ + arcsin (k * sin φ)))
      (1 / 2 * (1 + 1 / √(1 - (k * sin φ) ^ 2) * (k * cos φ))) φ := ((hasDerivAt_id' φ).add h).const_mul (1 / 2)
  exact h2

/-- The two integrands, `w₁ = A D` and `w₀ = A (D + k cos φ)`, `D = √(1 − k² sin²φ)` -/
lemma landen_w {A g k : ℝ} (hA : 0 < A) (h0 : 0 ≤ k) (h1 : k < 1) (hg : g ^ 2 = A ^ 2 * (1 - k ^ 2)) (φ : ℝ) :
    let D := √(1 - (k * sin φ) ^ 2)
    0 < D ∧ 0 < D + k * cos φ ∧ w A g φ = A * D ∧ w (A * (1 + k)) (A * (1 - k)) (up k φ) = A * (D + k * cos φ) := by
  intro D
  obtain ⟨s1, s2⟩ := k_sin h0 h1 φ
  have hp : 0 < 1 - (k * sin φ) ^ 2 := by nlinarith
  have hD0 : 0 < D := sqrt_pos.mpr hp
  have hD2 : D ^ 2 = 1 - (k * sin φ) ^ 2 := sq_sqrt hp.le
  have hsc := cos_sq_add_sin_sq φ
  have hk2 : k ^ 2 < 1 := by nlinarith
  have hkc : 0 < D + k * cos φ := by
    have h1 : (k * cos φ) ^ 2 < D ^ 2 := by
      have e : D ^ 2 - (k * cos φ) ^ 2 = 1 - k ^ 2 := by rw [hD2]; linear_combination (-k ^ 2) * hsc
      linarith
    have := abs_lt_of_sq_lt_sq h1 hD0.le
    linarith [(abs_lt.mp this).1]
  refine ⟨hD0, hkc, ?_, ?_⟩
  · have : A ^ 2 * cos φ ^ 2 + g ^ 2 * sin φ ^ 2 = (A * D) ^ 2 := by
      rw [mul_pow, hD2, hg]; linear_combination A ^ 2 * hsc
    rw [w, this]; exact sqrt_sq (by positivity)
  · have hc2 : cos (2 * up k φ) = cos φ * D - k * sin φ ^ 2 := by
      rw [up, show 2 * (1 / 2 * (φ + arcsin (k * sin φ))) = φ + arcsin (k * sin φ) by ring, cos_add,
        cos_arcsin, sin_arcsin s1.le s2.le]; ring
    have h1 : cos (up k φ) ^ 2 = (1 + cos (2 * up k φ)) / 2 := by rw [cos_two_mul]; ring
    have h2 : sin (up k φ) ^ 2 = (1 - cos (2 * up k φ)) / 2 := by rw [sin_sq, h1]; ring
    have : (A * (1 + k)) ^ 2 * cos (up k φ) ^ 2 + (A * (1 - k)) ^ 2 * sin (up k φ) ^ 2 = (A * (D + k * cos φ)) ^ 2 := by
      rw [h1, h2, hc2]
      linear_combination (-A ^ 2) * hD2 - A ^ 2 * k ^ 2 * hsc
    rw [w, this]; exact sqrt_sq (by positivity)

/-- **Landen's transformation** -/
theorem landen {a b : ℝ} (hb : 0 < b) (hba : b ≤ a) (φ : ℝ) :
    J a b (up ((a - b) / (a + b)) φ) = 1 / 2 * J ((a + b) / 2) √(a * b) φ := by
  have ha : 0 < a := hb.trans_le hba
  obtain ⟨k, hk⟩ : ∃ k, k = (a - b) / (a + b) := ⟨_, rfl⟩
  obtain ⟨A, hA⟩ : ∃ A, A = (a + b) / 2 := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g, g = √(a * b) := ⟨_, rfl⟩
  have hA0 : 0 < A := by rw [hA]; positivity
  have hk0 : 0 ≤ k := by rw [hk]; exact div_nonneg (by linarith) (by positivity)
  have hk1 : k < 1 := by rw [hk, div_lt_one (by positivity)]; linarith
  have hg0 : 0 < g := by rw [hg]; exact sqrt_pos.mpr (by positivity)
  have hg2 : g ^ 2 = A ^ 2 * (1 - k ^ 2) := by
    rw [hg, sq_sqrt (by positivity), hA, hk]; field_simp; ring
  have ea : a = A * (1 + k) := by rw [hA, hk]; field_simp; ring
  have eb : b = A * (1 - k) := by rw [hA, hk]; field_simp; ring
  rw [← hk, ← hA, ← hg]
  have hd : ∀ φ, HasDerivAt (fun φ => J a b (up k φ) - 1 / 2 * J A g φ) 0 φ := fun φ => by
    obtain ⟨hD0, hkc, e1, e2⟩ := landen_w hA0 hk0 hk1 hg2 φ
    refine (((J_deriv ha hb _).comp φ (up_deriv hk0 hk1 φ)).sub ((J_deriv hA0 hg0 φ).const_mul (1 / 2))).congr_deriv ?_
    rw [← ea, ← eb] at e2
    rw [e1, e2]
    generalize √(1 - (k * sin φ) ^ 2) = D at *
    field_simp; ring
  have h := is_const_of_deriv_eq_zero (fun x => (hd x).differentiableAt) (fun x => (hd x).deriv) φ 0
  have h0 : up k 0 = 0 := by simp [up]
  have z : ∀ a b, J a b 0 = 0 := fun a b => by rw [J, integral_same]
  simp only [h0, z] at h
  linarith

/-- **`sncndn`'s loop.** Levels `a_{j+1} = (a_j + b_j)/2`, `b_{j+1} = √(a_j b_j)`; amplitudes from the deepest level up.
Whatever amplitude `φ_n` it starts from, the one it ends with satisfies `J(φ₀; a₀, b₀) = 2⁻ⁿ J(φ_n; a_n, b_n)`. The
code starts from `φ_n = 2ⁿ a_n u`, so by `J_last` it returns `sin φ₀` for an argument between `u` and `(a_n/b_n) u`,
and its loop runs until `a_n − b_n` is below `10⁻¹⁶ a_n`. -/
theorem descend {a b φ : ℕ → ℝ} (h0 : 0 < b 0) (h1 : b 0 ≤ a 0) (ha : ∀ j, a (j + 1) = (a j + b j) / 2)
    (hb : ∀ j, b (j + 1) = √(a j * b j)) (n : ℕ)
    (hφ : ∀ j < n, φ j = up ((a j - b j) / 2 / a (j + 1)) (φ (j + 1))) :
    (0 < b n ∧ b n ≤ a n) ∧ J (a 0) (b 0) (φ 0) = 1 / 2 ^ n * J (a n) (b n) (φ n) := by
  induction n with
  | zero => exact ⟨⟨h0, h1⟩, by simp⟩
  | succ n ih =>
    obtain ⟨⟨p1, p2⟩, h⟩ := ih fun j hj => hφ j (by omega)
    have p0 : 0 < a n := p1.trans_le p2
    refine ⟨⟨by rw [hb]; exact sqrt_pos.mpr (by positivity), ?_⟩, ?_⟩
    · rw [ha, hb]; exact (sqrt_le_left (by positivity)).mpr (by nlinarith [sq_nonneg (a n - b n)])
    · have hk : (a n - b n) / 2 / a (n + 1) = (a n - b n) / (a n + b n) := by rw [ha]; field_simp
      rw [h, hφ n (by omega), hk, landen p1 p2, ha, hb, pow_succ]; field_simp

end Landen

/-! ### The equations of motion they solve -/

/-- Jacobi's three functions, by the rules the rest needs -/
structure SnCnDn (m : ℝ) (s c d : ℝ → ℝ) : Prop where
  ds : ∀ u, HasDerivAt s (c u * d u) u
  dc : ∀ u, HasDerivAt c (-(s u * d u)) u
  dd : ∀ u, HasDerivAt d (-(m * s u * c u)) u
  sc : ∀ u, s u ^ 2 + c u ^ 2 = 1
  sd : ∀ u, d u ^ 2 = 1 - m * s u ^ 2

/-- **The functions `sncndn` returns are Jacobi's**: with `φ(u)` the inverse of `F(· | m) = J(·; 1, √(1 − m))`,
`sin φ`, `cos φ` and `√(1 − m sin²φ)` obey those rules. -/
theorem jacobi_exists {m : ℝ} (hm : m < 1) {am : ℝ → ℝ} (h : ∀ u, J 1 √(1 - m) (am u) = u) :
    SnCnDn m (fun u => sin (am u)) (fun u => cos (am u)) (fun u => √(1 - m * sin (am u) ^ 2)) := by
  have hb : 0 < √(1 - m) := sqrt_pos.mpr (by linarith)
  have hm' := J_strictMono one_pos hb
  have ew : ∀ θ, w 1 √(1 - m) θ = √(1 - m * sin θ ^ 2) := fun θ => by
    rw [w, sq_sqrt (by linarith), one_pow, one_mul, cos_sq']; congr 1; ring
  have hinv : ∀ φ, am (J 1 √(1 - m) φ) = φ := fun φ => hm'.injective (h _)
  have hmono : StrictMono am := fun x y hxy => by
    by_contra hc
    have := hm'.monotone (not_lt.mp hc)
    rw [h, h] at this; linarith
  have hcont : Continuous am := hmono.monotone.continuous_of_surjective fun φ => ⟨_, hinv φ⟩
  have hd : ∀ u, HasDerivAt am (√(1 - m * sin (am u) ^ 2)) u := fun u => by
    have h1 := HasDerivAt.of_local_left_inverse (f := J 1 √(1 - m)) (g := am) hcont.continuousAt
      (J_deriv one_pos hb (am u)) (one_div_pos.mpr (w_pos one_pos hb _)).ne' (Filter.Eventually.of_forall h)
    refine h1.congr_deriv ?_
    rw [one_div, inv_inv, ew]
  have hp : ∀ u, 0 < 1 - m * sin (am u) ^ 2 := fun u => by
    have := w_pos one_pos hb (am u); rw [ew] at this; exact sqrt_pos.mp this
  refine ⟨fun u => (hd u).sin.congr_deriv (by ring), fun u => (hd u).cos.congr_deriv (by ring), fun u => ?_,
    fun u => sin_sq_add_cos_sq _, fun u => sq_sqrt (hp u).le⟩
  have h2 := (((hd u).sin.fun_pow 2).const_mul m).const_sub 1
  refine (h2.sqrt (hp u).ne').congr_deriv ?_
  have := sqrt_pos.mpr (hp u)
  push_cast; field_simp

section Motion
variable {m : ℝ} {s c d : ℝ → ℝ} (h : SnCnDn m s c d)
include h

/-- **Polar motion, `η > 0`**: `u = √u₊ cn(κτ | m)` solves `(du/dτ)² = a²(u₊ − u²)(u² − u₋)`, `κ² = a²(u₊ − u₋)`,
`m = u₊/(u₊ − u₋)`. -/
theorem polar_cn {a κ q up um : ℝ} (hq : q ^ 2 = up) (hκ : κ ^ 2 = a ^ 2 * (up - um)) (hm : m * (up - um) = up) (τ : ℝ) :
    HasDerivAt (fun τ => q * c (κ * τ)) (-(q * κ * s (κ * τ) * d (κ * τ))) τ ∧
      (-(q * κ * s (κ * τ) * d (κ * τ))) ^ 2 =
        a ^ 2 * (up - (q * c (κ * τ)) ^ 2) * ((q * c (κ * τ)) ^ 2 - um) := by
  have hk : HasDerivAt (fun τ => κ * τ) κ τ := by simpa using (hasDerivAt_id' τ).const_mul κ
  refine ⟨(((h.dc _).comp τ hk).const_mul q).congr_deriv (by ring), ?_⟩
  have h1 := h.sc (κ * τ); have h2 := h.sd (κ * τ)
  have hc : c (κ * τ) ^ 2 = 1 - s (κ * τ) ^ 2 := by linarith
  rw [neg_sq, mul_pow, mul_pow, mul_pow, mul_pow, h2, hq, hκ, hc]
  linear_combination (-(up * a ^ 2 * s (κ * τ) ^ 4)) * hm

/-- **and `η < 0`**: `u = √u₊ dn(κτ | m)`, `κ² = a² u₊`, `m = (u₊ − u₋)/u₊`. -/
theorem polar_dn {a κ q up um : ℝ} (hq : q ^ 2 = up) (hκ : κ ^ 2 = a ^ 2 * up) (hm : m * up = up - um) (τ : ℝ) :
    HasDerivAt (fun τ => q * d (κ * τ)) (-(q * κ * m * s (κ * τ) * c (κ * τ))) τ ∧
      (-(q * κ * m * s (κ * τ) * c (κ * τ))) ^ 2 =
        a ^ 2 * (up - (q * d (κ * τ)) ^ 2) * ((q * d (κ * τ)) ^ 2 - um) := by
  have hk : HasDerivAt (fun τ => κ * τ) κ τ := by simpa using (hasDerivAt_id' τ).const_mul κ
  refine ⟨(((h.dd _).comp τ hk).const_mul q).congr_deriv (by ring), ?_⟩
  have h1 := h.sc (κ * τ); have h2 := h.sd (κ * τ)
  have hc : c (κ * τ) ^ 2 = 1 - s (κ * τ) ^ 2 := by linarith
  have e : um = up - m * up := by linarith
  rw [neg_sq, mul_pow, mul_pow, mul_pow, mul_pow, mul_pow, h2, hq, hκ, hc, e]; ring

/-- **`KerrCf::at`: the bound radial motion.** `r = r₃ + (r₂ − r₃)/(1 − h sn²(κλ | m))` solves
`(dr/dλ)² = (1 − E²)(r₁ − r)(r − r₂)(r − r₃)(r − r₄)`. -/
theorem radial_bound {r₁ r₂ r₃ r₄ e n κ : ℝ} (h13 : r₁ - r₃ ≠ 0) (h24 : r₂ - r₄ ≠ 0)
    (hn : n = (r₁ - r₂) / (r₁ - r₃)) (hm : m = (r₁ - r₂) * (r₃ - r₄) / ((r₁ - r₃) * (r₂ - r₄)))
    (hκ : κ ^ 2 = e * (r₁ - r₃) * (r₂ - r₄) / 4) (τ : ℝ) (hne : 1 - n * s (κ * τ) ^ 2 ≠ 0) :
    let r := fun τ => r₃ + (r₂ - r₃) / (1 - n * s (κ * τ) ^ 2)
    let v := 2 * κ * n * (r₂ - r₃) * s (κ * τ) * c (κ * τ) * d (κ * τ) / (1 - n * s (κ * τ) ^ 2) ^ 2
    HasDerivAt r v τ ∧ v ^ 2 = e * (r₁ - r τ) * (r τ - r₂) * (r τ - r₃) * (r τ - r₄) := by
  intro r v
  have hk : HasDerivAt (fun τ => κ * τ) κ τ := by simpa using (hasDerivAt_id' τ).const_mul κ
  constructor
  · have h1 := ((((h.ds _).comp τ hk).fun_pow 2).const_mul n).const_sub 1
    refine (((hasDerivAt_const τ (r₂ - r₃)).div h1 hne).const_add r₃).congr_deriv ?_
    simp only [v, Function.comp]; push_cast; field_simp; ring
  · have h1 := h.sc (κ * τ); have h2 := h.sd (κ * τ)
    have hc : c (κ * τ) ^ 2 = 1 - s (κ * τ) ^ 2 := by linarith
    have e1 : v ^ 2 = 4 * κ ^ 2 * n ^ 2 * (r₂ - r₃) ^ 2 * s (κ * τ) ^ 2 * (1 - s (κ * τ) ^ 2) *
        (1 - m * s (κ * τ) ^ 2) / (1 - n * s (κ * τ) ^ 2) ^ 4 := by
      simp only [v]; rw [div_pow, ← pow_mul, ← h2, ← hc]; ring
    rw [e1, hκ]
    simp only [r]
    generalize s (κ * τ) ^ 2 = S at *
    have f1 : r₁ - (r₃ + (r₂ - r₃) / (1 - n * S)) = (r₁ - r₂) * (1 - S) / (1 - n * S) := by
      field_simp; rw [hn]; field_simp; ring
    have f2 : r₃ + (r₂ - r₃) / (1 - n * S) - r₂ = (r₂ - r₃) * (n * S) / (1 - n * S) := by field_simp; ring
    have f3 : r₃ + (r₂ - r₃) / (1 - n * S) - r₃ = (r₂ - r₃) / (1 - n * S) := by ring
    have f4 : r₃ + (r₂ - r₃) / (1 - n * S) - r₄ = (r₂ - r₄) * (1 - m * S) / (1 - n * S) := by
      field_simp; rw [hn, hm]; field_simp; ring
    rw [f1, f2, f3, f4]
    have hn' : n * (r₁ - r₃) = r₁ - r₂ := by rw [hn]; field_simp
    field_simp
    rw [← hn']; ring

/-- `KerrCf`'s vertical motion: `z = z₋ sn(σλ | z₋²/z₊²)`, `σ² = β z₊²`, solves `(dz/dλ)² = β(z₋² − z²)(z₊² − z²)`. -/
theorem polar_sn {β σ z₀ um up : ℝ} (hz : z₀ ^ 2 = um) (hup : up ≠ 0) (hσ : σ ^ 2 = β * up) (hm : m = um / up) (τ : ℝ) :
    HasDerivAt (fun τ => z₀ * s (σ * τ)) (z₀ * σ * c (σ * τ) * d (σ * τ)) τ ∧
      (z₀ * σ * c (σ * τ) * d (σ * τ)) ^ 2 = β * (um - (z₀ * s (σ * τ)) ^ 2) * (up - (z₀ * s (σ * τ)) ^ 2) := by
  have hk : HasDerivAt (fun τ => σ * τ) σ τ := by simpa using (hasDerivAt_id' τ).const_mul σ
  refine ⟨(((h.ds _).comp τ hk).const_mul z₀).congr_deriv (by ring), ?_⟩
  have h1 := h.sc (σ * τ); have h2 := h.sd (σ * τ)
  have hc : c (σ * τ) ^ 2 = 1 - s (σ * τ) ^ 2 := by linarith
  rw [mul_pow, mul_pow, mul_pow, mul_pow, hc, h2, hz, hσ, hm]; field_simp

/-- **The one integral in `brackets` that is not standard**: `∫ du/(1 − n sn²)²`, given `E(u)` and `Π(n; u)`. -/
theorem double_pole {n : ℝ} (hn1 : n - 1 ≠ 0) (hmn : m - n ≠ 0) {Eu Pu : ℝ → ℝ} (u : ℝ)
    (hE : HasDerivAt Eu (d u ^ 2) u) (hP : HasDerivAt Pu (1 / (1 - n * s u ^ 2)) u) (hne : 1 - n * s u ^ 2 ≠ 0) :
    HasDerivAt (fun u => (n * Eu u + (m - n) * u + (2 * n * m + 2 * n - n ^ 2 - 3 * m) * Pu u -
      n ^ 2 * (s u * c u * d u / (1 - n * s u ^ 2))) / (2 * (m - n) * (n - 1))) (1 / (1 - n * s u ^ 2) ^ 2) u := by
  have h1 := (((h.ds u).fun_pow 2).const_mul n).const_sub 1
  have h2 := ((((h.ds u).mul (h.dc u)).mul (h.dd u)).div h1 hne).const_mul (n ^ 2)
  refine ((((hE.const_mul n).add ((hasDerivAt_id' u).const_mul (m - n))).add
    (hP.const_mul (2 * n * m + 2 * n - n ^ 2 - 3 * m))).sub h2 |>.div_const (2 * (m - n) * (n - 1))).congr_deriv ?_
  have e1 := h.sc u; have e2 := h.sd u
  have hc : c u ^ 2 = 1 - s u ^ 2 := by linarith
  simp only [Pi.mul_apply]
  push_cast
  have key : ((c u * d u * c u + s u * -(s u * d u)) * d u + s u * c u * -(m * s u * c u)) * (1 - n * s u ^ 2) -
      s u * c u * d u * -(n * (2 * s u ^ (2 - 1) * (c u * d u))) =
      (c u ^ 2 * d u ^ 2 - s u ^ 2 * d u ^ 2 - m * s u ^ 2 * c u ^ 2) * (1 - n * s u ^ 2) +
        2 * n * s u ^ 2 * c u ^ 2 * d u ^ 2 := by norm_num; ring
  rw [key, hc, e2]
  generalize s u ^ 2 = S at *
  field_simp; ring

omit h in
/-- The simple poles: `1/(r − r_h)` along the orbit is `n/n_h + (1 − n/n_h)/(1 − n_h sn²)`, over `r₂ − r_h`. -/
theorem simple_pole {r₂ r₃ rh n nh S : ℝ} (h2 : r₂ - rh ≠ 0) (h3 : r₃ - rh ≠ 0) (hn : n ≠ 0)
    (hnh : nh = (r₃ - rh) * n / (r₂ - rh)) (hS : 1 - n * S ≠ 0) (hS' : 1 - nh * S ≠ 0) :
    1 / (r₃ + (r₂ - r₃) / (1 - n * S) - rh) = (n / nh + (1 - n / nh) * (1 / (1 - nh * S))) / (r₂ - rh) := by
  have e1 : 1 - nh * S = ((r₂ - rh) - (r₃ - rh) * n * S) / (r₂ - rh) := by rw [hnh]; field_simp
  have hq : (r₂ - rh) - (r₃ - rh) * n * S ≠ 0 := fun h0 => hS' (by rw [e1, h0, zero_div])
  have e2 : r₃ + (r₂ - r₃) / (1 - n * S) - rh = ((r₂ - rh) - (r₃ - rh) * n * S) / (1 - n * S) := by
    field_simp; ring
  rw [e2, e1, hnh]
  generalize hx : r₂ - rh = x at *
  generalize hy : r₃ - rh = y at *
  field_simp; ring

end Motion

end GRKitChecks.Jacobi
