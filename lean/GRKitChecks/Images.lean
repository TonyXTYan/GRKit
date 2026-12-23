/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.LinearCombination

/-!
# Images, circular orbits and light times: what replaced bisection (GRKit `grkit-num`, `grkit-metric/circular.rs`,
`grkit-schwarzschild`)

* `root` is Chandrupatla's method. `keeps`: whatever the interpolation proposes, every step keeps a change of sign in the bracket and
  makes the bracket smaller, so `run_spec`: the answer is never further from a root than the width of the bracket it stops with.
  That it gets that width below rounding within its 200 steps is not proved: tests put it at up to about 150 on functions made to be hard.
  `inverse_quadratic`: the point it proposes.
* `excess_delta`, `near_time`, `captured_P`, `captured_time`, `sinh_cosh`: the changes of variable that keep a light ray near the photon sphere accurate.
-/

namespace GRKitChecks.Images

open Real

/-! ### Chandrupatla's method -/

section Root
variable {f : ℝ → ℝ}

/-- One step: `a` is the newest point and `b` the other end of the bracket, `t` the fraction proposed -/
noncomputable def step (f : ℝ → ℝ) (t : ℝ) (p : ℝ × ℝ) : ℝ × ℝ :=
  let x := p.1 + t * (p.2 - p.1)
  if (0 < f x) ↔ (0 < f p.1) then (x, p.2) else (x, p.1)

/-- The two ends disagree on the sign. -/
def Bracket (f : ℝ → ℝ) (p : ℝ × ℝ) : Prop := ¬ ((0 < f p.1) ↔ (0 < f p.2))

theorem keeps {t : ℝ} (t0 : 0 < t) (t1 : t < 1) {p : ℝ × ℝ} (h : Bracket f p) :
    Bracket f (step f t p) ∧ Set.uIcc (step f t p).1 (step f t p).2 ⊆ Set.uIcc p.1 p.2 ∧
      |(step f t p).2 - (step f t p).1| ≤ max t (1 - t) * |p.2 - p.1| := by
  obtain ⟨a, b⟩ := p
  have hx : a + t * (b - a) ∈ Set.uIcc a b := by
    rcases le_total a b with hab | hab
    · rw [Set.uIcc_of_le hab]; constructor <;> nlinarith
    · rw [Set.uIcc_of_ge hab]; constructor <;> nlinarith
  unfold step Bracket at *
  simp only at h ⊢
  split_ifs with hs
  · refine ⟨fun h' => h (hs.symm.trans h'), Set.uIcc_subset_uIcc hx Set.right_mem_uIcc, ?_⟩
    rw [show b - (a + t * (b - a)) = (1 - t) * (b - a) by ring, abs_mul, abs_of_pos (by linarith)]
    exact mul_le_mul_of_nonneg_right (le_max_right _ _) (abs_nonneg _)
  · refine ⟨hs, Set.uIcc_subset_uIcc hx Set.left_mem_uIcc, ?_⟩
    rw [show a - (a + t * (b - a)) = -(t * (b - a)) by ring, abs_neg, abs_mul, abs_of_pos t0]
    exact mul_le_mul_of_nonneg_right (le_max_left _ _) (abs_nonneg _)

/-- The search with any rule at all for `t`, as long as it stays strictly between 0 and 1: the code clamps it to `[least, 1 − least]`. -/
noncomputable def run (f : ℝ → ℝ) (t : ℕ → ℝ) : ℕ → ℝ × ℝ → ℝ × ℝ
  | 0, p => p
  | n + 1, p => step f (t n) (run f t n p)

/-- **`root`.** For a continuous function with a change of sign, a root lies in the bracket the search stops with, so either end is within
that bracket's width of it; and that bracket lies in the first one. -/
theorem run_spec (hf : Continuous f) {t : ℕ → ℝ} (ht : ∀ n, 0 < t n ∧ t n < 1) {p : ℝ × ℝ} (h : Bracket f p) (n : ℕ) :
    let q := run f t n p
    Set.uIcc q.1 q.2 ⊆ Set.uIcc p.1 p.2 ∧ ∃ r ∈ Set.uIcc q.1 q.2, f r = 0 ∧ |q.1 - r| ≤ |q.2 - q.1| ∧ |q.2 - r| ≤ |q.2 - q.1| := by
  intro q
  have key : ∀ n, Bracket f (run f t n p) ∧ Set.uIcc (run f t n p).1 (run f t n p).2 ⊆ Set.uIcc p.1 p.2 := fun n => by
    induction n with
    | zero => exact ⟨h, subset_rfl⟩
    | succ n ih => obtain ⟨a, b, -⟩ := keeps (ht n).1 (ht n).2 ih.1; exact ⟨a, b.trans ih.2⟩
  obtain ⟨k1, k2⟩ := key n
  refine ⟨k2, ?_⟩
  have h0 : (0 : ℝ) ∈ Set.uIcc (f q.1) (f q.2) := by
    have k1 : ¬ ((0 < f q.1) ↔ (0 < f q.2)) := k1
    rw [Set.mem_uIcc]
    by_cases h1 : 0 < f q.1 <;> by_cases h2 : 0 < f q.2
    · exact absurd ⟨fun _ => h2, fun _ => h1⟩ k1
    · exact Or.inr ⟨not_lt.mp h2, h1.le⟩
    · exact Or.inl ⟨not_lt.mp h1, h2.le⟩
    · exact absurd ⟨fun h => absurd h h1, fun h => absurd h h2⟩ k1
  obtain ⟨r, hr, hr0⟩ := intermediate_value_uIcc hf.continuousOn h0
  refine ⟨r, hr, hr0, ?_, ?_⟩
  · rw [abs_sub_comm]; exact Set.abs_sub_left_of_mem_uIcc hr
  · rw [abs_sub_comm q.2 q.1]
    have := Set.abs_sub_right_of_mem_uIcc hr
    rwa [abs_sub_comm q.2 q.1] at this

/-- The proposal: the value at 0 of the quadratic in `f` through the last three points -/
theorem inverse_quadratic {a b c fa fb fc : ℝ} (hab : fa ≠ fb) (hbc : fb ≠ fc) (hac : fa ≠ fc) (h : b ≠ a) :
    let t := fa / (fb - fa) * fc / (fb - fc) + (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb)
    a + t * (b - a) = a * (fb * fc) / ((fa - fb) * (fa - fc)) + b * (fa * fc) / ((fb - fa) * (fb - fc)) + c * (fa * fb) / ((fc - fa) * (fc - fb)) := by
  intro t
  have h1 := sub_ne_zero.mpr hab; have h2 := sub_ne_zero.mpr hbc; have h3 := sub_ne_zero.mpr hac; have h4 := sub_ne_zero.mpr h
  have h1' := sub_ne_zero.mpr hab.symm; have h2' := sub_ne_zero.mpr hbc.symm; have h3' := sub_ne_zero.mpr hac.symm
  simp only [t]
  rw [show fa - fb = -(fb - fa) by ring, show fa - fc = -(fc - fa) by ring, show fb - fc = -(fc - fb) by ring]
  field_simp
  ring

end Root

/-! ### Light near the photon sphere -/

section Light
variable {m b : ℝ}

/-- `Roots::from_excess`: with `b = b_c(1 + x)`, the `δ = (b − b_c)/b` that the roots are made from is `x/(1 + x)`. -/
theorem excess_delta {bc x : ℝ} (hb : bc ≠ 0) (hx : 1 + x ≠ 0) : (bc * (1 + x) - bc) / (bc * (1 + x)) = x / (1 + x) := by
  field_simp; ring

/-- `time_from_periapsis` near the turning point: in `w`, `u = u₂ − w²`, the factor `√(u₂ − u)` goes, with `c = 2m(u₃ − u₂)`. -/
theorem near_time {u₁ u₂ u₃ w : ℝ} (hw : 0 < w) (h1 : 0 < (u₂ - w ^ 2) - u₁) (h2 : 0 < 2 * m * (u₃ - u₂) + 2 * m * w ^ 2) (k : ℝ) :
    let u := u₂ - w ^ 2
    let P := 2 * m * (u - u₁) * (u - u₂) * (u - u₃)
    2 * w * (1 / (k * √P)) = 2 / (k * √((u - u₁) * (2 * m * (u₃ - u₂) + 2 * m * w ^ 2))) := by
  intro u P
  have e : P = w ^ 2 * ((u - u₁) * (2 * m * (u₃ - u₂) + 2 * m * w ^ 2)) := by simp only [P, u]; ring
  have q : 0 < √((u - u₁) * (2 * m * (u₃ - u₂) + 2 * m * w ^ 2)) := sqrt_pos.mpr (mul_pos h1 h2)
  rw [e, sqrt_mul (sq_nonneg w), sqrt_sq hw.le]
  field_simp

/-- `captured_leg`: about the photon sphere, `u = 1/3m + d`, the radicand is `A + 2m d²(d + 1/2m)` with `A = 1/b² − 1/b_c²`, which is
`(b_c − b)(b_c + b)/(b b_c)²`. -/
theorem captured_P (hm : 0 < m) (hb : b ≠ 0) {bc : ℝ} (hbc : bc ^ 2 = 27 * m ^ 2) (hbc0 : bc ≠ 0) (d : ℝ) :
    let u := 1 / (3 * m) + d
    1 / b ^ 2 - u ^ 2 + 2 * m * u ^ 3 = (bc - b) * (bc + b) / (b * bc) ^ 2 + 2 * m * d * d * (d + 1 / (2 * m)) := by
  intro u
  have e : (bc - b) * (bc + b) / (b * bc) ^ 2 = 1 / b ^ 2 - 1 / (27 * m ^ 2) := by rw [← hbc]; field_simp; ring
  rw [e]; simp only [u]; field_simp; ring

/-- Its time integrand: what is left of `1/(b u²(1 − 2mu)√P)` once the straight part `1/u²` is taken off, without a subtraction. -/
theorem captured_time {u P : ℝ} (hu : u ≠ 0) (hb : 0 < b) (hP : P = 1 / b ^ 2 - u ^ 2 * (1 - 2 * m * u)) (hP0 : 0 < P) (h1 : 1 - 2 * m * u ≠ 0) :
    let ε := 2 * m * u
    let sq := b * √P
    let x := b * b * u * u * (1 - ε)
    1 / (b * u ^ 2 * (1 - 2 * m * u) * √P) - 1 / u ^ 2 = (x / (1 + sq) + ε * sq) / ((1 - ε) * sq) * (1 / (u * u)) := by
  intro ε sq x
  have q := sqrt_pos.mpr hP0
  have s0 : 0 < sq := by positivity
  have s2 : sq ^ 2 = 1 - x := by
    simp only [sq, x, ε]; rw [mul_pow, sq_sqrt hP0.le, hP]; field_simp
  have e1 : x / (1 + sq) = 1 - sq := by rw [div_eq_iff (by positivity)]; linear_combination s2
  have h1 : 1 - ε ≠ 0 := h1
  rw [e1]
  have : b * u ^ 2 * (1 - 2 * m * u) * √P = u ^ 2 * (1 - ε) * sq := by simp only [sq, ε]; ring
  rw [this]; field_simp; ring

/-- `sinh_cosh`: both from one `expm1(|s|)`. -/
theorem sinh_cosh (s : ℝ) :
    let e := exp |s| - 1
    let f := e / (1 + e)
    let sh := 0.5 * (e + f)
    (if s < 0 then -sh else sh) = sinh s ∧ 1 + 0.5 * (e - f) = cosh s := by
  intro e f sh
  have hf : f = 1 - exp (-|s|) := by simp only [f, e]; rw [exp_neg]; have := exp_pos |s|; field_simp; ring
  have h1 : sh = sinh |s| := by simp only [sh]; rw [hf, sinh_eq]; simp only [e]; ring
  constructor
  · rw [h1]
    split_ifs with h
    · rw [abs_of_neg h, sinh_neg, neg_neg]
    · rw [abs_of_nonneg (not_lt.mp h)]
  · rw [hf, ← cosh_abs s, cosh_eq]; simp only [e]; ring

end Light

end GRKitChecks.Images
