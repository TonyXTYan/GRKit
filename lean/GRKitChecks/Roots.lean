/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.LinearCombination

/-!
# The Kerr quartic, complex square roots, and `3m`

`grkit-render/kerr/{roots,cx}.rs`, and `three_m` of `grkit-arrival`. Bisection is `SRKitChecks.Roots`.
-/

namespace GRKitChecks.Roots

open Real

/-! ### The Kerr quartic -/

/-- `quad`: with `t = −p/2 ∓ √(p²/4 − q)`, the roots of `x² + px + q` are `t` and `q/t`. -/
theorem quad {p q S t : ℝ} (hS : S ^ 2 = 0.25 * p * p - q) (ht : t = -0.5 * p - S) (h0 : t ≠ 0) (x : ℝ) :
    x ^ 2 + p * x + q = (x - t) * (x - q / t) := by
  have h : t ^ 2 + p * t + q = 0 := by rw [ht]; norm_num at hS ⊢; linear_combination hS
  field_simp; linear_combination x * h

/-- `quad`, the complex pair -/
theorem quad_complex {p q S : ℝ} (hS : S ^ 2 = -(0.25 * p * p - q)) :
    ((-0.5 * p : ℝ) + S * Complex.I) ^ 2 + p * ((-0.5 * p : ℝ) + S * Complex.I) + q = (0 : ℂ) := by
  have h : (S : ℂ) ^ 2 = -(0.25 * p * p - q) := by
    have := congrArg (fun r : ℝ => (r : ℂ)) hS
    push_cast at this; norm_num at this ⊢; linear_combination this
  push_cast; norm_num at h ⊢
  linear_combination (S : ℂ) ^ 2 * Complex.I_sq - h

/-- `roots`: Ferrari's factors. `y` solves the resolvent cubic and `s² = y − A`. -/
theorem ferrari {A B C y s : ℝ} (hs : s ^ 2 = y - A) (h0 : s ≠ 0)
    (hy : y ^ 3 - A * y ^ 2 - 4 * C * y + (4 * A * C - B ^ 2) = 0) (r : ℝ) :
    r ^ 4 + A * r ^ 2 + B * r + C =
      (r ^ 2 - s * r + (0.5 * y + B / (2 * s))) * (r ^ 2 + s * r + (0.5 * y - B / (2 * s))) := by
  have hC : (0.5 * y) ^ 2 - (B / (2 * s)) ^ 2 = C := by
    have : (y ^ 2 - 4 * C) * s ^ 2 = B ^ 2 := by rw [hs]; linear_combination hy
    norm_num; field_simp; linear_combination this
  have hB : s * (B / (2 * s)) = B / 2 := by field_simp
  norm_num at hC ⊢
  linear_combination -hC + r ^ 2 * hs - 2 * r * hB

/-- `resolvent`: the cubic is `−B²` at `y = A`, so it has a root at or above `A`. -/
theorem resolvent_root (A B C : ℝ) : ∃ y, A ≤ y ∧ y ^ 3 - A * y ^ 2 - 4 * C * y + (4 * A * C - B ^ 2) = 0 := by
  set f : ℝ → ℝ := fun y => y ^ 3 - A * y ^ 2 - 4 * C * y + (4 * A * C - B ^ 2) with hf
  set Y := |A| + 4 * |C| + B ^ 2 + 1 with hY
  have hA := abs_nonneg A
  have hC := abs_nonneg C
  have hAY : A ≤ Y := by have := le_abs_self A; have := sq_nonneg B; linarith
  have h1 : f A ≤ 0 := by simp only [hf]; nlinarith [sq_nonneg B]
  have h2 : 0 ≤ f Y := by
    have e : f Y = (Y - A) * (Y ^ 2 - 4 * C) - B ^ 2 := by simp only [hf]; ring
    have h3 : 1 ≤ Y := by have := sq_nonneg B; linarith
    have h4 : 1 + B ^ 2 ≤ Y - A := by have := le_abs_self A; linarith
    have h5 : 1 ≤ Y ^ 2 - 4 * C := by
      have := le_abs_self C
      have := sq_nonneg B
      nlinarith
    rw [e]; nlinarith [sq_nonneg B]
  obtain ⟨y, hy, h⟩ := intermediate_value_Icc hAY (by fun_prop : Continuous f).continuousOn ⟨h1, h2⟩
  exact ⟨y, hy.1, h⟩

/-- `cx::sqrt`: with `r = |z|`, both branches give a square root with real part not negative. -/
theorem csqrt {x y r : ℝ} (hr : r ^ 2 = x ^ 2 + y ^ 2) (hr0 : 0 ≤ r) (hz : x ≠ 0 ∨ y ≠ 0) :
    (0 ≤ x → let t := √(0.5 * (r + x)); t ^ 2 - (y / (2 * t)) ^ 2 = x ∧ 2 * t * (y / (2 * t)) = y) ∧
      (x < 0 → ∀ σ : ℝ, σ ^ 2 = 1 → σ * |y| = y →
        let t := √(0.5 * (r - x)); (|y| / (2 * t)) ^ 2 - (σ * t) ^ 2 = x ∧ 2 * (|y| / (2 * t)) * (σ * t) = y) := by
  constructor
  · intro hx t
    have hp : 0 < r + x := by
      rcases hx.lt_or_eq with h | h
      · linarith
      · have hy : y ≠ 0 := by rcases hz with h' | h'
                              · exact absurd h.symm h'
                              · exact h'
        have : 0 < r ^ 2 := by rw [hr]; positivity
        have : 0 < r := by by_contra hc; have : r = 0 := le_antisymm (not_lt.mp hc) hr0; simp [this] at *
        linarith
    have ht : 0 < t := sqrt_pos.mpr (by norm_num; linarith)
    have ht2 : t ^ 2 = (r + x) / 2 := by simp only [t]; rw [sq_sqrt (by norm_num; linarith)]; norm_num; ring
    refine ⟨?_, by field_simp⟩
    rw [div_pow, mul_pow, ht2]
    have : r + x ≠ 0 := hp.ne'
    field_simp; linear_combination hr
  · intro hx σ hσ hy t
    have hp : 0 < r - x := by linarith
    have ht : 0 < t := sqrt_pos.mpr (by norm_num; linarith)
    have ht2 : t ^ 2 = (r - x) / 2 := by simp only [t]; rw [sq_sqrt (by norm_num; linarith)]; norm_num; ring
    constructor
    · rw [div_pow, mul_pow, mul_pow, hσ, ht2, sq_abs]
      have : r - x ≠ 0 := hp.ne'
      field_simp; linear_combination -hr
    · field_simp; linear_combination hy

/-! ### `3m`, enclosed -/

/-- **`three_m` encloses `3m`.** Write `m = M 2^e` with `M < 2^53`, and count in units of `2^e`. The floats near `3M`
are the multiples of `k = 1`, `2` or `4`, by size, and `s` is a nearest one. Then `s − 2m` and `m − (s − 2m)` are whole
numbers of units that fit in 53 bits, so the code's two subtractions are exact; their sign says on which side of `s`
the true `3m` lies, and the next float on that side is beyond it. -/
theorem three_m {M s k : ℤ} (hM : 0 ≤ M) (hM2 : M < 2 ^ 53)
    (hk : (3 * M < 2 ^ 53 ∧ k = 1) ∨ (2 ^ 53 ≤ 3 * M ∧ 3 * M < 2 ^ 54 ∧ k = 2) ∨ (2 ^ 54 ≤ 3 * M ∧ k = 4))
    (hs : k ∣ s) (hn : 2 * |s - 3 * M| ≤ k) :
    |s - 2 * M| ≤ 2 ^ 53 ∧ |M - (s - 2 * M)| ≤ 2 ∧ M - (s - 2 * M) = 3 * M - s ∧
      (0 < M - (s - 2 * M) → s ≤ 3 * M ∧ 3 * M ≤ s + k) ∧ (M - (s - 2 * M) < 0 → s - k ≤ 3 * M ∧ 3 * M ≤ s) ∧
      (M - (s - 2 * M) = 0 → s = 3 * M) := by
  obtain ⟨h1, h2⟩ := abs_le.mp (le_refl |s - 3 * M|)
  generalize |s - 3 * M| = z at *
  norm_num at *
  obtain ⟨q, rfl⟩ := hs
  rcases hk with ⟨h, rfl⟩ | ⟨h, h', rfl⟩ | ⟨h, rfl⟩ <;> simp only [abs_le] <;> omega

end GRKitChecks.Roots
