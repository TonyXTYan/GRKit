/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# Splines, the disc's heating, exact positions and escalation (GRKit)
-/

namespace GRKitChecks.Tables

open Real

/-! ### The natural cubic spline (`grkit-methods/binary.rs`) -/

section Spline

/-- The sweep never divides by zero: the pivots stay positive and `0 ≤ c < 1`. -/
theorem spline_pivot {h₀ h₁ c : ℝ} (h0 : 0 < h₀) (h1 : 0 < h₁) (hc : 0 ≤ c) (hc1 : c < 1) :
    let den := (h₀ + h₁) / 3 - h₀ / 6 * c
    0 < den ∧ 0 ≤ h₁ / 6 / den ∧ h₁ / 6 / den < 1 := by
  intro den
  have hd : h₁ / 6 < den := by simp only [den]; nlinarith
  have hd0 : 0 < den := by linarith
  exact ⟨hd0, by positivity, by rw [div_lt_one hd0]; exact hd⟩

/-- **`spline_second_derivatives` solves its equations**: elimination `c, d` forwards, `m` backwards -/
theorem spline_solve {a b e rhs c₀ d₀ c₁ d₁ m₀ m₁ m₂ : ℝ} (hd : b - a * c₀ ≠ 0) (h1 : c₁ = e / (b - a * c₀))
    (h2 : d₁ = (rhs - a * d₀) / (b - a * c₀)) (h3 : m₁ = d₁ - c₁ * m₂) (h4 : m₀ = d₀ - c₀ * m₁) :
    a * m₀ + b * m₁ + e * m₂ = rhs := by
  have : (b - a * c₀) * m₁ = rhs - a * d₀ - e * m₂ := by rw [h3, h1, h2]; field_simp
  rw [h4]; linear_combination this

/-- The piece on one interval -/
noncomputable def piece (x₀ h y₀ y₁ m₀ m₁ x : ℝ) : ℝ :=
  let a := (x₀ + h - x) * (1 / h)
  let b := 1 - a
  a * y₀ + b * y₁ + (a * a * a - a) * (m₀ * (h * h / 6)) + (b * b * b - b) * (m₁ * (h * h / 6))
/-- and the slope returned with it -/
noncomputable def slope (x₀ h y₀ y₁ m₀ m₁ x : ℝ) : ℝ :=
  let a := (x₀ + h - x) * (1 / h)
  let b := 1 - a
  (y₁ - y₀) / h - (3 * a * a - 1) * (m₀ * h / 6) + (3 * b * b - 1) * (m₁ * h / 6)

/-- **`spline_eval_at`**: through both samples, the slope is the derivative, and the second derivative runs straight
from `m₀` to `m₁`. -/
theorem spline_piece {h : ℝ} (hh : h ≠ 0) (x₀ y₀ y₁ m₀ m₁ : ℝ) :
    piece x₀ h y₀ y₁ m₀ m₁ x₀ = y₀ ∧ piece x₀ h y₀ y₁ m₀ m₁ (x₀ + h) = y₁ ∧
      (∀ x, HasDerivAt (piece x₀ h y₀ y₁ m₀ m₁) (slope x₀ h y₀ y₁ m₀ m₁ x) x) ∧
      ∀ x, HasDerivAt (slope x₀ h y₀ y₁ m₀ m₁) (m₀ + (m₁ - m₀) * ((x - x₀) / h)) x := by
  have ha : ∀ x, HasDerivAt (fun x => (x₀ + h - x) * (1 / h)) (-(1 / h)) x := fun x =>
    (((hasDerivAt_id' x).const_sub (x₀ + h)).mul_const (1 / h)).congr_deriv (by ring)
  have hb : ∀ x, HasDerivAt (fun x => 1 - (x₀ + h - x) * (1 / h)) (1 / h) x := fun x =>
    ((ha x).const_sub 1).congr_deriv (by ring)
  refine ⟨?_, ?_, fun x => ?_, fun x => ?_⟩
  · simp only [piece]; field_simp; ring
  · simp only [piece]; field_simp; ring
  · refine (((((ha x).mul_const y₀).add ((hb x).mul_const y₁)).add
      (((((ha x).mul (ha x)).mul (ha x)).sub (ha x)).mul_const (m₀ * (h * h / 6)))).add
      (((((hb x).mul (hb x)).mul (hb x)).sub (hb x)).mul_const (m₁ * (h * h / 6)))).congr_deriv ?_
    simp only [slope, Pi.mul_apply]; field_simp; ring
  · refine ((((((((ha x).const_mul 3).mul (ha x)).sub_const 1).mul_const (m₀ * h / 6))).const_sub ((y₁ - y₀) / h)).add
      ((((hb x).const_mul 3).mul (hb x)).sub_const 1 |>.mul_const (m₁ * h / 6))).congr_deriv ?_
    field_simp; ring

/-- **The equations solved are the ones that make the slope continuous at a sample**, so the curve is `C²`. -/
theorem spline_smooth {h₀ h₁ : ℝ} (hh : h₀ ≠ 0) (hh' : h₁ ≠ 0) (x₀ y₀ y₁ y₂ m₀ m₁ m₂ : ℝ) :
    slope x₀ h₀ y₀ y₁ m₀ m₁ (x₀ + h₀) = slope (x₀ + h₀) h₁ y₁ y₂ m₁ m₂ (x₀ + h₀) ↔
      h₀ / 6 * m₀ + (h₀ + h₁) / 3 * m₁ + h₁ / 6 * m₂ = (y₂ - y₁) / h₁ - (y₁ - y₀) / h₀ := by
  have e1 : (x₀ + h₀ + h₁ - (x₀ + h₀)) * (1 / h₁) = 1 := by field_simp; ring
  have e2 : (x₀ + h₀ - (x₀ + h₀)) * (1 / h₀) = 0 := by ring
  simp only [slope, e1, e2]
  constructor <;> intro H <;> linear_combination H

/-- `locate`: the loop stops at a `c` with `xs[c − 1] ≤ x < xs[c]`, and there is only one. -/
theorem locate_unique {xs : ℕ → ℝ} (hx : Monotone xs) {x : ℝ} {c c' : ℕ} (h : xs c ≤ x) (h1 : x < xs (c + 1))
    (h' : xs c' ≤ x) (h1' : x < xs (c' + 1)) : c = c' := by
  by_contra hne
  rcases Nat.lt_or_gt_of_ne hne with hl | hl
  · exact absurd (h1.trans_le ((hx hl).trans h')) (lt_irrefl _)
  · exact absurd (h1'.trans_le ((hx hl).trans h)) (lt_irrefl _)

end Spline

/-! ### A moving hole's Kerr–Schild term -/

/-- **`Hole::term` boosts the null covector correctly**: with `dt' = g(dt − v·dx)`, `dx' = dx + k(v·dx)v − g v dt`,
`k = g²/(g + 1)`, the covector `l` returned has `l·(dt, dx) = l'·(dt', dx')`, `l' = (1, n)`; and it stays null. -/
theorem boost_covector {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (v n dx : V) (g dt : ℝ)
    (hg : g ^ 2 * (1 - inner ℝ v v) = 1) (hg1 : g + 1 ≠ 0) :
    let k := g * g / (g + 1)
    let l₀ := g * (1 - inner ℝ v n)
    let l := n + (k * inner ℝ v n) • v - g • v
    l₀ * dt + inner ℝ l dx = g * (dt - inner ℝ v dx) + inner ℝ n (dx + (k * inner ℝ v dx) • v - (g * dt) • v) ∧
      (inner ℝ n n = (1 : ℝ) → inner ℝ l l = l₀ ^ 2) := by
  intro k l₀ l
  have hk : k * (g + 1) = g * g := by simp only [k]; field_simp
  constructor
  · simp only [l₀, l, inner_add_left, inner_sub_left, inner_add_right, inner_sub_right, inner_smul_left,
      inner_smul_right, real_inner_comm v n]
    simp; ring
  · intro hn
    simp only [l₀, l, inner_add_left, inner_sub_left, inner_add_right, inner_sub_right, inner_smul_left,
      inner_smul_right, real_inner_comm v n, hn]
    simp only [conj_trivial]
    generalize hw : (inner ℝ v v : ℝ) = w at *
    generalize (inner ℝ v n : ℝ) = q at *
    have h1 : g ^ 2 * w = g ^ 2 - 1 := by linear_combination -hg
    have h2 : k * w = g - 1 := by
      have : (g + 1) * (k * w) = (g + 1) * (g - 1) := by linear_combination w * hk + h1
      exact mul_left_cancel₀ hg1 this
    linear_combination (k * q ^ 2 - 2 * g * q) * h2 + h1 + q ^ 2 * hk

/-! ### The disc's flux (`grkit-render/shift.rs`: Page and Thorne's closed form) -/

section Flux
variable {a x x₁ x₂ x₃ : ℝ}

/-- The three roots of `x³ − 3x + 2a` as cosines -/
theorem flux_roots {θ : ℝ} (h : cos θ = a) :
    let x₁ := 2 * cos ((θ - π) / 3)
    let x₂ := 2 * cos ((θ + π) / 3)
    let x₃ := -2 * cos (θ / 3)
    x₁ + x₂ + x₃ = 0 ∧ x₁ * x₂ + x₂ * x₃ + x₃ * x₁ = -3 ∧ x₁ * x₂ * x₃ = -2 * a := by
  intro x₁ x₂ x₃
  have h3 : √3 ^ 2 = 3 := sq_sqrt (by norm_num)
  have e1 : x₁ = cos (θ / 3) + √3 * sin (θ / 3) := by
    simp only [x₁]; rw [sub_div, cos_sub, cos_pi_div_three, sin_pi_div_three]; ring
  have e2 : x₂ = cos (θ / 3) - √3 * sin (θ / 3) := by
    simp only [x₂]; rw [add_div, cos_add, cos_pi_div_three, sin_pi_div_three]; ring
  have hs := sin_sq_add_cos_sq (θ / 3)
  have hc : a = 4 * cos (θ / 3) ^ 3 - 3 * cos (θ / 3) := by rw [← h, ← cos_three_mul]; ring_nf
  rw [e1, e2, hc]
  simp only [x₃]
  generalize cos (θ / 3) = c at *
  generalize sin (θ / 3) = s at *
  refine ⟨by ring, ?_, ?_⟩
  · linear_combination (-s ^ 2) * h3 - 3 * hs
  · linear_combination (2 * c * s ^ 2) * h3 + 6 * c * hs

/-- The partial fractions, with `3 = x₁² + x₁x₂ + x₂²` put back so that both sides are rational functions -/
lemma flux_fractions (hx : x ≠ 0) (q1 : x - x₁ ≠ 0) (q2 : x - x₂ ≠ 0) (q3 : x - (-x₁ - x₂) ≠ 0) (n1 : x₁ ≠ 0) (n2 : x₂ ≠ 0)
    (n3 : -x₁ - x₂ ≠ 0) (d1 : x₁ - x₂ ≠ 0) (d2 : x₂ - (-x₁ - x₂) ≠ 0) (d3 : -x₁ - x₂ - x₁ ≠ 0)
    (S0 : x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2 ≠ 0) :
    1 - 9 * (x₁ * x₂ * (x₁ + x₂) / 2) / (2 * (x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2)) / x -
      ((x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2) * x₁ ^ 2 - 6 * (x₁ * x₂ * (x₁ + x₂) / 2) * x₁ +
        9 * (x₁ * x₂ * (x₁ + x₂) / 2) ^ 2 / (x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2)) / (x₁ * (x₁ - x₂) * (x₁ - (-x₁ - x₂))) / (x - x₁) -
      ((x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2) * x₂ ^ 2 - 6 * (x₁ * x₂ * (x₁ + x₂) / 2) * x₂ +
        9 * (x₁ * x₂ * (x₁ + x₂) / 2) ^ 2 / (x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2)) / (x₂ * (x₂ - (-x₁ - x₂)) * (x₂ - x₁)) / (x - x₂) -
      ((x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2) * (-x₁ - x₂) ^ 2 - 6 * (x₁ * x₂ * (x₁ + x₂) / 2) * (-x₁ - x₂) +
        9 * (x₁ * x₂ * (x₁ + x₂) / 2) ^ 2 / (x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2)) /
          ((-x₁ - x₂) * (-x₁ - x₂ - x₁) * (-x₁ - x₂ - x₂)) / (x - (-x₁ - x₂)) =
    (x ^ 4 - 2 * (x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2) * x ^ 2 + 8 * (x₁ * x₂ * (x₁ + x₂) / 2) * x -
      9 * (x₁ * x₂ * (x₁ + x₂) / 2) ^ 2 / (x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2)) /
        (x * ((x - x₁) * (x - x₂) * (x - (-x₁ - x₂)))) := by
  have k1 : x₁ + x₂ ≠ 0 := fun h => n3 (by linarith)
  have k2 : x + x₁ + x₂ ≠ 0 := fun h => q3 (by linarith)
  have k3 : 2 * x₁ + x₂ ≠ 0 := fun h => d3 (by linarith)
  have k4 : x₁ + 2 * x₂ ≠ 0 := fun h => d2 (by linarith)
  rw [show x - (-x₁ - x₂) = x + x₁ + x₂ by ring, show x₁ - (-x₁ - x₂) = 2 * x₁ + x₂ by ring,
    show x₂ - (-x₁ - x₂) = x₁ + 2 * x₂ by ring, show -x₁ - x₂ - x₁ = -(2 * x₁ + x₂) by ring,
    show -x₁ - x₂ - x₂ = -(x₁ + 2 * x₂) by ring, show -x₁ - x₂ = -(x₁ + x₂) by ring,
    show x₂ - x₁ = -(x₁ - x₂) by ring]
  generalize eS : x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2 = S at *
  generalize e1 : x₁ + x₂ = p at *
  generalize e2 : x + x₁ + x₂ = w at *
  generalize e3 : 2 * x₁ + x₂ = u at *
  generalize e4 : x₁ + 2 * x₂ = v at *
  generalize e5 : x₁ - x₂ = d at *
  generalize e6 : x - x₁ = f at *
  generalize e7 : x - x₂ = g at *
  field_simp
  rw [← eS, ← e1, ← e2, ← e3, ← e4, ← e5, ← e6, ← e7]
  ring

/-- **The bracket's derivative is `(x⁴ − 6x² + 8ax − 3a²)/(x(x³ − 3x + 2a))`**, whose numerator vanishes at the ISCO. -/
theorem flux_bracket (x₀ : ℝ) (h1 : x₁ + x₂ + x₃ = 0) (h2 : x₁ * x₂ + x₂ * x₃ + x₃ * x₁ = -3) (h3 : x₁ * x₂ * x₃ = -2 * a)
    (n1 : x₁ ≠ 0) (n2 : x₂ ≠ 0) (n3 : x₃ ≠ 0) (d1 : x₁ - x₂ ≠ 0) (d2 : x₂ - x₃ ≠ 0) (d3 : x₃ - x₁ ≠ 0)
    (hx : 0 < x) (hx0 : 0 < x₀) (p1 : 0 < (x - x₁) / (x₀ - x₁)) (p2 : 0 < (x - x₂) / (x₀ - x₂))
    (p3 : 0 < (x - x₃) / (x₀ - x₃)) :
    HasDerivAt (fun x => x - x₀ - 3 / 2 * a * log (x / x₀) -
      3 * (x₁ - a) * (x₁ - a) / (x₁ * (x₁ - x₂) * (x₁ - x₃)) * log ((x - x₁) / (x₀ - x₁)) -
      3 * (x₂ - a) * (x₂ - a) / (x₂ * (x₂ - x₃) * (x₂ - x₁)) * log ((x - x₂) / (x₀ - x₂)) -
      3 * (x₃ - a) * (x₃ - a) / (x₃ * (x₃ - x₁) * (x₃ - x₂)) * log ((x - x₃) / (x₀ - x₃)))
      ((x ^ 4 - 6 * x ^ 2 + 8 * a * x - 3 * a ^ 2) / (x * (x ^ 3 - 3 * x + 2 * a))) x := by
  have hl : ∀ {y}, 0 < (x - y) / (x₀ - y) → HasDerivAt (fun x => log ((x - y) / (x₀ - y))) (1 / (x - y)) x := fun {y} hy => by
    have a1 : x - y ≠ 0 := fun h => by rw [h, zero_div] at hy; exact lt_irrefl _ hy
    have a2 : x₀ - y ≠ 0 := fun h => by rw [h, div_zero] at hy; exact lt_irrefl _ hy
    exact ((((hasDerivAt_id' x).sub_const y).div_const (x₀ - y)).log hy.ne').congr_deriv (by field_simp)
  have hl0 : HasDerivAt (fun x => log (x / x₀)) (1 / x) x :=
    (((hasDerivAt_id' x).div_const x₀).log (by positivity)).congr_deriv (by field_simp)
  have ne : ∀ {y}, 0 < (x - y) / (x₀ - y) → x - y ≠ 0 := fun hy h => by rw [h, zero_div] at hy; exact lt_irrefl _ hy
  have q1 := ne p1; have q2 := ne p2; have q3 := ne p3
  refine (((((hasDerivAt_id' x).sub_const x₀).sub (hl0.const_mul (3 / 2 * a))).sub ((hl p1).const_mul _)).sub
    ((hl p2).const_mul _) |>.sub ((hl p3).const_mul _)).congr_deriv ?_
  have hD : x ^ 3 - 3 * x + 2 * a = (x - x₁) * (x - x₂) * (x - x₃) := by
    linear_combination x ^ 2 * h1 - x * h2 + h3
  rw [hD]
  have r3 : x₃ = -x₁ - x₂ := by linarith
  have r2 : x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2 = 3 := by rw [r3] at h2; linear_combination -h2
  have ra : a = x₁ * x₂ * (x₁ + x₂) / 2 := by rw [r3] at h3; linear_combination (1 / 2) * h3
  have S0 : x₁ ^ 2 + x₁ * x₂ + x₂ ^ 2 ≠ 0 := by rw [r2]; norm_num
  have H := flux_fractions hx.ne' q1 q2 (by rw [← r3]; exact q3) n1 n2 (by rw [← r3]; exact n3) d1
    (by rw [← r3]; exact d2) (by rw [← r3]; exact d3) S0
  rw [r2, ← r3, ← ra] at H
  linear_combination H

/-- **and it is the heating integral's integrand**, `(E − ΩL) dL/dx` on the circular orbits: `L = (x⁴ − 2ax + a²)/q`,
`E − ΩL = q/(x³ + a)`, `q² = x³D`, `D = x³ − 3x + 2a`, `x = √r`. -/
theorem flux_integrand (hx : 0 < x) (hD : 0 < x ^ 3 - 3 * x + 2 * a) (ha : x ^ 3 + a ≠ 0) :
    ∃ L', HasDerivAt (fun x => (x ^ 4 - 2 * a * x + a ^ 2) / √(x ^ 3 * (x ^ 3 - 3 * x + 2 * a))) L' x ∧
      √(x ^ 3 * (x ^ 3 - 3 * x + 2 * a)) / (x ^ 3 + a) * L' =
        (x ^ 4 - 6 * x ^ 2 + 8 * a * x - 3 * a ^ 2) / (x * (x ^ 3 - 3 * x + 2 * a)) := by
  have hp : 0 < x ^ 3 * (x ^ 3 - 3 * x + 2 * a) := by positivity
  have i := hasDerivAt_id' x
  have h1 := (((i.fun_pow 3).mul (((i.fun_pow 3).sub (i.const_mul 3)).add_const (2 * a)))).sqrt hp.ne'
  have h2 := ((i.fun_pow 4).sub (i.const_mul (2 * a))).add_const (a ^ 2)
  have h0 := sqrt_pos.mpr hp
  refine ⟨_, h2.div h1 h0.ne', ?_⟩
  have hq := sq_sqrt hp.le
  have hD' := hD.ne'
  simp only [Pi.sub_apply]
  generalize √(x ^ 3 * (x ^ 3 - 3 * x + 2 * a)) = q at *
  push_cast
  generalize hd : x ^ 3 - 3 * x + 2 * a = D at *
  have e : (4 * x ^ (4 - 1) * 1 - 2 * a * 1) * q ^ 2 * 2 - (x ^ 4 - 2 * a * x + a ^ 2) *
      (3 * x ^ (3 - 1) * 1 * D + x ^ 3 * (3 * x ^ (3 - 1) * 1 - 3 * 1)) =
      2 * (x ^ 3 + a) * (x ^ 4 - 6 * x ^ 2 + 8 * a * x - 3 * a ^ 2) * x ^ 2 := by
    rw [hq, ← hd]; norm_num; ring
  have e2 : ∀ N G : ℝ, (N * q - (x ^ 4 - 2 * a * x + a ^ 2) * (G / (2 * q))) / q ^ 2 =
      (N * q ^ 2 * 2 - (x ^ 4 - 2 * a * x + a ^ 2) * G) / (2 * q * q ^ 2) := fun N G => by field_simp
  rw [e2, e, hq]
  field_simp

/-- At signed extremality the heating-integrand numerator and cubic denominator factor.
Cancel the repeated roots before integrating, rather than dividing by a vanishing root separation. -/
theorem flux_extremal_factors (x : ℝ) :
    x ^ 3 - 3 * x + 2 = (x - 1) ^ 2 * (x + 2) ∧
    x ^ 4 - 6 * x ^ 2 + 8 * x - 3 = (x - 1) ^ 3 * (x + 3) ∧
    x ^ 3 - 3 * x - 2 = (x + 1) ^ 2 * (x - 2) ∧
    x ^ 4 - 6 * x ^ 2 - 8 * x - 3 = (x + 1) ^ 3 * (x - 3) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

/-- **`page_thorne`**: `F = −(dΩ/dr)/(4π r (E − ΩL)²) ∫(E − ΩL) dL`, `Ω = 1/(x³ + a)`, comes to `3 I/(8π x⁴ D)`. -/
theorem flux (hx : 0 < x) {D I : ℝ} (hD : 0 < D) (ha : x ^ 3 + a ≠ 0) :
    3 * x / (2 * (x ^ 3 + a) ^ 2) / (4 * π * x ^ 2 * (x ^ 3 * D / (x ^ 3 + a) ^ 2)) * I = 3 * I / (8 * π * x ^ 4 * D) := by
  have := pi_pos
  field_simp; ring

/-- `dΩ/dr = −3x/(2(x³ + a)²)` -/
theorem omega_slope (hx : 0 < x) (ha : x ^ 3 + a ≠ 0) :
    HasDerivAt (fun r => 1 / (√r ^ 3 + a)) (-(3 * x / (2 * (x ^ 3 + a) ^ 2))) (x ^ 2) := by
  have h := (((hasDerivAt_sqrt (by positivity : x ^ 2 ≠ 0)).fun_pow 3).add_const a)
  have e : √(x ^ 2) = x := sqrt_sq hx.le
  refine ((hasDerivAt_const (x ^ 2) (1 : ℝ)).div h (by rw [e]; exact ha)).congr_deriv ?_
  rw [e]; push_cast; field_simp; ring

end Flux

/-! ### Exact positions and escalation (`grkit-prec`) -/

/-- **`CellPos`'s rebase**: the value `cell·S + off` is kept and the offset ends within half a cell. -/
theorem rebase (cell : ℤ) (off : ℝ) {S : ℝ} (hS : 0 < S) :
    ((cell + round (off / S) : ℤ) : ℝ) * S + (off - round (off / S) * S) = cell * S + off ∧
      |off - round (off / S) * S| ≤ S / 2 := by
  constructor
  · push_cast; ring
  · have h := abs_sub_round (off / S)
    have e : off - round (off / S) * S = (off / S - round (off / S)) * S := by field_simp
    rw [e, abs_mul, abs_of_pos hS]; nlinarith

/-- **`Fixed`'s sums, differences and products by an integer are exact** in 256 bits, as long as the result fits -/
theorem fixed_exact (x y : BitVec 256) :
    (-2 ^ 255 ≤ x.toInt + y.toInt → x.toInt + y.toInt < 2 ^ 255 → (x + y).toInt = x.toInt + y.toInt) ∧
      (-2 ^ 255 ≤ x.toInt - y.toInt → x.toInt - y.toInt < 2 ^ 255 → (x - y).toInt = x.toInt - y.toInt) ∧
      (-2 ^ 255 ≤ x.toInt * y.toInt → x.toInt * y.toInt < 2 ^ 255 → (x * y).toInt = x.toInt * y.toInt) := by
  refine ⟨fun h1 h2 => ?_, fun h1 h2 => ?_, fun h1 h2 => ?_⟩
  · rw [BitVec.toInt_add]; exact Int.bmod_eq_of_le (by norm_num at *; omega) (by norm_num at *; omega)
  · rw [BitVec.toInt_sub]; exact Int.bmod_eq_of_le (by norm_num at *; omega) (by norm_num at *; omega)
  · rw [BitVec.toInt_mul]; exact Int.bmod_eq_of_le (by norm_num at *; omega) (by norm_num at *; omega)

/-- **`escalate`**: if every rung that answers is right, the answer is right whenever one does, and "arrived" is never
said before it is true, tie rule included. -/
theorem escalate (P : Prop) [Decidable P] (rungs : List (Option Bool)) (h : ∀ r ∈ rungs, ∀ b, r = some b → b = decide P) :
    ((rungs.findSome? id).getD false = true → P) ∧ (rungs.findSome? id ≠ none → (rungs.findSome? id).getD false = decide P) := by
  have key : ∀ b, rungs.findSome? id = some b → b = decide P := fun b hb => by
    obtain ⟨r, hr, e⟩ := List.exists_of_findSome?_eq_some hb
    exact h r hr b e
  cases hc : rungs.findSome? id with
  | none => simp
  | some b => have := key b hc; simp [this]

/-- `arrival_ticks`: radial light outside a hole of unit mass, `t = r₂ − r₁ + 2 ln((r₂ − 2)/(r₁ − 2))` -/
theorem radial_light {r r₁ : ℝ} (h1 : 2 < r₁) (hr : 2 < r) :
    HasDerivAt (fun r => r - r₁ + 2 * log ((r - 2) / (r₁ - 2))) (1 / (1 - 2 / r)) r := by
  have a1 : 0 < r - 2 := by linarith
  have a2 : 0 < r₁ - 2 := by linarith
  have a3 : 0 < r := by linarith
  refine (((hasDerivAt_id' r).sub_const r₁).add
    ((((hasDerivAt_id' r).sub_const 2).div_const (r₁ - 2)).log (by positivity) |>.const_mul 2)).congr_deriv ?_
  have : 1 - 2 / r ≠ 0 := by rw [ne_eq, sub_eq_zero, eq_div_iff a3.ne']; intro h; linarith
  have e : 1 - 2 / r = (r - 2) / r := by field_simp
  rw [e]; field_simp; ring

end GRKitChecks.Tables
