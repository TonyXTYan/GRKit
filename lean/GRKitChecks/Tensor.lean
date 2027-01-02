/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Data.Matrix.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.LinearCombination

/-!
# GRKit's tensor algebra (`grkit-metric/metric.rs`, `real.rs`)

The code works for any metric in any chart, so the theorems do: the metric is a matrix-valued function, and its
inverse is only asked to be its inverse.
-/

namespace GRKitChecks.Tensor

open Real Finset

/-! ### The 4 × 4 inverse -/

section Inverse
variable (a : Fin 4 → Fin 4 → ℝ)

/-- `minors`, the first two rows -/
def s : Fin 6 → ℝ := ![a 0 0 * a 1 1 - a 1 0 * a 0 1, a 0 0 * a 1 2 - a 1 0 * a 0 2, a 0 0 * a 1 3 - a 1 0 * a 0 3,
  a 0 1 * a 1 2 - a 1 1 * a 0 2, a 0 1 * a 1 3 - a 1 1 * a 0 3, a 0 2 * a 1 3 - a 1 2 * a 0 3]
/-- `minors`, the last two rows -/
def c : Fin 6 → ℝ := ![a 2 0 * a 3 1 - a 3 0 * a 2 1, a 2 0 * a 3 2 - a 3 0 * a 2 2, a 2 0 * a 3 3 - a 3 0 * a 2 3,
  a 2 1 * a 3 2 - a 3 1 * a 2 2, a 2 1 * a 3 3 - a 3 1 * a 2 3, a 2 2 * a 3 3 - a 3 2 * a 2 3]

/-- `det` -/
def det : ℝ := s a 0 * c a 5 - s a 1 * c a 4 + s a 2 * c a 3 + s a 3 * c a 2 - s a 4 * c a 1 + s a 5 * c a 0

/-- `inverse`, before the division by `det` -/
def adj : Fin 4 → Fin 4 → ℝ := ![
  ![a 1 1 * c a 5 - a 1 2 * c a 4 + a 1 3 * c a 3, -a 0 1 * c a 5 + a 0 2 * c a 4 - a 0 3 * c a 3,
    a 3 1 * s a 5 - a 3 2 * s a 4 + a 3 3 * s a 3, -a 2 1 * s a 5 + a 2 2 * s a 4 - a 2 3 * s a 3],
  ![-a 1 0 * c a 5 + a 1 2 * c a 2 - a 1 3 * c a 1, a 0 0 * c a 5 - a 0 2 * c a 2 + a 0 3 * c a 1,
    -a 3 0 * s a 5 + a 3 2 * s a 2 - a 3 3 * s a 1, a 2 0 * s a 5 - a 2 2 * s a 2 + a 2 3 * s a 1],
  ![a 1 0 * c a 4 - a 1 1 * c a 2 + a 1 3 * c a 0, -a 0 0 * c a 4 + a 0 1 * c a 2 - a 0 3 * c a 0,
    a 3 0 * s a 4 - a 3 1 * s a 2 + a 3 3 * s a 0, -a 2 0 * s a 4 + a 2 1 * s a 2 - a 2 3 * s a 0],
  ![-a 1 0 * c a 3 + a 1 1 * c a 1 - a 1 2 * c a 0, a 0 0 * c a 3 - a 0 1 * c a 1 + a 0 2 * c a 0,
    -a 3 0 * s a 3 + a 3 1 * s a 1 - a 3 2 * s a 0, a 2 0 * s a 3 - a 2 1 * s a 1 + a 2 2 * s a 0]]

/-- **`inverse` is the inverse, on both sides**, wherever `det` is not zero. -/
theorem inverse_spec (h : det a ≠ 0) (i k : Fin 4) :
    ∑ j, a i j * (adj a j k * (1 / det a)) = (if i = k then 1 else 0) ∧
      ∑ j, adj a i j * (1 / det a) * a j k = (if i = k then 1 else 0) := by
  have h1 : ∑ j, a i j * adj a j k = if i = k then det a else 0 := by
    fin_cases i <;> fin_cases k <;> simp [Fin.sum_univ_four, adj, det, s, c] <;> ring
  have h2 : ∑ j, adj a i j * a j k = if i = k then det a else 0 := by
    fin_cases i <;> fin_cases k <;> simp [Fin.sum_univ_four, adj, det, s, c] <;> ring
  constructor
  · calc _ = (∑ j, a i j * adj a j k) * (1 / det a) := by rw [sum_mul]; exact sum_congr rfl fun j _ => by ring
      _ = _ := by rw [h1]; split_ifs <;> field_simp <;> simp
  · calc _ = (∑ j, adj a i j * a j k) * (1 / det a) := by rw [sum_mul]; exact sum_congr rfl fun j _ => by ring
      _ = _ := by rw [h2]; split_ifs <;> field_simp <;> simp

end Inverse

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- `raise`, `lower` undo each other. -/
theorem lower_raise {g gi : ι → ι → ℝ} (h : ∀ i k, ∑ j, g i j * gi j k = if i = k then 1 else 0) (p : ι → ℝ)
    (i : ι) : ∑ j, g i j * ∑ k, gi j k * p k = p i := by
  simp only [mul_sum, ← mul_assoc]
  rw [sum_comm]
  simp only [← sum_mul, h, ite_mul, one_mul, zero_mul, sum_ite_eq, mem_univ, if_true]

/-! ### Geodesics -/

section Geodesic
variable {g gi : (ι → ℝ) → ι → ι → ℝ} {dg : ι → ι → ι → ℝ} {x p : ℝ → ι → ℝ} {t : ℝ}

/-- **`geodesic_rhs` keeps `norm_covector`.** With `ẋ = u = g⁻¹p` and `ṗ_μ = ½ ∂_μ g_ab u^a u^b`, `g^{ab} p_a p_b` does
not change along the path: `−m²` for a particle, zero for light. `hg` is the chain rule for the metric along the path,
with `ẋ = u` in it; `hgi` asks only that `u` have a rate. -/
theorem norm_conserved (hsym : ∀ y a b, g y a b = g y b a)
    (hinv : ∀ y a b, ∑ j, g y a j * gi y j b = if a = b then 1 else 0)
    (hp : ∀ μ, HasDerivAt (fun t => p t μ)
      (1 / 2 * ∑ a, ∑ b, dg μ a b * (∑ c, gi (x t) a c * p t c) * (∑ c, gi (x t) b c * p t c)) t)
    (hg : ∀ a b, HasDerivAt (fun t => g (x t) a b) (∑ μ, dg μ a b * ∑ c, gi (x t) μ c * p t c) t)
    (hgi : ∀ a, DifferentiableAt ℝ (fun t => ∑ b, gi (x t) a b * p t b) t) :
    HasDerivAt (fun t => ∑ a, (∑ b, gi (x t) a b * p t b) * p t a) 0 t := by
  set u : ℝ → ι → ℝ := fun t a => ∑ b, gi (x t) a b * p t b with hu
  have hpu : ∀ t a, p t a = ∑ b, g (x t) a b * u t b := fun t a => (lower_raise (hinv (x t)) (p t) a).symm
  have hdu : ∀ a, HasDerivAt (fun t => u t a) (deriv (fun t => u t a) t) t := fun a => (hgi a).hasDerivAt
  set du := fun a => deriv (fun t => u t a) t
  have hp' : ∀ μ, HasDerivAt (fun t => p t μ) (1 / 2 * ∑ a, ∑ b, dg μ a b * u t a * u t b) t := hp
  -- `ṗ_a` two ways
  have hp2 : ∀ a, 1 / 2 * ∑ b, ∑ c, dg a b c * u t b * u t c =
      ∑ b, ((∑ μ, dg μ a b * u t μ) * u t b + g (x t) a b * du b) := fun a => by
    refine (hp a).unique ?_
    have : (fun t => p t a) = fun t => ∑ b, g (x t) a b * u t b := funext fun t => hpu t a
    rw [this]
    exact HasDerivAt.fun_sum fun b _ => (hg a b).mul (hdu b)
  refine (HasDerivAt.fun_sum fun a _ => (hdu a).mul (hp' a)).congr_deriv ?_
  rw [sum_add_distrib]
  -- `Σ u̇^a p_a = Σ u^a g_ab u̇^b`
  have e1 : ∑ a, du a * p t a = ∑ a, u t a * ∑ b, g (x t) a b * du b := by
    simp only [hpu, mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun a _ => sum_congr rfl fun b _ => by rw [hsym]; ring
  have e2 : ∀ a, ∑ b, g (x t) a b * du b =
      1 / 2 * ∑ b, ∑ c, dg a b c * u t b * u t c - ∑ b, (∑ μ, dg μ a b * u t μ) * u t b := fun a => by
    rw [hp2 a, sum_add_distrib]; ring
  have e3 : ∑ a, u t a * ∑ b, (∑ μ, dg μ a b * u t μ) * u t b = ∑ a, u t a * ∑ b, ∑ c, dg a b c * u t b * u t c := by
    simp only [mul_sum, sum_mul]
    calc _ = ∑ a, ∑ μ, ∑ b, u t a * (dg μ a b * u t μ * u t b) := sum_congr rfl fun a _ => sum_comm
      _ = ∑ μ, ∑ a, ∑ b, u t a * (dg μ a b * u t μ * u t b) := sum_comm
      _ = _ := sum_congr rfl fun μ _ => sum_congr rfl fun a _ => sum_congr rfl fun b _ => by ring
  rw [e1]
  simp only [e2, mul_sub, sum_sub_distrib, e3]
  have e4 : ∀ a, u t a * (1 / 2 * ∑ b, ∑ c, dg a b c * u t b * u t c) =
      1 / 2 * (u t a * ∑ b, ∑ c, dg a b c * u t b * u t c) := fun a => by ring
  simp only [e4, ← mul_sum]; ring

omit [DecidableEq ι] in
/-- A coordinate the metric does not depend on gives a conserved momentum: `E` and `L` in every GRKit metric. -/
theorem killing (μ : ι) (h : ∀ a b, dg μ a b = 0) (u : ι → ℝ) : 1 / 2 * ∑ a, ∑ b, dg μ a b * u a * u b = 0 := by
  simp [h]

end Geodesic

omit [Fintype ι] [DecidableEq ι] in
/-- `christoffel`: `Γ_σμν = ½(∂_μ g_σν + ∂_ν g_σμ − ∂_σ g_μν)` is symmetric and makes the metric constant:
`∂_λ g_μν = Γ_μλν + Γ_νλμ`. No other symmetric `Γ` does. -/
theorem christoffel_spec {dg : ι → ι → ι → ℝ} (hsym : ∀ l a b, dg l a b = dg l b a) (Γ : ι → ι → ι → ℝ) :
    (∀ s m n, Γ s m n = 1 / 2 * (dg m s n + dg n s m - dg s m n)) ↔
      (∀ s m n, Γ s m n = Γ s n m) ∧ ∀ l m n, dg l m n = Γ m l n + Γ n l m := by
  constructor
  · intro h
    refine ⟨fun s m n => by rw [h, h, hsym s m n]; ring, fun l m n => ?_⟩
    rw [h, h, hsym l n m, hsym m l n, hsym n l m]; ring
  · rintro ⟨h1, h2⟩ s m n
    rw [h2 m s n, h2 n s m, h2 s m n, h1 m s n, h1 n s m, h1 n m s, h1 s n m, h1 m n s]; ring

/-- `complete_momentum`: the missing component solves `a p² + b p + c = 0`; with `q = −½(b ± √(b² − 4ac))` the roots
are `q/a` and `c/q`. -/
theorem complete_momentum {a b c S q : ℝ} (hS : S ^ 2 = b * b - 4 * a * c) (hq : q = -(1 / 2) * (b + S)) (ha : a ≠ 0)
    (hq0 : q ≠ 0) :
    a * (q / a) ^ 2 + b * (q / a) + c = 0 ∧ a * (c / q) ^ 2 + b * (c / q) + c = 0 ∧
      ∀ p, a * p ^ 2 + b * p + c = a * (p - q / a) * (p - c / q) := by
  have h : q ^ 2 + b * q + a * c = 0 := by rw [hq]; linear_combination (1 / 4) * hS
  refine ⟨by field_simp; linear_combination h, by field_simp; linear_combination c * h, fun p => ?_⟩
  field_simp; linear_combination p * h

/-- The degenerate mass-shell quadratic is linear when its quadratic coefficient is zero.
The single root is independent of the requested quadratic root ordering. -/
theorem complete_momentum_linear {b c p : ℝ} (hb : b ≠ 0) :
    b * p + c = 0 ↔ p = -c / b := by
  rw [eq_div_iff hb, mul_comm p b]
  constructor <;> intro h <;> linarith

/-! ### Circular orbits of any stationary metric with an axis (`circular.rs`) -/

/-- `omega`: both roots of the radial geodesic equation `g'_tt + 2Ω g'_tφ + Ω² g'_φφ = 0`. -/
theorem circular_omega {tt tp pp S : ℝ} (hS : S ^ 2 = tp * tp - tt * pp) (h : pp ≠ 0) (Ω : ℝ) :
    tt + 2 * Ω * tp + Ω ^ 2 * pp = pp * (Ω - (-tp + S) / pp) * (Ω - (-tp - S) / pp) := by
  field_simp; linear_combination hS

/-- `norm_n`, `energy_momentum`, `photon_impact`: `u = u^t(1, Ω)` with `u^t = 1/√(−N)` is a unit vector, `E = −u_t`,
`L = u_φ` satisfy `E − ΩL = 1/u^t`, and `L/E` is `photon_impact`, which stays finite where `N → 0`. -/
theorem circular_E_L {tt tp pp Ω : ℝ} (hN : tt + 2 * tp * Ω + pp * Ω * Ω < 0) (hE : tt + tp * Ω ≠ 0) :
    let N := tt + 2 * tp * Ω + pp * Ω * Ω
    let ut := 1 / √(-N)
    let E := -(tt + tp * Ω) * ut
    let L := (tp + pp * Ω) * ut
    ut ^ 2 * N = -1 ∧ E - Ω * L = 1 / ut ∧ L / E = -(tp + pp * Ω) / (tt + tp * Ω) := by
  intro N ut E L
  have h0 : 0 < -N := by simp only [N]; linarith
  have hs := sqrt_pos.mpr h0
  have h2 := sq_sqrt h0.le
  refine ⟨?_, ?_, ?_⟩
  · simp only [ut]; rw [div_pow, h2]; have : N ≠ 0 := by linarith
    field_simp
  · have : E - Ω * L = -N * ut := by simp only [E, L, N]; ring
    rw [this]; simp only [ut]; generalize √(-N) = R at *; field_simp; linear_combination -h2
  · have : ut ≠ 0 := by simp only [ut]; positivity
    simp only [E, L]; rw [mul_div_mul_right _ _ this, div_neg, neg_div]

/-- `static_photon_sphere`: `b² = C/A` is stationary where `C'A = C A'`. -/
theorem static_photon {A C : ℝ → ℝ} {A' C' r : ℝ} (hA : HasDerivAt A A' r) (hC : HasDerivAt C C' r) (h : A r ≠ 0) :
    HasDerivAt (fun r => C r / A r) ((C' * A r - C r * A') / A r ^ 2) r := hC.div hA h

/-- `normal_tetrad`: `e₀^μ = −α g^{μ0}` with `α = 1/√(−g^{00})` is a unit vector, future directed, and orthogonal to
every coordinate direction but time. (The other three legs are Gram and Schmidt's.) -/
theorem normal_leg {g gi : ι → ι → ℝ} (hinv : ∀ i k, ∑ j, g i j * gi j k = if i = k then 1 else 0) (z : ι)
    (h : gi z z < 0) :
    let α := 1 / √(-gi z z)
    let e := fun μ => -α * gi μ z
    (∀ k, k ≠ z → ∑ j, g k j * e j = 0) ∧ ∑ i, e i * ∑ j, g i j * e j = -1 ∧ 0 < e z := by
  intro α e
  have hs := sqrt_pos.mpr (neg_pos.mpr h)
  have h2 := sq_sqrt (neg_pos.mpr h).le
  have hα : 0 < α := by simp only [α]; positivity
  have hl : ∀ k, ∑ j, g k j * e j = -α * if k = z then 1 else 0 := fun k => by
    rw [← hinv, mul_sum]; exact sum_congr rfl fun j _ => by simp only [e]; ring
  refine ⟨fun k hk => by rw [hl, if_neg hk, mul_zero], ?_, by simp only [e]; nlinarith⟩
  simp only [hl, mul_ite, mul_one, mul_zero, sum_ite_eq', mem_univ, if_pos]
  simp only [e, α]; field_simp; linear_combination h2

/-! ### Dual numbers (`real.rs`): exact derivatives by the chain rule -/

/-- `Dual { v, d }` holds a function's value and its rate -/
def Is (f : ℝ → ℝ) (t v d : ℝ) : Prop := f t = v ∧ HasDerivAt f d t

section Dual
variable {f k : ℝ → ℝ} {t v d w e : ℝ}

theorem dual_var : Is (fun t => t) t t 1 ∧ ∀ q, Is (fun _ => q) t q 0 :=
  ⟨⟨rfl, hasDerivAt_id' t⟩, fun q => ⟨rfl, hasDerivAt_const t q⟩⟩

theorem dual_ring (hf : Is f t v d) (hk : Is k t w e) :
    Is (fun t => f t + k t) t (v + w) (d + e) ∧ Is (fun t => f t - k t) t (v - w) (d - e) ∧
      Is (fun t => f t * k t) t (v * w) (d * w + v * e) ∧ Is (fun t => -f t) t (-v) (-d) := by
  obtain ⟨rfl, hf⟩ := hf
  obtain ⟨rfl, hk⟩ := hk
  exact ⟨⟨rfl, hf.add hk⟩, ⟨rfl, hf.sub hk⟩, ⟨rfl, hf.mul hk⟩, ⟨rfl, hf.neg⟩⟩

theorem dual_div (hf : Is f t v d) (hk : Is k t w e) (hw : w ≠ 0) :
    Is (fun t => f t / k t) t (v / w) ((d - v / w * e) / w) := by
  obtain ⟨rfl, hf⟩ := hf
  obtain ⟨rfl, hk⟩ := hk
  exact ⟨rfl, (hf.div hk hw).congr_deriv (by field_simp)⟩

theorem dual_functions (hf : Is f t v d) :
    Is (fun t => sin (f t)) t (sin v) (cos v * d) ∧ Is (fun t => cos (f t)) t (cos v) (-(sin v * d)) ∧
      (v ≠ 0 → Is (fun t => √(f t)) t √v (d / (2 * √v))) := by
  obtain ⟨rfl, hf⟩ := hf
  exact ⟨⟨rfl, hf.sin⟩, ⟨rfl, hf.cos.congr_deriv (by ring)⟩, fun h => ⟨rfl, hf.sqrt h⟩⟩

end Dual

end GRKitChecks.Tensor
