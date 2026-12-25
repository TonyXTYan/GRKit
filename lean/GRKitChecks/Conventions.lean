/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
# Sign conventions (`grkit-metric/conventions.rs`)

Misner, Thorne and Wheeler's three signs: `S₁` of the metric, `S₂` of the Riemann tensor's definition, `S₃` of the Ricci tensor (and so of
Einstein's equation). `sign` says by which product of them each object changes. Here each object is built from the metric as the code
builds it (`metric.rs`), once with `g` and once with `S₁ g`, `S₂` and `S₃`, and the products come out.
-/

namespace GRKitChecks.Conventions

open Finset

variable {ι : Type*} [Fintype ι]

/-- A sign -/
abbrev Sign (s : ℝ) : Prop := s * s = 1

/-- `inverse_components`: a matrix that undoes `g` -/
def Inverse [DecidableEq ι] (g gi : ι → ι → ℝ) : Prop := ∀ a c, ∑ b, gi a b * g b c = if a = c then 1 else 0

/-- `christoffel`, from `gⁱʲ` and `dg c a b = ∂_c g_ab` -/
noncomputable def chr (gi : ι → ι → ℝ) (dg : ι → ι → ι → ℝ) (r a b : ι) : ℝ := ∑ l, gi r l * (dg a l b + dg b l a - dg l a b) / 2

/-- `riemann` (`s₂ = 1`), from `Γ` and `dG m r a b = ∂_m Γʳ_ab` -/
def rie (s₂ : ℝ) (G : ι → ι → ι → ℝ) (dG : ι → ι → ι → ι → ℝ) (r s m n : ι) : ℝ :=
  s₂ * (dG m r n s - dG n r m s + ∑ l, (G r m l * G l n s - G r n l * G l m s))

/-- `ricci`: the contraction of `s₂ s₃` times Riemann, which is `s₃` times that of the code's -/
def ric (s₂ s₃ : ℝ) (R : ι → ι → ι → ι → ℝ) (a b : ι) : ℝ := s₂ * s₃ * ∑ r, R r a r b

variable (g gi : ι → ι → ℝ) (dg : ι → ι → ι → ℝ) (dG : ι → ι → ι → ι → ℝ) (u v : ι → ℝ) {s₁ s₂ s₃ : ℝ}

/-- `Covector`, `Metric`, `InverseMetric`, `Norm`: one metric, so `S₁`. -/
theorem one_metric [DecidableEq ι] (h₁ : Sign s₁) (h : Inverse g gi) :
    (∀ a, ∑ b, s₁ * g a b * u b = s₁ * ∑ b, g a b * u b) ∧ Inverse (fun a b => s₁ * g a b) (fun a b => s₁ * gi a b) ∧
      ∑ a, ∑ b, s₁ * g a b * u a * v b = s₁ * ∑ a, ∑ b, g a b * u a * v b := by
  refine ⟨fun a => ?_, fun a c => ?_, ?_⟩
  · rw [mul_sum]; exact sum_congr rfl fun b _ => by ring
  · rw [← h a c]; exact sum_congr rfl fun b _ => by linear_combination gi a b * g b c * h₁
  · rw [mul_sum]; refine sum_congr rfl fun a _ => ?_
    rw [mul_sum]; exact sum_congr rfl fun b _ => by ring

/-- `Christoffel`: a metric up and one down, so nothing. -/
theorem christoffel (h₁ : Sign s₁) (r a b : ι) :
    chr (fun a b => s₁ * gi a b) (fun c a b => s₁ * dg c a b) r a b = chr gi dg r a b :=
  sum_congr rfl fun l _ => by linear_combination gi r l * (dg a l b + dg b l a - dg l a b) / 2 * h₁

/-- `Riemann` `S₂`, and `RiemannLowered` `S₁S₂`. -/
theorem riemann (G : ι → ι → ι → ℝ) (r s m n : ι) :
    rie s₂ G dG r s m n = s₂ * rie 1 G dG r s m n ∧
      ∑ l, s₁ * g r l * rie s₂ G dG l s m n = s₁ * s₂ * ∑ l, g r l * rie 1 G dG l s m n := by
  have h : ∀ r, rie s₂ G dG r s m n = s₂ * rie 1 G dG r s m n := fun r => by unfold rie; ring
  refine ⟨h r, ?_⟩
  rw [mul_sum]; exact sum_congr rfl fun l _ => by rw [h]; ring

/-- `Ricci` `S₃`, `RicciScalar` `S₁S₃`, `Einstein` `S₃`. -/
theorem ricci (h₁ : Sign s₁) (h₂ : Sign s₂) (G : ι → ι → ι → ℝ) :
    let R := rie s₂ G dG
    let R₀ := rie 1 G dG
    let S := ∑ a, ∑ b, s₁ * gi a b * ric s₂ s₃ R a b
    let S₀ := ∑ a, ∑ b, gi a b * ric 1 1 R₀ a b
    (∀ a b, ric s₂ s₃ R a b = s₃ * ric 1 1 R₀ a b) ∧ S = s₁ * s₃ * S₀ ∧
      ∀ a b, ric s₂ s₃ R a b - s₁ * g a b * S / 2 = s₃ * (ric 1 1 R₀ a b - g a b * S₀ / 2) := by
  intro R R₀ S S₀
  have h : ∀ a b, ric s₂ s₃ R a b = s₃ * ric 1 1 R₀ a b := fun a b => by
    have : ∑ r, R r a r b = s₂ * ∑ r, R₀ r a r b := by
      rw [mul_sum]; exact sum_congr rfl fun r _ => ((riemann (s₁ := s₂) (fun _ _ => 0) dG G r a r b).1)
    unfold ric; rw [this]; linear_combination s₃ * (∑ r, R₀ r a r b) * h₂
  have hS : S = s₁ * s₃ * S₀ := by
    simp only [S, S₀, mul_sum]
    exact sum_congr rfl fun a _ => sum_congr rfl fun b _ => by rw [h]; ring
  refine ⟨h, hS, fun a b => ?_⟩
  rw [h, hS]; linear_combination (-(g a b * s₃ * S₀ / 2)) * h₁

/-- `Kretschmann`: four metrics and two Riemann tensors, so nothing. -/
theorem kretschmann (h₁ : Sign s₁) (h₂ : Sign s₂) (G : ι → ι → ι → ℝ) (a b c d a' b' c' d' : ι) :
    s₁ * g a a' * (s₁ * gi b b') * (s₁ * gi c c') * (s₁ * gi d d') * rie s₂ G dG a b c d * rie s₂ G dG a' b' c' d' =
      g a a' * gi b b' * gi c c' * gi d d' * rie 1 G dG a b c d * rie 1 G dG a' b' c' d' := by
  rw [(riemann g dG (s₁ := s₁) G a b c d).1, (riemann g dG (s₁ := s₁) G a' b' c' d').1]
  linear_combination g a a' * gi b b' * gi c c' * gi d d' * rie 1 G dG a b c d * rie 1 G dG a' b' c' d' *
    ((s₁ * s₁ + 1) * s₂ * s₂ * h₁ + h₂)

/-- `factor`: out of one convention into another is the product of the two signs, and takes you back too. -/
theorem factor {s t x : ℝ} (hs : Sign s) (ht : Sign t) : s * t * (s * x) = t * x ∧ s * t * (s * t * x) = x := by
  unfold Sign at hs ht
  exact ⟨by linear_combination t * x * hs, by linear_combination t * t * x * hs + x * ht⟩

end GRKitChecks.Conventions
