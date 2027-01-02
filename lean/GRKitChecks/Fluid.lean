/-
Copyright (c) 2027 Tony Yan.
-/
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.Order.Group.MinMax
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# The cells of a fluid (`grkit-methods`, `fluid.rs`)

What makes the method trustworthy whatever pulls at the gas:

* `kept`: what leaves a cell enters the next one, so the sum over a row changes only by what goes through its two ends;
* `counted`: where nothing comes in, what is left and what has been counted as gone are all that there was;
* `hll_consistent`, `hll_upwind`: the flow through a face is the gas's own where both sides are alike, and is that of one side alone where all waves go the other way;
* `limited_between`: the state at a face lies between those of the two cells, so the amount of gas there is never negative;
* `heat`: what friction heats by is never negative; `slab`, `slab_bright`: a layer of gas that gives out that heat is as bright as the heat, however deep it is;
* `shifted`: light of a black body whose frequencies are all `g` times what they were is that of one `g` times as hot, and `g⁴` times as bright;
* `tube_speeds`, `tube_shock`: the solution in closed form that the shock tube in `tests/fluid.rs` is held against.

That the steps converge to the solution of the equations is no theorem here: the tests measure it.
-/

namespace GRKitChecks.Fluid

open Real Finset

/-- **Mass is kept.** The cells `0 … n − 1` with the widths `w` and the flows `F i` through their lower edges: after a step the gas in the row has changed by what came in at one end, less what left at the other. -/
theorem kept (u w F : ℕ → ℝ) (dt : ℝ) (n : ℕ) (hw : ∀ i, w i ≠ 0) :
    ∑ i ∈ range n, w i * (u i + dt * ((F i - F (i + 1)) / w i)) = ∑ i ∈ range n, w i * u i + dt * (F 0 - F n) := by
  have h (i : ℕ) : w i * (u i + dt * ((F i - F (i + 1)) / w i)) = w i * u i + dt * (F i - F (i + 1)) := by
    have := hw i
    field_simp
  simp only [h, sum_add_distrib, ← mul_sum, sum_range_sub']

/-- **Nothing comes in over the edge.** With no flow through the lower end, what is left in the row and what has been counted as gone over the upper one are together what there was. -/
theorem counted (u w F : ℕ → ℝ) (dt out : ℝ) (n : ℕ) (hw : ∀ i, w i ≠ 0) (h : F 0 = 0) :
    (∑ i ∈ range n, w i * (u i + dt * ((F i - F (i + 1)) / w i))) + (out + dt * F n) = (∑ i ∈ range n, w i * u i) + out := by
  rw [kept u w F dt n hw, h]
  ring

/-- The flow of Harten, Lax and van Leer between two states with the outermost waves `sl < 0 < sr` -/
noncomputable def hll (sl sr fl fr ul ur : ℝ) : ℝ := (sr * fl - sl * fr + sl * sr * (ur - ul)) / (sr - sl)

/-- Between two like states it is their own flow. -/
theorem hll_consistent {sl sr f u : ℝ} (h : sl < sr) : hll sl sr f f u u = f := by
  have : sr - sl ≠ 0 := by linarith
  unfold hll; field_simp; ring

/-- At the two ends it passes over into the flow of one side, which the code takes from there on. -/
theorem hll_upwind {s fl fr ul ur : ℝ} (h : s ≠ 0) : hll 0 s fl fr ul ur = fl ∧ hll (-s) 0 fl fr ul ur = fr := by
  constructor
  · unfold hll; rw [div_eq_iff (by simpa using h)]; ring
  · unfold hll; rw [div_eq_iff (by simpa using h)]; ring

/-- `limited`, for two differences that go the same way up -/
noncomputable def up (a b : ℝ) : ℝ := min (min (3 / 2 * a) (3 / 2 * b)) ((a + b) / 2)

/-- The state half a cell on from `x` lies between `x` and the next one, `x + b`: so an amount of gas that is positive in the cells is so at the faces. -/
theorem limited_between {x a b : ℝ} (ha : 0 < a) (hb : 0 < b) : x < x + up a b / 2 ∧ x + up a b / 2 < x + b := by
  have h1 : 0 < up a b := by unfold up; simp only [lt_min_iff]; exact ⟨⟨by linarith, by linarith⟩, by linarith⟩
  have h2 : up a b ≤ 3 / 2 * b := (min_le_left _ _).trans (min_le_right _ _)
  constructor <;> linarith

/-- And towards the cell before it, `x − a`. -/
theorem limited_between' {x a b : ℝ} (ha : 0 < a) (hb : 0 < b) : x - a < x - up a b / 2 ∧ x - up a b / 2 < x := by
  have h1 : 0 < up a b := by unfold up; simp only [lt_min_iff]; exact ⟨⟨by linarith, by linarith⟩, by linarith⟩
  have h2 : up a b ≤ 3 / 2 * a := (min_le_left _ _).trans (min_le_left _ _)
  constructor <;> linarith

/-- The shock into gas at rest, sound having the speed 1: with the density `d` behind it and `e` before, the speed `S = √(d/e)` and the gas's speed `v = (d − e)/√(d e)` behind it keep mass and momentum. -/
theorem tube_shock {d e : ℝ} (hd : 0 < d) (he : 0 < e) :
    let S := √(d / e)
    let v := (d - e) / √(d * e)
    S * (d - e) = d * v ∧ S * (d * v) = d * v ^ 2 + d - e := by
  intro S v
  have hS : S = √d / √e := sqrt_div hd.le e
  have hm : √(d * e) = √d * √e := sqrt_mul hd.le e
  have h1 := sq_sqrt hd.le
  have h2 := sq_sqrt he.le
  have p1 := sqrt_pos.mpr hd
  have p2 := sqrt_pos.mpr he
  have hv : v = (d - e) / (√d * √e) := by simp only [v, hm]
  have key : S * (d - e) = d * v := by
    rw [hS, hv]; field_simp; linear_combination (d - e) * h1
  refine ⟨key, ?_⟩
  have hSv : S * v = (d - e) / e := by
    rw [hS, hv]; field_simp; linear_combination (-(d - e)) * h2
  have hv2 : v ^ 2 = (d - e) ^ 2 / (d * e) := by
    rw [hv, div_pow, mul_pow, h1, h2]
  calc S * (d * v) = d * (S * v) := by ring
    _ = d * v ^ 2 + d - e := by rw [hSv, hv2]; field_simp; ring

/-- The wave that thins gas with the density 1: `D = e^{−(s + 1)}`, `v = s + 1` as functions of `s = x/t` solve `(v − s) D' + D v' = 0` and `(v − s) v' + D'/D = 0`. -/
theorem tube_speeds (s : ℝ) :
    let D := Real.exp (-(s + 1))
    (s + 1 - s) * (-D) + D * 1 = 0 ∧ (s + 1 - s) * 1 + -D / D = 0 := by
  intro D
  have h : D ≠ 0 := (Real.exp_pos _).ne'
  have h' : -D / D = -1 := by rw [neg_div, div_self h]
  exact ⟨by ring, by rw [h']; ring⟩

/-- **Heat.** `½ σᵢⱼσᵢⱼ` of a symmetric `σ` in the plane whose trace is nothing, with `a = σ₁₁ = −σ₂₂` and `b = σ₁₂`, and that it is never negative: friction does not cool. -/
theorem heat (ν a b : ℝ) (hν : 0 ≤ ν) :
    ν / 2 * (a * a + b * b + b * b + -a * -a) = ν * (a ^ 2 + b ^ 2) ∧ 0 ≤ ν * (a ^ 2 + b ^ 2) :=
  ⟨by ring, mul_nonneg hν (by positivity)⟩

/-- **Light through a layer.** With an even source `S` the brightness `I = S (1 − e^{−τ})` solves `dI/dτ = S − I`, and it begins with nothing. -/
theorem slab (S τ : ℝ) :
    HasDerivAt (fun x : ℝ => S * (1 - Real.exp (-x))) (S - S * (1 - Real.exp (-τ))) τ ∧ S * (1 - Real.exp (-0)) = 0 := by
  have h : HasDerivAt (fun x : ℝ => Real.exp (-x)) (Real.exp (-τ) * -1) τ := ((hasDerivAt_id τ).neg).exp
  have g := (h.const_sub 1).const_mul S
  refine ⟨?_, by simp⟩
  convert g using 1
  ring

/-- And with the source `q / (1 − e^{−τ})` the whole layer is as bright as its heat `q`, whatever its depth `τ` is. -/
theorem slab_bright {q τ : ℝ} (h : 0 < τ) : q / (1 - Real.exp (-τ)) * (1 - Real.exp (-τ)) = q := by
  have e : Real.exp (-τ) < 1 := by
    have g := Real.exp_lt_exp.mpr (show -τ < 0 by linarith)
    rwa [Real.exp_zero] at g
  exact div_mul_cancel₀ q (by linarith [e] : (0 : ℝ) < 1 - Real.exp (-τ)).ne'

/-- **A shifted black body is one.** What is kept along a ray is the brightness over the cube of the frequency. So light that left as Planck's of the temperature `T` arrives at the frequency `x` as Planck's of `gT`, and the light of all
frequencies, which goes as the fourth power of the temperature, is `g⁴` times as much. -/
theorem shifted {g : ℝ} (x T : ℝ) (hg : 0 < g) :
    g ^ 3 * ((x / g) ^ 3 / (Real.exp (x / g / T) - 1)) = x ^ 3 / (Real.exp (x / (g * T)) - 1) ∧ (g * T) ^ 4 = g ^ 4 * T ^ 4 := by
  refine ⟨?_, by ring⟩
  have hg' : g ≠ 0 := hg.ne'
  have e : x / g / T = x / (g * T) := div_div x g T
  have c : g ^ 3 * (x / g) ^ 3 = x ^ 3 := by
    rw [← mul_pow]
    congr 1
    field_simp
  rw [e, ← mul_div_assoc, c]

end GRKitChecks.Fluid
