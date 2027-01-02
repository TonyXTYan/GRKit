/-
Copyright (c) 2027 Tony Yan.
-/
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Gas that holds itself together (`grkit-methods`, `clouds.rs`)

What makes the method trustworthy, whatever the gas does. That what leaves a cell enters the next one is `Fluid.kept`.

* `balanced`: where the pressure of two cells differs by what gravity asks for, both sides of the face between them have the same pressure, and `still`: then no cell is pushed;
* `contact`: the speed in the middle of the four waves is the one at which the pressure behind both outer ones is the same;
* `push_along`, `push_across`: the pull of the gas on a cell of its own is the difference of something at one face and the same at the next, so that all of it together has no pull on itself;
* `work_counted`, `bound_energy`: the work of gravity, taken by the gas that goes through the faces, comes out of gravity's own energy;
* `weighed`: a cloud whose density and heat are changed as `weigh` does stays in balance.

That the steps converge to the solution of the equations is no theorem here: the tests measure it.
-/

namespace GRKitChecks.Clouds

open Finset

/-- **Beside balance.** With `Pc − Pb = −½(ρb + ρc)(φc − φb)` the pressure that each cell has at the face between them, `P ∓ ½ρ(φc − φb)`, is the same. -/
theorem balanced {Pb Pc ρb ρc φb φc : ℝ} (h : Pc - Pb = -((ρb + ρc) / 2 * (φc - φb))) :
    Pb - ρb * (φc - φb) / 2 = Pc - ρc * (φb - φc) / 2 := by
  linear_combination -h

/-- And with these pressures at both faces what pushes a cell, `−(P₊ − P₋)/h`, is undone by its weight, `−ρ(φ₊ − φ₋)/2h`. -/
theorem still (P ρ φ φa φc h : ℝ) :
    -((P - ρ * (φc - φ) / 2) - (P - ρ * (φa - φ) / 2)) / h - ρ * (φc - φa) / (2 * h) = 0 := by
  by_cases hh : h = 0
  · simp [hh]
  · field_simp
    ring

/-- **The contact.** `ml = ρl (sl − vl)` and `mr = ρr (sr − vr)` being what gas the outer waves meet, the pressures behind them are the same at the speed that `waves` takes. -/
theorem contact {pl pr vl vr ml mr : ℝ} (h : ml - mr ≠ 0) :
    let s := (pr - pl + ml * vl - mr * vr) / (ml - mr)
    pl + ml * (s - vl) = pr + mr * (s - vr) := by
  intro s
  have hs : s * (ml - mr) = pr - pl + ml * vl - mr * vr := div_mul_cancel₀ _ h
  linear_combination hs

/-- Behind such a wave mass is kept: `ρ* (s − S) = ρ (s − v)` for `ρ* = ρ (s − v)/(s − S)`. -/
theorem behind {ρ s v S : ℝ} (h : s - S ≠ 0) : ρ * (s - v) / (s - S) * (s - S) = ρ * (s - v) :=
  div_mul_cancel₀ _ h

/-- **No pull on itself, along an axis.** The part of the gas that bends the potential along `i`, times the slope along `i`: a difference of squares at the two faces of the cell. -/
theorem push_along (φ : ℤ → ℝ) (i : ℤ) :
    (φ (i + 1) - 2 * φ i + φ (i - 1)) * (φ (i + 1) - φ (i - 1)) = (φ (i + 1) - φ i) ^ 2 - (φ i - φ (i - 1)) ^ 2 := by
  ring

/-- What goes through the lower faces of a cell in the direction `j` across the pull, and in the direction `i` along it. -/
noncomputable def through (φ : ℤ → ℤ → ℝ) (i j : ℤ) : ℝ :=
  (φ i j - φ i (j - 1)) * ((φ (i + 1) j - φ (i - 1) j) + (φ (i + 1) (j - 1) - φ (i - 1) (j - 1))) / 2
/-- See `through`. -/
noncomputable def beside (φ : ℤ → ℤ → ℝ) (i j : ℤ) : ℝ :=
  ((φ i (j + 1) - φ i j) * (φ (i - 1) (j + 1) - φ (i - 1) j) + (φ i j - φ i (j - 1)) * (φ (i - 1) j - φ (i - 1) (j - 1))) / 2

/-- **Nor across it.** The part that bends the potential along `j`, times the slope along `i`. So the sum over all cells of `∇²φ` times the slope of `φ` is left with what there is at the edge. -/
theorem push_across (φ : ℤ → ℤ → ℝ) (i j : ℤ) :
    (φ i (j + 1) - 2 * φ i j + φ i (j - 1)) * (φ (i + 1) j - φ (i - 1) j) =
      (through φ i (j + 1) - through φ i j) - (beside φ (i + 1) j - beside φ i j) := by
  have e1 : j + 1 - 1 = j := by ring
  have e2 : i + 1 - 1 = i := by ring
  unfold through beside
  rw [e1, e2]
  ring

/-- **Work.** With the flows of mass `F` through the lower and `G` through the upper face, the work `−½(F(φ − φa) + G(φc − φ))` and the potential of the gas that stays, `φ(F − G)`, are together only a flow from face to face. -/
theorem work_counted (F G φ φa φc : ℝ) :
    -((F * (φ - φa) + G * (φc - φ)) / 2) + φ * (F - G) = F * ((φ + φa) / 2) - G * ((φc + φ) / 2) := by
  ring

/-- **Gravity's energy.** As the masses `m` change at the rates `k`, `½Σmφ` with `φ` from a pull that is mutual changes at the rate `Σkφ`: by what `work_counted` has in it. -/
theorem bound_energy {ι : Type*} (s : Finset ι) (G : ι → ι → ℝ) (hG : ∀ i j, G i j = G j i) (m k : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, G i j * (m i * k j)) / 2 + (∑ i ∈ s, ∑ j ∈ s, G i j * (k i * m j)) / 2 =
      ∑ i ∈ s, k i * ∑ j ∈ s, G i j * m j := by
  have h : ∑ i ∈ s, ∑ j ∈ s, G i j * (m i * k j) = ∑ i ∈ s, ∑ j ∈ s, G i j * (k i * m j) := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [hG j i]
    ring
  rw [h, add_halves]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  ring

/-- **A heavier cloud.** With `f` times the density, and so `f` times the potential, and `f²` times the pressure, what was in balance is so again. -/
theorem weighed {dP ρ dφ : ℝ} (f : ℝ) (h : dP = -(ρ * dφ)) : f ^ 2 * dP = -(f * ρ * (f * dφ)) := by
  rw [h]
  ring

end GRKitChecks.Clouds
