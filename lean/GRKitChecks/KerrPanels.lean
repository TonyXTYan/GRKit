/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Basic.Real.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Data.Fin.VecNotation
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Rat.Cast.Lemmas
import Mathlib.Data.Rat.BigOperators

/-!
# Work and accuracy of the radial azimuth panels

The work model follows `along` in `kerr/ray.rs`. The coefficient
certificate uses the stored binary64 numbers in `kerr/quad.rs`, with
no assumption that they are the ideal Gauss–Legendre constants.
-/

namespace GRKitChecks.KerrPanels

open Finset

/-- The eight positive nodes. The common denominator 2^58 also works
for every weight. The bridge checks these integers against Rust. -/
def node (i : Fin 8) : ℚ :=
  (![285175403657498560, 272255214203909632, 249501207072903264, 217730496766823776,
      178090702339380992, 132014348107937568, 81166697366763456, 27385491449620452] i : ℚ) / 2^58

def weight (i : Fin 8) : ℚ :=
  (![7826163589693969, 17943356621606074, 27427573616281952, 35921855264383400,
      43118108127389176, 48756047213735904, 52631851004985464, 54605420713635808] i : ℚ) / 2^58

def defect (j : ℕ) : ℚ :=
  (1 - (-1 : ℚ)^(j+1)) / (j+1 : ℚ) -
    ∑ i, weight i * ((-node i)^j + node i^j)

theorem in_range : ∀ i, 0 ≤ node i ∧ node i ≤ 1 ∧ 0 ≤ weight i := by
  decide +kernel

set_option maxHeartbeats 1600000 in
/-- Absolute moment errors through degree 31, evaluated exactly. -/
theorem moment_error : ∀ j : Fin 32, |defect j| ≤ 31 / 10^18 := by
  decide +kernel

/-- Even the constant moment is perturbed by storing the weights.
Degree 18 rules out replacing 31 by 30 in the absolute bound above. -/
theorem stored_defects : defect 0 = -3 / 2^57 ∧ 30 / 10^18 < |defect 18| := by
  decide +kernel

/-- The next even power is outside the accuracy range of this rule.
It provides a non-zero test of the truncation term under subdivision. -/
theorem degree_32 : 720 / 10^12 < defect 32 ∧ defect 32 < 721 / 10^12 := by
  decide +kernel

/-! ## Cost of the inner loop -/

/-- Each listed singularity constrains the width through reach. Take
r = |p| and x = Re p relative to the panel start. Hence the minimum
of these widths has the same lower bound when all r ≥ d. -/
theorem reach_lower {κ x r d : ℝ} (hk : 1 < κ) (hx : x ≤ r) (hd : d ≤ r) :
    2*d/(κ+1) ≤ 2*(κ*r-x)/(κ*κ-1) := by
  have hp : 0 < κ + 1 := by linarith
  have hm : 0 < κ - 1 := by linarith
  rw [show κ*κ-1 = (κ-1)*(κ+1) by ring, div_mul_eq_div_div]
  apply div_le_div_of_nonneg_right _ hp.le
  rw [le_div_iff₀ hm]
  linarith [mul_le_mul_of_nonneg_right hd hm.le]

/-- The inner loop takes at least one panel. After k ordinary advances
it must finish, even when the remaining width exceeds the permitted one.
The second component records whether that final panel was admissible. -/
noncomputable def inner (step : ℝ → ℝ) (stop : ℝ) : ℕ → ℝ → ℕ × Prop
  | 0, a => (1, stop ≤ a + step a)
  | k+1, a =>
    if stop ≤ a + step a then (1, True) else
      let tail := inner step stop k (a + step a)
      (tail.1 + 1, tail.2)

theorem hard_cap (step : ℝ → ℝ) (a stop : ℝ) (k : ℕ) :
    (inner step stop k a).1 ≤ k+1 := by
  induction k generalizing a with
  | zero => simp [inner]
  | succ k ih =>
    rw [inner]
    split
    · simp
    · exact Nat.succ_le_succ (ih _)

/-- A positive lower bound on each proposed width prevents an oversized
final panel if the requested number of panels fits the loop budget. -/
theorem inner_bound {step : ℝ → ℝ} {a stop h : ℝ} {k n : ℕ}
    (ha : a < stop) (hh : 0 < h) (hs : ∀ x, a ≤ x → x < stop → h ≤ step x)
    (len : stop - a ≤ n*h) (budget : n ≤ k+1) :
    (inner step stop k a).1 ≤ n ∧ (inner step stop k a).2 := by
  induction k generalizing a n with
  | zero =>
    have hn : n = 1 := by
      have hn : n ≠ 0 := by intro he; rw [he, Nat.cast_zero] at len; linarith
      omega
    rw [hn, Nat.cast_one] at len
    rw [inner, hn]
    exact ⟨le_rfl, by dsimp; linarith [hs a le_rfl ha]⟩
  | succ k ih =>
    cases n with
    | zero => rw [Nat.cast_zero] at len; linarith
    | succ n =>
      rw [inner]
      split
      · simp
      · rename_i hlt
        have hs' := hs a le_rfl ha
        rw [Nat.cast_succ] at len
        obtain ⟨cost,ok⟩ := ih (a := a + step a) (n := n) (lt_of_not_ge hlt)
          (fun x hx => hs x (by linarith)) (by linarith) (by omega)
        exact ⟨Nat.succ_le_succ cost, ok⟩

/-- For a positive length L and separation d, the least eligible integer n
is the ceiling of L(κ+1)/(2d). The Rust counter starts at zero and ends
at 200. For larger bounds only hard_cap applies unconditionally. -/
theorem by_distance {step : ℝ → ℝ} {a stop d κ : ℝ} {n : ℕ}
    (ha : a < stop) (hd : 0 < d) (hk : 1 < κ)
    (hs : ∀ x, a ≤ x → x < stop → 2*d/(κ+1) ≤ step x)
    (len : (stop-a)*(κ+1) ≤ n*(2*d)) (budget : n ≤ 201) :
    (inner step stop 200 a).1 ≤ n ∧ (inner step stop 200 a).2 := by
  have hp : 0 < κ+1 := by linarith
  apply inner_bound ha (div_pos (by linarith : 0 < 2*d) hp) hs _ budget
  rwa [← mul_div_assoc, le_div_iff₀ hp]

/-- The three branches in along: two inner legs and one far panel, or
one inner leg and one or two far panels. Reusing a doubled integral
does not evaluate it twice. -/
theorem node_budget (i j : ℕ) (hi : i ≤ 201) (hj : j ≤ 201) :
    16*(i+j+1) ≤ 6448 ∧ 16*(i+2) ≤ 6448 ∧ 16*(i+1) ≤ 6448 ∧
    64*(i+j+1) ≤ 25792 ∧ 64*(i+2) ≤ 25792 ∧ 64*(i+1) ≤ 25792 := by
  omega

/-! ## Error on a panel in normalised coordinates -/

noncomputable def rule (f : ℝ → ℝ) : ℝ :=
  ∑ i, (weight i : ℝ) * (f (-(node i : ℝ)) + f (node i))

noncomputable def poly (c : Fin 32 → ℝ) (x : ℝ) : ℝ :=
  ∑ j, c j * x^j.val

noncomputable def moment (j : Fin 32) : ℝ :=
  (1 - (-1 : ℝ)^(j.val+1)) / (j.val+1 : ℝ)

/-- The ideal integral of each monomial compared with the rule using
the stored abscissae and weights. Arithmetic here is exact. -/
theorem real_moment (j : Fin 32) :
    |moment j - rule (fun x => x^j.val)| ≤ 31 / 10^18 := by
  have h := Rat.cast_le (K := ℝ) |>.mpr (moment_error j)
  unfold defect at h
  push_cast at h
  exact h

theorem weight_sum : (∑ i, (weight i : ℝ) * 2) ≤ 2 + 31 / 10^18 := by
  have h := (abs_le.mp (real_moment 0)).1
  norm_num [moment, rule] at h
  linarith

theorem rule_poly (c : Fin 32 → ℝ) :
    rule (poly c) = ∑ j, c j * rule (fun x => x^j.val) := by
  simp only [rule, poly, ← sum_add_distrib, mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => ?_
  ring

theorem poly_error (c : Fin 32 → ℝ) :
    |∑ j, c j * moment j - rule (poly c)| ≤ (31 / 10^18) * ∑ j, |c j| := by
  rw [rule_poly, ← sum_sub_distrib, mul_sum]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun j _ => ?_)
  rw [← mul_sub, abs_mul, mul_comm]
  exact mul_le_mul_of_nonneg_right (real_moment j) (abs_nonneg _)

/-- Perturbing all function values by ε changes the weighted sum by
at most the total weight times ε. -/
theorem rule_error {f g : ℝ → ℝ} {ε : ℝ} (he : 0 ≤ ε)
    (err : ∀ x, -1 ≤ x → x ≤ 1 → |f x - g x| ≤ ε) :
    |rule f - rule g| ≤ (2 + 31 / 10^18) * ε := by
  unfold rule
  rw [← sum_sub_distrib]
  refine (abs_sum_le_sum_abs _ _).trans
    (le_trans ?_ (mul_le_mul_of_nonneg_right weight_sum he))
  rw [sum_mul]
  refine sum_le_sum fun i _ => ?_
  have hb : 0 ≤ (node i : ℝ) ∧ (node i : ℝ) ≤ 1 ∧ 0 ≤ (weight i : ℝ) := by
    exact_mod_cast in_range i
  have hn := abs_le.mp (err (-(node i : ℝ)) (by linarith) (by linarith))
  have hp := abs_le.mp (err (node i) (by linarith) hb.2.1)
  rw [← mul_sub, abs_mul, abs_of_nonneg hb.2.2, mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hb.2.2
  rw [abs_le]
  constructor <;> linarith

/-- Error after scaling by the positive half-width h and allowing an
absolute arithmetic error η in the scaled result y. P is the exact
integral of the polynomial in panel coordinates. -/
theorem scaled_error {I P y h ε η : ℝ} {f : ℝ → ℝ} (c : Fin 32 → ℝ)
    (hh : 0 ≤ h) (he : 0 ≤ ε) (hp : P = ∑ j, c j * moment j)
    (hi : |I - P| ≤ 2*ε)
    (err : ∀ x, -1 ≤ x → x ≤ 1 → |f x - poly c x| ≤ ε)
    (rounding : |h*rule f - y| ≤ η) :
    |h*I - y| ≤ h*((4 + 31/10^18)*ε + (31/10^18)*∑ j, |c j|) + η := by
  refine (abs_sub_le _ (h*rule f) _).trans (add_le_add ?_ rounding)
  rw [← mul_sub, abs_mul, abs_of_nonneg hh]
  apply mul_le_mul_of_nonneg_left _ hh
  have e := rule_error he err
  rw [abs_sub_comm] at e
  rw [hp] at hi
  have r := (abs_sub_le I _ (rule (poly c))).trans (add_le_add hi (poly_error c))
  have t := (abs_sub_le I _ (rule f)).trans (add_le_add r e)
  linarith

end GRKitChecks.KerrPanels
