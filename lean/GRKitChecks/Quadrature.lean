/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas
import Mathlib.Analysis.Calculus.Taylor
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import GRKitChecks.Interval

/-!
# GRKit's certified quadrature encloses the integral

`grkit-arrival/src/taylor.rs` and `quad.rs`: an interval certain to hold `∫ₐᶜ g`. Each cell expands `g`
about its middle `μ` with interval coefficients and pays for the rest with Lagrange's remainder:

  `∫ₐᶜ g = Σ_{k<8} g_k(μ) ∫ xᵏ dx + g_8(ξ) ∫ x⁸ dx`,  `g_k = g⁽ᵏ⁾/k!`,  one `ξ` in the cell.

**Why one `ξ` will do.** Lagrange gives a different `ξ(x)` for every `x`. But `x⁸ ≥ 0`, so the remainder's
integral lies between the least and the greatest value of `g_8` on the cell times `∫ x⁸ dx`, and `g_8` is
continuous, so it takes the value in between. That is why the code keeps an even order.

The coefficients come from automatic differentiation. `tc g ξ k = g⁽ᵏ⁾(ξ)/k!` obeys the same recurrences as
the code (`tc_mul`, `tc_div`, `tc_sqrt`: Leibniz's rule solved for the new coefficient), so running them on
intervals keeps the true coefficients inside, at one point or over a whole cell at once (`Jet`).

* `Jet.add`, `sub`, `mul`, `div`, `sqrt`, `scale`, `shift`, `var`, `constant` : every operation of `Tay`.
* `taylor_mean` : the formula above. `mid_mem` : the rounded midpoint is in the cell.
* `cell_mem`, `adapt_mem`, `integrate_mem` : the enclosures hold `∫ₐᶜ g`, whatever the adaptive splitting
  decides, for `g` smooth on `[a, c]`.
-/

namespace GRKitChecks.Quadrature

open GRKitChecks.Interval GRKitChecks.Interval.Fl
  GRKitChecks.Interval.Ivl Set intervalIntegral
open scoped Nat Topology

/-! ### Taylor coefficients -/

/-- `g⁽ᵏ⁾(ξ)/k!`. -/
noncomputable def tc (g : ℝ → ℝ) (ξ : ℝ) (k : ℕ) : ℝ := iteratedDeriv k g ξ / k !

/-- Smooth enough for the order the code uses (`ORDER = 8`). -/
def Sm (g : ℝ → ℝ) (ξ : ℝ) : Prop := ContDiffAt ℝ 8 g ξ

lemma Sm.le {g : ℝ → ℝ} {ξ : ℝ} (h : Sm g ξ) {k : ℕ} (hk : k < 9) : ContDiffAt ℝ k g ξ :=
  ContDiffAt.of_le h (by exact_mod_cast Nat.lt_succ_iff.1 hk)

lemma tc_zero (g : ℝ → ℝ) (ξ : ℝ) : tc g ξ 0 = g ξ := by simp [tc]

lemma tc_add {f g : ℝ → ℝ} {ξ : ℝ} (hf : Sm f ξ) (hg : Sm g ξ) {k : ℕ} (hk : k < 9) :
    tc (fun x => f x + g x) ξ k = tc f ξ k + tc g ξ k := by
  unfold tc; rw [iteratedDeriv_fun_add (hf.le hk) (hg.le hk), add_div]

lemma tc_sub {f g : ℝ → ℝ} {ξ : ℝ} (hf : Sm f ξ) (hg : Sm g ξ) {k : ℕ} (hk : k < 9) :
    tc (fun x => f x - g x) ξ k = tc f ξ k - tc g ξ k := by
  unfold tc; rw [iteratedDeriv_fun_sub (hf.le hk) (hg.le hk), sub_div]

/-- Leibniz's rule in this normalisation is the Cauchy product. -/
lemma tc_mul {f g : ℝ → ℝ} {ξ : ℝ} (hf : Sm f ξ) (hg : Sm g ξ) {k : ℕ} (hk : k < 9) :
    tc (fun x => f x * g x) ξ k = ∑ i ∈ Finset.range (k + 1), tc f ξ i * tc g ξ (k - i) := by
  unfold tc
  rw [iteratedDeriv_fun_mul (hf.le hk) (hg.le hk), Finset.sum_div]
  refine Finset.sum_congr rfl fun i hi => ?_
  have hi' : i ≤ k := Nat.lt_succ_iff.1 (Finset.mem_range.1 hi)
  have h := Nat.choose_mul_factorial_mul_factorial hi'
  have h' : (k.choose i : ℝ) * i ! * (k - i)! = k ! := by exact_mod_cast h
  have h1 : (i ! : ℝ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero i
  have h2 : ((k - i)! : ℝ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero _
  have h3 : (k ! : ℝ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero k
  rw [div_mul_div_comm, div_eq_div_iff h3 (mul_ne_zero h1 h2), ← h']
  ring

lemma tc_congr {f g : ℝ → ℝ} {ξ : ℝ} (h : f =ᶠ[𝓝 ξ] g) (k : ℕ) : tc f ξ k = tc g ξ k := by
  unfold tc; rw [h.iteratedDeriv_eq]

/-- The quotient's recurrence. -/
lemma tc_div {f g : ℝ → ℝ} {ξ : ℝ} (hf : Sm f ξ) (hg : Sm g ξ) (h0 : g ξ ≠ 0) {k : ℕ} (hk : k < 9) :
    tc (fun x => f x / g x) ξ k =
      (tc f ξ k - ∑ i ∈ Finset.range k, tc g ξ (i + 1) * tc (fun x => f x / g x) ξ (k - (i + 1))) /
        tc g ξ 0 := by
  have hq : Sm (fun x => f x / g x) ξ := ContDiffAt.div hf hg h0
  have hne : ∀ᶠ x in 𝓝 ξ, g x ≠ 0 := hg.continuousAt.eventually_ne h0
  have he : f =ᶠ[𝓝 ξ] fun x => g x * (f x / g x) := by
    filter_upwards [hne] with x hx; field_simp
  have := tc_congr he k
  rw [tc_mul hg hq hk, Finset.sum_range_succ', Nat.sub_zero] at this
  rw [this, tc_zero, eq_div_iff h0]; ring

/-- The root's recurrence. -/
lemma tc_sqrt {f : ℝ → ℝ} {ξ : ℝ} (hf : Sm f ξ) (h0 : 0 < f ξ) {k : ℕ} (hk : k + 1 < 9) :
    tc (fun x => √(f x)) ξ (k + 1) =
      (tc f ξ (k + 1) - ∑ i ∈ Finset.range k,
        tc (fun x => √(f x)) ξ (i + 1) * tc (fun x => √(f x)) ξ (k + 1 - (i + 1))) /
        (tc (fun x => √(f x)) ξ 0 + tc (fun x => √(f x)) ξ 0) := by
  have hs : Sm (fun x => √(f x)) ξ := ContDiffAt.sqrt hf h0.ne'
  have hpos : ∀ᶠ x in 𝓝 ξ, 0 < f x := hf.continuousAt.eventually_const_lt h0
  have he : f =ᶠ[𝓝 ξ] fun x => √(f x) * √(f x) := by
    filter_upwards [hpos] with x hx; rw [Real.mul_self_sqrt hx.le]
  have := tc_congr he (k + 1)
  rw [tc_mul hs hs hk, Finset.sum_range_succ', Finset.sum_range_succ, Nat.sub_self, Nat.sub_zero]
    at this
  have hr : 0 < √(f ξ) := Real.sqrt_pos.2 h0
  rw [this, tc_zero, eq_div_iff (by positivity)]; ring

lemma tc_const (c ξ : ℝ) (k : ℕ) : tc (fun _ => c) ξ k = if k = 0 then c else 0 := by
  unfold tc; rw [iteratedDeriv_const]; split
  · rename_i h; simp [h]
  · simp

lemma tc_id (ξ : ℝ) (k : ℕ) : tc (fun x => x) ξ k = if k = 0 then ξ else if k = 1 then 1 else 0 := by
  unfold tc; rw [iteratedDeriv_fun_id]
  rcases k with _ | _ | k <;> simp

/-! ### `Tay` -/

/-- `Tay`: coefficients `0 … 8` (later ones are never read). -/
abbrev Tay := ℕ → Ivl

/-- `T` holds the Taylor coefficients of `g` at `ξ`, and `g` is smooth there. -/
def Jet (T : Tay) (g : ℝ → ℝ) (ξ : ℝ) : Prop := Sm g ξ ∧ ∀ k < 9, tc g ξ k ∈ T k

variable (A : Arith)

/-- `Interval::ZERO`. -/
noncomputable def zero : Ivl := point ⟨false, 0⟩

lemma mem_zero : (0 : ℝ) ∈ zero := by
  have h := mem_point fin_zero
  have h0 : (⟨false, 0⟩ : Fl).r = 0 := by simp [r, units_zero]
  rwa [h0] at h

/-- The bits of a whole number `0 < n < 2^53` as a float. -/
def natFl (n : ℕ) : Fl :=
  ⟨false, (1022 + Nat.log2 n + 1) * 2 ^ 52 + (n * 2 ^ (52 - Nat.log2 n) - 2 ^ 52)⟩

lemma natFl_spec {n : ℕ} (h0 : 0 < n) (h : n < 2 ^ 53) : (natFl n).fin ∧ (natFl n).r = n := by
  have hl : Nat.log2 n < 53 := (Nat.log2_lt h0.ne').2 h
  have h1 : 2 ^ Nat.log2 n ≤ n := Nat.log2_self_le h0.ne'
  have h2 : n < 2 ^ (Nat.log2 n + 1) := Nat.lt_log2_self
  unfold natFl
  generalize Nat.log2 n = l at *
  have h3 : 2 ^ l * 2 ^ (52 - l) = 2 ^ 52 := by rw [← pow_add]; congr 1; omega
  have h4 : 2 ^ 52 ≤ n * 2 ^ (52 - l) := by rw [← h3]; exact Nat.mul_le_mul_right _ h1
  have h5 : n * 2 ^ (52 - l) < 2 ^ 53 := by
    calc n * 2 ^ (52 - l) < 2 ^ (l + 1) * 2 ^ (52 - l) :=
          Nat.mul_lt_mul_of_pos_right h2 (by positivity)
      _ = 2 * (2 ^ l * 2 ^ (52 - l)) := by rw [pow_succ]; ring
      _ = 2 ^ 53 := by rw [h3]; norm_num
  constructor
  · have : INF = 2047 * 2 ^ 52 := by norm_num [INF]
    simp only [fin]; omega
  · have h6 : 2 ^ 52 + (n * 2 ^ (52 - l) - 2 ^ 52) = n * 2 ^ (52 - l) := by omega
    have h7 : (2 : ℝ) ^ (52 - l) ≠ 0 := by positivity
    rw [r_normal (by omega), two_pow_ulp0 (k := 52 - l) (by omega), h6]
    push_cast; field_simp

lemma mem_natFl {n : ℕ} (h0 : 0 < n) (h : n < 2 ^ 53) : (n : ℝ) ∈ point (natFl n) := by
  have := mem_point (natFl_spec h0 h).1; rwa [(natFl_spec h0 h).2] at this

/-- `s + t 0 + … + t (n-1)`, added in that order. -/
noncomputable def accAdd (s : Ivl) (t : ℕ → Ivl) : ℕ → Ivl
  | 0 => s
  | n + 1 => add A (accAdd s t n) (t n)

/-- `s - t 0 - … - t (n-1)`. -/
noncomputable def accSub (s : Ivl) (t : ℕ → Ivl) : ℕ → Ivl
  | 0 => s
  | n + 1 => sub A (accSub s t n) (t n)

lemma mem_accAdd {s : Ivl} {t : ℕ → Ivl} {x : ℝ} {v : ℕ → ℝ} (hx : x ∈ s) :
    ∀ n, (∀ i < n, v i ∈ t i) → x + ∑ i ∈ Finset.range n, v i ∈ accAdd A s t n
  | 0, _ => by simpa [accAdd] using hx
  | n + 1, h => by
    rw [Finset.sum_range_succ, ← add_assoc]
    exact mem_add A (mem_accAdd hx n fun i hi => h i (by omega)) (h n (by omega))

lemma mem_accSub {s : Ivl} {t : ℕ → Ivl} {x : ℝ} {v : ℕ → ℝ} (hx : x ∈ s) :
    ∀ n, (∀ i < n, v i ∈ t i) → x - ∑ i ∈ Finset.range n, v i ∈ accSub A s t n
  | 0, _ => by simpa [accSub] using hx
  | n + 1, h => by
    rw [Finset.sum_range_succ, ← sub_sub]
    exact mem_sub A (mem_accSub hx n fun i hi => h i (by omega)) (h n (by omega))

namespace Tay

/-- `Tay::constant`. -/
noncomputable def constant (c : Ivl) : Tay := fun k => if k = 0 then c else zero

/-- `Tay::var`. -/
noncomputable def var (x : Ivl) : Tay :=
  fun k => if k = 0 then x else if k = 1 then point (natFl 1) else zero

/-- `Tay::scale`. -/
noncomputable def scale (T : Tay) (c : Ivl) : Tay := fun k => Ivl.mul A (T k) c

/-- `Tay::shift`. -/
noncomputable def shift (T : Tay) (c : Ivl) : Tay := fun k => if k = 0 then Ivl.add A (T 0) c else T k

/-- `Add for Tay`. -/
noncomputable def add (T U : Tay) : Tay := fun k => Ivl.add A (T k) (U k)

/-- `Sub for Tay`. -/
noncomputable def sub (T U : Tay) : Tay := fun k => Ivl.sub A (T k) (U k)

/-- `Mul for Tay`. -/
noncomputable def mul (T U : Tay) : Tay :=
  fun k => accAdd A (Ivl.mul A (T 0) (U k)) (fun i => Ivl.mul A (T (i + 1)) (U (k - (i + 1)))) k

/-- `Div for Tay`: each new coefficient uses the earlier ones. (The `if` only tells Lean that the
recursion goes down; `accSub` never asks for more.) -/
noncomputable def div (T U : Tay) (k : ℕ) : Ivl :=
  Ivl.div A (accSub A (T k)
    (fun i => if _h : i + 1 ≤ k then Ivl.mul A (U (i + 1)) (div T U (k - (i + 1))) else zero) k) (U 0)
termination_by k
decreasing_by omega

/-- `Tay::sqrt`. -/
noncomputable def sqrt (T : Tay) (k : ℕ) : Ivl :=
  if k = 0 then Ivl.sqrt A (T 0) else
    Ivl.div A (accSub A (T k)
      (fun i => if _h : i + 1 < k then Ivl.mul A (sqrt T (i + 1)) (sqrt T (k - (i + 1))) else zero)
      (k - 1)) (Ivl.add A (Ivl.sqrt A (T 0)) (Ivl.sqrt A (T 0)))
termination_by k
decreasing_by all_goals omega

end Tay

namespace Jet

variable {A} {T U : Tay} {f g : ℝ → ℝ} {ξ c : ℝ} {C : Ivl}

lemma constant (hc : c ∈ C) (ξ : ℝ) : Jet (Tay.constant C) (fun _ => c) ξ := by
  refine ⟨contDiffAt_const, fun k _ => ?_⟩
  rw [tc_const]; unfold Tay.constant; split
  · exact hc
  · exact mem_zero

lemma var (hc : ξ ∈ C) : Jet (Tay.var C) (fun x => x) ξ := by
  refine ⟨contDiffAt_id, fun k _ => ?_⟩
  rw [tc_id]; unfold Tay.var; split
  · exact hc
  · split
    · have := mem_natFl (n := 1) (by norm_num) (by norm_num); simpa using this
    · exact mem_zero

lemma add (hf : Jet T f ξ) (hg : Jet U g ξ) : Jet (Tay.add A T U) (fun x => f x + g x) ξ :=
  ⟨ContDiffAt.add hf.1 hg.1, fun k hk => by
    rw [tc_add hf.1 hg.1 hk]; exact mem_add A (hf.2 k hk) (hg.2 k hk)⟩

lemma sub (hf : Jet T f ξ) (hg : Jet U g ξ) : Jet (Tay.sub A T U) (fun x => f x - g x) ξ :=
  ⟨ContDiffAt.sub hf.1 hg.1, fun k hk => by
    rw [tc_sub hf.1 hg.1 hk]; exact mem_sub A (hf.2 k hk) (hg.2 k hk)⟩

lemma mul (hf : Jet T f ξ) (hg : Jet U g ξ) : Jet (Tay.mul A T U) (fun x => f x * g x) ξ :=
  ⟨ContDiffAt.mul hf.1 hg.1, fun k hk => by
    rw [tc_mul hf.1 hg.1 hk, Finset.sum_range_succ', Nat.sub_zero, add_comm]
    exact mem_accAdd A (mem_mul A (hf.2 0 (by norm_num)) (hg.2 k hk)) k
      fun i hi => mem_mul A (hf.2 _ (by omega)) (hg.2 _ (by omega))⟩

lemma scale (hf : Jet T f ξ) (hc : c ∈ C) : Jet (Tay.scale A T C) (fun x => f x * c) ξ :=
  ⟨ContDiffAt.mul hf.1 contDiffAt_const, fun k hk => by
    have : tc (fun x => f x * c) ξ k = tc f ξ k * c := by
      unfold tc; rw [iteratedDeriv_mul_const_field]; ring
    rw [this]; exact mem_mul A (hf.2 k hk) hc⟩

lemma shift (hf : Jet T f ξ) (hc : c ∈ C) : Jet (Tay.shift A T C) (fun x => f x + c) ξ :=
  ⟨ContDiffAt.add hf.1 contDiffAt_const, fun k hk => by
    rw [tc_add hf.1 contDiffAt_const hk, tc_const]; unfold Tay.shift; split
    · rename_i h; subst h; exact mem_add A (hf.2 0 (by norm_num)) hc
    · rw [add_zero]; exact hf.2 k hk⟩

lemma div (hf : Jet T f ξ) (hg : Jet U g ξ) (h0 : g ξ ≠ 0) :
    Jet (Tay.div A T U) (fun x => f x / g x) ξ := by
  refine ⟨ContDiffAt.div hf.1 hg.1 h0, fun k => ?_⟩
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk
    rw [tc_div hf.1 hg.1 h0 hk, Tay.div]
    refine mem_div A (mem_accSub A (hf.2 k hk) k fun i hi => ?_) (hg.2 0 (by norm_num))
    rw [dite_eq_left (by omega : i + 1 ≤ k)]
    exact mem_mul A (hg.2 _ (by omega)) (ih _ (by omega) (by omega))

lemma sqrt (hf : Jet T f ξ) (h0 : 0 < f ξ) : Jet (Tay.sqrt A T) (fun x => √(f x)) ξ := by
  have hz : tc (fun x => √(f x)) ξ 0 ∈ Ivl.sqrt A (T 0) := by
    rw [tc_zero]; have := hf.2 0 (by norm_num); rw [tc_zero] at this; exact mem_sqrt A this
  refine ⟨ContDiffAt.sqrt hf.1 h0.ne', fun k => ?_⟩
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk
    rw [Tay.sqrt]
    split
    · rename_i h; subst h; exact hz
    · obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
      rw [tc_sqrt hf.1 h0 hk, Nat.add_sub_cancel]
      refine mem_div A (mem_accSub A (hf.2 _ hk) j fun i hi => ?_) (mem_add A hz hz)
      rw [dite_eq_left (by omega : i + 1 < j + 1)]
      exact mem_mul A (ih _ (by omega) (by omega)) (ih _ (by omega) (by omega))

end Jet

/-! ### Taylor's formula, integrated -/

lemma tc_continuousOn {g : ℝ → ℝ} {a c : ℝ} (hac : a < c) (hg : ∀ ξ ∈ Icc a c, Sm g ξ) :
    ContinuousOn (fun ξ => tc g ξ 8) (Icc a c) := by
  have h : ContDiffOn ℝ 8 g (Icc a c) := fun ξ hξ => (hg ξ hξ).contDiffWithinAt
  have hc := h.continuousOn_iteratedDerivWithin (m := 8) (by norm_num) (uniqueDiffOn_Icc hac)
  refine (hc.congr fun ξ hξ => ?_).div_const _
  exact (iteratedDerivWithin_eq_iteratedDeriv (uniqueDiffOn_Icc hac) (hg ξ hξ) hξ).symm

/-- Lagrange's remainder in either direction from `μ`. -/
lemma taylor_point {g : ℝ → ℝ} {a c μ : ℝ} (hg : ∀ ξ ∈ Icc a c, Sm g ξ) (hμ : μ ∈ Icc a c)
    {y : ℝ} (hy : y ∈ Icc a c) :
    ∃ ξ ∈ Icc a c, g y - ∑ k ∈ Finset.range 8, tc g μ k * (y - μ) ^ k = tc g ξ 8 * (y - μ) ^ 8 := by
  rcases eq_or_ne μ y with rfl | hne
  · refine ⟨μ, hμ, ?_⟩
    rw [Finset.sum_range_succ']; simp [tc_zero]
  · have hsub : uIcc μ y ⊆ Icc a c := uIcc_subset_Icc hμ hy
    have hcd : ContDiffOn ℝ ((7 : ℕ) + 1) g (uIcc μ y) := fun ξ hξ =>
      ((hg ξ (hsub hξ)).of_le (by norm_num)).contDiffWithinAt
    obtain ⟨ξ, hξ, he⟩ := taylor_mean_remainder_lagrange_iteratedDeriv hne hcd
    refine ⟨ξ, hsub (Ioo_subset_Icc_self hξ), ?_⟩
    rw [taylor_within_apply] at he
    have hs : ∑ k ∈ Finset.range 8, tc g μ k * (y - μ) ^ k =
        ∑ k ∈ Finset.range (7 + 1), ((k ! : ℝ)⁻¹ * (y - μ) ^ k) •
          iteratedDerivWithin k g (uIcc μ y) μ := by
      refine Finset.sum_congr rfl fun k hk => ?_
      rw [iteratedDerivWithin_eq_iteratedDeriv (uniqueDiffOn_uIcc hne)
        ((hg μ hμ).le (by have := Finset.mem_range.1 hk; omega)) left_mem_uIcc, smul_eq_mul]
      unfold tc; ring
    rw [hs, he]; unfold tc; norm_num; ring

/-- **The cell formula**: the polynomial part exactly, and one value of the eighth coefficient. -/
theorem taylor_mean {g : ℝ → ℝ} {a c μ : ℝ} (hac : a < c) (hg : ∀ ξ ∈ Icc a c, Sm g ξ)
    (hμ : μ ∈ Icc a c) :
    ∃ ξ ∈ Icc a c, ∫ y in a..c, g y =
      ∑ k ∈ Finset.range 8, tc g μ k * (((c - μ) ^ (k + 1) - (a - μ) ^ (k + 1)) / (k + 1)) +
        tc g ξ 8 * (((c - μ) ^ 9 - (a - μ) ^ 9) / 9) := by
  have hcont := tc_continuousOn hac hg
  have hgc : ContinuousOn g (Icc a c) := fun ξ hξ => (hg ξ hξ).continuousAt.continuousWithinAt
  have hne : (Icc a c).Nonempty := nonempty_Icc.2 hac.le
  obtain ⟨p, hp, hpm⟩ := isCompact_Icc.exists_isMinOn hne hcont
  obtain ⟨q, hq, hqm⟩ := isCompact_Icc.exists_isMaxOn hne hcont
  have hpow : ∀ k : ℕ, ∫ y in a..c, (y - μ) ^ k =
      ((c - μ) ^ (k + 1) - (a - μ) ^ (k + 1)) / (k + 1) := fun k => by
    rw [intervalIntegral.integral_comp_sub_right (fun y => y ^ k), integral_pow]
  set P : ℝ → ℝ := fun y => ∑ k ∈ Finset.range 8, tc g μ k * (y - μ) ^ k with hP
  have hPc : Continuous P := by unfold P; fun_prop
  have hPi : ∫ y in a..c, P y =
      ∑ k ∈ Finset.range 8, tc g μ k * (((c - μ) ^ (k + 1) - (a - μ) ^ (k + 1)) / (k + 1)) := by
    unfold P
    rw [intervalIntegral.integral_finsetSum fun k _ => by
      apply Continuous.intervalIntegrable; fun_prop]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [intervalIntegral.integral_const_mul, hpow]
  have hgi : IntervalIntegrable g MeasureTheory.volume a c :=
    ContinuousOn.intervalIntegrable (by rwa [uIcc_of_le hac.le])
  have hFi := hgi.sub (hPc.intervalIntegrable (μ := MeasureTheory.volume) a c)
  set K : ℝ := ((c - μ) ^ 9 - (a - μ) ^ 9) / 9 with hK
  have hK8 : ∫ y in a..c, (y - μ) ^ 8 = K := by rw [hpow, hK]; norm_num
  have hKpos : 0 < K := by
    have : (a - μ) ^ 9 < (c - μ) ^ 9 := (Odd.strictMono_pow (by decide)) (by linarith)
    rw [hK]; linarith
  have hb : ∀ m : ℝ, IntervalIntegrable (fun y => m * (y - μ) ^ 8) MeasureTheory.volume a c :=
    fun m => by apply Continuous.intervalIntegrable; fun_prop
  have hlow : tc g p 8 * K ≤ ∫ y in a..c, (g y - P y) := by
    rw [← hK8, ← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_mono_on hac.le (hb _) hFi fun y hy => ?_
    obtain ⟨ξ, hξ, he⟩ := taylor_point hg hμ hy
    rw [show g y - P y = _ from he]
    exact mul_le_mul_of_nonneg_right (hpm hξ) (by positivity)
  have hupp : ∫ y in a..c, (g y - P y) ≤ tc g q 8 * K := by
    rw [← hK8, ← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_mono_on hac.le hFi (hb _) fun y hy => ?_
    obtain ⟨ξ, hξ, he⟩ := taylor_point hg hμ hy
    rw [show g y - P y = _ from he]
    exact mul_le_mul_of_nonneg_right (hqm hξ) (by positivity)
  have hmid : (∫ y in a..c, (g y - P y)) / K ∈ Icc (tc g p 8) (tc g q 8) :=
    ⟨(le_div_iff₀ hKpos).2 hlow, (div_le_iff₀ hKpos).2 hupp⟩
  obtain ⟨ξ, hξ, he⟩ := isPreconnected_Icc.intermediate_value hp hq hcont hmid
  refine ⟨ξ, hξ, ?_⟩
  have h1 : tc g ξ 8 * K = ∫ y in a..c, (g y - P y) := by
    simp only at he; rw [he, div_mul_cancel₀ _ hKpos.ne']
  rw [h1, ← hPi, intervalIntegral.integral_sub hgi (hPc.intervalIntegrable _ _)]; ring

/-! ### The midpoint -/

/-- Half the largest finite float: ends below it cannot overflow the code's subtraction. -/
noncomputable def big : ℝ := (⟨false, INF - 1⟩ : Fl).r / 2

/-- A finite float well inside the range. -/
def Ok (x : Fl) : Prop := x.fin ∧ |x.r| < big

/-- `0.5`. -/
def halfFl : Fl := ⟨false, 1022 * 2 ^ 52⟩

lemma halfFl_spec : halfFl.fin ∧ halfFl.r = 1 / 2 := by
  constructor
  · norm_num [halfFl, fin, INF]
  · have := r_normal (e := 1021) (f := 0) (by norm_num)
    rw [halfFl, show 1022 * 2 ^ 52 = (1021 + 1) * 2 ^ 52 + 0 by norm_num, this,
      two_pow_ulp0 (k := 53) (by norm_num)]
    norm_num

lemma rounds_ge {z : ℝ} {x y : Fl} (h : Rounds z x) (hx : x.fin) (hy : y.fin) (hyz : y.r ≤ z) :
    y.r ≤ x.r := by
  by_contra hc
  push Not at hc
  have := h.2.1 hx y hy
  rw [abs_of_neg (by linarith), abs_of_nonpos (by linarith)] at this; linarith

lemma rounds_le {z : ℝ} {x y : Fl} (h : Rounds z x) (hx : x.fin) (hy : y.fin) (hyz : z ≤ y.r) :
    x.r ≤ y.r := by
  by_contra hc
  push Not at hc
  have := h.2.1 hx y hy
  rw [abs_of_pos (by linarith), abs_of_nonneg (by linarith)] at this; linarith

lemma rounds_fin {z : ℝ} {x : Fl} (h : Rounds z x) (hz : |z| < 2 * big) : x.fin := by
  have hz := abs_lt.1 hz
  unfold big at hz
  rcases fin_or h.1 with h1 | h1 | h1
  · exact h1
  · have := h.2.2.1 h1; linarith [hz.2]
  · have := h.2.2.2 h1; linarith [hz.1]

/-- Every float is a whole number of `2^-1074`s. -/
lemma r_eq_int (x : Fl) : ∃ k : ℤ, x.r = k * ulp0 := by
  refine ⟨if x.neg then -(units x.n : ℤ) else units x.n, ?_⟩
  unfold r; split <;> push_cast <;> ring

lemma units_small {n : ℕ} (h : n ≤ 2 ^ 53) : units n = n := by
  unfold units; split
  · rfl
  · rcases h.lt_or_eq with h | h
    · have h1 : n / 2 ^ 52 = 1 := by omega
      have h2 : n % 2 ^ 52 = n - 2 ^ 52 := by omega
      rw [h1, h2]; omega
    · subst h; norm_num

lemma r_small {n : ℕ} (h : n ≤ 2 ^ 53) : (⟨false, n⟩ : Fl).r = n * ulp0 := by
  simp [r, units_small h]

/-- `a + 0.5 * (c - a)` as the machine computes it. -/
def mid (a c : Fl) : Fl := A.add a (A.mul halfFl (A.add c a.opp))

/-- **The rounded midpoint is in the cell**, for every pair of ends: subnormal halving included. -/
theorem mid_mem {a c : Fl} (ha : Ok a) (hc : Ok c) (hac : a.r < c.r) :
    Ok (mid A a c) ∧ a.r ≤ (mid A a c).r ∧ (mid A a c).r ≤ c.r := by
  have ha' := abs_lt.1 ha.2
  have hc' := abs_lt.1 hc.2
  have hu := ulp0_pos
  -- the difference
  have hd := A.add_fin hc.1 (b := a.opp) ha.1
  rw [r_opp, ← sub_eq_add_neg] at hd
  set d := A.add c a.opp
  have hdf : d.fin := rounds_fin hd (by rw [abs_lt]; constructor <;> linarith)
  have h0r : (⟨false, 0⟩ : Fl).r = 0 := by simp [r, units_zero]
  have hd0 : 0 ≤ d.r := by
    have := rounds_ge hd hdf fin_zero (by rw [h0r]; linarith); rwa [h0r] at this
  have hd2 : d.r ≤ 2 * (c.r - a.r) := by
    have := hd.2.1 hdf _ fin_zero
    rw [h0r, zero_sub, abs_neg, abs_of_pos (by linarith : 0 < c.r - a.r)] at this
    linarith [le_abs_self (d.r - (c.r - a.r))]
  -- half of it
  have hh := A.mul_fin halfFl_spec.1 hdf
  rw [halfFl_spec.2] at hh
  set h := A.mul halfFl d
  have hhf : h.fin := rounds_fin hh (by rw [abs_lt]; constructor <;> linarith)
  have hh0 : 0 ≤ h.r := by
    have := rounds_ge hh hhf fin_zero (by rw [h0r]; linarith); rwa [h0r] at this
  have hhD : h.r ≤ c.r - a.r := by
    obtain ⟨i, hi⟩ := r_eq_int c
    obtain ⟨j, hj⟩ := r_eq_int a
    have hij : c.r - a.r = ((i - j : ℤ) : ℝ) * ulp0 := by rw [hi, hj]; push_cast; ring
    have hpos : 0 < i - j := by
      have : (0 : ℝ) < ((i - j : ℤ) : ℝ) * ulp0 := by rw [← hij]; linarith
      exact_mod_cast (mul_pos_iff_of_pos_right hu).1 this
    obtain ⟨K, hK⟩ : ∃ K : ℕ, i - j = K := ⟨(i - j).toNat, by omega⟩
    rw [hK] at hij
    have hIN : (2 : ℕ) ^ 53 + 1 < INF := by norm_num [INF]
    rcases le_or_gt K (2 ^ 53) with hK' | hK'
    · -- the difference is a float
      have hf : (⟨false, K⟩ : Fl).fin := by simp only [fin]; omega
      have hr : (⟨false, K⟩ : Fl).r = c.r - a.r := by
        rw [hij, r_small hK']; push_cast; rfl
      have h1 := rounds_le hd hdf hf hr.ge
      rw [← hr]; exact rounds_le hh hhf hf (by rw [hr] at h1 ⊢; linarith)
    · -- the rounded difference is so large that halving is exact
      have hf : (⟨false, 2 ^ 53⟩ : Fl).fin := by simp only [fin]; omega
      have hr : (⟨false, 2 ^ 53⟩ : Fl).r = 2 ^ 53 * ulp0 := by
        rw [r_small le_rfl]; norm_num
      have h1 : (⟨false, 2 ^ 53⟩ : Fl).r ≤ d.r := by
        refine rounds_ge hd hdf hf ?_
        rw [hr, hij]
        have : (2 : ℝ) ^ 53 ≤ K := by exact_mod_cast hK'.le
        exact mul_le_mul_of_nonneg_right this hu.le
      have hk : (2 ^ 53 : ℤ) ≤ d.key := by
        rw [← EReal.coe_le_coe_iff, ← val_of_fin hf, ← val_of_fin hdf,
          val_le_iff (not_nan_of_fin hf) (not_nan_of_fin hdf)] at h1
        simpa [key] using h1
      have hneg : d.neg = false := neg_of_key_pos (by omega)
      have hdn : 2 ^ 53 ≤ d.n := by simp only [key, hneg, Bool.false_eq_true, ite_false] at hk; omega
      have hdI : d.n < INF := hdf
      have hf2 : (⟨false, d.n - 2 ^ 52⟩ : Fl).fin := by simp only [fin]; omega
      have hr2 : (⟨false, d.n - 2 ^ 52⟩ : Fl).r = d.r / 2 := by
        have e1 : units d.n = 2 * units (d.n - 2 ^ 52) := by
          unfold units
          rw [ite_eq_right (by omega), ite_eq_right (by omega)]
          have g1 : (d.n - 2 ^ 52) % 2 ^ 52 = d.n % 2 ^ 52 := by omega
          have g2 : d.n / 2 ^ 52 - 1 = ((d.n - 2 ^ 52) / 2 ^ 52 - 1) + 1 := by omega
          rw [g1, g2, pow_succ]; ring
        simp only [r, hneg, e1, Bool.false_eq_true, ite_false]; push_cast; ring
      have := rounds_le hh hhf hf2 (by rw [hr2]; linarith)
      rw [hr2] at this; linarith
  -- and the sum
  have hm := A.add_fin ha.1 hhf
  have hmf : (A.add a h).fin := rounds_fin hm (by rw [abs_lt]; constructor <;> linarith)
  have h1 := rounds_ge hm hmf ha.1 (by linarith)
  have h2 := rounds_le hm hmf hc.1 (by linarith)
  exact ⟨⟨hmf, by unfold mid; rw [abs_lt]; constructor <;> linarith⟩, h1, h2⟩

/-! ### `quad.rs` -/

/-- `x, x·x, (x·x)·x, …`: the running powers `pl`, `ph`. -/
noncomputable def pw (X : Ivl) : ℕ → Ivl
  | 0 => X
  | k + 1 => Ivl.mul A (pw X k) X

lemma mem_pw {X : Ivl} {x : ℝ} (hx : x ∈ X) : ∀ k, x ^ (k + 1) ∈ pw A X k
  | 0 => by simpa [pw] using hx
  | k + 1 => by rw [pow_succ]; exact mem_mul A (mem_pw hx k) hx

/-- `cell`. -/
noncomputable def cell (G : Tay → Tay) (a c : Fl) : Ivl :=
  let mu := mid A a c
  let xl := Ivl.sub A (point a) (point mu)
  let xh := Ivl.sub A (point c) (point mu)
  accAdd A zero (fun k => Ivl.mul A
    (if k < 8 then G (Tay.var (point mu)) k else G (Tay.var (Ivl.new a c)) k)
    (Ivl.div A (Ivl.sub A (pw A xh k) (pw A xl k)) (point (natFl (k + 1))))) 9

/-- The integrand on series, `G`, follows the integrand on numbers, `g`, at every point of `s`. -/
def Follows (G : Tay → Tay) (g : ℝ → ℝ) (s : Set ℝ) : Prop :=
  ∀ ξ ∈ s, ∀ T, Jet T (fun x => x) ξ → Jet (G T) g ξ

lemma Follows.smooth {G : Tay → Tay} {g : ℝ → ℝ} {s : Set ℝ} (h : Follows G g s) :
    ∀ ξ ∈ s, Sm g ξ := fun ξ hξ => (h ξ hξ _ (Jet.var (mem_entire ξ))).1

lemma Follows.mono {G : Tay → Tay} {g : ℝ → ℝ} {s t : Set ℝ} (h : Follows G g s) (ht : t ⊆ s) :
    Follows G g t := fun ξ hξ => h ξ (ht hξ)

/-- **A cell's enclosure holds its integral.** -/
theorem cell_mem {G : Tay → Tay} {g : ℝ → ℝ} {a c : Fl} (ha : Ok a) (hc : Ok c) (hac : a.r < c.r)
    (hG : Follows G g (Icc a.r c.r)) : ∫ y in a.r..c.r, g y ∈ cell A G a c := by
  obtain ⟨hm, hm1, hm2⟩ := mid_mem A ha hc hac
  obtain ⟨ξ, hξ, he⟩ := taylor_mean hac hG.smooth ⟨hm1, hm2⟩
  have hl := mem_sub A (mem_point ha.1) (mem_point hm.1)
  have hh := mem_sub A (mem_point hc.1) (mem_point hm.1)
  have hover : ξ ∈ Ivl.new a c := mem_new fun _ _ => by
    rw [val_of_fin ha.1, val_of_fin hc.1, EReal.coe_le_coe_iff, EReal.coe_le_coe_iff]; exact hξ
  rw [he]
  have key : ∑ k ∈ Finset.range 8, tc g (mid A a c).r k *
      (((c.r - (mid A a c).r) ^ (k + 1) - (a.r - (mid A a c).r) ^ (k + 1)) / (k + 1)) +
        tc g ξ 8 * (((c.r - (mid A a c).r) ^ 9 - (a.r - (mid A a c).r) ^ 9) / 9) =
      0 + ∑ k ∈ Finset.range 9, (if k < 8 then tc g (mid A a c).r k else tc g ξ k) *
        (((c.r - (mid A a c).r) ^ (k + 1) - (a.r - (mid A a c).r) ^ (k + 1)) / ((k + 1 : ℕ) : ℝ)) := by
    rw [zero_add, Finset.sum_range_succ _ 8]
    congr 1
    · refine Finset.sum_congr rfl fun k hk => ?_
      rw [ite_eq_left (Finset.mem_range.1 hk)]; push_cast; ring_nf
  rw [key]
  unfold cell
  refine mem_accAdd A mem_zero 9 fun k hk => mem_mul A ?_ (mem_div A (mem_sub A (mem_pw A hh k)
    (mem_pw A hl k)) (mem_natFl (by omega) (by omega)))
  split
  · exact (hG _ ⟨hm1, hm2⟩ _ (Jet.var (mem_point hm.1))).2 k (by omega)
  · exact (hG ξ hξ _ (Jet.var hover)).2 k hk

open Classical in
/-- `adapt`. `done` and `stuck` stand for its two tests on widths, whatever they decide. -/
noncomputable def adapt (G : Tay → Tay) (done : Ivl → Prop) (stuck : Ivl → Ivl → Prop) :
    ℕ → Fl → Fl → Ivl → Ivl
  | 0, _, _, whole => whole
  | depth + 1, a, c, whole =>
    if done whole then whole
    else if (mid A a c).val ≤ a.val ∨ c.val ≤ (mid A a c).val then whole
    else if stuck whole (Ivl.add A (cell A G a (mid A a c)) (cell A G (mid A a c) c)) then
      Ivl.add A (cell A G a (mid A a c)) (cell A G (mid A a c) c)
    else Ivl.add A (adapt G done stuck depth a (mid A a c) (cell A G a (mid A a c)))
      (adapt G done stuck depth (mid A a c) c (cell A G (mid A a c) c))

theorem adapt_mem {G : Tay → Tay} {g : ℝ → ℝ} (done : Ivl → Prop) (stuck : Ivl → Ivl → Prop)
    (depth : ℕ) : ∀ {a c : Fl} {whole : Ivl}, Ok a → Ok c → a.r < c.r →
      Follows G g (Icc a.r c.r) → ∫ y in a.r..c.r, g y ∈ whole →
      ∫ y in a.r..c.r, g y ∈ adapt A G done stuck depth a c whole := by
  induction depth with
  | zero => intro a c whole _ _ _ _ h; exact h
  | succ n ih =>
    intro a c whole ha hc hac hG h
    obtain ⟨hm, hm1, hm2⟩ := mid_mem A ha hc hac
    unfold adapt
    split
    · exact h
    split
    · exact h
    rename_i hs
    push Not at hs
    rw [val_of_fin ha.1, val_of_fin hc.1, val_of_fin hm.1, EReal.coe_lt_coe_iff,
      EReal.coe_lt_coe_iff] at hs
    have hGl := hG.mono (Icc_subset_Icc_right hm2)
    have hGr := hG.mono (Icc_subset_Icc_left hm1)
    have hl := cell_mem A ha hm hs.1 hGl
    have hr := cell_mem A hm hc hs.2 hGr
    have hint : ∀ {p q : ℝ}, p ≤ q → Follows G g (Icc p q) →
        IntervalIntegrable g MeasureTheory.volume p q := fun hpq hF =>
      ContinuousOn.intervalIntegrable (by
        rw [uIcc_of_le hpq]
        exact fun ξ hξ => (hF.smooth ξ hξ).continuousAt.continuousWithinAt)
    rw [← intervalIntegral.integral_add_adjacent_intervals (hint hm1 hGl) (hint hm2 hGr)]
    split
    · exact mem_add A hl hr
    · exact mem_add A (ih ha hm hs.1 hGl hl) (ih hm hc hs.2 hGr hr)

open Classical in
/-- `integrate`. -/
noncomputable def integrate (G : Tay → Tay) (done : Ivl → Prop) (stuck : Ivl → Ivl → Prop)
    (a c : Fl) : Ivl :=
  if a.val = c.val then zero else adapt A G done stuck 30 a c (cell A G a c)

/-- **`integrate` holds `∫ₐᶜ g`**, for `a ≤ c` and `g` smooth on `[a, c]`. -/
theorem integrate_mem {G : Tay → Tay} {g : ℝ → ℝ} (done : Ivl → Prop) (stuck : Ivl → Ivl → Prop)
    {a c : Fl} (ha : Ok a) (hc : Ok c) (hac : a.r ≤ c.r) (hG : Follows G g (Icc a.r c.r)) :
    ∫ y in a.r..c.r, g y ∈ integrate A G done stuck a c := by
  unfold integrate
  split
  · rename_i h; rw [val_of_fin ha.1, val_of_fin hc.1, EReal.coe_eq_coe_iff] at h; rw [h, intervalIntegral.integral_same]; exact mem_zero
  · rename_i h
    rw [val_of_fin ha.1, val_of_fin hc.1, EReal.coe_eq_coe_iff] at h
    have hlt := lt_of_le_of_ne hac h
    exact adapt_mem A done stuck 30 ha hc hlt hG (cell_mem A ha hc hlt hG)

end GRKitChecks.Quadrature
