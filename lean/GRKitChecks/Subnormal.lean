/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Algebra.Order.Ring.Nat
import Mathlib.Order.Bounds.Basic
import Mathlib.Data.Nat.Log
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Algebra.Order.Field.Power

/-!
# Rounding once below the normal range (GRKit `grkit-prec`: `subnormal_steps`)

`a · 2^e` counted in steps of `2^−1074` is `a / 2^s` with `s = −1074 − e`. Integers only, so this is what the code computes.

* `steps_nearest`: the count is the nearest one, and the even one of two at the same distance.
* `steps_up`: rounding up, it is the least count not below the value.
* `steps_far`: the code's own branch for `s > 128` agrees.
* `below`: the test for being below the normal range (`below_normal`).
* `fits`: the range test of `Fixed::from_i128_pow2` refuses exactly the values that do not fit in 256 bits.
-/

namespace GRKitChecks.Subnormal

/-- `subnormal_steps(a, e, false)`, `s = −1074 − e ≥ 1` -/
def nearest (a s : ℕ) : ℕ :=
  a / 2 ^ s + if 2 ^ (s - 1) < a % 2 ^ s ∨ (a % 2 ^ s = 2 ^ (s - 1) ∧ a / 2 ^ s % 2 = 1) then 1 else 0

/-- `subnormal_steps(a, e, true)` -/
def up (a s : ℕ) : ℕ := a / 2 ^ s + if a % 2 ^ s ≠ 0 then 1 else 0

/-- **Rounded once, to nearest with ties to even**: `|n − a/2^s| ≤ 1/2`, and where it is `1/2` the count `n` is even. -/
theorem steps_nearest (a : ℕ) {s : ℕ} (hs : 1 ≤ s) :
    2 * a ≤ (2 * nearest a s + 1) * 2 ^ s ∧ 2 * nearest a s * 2 ^ s ≤ 2 * a + 2 ^ s ∧
      ((2 * a = (2 * nearest a s + 1) * 2 ^ s ∨ 2 * nearest a s * 2 ^ s = 2 * a + 2 ^ s) → nearest a s % 2 = 0) := by
  obtain ⟨k, rfl⟩ : ∃ k, s = k + 1 := ⟨s - 1, by omega⟩
  unfold nearest
  rw [Nat.add_sub_cancel, pow_succ]
  have hp : 0 < 2 ^ k := by positivity
  generalize 2 ^ k = p at *
  have h1 := Nat.div_add_mod a (p * 2)
  have h2 := Nat.mod_lt a (by omega : 0 < p * 2)
  generalize a / (p * 2) = q at *
  generalize a % (p * 2) = r at *
  have e : p * 2 * q = 2 * (p * q) := by ring
  have e1 : ∀ n, (2 * n + 1) * (p * 2) = 4 * (p * n) + 2 * p := fun n => by ring
  have e2 : ∀ n, 2 * n * (p * 2) = 4 * (p * n) := fun n => by ring
  rw [e] at h1
  split_ifs with h
  · rw [e1, e2, mul_add, mul_one]
    refine ⟨by omega, by omega, fun h' => ?_⟩
    omega
  · rw [e1, e2, add_zero]
    refine ⟨by omega, by omega, fun h' => ?_⟩
    omega

/-- **Rounded up**: the least count of steps that is not below the value -/
theorem steps_up (a s : ℕ) : IsLeast {n | a ≤ n * 2 ^ s} (up a s) := by
  unfold up
  have hp : 0 < 2 ^ s := by positivity
  generalize 2 ^ s = p at *
  have h1 := Nat.div_add_mod a p
  have h2 := Nat.mod_lt a hp
  constructor
  · simp only [Set.mem_ofPred_eq]
    split_ifs with h
    · rw [add_mul, one_mul, mul_comm]; omega
    · rw [add_zero, mul_comm]; omega
  · intro n hn
    simp only [Set.mem_ofPred_eq] at hn
    split_ifs with h
    · by_contra hc
      have : n ≤ a / p := by omega
      have := Nat.mul_le_mul_left p this
      rw [mul_comm n p] at hn
      omega
    · rw [add_zero]; exact Nat.div_le_of_le_mul (by rwa [mul_comm])

/-- For `s > 128` the code cannot shift, and says 0 steps to nearest and 1 step up. -/
theorem steps_far {a s : ℕ} (h0 : a ≠ 0) (ha : a < 2 ^ 128) (hs : 128 < s) : nearest a s = 0 ∧ up a s = 1 := by
  have h1 : 2 ^ 128 ≤ 2 ^ (s - 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
  have h2 : 2 ^ (s - 1) ≤ 2 ^ s := Nat.pow_le_pow_right (by norm_num) (by omega)
  have h3 : a < 2 ^ s := by omega
  unfold nearest up
  rw [Nat.div_eq_of_lt h3, Nat.mod_eq_of_lt h3]
  constructor
  · rw [ite_eq_right (by omega)]
  · rw [ite_eq_left h0]

/-- `below_normal`, with `n = −1022`: `127 − clz(a)` is `log₂ a` rounded down. -/
theorem below {a : ℕ} (h0 : a ≠ 0) (e n : ℤ) : (Nat.log 2 a : ℤ) + e < n ↔ (a : ℝ) * 2 ^ e < 2 ^ n := by
  have h2 : (0 : ℝ) < 2 := by norm_num
  have l1 : ((2 : ℝ) ^ (Nat.log 2 a : ℤ)) ≤ a := by rw [zpow_natCast]; exact_mod_cast Nat.pow_log_le_self 2 h0
  have l2 : (a : ℝ) < 2 ^ ((Nat.log 2 a : ℤ) + 1) := by
    have := Nat.lt_pow_succ_log_self (by norm_num : 1 < 2) a
    exact_mod_cast this
  have he : (0 : ℝ) < 2 ^ e := zpow_pos h2 e
  constructor
  · intro h
    calc (a : ℝ) * 2 ^ e < 2 ^ ((Nat.log 2 a : ℤ) + 1) * 2 ^ e := mul_lt_mul_of_pos_right l2 he
      _ = 2 ^ ((Nat.log 2 a : ℤ) + 1 + e) := (zpow_add₀ h2.ne' _ _).symm
      _ ≤ 2 ^ n := zpow_le_zpow_right₀ (by norm_num) (by omega)
  · intro h
    have : (2 : ℝ) ^ ((Nat.log 2 a : ℤ) + e) < 2 ^ n := by
      rw [zpow_add₀ h2.ne']; exact (mul_le_mul_of_nonneg_right l1 he.le).trans_lt h
    exact (zpow_lt_zpow_iff_right₀ (by norm_num : (1 : ℝ) < 2)).mp this

/-- `from_i128_pow2`: with `k` the least number of bits that holds `m ≠ 0` without its sign, `m · 2^s` fits in 256 bits exactly when
`k + s ≤ 255`. -/
theorem fits {m : ℤ} {k : ℕ} (h : -2 ^ k ≤ m ∧ m < 2 ^ k) (hk : ∀ j, -2 ^ j ≤ m ∧ m < 2 ^ j → k ≤ j) (h0 : m ≠ 0) (s : ℕ) :
    k + s ≤ 255 ↔ -2 ^ 255 ≤ m * 2 ^ s ∧ m * 2 ^ s < 2 ^ 255 := by
  have hs : (0 : ℤ) < 2 ^ s := by positivity
  constructor
  · intro hle
    have e : (2 : ℤ) ^ (k + s) ≤ 2 ^ 255 := pow_le_pow_right₀ (by norm_num) hle
    rw [pow_add] at e
    generalize (2 : ℤ) ^ s = S at *
    generalize (2 : ℤ) ^ k = K at *
    constructor <;> nlinarith [h.1, h.2]
  · rintro ⟨h1, h2⟩
    rcases Nat.lt_or_ge 255 s with hc | hc
    · exfalso
      have e : (2 : ℤ) ^ 256 ≤ 2 ^ s := pow_le_pow_right₀ (by norm_num) hc
      rw [show (2 : ℤ) ^ 256 = 2 ^ 255 * 2 by norm_num] at e
      have p : (0 : ℤ) < 2 ^ 255 := by positivity
      generalize (2 : ℤ) ^ 255 = T at *
      generalize (2 : ℤ) ^ s = S at *
      rcases lt_or_gt_of_ne h0 with hm | hm <;> nlinarith
    · have e : (2 : ℤ) ^ 255 = 2 ^ (255 - s) * 2 ^ s := by rw [← pow_add, Nat.sub_add_cancel hc]
      rw [e] at h1 h2
      have := hk (255 - s) ⟨by rw [← neg_mul] at h1; exact le_of_mul_le_mul_right h1 hs, lt_of_mul_lt_mul_right h2 hs.le⟩
      omega

end GRKitChecks.Subnormal
