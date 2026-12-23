/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Algebra.Order.Archimedean.Basic
import Mathlib.Data.Nat.Size
import SRKitChecks.ExactClock
import GRKitChecks.Quadrature

/-!
# GRKit's ball numbers never lose the true value

`grkit-prec/src/mag.rs` and `ball.rs`: a ball is a midpoint `±m 2^e`, with `m` a whole number of exactly `P` bits,
and a radius that is rounded up. Integers only, so the definitions below are the code's own arithmetic; the one
use of floating point is the square root inside `Mag::sqrt_down`.

**Why it is true.** Every operation makes two errors: it cuts the new midpoint to `P` bits, and it takes in inputs that
are themselves only known to a radius. Each is bounded by an elementary inequality,

  `|xy - XY| ≤ |X| r_y + |Y| r_x + r_x r_y`,   `|x/y - X/Y| ≤ (|X| r_y + |Y| r_x)/(|Y| min|y|)`,
  `|√x - √X| ≤ r_x/(2 √(min x))`,

and the code evaluates the right-hand side with every step rounded in the safe direction (`Mag`).

* `Mag.fromU128_up`, `add_up`, `sub_down`, `mul_up`, `div_up`, `sqrt_down` … : the directed rounding.
* `Ball.mem_norm`, `mem_add`, `mem_mul`, `mem_div`, `mem_divNat`, `mem_sqrt` : the enclosures.
* `Ball.leInt_sound` : a decision `x ≤ n` that the ball makes is right.
* `addCore_fits` : the widest sum stays inside the 128-bit register. The other shifts were only read.
-/

namespace GRKitChecks.Balls

/-! ### `Mag` -/

/-- `Mag { m, e }`, standing for `m 2^e`. -/
structure Mag where
  /-- 64-bit significand -/
  m : ℕ
  /-- exponent -/
  e : ℤ

namespace Mag

/-- The number it stands for. -/
noncomputable def val (a : Mag) : ℝ := a.m * (2 : ℝ) ^ a.e

/-- Zero, or bit 63 set. -/
def WF (a : Mag) : Prop := a.m = 0 ∨ (2 ^ 63 ≤ a.m ∧ a.m < 2 ^ 64)

lemma val_nonneg (a : Mag) : 0 ≤ a.val := by unfold val; positivity

/-- `Mag::ZERO`. -/
def zero : Mag := ⟨0, 0⟩

@[simp] lemma val_zero : zero.val = 0 := by simp [zero, val]
lemma wf_zero : zero.WF := Or.inl rfl

/-- `Mag::pow2`. -/
def pow2 (e : ℤ) : Mag := ⟨2 ^ 63, e - 63⟩

lemma two_ne : (2 : ℝ) ≠ 0 := two_ne_zero

lemma zpow_split (k : ℕ) (e : ℤ) : (2 : ℝ) ^ e = ((2 ^ k : ℕ) : ℝ) * 2 ^ (e - k) := by
  rw [Nat.cast_pow, ← zpow_natCast, Nat.cast_ofNat, ← zpow_add₀ two_ne]; congr 1; ring

lemma val_pow2 (e : ℤ) : (pow2 e).val = 2 ^ e := (zpow_split 63 e).symm

lemma wf_pow2 (e : ℤ) : (pow2 e).WF := Or.inr ⟨le_rfl, by norm_num [pow2]⟩

/-- `Mag::from_u128`: 64 bits of `v 2^e`, rounded up or down. -/
def fromU128 (v : ℕ) (e : ℤ) (up : Bool) : Mag :=
  if v = 0 then zero
  else if 64 < Nat.size v then
    let s := Nat.size v - 64
    if up = true ∧ v % 2 ^ s ≠ 0 then
      if v / 2 ^ s + 1 = 2 ^ 64 then ⟨2 ^ 63, e + s + 1⟩ else ⟨v / 2 ^ s + 1, e + s⟩
    else ⟨v / 2 ^ s, e + s⟩
  else ⟨v * 2 ^ (64 - Nat.size v), e - (64 - Nat.size v : ℕ)⟩

lemma zpow_shift (e : ℤ) (s : ℕ) : (2 : ℝ) ^ (e + s) = 2 ^ s * 2 ^ e := by
  rw [zpow_add₀ two_ne, zpow_natCast]; ring

lemma size_bounds {v : ℕ} (hv : v ≠ 0) : 2 ^ (Nat.size v - 1) ≤ v ∧ v < 2 ^ Nat.size v := by
  have hp : 0 < Nat.size v := Nat.size_pos.2 (Nat.pos_of_ne_zero hv)
  exact ⟨Nat.lt_size.1 (by omega), Nat.lt_size_self v⟩

/-- The top 64 bits of a longer number. -/
lemma top_bounds {v : ℕ} (h : 64 < Nat.size v) :
    2 ^ 63 ≤ v / 2 ^ (Nat.size v - 64) ∧ v / 2 ^ (Nat.size v - 64) < 2 ^ 64 := by
  have hv : v ≠ 0 := by rintro rfl; simp at h
  obtain ⟨h1, h2⟩ := size_bounds hv
  have hs : 0 < 2 ^ (Nat.size v - 64) := by positivity
  constructor
  · rw [Nat.le_div_iff_mul_le hs, ← pow_add]
    exact le_trans (Nat.pow_le_pow_right (by norm_num) (by omega)) h1
  · rw [Nat.div_lt_iff_lt_mul hs, ← pow_add]
    exact lt_of_lt_of_le h2 (Nat.pow_le_pow_right (by norm_num) (by omega))

theorem fromU128_wf (v : ℕ) (e : ℤ) (up : Bool) : (fromU128 v e up).WF := by
  unfold fromU128
  split
  · exact wf_zero
  rename_i hv
  split
  · rename_i h
    obtain ⟨h1, h2⟩ := top_bounds h
    dsimp only
    split
    · split
      · exact Or.inr ⟨le_rfl, by norm_num⟩
      · exact Or.inr ⟨by simp only; omega, by simp only; omega⟩
    · exact Or.inr ⟨h1, h2⟩
  · rename_i h
    obtain ⟨h1, h2⟩ := size_bounds hv
    have hp : 0 < Nat.size v := Nat.size_pos.2 (Nat.pos_of_ne_zero hv)
    refine Or.inr ⟨?_, ?_⟩
    · calc 2 ^ 63 = 2 ^ (Nat.size v - 1) * 2 ^ (64 - Nat.size v) := by
            rw [← pow_add]; congr 1; omega
        _ ≤ v * 2 ^ (64 - Nat.size v) := Nat.mul_le_mul_right _ h1
    · calc v * 2 ^ (64 - Nat.size v) < 2 ^ Nat.size v * 2 ^ (64 - Nat.size v) :=
            Nat.mul_lt_mul_of_pos_right h2 (by positivity)
        _ = 2 ^ 64 := by rw [← pow_add]; congr 1; omega

lemma fromU128_ne {v : ℕ} {e : ℤ} {up : Bool} (hv : v ≠ 0) : (fromU128 v e up).m ≠ 0 := by
  unfold fromU128
  rw [ite_eq_right hv]
  split
  · rename_i h
    have := (top_bounds h).1
    dsimp only
    split <;> [split; skip] <;> dsimp only <;> omega
  · dsimp only; exact Nat.mul_ne_zero hv (by positivity)

lemma fromU128_exact {v : ℕ} (e : ℤ) (up : Bool) (h : Nat.size v ≤ 64) :
    (fromU128 v e up).val = v * 2 ^ e := by
  unfold fromU128
  split
  · rename_i hv; simp [hv]
  · rw [ite_eq_right (by omega)]
    unfold val; dsimp only
    push_cast
    have : (2 : ℝ) ^ (e - (64 - Nat.size v : ℕ)) * 2 ^ (64 - Nat.size v) = 2 ^ e := by
      rw [← zpow_natCast, ← zpow_add₀ two_ne]; congr 1; ring
    rw [mul_assoc, mul_comm ((2 : ℝ) ^ (64 - Nat.size v)), ← this]

theorem fromU128_up (v : ℕ) (e : ℤ) : v * 2 ^ e ≤ (fromU128 v e true).val := by
  by_cases h : Nat.size v ≤ 64
  · rw [fromU128_exact e true h]
  have hv : v ≠ 0 := by rintro rfl; simp at h
  have hpe : (0 : ℝ) < 2 ^ e := by positivity
  unfold fromU128
  rw [ite_eq_right hv, ite_eq_left (by omega)]
  dsimp only
  generalize Nat.size v - 64 = s
  have hs : 0 < 2 ^ s := by positivity
  have hd := Nat.div_add_mod v (2 ^ s)
  have hm := Nat.mod_lt v hs
  have key : ∀ w : ℕ, v ≤ w * 2 ^ s → (v : ℝ) * 2 ^ e ≤ w * 2 ^ (e + s) := fun w hw => by
    rw [zpow_shift, ← mul_assoc]
    have : (v : ℝ) ≤ w * 2 ^ s := by exact_mod_cast hw
    exact mul_le_mul_of_nonneg_right this hpe.le
  split
  · have h1 : v ≤ (v / 2 ^ s + 1) * 2 ^ s := by rw [Nat.add_mul, mul_comm (v / 2 ^ s)]; omega
    split
    · rename_i h2
      refine (key _ h1).trans (le_of_eq ?_)
      unfold val; dsimp only
      rw [h2, zpow_add_one₀ two_ne]; push_cast; ring
    · exact key _ h1
  · rename_i h2
    have h3 : v % 2 ^ s = 0 := by simpa using h2
    exact key (v / 2 ^ s) (by rw [mul_comm]; omega)

theorem fromU128_down (v : ℕ) (e : ℤ) : (fromU128 v e false).val ≤ v * 2 ^ e := by
  by_cases h : Nat.size v ≤ 64
  · rw [fromU128_exact e false h]
  have hv : v ≠ 0 := by rintro rfl; simp at h
  unfold fromU128
  rw [ite_eq_right hv, ite_eq_left (by omega)]
  simp only [Bool.false_eq_true, false_and, ite_false]
  generalize Nat.size v - 64 = s
  unfold val; dsimp only
  rw [zpow_shift, ← mul_assoc]
  have : ((v / 2 ^ s : ℕ) : ℝ) * 2 ^ s ≤ v := by exact_mod_cast Nat.div_mul_le_self v (2 ^ s)
  exact mul_le_mul_of_nonneg_right this (by positivity)

/-- `Mag::cmp_mag`, as "is `a > b`". -/
def gt (a b : Mag) : Bool :=
  if a.m = 0 then false
  else if b.m = 0 then true
  else decide (b.e < a.e) || (decide (a.e = b.e) && decide (b.m < a.m))

/-- **The comparison is right** for normalised numbers: the exponent decides, then the significand. -/
theorem gt_iff {a b : Mag} (ha : a.WF) (hb : b.WF) : gt a b = true ↔ b.val < a.val := by
  have low : ∀ {a b : Mag}, a.WF → b.WF → a.m ≠ 0 → b.e < a.e → b.val < a.val := by
    intro a b ha hb h0 h
    have h1 := (ha.resolve_left h0).1
    have h2 : b.m < 2 ^ 64 := by
      rcases hb with h | h
      · rw [h]; positivity
      · exact h.2
    have h3 : (b.m : ℝ) < 2 ^ (64 : ℤ) := by exact_mod_cast h2
    have h4 : (2 : ℝ) ^ (63 : ℤ) ≤ a.m := by exact_mod_cast h1
    calc b.val < 2 ^ (64 : ℤ) * 2 ^ b.e := by unfold val; gcongr
      _ = 2 ^ (63 : ℤ) * 2 ^ (b.e + 1) := by rw [← zpow_add₀ two_ne, ← zpow_add₀ two_ne]; congr 1; ring
      _ ≤ a.val := by
        unfold val
        have : (2 : ℝ) ^ (b.e + 1) ≤ 2 ^ a.e := zpow_le_zpow_right₀ (by norm_num) (by omega)
        gcongr
  unfold gt
  split
  · rename_i h
    have : a.val = 0 := by simp [val, h]
    rw [this]; simpa using b.val_nonneg
  rename_i h0
  split
  · rename_i h
    have h1 : b.val = 0 := by simp [val, h]
    have h2 : (0 : ℝ) < a.m := by exact_mod_cast Nat.pos_of_ne_zero h0
    rw [h1]; simp only [true_iff]; unfold val; positivity
  rename_i h1
  simp only [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq]
  rcases lt_trichotomy a.e b.e with h | h | h
  · have := low hb ha h1 h
    constructor
    · omega
    · intro h'; linarith
  · have hp : (0 : ℝ) < 2 ^ b.e := by positivity
    unfold val; rw [h, mul_lt_mul_iff_left₀ hp, Nat.cast_lt]; omega
  · have := low ha hb h0 h
    exact ⟨fun _ => this, fun _ => Or.inl h⟩

/-- `b.m 2^{-s}` rounded up to a whole number, as both `add_up` and `sub_down` align it. -/
def align (m : ℕ) (s : ℤ) : ℕ :=
  if s ≤ 0 then m * 2 ^ (-s).toNat
  else if 128 ≤ s then 1
  else m / 2 ^ s.toNat + if m % 2 ^ s.toNat ≠ 0 then 1 else 0

lemma align_ge {m : ℕ} {e base : ℤ} (hm : m < 2 ^ 64) :
    (m : ℝ) * 2 ^ e ≤ align m (base - e) * 2 ^ base := by
  unfold align
  split
  · rename_i h
    push_cast
    rw [mul_assoc, ← zpow_natCast (2 : ℝ), ← zpow_add₀ two_ne]
    refine le_of_eq ?_; congr 2; omega
  split
  · rename_i _ h
    push_cast; rw [one_mul]
    have h1 : (m : ℝ) ≤ 2 ^ (64 : ℤ) := by exact_mod_cast hm.le
    calc (m : ℝ) * 2 ^ e ≤ 2 ^ (64 : ℤ) * 2 ^ e := by gcongr
      _ = 2 ^ (64 + e) := by rw [← zpow_add₀ two_ne]
      _ ≤ 2 ^ base := zpow_le_zpow_right₀ (by norm_num) (by omega)
  · rename_i h _
    obtain ⟨k, hk⟩ : ∃ k : ℕ, base - e = k := ⟨(base - e).toNat, by omega⟩
    rw [hk, Int.toNat_natCast, show base = e + k by omega, zpow_shift, ← mul_assoc]
    have hs : 0 < 2 ^ k := by positivity
    have hd := Nat.div_add_mod m (2 ^ k)
    have hmm := Nat.mod_lt m hs
    have : m ≤ (m / 2 ^ k + if m % 2 ^ k ≠ 0 then 1 else 0) * 2 ^ k := by
      split
      · rw [Nat.add_mul, mul_comm (m / 2 ^ k)]; omega
      · rename_i h2; rw [Nat.add_zero, mul_comm]; push Not at h2; omega
    have h3 : (m : ℝ) ≤ ((m / 2 ^ k + if m % 2 ^ k ≠ 0 then 1 else 0 : ℕ) : ℝ) * 2 ^ k := by
      exact_mod_cast this
    exact mul_le_mul_of_nonneg_right h3 (by positivity)

/-- `add_up` once the operand with the larger exponent is first. -/
def addCore (a b : Mag) : Mag :=
  fromU128 (a.m * 2 ^ 62 + align b.m (a.e - 62 - b.e)) (a.e - 62) true

/-- `Mag::add_up`. -/
def addUp (a b : Mag) : Mag :=
  if a.m = 0 then b else if b.m = 0 then a
  else if b.e ≤ a.e then addCore a b else addCore b a

lemma WF.lt {a : Mag} (h : a.WF) : a.m < 2 ^ 64 := by
  rcases h with h | h
  · rw [h]; positivity
  · exact h.2

lemma addCore_ge {a b : Mag} (hb : b.WF) : a.val + b.val ≤ (addCore a b).val := by
  refine le_trans ?_ (fromU128_up _ _)
  have h := align_ge (m := b.m) (e := b.e) (base := a.e - 62) hb.lt
  have h2 : a.val = (a.m * 2 ^ 62 : ℕ) * (2 : ℝ) ^ (a.e - 62) := by
    unfold val; rw [zpow_split 62, Nat.cast_mul, mul_assoc]; rfl
  rw [Nat.cast_add, add_mul, ← h2]
  unfold val at h ⊢; linarith

theorem add_up {a b : Mag} (ha : a.WF) (hb : b.WF) : a.val + b.val ≤ (addUp a b).val := by
  unfold addUp
  split
  · rename_i h; simp [val, h]
  split
  · rename_i _ h; simp [val, h]
  split
  · exact addCore_ge hb
  · rw [add_comm]; exact addCore_ge ha

theorem addUp_wf {a b : Mag} (ha : a.WF) (hb : b.WF) : (addUp a b).WF := by
  unfold addUp
  split
  · exact hb
  split
  · exact ha
  split <;> exact fromU128_wf _ _ _

/-- The sum fits in 128 bits. -/
theorem addCore_fits {a b : Mag} (ha : a.WF) (hb : b.WF) (he : b.e ≤ a.e) :
    a.m * 2 ^ 62 + align b.m (a.e - 62 - b.e) < 2 ^ 128 := by
  have h1 := ha.lt
  have h2 := hb.lt
  have h3 : align b.m (a.e - 62 - b.e) ≤ 2 ^ 126 := by
    unfold align
    split
    · have : (-(a.e - 62 - b.e)).toNat ≤ 62 := by omega
      calc b.m * 2 ^ (-(a.e - 62 - b.e)).toNat ≤ 2 ^ 64 * 2 ^ 62 :=
            Nat.mul_le_mul h2.le (Nat.pow_le_pow_right (by norm_num) this)
        _ = 2 ^ 126 := by norm_num
    split
    · norm_num
    · have := Nat.div_le_self b.m (2 ^ (a.e - 62 - b.e).toNat)
      split <;> omega
  omega

/-- `Mag::sub_down`. -/
def subDown (a b : Mag) : Mag :=
  if b.m = 0 then a
  else if gt a b = false then zero
  else fromU128 (a.m * 2 ^ 63 - align b.m (a.e - 63 - b.e)) (a.e - 63) false

theorem sub_down {a b : Mag} (hb : b.WF) : (subDown a b).val ≤ max (a.val - b.val) 0 := by
  unfold subDown
  split
  · rename_i h; have : b.val = 0 := by simp [val, h]
    rw [this, sub_zero]; exact le_max_left _ _
  split
  · rw [val_zero]; exact le_max_right _ _
  · refine (fromU128_down _ _).trans ?_
    have h := align_ge (m := b.m) (e := b.e) (base := a.e - 63) hb.lt
    have h2 : a.val = (a.m * 2 ^ 63 : ℕ) * (2 : ℝ) ^ (a.e - 63) := by
      unfold val; rw [zpow_split 63, Nat.cast_mul, mul_assoc]; rfl
    have hp : (0 : ℝ) < 2 ^ (a.e - 63) := by positivity
    rcases le_total (align b.m (a.e - 63 - b.e)) (a.m * 2 ^ 63) with hc | hc
    · refine le_max_of_le_left ?_
      rw [Nat.cast_sub hc, sub_mul, ← h2]
      unfold val at h ⊢; linarith
    · rw [Nat.sub_eq_zero_of_le hc]; simp

theorem subDown_wf {a b : Mag} (ha : a.WF) : (subDown a b).WF := by
  unfold subDown
  split
  · exact ha
  split
  · exact wf_zero
  · exact fromU128_wf _ _ _

/-- `Mag::mul_up`, `mul_down`. -/
def mul (up : Bool) (a b : Mag) : Mag :=
  if a.m = 0 ∨ b.m = 0 then zero else fromU128 (a.m * b.m) (a.e + b.e) up

lemma val_mul (a b : Mag) : a.val * b.val = ((a.m * b.m : ℕ) : ℝ) * 2 ^ (a.e + b.e) := by
  unfold val; rw [zpow_add₀ two_ne]; push_cast; ring

theorem mul_up (a b : Mag) : a.val * b.val ≤ (mul true a b).val := by
  unfold mul; split
  · rename_i h; rcases h with h | h <;> simp [val, h, zero]
  · rw [val_mul]; exact fromU128_up _ _

theorem mul_down (a b : Mag) : (mul false a b).val ≤ a.val * b.val := by
  unfold mul; split
  · rw [val_zero]; exact mul_nonneg a.val_nonneg b.val_nonneg
  · rw [val_mul]; exact fromU128_down _ _

theorem mul_wf (up : Bool) (a b : Mag) : (mul up a b).WF := by
  unfold mul; split
  · exact wf_zero
  · exact fromU128_wf _ _ _

/-- `Mag::div_up`, for `b ≠ 0`. -/
def divUp (a b : Mag) : Mag :=
  if a.m = 0 then zero
  else fromU128 (a.m * 2 ^ 64 / b.m + if a.m * 2 ^ 64 % b.m ≠ 0 then 1 else 0) (a.e - 64 - b.e) true

lemma val_pos {b : Mag} (hb : b.m ≠ 0) : 0 < b.val := by
  have : (0 : ℝ) < b.m := by exact_mod_cast Nat.pos_of_ne_zero hb
  unfold val; positivity

theorem div_up {a b : Mag} (hb : b.m ≠ 0) : a.val / b.val ≤ (divUp a b).val := by
  unfold divUp; split
  · rename_i h; simp [val, h, zero]
  refine le_trans ?_ (fromU128_up _ _)
  rw [div_le_iff₀ (val_pos hb)]
  have hbp := Nat.pos_of_ne_zero hb
  have h1 : a.m * 2 ^ 64 ≤ (a.m * 2 ^ 64 / b.m + if a.m * 2 ^ 64 % b.m ≠ 0 then 1 else 0) * b.m := by
    have hd := Nat.div_add_mod (a.m * 2 ^ 64) b.m
    have hm := Nat.mod_lt (a.m * 2 ^ 64) hbp
    generalize a.m * 2 ^ 64 = p at *
    split
    · rw [Nat.add_mul, mul_comm (p / b.m)]; omega
    · rename_i h2; push Not at h2; rw [Nat.add_zero, mul_comm]; omega
  generalize (a.m * 2 ^ 64 / b.m + if a.m * 2 ^ 64 % b.m ≠ 0 then 1 else 0) = q at h1
  have h2 : ((a.m : ℝ)) * 2 ^ (64 : ℤ) ≤ q * b.m := by exact_mod_cast h1
  have h3 : a.val = (a.m : ℝ) * 2 ^ (64 : ℤ) * 2 ^ (a.e - 64) := by
    unfold val; rw [mul_assoc, ← zpow_add₀ two_ne]; congr 2; ring
  have h4 : (q : ℝ) * 2 ^ (a.e - 64 - b.e) * b.val = q * b.m * 2 ^ (a.e - 64) := by
    unfold val
    rw [show a.e - 64 = (a.e - 64 - b.e) + b.e by ring, zpow_add₀ two_ne]; ring_nf
  rw [h3, h4]
  exact mul_le_mul_of_nonneg_right h2 (by positivity)

theorem divUp_wf (a b : Mag) : (divUp a b).WF := by
  unfold divUp; split
  · exact wf_zero
  · exact fromU128_wf _ _ _

/-- `Mag::mul_2exp`. -/
def mul2 (a : Mag) (k : ℤ) : Mag := if a.m = 0 then a else ⟨a.m, a.e + k⟩

lemma val_mul2 (a : Mag) (k : ℤ) : (mul2 a k).val = a.val * 2 ^ k := by
  unfold mul2; split
  · rename_i h; simp [val, h]
  · unfold val; dsimp only; rw [zpow_add₀ two_ne]; ring

lemma mul2_wf {a : Mag} (h : a.WF) (k : ℤ) : (mul2 a k).WF := by
  unfold mul2; split
  · exact h
  · exact h

/-- Dropping low bits only lowers the value. -/
lemma cut' {m s : ℕ} {e : ℤ} : ((m / 2 ^ s : ℕ) : ℝ) * 2 ^ (e + s) ≤ m * 2 ^ e := by
  rw [zpow_shift, ← mul_assoc]
  have : ((m / 2 ^ s : ℕ) : ℝ) * 2 ^ s ≤ m := by exact_mod_cast Nat.div_mul_le_self m (2 ^ s)
  exact mul_le_mul_of_nonneg_right this (by positivity)

/-! The square root goes through the processor: `t < 2^54` is exact as a float, its root is a nearest float,
and one step down or up passes the true root (`Interval.lean`). -/

section sqrt

open GRKitChecks.Interval GRKitChecks.Interval.Fl

/-- The significand and exponent that `sqrt_down` reads out of a float's bits. -/
def bitsMant (s : Fl) : ℕ := s.n % 2 ^ 52 + 2 ^ 52
@[inherit_doc bitsMant] def bitsExp (s : Fl) : ℤ := (s.n / 2 ^ 52 : ℕ) - 1075

lemma bits_val {s : Fl} (h0 : s.neg = false) (h : 2 ^ 52 ≤ s.n) :
    s.r = (bitsMant s : ℝ) * 2 ^ bitsExp s := by
  have h1 : 1 ≤ s.n / 2 ^ 52 := by omega
  have hu : units s.n = bitsMant s * 2 ^ (s.n / 2 ^ 52 - 1) := by
    unfold units bitsMant; rw [ite_eq_right (by omega), Nat.add_comm (2 ^ 52)]
  have h2 : (2 : ℝ) ^ (s.n / 2 ^ 52 - 1) * ulp0 = 2 ^ bitsExp s := by
    have : ulp0 = (2 : ℝ) ^ (-(tinyExp : ℤ)) := by unfold ulp0; rw [zpow_neg, zpow_natCast]
    rw [this, ← zpow_natCast, ← zpow_add₀ two_ne]
    unfold bitsExp tinyExp; congr 1; omega
  unfold r; rw [h0, hu]
  simp only [Bool.false_eq_true, ite_false]
  rw [Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat, mul_assoc, h2]; ring

/-- `t`, `e` after `t = m >> 11` (rounded up for `sqrt_up`) and the step that makes `e` even. -/
def sqrtArg (up : Bool) (a : Mag) : ℕ × ℤ :=
  let t := a.m / 2 ^ 11 + if up = true ∧ a.m % 2 ^ 11 ≠ 0 then 1 else 0
  if (a.e + 11) % 2 = 0 then (t, a.e + 11) else (2 * t, a.e + 10)

/-- `sqrt_down`, `sqrt_up`, given the float `T` that holds `t`. -/
def sqrt (A : Arith) (up : Bool) (a : Mag) (T : Fl) : Mag :=
  if a.m = 0 then zero
  else
    let s := if up then Fl.up (A.sqrt T) else Fl.down (A.sqrt T)
    fromU128 (bitsMant s) (bitsExp s + (sqrtArg up a).2 / 2) up

lemma sqrtArg_even (up : Bool) (a : Mag) : (sqrtArg up a).2 % 2 = 0 := by
  unfold sqrtArg; dsimp only; split <;> dsimp only <;> omega

lemma sqrtArg_val (up : Bool) (a : Mag) : ((sqrtArg up a).1 : ℝ) * 2 ^ (sqrtArg up a).2 =
    ((a.m / 2 ^ 11 + if up = true ∧ a.m % 2 ^ 11 ≠ 0 then 1 else 0 : ℕ) : ℝ) * 2 ^ (a.e + 11) := by
  unfold sqrtArg; dsimp only; split
  · rfl
  · dsimp only
    rw [show a.e + 11 = a.e + 10 + 1 by ring, zpow_add_one₀ two_ne, Nat.cast_mul]; push_cast; ring

lemma sqrt_scale {t : ℕ} {e : ℤ} (he : e % 2 = 0) : √((t : ℝ) * 2 ^ e) = √t * 2 ^ (e / 2) := by
  obtain ⟨k, rfl⟩ : ∃ k, e = 2 * k := ⟨e / 2, by omega⟩
  rw [Int.mul_ediv_cancel_left _ (by norm_num), Real.sqrt_mul (Nat.cast_nonneg _),
    show (2 : ℝ) ^ (2 * k) = (2 ^ k) ^ 2 by rw [← zpow_natCast, ← zpow_mul]; congr 1; push_cast; ring,
    Real.sqrt_sq (by positivity)]

/-- The root of a float that is at least 1 is a normal float, and stays one a step either way. -/
lemma root_normal (A : Arith) {T : Fl} (hT : T.fin) (h1 : 1 ≤ T.r) (h2 : T.r ≤ 2 ^ 54) :
    let s := A.sqrt T
    s.fin ∧ 1023 * 2 ^ 52 ≤ s.key ∧ s.key < 2046 * 2 ^ 52 := by
  have hk : 0 ≤ T.key := by have := (r_pos_iff hT).1 (by linarith); omega
  have hr := A.sqrt_fin hT hk
  obtain ⟨g1, g2⟩ := GRKitChecks.Quadrature.natFl_spec (n := 1) (by norm_num) (by norm_num)
  obtain ⟨g3, g4⟩ := GRKitChecks.Quadrature.natFl_spec (n := 2 ^ 28) (by norm_num) (by norm_num)
  replace g4 : (GRKitChecks.Quadrature.natFl (2 ^ 28)).r = 2 ^ 28 := by rw [g4]; norm_num
  have k1 : (GRKitChecks.Quadrature.natFl 1).key = 1023 * 2 ^ 52 := by decide
  have k2 : (GRKitChecks.Quadrature.natFl (2 ^ 28)).key < 2046 * 2 ^ 52 := by decide
  have hs1 : 1 ≤ √T.r := by rw [← Real.sqrt_one]; exact Real.sqrt_le_sqrt h1
  have hs2 : √T.r ≤ 2 ^ 28 := by
    rw [Real.sqrt_le_left (by positivity)]; refine h2.trans ?_; norm_num
  have hbig : (2 : ℝ) ^ 28 ≤ (⟨false, INF - 1⟩ : Fl).r := by
    have hI := INF_pos
    have hf : (⟨false, INF - 1⟩ : Fl).fin := by simp only [fin]; omega
    have h3 : (GRKitChecks.Quadrature.natFl (2 ^ 28)).r ≤ (⟨false, INF - 1⟩ : Fl).r := by
      rw [← EReal.coe_le_coe_iff, ← val_of_fin g3, ← val_of_fin hf,
        val_le_iff (not_nan_of_fin g3) (not_nan_of_fin hf)]
      have := (fin_iff_key.1 g3).1
      simp only [key, Bool.false_eq_true, ite_false] at this ⊢; omega
    rw [g4] at h3; exact h3
  have hf : (A.sqrt T).fin := by
    rcases fin_or hr.1 with h | h | h
    · exact h
    · have h5 := hr.2.2.1 h
      -- a root this small cannot overflow
      have h6 : (⟨false, INF - 1⟩ : Fl).r ≤ 2 ^ 28 := h5.trans hs2
      have hI : 2046 * 2 ^ 52 ≤ INF - 1 := by norm_num [INF]
      have hff : (⟨false, INF - 1⟩ : Fl).fin := by have := INF_pos; simp only [fin]; omega
      have h7 : (⟨false, INF - 1⟩ : Fl).r ≤ (GRKitChecks.Quadrature.natFl (2 ^ 28)).r := by
        rw [g4]; exact h6
      rw [← EReal.coe_le_coe_iff, ← val_of_fin g3, ← val_of_fin hff,
        val_le_iff (not_nan_of_fin hff) (not_nan_of_fin g3)] at h7
      simp only [key, Bool.false_eq_true, ite_false] at h7 k2; omega
    · have h5 := hr.2.2.2 h
      have : (0 : ℝ) < 2 ^ 28 := by positivity
      linarith
  have b1 := GRKitChecks.Quadrature.rounds_ge hr hf g1 (by rw [g2]; simpa using hs1)
  have b2 := GRKitChecks.Quadrature.rounds_le hr hf g3 (by rw [g4]; exact hs2)
  rw [← EReal.coe_le_coe_iff, ← val_of_fin g1, ← val_of_fin hf,
    val_le_iff (not_nan_of_fin g1) (not_nan_of_fin hf)] at b1
  rw [← EReal.coe_le_coe_iff, ← val_of_fin g3, ← val_of_fin hf,
    val_le_iff (not_nan_of_fin hf) (not_nan_of_fin g3)] at b2
  exact ⟨hf, k1 ▸ b1, b2.trans_lt k2⟩

/-- `s.key` positive gives the bit pattern. -/
lemma n_of_key {s : Fl} (h : 0 < s.key) : s.neg = false ∧ (s.n : ℤ) = s.key := by
  have h0 := neg_of_key_pos h
  exact ⟨h0, by simp [key, h0]⟩

lemma sqrtArg_range {up : Bool} {a : Mag} (ha : a.WF) (h : a.m ≠ 0) :
    1 ≤ (sqrtArg up a).1 ∧ (sqrtArg up a).1 ≤ 2 ^ 54 := by
  have h1 := ha.resolve_left h
  unfold sqrtArg; dsimp only
  split <;> dsimp only <;> split <;> omega

/-- One step from the root is still a normal float. -/
lemma root_step (A : Arith) {T : Fl} (hT : T.fin) (h1 : 1 ≤ T.r) (h2 : T.r ≤ 2 ^ 54) :
    ((Fl.down (A.sqrt T)).fin ∧ (Fl.down (A.sqrt T)).neg = false ∧ 2 ^ 52 ≤ (Fl.down (A.sqrt T)).n) ∧
      (Fl.up (A.sqrt T)).fin ∧ (Fl.up (A.sqrt T)).neg = false ∧ 2 ^ 52 ≤ (Fl.up (A.sqrt T)).n := by
  obtain ⟨g1, g2, g3⟩ := root_normal A hT h1 h2
  have hn := not_nan_of_fin g1
  have hI : (INF : ℤ) = 2047 * 2 ^ 52 := by norm_num [INF]
  have hdk : (Fl.down (A.sqrt T)).key = (A.sqrt T).key - 1 := by
    unfold Fl.down
    rw [key_opp, key_up (by rwa [nan_opp]) (by rw [key_opp]; omega), key_opp]; ring
  have huk : (Fl.up (A.sqrt T)).key = (A.sqrt T).key + 1 := key_up hn (by omega)
  obtain ⟨n1, n2⟩ := n_of_key (s := Fl.down (A.sqrt T)) (by omega)
  obtain ⟨n3, n4⟩ := n_of_key (s := Fl.up (A.sqrt T)) (by omega)
  exact ⟨⟨by rw [fin_iff_key]; omega, n1, by omega⟩, by rw [fin_iff_key]; omega, n3, by omega⟩

theorem sqrt_down (A : Arith) {a : Mag} (ha : a.WF) {T : Fl} (hT : T.fin)
    (hTr : T.r = (sqrtArg false a).1) : (sqrt A false a T).val ≤ √a.val := by
  unfold sqrt; split
  · simp
  rename_i h
  obtain ⟨t1, t2⟩ := sqrtArg_range (up := false) ha h
  have hr1 : 1 ≤ T.r := by rw [hTr]; exact_mod_cast t1
  have hr2 : T.r ≤ 2 ^ 54 := by rw [hTr]; exact_mod_cast t2
  obtain ⟨⟨hdf, n1, n2⟩, -⟩ := root_step A hT hr1 hr2
  have hk : 0 ≤ T.key := by have := (r_pos_iff hT).1 (by linarith); omega
  have hd := down_le_of_rounds (A.sqrt_fin hT hk)
  simp only [Bool.false_eq_true, ite_false]
  refine (fromU128_down _ _).trans ?_
  rw [zpow_add₀ two_ne, ← mul_assoc, ← bits_val n1 n2]
  rw [val_of_fin hdf, EReal.coe_le_coe_iff, hTr] at hd
  calc (Fl.down (A.sqrt T)).r * 2 ^ ((sqrtArg false a).2 / 2)
      ≤ √((sqrtArg false a).1 : ℝ) * 2 ^ ((sqrtArg false a).2 / 2) := by gcongr
    _ = √(((sqrtArg false a).1 : ℝ) * 2 ^ (sqrtArg false a).2) :=
        (sqrt_scale (sqrtArg_even false a)).symm
    _ ≤ √a.val := by
        apply Real.sqrt_le_sqrt
        rw [sqrtArg_val]
        simp only [Bool.false_eq_true, false_and, ite_false, Nat.add_zero]
        have := cut' (m := a.m) (s := 11) (e := a.e); exact this

theorem sqrt_up (A : Arith) {a : Mag} (ha : a.WF) {T : Fl} (hT : T.fin)
    (hTr : T.r = (sqrtArg true a).1) : √a.val ≤ (sqrt A true a T).val := by
  unfold sqrt; split
  · rename_i h; simp [val, h, zero]
  rename_i h
  obtain ⟨t1, t2⟩ := sqrtArg_range (up := true) ha h
  have hr1 : 1 ≤ T.r := by rw [hTr]; exact_mod_cast t1
  have hr2 : T.r ≤ 2 ^ 54 := by rw [hTr]; exact_mod_cast t2
  obtain ⟨-, hdf, n1, n2⟩ := root_step A hT hr1 hr2
  have hk : 0 ≤ T.key := by have := (r_pos_iff hT).1 (by linarith); omega
  have hd := le_up_of_rounds (A.sqrt_fin hT hk)
  simp only [ite_true]
  refine le_trans ?_ (fromU128_up _ _)
  rw [zpow_add₀ two_ne, ← mul_assoc, ← bits_val n1 n2]
  rw [val_of_fin hdf, EReal.coe_le_coe_iff, hTr] at hd
  calc √a.val ≤ √(((sqrtArg true a).1 : ℝ) * 2 ^ (sqrtArg true a).2) := by
        apply Real.sqrt_le_sqrt
        rw [sqrtArg_val]
        have hdm := Nat.div_add_mod a.m (2 ^ 11)
        have hmm := Nat.mod_lt a.m (show 0 < 2 ^ 11 by norm_num)
        have h1 : a.m ≤ (a.m / 2 ^ 11 + if true = true ∧ a.m % 2 ^ 11 ≠ 0 then 1 else 0) * 2 ^ 11 := by
          simp only [true_and]; split <;> omega
        generalize (a.m / 2 ^ 11 + if true = true ∧ a.m % 2 ^ 11 ≠ 0 then 1 else 0) = q at h1 ⊢
        have h2 : (a.m : ℝ) ≤ q * (2 ^ 11 : ℕ) := by exact_mod_cast h1
        have h3 : (2 : ℝ) ^ (a.e + 11) = ((2 ^ 11 : ℕ) : ℝ) * 2 ^ a.e := by
          have := zpow_split 11 (a.e + 11); rwa [Nat.cast_ofNat, add_sub_cancel_right] at this
        rw [h3, ← mul_assoc]
        exact mul_le_mul_of_nonneg_right h2 (by positivity)
    _ = √((sqrtArg true a).1 : ℝ) * 2 ^ ((sqrtArg true a).2 / 2) := sqrt_scale (sqrtArg_even true a)
    _ ≤ (Fl.up (A.sqrt T)).r * 2 ^ ((sqrtArg true a).2 / 2) := by gcongr

lemma bitsMant_ne (s : Fl) : bitsMant s ≠ 0 := by
  unfold bitsMant
  have : 0 < 2 ^ 52 := by norm_num
  omega

theorem sqrt_ne (A : Arith) {up : Bool} {a : Mag} (T : Fl) (h : a.m ≠ 0) : (sqrt A up a T).m ≠ 0 := by
  obtain ⟨s, e, hs⟩ : ∃ (s : Fl) (e : ℤ), sqrt A up a T = fromU128 (bitsMant s) e up :=
    ⟨_, _, ite_eq_right h⟩
  rw [hs]; exact fromU128_ne (bitsMant_ne s)

theorem sqrt_wf (A : Arith) (up : Bool) (a : Mag) (T : Fl) : (sqrt A up a T).WF := by
  unfold sqrt; split
  · exact wf_zero
  · exact fromU128_wf _ _ _

/-- The conversion `t as f64` is exact: a float with that value exists. -/
theorem exists_sqrtArg (up : Bool) {a : Mag} (ha : a.WF) (h : a.m ≠ 0) :
    ∃ T : Fl, T.fin ∧ T.r = (sqrtArg up a).1 := by
  have dyadic : ∀ n j : ℕ, 0 < n → n < 2 ^ 53 → j ≤ 2 → ∃ T : Fl, T.fin ∧ T.r = (n * 2 ^ j : ℕ) := by
    intro n j h0 h1 hj
    have hl : Nat.log2 n < 53 := (Nat.log2_lt h0.ne').2 h1
    obtain ⟨g1, g2⟩ := GRKitChecks.Quadrature.natFl_spec h0 h1
    have hf : n * 2 ^ (52 - Nat.log2 n) - 2 ^ 52 < 2 ^ 52 := by
      have h2 : n < 2 ^ (Nat.log2 n + 1) := Nat.lt_log2_self
      have : n * 2 ^ (52 - Nat.log2 n) < 2 ^ 53 := by
        calc n * 2 ^ (52 - Nat.log2 n) < 2 ^ (Nat.log2 n + 1) * 2 ^ (52 - Nat.log2 n) :=
              Nat.mul_lt_mul_of_pos_right h2 (by positivity)
          _ = 2 ^ 53 := by rw [← pow_add]; congr 1; omega
      omega
    refine ⟨⟨false, (1022 + Nat.log2 n + j + 1) * 2 ^ 52 + (n * 2 ^ (52 - Nat.log2 n) - 2 ^ 52)⟩, ?_, ?_⟩
    · have : INF = 2047 * 2 ^ 52 := by norm_num [INF]
      simp only [fin]; omega
    · unfold GRKitChecks.Quadrature.natFl at g2
      rw [GRKitChecks.Interval.Ivl.r_normal hf] at g2 ⊢
      rw [pow_add _ _ j, Nat.cast_mul, ← g2]; push_cast; ring
  have h1 := ha.resolve_left h
  have ht : ∃ n j : ℕ, 0 < n ∧ n < 2 ^ 53 ∧ j ≤ 2 ∧ (sqrtArg up a).1 = n * 2 ^ j := by
    unfold sqrtArg; dsimp only
    generalize hq : a.m / 2 ^ 11 + (if up = true ∧ a.m % 2 ^ 11 ≠ 0 then 1 else 0) = q
    have hq1 : 0 < q ∧ q ≤ 2 ^ 53 := by
      rw [← hq]; split <;> omega
    rcases hq1.2.lt_or_eq with h2 | h2
    · split
      · exact ⟨q, 0, hq1.1, h2, by omega, by simp⟩
      · exact ⟨q, 1, hq1.1, h2, by omega, by simp [mul_comm]⟩
    · split
      · exact ⟨2 ^ 52, 1, by norm_num, by norm_num, by omega, by rw [h2]; norm_num⟩
      · exact ⟨2 ^ 52, 2, by norm_num, by norm_num, by omega, by simp only [h2]; norm_num⟩
  obtain ⟨n, j, g1, g2, g3, g4⟩ := ht
  rw [g4]; exact dyadic n j g1 g2 g3

end sqrt

end Mag

/-! ### `Ball` -/

open Mag

/-- `Ball<W>` with a `P`-bit midpoint `±m 2^e` and radius `r`; `nan` is the "don't know" value. -/
structure Ball where
  /-- sign of the midpoint -/
  neg : Bool
  /-- significand: 0, or exactly `P` bits -/
  m : ℕ
  /-- exponent -/
  e : ℤ
  /-- radius -/
  r : Mag
  /-- not a number -/
  nan : Bool

namespace Ball

variable {P : ℕ}

/-- `±1`. -/
def sgn (b : Bool) : ℤ := if b then -1 else 1

lemma sgn_abs (b : Bool) : |((sgn b : ℤ) : ℝ)| = 1 := by cases b <;> simp [sgn]

/-- `|mid|`. -/
noncomputable def mabs (b : Ball) : ℝ := b.m * (2 : ℝ) ^ b.e

/-- The midpoint. -/
noncomputable def mid (b : Ball) : ℝ := sgn b.neg * b.mabs

lemma mabs_nonneg (b : Ball) : 0 ≤ b.mabs := by unfold mabs; positivity

lemma abs_mid (b : Ball) : |b.mid| = b.mabs := by
  unfold mid; rw [abs_mul, sgn_abs, one_mul, abs_of_nonneg b.mabs_nonneg]

/-- `x` is in the ball. NaN claims nothing, so it holds everything. -/
def Mem (b : Ball) (x : ℝ) : Prop := b.nan = true ∨ |x - b.mid| ≤ b.r.val

instance : Membership ℝ Ball := ⟨Mem⟩

lemma mem_def {b : Ball} {x : ℝ} : x ∈ b ↔ b.nan = true ∨ |x - b.mid| ≤ b.r.val := Iff.rfl

/-- What the constructors maintain: 0 or exactly `P` bits, and a normalised radius. -/
def WF (P : ℕ) (b : Ball) : Prop := (b.m = 0 ∨ Nat.size b.m = P) ∧ b.r.WF

/-- `Ball::nan`. -/
def nanB : Ball := ⟨false, 0, 0, Mag.zero, true⟩

lemma mem_nan (x : ℝ) : x ∈ nanB := Or.inl rfl

lemma wf_nan : WF P nanB := ⟨Or.inl rfl, wf_zero⟩

/-- `Ball::norm`: cut to `P` bits and charge the cut to the radius. -/
def norm (P : ℕ) (neg : Bool) (m : ℕ) (e : ℤ) (r : Mag) : Ball :=
  if m = 0 then ⟨false, 0, 0, r, false⟩
  else if P < Nat.size m then
    let s := Nat.size m - P
    ⟨neg, m / 2 ^ s, e + s, if m % 2 ^ s ≠ 0 then addUp r (pow2 (e + s)) else r, false⟩
  else ⟨neg, m * 2 ^ (P - Nat.size m), e - (P - Nat.size m : ℕ), r, false⟩

/-- Cutting `s` low bits loses less than one unit of what is left. -/
lemma cut {m s : ℕ} (e : ℤ) : 0 ≤ (m : ℝ) * 2 ^ e - (m / 2 ^ s : ℕ) * 2 ^ (e + s) ∧
    (m : ℝ) * 2 ^ e - (m / 2 ^ s : ℕ) * 2 ^ (e + s) ≤ if m % 2 ^ s ≠ 0 then 2 ^ (e + s) else 0 := by
  have hd := Nat.div_add_mod m (2 ^ s)
  have hm := Nat.mod_lt m (show 0 < 2 ^ s by positivity)
  have h1 : (m : ℝ) * 2 ^ e - (m / 2 ^ s : ℕ) * 2 ^ (e + s) = (m % 2 ^ s : ℕ) * 2 ^ e := by
    rw [zpow_shift]
    have : (m : ℝ) = 2 ^ s * (m / 2 ^ s : ℕ) + (m % 2 ^ s : ℕ) := by exact_mod_cast hd.symm
    generalize ((m / 2 ^ s : ℕ) : ℝ) = q at *
    generalize ((m % 2 ^ s : ℕ) : ℝ) = t at *
    rw [this]; ring
  rw [h1]
  refine ⟨by positivity, ?_⟩
  split
  · rw [zpow_shift]
    have : ((m % 2 ^ s : ℕ) : ℝ) ≤ 2 ^ s := by exact_mod_cast hm.le
    exact mul_le_mul_of_nonneg_right this (by positivity)
  · rename_i h; push Not at h; rw [h]; simp

lemma norm_wf {neg : Bool} {m : ℕ} {e : ℤ} {r : Mag} (hr : r.WF) : WF P (norm P neg m e r) := by
  unfold norm
  split
  · exact ⟨Or.inl rfl, hr⟩
  rename_i hm
  have hp : 0 < Nat.size m := Nat.size_pos.2 (Nat.pos_of_ne_zero hm)
  obtain ⟨h1, h2⟩ := size_bounds hm
  split
  · rename_i h
    refine ⟨?_, ?_⟩
    · dsimp only
      rcases Nat.eq_zero_or_pos P with rfl | hP
      · left; rw [Nat.sub_zero]; exact Nat.div_eq_of_lt h2
      · right
        have hs : 0 < 2 ^ (Nat.size m - P) := by positivity
        apply le_antisymm
        · rw [Nat.size_le, Nat.div_lt_iff_lt_mul hs, ← pow_add, show P + (Nat.size m - P) = Nat.size m by omega]
          exact h2
        · have : P - 1 < Nat.size (m / 2 ^ (Nat.size m - P)) := by
            rw [Nat.lt_size, Nat.le_div_iff_mul_le hs, ← pow_add,
              show P - 1 + (Nat.size m - P) = Nat.size m - 1 by omega]
            exact h1
          omega
    · dsimp only; split
      · exact addUp_wf hr (wf_pow2 _)
      · exact hr
  · rename_i h
    refine ⟨Or.inr ?_, hr⟩
    dsimp only
    apply le_antisymm
    · rw [Nat.size_le]
      calc m * 2 ^ (P - Nat.size m) < 2 ^ Nat.size m * 2 ^ (P - Nat.size m) :=
            Nat.mul_lt_mul_of_pos_right h2 (by positivity)
        _ = 2 ^ P := by rw [← pow_add]; congr 1; omega
    · have : P - 1 < Nat.size (m * 2 ^ (P - Nat.size m)) := by
        rw [Nat.lt_size]
        calc 2 ^ (P - 1) = 2 ^ (Nat.size m - 1) * 2 ^ (P - Nat.size m) := by
              rw [← pow_add]; congr 1; omega
          _ ≤ _ := Nat.mul_le_mul_right _ h1
      omega

/-- **Normalising keeps the value.** `z` is what `±m 2^e` approximates to within `r`. -/
theorem mem_norm {neg : Bool} {m : ℕ} {e : ℤ} {r : Mag} (hr : r.WF) {z : ℝ}
    (hz : |z - sgn neg * ((m : ℝ) * 2 ^ e)| ≤ r.val) : z ∈ norm P neg m e r := by
  unfold norm
  split
  · rename_i h; subst h; right; simpa [mid, mabs] using hz
  split
  · right
    dsimp only
    generalize Nat.size m - P = s
    obtain ⟨c1, c2⟩ := cut (m := m) (s := s) e
    have hsplit : z - sgn neg * (((m / 2 ^ s : ℕ) : ℝ) * 2 ^ (e + s)) = (z - sgn neg * ((m : ℝ) * 2 ^ e)) +
        sgn neg * ((m : ℝ) * 2 ^ e - (m / 2 ^ s : ℕ) * 2 ^ (e + s)) := by ring
    unfold mid mabs; dsimp only
    rw [hsplit]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, sgn_abs, one_mul, abs_of_nonneg c1]
    split
    · rename_i h
      rw [ite_eq_left h] at c2
      refine le_trans ?_ (add_up hr (wf_pow2 _))
      rw [val_pow2]; linarith
    · rename_i h
      rw [ite_eq_right h] at c2; linarith
  · right
    have : ((m * 2 ^ (P - Nat.size m) : ℕ) : ℝ) * 2 ^ (e - (P - Nat.size m : ℕ)) = m * 2 ^ e := by
      rw [zpow_split (P - Nat.size m) e, Nat.cast_mul, mul_assoc]
    unfold mid mabs; dsimp only
    rw [this]; exact hz

/-- `from_dyadic_exact`. -/
def ofInt (P : ℕ) (m : ℤ) (e : ℤ) : Ball := norm P (decide (m < 0)) m.natAbs e Mag.zero

theorem mem_ofInt (m e : ℤ) : (m : ℝ) * 2 ^ e ∈ ofInt P m e := by
  refine mem_norm wf_zero ?_
  have : (sgn (decide (m < 0)) : ℝ) * ((m.natAbs : ℝ) * 2 ^ e) = m * 2 ^ e := by
    rw [← mul_assoc]; congr 1
    have h1 : ((m.natAbs : ℕ) : ℝ) = |(m : ℝ)| := by rw [Nat.cast_natAbs, Int.cast_abs]
    rw [h1]
    by_cases h : m < 0
    · have h' : (m : ℝ) < 0 := by exact_mod_cast h
      simp [sgn, h, abs_of_neg h']
    · have h' : (0 : ℝ) ≤ m := by exact_mod_cast not_lt.1 h
      simp [sgn, h, abs_of_nonneg h']
  rw [this]; simp

/-! ### Bounds on the midpoint -/

/-- `mid_mag_up`, for `P ≥ 64`. -/
def magUp (P : ℕ) (b : Ball) : Mag :=
  if b.m = 0 then Mag.zero
  else fromU128 (b.m / 2 ^ (P - 64) + if b.m % 2 ^ (P - 64) ≠ 0 then 1 else 0) (b.e + (P - 64 : ℕ)) true

/-- `mid_mag_down`. -/
def magDown (P : ℕ) (b : Ball) : Mag :=
  if b.m = 0 then Mag.zero else fromU128 (b.m / 2 ^ (P - 64)) (b.e + (P - 64 : ℕ)) false

lemma mabs_le_magUp (b : Ball) : b.mabs ≤ (magUp P b).val := by
  unfold magUp; split
  · rename_i h; simp [mabs, h]
  refine le_trans ?_ (fromU128_up _ _)
  have := (cut (m := b.m) (s := P - 64) b.e).2
  unfold mabs
  push_cast at this ⊢
  split at this <;> rename_i h
  · rw [ite_eq_left h]; linarith
  · rw [ite_eq_right h]; linarith

lemma magDown_le_mabs (b : Ball) : (magDown P b).val ≤ b.mabs := by
  unfold magDown; split
  · rename_i h; simp [mabs, h]
  refine (fromU128_down _ _).trans ?_
  have := (cut (m := b.m) (s := P - 64) b.e).1
  unfold mabs; linarith

lemma magUp_wf (b : Ball) : (magUp P b).WF := by
  unfold magUp; split
  · exact wf_zero
  · exact fromU128_wf _ _ _

lemma magDown_wf (b : Ball) : (magDown P b).WF := by
  unfold magDown; split
  · exact wf_zero
  · exact fromU128_wf _ _ _

/-- `lower_abs`. -/
def lowerAbs (P : ℕ) (b : Ball) : Mag := subDown (magDown P b) b.r

lemma mag_zero_iff (a : Mag) : a.m = 0 ↔ a.val = 0 := by
  constructor
  · intro h; simp [val, h]
  · intro h; by_contra hc; exact (val_pos hc).ne' h

/-- **`lower_abs` is below `|x|` everywhere in the ball.** -/
theorem lowerAbs_le {b : Ball} (hb : WF P b) (hn : b.nan = false) {x : ℝ} (hx : x ∈ b) :
    (lowerAbs P b).val ≤ |x| := by
  have hx : |x - b.mid| ≤ b.r.val := (mem_def.1 hx).resolve_left (by simp [hn])
  refine (sub_down hb.2).trans (max_le ?_ (abs_nonneg x))
  have h1 := magDown_le_mabs (P := P) b
  have h2 : |b.mid| - |x| ≤ |x - b.mid| := by rw [abs_sub_comm]; exact abs_sub_abs_le_abs_sub _ _
  rw [abs_mid] at h2; linarith

/-- If the lower bound is not zero, the ball keeps the midpoint's sign. -/
lemma sign_of_lower {b : Ball} (hb : WF P b) (hn : b.nan = false) (h0 : (lowerAbs P b).m ≠ 0) {x : ℝ}
    (hx : x ∈ b) : 0 < sgn b.neg * x ∧ b.r.val < b.mabs := by
  have hx' : |x - b.mid| ≤ b.r.val := (mem_def.1 hx).resolve_left (by simp [hn])
  have hp := val_pos h0
  have hlt : b.r.val < b.mabs := by
    have := sub_down (a := magDown P b) hb.2
    have h1 := magDown_le_mabs (P := P) b
    rcases le_max_iff.1 (hp.le.trans this) with h | _
    · by_contra hc
      push Not at hc
      have h2 : max ((magDown P b).val - b.r.val) 0 = 0 := max_eq_right (by linarith)
      have h3 : (lowerAbs P b).val ≤ 0 := this.trans h2.le
      linarith
    · by_contra hc
      push Not at hc
      have h2 : max ((magDown P b).val - b.r.val) 0 = 0 := max_eq_right (by linarith)
      have h3 : (lowerAbs P b).val ≤ 0 := this.trans h2.le
      linarith
  refine ⟨?_, hlt⟩
  have h2 := abs_le.1 hx'
  unfold mid at h2
  cases hs : b.neg <;> simp only [hs, sgn, ite_true, ite_false, Bool.false_eq_true] at h2 ⊢ <;>
    push_cast at h2 ⊢ <;> linarith [h2.1, h2.2]

/-! ### Arithmetic -/

/-- The aligned sum in `add_signed`, once `x` has the larger exponent. -/
def addCore (P : ℕ) (xn : Bool) (xm : ℕ) (xe : ℤ) (yn : Bool) (ym : ℕ) (ye : ℤ) (r : Mag) : Ball :=
  let d := (xe - ye).toNat
  let k := min d (P - 1)
  let sh := d - k
  let r' := if sh = 0 then r else addUp r (pow2 (xe - k))
  let X := xm * 2 ^ k
  let Y := if sh = 0 then ym else if 2 * P ≤ sh then 0 else ym / 2 ^ sh
  if xn = yn then norm P xn (X + Y) (xe - k) r'
  else if Y ≤ X then norm P xn (X - Y) (xe - k) r'
  else norm P yn (Y - X) (xe - k) r'

/-- `add_signed`. -/
def addSigned (P : ℕ) (a b : Ball) (negate : Bool) : Ball :=
  if a.nan = true ∨ b.nan = true then nanB
  else if b.m = 0 then { a with r := addUp a.r b.r }
  else if a.m = 0 then ⟨b.neg != negate, b.m, b.e, addUp a.r b.r, false⟩
  else if b.e ≤ a.e then addCore P a.neg a.m a.e (b.neg != negate) b.m b.e (addUp a.r b.r)
  else addCore P (b.neg != negate) b.m b.e a.neg a.m a.e (addUp a.r b.r)

/-- `add_b`, `sub_b`. -/
def add (P : ℕ) (a b : Ball) : Ball := addSigned P a b false
@[inherit_doc add] def sub (P : ℕ) (a b : Ball) : Ball := addSigned P a b true

lemma addCore_mem {xn yn : Bool} {xm ym : ℕ} {xe ye : ℤ} {r : Mag} (hr : r.WF) (he : ye ≤ xe)
    (hy : ym < 2 ^ P) {z : ℝ}
    (hz : |z - (sgn xn * ((xm : ℝ) * 2 ^ xe) + sgn yn * ((ym : ℝ) * 2 ^ ye))| ≤ r.val) :
    z ∈ addCore P xn xm xe yn ym ye r := by
  unfold addCore
  dsimp only
  obtain ⟨d, hd⟩ : ∃ d : ℕ, xe - ye = d := ⟨(xe - ye).toNat, by omega⟩
  rw [hd, Int.toNat_natCast]
  set k := min d (P - 1)
  have hkd : k ≤ d := min_le_left _ _
  obtain ⟨sh, hsh⟩ : ∃ sh, d - k = sh := ⟨_, rfl⟩
  rw [hsh]
  have hbase : xe - k = ye + sh := by omega
  have hX : ((xm * 2 ^ k : ℕ) : ℝ) * 2 ^ (xe - k) = xm * 2 ^ xe := by
    rw [zpow_split k xe, Nat.cast_mul, mul_assoc]
  -- the aligned smaller operand is right to within one unit, charged to the radius
  have hY : ∀ Y r', Y = (if sh = 0 then ym else if 2 * P ≤ sh then 0 else ym / 2 ^ sh) →
      r' = (if sh = 0 then r else addUp r (pow2 (xe - k))) → r'.WF ∧
      |z - (sgn xn * (((xm * 2 ^ k : ℕ) : ℝ) * 2 ^ (xe - k)) + sgn yn * ((Y : ℝ) * 2 ^ (xe - k)))| ≤
        r'.val := by
    intro Y r' hY hr'
    rw [hX]
    by_cases h0 : sh = 0
    · rw [ite_eq_left h0] at hY hr'
      subst hY hr'
      rw [hbase, h0]; simpa [hr] using hz
    · rw [ite_eq_right h0] at hY hr'
      have hYd : Y = ym / 2 ^ sh := by
        rw [hY]; split
        · rename_i h
          symm; apply Nat.div_eq_of_lt
          exact lt_of_lt_of_le hy (Nat.pow_le_pow_right (by norm_num) (by omega))
        · rfl
      refine ⟨hr' ▸ addUp_wf hr (wf_pow2 _), ?_⟩
      obtain ⟨c1, c2⟩ := cut (m := ym) (s := sh) ye
      have c3 : (ym : ℝ) * 2 ^ ye - (ym / 2 ^ sh : ℕ) * 2 ^ (ye + sh) ≤ 2 ^ (ye + sh) := by
        refine c2.trans ?_; split
        · exact le_rfl
        · positivity
      rw [hr', hYd, hbase]
      refine le_trans ?_ (add_up hr (wf_pow2 _))
      rw [val_pow2]
      have : z - (sgn xn * ((xm : ℝ) * 2 ^ xe) + sgn yn * (((ym / 2 ^ sh : ℕ) : ℝ) * 2 ^ (ye + sh))) =
          (z - (sgn xn * ((xm : ℝ) * 2 ^ xe) + sgn yn * ((ym : ℝ) * 2 ^ ye))) +
            sgn yn * ((ym : ℝ) * 2 ^ ye - (ym / 2 ^ sh : ℕ) * 2 ^ (ye + sh)) := by ring
      rw [this]
      refine (abs_add_le _ _).trans ?_
      rw [abs_mul, sgn_abs, one_mul, abs_of_nonneg c1]; linarith
  obtain ⟨hw, hY⟩ := hY _ _ rfl rfl
  generalize (if sh = 0 then ym else if 2 * P ≤ sh then 0 else ym / 2 ^ sh) = Y at hY ⊢
  generalize (if sh = 0 then r else addUp r (pow2 (xe - k))) = r' at hY hw ⊢
  generalize xm * 2 ^ k = X at hY ⊢
  split
  · rename_i h; subst h
    refine mem_norm hw ?_
    rw [Nat.cast_add, add_mul, mul_add]; exact hY
  rename_i h
  have hopp : (sgn yn : ℝ) = -sgn xn := by
    cases xn <;> cases yn <;> simp_all [sgn]
  split
  · rename_i h1
    refine mem_norm hw ?_
    rw [Nat.cast_sub h1, sub_mul]
    rw [hopp] at hY; convert hY using 2; ring
  · rename_i h1
    refine mem_norm hw ?_
    rw [Nat.cast_sub (by omega), sub_mul]
    rw [hopp] at hY ⊢; convert hY using 2; ring

lemma lt_of_wf {b : Ball} (h : WF P b) : b.m < 2 ^ P := by
  rcases h.1 with h | h
  · rw [h]; positivity
  · rw [← h]; exact Nat.lt_size_self _

theorem mem_addSigned {a b : Ball} (ha : WF P a) (hb : WF P b) {x y : ℝ} (hx : x ∈ a) (hy : y ∈ b)
    (negate : Bool) : x + sgn negate * y ∈ addSigned P a b negate := by
  unfold addSigned
  split
  · exact mem_nan _
  rename_i hn
  push Not at hn
  have hx := (mem_def.1 hx).resolve_left hn.1
  have hy := (mem_def.1 hy).resolve_left hn.2
  have hs : (sgn (b.neg != negate) : ℝ) = sgn negate * sgn b.neg := by
    cases b.neg <;> cases negate <;> simp [sgn]
  have hsum : |x + sgn negate * y - (a.mid + sgn negate * b.mid)| ≤ (addUp a.r b.r).val := by
    have : x + sgn negate * y - (a.mid + sgn negate * b.mid) =
        (x - a.mid) + sgn negate * (y - b.mid) := by ring
    rw [this]
    refine (abs_add_le _ _).trans (le_trans ?_ (add_up ha.2 hb.2))
    rw [abs_mul, sgn_abs, one_mul]; linarith
  have hbm : sgn negate * b.mid = sgn (b.neg != negate) * ((b.m : ℝ) * 2 ^ b.e) := by
    rw [hs]; unfold mid mabs; ring
  have hw := addUp_wf ha.2 hb.2
  split
  · rename_i h
    right
    have h0 : b.mid = 0 := by simp [mid, mabs, h]
    rw [h0, mul_zero, add_zero] at hsum; exact hsum
  split
  · rename_i h
    right
    have h0 : a.mid = 0 := by simp [mid, mabs, h]
    rw [h0, zero_add, hbm] at hsum; exact hsum
  rw [hbm] at hsum
  split
  · rename_i h; exact addCore_mem hw h (lt_of_wf hb) hsum
  · rename_i h
    refine addCore_mem hw (by omega) (lt_of_wf ha) ?_
    rw [add_comm (_ * _)]; exact hsum

theorem mem_add {a b : Ball} (ha : WF P a) (hb : WF P b) {x y : ℝ} (hx : x ∈ a) (hy : y ∈ b) :
    x + y ∈ add P a b := by
  have := mem_addSigned ha hb hx hy false; simpa [sgn, add] using this

theorem mem_sub {a b : Ball} (ha : WF P a) (hb : WF P b) {x y : ℝ} (hx : x ∈ a) (hy : y ∈ b) :
    x - y ∈ sub P a b := by
  have := mem_addSigned ha hb hx hy true
  simpa [sgn, sub, sub_eq_add_neg] using this

/-- `mul_b`. -/
def mul (P : ℕ) (a b : Ball) : Ball :=
  if a.nan = true ∨ b.nan = true then nanB
  else
    let r := addUp (addUp (Mag.mul true (magUp P a) b.r) (Mag.mul true (magUp P b) a.r))
      (Mag.mul true a.r b.r)
    if a.m = 0 ∨ b.m = 0 then ⟨false, 0, 0, r, false⟩
    else norm P (a.neg != b.neg) (a.m * b.m) (a.e + b.e) r

theorem mem_mul {a b : Ball} {x y : ℝ} (hx : x ∈ a) (hy : y ∈ b) : x * y ∈ mul P a b := by
  unfold mul
  split
  · exact mem_nan _
  rename_i hn
  push Not at hn
  have hx := (mem_def.1 hx).resolve_left hn.1
  have hy := (mem_def.1 hy).resolve_left hn.2
  have w1 := mul_wf true (magUp P a) b.r
  have w2 := mul_wf true (magUp P b) a.r
  have w3 := mul_wf true a.r b.r
  have w4 := addUp_wf w1 w2
  have key : |x * y - a.mid * b.mid| ≤ (addUp (addUp (Mag.mul true (magUp P a) b.r)
      (Mag.mul true (magUp P b) a.r)) (Mag.mul true a.r b.r)).val := by
    have e1 : x * y - a.mid * b.mid =
        a.mid * (y - b.mid) + b.mid * (x - a.mid) + (x - a.mid) * (y - b.mid) := by ring
    have h1 : |a.mid * (y - b.mid)| ≤ (Mag.mul true (magUp P a) b.r).val := by
      rw [abs_mul, abs_mid]
      exact (mul_le_mul (mabs_le_magUp a) hy (abs_nonneg _) (Mag.val_nonneg _)).trans (mul_up _ _)
    have h2 : |b.mid * (x - a.mid)| ≤ (Mag.mul true (magUp P b) a.r).val := by
      rw [abs_mul, abs_mid]
      exact (mul_le_mul (mabs_le_magUp b) hx (abs_nonneg _) (Mag.val_nonneg _)).trans (mul_up _ _)
    have h3 : |(x - a.mid) * (y - b.mid)| ≤ (Mag.mul true a.r b.r).val := by
      rw [abs_mul]
      exact (mul_le_mul hx hy (abs_nonneg _) (Mag.val_nonneg _)).trans (mul_up _ _)
    rw [e1]
    refine (abs_add_le _ _).trans (le_trans ?_ (add_up w4 w3))
    have := add_up w1 w2
    linarith [abs_add_le (a.mid * (y - b.mid)) (b.mid * (x - a.mid))]
  dsimp only
  split
  · rename_i h
    right
    have h0 : a.mid * b.mid = 0 := by rcases h with h | h <;> simp [mid, mabs, h]
    rw [h0] at key; simpa [mid, mabs] using key
  · refine mem_norm (addUp_wf w4 w3) ?_
    convert key using 3
    have hs : (sgn (a.neg != b.neg) : ℝ) = sgn a.neg * sgn b.neg := by
      cases a.neg <;> cases b.neg <;> simp [sgn]
    rw [hs]; unfold mid mabs; rw [zpow_add₀ two_ne]; push_cast; ring

/-- `div_u64`. -/
def divNat (P : ℕ) (a : Ball) (k : ℕ) : Ball :=
  if a.nan = true ∨ k = 0 then nanB
  else
    let r := divUp a.r (fromU128 k 0 false)
    if a.m = 0 then ⟨false, 0, 0, r, false⟩
    else norm P a.neg (a.m * 2 ^ 64 / k) (a.e - 64)
      (if a.m * 2 ^ 64 % k ≠ 0 then addUp r (pow2 (a.e - 64)) else r)

/-- Dividing whole numbers and rounding down loses less than one unit. -/
lemma quot {n d : ℕ} (hd : 0 < d) (e : ℤ) : 0 ≤ (n : ℝ) / d * 2 ^ e - (n / d : ℕ) * 2 ^ e ∧
    (n : ℝ) / d * 2 ^ e - (n / d : ℕ) * 2 ^ e ≤ if n % d ≠ 0 then 2 ^ e else 0 := by
  have hdr : (0 : ℝ) < d := by exact_mod_cast hd
  have h1 : (n : ℝ) = d * (n / d : ℕ) + (n % d : ℕ) := by exact_mod_cast (Nat.div_add_mod n d).symm
  have h2 : (n : ℝ) / d * 2 ^ e - (n / d : ℕ) * 2 ^ e = (n % d : ℕ) / d * 2 ^ e := by
    generalize ((n / d : ℕ) : ℝ) = q at *
    generalize ((n % d : ℕ) : ℝ) = t at *
    rw [h1]; field_simp; ring
  rw [h2]
  refine ⟨by positivity, ?_⟩
  split
  · have h3 : ((n % d : ℕ) : ℝ) / d ≤ 1 := by
      rw [div_le_one hdr]; exact_mod_cast (Nat.mod_lt n hd).le
    have : (0 : ℝ) < 2 ^ e := by positivity
    nlinarith
  · rename_i h; push Not at h; rw [h]; simp

/-- The common last step of the two divisions: `±(n/d) 2^e`, cut to a whole number and normalised. -/
lemma mem_quot {neg : Bool} {n d : ℕ} (hd : 0 < d) {e : ℤ} {r : Mag} (hr : r.WF) {z : ℝ}
    (hz : |z - sgn neg * ((n : ℝ) / d * 2 ^ e)| ≤ r.val) :
    z ∈ norm P neg (n / d) e (if n % d ≠ 0 then addUp r (pow2 e) else r) := by
  obtain ⟨c1, c2⟩ := quot (n := n) hd e
  have h1 : |z - sgn neg * (((n / d : ℕ) : ℝ) * 2 ^ e)| ≤ r.val + if n % d ≠ 0 then 2 ^ e else 0 := by
    have : z - sgn neg * (((n / d : ℕ) : ℝ) * 2 ^ e) = (z - sgn neg * ((n : ℝ) / d * 2 ^ e)) +
        sgn neg * ((n : ℝ) / d * 2 ^ e - (n / d : ℕ) * 2 ^ e) := by ring
    rw [this]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, sgn_abs, one_mul, abs_of_nonneg c1]; linarith
  split at h1 <;> rename_i h
  · rw [ite_eq_left h]
    refine mem_norm (addUp_wf hr (wf_pow2 _)) (h1.trans ?_)
    have := add_up hr (wf_pow2 e); rwa [val_pow2] at this
  · rw [ite_eq_right h]; rw [add_zero] at h1; exact mem_norm hr h1

theorem mem_divNat {a : Ball} {k : ℕ} (hk : k < 2 ^ 64) {x : ℝ} (hx : x ∈ a) :
    x / k ∈ divNat P a k := by
  unfold divNat
  split
  · exact mem_nan _
  rename_i hn
  push Not at hn
  have hx := (mem_def.1 hx).resolve_left hn.1
  have hk0 : (0 : ℝ) < k := by exact_mod_cast Nat.pos_of_ne_zero hn.2
  have hkm : (fromU128 k 0 false).val = k := by
    rw [fromU128_exact 0 false (Nat.size_le.2 hk)]; simp
  have hkm0 : (fromU128 k 0 false).m ≠ 0 := by
    intro h; have := (mag_zero_iff _).1 h; rw [hkm] at this; linarith
  have hr : a.r.val / k ≤ (divUp a.r (fromU128 k 0 false)).val := by
    have := div_up (a := a.r) hkm0; rwa [hkm] at this
  have hw := divUp_wf a.r (fromU128 k 0 false)
  have h1 : |x / k - a.mid / k| ≤ (divUp a.r (fromU128 k 0 false)).val := by
    rw [← sub_div, abs_div, abs_of_pos hk0]
    exact (div_le_div_of_nonneg_right hx hk0.le).trans hr
  dsimp only
  split
  · rename_i h
    right
    have h0 : a.mid = 0 := by simp [mid, mabs, h]
    rw [h0, zero_div] at h1; simpa [mid, mabs] using h1
  · refine mem_quot (Nat.pos_of_ne_zero hn.2) hw ?_
    convert h1 using 3
    unfold mid mabs
    rw [zpow_split 64 a.e]; push_cast; ring

/-- `div_b`. -/
def div (P : ℕ) (a b : Ball) : Ball :=
  if a.nan = true ∨ b.nan = true then nanB
  else if (lowerAbs P b).m = 0 then nanB
  else
    let num := addUp (Mag.mul true (magUp P a) b.r) (Mag.mul true (magUp P b) a.r)
    let den := Mag.mul false (magDown P b) (lowerAbs P b)
    if den.m = 0 then nanB
    else if a.m = 0 then ⟨false, 0, 0, divUp num den, false⟩
    else norm P (a.neg != b.neg) (a.m * 2 ^ P / b.m) (a.e - P - b.e)
      (if a.m * 2 ^ P % b.m ≠ 0 then addUp (divUp num den) (pow2 (a.e - P - b.e)) else divUp num den)

theorem mem_div {a b : Ball} (hb : WF P b) {x y : ℝ} (hx : x ∈ a) (hy : y ∈ b) :
    x / y ∈ div P a b := by
  unfold div
  split
  · exact mem_nan _
  rename_i hn
  push Not at hn
  split
  · exact mem_nan _
  rename_i hl
  dsimp only
  split
  · exact mem_nan _
  rename_i hden
  have hn2 : b.nan = false := by simpa using hn.2
  have hyl := lowerAbs_le hb hn2 hy
  obtain ⟨hys, hrb⟩ := sign_of_lower hb hn2 hl hy
  have hx := (mem_def.1 hx).resolve_left hn.1
  have hy := (mem_def.1 hy).resolve_left hn.2
  have hbpos : 0 < b.mabs := lt_of_le_of_lt b.r.val_nonneg hrb
  have hbm : b.m ≠ 0 := by intro h; simp [mabs, h] at hbpos
  have hbmid : b.mid ≠ 0 := by rw [← abs_pos, abs_mid]; exact hbpos
  have hypos : 0 < |y| := (val_pos hl).trans_le hyl
  have hy0 : y ≠ 0 := abs_pos.1 hypos
  have w1 := mul_wf true (magUp P a) b.r
  have w2 := mul_wf true (magUp P b) a.r
  have hw := divUp_wf (addUp (Mag.mul true (magUp P a) b.r) (Mag.mul true (magUp P b) a.r))
    (Mag.mul false (magDown P b) (lowerAbs P b))
  have key : |x / y - a.mid / b.mid| ≤ (divUp (addUp (Mag.mul true (magUp P a) b.r)
      (Mag.mul true (magUp P b) a.r)) (Mag.mul false (magDown P b) (lowerAbs P b))).val := by
    have e1 : x / y - a.mid / b.mid = (a.mid * (b.mid - y) + b.mid * (x - a.mid)) / (b.mid * y) := by
      field_simp; ring
    have h1 : |a.mid * (b.mid - y)| ≤ (Mag.mul true (magUp P a) b.r).val := by
      rw [abs_mul, abs_mid, abs_sub_comm]
      exact (mul_le_mul (mabs_le_magUp a) hy (abs_nonneg _) (Mag.val_nonneg _)).trans (mul_up _ _)
    have h2 : |b.mid * (x - a.mid)| ≤ (Mag.mul true (magUp P b) a.r).val := by
      rw [abs_mul, abs_mid]
      exact (mul_le_mul (mabs_le_magUp b) hx (abs_nonneg _) (Mag.val_nonneg _)).trans (mul_up _ _)
    have h3 := add_up w1 w2
    have hdpos := val_pos hden
    have h4 : (Mag.mul false (magDown P b) (lowerAbs P b)).val ≤ |b.mid * y| := by
      refine (mul_down _ _).trans ?_
      rw [abs_mul, abs_mid]
      exact mul_le_mul (magDown_le_mabs b) hyl (Mag.val_nonneg _) b.mabs_nonneg
    rw [e1, abs_div]
    refine le_trans ?_ (div_up hden)
    have h5 := abs_add_le (a.mid * (b.mid - y)) (b.mid * (x - a.mid))
    exact div_le_div₀ (Mag.val_nonneg _) (by linarith) hdpos h4
  split
  · rename_i h
    right
    have h0 : a.mid = 0 := by simp [mid, mabs, h]
    rw [h0, zero_div] at key; simpa [mid, mabs] using key
  · refine mem_quot (Nat.pos_of_ne_zero hbm) hw ?_
    convert key using 3
    have hs : (sgn (a.neg != b.neg) : ℝ) = sgn a.neg / sgn b.neg := by
      cases a.neg <;> cases b.neg <;> simp [sgn]
    have hsb : (sgn b.neg : ℝ) ≠ 0 := by cases b.neg <;> simp [sgn]
    have hbr : (b.m : ℝ) ≠ 0 := by exact_mod_cast hbm
    rw [hs]; unfold mid mabs
    rw [show a.e - P - b.e = (a.e - P) - b.e by ring, zpow_sub₀ two_ne, zpow_split P a.e]
    push_cast; field_simp

/-! ### Square root -/

section sqrt

open GRKitChecks.Interval GRKitChecks.Interval.Fl SRKitChecks.ExactClock

/-- A nearest float above the subnormals is right to one part in `2^52`. -/
lemma rounds_rel {z : ℝ} {x : Fl} (h : Rounds z x) (hx : x.fin) (h0 : x.neg = false)
    (hn : 2 ^ 52 ≤ x.n) (hn2 : x.n + 1 < INF) : z ≤ x.r * (1 + 1 / 2 ^ 52) := by
  have hI := INF_pos
  have hk : x.key = x.n := by simp [key, h0]
  have hnn := not_nan_of_fin hx
  have hku := key_up hnn (by omega)
  obtain ⟨g1, g2⟩ := Mag.n_of_key (s := Fl.up x) (by omega)
  have hun : (Fl.up x).n = x.n + 1 := by omega
  have huf : (Fl.up x).fin := by simp only [fin, hun]; exact hn2
  have h1 := le_up_of_rounds h
  rw [val_of_fin huf, EReal.coe_le_coe_iff] at h1
  refine h1.trans ?_
  -- one step adds one unit of the last place, at most `2^-52` of the value
  have h2 : (units (x.n + 1) : ℝ) ≤ units x.n * (1 + 1 / 2 ^ 52) := by
    have h3 : units (x.n + 1) * 2 ^ 52 ≤ units x.n * (2 ^ 52 + 1) := by
      have a1 : ∀ M f p : ℕ, (M + (f + 1)) * p * M ≤ (M + f) * p * (M + 1) := fun M f p => by
        have : (M + (f + 1)) * M ≤ (M + f) * (M + 1) := by nlinarith
        calc (M + (f + 1)) * p * M = (M + (f + 1)) * M * p := by ring
          _ ≤ (M + f) * (M + 1) * p := Nat.mul_le_mul_right _ this
          _ = _ := by ring
      have a2 : ∀ M f p : ℕ, f + 1 = M → (M + 0) * (p * 2) * M ≤ (M + f) * p * (M + 1) :=
        fun M f p hf => by
          have : (M + 0) * 2 * M ≤ (M + f) * (M + 1) := by subst hf; nlinarith
          calc (M + 0) * (p * 2) * M = (M + 0) * 2 * M * p := by ring
            _ ≤ (M + f) * (M + 1) * p := Nat.mul_le_mul_right _ this
            _ = _ := by ring
      unfold units
      rw [ite_eq_right (by omega), ite_eq_right (by omega)]
      rcases Nat.lt_or_ge (x.n % 2 ^ 52 + 1) (2 ^ 52) with h4 | h4
      · have e1 : (x.n + 1) / 2 ^ 52 = x.n / 2 ^ 52 := by omega
        have e2 : (x.n + 1) % 2 ^ 52 = x.n % 2 ^ 52 + 1 := by omega
        rw [e1, e2]; exact a1 (2 ^ 52) (x.n % 2 ^ 52) (2 ^ (x.n / 2 ^ 52 - 1))
      · have e1 : (x.n + 1) / 2 ^ 52 - 1 = (x.n / 2 ^ 52 - 1) + 1 := by omega
        have e2 : (x.n + 1) % 2 ^ 52 = 0 := by omega
        have e3 : x.n % 2 ^ 52 + 1 = 2 ^ 52 := by omega
        rw [e1, e2, pow_succ 2 (x.n / 2 ^ 52 - 1)]
        exact a2 (2 ^ 52) (x.n % 2 ^ 52) (2 ^ (x.n / 2 ^ 52 - 1)) e3
    have h4 : (units (x.n + 1) : ℝ) * 2 ^ 52 ≤ units x.n * (2 ^ 52 + 1) := by exact_mod_cast h3
    have h5 : (0 : ℝ) < 2 ^ 52 := by positivity
    rw [← mul_le_mul_iff_left₀ h5]
    refine h4.trans (le_of_eq ?_); field_simp
  have hu := ulp0_pos
  have e1 : (Fl.up x).r = units (x.n + 1) * ulp0 := by unfold Fl.r; rw [g1, hun]; simp
  have e2 : x.r = units x.n * ulp0 := by unfold Fl.r; rw [h0]; simp
  rw [e1, e2]; nlinarith

/-- `sqrt_b`; `T` is the float that holds the argument of the one floating-point root. -/
def sqrt (A : Arith) (P : ℕ) (a : Ball) (T : Fl) (start : ℕ → ℕ) : Ball :=
  if a.nan = true ∨ a.neg = true then nanB
  else if a.m = 0 then if a.r.m = 0 then ⟨false, 0, 0, Mag.zero, false⟩ else nanB
  else if (lowerAbs P a).m = 0 then nanB
  else
    let s := if (a.e - P) % 2 = 0 then P else P - 1
    norm P false (newtonLoop (a.m * 2 ^ s) (start (a.m * 2 ^ s))) ((a.e - s) / 2)
      (addUp (pow2 ((a.e - s) / 2)) (divUp a.r (mul2 (Mag.sqrt A false (lowerAbs P a) T) 1)))

/-- **`sqrt_b`**, for any start of the integer root's loop that is not too small. -/
theorem mem_sqrt (A : Arith) {a : Ball} (ha : WF P a) (hP : 0 < P) {T : Fl} (hT : T.fin)
    (hTr : T.r = (sqrtArg false (lowerAbs P a)).1) {start : ℕ → ℕ}
    (hs : ∀ n, 0 < n → 0 < start n ∧ n < (start n + 1) * (start n + 1)) {x : ℝ} (hx : x ∈ a) :
    √x ∈ sqrt A P a T start := by
  unfold sqrt
  split
  · exact mem_nan _
  rename_i hn
  push Not at hn
  have hn1 : a.nan = false := by simpa using hn.1
  have hng : a.neg = false := by simpa using hn.2
  split
  · split
    · rename_i hm hr
      have h1 := (mem_def.1 hx).resolve_left hn.1
      have h2 : a.mid = 0 := by simp [mid, mabs, hm]
      have h3 : a.r.val = 0 := (mag_zero_iff _).1 hr
      rw [h2, h3, sub_zero] at h1
      have h4 : x = 0 := abs_eq_zero.1 (le_antisymm h1 (abs_nonneg x))
      right; simp [h4, mid, mabs]
    · exact mem_nan _
  rename_i hm
  split
  · exact mem_nan _
  rename_i hl
  have hlw : (lowerAbs P a).WF := subDown_wf (magDown_wf a)
  have hxl := lowerAbs_le ha hn1 hx
  obtain ⟨hxs, hrb⟩ := sign_of_lower ha hn1 hl hx
  have hmidmem : a.mid ∈ a := Or.inr (by simpa using a.r.val_nonneg)
  have hml := lowerAbs_le ha hn1 hmidmem
  have hx1 := (mem_def.1 hx).resolve_left hn.1
  have hmid : a.mid = a.mabs := by simp [mid, hng, sgn]
  have hx0 : 0 < x := by simpa [hng, sgn] using hxs
  have hX0 : 0 < a.mabs := lt_of_le_of_lt a.r.val_nonneg hrb
  rw [abs_of_pos hx0] at hxl
  rw [hmid, abs_of_pos hX0] at hml
  rw [hmid] at hx1
  -- the shift makes the exponent even
  dsimp only
  generalize hsd : (if (a.e - P) % 2 = 0 then P else P - 1) = s
  have heven : (a.e - s) % 2 = 0 := by rw [← hsd]; split <;> omega
  have hn0 : 0 < a.m * 2 ^ s := Nat.mul_pos (Nat.pos_of_ne_zero hm) (by positivity)
  obtain ⟨hs1, hs2⟩ := hs _ hn0
  obtain ⟨r1, r2⟩ := newtonLoop_spec _ _ hs1 hs2
  generalize newtonLoop (a.m * 2 ^ s) (start (a.m * 2 ^ s)) = root at r1 r2
  have hXs : a.mabs = ((a.m * 2 ^ s : ℕ) : ℝ) * 2 ^ (a.e - s) := by
    unfold mabs; rw [zpow_split s a.e, Nat.cast_mul, mul_assoc]
  have hroot : 0 ≤ √a.mabs - root * 2 ^ ((a.e - s) / 2) ∧
      √a.mabs - root * 2 ^ ((a.e - s) / 2) ≤ 2 ^ ((a.e - s) / 2) := by
    rw [hXs, sqrt_scale heven, ← sub_mul]
    have h1 : (root : ℝ) ≤ √((a.m * 2 ^ s : ℕ) : ℝ) := by
      apply Real.le_sqrt_of_sq_le; rw [sq]; exact_mod_cast r1
    have h2 : √((a.m * 2 ^ s : ℕ) : ℝ) ≤ root + 1 := by
      rw [Real.sqrt_le_left (by positivity), sq]; exact_mod_cast r2.le
    have hp : (0 : ℝ) < 2 ^ ((a.e - s) / 2) := by positivity
    constructor
    · exact mul_nonneg (by linarith) hp.le
    · nlinarith
  -- the input radius
  have hlp := val_pos hl
  have hden0 : (mul2 (Mag.sqrt A false (lowerAbs P a) T) 1).m ≠ 0 := by
    have h1 : (Mag.sqrt A false (lowerAbs P a) T).m ≠ 0 := by
      exact sqrt_ne A _ hl
    unfold mul2; rw [ite_eq_right h1]; exact h1
  have hdenv : (mul2 (Mag.sqrt A false (lowerAbs P a) T) 1).val ≤ 2 * √(lowerAbs P a).val := by
    rw [val_mul2, zpow_one]; linarith [Mag.sqrt_down A hlw hT hTr]
  have hdiff : |√x - √a.mabs| ≤ (divUp a.r (mul2 (Mag.sqrt A false (lowerAbs P a) T) 1)).val := by
    refine le_trans ?_ (div_up hden0)
    have hsl : 0 < √(lowerAbs P a).val := Real.sqrt_pos.2 hlp
    have h1 : √(lowerAbs P a).val ≤ √x := Real.sqrt_le_sqrt hxl
    have h2 : √(lowerAbs P a).val ≤ √a.mabs := Real.sqrt_le_sqrt hml
    have h3 : |√x - √a.mabs| * (√x + √a.mabs) = |x - a.mabs| := by
      rw [← abs_of_pos (show 0 < √x + √a.mabs by linarith), ← abs_mul]
      congr 1
      have := Real.mul_self_sqrt hx0.le; have := Real.mul_self_sqrt hX0.le
      nlinarith
    rw [le_div_iff₀ (val_pos hden0)]
    calc |√x - √a.mabs| * (mul2 (Mag.sqrt A false (lowerAbs P a) T) 1).val
        ≤ |√x - √a.mabs| * (√x + √a.mabs) :=
          mul_le_mul_of_nonneg_left (by linarith) (abs_nonneg _)
      _ ≤ a.r.val := by rw [h3]; exact hx1
  have hw1 := wf_pow2 ((a.e - s) / 2)
  have hw2 := divUp_wf a.r (mul2 (Mag.sqrt A false (lowerAbs P a) T) 1)
  refine mem_norm (addUp_wf hw1 hw2) (le_trans ?_ (add_up hw1 hw2))
  rw [val_pow2]
  have : √x - sgn false * ((root : ℝ) * 2 ^ ((a.e - s) / 2)) =
      (√a.mabs - root * 2 ^ ((a.e - s) / 2)) + (√x - √a.mabs) := by simp [sgn]
  rw [this]
  refine (abs_add_le _ _).trans ?_
  rw [abs_of_nonneg hroot.1]; linarith [hroot.2]

end sqrt

/-! ### Decisions -/

/-- `le_i64`: is `x ≤ n`? -/
def leInt (P : ℕ) (a : Ball) (n : ℤ) : Option Bool :=
  let d := sub P a (ofInt P n 0)
  if d.nan = true then none
  else if d.m = 0 then if d.r.m = 0 then some true else none
  else if d.neg = true then if gt d.r (magDown P d) = true then none else some true
  else if gt (magDown P d) d.r = true then some false else none

lemma ofInt_wf (m e : ℤ) : WF P (ofInt P m e) := norm_wf wf_zero

lemma sub_wf {a b : Ball} (ha : WF P a) (hb : WF P b) : WF P (sub P a b) := by
  unfold sub addSigned
  have hw := addUp_wf ha.2 hb.2
  split
  · exact wf_nan
  split
  · exact ⟨ha.1, hw⟩
  split
  · exact ⟨hb.1, hw⟩
  have h : ∀ xn xm xe yn ym ye, WF P (addCore P xn xm xe yn ym ye (addUp a.r b.r)) := by
    intro xn xm xe yn ym ye
    unfold addCore; dsimp only
    have h1 : ∀ (c : Prop) [Decidable c] (e : ℤ),
        (if c then addUp a.r b.r else addUp (addUp a.r b.r) (pow2 e)).WF := fun c _ e => by
      split
      · exact hw
      · exact addUp_wf hw (wf_pow2 _)
    generalize (if (xe - ye).toNat - min (xe - ye).toNat (P - 1) = 0 then ym
      else if 2 * P ≤ (xe - ye).toNat - min (xe - ye).toNat (P - 1) then 0
      else ym / 2 ^ ((xe - ye).toNat - min (xe - ye).toNat (P - 1))) = Y
    split
    · exact norm_wf (h1 _ _)
    · split
      · exact norm_wf (h1 _ _)
      · exact norm_wf (h1 _ _)
  split <;> exact h _ _ _ _ _ _

/-- **A decision the ball makes is right.** -/
theorem leInt_sound {a : Ball} (ha : WF P a) {x : ℝ} (hx : x ∈ a) (n : ℤ) :
    (leInt P a n = some true → x ≤ n) ∧ (leInt P a n = some false → (n : ℝ) < x) := by
  have hn : (n : ℝ) ∈ ofInt P n 0 := by have := mem_ofInt (P := P) n 0; simpa using this
  have hw := sub_wf ha (ofInt_wf (P := P) n 0)
  have hd := mem_sub ha (ofInt_wf n 0) hx hn
  unfold leInt
  generalize sub P a (ofInt P n 0) = d at hw hd
  dsimp only
  split
  · simp
  rename_i h1
  have hd := (mem_def.1 hd).resolve_left h1
  have hdm := magDown_le_mabs (P := P) d
  have hle := abs_le.1 hd
  split
  · split
    · rename_i h2 h3
      refine ⟨fun _ => ?_, by simp⟩
      have h4 : d.mid = 0 := by simp [mid, mabs, h2]
      have h5 : d.r.val = 0 := (mag_zero_iff _).1 h3
      rw [h4, h5] at hle; linarith [hle.2]
    · simp
  split
  · rename_i h2
    have hmid : d.mid = -d.mabs := by simp [mid, h2, sgn]
    split
    · simp
    · rename_i h3
      refine ⟨fun _ => ?_, by simp⟩
      have h4 : d.r.val ≤ (magDown P d).val := by
        rw [gt_iff hw.2 (magDown_wf d)] at h3; exact not_lt.1 h3
      rw [hmid] at hle; linarith [hle.2]
  · rename_i h2
    have hmid : d.mid = d.mabs := by simp [mid, h2, sgn]
    split
    · rename_i h3
      refine ⟨by simp, fun _ => ?_⟩
      rw [gt_iff (magDown_wf d) hw.2] at h3
      rw [hmid] at hle; linarith [hle.1]
    · simp

end Ball

end GRKitChecks.Balls
