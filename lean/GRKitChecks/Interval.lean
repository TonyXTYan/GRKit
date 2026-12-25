/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.EReal.Basic
import Mathlib.Data.Set.Finite.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# GRKit's intervals: outward rounding really is outward

`grkit-arrival/src/interval.rs` rounds each endpoint to nearest and then steps one float outwards. Its claim
is that the result "encloses the exact result without changing the rounding mode". Here a float is its bit
pattern, `up` and `down` are the code's own bit steps, and the claim is a theorem about binary64.

**Why it is true.** Let `x` be a float nearest to the exact `z`. If the next float up were still below `z`,
it would be nearer to `z` than `x` is. So `z ≤ up x`, and likewise `down x ≤ z`. Nothing about the size of
the error is needed, so subnormals and zero need no separate argument; overflow is the one other case, and
there `down (+∞)` is the largest finite float, which `z` has passed.

The only assumption is that the processor does what IEEE 754 says (`Arith`): the result of `+ × ÷ √` on
finite floats is a nearest float, with the standard's rules for infinities and NaN. It is a hypothesis of
the theorems, not an axiom, and `Arith.exists_arith` shows that it can be met.

* `val_lt_iff`, `key_up` : stepping the bit pattern by one steps to the next float.
* `le_up_of_rounds`, `down_le_of_rounds` : the exact result is within one step of the rounded one.
* `Ivl.mem_add`, `mem_sub`, `mem_mul`, `mem_div`, `mem_sqrt`, `mem_neg`, `mem_hull`, `mem_powi`, `mem_pi` :
  every operation of the file encloses the exact result, infinite ends and NaN included.
* `three_mul_not_mem` : the point interval of the *rounded* product `3.0 * m` need not hold `3m`. The crate
  once used that interval; its `three_m` (`Roots.three_m`) does hold it.

`+0` and `-0` are different bit patterns with the same value; the code never tells them apart.
-/

namespace GRKitChecks.Interval

/-! ### Binary64 -/

/-- The bit pattern of `+∞` without its sign: exponent field all ones, fraction zero. -/
@[irreducible] def INF : ℕ := 2047 * 2 ^ 52

/-- A 64-bit float as its bits: the sign and the other 63. -/
structure Fl where
  /-- the sign bit -/
  neg : Bool
  /-- exponent and fraction fields, read as one whole number -/
  n : ℕ

/-- The magnitude of pattern `n` in units of `2^-1074`: `f` for exponent field 0, else
`(2^52 + f) 2^(e-1)`. -/
def units (n : ℕ) : ℕ :=
  if n < 2 ^ 52 then n else (2 ^ 52 + n % 2 ^ 52) * 2 ^ (n / 2 ^ 52 - 1)

lemma units_lt_succ (n : ℕ) : units n < units (n + 1) := by
  unfold units
  rcases lt_trichotomy (n + 1) (2 ^ 52) with h | h | h
  · rw [ite_eq_left (by omega), ite_eq_left h]; omega
  · rw [ite_eq_left (by omega), ite_eq_right (by omega), h]
    norm_num
    omega
  · rw [ite_eq_right (by omega), ite_eq_right (by omega)]
    have hd : 1 ≤ n / 2 ^ 52 := by omega
    rcases Nat.lt_or_ge (n % 2 ^ 52 + 1) (2 ^ 52) with h1 | h1
    · have e1 : (n + 1) / 2 ^ 52 = n / 2 ^ 52 := by omega
      have e2 : (n + 1) % 2 ^ 52 = n % 2 ^ 52 + 1 := by omega
      rw [e1, e2]
      exact Nat.mul_lt_mul_of_pos_right (by omega) (by positivity)
    · have e1 : (n + 1) / 2 ^ 52 = n / 2 ^ 52 + 1 := by omega
      have e2 : (n + 1) % 2 ^ 52 = 0 := by omega
      obtain ⟨k, hk⟩ : ∃ k, n / 2 ^ 52 = k + 1 := ⟨n / 2 ^ 52 - 1, by omega⟩
      rw [e1, e2, hk]
      have : n % 2 ^ 52 < 2 ^ 52 := Nat.mod_lt _ (by positivity)
      rw [Nat.add_sub_cancel, Nat.add_sub_cancel, Nat.pow_succ' (n := k), ← Nat.mul_assoc]
      exact Nat.mul_lt_mul_of_pos_right (by omega) (by positivity)

lemma units_strictMono : StrictMono units := strictMono_nat_of_lt_succ units_lt_succ

lemma units_zero : units 0 = 0 := by simp [units]

/-- The exponent of the smallest positive float. -/
@[irreducible] def tinyExp : ℕ := 1074

/-- The smallest positive float, `2^-1074`. -/
@[irreducible] noncomputable def ulp0 : ℝ := (2 ^ tinyExp)⁻¹

lemma ulp0_pos : 0 < ulp0 := by
  unfold ulp0; generalize tinyExp = n; positivity

namespace Fl

/-- Not a number: exponent field all ones, fraction not zero. -/
def nan (x : Fl) : Prop := INF < x.n
/-- Finite. -/
def fin (x : Fl) : Prop := x.n < INF
/-- Infinite. -/
def inf (x : Fl) : Prop := x.n = INF

/-- The real number a finite float stands for. -/
noncomputable def r (x : Fl) : ℝ := (if x.neg then -1 else 1) * (units x.n * ulp0)

/-- Its value on the extended line (meaningless for NaN). -/
noncomputable def val (x : Fl) : EReal :=
  if x.n = INF then (if x.neg then ⊥ else ⊤) else (x.r : EReal)

/-- The floats in order: `+n ↦ n`, `-n ↦ -n`. -/
def key (x : Fl) : ℤ := if x.neg then -(x.n : ℤ) else x.n

/-- `-x`: flips the sign bit. -/
def opp (x : Fl) : Fl := ⟨!x.neg, x.n⟩

/-- `interval::up`, on the bits. -/
def up (x : Fl) : Fl :=
  if INF < x.n ∨ (x.neg = false ∧ x.n = INF) then x
  else if x.n = 0 then ⟨false, 1⟩
  else if x.neg = false then ⟨false, x.n + 1⟩
  else ⟨true, x.n - 1⟩

/-- `interval::down`. -/
def down (x : Fl) : Fl := (up x.opp).opp

@[simp] lemma opp_opp (x : Fl) : x.opp.opp = x := by cases x; simp [opp]
@[simp] lemma nan_opp (x : Fl) : x.opp.nan ↔ x.nan := Iff.rfl
@[simp] lemma fin_opp (x : Fl) : x.opp.fin ↔ x.fin := Iff.rfl
@[simp] lemma inf_opp (x : Fl) : x.opp.inf ↔ x.inf := Iff.rfl

@[simp] lemma r_opp (x : Fl) : x.opp.r = -x.r := by
  rcases x with ⟨s, n⟩; cases s <;> simp [r, opp]

@[simp] lemma key_opp (x : Fl) : x.opp.key = -x.key := by
  rcases x with ⟨s, n⟩; cases s <;> simp [key, opp]

@[simp] lemma val_opp (x : Fl) : x.opp.val = -x.val := by
  rcases x with ⟨s, n⟩
  by_cases h : n = INF
  · cases s <;> simp [val, opp, h]
  · have := r_opp ⟨s, n⟩
    simp only [val, opp] at *
    simp only [h, ite_false, this, EReal.coe_neg]

lemma val_of_fin {x : Fl} (h : x.fin) : x.val = x.r := by
  simp [val, Nat.ne_of_lt h]

lemma INF_pos : 0 < INF := by norm_num [INF]

lemma units_real_lt {a b : ℕ} (h : a < b) :
    (units a : ℝ) * ulp0 < units b * ulp0 :=
  mul_lt_mul_of_pos_right (by exact_mod_cast units_strictMono h) ulp0_pos

/-- The bit order is the numerical order (one direction). -/
lemma val_lt_of_key_lt {x y : Fl} (hx : ¬ x.nan) (hy : ¬ y.nan) (h : x.key < y.key) :
    x.val < y.val := by
  rcases x with ⟨s, n⟩
  rcases y with ⟨t, k⟩
  simp only [nan, not_lt] at hx hy
  have hI := INF_pos
  have hu : ∀ a b : ℕ, a < b → (units a : ℝ) * ulp0 < units b * ulp0 := fun a b => units_real_lt
  have h0 : ∀ a : ℕ, (0 : ℝ) ≤ units a * ulp0 := fun a =>
    mul_nonneg (Nat.cast_nonneg _) ulp0_pos.le
  have hz : (units 0 : ℝ) * ulp0 = 0 := by simp [units_zero]
  by_cases hn : n = INF
  · cases s
    · cases t <;> simp only [key, ite_true, ite_false, Bool.false_eq_true] at h <;> omega
    · have hk : ¬ (t = true ∧ k = INF) := by
        rintro ⟨rfl, rfl⟩; simp only [key, ite_true] at h; omega
      simp only [val, hn, ite_true]
      split
      · cases t
        · simp
        · simp_all
      · exact EReal.bot_lt_coe _
  · by_cases hk : k = INF
    · cases t
      · simp only [val, hn, hk, ite_true, ite_false, Bool.false_eq_true]
        exact EReal.coe_lt_top _
      · cases s <;> simp only [key, ite_true, ite_false, Bool.false_eq_true] at h <;> omega
    · simp only [val, hn, hk, ite_false, EReal.coe_lt_coe_iff, r]
      cases s <;> cases t <;>
        simp only [key, ite_true, ite_false, Bool.false_eq_true] at h ⊢
      · have := hu n k (by omega); linarith
      · omega
      · rcases Nat.eq_zero_or_pos n with h1 | h1
        · have := hu 0 k (by omega); rw [h1]; linarith
        · have := hu 0 n h1; have := h0 k; linarith
      · have := hu k n (by omega); linarith

lemma val_eq_of_key_eq {x y : Fl} (h : x.key = y.key) : x.val = y.val := by
  rcases x with ⟨s, n⟩
  rcases y with ⟨t, k⟩
  have hI : (0 : ℕ) ≠ INF := INF_pos.ne
  cases s <;> cases t <;> simp only [key, ite_true, ite_false, Bool.false_eq_true] at h
  · obtain rfl : n = k := by omega
    rfl
  · obtain ⟨rfl, rfl⟩ : n = 0 ∧ k = 0 := by omega
    simp [val, r, hI, units_zero]
  · obtain ⟨rfl, rfl⟩ : n = 0 ∧ k = 0 := by omega
    simp [val, r, hI, units_zero]
  · obtain rfl : n = k := by omega
    rfl

/-- **The bit order is the numerical order.** -/
lemma val_lt_iff {x y : Fl} (hx : ¬ x.nan) (hy : ¬ y.nan) : x.val < y.val ↔ x.key < y.key := by
  refine ⟨fun h => ?_, val_lt_of_key_lt hx hy⟩
  by_contra hc
  rcases (not_lt.1 hc).lt_or_eq with h1 | h1
  · exact absurd (val_lt_of_key_lt hy hx h1) (not_lt.2 h.le)
  · exact absurd (val_eq_of_key_eq h1) h.ne'

lemma val_le_iff {x y : Fl} (hx : ¬ x.nan) (hy : ¬ y.nan) : x.val ≤ y.val ↔ x.key ≤ y.key := by
  rw [← not_lt, ← not_lt, val_lt_iff hy hx]

lemma key_le_INF {x : Fl} (hx : ¬ x.nan) : x.key ≤ INF ∧ -(INF : ℤ) ≤ x.key := by
  simp only [nan, not_lt] at hx
  unfold key; split <;> omega

lemma val_eq_top {x : Fl} (hx : ¬ x.nan) : x.val = ⊤ ↔ x.key = INF := by
  have h1 : (⟨false, INF⟩ : Fl).val = ⊤ := by simp [val]
  have h2 : (⟨false, INF⟩ : Fl).key = INF := by simp [key]
  constructor
  · intro h
    by_contra hc
    have : x.key < (⟨false, INF⟩ : Fl).key := by rw [h2]; have := key_le_INF hx; omega
    have := val_lt_of_key_lt hx (by simp [nan]) this
    rw [h1, h] at this; exact lt_irrefl _ this
  · intro h
    rw [← h1]; exact val_eq_of_key_eq (by rw [h, h2])

lemma nan_up {x : Fl} (hx : ¬ x.nan) : ¬ (up x).nan := by
  simp only [nan, not_lt] at hx ⊢
  unfold up
  split
  · exact hx
  · split
    · norm_num [INF]
    · split
      · rename_i h1 _ h3; simp only [h3, true_and, not_or, not_lt] at h1; simp only; omega
      · simp only; omega

lemma nan_down {x : Fl} (hx : ¬ x.nan) : ¬ (down x).nan := by
  unfold down; rw [nan_opp]; exact nan_up (by rwa [nan_opp])

/-- **`up` is the next float**: one step of the bit pattern. -/
lemma key_up {x : Fl} (hx : ¬ x.nan) (h : x.key ≠ INF) : (up x).key = x.key + 1 := by
  simp only [nan, not_lt] at hx
  rcases x with ⟨s, n⟩
  simp only at hx
  have hI := INF_pos
  cases s
  · simp only [key, Bool.false_eq_true, ite_false] at h
    have h1 : ¬ (INF < n ∨ (false = false ∧ n = INF)) := by omega
    unfold up
    rw [ite_eq_right h1]
    by_cases h0 : n = 0 <;> simp [h0, key]
  · have h1 : ¬ (INF < n ∨ (true = false ∧ n = INF)) := by simp; omega
    unfold up
    rw [ite_eq_right h1]
    by_cases h0 : n = 0
    · simp [h0, key]
    · simp only [h0, ite_false, key, ite_true, Bool.true_eq_false]; omega

lemma up_of_top {x : Fl} (hx : ¬ x.nan) (h : x.key = INF) : up x = x := by
  simp only [nan, not_lt] at hx
  rcases x with ⟨s, n⟩
  have hI := INF_pos
  cases s
  · simp only [key, Bool.false_eq_true, ite_false] at h
    have : n = INF := by omega
    simp [up, this]
  · simp only [key, ite_true] at h; omega

lemma up_mono {x y : Fl} (hx : ¬ x.nan) (hy : ¬ y.nan) (h : x.val ≤ y.val) :
    (up x).val ≤ (up y).val := by
  rw [val_le_iff hx hy] at h
  rw [val_le_iff (nan_up hx) (nan_up hy)]
  have h1 := key_le_INF hx
  have h2 := key_le_INF hy
  have h3 := key_le_INF (nan_up hx)
  by_cases hyt : y.key = INF
  · rw [up_of_top hy hyt, hyt]; exact h3.1
  · rw [key_up hy hyt, key_up hx (by omega)]; omega

lemma down_mono {x y : Fl} (hx : ¬ x.nan) (hy : ¬ y.nan) (h : x.val ≤ y.val) :
    (down x).val ≤ (down y).val := by
  unfold down
  rw [val_opp, val_opp, EReal.neg_le_neg_iff]
  exact up_mono (by rwa [nan_opp]) (by rwa [nan_opp]) (by simpa using h)

lemma le_up {x : Fl} (hx : ¬ x.nan) : x.val ≤ (up x).val := by
  rw [val_le_iff hx (nan_up hx)]
  by_cases h : x.key = INF
  · rw [up_of_top hx h]
  · rw [key_up hx h]; omega

lemma down_le {x : Fl} (hx : ¬ x.nan) : (down x).val ≤ x.val := by
  have := le_up (x := x.opp) (by rwa [nan_opp])
  unfold down
  rw [val_opp] at this ⊢
  exact EReal.neg_le.1 this

/-- What IEEE 754 round-to-nearest says about a result `x` for the exact value `z`: a finite `x` is a
nearest float, and an infinite one means that `z` has passed the largest finite float. (The standard says
a little more, on ties and on where overflow starts; no more is used.) -/
def Rounds (z : ℝ) (x : Fl) : Prop :=
  ¬ x.nan ∧ (x.fin → ∀ y : Fl, y.fin → |x.r - z| ≤ |y.r - z|) ∧
    (x.key = INF → (⟨false, INF - 1⟩ : Fl).r ≤ z) ∧ (x.key = -INF → z ≤ -(⟨false, INF - 1⟩ : Fl).r)

lemma Rounds.neg {z : ℝ} {x : Fl} (h : Rounds z x) : Rounds (-z) x.opp := by
  obtain ⟨h1, h2, h3, h4⟩ := h
  refine ⟨by rwa [nan_opp], fun hf y hy => ?_, fun hk => ?_, fun hk => ?_⟩
  · have := h2 hf y.opp (by rwa [fin_opp])
    rw [r_opp] at this ⊢
    rw [show -x.r - -z = -(x.r - z) by ring, abs_neg, show y.r - -z = -(-y.r - z) by ring, abs_neg]
    exact this
  · rw [key_opp] at hk; linarith [h4 (by omega)]
  · rw [key_opp] at hk; linarith [h3 (by omega)]

lemma fin_iff_key {x : Fl} : x.fin ↔ x.key < INF ∧ -(INF : ℤ) < x.key := by
  unfold fin key; split <;> omega

/-- **Rounding to nearest and stepping up passes the exact value.** -/
theorem le_up_of_rounds {z : ℝ} {x : Fl} (h : Rounds z x) : (z : EReal) ≤ (up x).val := by
  obtain ⟨h1, h2, h3, h4⟩ := h
  have hb := key_le_INF h1
  by_cases ht : x.key = INF
  · rw [up_of_top h1 ht, (val_eq_top h1).2 ht]; exact le_top
  have hu := key_up h1 ht
  have hun := nan_up h1
  by_cases ht' : (up x).key = INF
  · rw [(val_eq_top hun).2 ht']; exact le_top
  have hub := key_le_INF hun
  by_cases hbot : x.key = -INF
  · have hz := h4 hbot
    have : (up x).val = ((⟨false, INF - 1⟩ : Fl).opp).val := by
      apply val_eq_of_key_eq
      have := INF_pos
      rw [hu, hbot, key_opp]
      simp only [key, Bool.false_eq_true, ite_false]; omega
    have hI : (⟨false, INF - 1⟩ : Fl).fin := by have := INF_pos; simp only [fin]; omega
    rw [this, val_opp, val_of_fin hI, ← EReal.coe_neg, EReal.coe_le_coe_iff]
    exact hz
  · have hf : x.fin := fin_iff_key.2 (by omega)
    have hfu : (up x).fin := fin_iff_key.2 (by omega)
    have hlt : x.val < (up x).val := (val_lt_iff h1 hun).2 (by omega)
    rw [val_of_fin hf, val_of_fin hfu, EReal.coe_lt_coe_iff] at hlt
    rw [val_of_fin hfu, EReal.coe_le_coe_iff]
    by_contra hc
    push Not at hc
    have := h2 hf _ hfu
    rw [abs_of_neg (by linarith), abs_of_neg (by linarith)] at this
    linarith

theorem down_le_of_rounds {z : ℝ} {x : Fl} (h : Rounds z x) : (down x).val ≤ (z : EReal) := by
  have := le_up_of_rounds h.neg
  unfold down
  rw [val_opp]
  rw [EReal.coe_neg] at this
  exact EReal.neg_le.1 this

/-- Every real has a nearest float: IEEE's rule is satisfiable. -/
theorem exists_rounds (z : ℝ) : ∃ x : Fl, Rounds z x := by
  by_cases h1 : (⟨false, INF - 1⟩ : Fl).r ≤ z
  · refine ⟨⟨false, INF⟩, by simp [nan], fun h => by simp [fin] at h, fun _ => h1, fun h => ?_⟩
    have := INF_pos; simp only [key, Bool.false_eq_true, ite_false] at h; omega
  by_cases h2 : z ≤ -(⟨false, INF - 1⟩ : Fl).r
  · refine ⟨⟨true, INF⟩, by simp [nan], fun h => by simp [fin] at h, fun h => ?_, fun _ => h2⟩
    have := INF_pos; simp only [key, ite_true] at h; omega
  · have hfin : (Set.univ : Set (Bool × Fin INF)).Finite := Set.finite_univ
    obtain ⟨p, -, hp⟩ := Set.exists_min_image (Set.univ : Set (Bool × Fin INF))
      (fun p => |(⟨p.1, p.2.1⟩ : Fl).r - z|) hfin ⟨(false, ⟨0, INF_pos⟩), trivial⟩
    have hf : (⟨p.1, p.2.1⟩ : Fl).fin := p.2.2
    refine ⟨⟨p.1, p.2.1⟩, by simp only [nan]; exact not_lt.2 p.2.2.le,
      fun _ y hy => hp (y.neg, ⟨y.n, hy⟩) trivial, fun h => ?_, fun h => ?_⟩
    · have := (fin_iff_key.1 hf).1; omega
    · have := (fin_iff_key.1 hf).2; omega

/-! ### Ends of an interval -/

lemma of_key_top {x : Fl} (h : x.key = INF) : x.inf ∧ x.neg = false ∧ ¬ x.nan ∧ x.val = ⊤ := by
  have := INF_pos
  rcases x with ⟨s, n⟩
  cases s <;> simp only [key, ite_true, ite_false, Bool.false_eq_true] at h
  · obtain rfl : n = INF := by omega
    simp [inf, nan, val]
  · omega

lemma of_key_bot {x : Fl} (h : x.key = -INF) : x.inf ∧ x.neg = true ∧ ¬ x.nan ∧ x.val = ⊥ := by
  obtain ⟨h1, h2, h3, h4⟩ := of_key_top (x := x.opp) (by rw [key_opp]; omega)
  refine ⟨h1, by simpa [opp] using h2, h3, ?_⟩
  rw [val_opp] at h4
  exact EReal.neg_eq_top_iff.1 h4

lemma down_of_bot {x : Fl} (h : x.key = -INF) (z : EReal) : (down x).val ≤ z := by
  obtain ⟨-, -, h3, h4⟩ := of_key_bot h
  have := down_le h3
  rw [h4, le_bot_iff] at this
  rw [this]; exact bot_le

lemma up_of_top' {x : Fl} (h : x.key = INF) (z : EReal) : z ≤ (up x).val := by
  obtain ⟨-, -, h3, h4⟩ := of_key_top h
  rw [up_of_top h3 h, h4]; exact le_top

lemma fin_or {x : Fl} (hx : ¬ x.nan) : x.fin ∨ x.key = INF ∨ x.key = -INF := by
  have := key_le_INF hx
  rw [fin_iff_key]; omega

lemma not_nan_of_fin {x : Fl} (hx : x.fin) : ¬ x.nan := not_lt.2 (le_of_lt hx)

/-- A float below a real is finite or `-∞`. -/
lemma lo_cases {a : Fl} {x : ℝ} (ha : ¬ a.nan) (h : a.val ≤ x) :
    (a.fin ∧ a.r ≤ x) ∨ a.key = -INF := by
  rcases fin_or ha with h1 | h1 | h1
  · left; refine ⟨h1, ?_⟩; rwa [val_of_fin h1, EReal.coe_le_coe_iff] at h
  · rw [(of_key_top h1).2.2.2] at h; exact absurd h (not_le.2 (EReal.coe_lt_top x))
  · exact Or.inr h1

lemma hi_cases {a : Fl} {x : ℝ} (ha : ¬ a.nan) (h : (x : EReal) ≤ a.val) :
    (a.fin ∧ x ≤ a.r) ∨ a.key = INF := by
  rcases fin_or ha with h1 | h1 | h1
  · left; refine ⟨h1, ?_⟩; rwa [val_of_fin h1, EReal.coe_le_coe_iff] at h
  · exact Or.inr h1
  · rw [(of_key_bot h1).2.2.2] at h; exact absurd h (not_le.2 (EReal.bot_lt_coe x))

lemma r_pos_iff {x : Fl} (hx : x.fin) : 0 < x.r ↔ 0 < x.key := by
  have h0 : (⟨false, 0⟩ : Fl).fin := INF_pos
  have := val_lt_iff (not_nan_of_fin h0) (not_nan_of_fin hx)
  rw [val_of_fin h0, val_of_fin hx, EReal.coe_lt_coe_iff] at this
  simpa [r, key, units_zero] using this

lemma r_neg_iff {x : Fl} (hx : x.fin) : x.r < 0 ↔ x.key < 0 := by
  have := r_pos_iff (x := x.opp) hx
  rw [r_opp, key_opp] at this
  constructor <;> intro h
  · have := this.1 (by linarith); omega
  · have := this.2 (by omega); linarith

lemma r_zero_iff {x : Fl} (hx : x.fin) : x.r = 0 ↔ x.key = 0 := by
  have h1 := r_pos_iff hx
  have h2 := r_neg_iff hx
  constructor <;> intro h
  · rw [h] at h1 h2; have := h1.2; have := h2.2
    by_contra hc
    rcases lt_or_gt_of_ne hc with h3 | h3
    · exact lt_irrefl _ (h2.2 h3)
    · exact lt_irrefl _ (h1.2 h3)
  · rw [h] at h1 h2
    exact le_antisymm (not_lt.1 (fun h3 => lt_irrefl _ (h1.1 h3)))
      (not_lt.1 (fun h3 => lt_irrefl _ (h2.1 h3)))

lemma neg_of_key_neg {x : Fl} (h : x.key < 0) : x.neg = true := by
  rcases x with ⟨s, n⟩
  cases s
  · simp only [key, Bool.false_eq_true, ite_false] at h; omega
  · rfl

lemma neg_of_key_pos {x : Fl} (h : 0 < x.key) : x.neg = false := by
  rcases x with ⟨s, n⟩
  cases s
  · rfl
  · simp only [key, ite_true] at h; omega

end Fl

open Fl

/-! ### The processor -/

/-- An IEEE 754 binary64 unit in round-to-nearest mode, as far as the interval code relies on it. What the
standard says beyond this (ties, signs of zero, NaN operands, `∞ - ∞`) is not needed. `a - b` is
`a + (-b)`. -/
structure Arith where
  /-- `a + b` -/
  add : Fl → Fl → Fl
  /-- `a * b` -/
  mul : Fl → Fl → Fl
  /-- `a / b` -/
  div : Fl → Fl → Fl
  /-- `a.sqrt()` -/
  sqrt : Fl → Fl
  add_fin : ∀ {a b : Fl}, a.fin → b.fin → Rounds (a.r + b.r) (add a b)
  add_inf : ∀ {a b : Fl}, ¬ a.nan → ¬ b.nan → a.inf → (b.inf → b.neg = a.neg) →
    (add a b).key = a.key ∧ (add b a).key = a.key
  mul_fin : ∀ {a b : Fl}, a.fin → b.fin → Rounds (a.r * b.r) (mul a b)
  mul_inf : ∀ {a b : Fl}, ¬ a.nan → ¬ b.nan → a.inf ∨ b.inf → a.key ≠ 0 → b.key ≠ 0 →
    (mul a b).key = if a.neg = b.neg then (INF : ℤ) else -INF
  mul_nan : ∀ {a b : Fl}, a.inf ∧ b.key = 0 ∨ a.key = 0 ∧ b.inf → (mul a b).nan
  div_fin : ∀ {a b : Fl}, a.fin → b.fin → b.key ≠ 0 → Rounds (a.r / b.r) (div a b)
  div_by_inf : ∀ {a b : Fl}, a.fin → b.inf → (div a b).key = 0
  div_inf : ∀ {a b : Fl}, a.inf → b.fin → b.key ≠ 0 →
    (div a b).key = if a.neg = b.neg then (INF : ℤ) else -INF
  sqrt_fin : ∀ {a : Fl}, a.fin → (0 : ℤ) ≤ a.key → Rounds (√a.r) (sqrt a)
  sqrt_inf : ∀ {a : Fl}, a.key = INF → (sqrt a).key = INF

/-- Cross-multiplying two quotients with negative denominators. -/
lemma div_le_div_right_of_neg' {a b c d : ℝ} (hb : b < 0) (hd : d < 0) :
    a / b ≤ c / d ↔ a * d ≤ c * b := by
  rw [← neg_div_neg_eq a b, ← neg_div_neg_eq c d, div_le_div_iff₀ (by linarith) (by linarith)]
  constructor <;> intro h <;> linarith

namespace Arith

variable (A : Arith)

lemma add_lo {a b : Fl} {x y : ℝ} (ha : ¬ a.nan) (hb : ¬ b.nan) (hx : a.val ≤ x) (hy : b.val ≤ y) :
    (down (A.add a b)).val ≤ ((x + y : ℝ) : EReal) := by
  rcases lo_cases ha hx with ⟨h1, h2⟩ | h1
  · rcases lo_cases hb hy with ⟨h3, h4⟩ | h3
    · exact (down_le_of_rounds (A.add_fin h1 h3)).trans (EReal.coe_le_coe_iff.2 (by linarith))
    · obtain ⟨g1, g2, -, -⟩ := of_key_bot h3
      refine down_of_bot ?_ _
      rw [(A.add_inf hb ha g1 (fun h => absurd h1 (by simp only [fin, inf] at *; omega))).2, h3]
  · obtain ⟨g1, g2, -, -⟩ := of_key_bot h1
    refine down_of_bot ?_ _
    rw [(A.add_inf ha hb g1 (fun h => ?_)).1, h1]
    rcases lo_cases hb hy with ⟨h3, -⟩ | h3
    · exact absurd h3 (by simp only [fin, inf] at *; omega)
    · rw [(of_key_bot h3).2.1, g2]

lemma add_hi {a b : Fl} {x y : ℝ} (ha : ¬ a.nan) (hb : ¬ b.nan) (hx : (x : EReal) ≤ a.val)
    (hy : (y : EReal) ≤ b.val) : ((x + y : ℝ) : EReal) ≤ (up (A.add a b)).val := by
  rcases hi_cases ha hx with ⟨h1, h2⟩ | h1
  · rcases hi_cases hb hy with ⟨h3, h4⟩ | h3
    · exact (EReal.coe_le_coe_iff.2 (by linarith)).trans (le_up_of_rounds (A.add_fin h1 h3))
    · obtain ⟨g1, g2, -, -⟩ := of_key_top h3
      refine up_of_top' ?_ _
      rw [(A.add_inf hb ha g1 (fun h => absurd h1 (by simp only [fin, inf] at *; omega))).2, h3]
  · obtain ⟨g1, g2, -, -⟩ := of_key_top h1
    refine up_of_top' ?_ _
    rw [(A.add_inf ha hb g1 (fun h => ?_)).1, h1]
    rcases hi_cases hb hy with ⟨h3, -⟩ | h3
    · exact absurd h3 (by simp only [fin, inf] at *; omega)
    · rw [(of_key_top h3).2.1, g2]

/-- With one factor at an end `e` of its interval, one of the other's ends bounds the product below. -/
lemma mul_lo_aux {e c d : Fl} {x y : ℝ} (he : ¬ e.nan) (hc : ¬ c.nan) (hd : ¬ d.nan)
    (h1 : 0 ≤ y → e.val ≤ x) (h2 : y < 0 → (x : EReal) ≤ e.val) (hcy : c.val ≤ y)
    (hyd : (y : EReal) ≤ d.val) (n1 : ¬ (A.mul e c).nan) (n2 : ¬ (A.mul e d).nan) :
    (down (A.mul e c)).val ≤ ((x * y : ℝ) : EReal) ∨
      (down (A.mul e d)).val ≤ ((x * y : ℝ) : EReal) := by
  have hI := INF_pos
  rcases fin_or he with hf | hf | hf
  · -- `e` finite
    have hs : e.r * y ≤ x * y := by
      rcases lt_or_ge y 0 with hy | hy
      · have := h2 hy; rw [val_of_fin hf, EReal.coe_le_coe_iff] at this
        nlinarith
      · have := h1 hy; rw [val_of_fin hf, EReal.coe_le_coe_iff] at this
        nlinarith
    rcases le_or_gt 0 e.r with h0 | h0
    · left
      rcases lo_cases hc hcy with ⟨h3, h4⟩ | h3
      · exact (down_le_of_rounds (A.mul_fin hf h3)).trans
          (EReal.coe_le_coe_iff.2 (by nlinarith))
      · obtain ⟨g1, g2, g3, -⟩ := of_key_bot h3
        rcases h0.lt_or_eq with h0 | h0
        · have hk := (r_pos_iff hf).1 h0
          refine down_of_bot ?_ _
          rw [A.mul_inf he g3 (Or.inr g1) hk.ne' (by omega), g2, neg_of_key_pos hk]; simp
        · exact absurd (A.mul_nan (Or.inr ⟨(r_zero_iff hf).1 h0.symm, g1⟩)) n1
    · right
      rcases hi_cases hd hyd with ⟨h3, h4⟩ | h3
      · exact (down_le_of_rounds (A.mul_fin hf h3)).trans
          (EReal.coe_le_coe_iff.2 (by nlinarith))
      · obtain ⟨g1, g2, g3, -⟩ := of_key_top h3
        have hk := (r_neg_iff hf).1 h0
        refine down_of_bot ?_ _
        rw [A.mul_inf he g3 (Or.inr g1) hk.ne (by omega), g2, neg_of_key_neg hk]; simp
  · -- `e = +∞`, so `y < 0`
    left
    obtain ⟨g1, g2, g3, g4⟩ := of_key_top hf
    have hy : y < 0 := by
      by_contra hc'
      have := h1 (not_lt.1 hc'); rw [g4] at this
      exact absurd this (not_le.2 (EReal.coe_lt_top x))
    have hk : c.key < 0 := by
      rcases lo_cases hc hcy with ⟨h3, h4⟩ | h3
      · exact (r_neg_iff h3).1 (by linarith)
      · omega
    refine down_of_bot ?_ _
    rw [A.mul_inf he hc (Or.inl g1) (by omega) hk.ne, g2, neg_of_key_neg hk]; simp
  · -- `e = -∞`, so `y ≥ 0`
    right
    obtain ⟨g1, g2, g3, g4⟩ := of_key_bot hf
    have hy : 0 ≤ y := by
      by_contra hc'
      have := h2 (not_le.1 hc'); rw [g4] at this
      exact absurd this (not_le.2 (EReal.bot_lt_coe x))
    have hk : 0 < d.key := by
      rcases hi_cases hd hyd with ⟨h3, h4⟩ | h3
      · rcases (hy.trans h4).lt_or_eq with h5 | h5
        · exact (r_pos_iff h3).1 h5
        · exact absurd (A.mul_nan (Or.inl ⟨g1, (r_zero_iff h3).1 h5.symm⟩)) n2
      · omega
    refine down_of_bot ?_ _
    rw [A.mul_inf he hd (Or.inl g1) (by omega) hk.ne', g2, neg_of_key_pos hk]; simp

lemma mul_hi_aux {e c d : Fl} {x y : ℝ} (he : ¬ e.nan) (hc : ¬ c.nan) (hd : ¬ d.nan)
    (h1 : 0 ≤ y → (x : EReal) ≤ e.val) (h2 : y < 0 → e.val ≤ x) (hcy : c.val ≤ y)
    (hyd : (y : EReal) ≤ d.val) (n2 : ¬ (A.mul e d).nan) :
    ((x * y : ℝ) : EReal) ≤ (up (A.mul e c)).val ∨
      ((x * y : ℝ) : EReal) ≤ (up (A.mul e d)).val := by
  have hI := INF_pos
  rcases fin_or he with hf | hf | hf
  · have hs : x * y ≤ e.r * y := by
      rcases lt_or_ge y 0 with hy | hy
      · have := h2 hy; rw [val_of_fin hf, EReal.coe_le_coe_iff] at this
        nlinarith
      · have := h1 hy; rw [val_of_fin hf, EReal.coe_le_coe_iff] at this
        nlinarith
    rcases le_or_gt 0 e.r with h0 | h0
    · right
      rcases hi_cases hd hyd with ⟨h3, h4⟩ | h3
      · exact (EReal.coe_le_coe_iff.2 (by nlinarith)).trans
          (le_up_of_rounds (A.mul_fin hf h3))
      · obtain ⟨g1, g2, g3, -⟩ := of_key_top h3
        rcases h0.lt_or_eq with h0 | h0
        · have hk := (r_pos_iff hf).1 h0
          refine up_of_top' ?_ _
          rw [A.mul_inf he g3 (Or.inr g1) hk.ne' (by omega), g2, neg_of_key_pos hk]; simp
        · exact absurd (A.mul_nan (Or.inr ⟨(r_zero_iff hf).1 h0.symm, g1⟩)) n2
    · left
      rcases lo_cases hc hcy with ⟨h3, h4⟩ | h3
      · exact (EReal.coe_le_coe_iff.2 (by nlinarith)).trans
          (le_up_of_rounds (A.mul_fin hf h3))
      · obtain ⟨g1, g2, g3, -⟩ := of_key_bot h3
        have hk := (r_neg_iff hf).1 h0
        refine up_of_top' ?_ _
        rw [A.mul_inf he g3 (Or.inr g1) hk.ne (by omega), g2, neg_of_key_neg hk]; simp
  · right
    obtain ⟨g1, g2, g3, g4⟩ := of_key_top hf
    have hy : 0 ≤ y := by
      by_contra hc'
      have := h2 (not_le.1 hc'); rw [g4] at this
      exact absurd this (not_le.2 (EReal.coe_lt_top x))
    have hk : 0 < d.key := by
      rcases hi_cases hd hyd with ⟨h3, h4⟩ | h3
      · rcases (hy.trans h4).lt_or_eq with h5 | h5
        · exact (r_pos_iff h3).1 h5
        · exact absurd (A.mul_nan (Or.inl ⟨g1, (r_zero_iff h3).1 h5.symm⟩)) n2
      · omega
    refine up_of_top' ?_ _
    rw [A.mul_inf he hd (Or.inl g1) (by omega) hk.ne', g2, neg_of_key_pos hk]; simp
  · left
    obtain ⟨g1, g2, g3, g4⟩ := of_key_bot hf
    have hy : y < 0 := by
      by_contra hc'
      have := h1 (not_lt.1 hc'); rw [g4] at this
      exact absurd this (not_le.2 (EReal.bot_lt_coe x))
    have hk : c.key < 0 := by
      rcases lo_cases hc hcy with ⟨h3, h4⟩ | h3
      · exact (r_neg_iff h3).1 (by linarith)
      · omega
    refine up_of_top' ?_ _
    rw [A.mul_inf he hc (Or.inl g1) (by omega) hk.ne, g2, neg_of_key_neg hk]; simp

/-- As `mul_lo_aux` for a quotient by an interval on one side of zero. -/
lemma div_lo_aux {e c d : Fl} {x y : ℝ} (he : ¬ e.nan) (hc : ¬ c.nan) (hd : ¬ d.nan)
    (hs : 0 < c.key ∨ d.key < 0)
    (h1 : 0 < y → e.val ≤ x) (h2 : y < 0 → (x : EReal) ≤ e.val) (hcy : c.val ≤ y)
    (hyd : (y : EReal) ≤ d.val) :
    (down (A.div e c)).val ≤ ((x / y : ℝ) : EReal) ∨
      (down (A.div e d)).val ≤ ((x / y : ℝ) : EReal) := by
  have hI := INF_pos
  have zero_le : ∀ {p : Fl} {z : ℝ}, p.key = 0 → 0 ≤ z → (down p).val ≤ (z : EReal) := by
    intro p z hp hz
    have hf : p.fin := fin_iff_key.2 (by omega)
    refine (down_le (not_nan_of_fin hf)).trans ?_
    rw [val_of_fin hf, (r_zero_iff hf).2 hp]; exact_mod_cast hz
  rcases hs with hs | hs
  · -- divisor positive
    obtain ⟨hcf, hcr⟩ : c.fin ∧ c.r ≤ y := by
      rcases lo_cases hc hcy with h | h
      · exact h
      · omega
    have hc0 := (r_pos_iff hcf).2 hs
    have hy : 0 < y := hc0.trans_le hcr
    have hx := h1 hy
    rcases lo_cases he hx with ⟨hf, hx⟩ | hf
    · have hq : e.r / y ≤ x / y := by gcongr
      rcases le_or_gt 0 e.r with h0 | h0
      · right
        rcases hi_cases hd hyd with ⟨h3, h4⟩ | h3
        · have hd0 : 0 < d.r := hy.trans_le h4
          refine (down_le_of_rounds (A.div_fin hf h3 ((r_pos_iff h3).1 hd0).ne')).trans
            (EReal.coe_le_coe_iff.2 (le_trans ?_ hq))
          gcongr
        · exact zero_le (A.div_by_inf hf (of_key_top h3).1) ((div_nonneg h0 hy.le).trans hq)
      · left
        refine (down_le_of_rounds (A.div_fin hf hcf hs.ne')).trans
          (EReal.coe_le_coe_iff.2 (le_trans ?_ hq))
        rw [div_le_div_iff₀ hc0 hy]; nlinarith
    · left
      obtain ⟨g1, g2, -, -⟩ := of_key_bot hf
      refine down_of_bot ?_ _
      rw [A.div_inf g1 hcf hs.ne', g2, neg_of_key_pos hs]; simp
  · -- divisor negative
    obtain ⟨hdf, hdr⟩ : d.fin ∧ y ≤ d.r := by
      rcases hi_cases hd hyd with h | h
      · exact h
      · omega
    have hd0 := (r_neg_iff hdf).2 hs
    have hy : y < 0 := hdr.trans_lt hd0
    have hx := h2 hy
    rcases hi_cases he hx with ⟨hf, hx⟩ | hf
    · have hq : e.r / y ≤ x / y := div_le_div_of_nonpos_of_le hy.le hx
      rcases le_or_gt e.r 0 with h0 | h0
      · left
        rcases lo_cases hc hcy with ⟨h3, h4⟩ | h3
        · have hc0 : c.r < 0 := h4.trans_lt hy
          refine (down_le_of_rounds (A.div_fin hf h3 ((r_neg_iff h3).1 hc0).ne)).trans
            (EReal.coe_le_coe_iff.2 (le_trans ?_ hq))
          rw [div_le_div_right_of_neg' hc0 hy]; nlinarith
        · exact zero_le (A.div_by_inf hf (of_key_bot h3).1)
            ((div_nonneg_of_nonpos h0 hy.le).trans hq)
      · right
        refine (down_le_of_rounds (A.div_fin hf hdf hs.ne)).trans
          (EReal.coe_le_coe_iff.2 (le_trans ?_ hq))
        rw [div_le_div_right_of_neg' hd0 hy]; nlinarith
    · right
      obtain ⟨g1, g2, -, -⟩ := of_key_top hf
      refine down_of_bot ?_ _
      rw [A.div_inf g1 hdf hs.ne, g2, neg_of_key_neg hs]; simp

lemma div_hi_aux {e c d : Fl} {x y : ℝ} (he : ¬ e.nan) (hc : ¬ c.nan) (hd : ¬ d.nan)
    (hs : 0 < c.key ∨ d.key < 0)
    (h1 : 0 < y → (x : EReal) ≤ e.val) (h2 : y < 0 → e.val ≤ x) (hcy : c.val ≤ y)
    (hyd : (y : EReal) ≤ d.val) :
    ((x / y : ℝ) : EReal) ≤ (up (A.div e c)).val ∨
      ((x / y : ℝ) : EReal) ≤ (up (A.div e d)).val := by
  have hI := INF_pos
  have zero_ge : ∀ {p : Fl} {z : ℝ}, p.key = 0 → z ≤ 0 → (z : EReal) ≤ (up p).val := by
    intro p z hp hz
    have hf : p.fin := fin_iff_key.2 (by omega)
    refine le_trans ?_ (le_up (not_nan_of_fin hf))
    rw [val_of_fin hf, (r_zero_iff hf).2 hp]; exact_mod_cast hz
  rcases hs with hs | hs
  · obtain ⟨hcf, hcr⟩ : c.fin ∧ c.r ≤ y := by
      rcases lo_cases hc hcy with h | h
      · exact h
      · omega
    have hc0 := (r_pos_iff hcf).2 hs
    have hy : 0 < y := hc0.trans_le hcr
    have hx := h1 hy
    rcases hi_cases he hx with ⟨hf, hx⟩ | hf
    · have hq : x / y ≤ e.r / y := by gcongr
      rcases le_or_gt e.r 0 with h0 | h0
      · right
        rcases hi_cases hd hyd with ⟨h3, h4⟩ | h3
        · have hd0 : 0 < d.r := hy.trans_le h4
          refine (EReal.coe_le_coe_iff.2 (hq.trans ?_)).trans
            (le_up_of_rounds (A.div_fin hf h3 ((r_pos_iff h3).1 hd0).ne'))
          rw [div_le_div_iff₀ hy hd0]; nlinarith
        · exact zero_ge (A.div_by_inf hf (of_key_top h3).1)
            (hq.trans (div_nonpos_of_nonpos_of_nonneg h0 hy.le))
      · left
        refine (EReal.coe_le_coe_iff.2 (hq.trans ?_)).trans
          (le_up_of_rounds (A.div_fin hf hcf hs.ne'))
        gcongr
    · left
      obtain ⟨g1, g2, -, -⟩ := of_key_top hf
      refine up_of_top' ?_ _
      rw [A.div_inf g1 hcf hs.ne', g2, neg_of_key_pos hs]; simp
  · obtain ⟨hdf, hdr⟩ : d.fin ∧ y ≤ d.r := by
      rcases hi_cases hd hyd with h | h
      · exact h
      · omega
    have hd0 := (r_neg_iff hdf).2 hs
    have hy : y < 0 := hdr.trans_lt hd0
    have hx := h2 hy
    rcases lo_cases he hx with ⟨hf, hx⟩ | hf
    · have hq : x / y ≤ e.r / y := div_le_div_of_nonpos_of_le hy.le hx
      rcases le_or_gt 0 e.r with h0 | h0
      · left
        rcases lo_cases hc hcy with ⟨h3, h4⟩ | h3
        · have hc0 : c.r < 0 := h4.trans_lt hy
          refine (EReal.coe_le_coe_iff.2 (hq.trans ?_)).trans
            (le_up_of_rounds (A.div_fin hf h3 ((r_neg_iff h3).1 hc0).ne))
          rw [div_le_div_right_of_neg' hy hc0]; nlinarith
        · exact zero_ge (A.div_by_inf hf (of_key_bot h3).1)
            (hq.trans (div_nonpos_of_nonneg_of_nonpos h0 hy.le))
      · right
        refine (EReal.coe_le_coe_iff.2 (hq.trans ?_)).trans
          (le_up_of_rounds (A.div_fin hf hdf hs.ne))
        rw [div_le_div_right_of_neg' hy hd0]; nlinarith
    · right
      obtain ⟨g1, g2, -, -⟩ := of_key_bot hf
      refine up_of_top' ?_ _
      rw [A.div_inf g1 hdf hs.ne, g2, neg_of_key_neg hs]; simp

/-- The hypothesis can be met: a round-to-nearest unit exists. -/
theorem exists_arith : Nonempty Arith := by
  classical
  choose f hf using exists_rounds
  have nf : ∀ {a : Fl}, a.inf → ¬ a.fin := fun h => by simp only [inf, fin] at *; omega
  have hI := INF_pos
  refine ⟨{
    add := fun a b => if a.fin ∧ b.fin then f (a.r + b.r) else if a.inf then a else b
    mul := fun a b => if a.fin ∧ b.fin then f (a.r * b.r) else
      if a.key = 0 ∨ b.key = 0 then ⟨false, INF + 1⟩ else ⟨a.neg != b.neg, INF⟩
    div := fun a b => if a.fin ∧ b.fin then f (a.r / b.r) else
      if a.fin then ⟨false, 0⟩ else ⟨a.neg != b.neg, INF⟩
    sqrt := fun a => if a.fin then f √a.r else a
    add_fin := ?_, add_inf := ?_, mul_fin := ?_, mul_inf := ?_, mul_nan := ?_, div_fin := ?_
    div_by_inf := ?_, div_inf := ?_, sqrt_fin := ?_, sqrt_inf := ?_ }⟩
  · intro a b ha hb; simp only [ha, hb, and_self, ite_true]; exact hf _
  · intro a b _ _ ha hb
    have h1 := nf ha
    by_cases h2 : b.inf
    · have := hb h2
      simp only [h1, ha, h2, false_and, and_false, ite_false, ite_true, true_and]
      simp only [inf] at ha h2
      simp only [key, this, ha, h2]
    · simp [h1, ha, h2]
  · intro a b ha hb; simp only [ha, hb, and_self, ite_true]; exact hf _
  · intro a b _ _ h ha hb
    have h1 : ¬ (a.fin ∧ b.fin) := fun h2 => h.elim (fun h => nf h h2.1) (fun h => nf h h2.2)
    simp only [h1, ha, hb, or_self, ite_false]
    cases a.neg <;> cases b.neg <;> simp [key]
  · intro a b h
    have h1 : ¬ (a.fin ∧ b.fin) := fun h2 =>
      h.elim (fun h => nf h.1 h2.1) (fun h => nf h.2 h2.2)
    have h2 : a.key = 0 ∨ b.key = 0 := h.elim (fun h => Or.inr h.2) (fun h => Or.inl h.1)
    simp only [h1, h2, ite_false, ite_true, nan]; omega
  · intro a b ha hb _; simp only [ha, hb, and_self, ite_true]; exact hf _
  · intro a b ha hb; simp [ha, nf hb, key]
  · intro a b ha hb _
    simp only [nf ha, false_and, ite_false, key]
    cases a.neg <;> cases b.neg <;> simp
  · intro a ha _; simp only [ha, ite_true]; exact hf _
  · intro a ha; simp [nf (of_key_top ha).1, ha]

end Arith

/-! ### `Interval` -/

/-- `Interval { lo, hi }`. -/
structure Ivl where
  /-- lower end -/
  lo : Fl
  /-- upper end -/
  hi : Fl

namespace Ivl

/-- `x` is in the interval. -/
def Mem (I : Ivl) (x : ℝ) : Prop :=
  ¬ I.lo.nan ∧ ¬ I.hi.nan ∧ I.lo.val ≤ x ∧ (x : EReal) ≤ I.hi.val

instance : Membership ℝ Ivl := ⟨Mem⟩

/-- `Interval::ENTIRE`. -/
def entire : Ivl := ⟨⟨true, INF⟩, ⟨false, INF⟩⟩

lemma mem_entire (x : ℝ) : x ∈ entire := by
  have hI := INF_pos
  have h1 := of_key_bot (x := ⟨true, INF⟩) (by simp [key])
  have h2 := of_key_top (x := ⟨false, INF⟩) (by simp [key])
  exact ⟨h1.2.2.1, h2.2.2.1, by rw [show entire.lo = ⟨true, INF⟩ from rfl, h1.2.2.2]; exact bot_le,
    by rw [show entire.hi = ⟨false, INF⟩ from rfl, h2.2.2.2]; exact le_top⟩

open Classical in
/-- `Interval::new`. -/
noncomputable def new (lo hi : Fl) : Ivl :=
  if lo.nan ∨ hi.nan ∨ hi.val < lo.val then entire else ⟨lo, hi⟩

lemma mem_new {lo hi : Fl} {x : ℝ}
    (h : ¬ lo.nan → ¬ hi.nan → lo.val ≤ x ∧ (x : EReal) ≤ hi.val) : x ∈ new lo hi := by
  unfold new
  split
  · exact mem_entire x
  · rename_i hc
    push Not at hc
    exact ⟨hc.1, hc.2.1, h hc.1 hc.2.1⟩

/-- `Interval::point`. -/
noncomputable def point (x : Fl) : Ivl := new x x

lemma mem_point {x : Fl} (hx : x.fin) : x.r ∈ point x :=
  mem_new fun _ _ => by rw [val_of_fin hx]; exact ⟨le_rfl, le_rfl⟩

variable (A : Arith)

/-- `Add for Interval`. -/
noncomputable def add (I J : Ivl) : Ivl := new (down (A.add I.lo J.lo)) (up (A.add I.hi J.hi))

/-- `Neg for Interval`. -/
noncomputable def neg (I : Ivl) : Ivl := new I.hi.opp I.lo.opp

/-- `Sub for Interval`. -/
noncomputable def sub (I J : Ivl) : Ivl :=
  new (down (A.add I.lo J.hi.opp)) (up (A.add I.hi J.lo.opp))

theorem mem_neg {I : Ivl} {x : ℝ} (hx : x ∈ I) : -x ∈ neg I :=
  mem_new fun _ _ => by
    rw [val_opp, val_opp, EReal.coe_neg]
    exact ⟨EReal.neg_le_neg_iff.2 hx.2.2.2, EReal.neg_le_neg_iff.2 hx.2.2.1⟩

theorem mem_add {I J : Ivl} {x y : ℝ} (hx : x ∈ I) (hy : y ∈ J) : x + y ∈ add A I J :=
  mem_new fun _ _ => ⟨A.add_lo hx.1 hy.1 hx.2.2.1 hy.2.2.1,
    A.add_hi hx.2.1 hy.2.1 hx.2.2.2 hy.2.2.2⟩

theorem mem_sub {I J : Ivl} {x y : ℝ} (hx : x ∈ I) (hy : y ∈ J) : x - y ∈ sub A I J := by
  rw [sub_eq_add_neg]
  refine mem_new fun _ _ => ⟨A.add_lo hx.1 (by rw [nan_opp]; exact hy.2.1) hx.2.2.1 ?_,
    A.add_hi hx.2.1 (by rw [nan_opp]; exact hy.1) hx.2.2.2 ?_⟩
  · rw [val_opp, EReal.coe_neg]; exact EReal.neg_le_neg_iff.2 hy.2.2.2
  · rw [val_opp, EReal.coe_neg]; exact EReal.neg_le_neg_iff.2 hy.2.2.1

open Classical in
/-- `f64::min` on numbers. -/
noncomputable def fmin (a b : Fl) : Fl := if a.val ≤ b.val then a else b

open Classical in
/-- `f64::max` on numbers. -/
noncomputable def fmax (a b : Fl) : Fl := if a.val ≤ b.val then b else a

lemma foldl_fmin (l : List Fl) (i : Fl) (hi : ¬ i.nan) (hl : ∀ p ∈ l, ¬ p.nan) :
    ¬ (l.foldl fmin i).nan ∧ (l.foldl fmin i).val ≤ i.val ∧ ∀ p ∈ l, (l.foldl fmin i).val ≤ p.val := by
  induction l generalizing i with
  | nil => exact ⟨hi, le_rfl, by simp⟩
  | cons q l ih =>
    have hq := hl q (by simp)
    have h1 : ¬ (fmin i q).nan := by unfold fmin; split <;> assumption
    have h2 : (fmin i q).val ≤ i.val ∧ (fmin i q).val ≤ q.val := by
      unfold fmin; split
      · exact ⟨le_rfl, by assumption⟩
      · rename_i h; exact ⟨(not_le.1 h).le, le_rfl⟩
    obtain ⟨g1, g2, g3⟩ := ih (fmin i q) h1 (fun p hp => hl p (by simp [hp]))
    refine ⟨g1, g2.trans h2.1, fun p hp => ?_⟩
    rcases List.mem_cons.1 hp with rfl | hp
    · exact g2.trans h2.2
    · exact g3 p hp

lemma foldl_fmax (l : List Fl) (i : Fl) (hi : ¬ i.nan) (hl : ∀ p ∈ l, ¬ p.nan) :
    ¬ (l.foldl fmax i).nan ∧ i.val ≤ (l.foldl fmax i).val ∧ ∀ p ∈ l, p.val ≤ (l.foldl fmax i).val := by
  induction l generalizing i with
  | nil => exact ⟨hi, le_rfl, by simp⟩
  | cons q l ih =>
    have hq := hl q (by simp)
    have h1 : ¬ (fmax i q).nan := by unfold fmax; split <;> assumption
    have h2 : i.val ≤ (fmax i q).val ∧ q.val ≤ (fmax i q).val := by
      unfold fmax; split
      · exact ⟨by assumption, le_rfl⟩
      · rename_i h; exact ⟨le_rfl, (not_le.1 h).le⟩
    obtain ⟨g1, g2, g3⟩ := ih (fmax i q) h1 (fun p hp => hl p (by simp [hp]))
    refine ⟨g1, h2.1.trans g2, fun p hp => ?_⟩
    rcases List.mem_cons.1 hp with rfl | hp
    · exact h2.2.trans g2
    · exact g3 p hp

open Classical in
/-- What `Mul` and `Div` do with their four corner values. -/
noncomputable def corners (p : List Fl) : Ivl :=
  if ∃ x ∈ p, x.nan then entire
  else new (down (p.foldl fmin ⟨false, INF⟩)) (up (p.foldl fmax ⟨true, INF⟩))

lemma mem_corners {p : List Fl} {z : ℝ}
    (hl : (∀ q ∈ p, ¬ q.nan) → ∃ q ∈ p, (down q).val ≤ (z : EReal))
    (hh : (∀ q ∈ p, ¬ q.nan) → ∃ q ∈ p, (z : EReal) ≤ (up q).val) : z ∈ corners p := by
  unfold corners
  split
  · exact mem_entire z
  · rename_i hc
    push Not at hc
    obtain ⟨q, hq, hq'⟩ := hl hc
    obtain ⟨s, hs, hs'⟩ := hh hc
    have h1 := foldl_fmin p ⟨false, INF⟩ (by simp [nan]) hc
    have h2 := foldl_fmax p ⟨true, INF⟩ (by simp [nan]) hc
    exact mem_new fun _ _ => ⟨(down_mono h1.1 (hc q hq) (h1.2.2 q hq)).trans hq',
      hs'.trans (up_mono (hc s hs) h2.1 (h2.2.2 s hs))⟩

/-- `Mul for Interval`. -/
noncomputable def mul (I J : Ivl) : Ivl :=
  corners [A.mul I.lo J.lo, A.mul I.lo J.hi, A.mul I.hi J.lo, A.mul I.hi J.hi]

open Classical in
/-- `Div for Interval`. -/
noncomputable def div (I J : Ivl) : Ivl :=
  if J.lo.val ≤ 0 ∧ 0 ≤ J.hi.val then entire
  else corners [A.div I.lo J.lo, A.div I.lo J.hi, A.div I.hi J.lo, A.div I.hi J.hi]

theorem mem_mul {I J : Ivl} {x y : ℝ} (hx : x ∈ I) (hy : y ∈ J) : x * y ∈ mul A I J := by
  obtain ⟨a1, a2, a3, a4⟩ := hx
  obtain ⟨b1, b2, b3, b4⟩ := hy
  refine mem_corners (fun hn => ?_) (fun hn => ?_) <;>
    simp only [List.mem_cons, List.not_mem_nil, or_false, forall_eq_or_imp, forall_eq] at hn <;>
    obtain ⟨n1, n2, n3, n4⟩ := hn <;>
    simp only [List.mem_cons, List.not_mem_nil, or_false, exists_eq_or_imp, exists_eq_left]
  · rcases le_or_gt 0 y with h | h
    · rcases A.mul_lo_aux a1 b1 b2 (fun _ => a3) (fun h' => absurd h (not_le.2 h')) b3 b4 n1 n2 with
        h | h <;> tauto
    · rcases A.mul_lo_aux a2 b1 b2 (fun h' => absurd h (not_lt.2 h')) (fun _ => a4) b3 b4 n3 n4 with
        h | h <;> tauto
  · rcases le_or_gt 0 y with h | h
    · rcases A.mul_hi_aux a2 b1 b2 (fun _ => a4) (fun h' => absurd h (not_le.2 h')) b3 b4 n4 with
        h | h <;> tauto
    · rcases A.mul_hi_aux a1 b1 b2 (fun h' => absurd h (not_lt.2 h')) (fun _ => a3) b3 b4 n2 with
        h | h <;> tauto

lemma fin_zero : (⟨false, 0⟩ : Fl).fin := INF_pos

lemma val_zero : (⟨false, 0⟩ : Fl).val = 0 := by
  rw [val_of_fin fin_zero]; simp [r, units_zero]

lemma val_pos_iff {x : Fl} (hx : ¬ x.nan) : 0 < x.val ↔ 0 < x.key := by
  rw [← val_zero, val_lt_iff (not_nan_of_fin fin_zero) hx]; simp [key]

lemma val_neg_iff {x : Fl} (hx : ¬ x.nan) : x.val < 0 ↔ x.key < 0 := by
  rw [← val_zero, val_lt_iff hx (not_nan_of_fin fin_zero)]; simp [key]

theorem mem_div {I J : Ivl} {x y : ℝ} (hx : x ∈ I) (hy : y ∈ J) : x / y ∈ div A I J := by
  obtain ⟨a1, a2, a3, a4⟩ := hx
  obtain ⟨b1, b2, b3, b4⟩ := hy
  unfold div
  split
  · exact mem_entire _
  rename_i h0
  have hs : 0 < J.lo.key ∨ J.hi.key < 0 := by
    rw [← val_pos_iff b1, ← val_neg_iff b2]
    by_contra hc; push Not at hc; exact h0 hc
  have hy0 : y ≠ 0 := by
    rintro rfl; exact h0 ⟨by simpa using b3, by simpa using b4⟩
  refine mem_corners (fun _ => ?_) (fun _ => ?_) <;>
    simp only [List.mem_cons, List.not_mem_nil, or_false, exists_eq_or_imp, exists_eq_left]
  · rcases lt_or_gt_of_ne hy0 with h | h
    · rcases A.div_lo_aux a2 b1 b2 hs (fun h' => absurd h h'.not_gt) (fun _ => a4) b3 b4 with
        h | h <;> tauto
    · rcases A.div_lo_aux a1 b1 b2 hs (fun _ => a3) (fun h' => absurd h h'.not_gt) b3 b4 with
        h | h <;> tauto
  · rcases lt_or_gt_of_ne hy0 with h | h
    · rcases A.div_hi_aux a1 b1 b2 hs (fun h' => absurd h h'.not_gt) (fun _ => a3) b3 b4 with
        h | h <;> tauto
    · rcases A.div_hi_aux a2 b1 b2 hs (fun _ => a4) (fun h' => absurd h h'.not_gt) b3 b4 with
        h | h <;> tauto

open Classical in
/-- `Interval::sqrt`. -/
noncomputable def sqrt (I : Ivl) : Ivl :=
  if I.hi.val < 0 ∨ I.lo.nan then entire
  else new (if I.lo.val ≤ 0 then ⟨false, 0⟩ else fmax (down (A.sqrt I.lo)) ⟨false, 0⟩)
    (up (A.sqrt I.hi))

/-- The root of a negative number is `0` here (Mathlib's convention), so the lower end `0` that the code
puts in for a negative one is covered by the same statement. -/
theorem mem_sqrt {I : Ivl} {x : ℝ} (hx : x ∈ I) : √x ∈ sqrt A I := by
  obtain ⟨a1, a2, a3, a4⟩ := hx
  unfold sqrt
  split
  · exact mem_entire _
  rename_i h0
  push Not at h0
  have hk : 0 ≤ I.hi.key := not_lt.1 (fun h => h0.1.not_gt ((val_neg_iff a2).2 h))
  refine mem_new fun _ _ => ⟨?_, ?_⟩
  · split
    · rw [val_zero]; exact_mod_cast Real.sqrt_nonneg x
    · rename_i h1
      have hk1 : 0 < I.lo.key := (val_pos_iff a1).1 (not_le.1 h1)
      unfold fmax; split
      · rw [val_zero]; exact_mod_cast Real.sqrt_nonneg x
      · rcases lo_cases a1 a3 with ⟨h2, h3⟩ | h2
        · exact (down_le_of_rounds (A.sqrt_fin h2 hk1.le)).trans
            (EReal.coe_le_coe_iff.2 (Real.sqrt_le_sqrt h3))
        · omega
  · rcases hi_cases a2 a4 with ⟨h2, h3⟩ | h2
    · exact (EReal.coe_le_coe_iff.2 (Real.sqrt_le_sqrt h3)).trans
        (le_up_of_rounds (A.sqrt_fin h2 hk))
    · exact up_of_top' (A.sqrt_inf h2) _

/-- `Interval::powi`, `k ≥ 1`. -/
noncomputable def powi (I : Ivl) : ℕ → Ivl
  | 0 | 1 => I
  | k + 2 => mul A (powi I (k + 1)) I

theorem mem_powi {I : Ivl} {x : ℝ} (hx : x ∈ I) : ∀ k, 1 ≤ k → x ^ k ∈ powi A I k
  | 1, _ => by simpa [powi] using hx
  | k + 2, _ => by
    rw [pow_succ]; exact mem_mul A (mem_powi hx (k + 1) (by omega)) hx

/-- `Interval::hull`. -/
noncomputable def hull (I J : Ivl) : Ivl := new (fmin I.lo J.lo) (fmax I.hi J.hi)

theorem mem_hull {I J : Ivl} {x : ℝ} (hx : x ∈ I ∨ x ∈ J) : x ∈ hull I J := by
  refine mem_new fun _ _ => ?_
  have h1 : ∀ a b : Fl, (fmin a b).val ≤ a.val ∧ (fmin a b).val ≤ b.val := fun a b => by
    unfold fmin; split
    · exact ⟨le_rfl, by assumption⟩
    · rename_i h; exact ⟨(not_le.1 h).le, le_rfl⟩
  have h2 : ∀ a b : Fl, a.val ≤ (fmax a b).val ∧ b.val ≤ (fmax a b).val := fun a b => by
    unfold fmax; split
    · exact ⟨by assumption, le_rfl⟩
    · rename_i h; exact ⟨le_rfl, (not_le.1 h).le⟩
  rcases hx with hx | hx
  · exact ⟨(h1 _ _).1.trans hx.2.2.1, hx.2.2.2.trans (h2 _ _).1⟩
  · exact ⟨(h1 _ _).2.trans hx.2.2.1, hx.2.2.2.trans (h2 _ _).2⟩

/-! ### Two constants -/

/-- The real behind a pattern whose exponent field is `e + 1`. -/
lemma r_normal {e f : ℕ} (hf : f < 2 ^ 52) :
    (⟨false, (e + 1) * 2 ^ 52 + f⟩ : Fl).r = (2 ^ 52 + f : ℕ) * (2 ^ e * ulp0) := by
  have h1 : ((e + 1) * 2 ^ 52 + f) / 2 ^ 52 = e + 1 := by omega
  have h2 : ((e + 1) * 2 ^ 52 + f) % 2 ^ 52 = f := by omega
  have h3 : ¬ ((e + 1) * 2 ^ 52 + f < 2 ^ 52) := by omega
  simp only [r, units, h1, h2, h3, ite_false, Bool.false_eq_true, Nat.add_sub_cancel]
  push_cast; ring

lemma two_pow_ulp0 {e k : ℕ} (h : e + k = 1074) : (2 : ℝ) ^ e * ulp0 = (2 ^ k)⁻¹ := by
  have : tinyExp = e + k := by unfold tinyExp; exact h.symm
  unfold ulp0; rw [this, pow_add]
  have h1 : (2 : ℝ) ^ e ≠ 0 := by positivity
  have h2 : (2 : ℝ) ^ k ≠ 0 := by positivity
  field_simp

/-- `core::f64::consts::PI`, bits `0x400921FB54442D18`. -/
def piBits : ℕ := (1023 + 1) * 2 ^ 52 + 0x921FB54442D18

/-- `Interval::pi`. -/
noncomputable def pi : Ivl := new ⟨false, piBits⟩ (up ⟨false, piBits⟩)

/-- **`π` is in it**: the constant lies just below `π` and the next float above. -/
theorem mem_pi : Real.pi ∈ pi := by
  have hI : piBits + 1 < INF := by norm_num [INF, piBits]
  have hu : up ⟨false, piBits⟩ = ⟨false, piBits + 1⟩ := by
    have h1 : ¬ (INF < piBits ∨ (false = false ∧ piBits = INF)) := by omega
    have h2 : piBits ≠ 0 := by norm_num [piBits]
    unfold up
    rw [ite_eq_right h1, ite_eq_right h2]; rfl
  have r1 : (⟨false, piBits⟩ : Fl).r = 7074237752028440 / 2 ^ 51 := by
    rw [piBits, r_normal (by norm_num), two_pow_ulp0 (k := 51) (by norm_num)]; norm_num
  have r2 : (⟨false, piBits + 1⟩ : Fl).r = 7074237752028441 / 2 ^ 51 := by
    rw [piBits, Nat.add_assoc, r_normal (by norm_num), two_pow_ulp0 (k := 51) (by norm_num)]
    norm_num
  refine mem_new fun _ _ => ?_
  rw [hu, val_of_fin (by simp only [fin]; omega), val_of_fin (by simp only [fin]; omega),
    EReal.coe_le_coe_iff, EReal.coe_le_coe_iff, r1, r2]
  have h1 := Real.pi_gt_d20
  have h2 := Real.pi_lt_d20
  constructor
  · refine le_trans ?_ h1.le; norm_num
  · refine h2.le.trans ?_; norm_num

/-- `m = 1 + 2^-52`, the float after `1`. -/
def mEx : Fl := ⟨false, (1022 + 1) * 2 ^ 52 + 1⟩

lemma mEx_r : mEx.r = (2 ^ 52 + 1) / 2 ^ 52 := by
  rw [mEx, r_normal (by norm_num), two_pow_ulp0 (k := 52) (by norm_num)]; norm_num

/-- `3 (1 + 2^-52)` is not a float: it needs 54 bits. -/
lemma three_mul_not_float (y : Fl) : y.r ≠ 3 * mEx.r := by
  intro h
  obtain ⟨e, hm⟩ : ∃ e, mEx.r = ((2 ^ 52 + 1 : ℕ) : ℝ) * (2 ^ e * ulp0) :=
    ⟨1022, by rw [mEx, r_normal (by norm_num)]⟩
  have hu := ulp0_pos
  have key : (units y.n : ℝ) = 3 * (2 ^ 52 + 1 : ℕ) * 2 ^ e := by
    have hpos : 0 < y.r := by
      rw [h, mEx_r]; positivity
    rw [hm] at h
    unfold r at h hpos
    split at h
    · rename_i hs
      rw [ite_eq_left hs] at hpos
      have : (0 : ℝ) ≤ units y.n * ulp0 := by positivity
      linarith
    · generalize (2 : ℝ) ^ e = q at h ⊢
      have h' : (units y.n : ℝ) * ulp0 = (3 * (2 ^ 52 + 1 : ℕ) * q) * ulp0 := by linarith
      exact mul_right_cancel₀ hu.ne' h'
  have keyN : units y.n = 3 * (2 ^ 52 + 1) * 2 ^ e := by exact_mod_cast key
  unfold units at keyN
  split at keyN
  · have : 1 ≤ 2 ^ e := Nat.one_le_two_pow
    nlinarith
  · generalize y.n / 2 ^ 52 - 1 = k at keyN
    have hlt : y.n % 2 ^ 52 < 2 ^ 52 := Nat.mod_lt _ (by positivity)
    generalize y.n % 2 ^ 52 = f at keyN hlt
    have hd : 3 * (2 ^ 52 + 1) ∣ (2 ^ 52 + f) * 2 ^ k := ⟨2 ^ e, keyN⟩
    have hc : Nat.Coprime (3 * (2 ^ 52 + 1)) (2 ^ k) :=
      Nat.Coprime.pow_right k (by decide)
    have := Nat.le_of_dvd (by omega) (hc.dvd_of_dvd_mul_right hd)
    omega

/-- **The interval at a rounded product need not hold the product.** `leg_from_periapsis` takes
`p(3.0 * m)` for `3m`; for `m = 1 + 2^-52` that interval is one float, and `3m` is not a float. -/
theorem three_mul_not_mem {three : Fl} (h3 : three.fin) (h3r : three.r = 3) :
    3 * mEx.r ∉ point (A.mul three mEx) := by
  have hm : mEx.fin := by norm_num [mEx, fin, INF]
  have hr := A.mul_fin h3 hm
  rw [h3r] at hr
  intro hc
  have hI := INF_pos
  obtain ⟨h1, h2, h3', h4⟩ := hr
  -- the product is far from overflow, so the rounded one is finite
  have hf : (A.mul three mEx).fin := by
    have hbig : (4 : ℝ) ≤ (⟨false, INF - 1⟩ : Fl).r := by
      have e4 : (⟨false, (1024 + 1) * 2 ^ 52 + 0⟩ : Fl).r = 4 := by
        rw [r_normal (by norm_num), two_pow_ulp0 (k := 50) (by norm_num)]; norm_num
      rw [← e4, ← EReal.coe_le_coe_iff, ← val_of_fin (by norm_num [fin, INF]),
        ← val_of_fin (by simp only [fin]; omega), val_le_iff (by norm_num [nan, INF])
        (by simp only [nan]; omega)]
      norm_num [key, INF]
    rcases fin_or h1 with h | h | h
    · exact h
    · have := h3' h; rw [mEx_r] at this; norm_num at this hbig; linarith
    · have := h4 h; rw [mEx_r] at this; norm_num at this hbig; linarith
  obtain ⟨-, -, c1, c2⟩ := hc
  have hp : point (A.mul three mEx) = ⟨A.mul three mEx, A.mul three mEx⟩ := by
    unfold point new
    rw [ite_eq_right]
    push Not; exact ⟨h1, h1, le_rfl⟩
  rw [hp] at c1 c2
  simp only [val_of_fin hf, EReal.coe_le_coe_iff] at c1 c2
  exact three_mul_not_float _ (le_antisymm c1 c2)

/-- Multiplying as intervals does hold it, whatever `m`. -/
theorem three_mul_mem {three m : Fl} (h3 : three.fin) (h3r : three.r = 3) (hm : m.fin) :
    3 * m.r ∈ mul A (point three) (point m) := by
  rw [← h3r]; exact mem_mul A (mem_point h3) (mem_point hm)

end Ivl

end GRKitChecks.Interval
