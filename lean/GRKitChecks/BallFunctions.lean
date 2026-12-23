/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.BallTools
import Mathlib.Analysis.SpecialFunctions.Complex.Arctan
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-!
# `exp`, `ln`, `sin`, `cos`, `atan` and `π` of a ball (GRKit `grkit-prec`)

Each function reduces its argument, sums a power series until a term is small, and adds to the radius a bound on what
is left. The theorems say that the ball returned holds the value for every point of the ball given, whatever the test
that stops the sum decides, because the bound is taken from the last term used and not from the test.

* `loop_spec` : the summation; `tail_half` : what is left is at most the last power used.
* `mem_exp`, `mem_ln`, `mem_sinCos`, `mem_atan`, `mem_pi`.

The reduction uses a whole number `k` found in `f64`. Only that the reduced argument is at most 1 is used of it.
-/

namespace GRKitChecks.Balls.Ball

open Real Finset Mag

variable {P : ℕ}

/-! ### Summing a series -/

/-- The loop all the functions share: next power, add its term, stop when the test says so -/
def loop (P : ℕ) (nx pc : ℕ → Ball → Ball) (stop : Ball → Bool) : ℕ → ℕ → Ball → Ball → Ball × Ball
  | 0, _, s, t => (s, t)
  | n + 1, j, s, t =>
    let t' := nx j t
    let s' := add P s (pc j t')
    if stop t' = true then (s', t') else loop P nx pc stop n (j + 1) s' t'

theorem loop_spec {u a : ℕ → ℝ} {nx pc : ℕ → Ball → Ball} {stop : Ball → Bool} {N : ℕ}
    (hnx : ∀ j t, 1 ≤ j → j < N → WF P t → u (j - 1) ∈ t → WF P (nx j t) ∧ u j ∈ nx j t)
    (hpc : ∀ j t, 1 ≤ j → j < N → WF P t → u j ∈ t → WF P (pc j t) ∧ a j ∈ pc j t ∧ (t.nan = true → (pc j t).nan = true)) :
    ∀ n j s t, 1 ≤ j → j + n + 1 ≤ N → WF P s → WF P t → ∑ i ∈ range j, a i ∈ s → u (j - 1) ∈ t →
      ∃ J, j ≤ J ∧ ((∀ b, stop b = false) → J = j + n) ∧ WF P (loop P nx pc stop (n + 1) j s t).1 ∧
        WF P (loop P nx pc stop (n + 1) j s t).2 ∧ ∑ i ∈ range (J + 1), a i ∈ (loop P nx pc stop (n + 1) j s t).1 ∧
        u J ∈ (loop P nx pc stop (n + 1) j s t).2 ∧
        ((loop P nx pc stop (n + 1) j s t).2.nan = true → (loop P nx pc stop (n + 1) j s t).1.nan = true) := by
  intro n
  induction n with
  | zero =>
    intro j s t hj hN hs ht h1 h2
    obtain ⟨w1, m1⟩ := hnx j t hj (by omega) ht h2
    obtain ⟨w2, m2, n2⟩ := hpc j _ hj (by omega) w1 m1
    have e : loop P nx pc stop 1 j s t = (add P s (pc j (nx j t)), nx j t) := by
      simp only [loop]; split <;> rfl
    simp only [zero_add, e]
    exact ⟨j, le_rfl, fun _ => rfl, add_wf hs w2, w1, by rw [sum_range_succ]; exact mem_add hs w2 h1 m2, m1,
      fun h => add_nan_right (n2 h)⟩
  | succ n ih =>
    intro j s t hj hN hs ht h1 h2
    obtain ⟨w1, m1⟩ := hnx j t hj (by omega) ht h2
    obtain ⟨w2, m2, n2⟩ := hpc j _ hj (by omega) w1 m1
    have m3 : ∑ i ∈ range (j + 1), a i ∈ add P s (pc j (nx j t)) := by rw [sum_range_succ]; exact mem_add hs w2 h1 m2
    rw [loop]
    by_cases hb : stop (nx j t) = true
    · rw [ite_eq_left hb]
      exact ⟨j, le_rfl, fun h => by rw [h] at hb; exact absurd hb (by simp), add_wf hs w2, w1, m3, m1,
        fun h => add_nan_right (n2 h)⟩
    · rw [ite_eq_right hb]
      obtain ⟨J, h3, h4, h5⟩ := ih (j + 1) _ _ (by omega) (by omega) (add_wf hs w2) w1 m3 (by simpa using m1)
      exact ⟨J, by omega, fun h => by rw [h4 h]; ring, h5⟩

lemma loop_nan {nx pc : ℕ → Ball → Ball} {stop : Ball → Bool} : ∀ n j s t, s.nan = true →
    (loop P nx pc stop n j s t).1.nan = true := by
  intro n
  induction n with
  | zero => intro j s t h; exact h
  | succ n ih =>
    intro j s t h
    rw [loop]
    split
    · exact add_nan_left h
    · exact ih _ _ _ (add_nan_left h)

/-- What is left of a series whose terms halve, from the last power on -/
theorem tail_half {a : ℕ → ℝ} {S c : ℝ} {J : ℕ} (h : HasSum a S) (hb : ∀ i, |a (J + 1 + i)| ≤ c * (1 / 2) ^ (i + 1)) :
    |S - ∑ i ∈ range (J + 1), a i| ≤ c := by
  have h1 : HasSum (fun i => a (i + (J + 1))) (S - ∑ i ∈ range (J + 1), a i) := (hasSum_nat_add_iff' (J + 1)).mpr h
  have h2 : HasSum (fun i : ℕ => c * (1 / 2 : ℝ) ^ (i + 1)) c := by
    have h := hasSum_geometric_two.mul_left (c / 2)
    rw [div_mul_cancel₀ c two_ne_zero] at h
    exact h.congr_fun fun i => by rw [pow_succ]; ring
  rw [← h1.tsum_eq, ← norm_eq_abs]
  exact tsum_of_norm_bounded h2 fun i => by rw [norm_eq_abs, add_comm i]; exact hb i

/-- The bound for powers that fall by a factor `q ≤ 1/2` from `u J` on -/
lemma halves {u a : ℕ → ℝ} {J : ℕ} (hu : ∀ i, J ≤ i → |u (i + 1)| ≤ |u i| / 2) (ha : ∀ i, |a i| ≤ |u i|) (i : ℕ) :
    |a (J + 1 + i)| ≤ |u J| * (1 / 2) ^ (i + 1) := by
  refine (ha _).trans ?_
  induction i with
  | zero => have := hu J le_rfl; simpa [div_eq_mul_inv] using this
  | succ i ih =>
    have := hu (J + 1 + i) (by omega)
    rw [show J + 1 + (i + 1) = J + 1 + i + 1 by ring, pow_succ]
    linarith

/-- Closing a loop: add the size of the last power to the radius -/
lemma close {s t : Ball} {S x y : ℝ} (hs : WF P s) (ht : WF P t) (h1 : x ∈ s) (h2 : y ∈ t)
    (hn : t.nan = true → s.nan = true) (h : |S - x| ≤ |y|) :
    S ∈ inflate s (absUp P t) ∧ WF P (inflate s (absUp P t)) := by
  refine ⟨mem_inflate hs (absUp_wf ht) h1 fun ns => h.trans (le_absUp ht ?_ h2), inflate_wf hs (absUp_wf ht)⟩
  by_contra hc
  rw [hn (by simpa using hc)] at ns; exact absurd ns (by simp)

/-! ### `exp` -/

lemma mem_one : (1 : ℝ) ∈ ofInt P 1 0 := by have := mem_ofInt (P := P) 1 0; simpa using this
lemma mem_int (n : ℤ) : (n : ℝ) ∈ ofInt P n 0 := by have := mem_ofInt (P := P) n 0; simpa using this

/-- The Taylor sum for `|y| ≤ 1` -/
def expSeries (P : ℕ) (stop : Ball → Bool) (y : Ball) : Ball :=
  let r := loop P (fun j t => divNat P (mul P t y) j) (fun _ t => t) stop 399 1 (ofInt P 1 0) (ofInt P 1 0)
  inflate r.1 (absUp P r.2)

theorem mem_expSeries (stop : Ball → Bool) {y : Ball} {x : ℝ} (hx : x ∈ y) (h1 : |x| ≤ 1) :
    exp x ∈ expSeries P stop y ∧ WF P (expSeries P stop y) := by
  have hstep : ∀ j : ℕ, 1 ≤ j → x ^ j / (j.factorial : ℝ) = x ^ (j - 1) / ((j - 1).factorial : ℝ) * x / j := fun j hj => by
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
    rw [Nat.add_sub_cancel, Nat.factorial_succ, pow_succ]; push_cast; field_simp
  obtain ⟨J, hJ, -, w1, w2, m1, m2, hn⟩ := loop_spec (P := P) (stop := stop) (N := 400)
    (u := fun j => x ^ j / (j.factorial : ℝ)) (a := fun j => x ^ j / (j.factorial : ℝ))
    (nx := fun j t => divNat P (mul P t y) j) (pc := fun _ t => t)
    (fun j t hj hN ht h => ⟨divNat_wf _ _, by
      rw [hstep j hj]; exact mem_divNat (by omega) (mem_mul h hx)⟩)
    (fun j t _ _ ht h => ⟨ht, h, fun h => h⟩) 398 1 (ofInt P 1 0) (ofInt P 1 0) le_rfl (by norm_num) (ofInt_wf _ _)
    (ofInt_wf _ _) (by simpa using mem_one) (by simpa using mem_one)
  have hS := NormedSpace.expSeries_div_hasSum_exp (𝔸 := ℝ) x
  rw [← congrFun Real.exp_eq_exp_ℝ x] at hS
  refine close w1 w2 m1 m2 hn (tail_half hS
    (halves (u := fun j => x ^ j / (j.factorial : ℝ)) (fun i hi => ?_) fun _ => le_rfl))
  have e := hstep (i + 1) (by omega)
  rw [Nat.add_sub_cancel] at e
  rw [e, abs_div, abs_mul]
  have hi2 : (2 : ℝ) ≤ ((i + 1 : ℕ) : ℝ) := by exact_mod_cast (by omega : 2 ≤ i + 1)
  rw [abs_of_pos (by linarith : (0 : ℝ) < ((i + 1 : ℕ) : ℝ))]
  have h0 := abs_nonneg (x ^ i / (i.factorial : ℝ))
  exact div_le_div₀ h0 (mul_le_of_le_one_right h0 h1) two_pos hi2

/-- `exp_b` at an exact point: `x = k ln 2 + 256 y`, eight squarings, `2^k` -/
def expMid (P : ℕ) (stop : Ball → Bool) (ln2 : Ball) (k : ℤ) (x : Ball) : Ball :=
  scale ((fun b => mul P b b)^[8] (expSeries P stop (scale (sub P x (mul P ln2 (ofInt P k 0))) (-8)))) k

theorem mem_expMid (stop : Ball → Bool) {ln2 x : Ball} (h2 : log 2 ∈ ln2) {k : ℤ} {c : ℝ} (hw : WF P x) (hx : c ∈ x)
    (hk : |c - k * log 2| ≤ 1) : exp c ∈ expMid P stop ln2 k x ∧ WF P (expMid P stop ln2 k x) := by
  have m1 := mem_scale (mem_sub hw (mul_wf _ _) hx (mem_mul (P := P) h2 (mem_int (P := P) k))) (-8)
  have e8 : ((2 : ℝ) ^ (-8 : ℤ)) = 1 / 256 := by norm_num
  have hy : |(c - log 2 * k) * 2 ^ (-8 : ℤ)| ≤ 1 := by
    rw [e8, abs_mul, mul_comm (log 2)]; rw [abs_of_pos (by norm_num : (0 : ℝ) < 1 / 256)]; linarith
  obtain ⟨m2, w2⟩ := mem_expSeries stop m1 hy
  have sq : ∀ (n : ℕ) (b : Ball) (z : ℝ), WF P b → z ∈ b →
      z ^ 2 ^ n ∈ (fun b => mul P b b)^[n] b ∧ WF P ((fun b => mul P b b)^[n] b) := by
    intro n
    induction n with
    | zero => intro b z hb hz; simpa using ⟨hz, hb⟩
    | succ n ih =>
      intro b z hb hz
      rw [Function.iterate_succ_apply, pow_succ', pow_mul]
      exact ih _ _ (mul_wf _ _) (by rw [sq]; exact mem_mul hz hz)
  obtain ⟨m3, w3⟩ := sq 8 _ _ w2 m2
  refine ⟨?_, scale_wf w3 _⟩
  have := mem_scale m3 k
  rw [← exp_nat_mul, e8, show (2 : ℝ) ^ k = exp (k * log 2) by rw [mul_comm, exp_mul, exp_log two_pos, rpow_intCast],
    ← exp_add, show ((2 ^ 8 : ℕ) : ℝ) * ((c - log 2 * k) * (1 / 256)) + k * log 2 = c by push_cast; ring] at this
  exact this

/-- `exp_b`. `kOf` is the whole number found in `f64`, `big` the test that gives up on `|x| > 10¹²`; a wide ball goes to its
ends, whose radii are rounding only (`fuel` counts how often). -/
def expB (P : ℕ) (stop : Ball → Bool) (ln2 : Ball) (kOf : Ball → ℤ) (big : Ball → Bool) : ℕ → Ball → Ball
  | 0, _ => nanB
  | fuel + 1, b =>
    if b.nan = true then nanB
    else if gt b.r (pow2 (-1)) = true then
      hull P (expB P stop ln2 kOf big fuel (ends P b).1) (expB P stop ln2 kOf big fuel (ends P b).2)
    else if big (midB b) = true then nanB
    else
      let res := expMid P stop ln2 (kOf (midB b)) (midB b)
      if b.r.m = 0 then res else inflate res (mul2 (Mag.mul true (absUp P res) b.r) 1)

/-- **`exp_b` holds `exp x` for every `x` in the ball.** -/
theorem mem_exp (stop : Ball → Bool) {ln2 : Ball} (h2 : log 2 ∈ ln2) {kOf : Ball → ℤ} {big : Ball → Bool}
    (hk : ∀ x : Ball, big x = false → |x.mid - kOf x * log 2| ≤ 1) :
    ∀ (fuel : ℕ) (b : Ball), WF P b → (∀ x ∈ b, exp x ∈ expB P stop ln2 kOf big fuel b) ∧ WF P (expB P stop ln2 kOf big fuel b) := by
  intro fuel
  induction fuel with
  | zero => intro b _; exact ⟨fun x _ => mem_nan _, wf_nan⟩
  | succ fuel ih =>
    intro b hb
    rw [expB]
    split
    · exact ⟨fun x _ => mem_nan _, wf_nan⟩
    rename_i hn
    split
    · obtain ⟨⟨e1, w1⟩, e2, w2⟩ := mem_ends hb
      obtain ⟨h3, w3⟩ := ih _ w1; obtain ⟨h4, w4⟩ := ih _ w2
      refine ⟨fun x hx => mem_hull w3 w4 (h3 _ e1) (h4 _ e2) (Or.inl ?_), hull_wf w3 w4⟩
      have := abs_le.1 ((mem_def.1 hx).resolve_left hn)
      exact ⟨exp_le_exp.mpr (by linarith [this.1]), exp_le_exp.mpr (by linarith [this.2])⟩
    rename_i hr
    split
    · exact ⟨fun x _ => mem_nan _, wf_nan⟩
    rename_i hg
    have hc := hk (midB b) (by simpa using hg)
    have hnf : b.nan = false := by simpa using hn
    rw [midB_mid hnf] at hc
    obtain ⟨m, w⟩ := mem_expMid stop h2 (midB_wf hb) (mem_midB b) hc
    dsimp only
    generalize expMid P stop ln2 (kOf (midB b)) (midB b) = res at *
    split
    · rename_i h0
      refine ⟨fun x hx => ?_, w⟩
      have := (mem_def.1 hx).resolve_left hn
      rw [(mag_zero_iff _).1 h0] at this
      have : x = b.mid := by have := abs_nonpos_iff.1 this; linarith
      rw [this]; exact m
    · have hw : (mul2 (Mag.mul true (absUp P res) b.r) 1).WF := mul2_wf (Mag.mul_wf _ _ _) _
      refine ⟨fun x hx => mem_inflate w hw m fun ns => ?_, inflate_wf w hw⟩
      have hx := (mem_def.1 hx).resolve_left hn
      have hr2 : b.r.val ≤ 1 / 2 := by
        by_contra hcon
        exact hr ((gt_iff hb.2 (wf_pow2 _)).2 (by rw [val_pow2]; push Not at hcon; norm_num at hcon ⊢; linarith))
      have hd : |x - b.mid| ≤ 1 := by linarith
      have h5 : |exp (x - b.mid) - 1| ≤ 2 * |x - b.mid| := by
        have := abs_exp_sub_one_le hd; linarith
      have h6 : exp x - exp b.mid = exp b.mid * (exp (x - b.mid) - 1) := by rw [mul_sub, ← exp_add]; ring_nf
      have h7 := le_absUp w ns m
      rw [abs_of_pos (exp_pos _)] at h7
      rw [h6, abs_mul, abs_of_pos (exp_pos _), val_mul2]
      have h8 := Mag.mul_up (absUp P res) b.r
      have h9 : exp b.mid * |exp (x - b.mid) - 1| ≤ (absUp P res).val * (2 * b.r.val) :=
        mul_le_mul h7 (h5.trans (by linarith)) (abs_nonneg _) (exp_pos _ |>.le.trans h7)
      norm_num; linarith

/-- The whole number `round(q)`, `q ≈ x/ln 2` computed in `f64`, reduces `x` well inside what `mem_exp` asks. (In `f64`,
`|q ln 2 − x|` is below `10⁻³` for `|x| ≤ 10¹²`.) -/
theorem reduce_ln2 {x q : ℝ} (h : |x - q * log 2| ≤ 1 / 4) : |x - round q * log 2| ≤ 1 := by
  have h1 := abs_sub_round q
  have h2 : 0 < log 2 := log_pos one_lt_two
  have h3 : log 2 < 1 := by linarith [log_lt_sub_one_of_pos two_pos (by norm_num : (2 : ℝ) ≠ 1)]
  have e : x - round q * log 2 = (x - q * log 2) + (q - round q) * log 2 := by ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_of_pos h2]
  nlinarith [abs_nonneg (q - round q)]

/-! ### Square roots and quotients of balls, as the other functions use them -/

/-- What `sqrt_b` provides (`mem_sqrt` proves it for GRKit's) -/
structure Root (P : ℕ) where
  /-- the function -/
  fn : Ball → Ball
  mem : ∀ {b x}, WF P b → x ∈ b → √x ∈ fn b
  wf : ∀ {b}, WF P b → WF P (fn b)
  nan : ∀ {b}, b.nan = true → (fn b).nan = true

lemma mul_nan {a b : Ball} (h : a.nan = true ∨ b.nan = true) : (mul P a b).nan = true := by simp [mul, h, nanB]
lemma div_nan {a b : Ball} (h : a.nan = true ∨ b.nan = true) : (div P a b).nan = true := by simp [div, h, nanB]
lemma one_wf : WF P (ofInt P 1 0) := ofInt_wf _ _

/-! ### `ln` -/

/-- `ln_b`, with `n + 2` for the code's number of terms `jn` -/
def lnB (P : ℕ) (R : Root P) (ln2 : Ball) (n : ℕ) (b : Ball) : Ball :=
  if b.nan = true ∨ b.neg = true ∨ b.m = 0 then nanB
  else if (lowerAbs P b).m = 0 then nanB
  else
    let g := R.fn^[8] ⟨false, b.m, 1 - P, Mag.zero, false⟩
    let s := div P (sub P g (ofInt P 1 0)) (add P g (ofInt P 1 0))
    let r := loop P (fun _ t => mul P t (mul P s s)) (fun j t => divNat P t (2 * j + 1)) (fun _ => false) (n + 1) 1 s s
    let sum := inflate r.1 (mul2 ((absUp P s).powUp (2 * (n + 2) + 1)) 1)
    inflate (add P (scale sum 9) (mul P ln2 (ofInt P (b.e + P - 1) 0))) (divUp b.r (lowerAbs P b))

/-- The series' own statement: `ln((1 + σ)/(1 − σ)) = 2(σ + σ³/3 + …)`, cut after `σ^(2J+1)/(2J+1)` -/
lemma artanh_tail {σ : ℝ} (h : |σ| ≤ 1 / 3) (J : ℕ) :
    |(log (1 + σ) - log (1 - σ)) / 2 - ∑ i ∈ range (J + 1), σ ^ (2 * i + 1) / ((2 * i + 1 : ℕ) : ℝ)| ≤
      2 * |σ| ^ (2 * (J + 1) + 1) := by
  have h0 := (hasSum_log_sub_log_of_abs_lt_one (h.trans_lt (by norm_num))).div_const 2
  have h1 : HasSum (fun i : ℕ => σ ^ (2 * i + 1) / ((2 * i + 1 : ℕ) : ℝ)) ((log (1 + σ) - log (1 - σ)) / 2) :=
    h0.congr_fun fun i => by push_cast; ring
  refine tail_half h1 fun i => ?_
  rw [abs_div, abs_pow, abs_of_pos (by positivity : (0 : ℝ) < ((2 * (J + 1 + i) + 1 : ℕ) : ℝ))]
  have h2 : |σ| ^ (2 * (J + 1 + i) + 1) = |σ| ^ (2 * (J + 1) + 1) * (|σ| ^ 2) ^ i := by rw [← pow_mul, ← pow_add]; congr 1; ring
  have h3 : (|σ| ^ 2) ^ i ≤ (1 / 2 : ℝ) ^ i := by
    refine pow_le_pow_left₀ (by positivity) ?_ i
    nlinarith [abs_nonneg σ]
  have h4 : (1 : ℝ) ≤ ((2 * (J + 1 + i) + 1 : ℕ) : ℝ) := by exact_mod_cast (by omega : 1 ≤ 2 * (J + 1 + i) + 1)
  refine (div_le_self (by positivity) h4).trans ?_
  rw [h2, pow_succ (1 / 2 : ℝ) i]
  have := mul_le_mul_of_nonneg_left h3 (by positivity : 0 ≤ |σ| ^ (2 * (J + 1) + 1))
  linarith

theorem mem_ln (R : Root P) {ln2 : Ball} (h2 : log 2 ∈ ln2) (w2 : WF P ln2) {n : ℕ} (hn : 2 * n + 5 < 2 ^ 64) {b : Ball}
    (hb : WF P b) {x : ℝ} (hx : x ∈ b) : log x ∈ lnB P R ln2 n b ∧ WF P (lnB P R ln2 n b) := by
  unfold lnB
  split
  · exact ⟨mem_nan _, wf_nan⟩
  rename_i hc
  push Not at hc
  obtain ⟨c1, c2, c3⟩ := hc
  split
  · exact ⟨mem_nan _, wf_nan⟩
  rename_i hl
  have nf : b.nan = false := by simpa using c1
  have ng : b.neg = false := by simpa using c2
  -- the midpoint is `F 2^k` with `1 ≤ F < 2`
  set k : ℤ := b.e + P - 1 with hk
  have hsz : Nat.size b.m = P := hb.1.resolve_left c3
  obtain ⟨z1, z2⟩ := size_bounds c3
  rw [hsz] at z1 z2
  have hP : 0 < P := by rw [← hsz]; exact Nat.size_pos.2 (Nat.pos_of_ne_zero c3)
  obtain ⟨F, hF⟩ : ∃ F : ℝ, F = b.m * 2 ^ ((1 : ℤ) - P) := ⟨_, rfl⟩
  have eP : (2 : ℝ) ^ ((1 : ℤ) - P) = 1 / 2 ^ (P - 1) := by
    rw [show (1 : ℤ) - P = -((P - 1 : ℕ) : ℤ) by omega, zpow_neg, zpow_natCast, one_div]
  have hF1 : 1 ≤ F := by
    rw [hF, eP, mul_one_div, le_div_iff₀ (by positivity), one_mul]; exact_mod_cast z1
  have hF2 : F < 2 := by
    rw [hF, eP, mul_one_div, div_lt_iff₀ (by positivity), ← pow_succ', Nat.sub_add_cancel hP]; exact_mod_cast z2
  have hmid : b.mid = F * 2 ^ k := by
    rw [hF, mul_assoc, ← zpow_add₀ two_ne, hk]
    simp only [mid, mabs, sgn, ng]; norm_num
  -- eight roots
  have hroot : ∀ (j : ℕ) (q : Ball) (z : ℝ), WF P q → z ∈ q → 1 ≤ z → z < 2 →
      ∃ y, y ∈ R.fn^[j] q ∧ WF P (R.fn^[j] q) ∧ 1 ≤ y ∧ y < 2 ∧ log z = 2 ^ j * log y := by
    intro j
    induction j with
    | zero => intro q z a1 a2 a3 a4; exact ⟨z, a2, a1, a3, a4, by simp⟩
    | succ j ih =>
      intro q z a1 a2 a3 a4
      obtain ⟨y, b1, b2, b3, b4, b5⟩ := ih (R.fn q) (√z) (R.wf a1) (R.mem a1 a2) (one_le_sqrt.mpr a3)
        ((sqrt_lt' two_pos).mpr (by linarith))
      exact ⟨y, by rwa [Function.iterate_succ_apply], by rwa [Function.iterate_succ_apply], b3, b4, by
        rw [log_sqrt (by linarith)] at b5; rw [pow_succ]; linarith⟩
  obtain ⟨g, g1, g2, g3, g4, g5⟩ := hroot 8 ⟨false, b.m, 1 - P, Mag.zero, false⟩ F ⟨Or.inr hsz, wf_zero⟩
    (Or.inr (by simp [mid, mabs, sgn, hF])) hF1 hF2
  dsimp only
  generalize R.fn^[8] ⟨false, b.m, 1 - P, Mag.zero, false⟩ = G at *
  have hs : (g - 1) / (g + 1) ∈ div P (sub P G (ofInt P 1 0)) (add P G (ofInt P 1 0)) :=
    mem_div (add_wf g2 one_wf) (mem_sub g2 one_wf g1 mem_one) (mem_add g2 one_wf g1 mem_one)
  have ws : WF P (div P (sub P G (ofInt P 1 0)) (add P G (ofInt P 1 0))) := div_wf _ _
  generalize div P (sub P G (ofInt P 1 0)) (add P G (ofInt P 1 0)) = s at *
  obtain ⟨σ, hσ⟩ : ∃ σ, σ = (g - 1) / (g + 1) := ⟨_, rfl⟩
  rw [← hσ] at hs
  have hσ1 : |σ| ≤ 1 / 3 := by
    rw [hσ, abs_of_nonneg (div_nonneg (by linarith) (by linarith)), div_le_iff₀ (by linarith)]; linarith
  have hlog : (log (1 + σ) - log (1 - σ)) / 2 = log g / 2 := by
    have e1 : 1 + σ = 2 * g / (g + 1) := by rw [hσ]; field_simp; ring
    have e2 : 1 - σ = 2 / (g + 1) := by rw [hσ]; field_simp; ring
    rw [e1, e2, ← log_div (by positivity) (by positivity)]; congr 2; field_simp
  obtain ⟨J, -, hJ, w3, -, m3, -, -⟩ := loop_spec (P := P) (stop := fun _ => false) (N := n + 2)
    (u := fun j => σ ^ (2 * j + 1)) (a := fun j => σ ^ (2 * j + 1) / ((2 * j + 1 : ℕ) : ℝ))
    (nx := fun _ t => mul P t (mul P s s)) (pc := fun j t => divNat P t (2 * j + 1))
    (fun j t hj _ ht h => ⟨mul_wf _ _, by
      obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
      rw [Nat.add_sub_cancel] at h
      have := mem_mul (P := P) h (mem_mul (P := P) hs hs)
      rwa [show σ ^ (2 * (i + 1) + 1) = σ ^ (2 * i + 1) * (σ * σ) by ring]⟩)
    (fun j t _ hjN ht h => ⟨divNat_wf _ _, mem_divNat (by omega) h, fun h => divNat_nan h _⟩)
    n 1 s s le_rfl (by omega) ws ws (by simpa using hs) (by simpa using hs)
  have hJ := hJ fun _ => rfl
  have hnan : s.nan = true → _ := fun h => loop_nan (P := P) (nx := fun _ t => mul P t (mul P s s))
    (pc := fun j t => divNat P t (2 * j + 1)) (stop := fun _ => false) (n + 1) 1 s s h
  generalize (loop P (fun _ t => mul P t (mul P s s)) (fun j t => divNat P t (2 * j + 1)) (fun _ => false) (n + 1) 1 s s).1 = sm at *
  have wp : (mul2 ((absUp P s).powUp (2 * (n + 2) + 1)) 1).WF := mul2_wf (Mag.pow_up _ _).2 _
  have m4 : log g / 2 ∈ inflate sm (mul2 ((absUp P s).powUp (2 * (n + 2) + 1)) 1) := by
    refine mem_inflate w3 wp m3 fun ns => ?_
    have hns : s.nan = false := by
      by_contra hcon; rw [hnan (by simpa using hcon)] at ns; exact absurd ns (by simp)
    rw [← hlog, val_mul2]
    refine (artanh_tail hσ1 J).trans ?_
    have q1 := le_absUp ws hns hs
    have q2 := (Mag.pow_up (absUp P s) (2 * (n + 2) + 1)).1
    have q3 := pow_le_pow_left₀ (abs_nonneg σ) q1 (2 * (n + 2) + 1)
    rw [hJ, show 2 * (1 + n + 1) + 1 = 2 * (n + 2) + 1 by ring]
    norm_num; linarith
  have w4 := inflate_wf w3 wp
  have m5 := mem_add (scale_wf w4 9) (mul_wf _ _) (mem_scale m4 9) (mem_mul (P := P) h2 (mem_int (P := P) k))
  have w5 := add_wf (scale_wf w4 9) (mul_wf (P := P) ln2 (ofInt P k 0))
  have hlo := val_pos hl
  have hmm := lowerAbs_le hb nf (Or.inr (by simpa using b.r.val_nonneg) : b.mid ∈ b)
  have hxx := lowerAbs_le hb nf hx
  have hx' := (mem_def.1 hx).resolve_left c1
  have sx := (sign_of_lower hb nf hl hx).1
  simp only [ng, sgn] at sx; norm_num at sx
  have hm0 : 0 < b.mid := by rw [hmid]; positivity
  rw [abs_of_pos hm0] at hmm; rw [abs_of_pos sx] at hxx
  have e5 : log g / 2 * 2 ^ (9 : ℤ) + log 2 * k = log b.mid := by
    rw [hmid, log_mul (by linarith) (by positivity), log_zpow, g5]; norm_num; ring
  rw [e5] at m5
  refine ⟨mem_inflate w5 (divUp_wf _ _) m5 fun _ => le_trans ?_ (div_up hl), inflate_wf w5 (divUp_wf _ _)⟩
  rw [← log_div sx.ne' hm0.ne', le_div_iff₀ hlo]
  have a1 := log_le_sub_one_of_pos (div_pos sx hm0)
  have a2 := log_le_sub_one_of_pos (div_pos hm0 sx)
  rw [show b.mid / x = (x / b.mid)⁻¹ by rw [inv_div], log_inv] at a2
  have hab := abs_le.1 hx'
  have b1 : (x / b.mid - 1) * b.mid = x - b.mid := by field_simp
  have b2 : ((x / b.mid)⁻¹ - 1) * x = b.mid - x := by field_simp
  have r0 := b.r.val_nonneg
  generalize log (x / b.mid) = L at *
  generalize (lowerAbs P b).val = lo at *
  rcases abs_cases L with ⟨h, h'⟩ | ⟨h, h'⟩ <;> rw [h]
  · have : L * lo ≤ L * b.mid := mul_le_mul_of_nonneg_left hmm h'
    nlinarith
  · have : -L * lo ≤ -L * x := mul_le_mul_of_nonneg_left hxx (by linarith)
    nlinarith

/-! ### `sin` and `cos` -/

/-- The sine's sum for `|y| ≤ 1` -/
def sinSeries (P : ℕ) (stop : Ball → Bool) (y : Ball) : Ball :=
  let r := loop P (fun j t => negB (divNat P (mul P t (mul P y y)) (2 * j * (2 * j + 1)))) (fun _ t => t) stop 399 1 y y
  inflate r.1 (absUp P r.2)
/-- The cosine's -/
def cosSeries (P : ℕ) (stop : Ball → Bool) (y : Ball) : Ball :=
  let r := loop P (fun j t => negB (divNat P (mul P t (mul P y y)) ((2 * j - 1) * (2 * j)))) (fun _ t => t) stop 399 1
    (ofInt P 1 0) (ofInt P 1 0)
  inflate r.1 (absUp P r.2)

lemma small_mul {a b : ℕ} (h1 : a < 1000) (h2 : b < 1000) : a * b < 2 ^ 64 :=
  (Nat.mul_le_mul h1.le h2.le).trans_lt (by norm_num)

lemma fall {T d z : ℝ} (hd : 2 ≤ d) (hz : |z| ≤ 1) : |-(T * (z * z) / d)| ≤ |T| / 2 := by
  rw [abs_neg, abs_div, abs_mul, abs_mul, abs_of_pos (by linarith : 0 < d)]
  exact div_le_div₀ (abs_nonneg _) (mul_le_of_le_one_right (abs_nonneg _) (by nlinarith [abs_nonneg z])) two_pos hd

theorem mem_sinSeries (stop : Ball → Bool) {y : Ball} {x : ℝ} (hy : WF P y) (hx : x ∈ y) (h1 : |x| ≤ 1) :
    sin x ∈ sinSeries P stop y ∧ WF P (sinSeries P stop y) := by
  let u : ℕ → ℝ := fun j => (-1) ^ j * x ^ (2 * j + 1) / ((2 * j + 1).factorial : ℝ)
  have hstep : ∀ j, u (j + 1) = -(u j * (x * x) / ((2 * (j + 1) * (2 * (j + 1) + 1) : ℕ) : ℝ)) := fun j => by
    simp only [u]
    rw [show 2 * (j + 1) + 1 = (2 * j + 1) + 1 + 1 by ring, Nat.factorial_succ, Nat.factorial_succ]
    push_cast; field_simp; ring
  obtain ⟨J, hJ, -, w1, w2, m1, m2, hn⟩ := loop_spec (P := P) (stop := stop) (N := 400) (u := u) (a := u)
    (nx := fun j t => negB (divNat P (mul P t (mul P y y)) (2 * j * (2 * j + 1)))) (pc := fun _ t => t)
    (fun j t hj hN ht h => ⟨negB_wf (divNat_wf _ _), by
      obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
      rw [hstep i]
      exact mem_negB (mem_divNat (small_mul (by omega) (by omega)) (mem_mul h (mem_mul hx hx)))⟩)
    (fun j t _ _ ht h => ⟨ht, h, fun h => h⟩) 398 1 y y le_rfl (by norm_num) hy hy (by simpa [u] using hx)
    (by simpa [u] using hx)
  refine close w1 w2 m1 m2 hn (tail_half (Real.hasSum_sin x) (halves (u := u) (fun i _ => ?_) fun _ => le_rfl))
  rw [hstep i]
  exact fall (by exact_mod_cast (by nlinarith : 2 ≤ 2 * (i + 1) * (2 * (i + 1) + 1))) h1

theorem mem_cosSeries (stop : Ball → Bool) {y : Ball} {x : ℝ} (hx : x ∈ y) (h1 : |x| ≤ 1) :
    cos x ∈ cosSeries P stop y ∧ WF P (cosSeries P stop y) := by
  let u : ℕ → ℝ := fun j => (-1) ^ j * x ^ (2 * j) / ((2 * j).factorial : ℝ)
  have hstep : ∀ j, u (j + 1) = -(u j * (x * x) / (((2 * (j + 1) - 1) * (2 * (j + 1)) : ℕ) : ℝ)) := fun j => by
    simp only [u]
    rw [show 2 * (j + 1) - 1 = 2 * j + 1 by omega, show 2 * (j + 1) = 2 * j + 1 + 1 by ring, Nat.factorial_succ,
      Nat.factorial_succ]
    push_cast; field_simp; ring
  obtain ⟨J, hJ, -, w1, w2, m1, m2, hn⟩ := loop_spec (P := P) (stop := stop) (N := 400) (u := u) (a := u)
    (nx := fun j t => negB (divNat P (mul P t (mul P y y)) ((2 * j - 1) * (2 * j)))) (pc := fun _ t => t)
    (fun j t hj hN ht h => ⟨negB_wf (divNat_wf _ _), by
      obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
      rw [hstep i]
      exact mem_negB (mem_divNat (small_mul (by omega) (by omega)) (mem_mul h (mem_mul hx hx)))⟩)
    (fun j t _ _ ht h => ⟨ht, h, fun h => h⟩) 398 1 (ofInt P 1 0) (ofInt P 1 0) le_rfl (by norm_num) one_wf one_wf
    (by simpa [u] using mem_one) (by simpa [u] using mem_one)
  refine close w1 w2 m1 m2 hn (tail_half (Real.hasSum_cos x) (halves (u := u) (fun i _ => ?_) fun _ => le_rfl))
  rw [hstep i]
  refine fall ?_ h1
  have : 2 ≤ (2 * (i + 1) - 1) * (2 * (i + 1)) := by
    rw [show 2 * (i + 1) - 1 = 2 * i + 1 by omega]; nlinarith
  exact_mod_cast this

/-- `sin_cos_b` -/
def sinCosB (P : ℕ) (stop : Ball → Bool) (pi : Ball) (kOf : Ball → ℤ) (big : Ball → Bool) (b : Ball) : Ball × Ball :=
  if b.nan = true then (nanB, nanB)
  else if big (midB b) = true then (nanB, nanB)
  else
    let k := kOf (midB b)
    let y := sub P (midB b) (mul P (scale pi (-1)) (ofInt P k 0))
    let s := sinSeries P stop y
    let c := cosSeries P stop y
    let q := if k % 4 = 0 then (s, c) else if k % 4 = 1 then (c, negB s) else if k % 4 = 2 then (negB s, negB c)
      else (negB c, s)
    (inflate q.1 b.r, inflate q.2 b.r)

/-- The quadrant -/
lemma quadrant (k : ℤ) (y : ℝ) :
    (k % 4 = 0 → sin (y + k * (π / 2)) = sin y ∧ cos (y + k * (π / 2)) = cos y) ∧
    (k % 4 = 1 → sin (y + k * (π / 2)) = cos y ∧ cos (y + k * (π / 2)) = -sin y) ∧
    (k % 4 = 2 → sin (y + k * (π / 2)) = -sin y ∧ cos (y + k * (π / 2)) = -cos y) ∧
    (k % 4 = 3 → sin (y + k * (π / 2)) = -cos y ∧ cos (y + k * (π / 2)) = sin y) := by
  have e : ∀ r : ℤ, k % 4 = r → y + k * (π / 2) = y + r * (π / 2) + (k / 4 : ℤ) * (2 * π) := fun r hr => by
    have h : (k : ℝ) = 4 * (k / 4 : ℤ) + r := by
      have := Int.mul_ediv_add_emod k 4; rw [hr] at this; exact_mod_cast this.symm
    conv_lhs => rw [h]
    ring
  refine ⟨fun h => ?_, fun h => ?_, fun h => ?_, fun h => ?_⟩ <;>
    rw [e _ h, sin_add_int_mul_two_pi, cos_add_int_mul_two_pi]
  · simp
  · push_cast; rw [one_mul]; exact ⟨sin_add_pi_div_two y, cos_add_pi_div_two y⟩
  · push_cast; rw [show 2 * (π / 2) = π by ring]; exact ⟨sin_add_pi y, cos_add_pi y⟩
  · push_cast; rw [show y + 3 * (π / 2) = y + π / 2 + π by ring, sin_add_pi, cos_add_pi, sin_add_pi_div_two, cos_add_pi_div_two, neg_neg]
    exact ⟨rfl, rfl⟩

/-- **`sin_cos_b` holds both values for every `x` in the ball.** -/
theorem mem_sinCos (stop : Ball → Bool) {pi : Ball} (hpi : π ∈ pi) {kOf : Ball → ℤ} {big : Ball → Bool}
    (hk : ∀ x : Ball, big x = false → |x.mid - kOf x * (π / 2)| ≤ 1) {b : Ball} (hb : WF P b) {x : ℝ} (hx : x ∈ b) :
    sin x ∈ (sinCosB P stop pi kOf big b).1 ∧ cos x ∈ (sinCosB P stop pi kOf big b).2 := by
  unfold sinCosB
  split
  · exact ⟨mem_nan _, mem_nan _⟩
  rename_i hn
  split
  · exact ⟨mem_nan _, mem_nan _⟩
  rename_i hg
  have hc := hk (midB b) (by simpa using hg)
  rw [midB_mid (by simpa using hn)] at hc
  dsimp only
  generalize kOf (midB b) = k at *
  have hy := mem_sub (midB_wf hb) (mul_wf _ _) (mem_midB b) (mem_mul (P := P) (mem_scale hpi (-1)) (mem_int (P := P) k))
  have ey : b.mid - π * 2 ^ (-1 : ℤ) * k = b.mid - k * (π / 2) := by norm_num; ring
  rw [ey] at hy
  have wy : WF P (sub P (midB b) (mul P (scale pi (-1)) (ofInt P k 0))) := sub_wf (midB_wf hb) (mul_wf _ _)
  obtain ⟨s1, s2⟩ := mem_sinSeries stop wy hy hc
  obtain ⟨c1, c2⟩ := mem_cosSeries (P := P) stop hy hc
  generalize sinSeries P stop (sub P (midB b) (mul P (scale pi (-1)) (ofInt P k 0))) = S at *
  generalize cosSeries P stop (sub P (midB b) (mul P (scale pi (-1)) (ofInt P k 0))) = C at *
  have hx := (mem_def.1 hx).resolve_left hn
  obtain ⟨q0, q1, q2, q3⟩ := quadrant k (b.mid - k * (π / 2))
  rw [show b.mid - k * (π / 2) + k * (π / 2) = b.mid by ring] at q0 q1 q2 q3
  have fin : ∀ {A B : Ball}, WF P A → WF P B → sin b.mid ∈ A → cos b.mid ∈ B →
      sin x ∈ inflate A b.r ∧ cos x ∈ inflate B b.r := fun wA wB hA hB =>
    ⟨mem_inflate wA hb.2 hA fun _ => (abs_sin_sub_sin_le _ _).trans hx,
      mem_inflate wB hb.2 hB fun _ => (abs_cos_sub_cos_le _ _).trans hx⟩
  split_ifs with h0 h1 h2
  · exact fin s2 c2 (by rw [(q0 h0).1]; exact s1) (by rw [(q0 h0).2]; exact c1)
  · exact fin c2 (negB_wf s2) (by rw [(q1 h1).1]; exact c1) (by rw [(q1 h1).2]; exact mem_negB s1)
  · exact fin (negB_wf s2) (negB_wf c2) (by rw [(q2 h2).1]; exact mem_negB s1) (by rw [(q2 h2).2]; exact mem_negB c1)
  · have h3 : k % 4 = 3 := by omega
    exact fin (negB_wf c2) s2 (by rw [(q3 h3).1]; exact mem_negB c1) (by rw [(q3 h3).2]; exact s1)

/-! ### `atan` and `π` -/

/-- `atan_series` -/
def atanSeries (P : ℕ) (stop : Ball → Bool) (y : Ball) : Ball :=
  let r := loop P (fun _ t => negB (mul P t (mul P y y))) (fun j t => divNat P t (2 * j + 1)) stop 1999 1 y y
  inflate r.1 (absUp P r.2)

theorem mem_atanSeries (stop : Ball → Bool) {y : Ball} {x : ℝ} (hy : WF P y) (hx : x ∈ y) (h1 : |x| ≤ 1 / 2) :
    arctan x ∈ atanSeries P stop y ∧ WF P (atanSeries P stop y) := by
  let u : ℕ → ℝ := fun j => (-1) ^ j * x ^ (2 * j + 1)
  have hstep : ∀ j, u (j + 1) = -(u j * (x * x)) := fun j => by simp only [u]; ring
  obtain ⟨J, hJ, -, w1, w2, m1, m2, hn⟩ := loop_spec (P := P) (stop := stop) (N := 2000) (u := u)
    (a := fun j => u j / ((2 * j + 1 : ℕ) : ℝ))
    (nx := fun _ t => negB (mul P t (mul P y y))) (pc := fun j t => divNat P t (2 * j + 1))
    (fun j t hj hN ht h => ⟨negB_wf (mul_wf _ _), by
      obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
      rw [hstep i]; exact mem_negB (mem_mul h (mem_mul hx hx))⟩)
    (fun j t _ hN ht h => ⟨divNat_wf _ _, mem_divNat (by omega) h, fun h => divNat_nan h _⟩) 1998 1 y y le_rfl
    (by norm_num) hy hy (by simpa [u] using hx) (by simpa [u] using hx)
  have hS := Real.hasSum_arctan (x := x) (by rw [norm_eq_abs]; linarith)
  refine close w1 w2 m1 m2 hn (tail_half hS (halves (u := u) (a := fun j => u j / ((2 * j + 1 : ℕ) : ℝ)) (fun i _ => ?_) fun i => ?_))
  · rw [hstep i, abs_neg, abs_mul, abs_mul, div_eq_mul_one_div]
    exact mul_le_mul_of_nonneg_left (by rw [abs_mul]; nlinarith [abs_nonneg x]) (by positivity)
  · have : (1 : ℝ) ≤ ((2 * i + 1 : ℕ) : ℝ) := by exact_mod_cast (by omega : 1 ≤ 2 * i + 1)
    rw [abs_div, abs_of_pos (by linarith : (0 : ℝ) < ((2 * i + 1 : ℕ) : ℝ))]
    exact div_le_self (abs_nonneg _) this

lemma atanSeries_nan (stop : Ball → Bool) {y : Ball} (h : y.nan = true) : (atanSeries P stop y).nan = true := by
  unfold atanSeries inflate; exact loop_nan _ _ _ _ h

/-- One halving, `x/(1 + √(1 + x²))` -/
noncomputable def halve (x : ℝ) : ℝ := x / (1 + √(1 + x ^ 2))

lemma halve_spec (x : ℝ) : arctan x = 2 * arctan (halve x) ∧ |halve x| < 1 ∧ (|x| ≤ 1 → |halve x| ≤ 1 / 2) := by
  have hs := sq_sqrt (show 0 ≤ 1 + x ^ 2 by positivity)
  have h1 : 1 ≤ √(1 + x ^ 2) := one_le_sqrt.mpr (by nlinarith [sq_nonneg x])
  have h2 : |x| < √(1 + x ^ 2) := by rw [← sqrt_sq_eq_abs]; exact sqrt_lt_sqrt (sq_nonneg x) (by linarith)
  have hd : 0 < 1 + √(1 + x ^ 2) := by linarith
  have h3 : |halve x| < 1 := by rw [halve, abs_div, abs_of_pos hd, div_lt_one hd]; linarith
  refine ⟨?_, h3, fun h => ?_⟩
  · rw [two_mul_arctan (abs_lt.mp h3).1 (abs_lt.mp h3).2]
    congr 1
    unfold halve
    generalize √(1 + x ^ 2) = q at *
    have h4 : (1 + q) ^ 2 - x ^ 2 = 2 * (1 + q) := by linear_combination hs
    have h5 : 1 - (x / (1 + q)) ^ 2 = 2 / (1 + q) := by
      rw [div_pow, one_sub_div (by positivity), h4]; field_simp
    rw [h5]; field_simp
  · rw [halve, abs_div, abs_of_pos hd, div_le_iff₀ hd]; linarith

/-- `atan_small`: three halvings and the series -/
def atanSmall (P : ℕ) (R : Root P) (stop : Ball → Bool) (y : Ball) : Ball :=
  scale (atanSeries P stop
    ((fun y => div P y (add P (ofInt P 1 0) (R.fn (add P (ofInt P 1 0) (mul P y y)))))^[3] y)) 3

theorem mem_atanSmall (R : Root P) (stop : Ball → Bool) {y : Ball} {x : ℝ} (hy : WF P y) (hx : x ∈ y) :
    arctan x ∈ atanSmall P R stop y ∧ WF P (atanSmall P R stop y) := by
  have one : ∀ {y : Ball} {x : ℝ}, WF P y → x ∈ y →
      halve x ∈ div P y (add P (ofInt P 1 0) (R.fn (add P (ofInt P 1 0) (mul P y y)))) := fun {y x} hy hx => by
    have w1 := add_wf one_wf (mul_wf (P := P) y y)
    have m1 := R.mem w1 (mem_add one_wf (mul_wf (P := P) y y) mem_one (mem_mul (P := P) hx hx))
    rw [← sq] at m1
    exact mem_div (add_wf one_wf (R.wf w1)) hx (mem_add one_wf (R.wf w1) mem_one m1)
  have m1 := one hy hx
  have m2 := one (div_wf _ _) m1
  have m3 := one (div_wf _ _) m2
  obtain ⟨a1, a2, -⟩ := halve_spec x
  obtain ⟨b1, -, b3⟩ := halve_spec (halve x)
  obtain ⟨c1, -, c3⟩ := halve_spec (halve (halve x))
  have b4 := b3 a2.le
  have hf : |halve (halve (halve x))| ≤ 1 / 2 := c3 (by linarith)
  obtain ⟨m4, w4⟩ := mem_atanSeries stop (div_wf _ _) m3 hf
  refine ⟨?_, scale_wf w4 _⟩
  have := mem_scale m4 3
  rw [show arctan (halve (halve (halve x))) * 2 ^ (3 : ℤ) = arctan x by rw [a1, b1, c1]; norm_num; ring] at this
  exact this

lemma atanSmall_nan (R : Root P) (stop : Ball → Bool) {y : Ball} (h : y.nan = true) : (atanSmall P R stop y).nan = true := by
  unfold atanSmall scale
  exact atanSeries_nan stop (div_nan (Or.inl (div_nan (Or.inl (div_nan (Or.inl h))))))

/-- `atan_b`, `big` standing for the test `mid > 1` -/
def atanB (P : ℕ) (R : Root P) (stop : Ball → Bool) (pi : Ball) (big : Ball → Bool) (b : Ball) : Ball :=
  let pos := fun b : Ball => if big b = true then sub P (scale pi (-1)) (atanSmall P R stop (div P (ofInt P 1 0) b))
    else atanSmall P R stop b
  if b.nan = true then nanB else if b.neg = true then negB (pos (negB b)) else pos b

/-- **`atan_b` holds `arctan x` for every `x` in the ball**, whichever way its tests go. -/
theorem mem_atan (R : Root P) (stop : Ball → Bool) {pi : Ball} (hpi : π ∈ pi) (wpi : WF P pi) (big : Ball → Bool)
    {b : Ball} (hb : WF P b) {x : ℝ} (hx : x ∈ b) : arctan x ∈ atanB P R stop pi big b := by
  have pos : ∀ {b : Ball} {x : ℝ}, WF P b → b.nan = false → (b.neg = false ∨ b.m = 0) → x ∈ b →
      arctan x ∈ (if big b = true then sub P (scale pi (-1)) (atanSmall P R stop (div P (ofInt P 1 0) b))
        else atanSmall P R stop b) := by
    intro b x hb hn hs hx
    split
    · obtain ⟨m, w⟩ := mem_atanSmall R stop (div_wf _ _) (mem_div (P := P) hb mem_one hx)
      by_cases h0 : (lowerAbs P b).m = 0
      · -- the quotient, and so everything after it, is NaN
        have : (div P (ofInt P 1 0) b).nan = true := by
          unfold div; split
          · rfl
          · first | rfl | (split_ifs <;> first | rfl | contradiction)
        have := atanSmall_nan R stop this
        left; unfold sub addSigned; rw [ite_eq_left (Or.inr this)]; rfl
      · have hs : b.neg = false := hs.resolve_right fun hm => by
          have := (sign_of_lower hb hn h0 (Or.inr (by simpa using b.r.val_nonneg) : b.mid ∈ b)).1
          simp [mid, mabs, hm] at this
        have hp := (sign_of_lower hb hn h0 hx).1
        simp only [sgn, hs] at hp; norm_num at hp
        have := mem_sub (scale_wf wpi (-1)) w (mem_scale hpi (-1)) m
        rwa [one_div, arctan_inv_of_pos hp, show π * 2 ^ (-1 : ℤ) - (π / 2 - arctan x) = arctan x by norm_num; ring] at this
    · exact (mem_atanSmall R stop hb hx).1
  unfold atanB; dsimp only
  split
  · exact mem_nan _
  rename_i hn
  have hn : b.nan = false := by simpa using hn
  split
  · rename_i hs
    have h2 := mem_negB hx
    have := pos (negB_wf hb) (by unfold negB; split <;> exact hn) (by
      by_cases hm : b.m = 0
      · right; simp [negB, hm]
      · left; simp [negB, hm, hs]) h2
    rw [arctan_neg] at this
    simpa using mem_negB this
  · rename_i hs
    exact pos hb hn (Or.inl (by simpa using hs)) hx

/-- `pi_b`: Machin's formula at 512 bits, cut to the width wanted -/
def piB (P s : ℕ) (stop : Ball → Bool) : Ball :=
  widen P s (sub 512 (scale (atanSeries 512 stop (divNat 512 (ofInt 512 1 0) 5)) 4)
    (scale (atanSeries 512 stop (divNat 512 (ofInt 512 1 0) 239)) 2))

theorem mem_pi (s : ℕ) (stop : Ball → Bool) : π ∈ piB P s stop ∧ WF P (piB P s stop) := by
  have h : ∀ k : ℕ, 2 ≤ k → k < 2 ^ 64 → arctan (k : ℝ)⁻¹ ∈ atanSeries 512 stop (divNat 512 (ofInt 512 1 0) k) ∧
      WF 512 (atanSeries 512 stop (divNat 512 (ofInt 512 1 0) k)) := fun k h2 hk => by
    have hk2 : (2 : ℝ) ≤ k := by exact_mod_cast h2
    refine mem_atanSeries stop (divNat_wf _ _) (by rw [← one_div]; exact mem_divNat hk mem_one) ?_
    rw [abs_of_pos (by positivity), inv_le_comm₀ (by positivity) (by norm_num)]; norm_num; exact h2
  obtain ⟨a1, a2⟩ := h 5 (by norm_num) (by norm_num)
  obtain ⟨b1, b2⟩ := h 239 (by norm_num) (by norm_num)
  have w := sub_wf (scale_wf a2 4) (scale_wf b2 2)
  refine ⟨?_, widen_wf w⟩
  have := mem_widen (P' := P) (s := s) w (mem_sub (scale_wf a2 4) (scale_wf b2 2) (mem_scale a1 4) (mem_scale b1 2))
  have e := four_mul_arctan_inv_5_sub_arctan_inv_239
  rw [show arctan ((5 : ℕ) : ℝ)⁻¹ * 2 ^ (4 : ℤ) - arctan ((239 : ℕ) : ℝ)⁻¹ * 2 ^ (2 : ℤ) = π by
    push_cast; norm_num; norm_num at e; linarith] at this
  exact this

/-! ### `√max(x, 0)` -/

lemma norm_not_nan (n : Bool) (m : ℕ) (e : ℤ) (r : Mag) : (norm P n m e r).nan = false := by
  unfold norm; split_ifs <;> rfl
lemma ofInt_not_nan (n e : ℤ) : (ofInt P n e).nan = false := norm_not_nan _ _ _ _
lemma add_not_nan {a b : Ball} (ha : a.nan = false) (hb : b.nan = false) : (add P a b).nan = false := by
  unfold add addSigned
  rw [ite_eq_right (by simp [ha, hb])]
  split_ifs <;> first | exact ha | rfl | (unfold addCore; dsimp only; split_ifs <;> exact norm_not_nan _ _ _ _)

/-- `sqrt0_b`; `up` is `Mag::sqrt_up` -/
def sqrt0B (P : ℕ) (R : Root P) (up : Mag → Mag) (b : Ball) : Ball :=
  if b.nan = true then nanB
  else if isPos P b = true then R.fn b
  else
    let hi := (ends P b).2
    if hi.neg = true ∧ (lowerAbs P hi).m ≠ 0 then nanB
    else hull P (ofInt P 0 0) (ofMag P (up (absUp P hi)))

theorem mem_sqrt0 (R : Root P) {up : Mag → Mag} (hup : ∀ a : Mag, a.WF → √a.val ≤ (up a).val) {b : Ball} (hb : WF P b)
    {x : ℝ} (hx : x ∈ b) : √(max x 0) ∈ sqrt0B P R up b := by
  unfold sqrt0B
  split
  · exact mem_nan _
  rename_i hn
  split
  · rename_i hp
    rw [max_eq_left (isPos_sound hb hp hx).le]; exact R.mem hb hx
  dsimp only
  split
  · exact mem_nan _
  obtain ⟨-, m, w⟩ := mem_ends hb
  have z0 : (0 : ℝ) ∈ ofInt P 0 0 := by have := mem_ofInt (P := P) 0 0; simpa using this
  have hx := abs_le.1 ((mem_def.1 hx).resolve_left hn)
  have hh : (ends P b).2.nan = false := by
    have h1 : (midB b).nan = false := by simp [midB, hn]
    exact add_not_nan h1 (ofInt_not_nan _ _)
  have h3 := (le_abs_self _).trans (le_absUp w hh m)
  have h4 := hup _ (absUp_wf (P := P) w)
  refine mem_hull (ofInt_wf _ _) (ofMag_wf _) z0 (mem_ofMag _) (Or.inl ⟨sqrt_nonneg _, le_trans (sqrt_le_sqrt ?_) h4⟩)
  exact max_le (by linarith) (Mag.val_nonneg _)

/-! ### The kit's `ln 2` -/

/-- `⌊N/((2k+1) 3^(2k+1))⌋` summed for `k ≤ n` -/
def lnSum (N : ℕ) : ℕ → ℕ
  | 0 => N / 3
  | n + 1 => lnSum N n + N / ((2 * (n + 1) + 1) * 3 ^ (2 * (n + 1) + 1))

lemma lnSum_spec (N n : ℕ) : (lnSum N n : ℝ) ≤ N * ∑ i ∈ range (n + 1), (1 / 3 : ℝ) ^ (2 * i + 1) / ((2 * i + 1 : ℕ) : ℝ) ∧
    N * ∑ i ∈ range (n + 1), (1 / 3 : ℝ) ^ (2 * i + 1) / ((2 * i + 1 : ℕ) : ℝ) ≤ lnSum N n + (n + 1) := by
  have key : ∀ k : ℕ, ((N / ((2 * k + 1) * 3 ^ (2 * k + 1)) : ℕ) : ℝ) ≤ N * ((1 / 3 : ℝ) ^ (2 * k + 1) / ((2 * k + 1 : ℕ) : ℝ)) ∧
      N * ((1 / 3 : ℝ) ^ (2 * k + 1) / ((2 * k + 1 : ℕ) : ℝ)) ≤ ((N / ((2 * k + 1) * 3 ^ (2 * k + 1)) : ℕ) : ℝ) + 1 := fun k => by
    have e : N * ((1 / 3 : ℝ) ^ (2 * k + 1) / ((2 * k + 1 : ℕ) : ℝ)) = (N : ℝ) / (((2 * k + 1) * 3 ^ (2 * k + 1) : ℕ) : ℝ) := by
      push_cast; rw [one_div, inv_pow]; field_simp
    rw [e]
    have hpos : 0 < (2 * k + 1) * 3 ^ (2 * k + 1) := by positivity
    generalize (2 * k + 1) * 3 ^ (2 * k + 1) = D at *
    refine ⟨Nat.cast_div_le, ?_⟩
    rw [div_le_iff₀ (by exact_mod_cast hpos)]
    have := (Nat.lt_div_mul_add hpos (a := N)).le
    have h2 : N ≤ (N / D + 1) * D := by rw [add_mul, one_mul]; exact this
    exact_mod_cast h2
  induction n with
  | zero => have := key 0; simpa [lnSum] using this
  | succ n ih =>
    have := key (n + 1)
    rw [sum_range_succ, mul_add, lnSum, Nat.cast_add]
    push_cast at this ih ⊢
    constructor <;> linarith [this.1, this.2, ih.1, ih.2]

/-- The first 130 hexadecimal digits of the kit's table -/
def ln2Digits : ℕ :=
  0x2c5c85fdf473de6af278ece600fcbdabd03cd0c99ca62d8b628345d6e2eabe8af9ee1d881b7aeb26156554bed2be86c43b4bab8d704e085109d5ceca445a6e094f

set_option maxRecDepth 8000 in
/-- **The digits are right**: `d ≤ 2⁵¹⁸ ln 2 ≤ d + 1`. -/
theorem ln2_digits : (ln2Digits : ℝ) * 2 ^ (-518 : ℤ) ≤ log 2 ∧ log 2 ≤ (ln2Digits + 1) * 2 ^ (-518 : ℤ) := by
  have h := artanh_tail (σ := 1 / 3) (by rw [abs_of_pos (by norm_num)]) 180
  have e : log (1 + 1 / 3) - log (1 - 1 / 3) = log 2 := by
    rw [← log_div (by norm_num) (by norm_num)]; norm_num
  rw [e, abs_of_pos (by norm_num : (0 : ℝ) < 1 / 3)] at h
  obtain ⟨s1, s2⟩ := lnSum_spec (2 ^ 82 * 2 ^ 518) 180
  have c1 : ln2Digits * 2 ^ 82 + 2 ^ 42 ≤ 2 * lnSum (2 ^ 82 * 2 ^ 518) 180 := by decide +kernel
  have c2 : 2 * (lnSum (2 ^ 82 * 2 ^ 518) 180 + 181) + 2 ^ 42 ≤ (ln2Digits + 1) * 2 ^ 82 := by decide +kernel
  have t : 2 * (1 / 3 : ℝ) ^ (2 * (180 + 1) + 1) ≤ 1 / 2 ^ 42 / 2 ^ 518 := by
    rw [one_div_pow, mul_one_div, div_div, ← pow_add, div_le_div_iff₀ (by positivity) (by positivity)]
    have : 2 * 2 ^ (42 + 518) ≤ 1 * 3 ^ (2 * (180 + 1) + 1) := by decide +kernel
    exact_mod_cast this
  generalize ∑ i ∈ range (180 + 1), (1 / 3 : ℝ) ^ (2 * i + 1) / ((2 * i + 1 : ℕ) : ℝ) = S at *
  have c1' : (ln2Digits : ℝ) * 2 ^ 82 + 2 ^ 42 ≤ 2 * lnSum (2 ^ 82 * 2 ^ 518) 180 := by exact_mod_cast c1
  have c2' : 2 * ((lnSum (2 ^ 82 * 2 ^ 518) 180 : ℝ) + 181) + 2 ^ 42 ≤ (ln2Digits + 1) * 2 ^ 82 := by exact_mod_cast c2
  generalize lnSum (2 ^ 82 * 2 ^ 518) 180 = q at *
  generalize (ln2Digits : ℝ) = d at *
  have h := h.trans t
  have e2 : (2 : ℝ) ^ (-518 : ℤ) = 1 / 2 ^ 518 := by rw [zpow_neg, one_div]; rfl
  have hA : (0 : ℝ) < 2 ^ 518 := by positivity
  rw [Nat.cast_mul, Nat.cast_pow, Nat.cast_pow, Nat.cast_two] at s1 s2
  rw [e2, mul_one_div, mul_one_div]
  generalize (2 : ℝ) ^ 518 = A at *
  rw [le_div_iff₀ hA, ← abs_of_pos hA, ← abs_mul] at h
  have h := abs_le.1 h
  rw [div_le_iff₀ hA, le_div_iff₀ hA]
  rw [show (1 : ℝ) / 2 ^ 42 = (2 ^ 42)⁻¹ from one_div _] at h
  norm_num at h s1 s2 c1' c2' ⊢
  constructor <;> linarith [h.1, h.2, s1, s2, mul_comm A S, mul_assoc (4835703278458516698824704 : ℝ) A S, mul_sub_right_distrib (log 2 / 2) S A]

/-- `ln2`, cut to the width wanted -/
def ln2B (P s : ℕ) : Ball := widen P s (norm 512 false ln2Digits (-518) (pow2 (-518)))

theorem mem_ln2 (s : ℕ) : log 2 ∈ ln2B P s ∧ WF P (ln2B P s) := by
  obtain ⟨h1, h2⟩ := ln2_digits
  have h : log 2 ∈ norm 512 false ln2Digits (-518) (pow2 (-518)) := by
    refine mem_norm (wf_pow2 _) ?_
    rw [val_pow2, abs_le]
    have e1 : ((sgn false : ℤ) : ℝ) = 1 := by simp [sgn]
    rw [e1, one_mul]
    generalize (2 : ℝ) ^ (-518 : ℤ) = e at *
    generalize (ln2Digits : ℝ) = d at *
    have : 0 ≤ e := by linarith
    constructor <;> linarith
  have w : WF 512 (norm 512 false ln2Digits (-518) (pow2 (-518))) := norm_wf (wf_pow2 _)
  exact ⟨mem_widen w h, widen_wf w⟩

/-! ### The kit's own square root is one the functions can use -/

open Classical in
/-- `sqrt_b` as a `Root` -/
noncomputable def kitRoot (A : Interval.Arith) {P : ℕ} (hP : 0 < P) (start : ℕ → ℕ)
    (hs : ∀ n, 0 < n → 0 < start n ∧ n < (start n + 1) * (start n + 1)) : Root P where
  fn := fun b => sqrt A P b (if h : (lowerAbs P b).WF ∧ (lowerAbs P b).m ≠ 0 then (Mag.exists_sqrtArg false h.1 h.2).choose
    else ⟨false, 0⟩) start
  mem := by
    intro b x hb hx
    split
    · rename_i h
      obtain ⟨h1, h2⟩ := (Mag.exists_sqrtArg false h.1 h.2).choose_spec
      exact mem_sqrt A hb hP h1 h2 hs hx
    · rename_i h
      have h0 : (lowerAbs P b).m = 0 := by
        by_contra hc; exact h ⟨subDown_wf (magDown_wf _), hc⟩
      refine mem_sqrt A hb hP (by simp [Interval.Fl.fin, Interval.INF]) ?_ hs hx
      simp only [Mag.sqrtArg, h0]
      split_ifs <;> simp_all [Interval.Fl.r, Interval.units]
  wf := by
    intro b hb
    unfold sqrt
    split_ifs <;> first | exact wf_nan | exact ⟨Or.inl rfl, wf_zero⟩ |
      exact norm_wf (addUp_wf (wf_pow2 _) (divUp_wf _ _))
  nan := by intro b h; simp [sqrt, h, nanB]

end GRKitChecks.Balls.Ball
