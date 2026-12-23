/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Balls

/-!
# Hulls, inflation, change of width (GRKit `grkit-prec`, `real.rs` and `ball.rs`)

The tools that the transcendental functions in `BallFunctions.lean` are built from, each with its enclosure.
-/

namespace GRKitChecks.Balls

open Mag

lemma Mag.max_wf (c : Bool) {a b : Mag} (ha : a.WF) (hb : b.WF) : (if c = true then a else b).WF := by
  split <;> assumption

/-- `Mag::pow_up` -/
def Mag.powUp (a : Mag) (n : ℕ) : Mag := (fun r => Mag.mul true r a)^[n] (pow2 0)

theorem Mag.pow_up (a : Mag) (n : ℕ) : a.val ^ n ≤ (a.powUp n).val ∧ (a.powUp n).WF := by
  induction n with
  | zero => exact ⟨by simp [powUp, val_pow2], wf_pow2 0⟩
  | succ n ih =>
    have e : a.powUp (n + 1) = Mag.mul true (a.powUp n) a := by
      simp only [powUp, Function.iterate_succ_apply']
    rw [e, pow_succ]
    exact ⟨(mul_le_mul_of_nonneg_right ih.1 a.val_nonneg).trans (mul_up _ _), mul_wf _ _ _⟩

/-- `Mag::from_f64_up`: exact, since a binary64 significand has 53 bits -/
theorem Mag.from_f64_up {m : ℕ} (hm : m < 2 ^ 53) (e : ℤ) : (fromU128 m e true).val = m * 2 ^ e :=
  fromU128_exact e true (Nat.size_le.2 (hm.trans (by norm_num)))

namespace Ball
variable {P : ℕ}

/-! ### NaN spreads -/

lemma add_nan_right {a b : Ball} (h : b.nan = true) : (add P a b).nan = true := by simp [add, addSigned, h, nanB]
lemma add_nan_left {a b : Ball} (h : a.nan = true) : (add P a b).nan = true := by simp [add, addSigned, h, nanB]
lemma divNat_nan {a : Ball} (h : a.nan = true) (k : ℕ) : (divNat P a k).nan = true := by simp [divNat, h, nanB]

/-! ### The results keep their shape -/

lemma add_wf {a b : Ball} (ha : WF P a) (hb : WF P b) : WF P (add P a b) := by
  have hw := addUp_wf ha.2 hb.2
  unfold add addSigned
  split
  · exact wf_nan
  split
  · exact ⟨ha.1, hw⟩
  split
  · exact ⟨hb.1, hw⟩
  have h : ∀ xn xm xe yn ym ye, WF P (addCore P xn xm xe yn ym ye (addUp a.r b.r)) := by
    intro xn xm xe yn ym ye
    unfold addCore; dsimp only
    split_ifs <;> first | exact norm_wf hw | exact norm_wf (addUp_wf hw (wf_pow2 _))
  split <;> exact h _ _ _ _ _ _

lemma mul_wf (a b : Ball) : WF P (mul P a b) := by
  unfold mul
  split
  · exact wf_nan
  dsimp only
  have h : (addUp (addUp (Mag.mul true (magUp P a) b.r) (Mag.mul true (magUp P b) a.r)) (Mag.mul true a.r b.r)).WF :=
    addUp_wf (addUp_wf (Mag.mul_wf _ _ _) (Mag.mul_wf _ _ _)) (Mag.mul_wf _ _ _)
  split
  · exact ⟨Or.inl rfl, h⟩
  · exact norm_wf h

lemma divNat_wf (a : Ball) (k : ℕ) : WF P (divNat P a k) := by
  unfold divNat
  split
  · exact wf_nan
  dsimp only
  split
  · exact ⟨Or.inl rfl, divUp_wf _ _⟩
  · refine norm_wf ?_
    split
    · exact addUp_wf (divUp_wf _ _) (wf_pow2 _)
    · exact divUp_wf _ _

lemma div_wf (a b : Ball) : WF P (div P a b) := by
  unfold div
  split
  · exact wf_nan
  split
  · exact wf_nan
  dsimp only
  split
  · exact wf_nan
  split
  · exact ⟨Or.inl rfl, divUp_wf _ _⟩
  · refine norm_wf ?_
    split
    · exact addUp_wf (divUp_wf _ _) (wf_pow2 _)
    · exact divUp_wf _ _

/-! ### Midpoint, sign, scale, size -/

/-- `mid_ball` -/
def midB (b : Ball) : Ball := if b.nan = true then nanB else { b with r := Mag.zero }

lemma mem_midB (b : Ball) : b.mid ∈ midB b := by
  unfold midB; split
  · exact mem_nan _
  · right; simp [mid, mabs]

lemma midB_wf {b : Ball} (h : WF P b) : WF P (midB b) := by
  unfold midB; split
  · exact wf_nan
  · exact ⟨h.1, wf_zero⟩

lemma midB_mid {b : Ball} (h : b.nan = false) : (midB b).mid = b.mid := by simp [midB, h, mid, mabs]

/-- `neg_b` -/
def negB (b : Ball) : Ball := if b.m = 0 then b else { b with neg := !b.neg }

lemma mem_negB {b : Ball} {x : ℝ} (h : x ∈ b) : -x ∈ negB b := by
  unfold negB
  rcases h with h | h
  · left; split <;> exact h
  split
  · rename_i hm; right
    have : b.mid = 0 := by simp [mid, mabs, hm]
    rw [this, sub_zero] at h; rwa [this, sub_zero, abs_neg]
  · right
    have : ({ b with neg := !b.neg } : Ball).mid = -b.mid := by unfold mid mabs sgn; cases b.neg <;> simp
    rw [this, ← neg_sub', abs_neg]; exact h

lemma negB_wf {b : Ball} (h : WF P b) : WF P (negB b) := by unfold negB; split <;> exact h
lemma negB_nan {b : Ball} (h : b.nan = true) : (negB b).nan = true := by unfold negB; split <;> exact h

/-- `mul_2exp` -/
def scale (b : Ball) (k : ℤ) : Ball := { b with e := if b.m = 0 then b.e else b.e + k, r := mul2 b.r k }

lemma mem_scale {b : Ball} {x : ℝ} (h : x ∈ b) (k : ℤ) : x * 2 ^ k ∈ scale b k := by
  rcases h with h | h
  · exact Or.inl h
  right
  have e : (scale b k).mid = b.mid * 2 ^ k := by
    unfold mid mabs scale; dsimp only
    split
    · rename_i hm; simp [hm]
    · rw [zpow_add₀ two_ne]; ring
  have : (0 : ℝ) < 2 ^ k := by positivity
  rw [e, ← sub_mul, abs_mul, abs_of_pos this]
  show _ ≤ (mul2 b.r k).val
  rw [val_mul2]; exact mul_le_mul_of_nonneg_right h this.le

lemma scale_wf {b : Ball} (h : WF P b) (k : ℤ) : WF P (scale b k) := ⟨h.1, mul2_wf h.2 k⟩

/-- `abs_up_mag` -/
def absUp (P : ℕ) (b : Ball) : Mag := addUp (magUp P b) b.r

lemma absUp_wf {b : Ball} (h : WF P b) : (absUp P b).WF := addUp_wf (magUp_wf b) h.2

/-- `|x| ≤ abs_up` over the ball -/
theorem le_absUp {b : Ball} (hb : WF P b) (hn : b.nan = false) {x : ℝ} (hx : x ∈ b) : |x| ≤ (absUp P b).val := by
  have hx : |x - b.mid| ≤ b.r.val := (mem_def.1 hx).resolve_left (by simp [hn])
  have h1 := mabs_le_magUp (P := P) b
  have h2 := add_up (magUp_wf (P := P) b) hb.2
  have h3 : |x| ≤ |x - b.mid| + |b.mid| := by simpa using abs_add_le (x - b.mid) b.mid
  rw [abs_mid] at h3
  unfold absUp; linarith

/-- `inflate_mag` -/
def inflate (b : Ball) (e : Mag) : Ball := { b with r := addUp b.r e }

theorem mem_inflate {b : Ball} {e : Mag} (hb : WF P b) (he : e.WF) {x y : ℝ} (hx : x ∈ b)
    (h : b.nan = false → |y - x| ≤ e.val) : y ∈ inflate b e := by
  cases hn : b.nan with
  | true => exact Or.inl hn
  | false =>
    have hx : |x - b.mid| ≤ b.r.val := (mem_def.1 hx).resolve_left (by simp [hn])
    right
    show |y - b.mid| ≤ (addUp b.r e).val
    have h1 := h hn; have h2 := add_up hb.2 he
    have : |y - b.mid| ≤ |y - x| + |x - b.mid| := by simpa using abs_add_le (y - x) (x - b.mid)
    linarith

lemma inflate_wf {b : Ball} {e : Mag} (hb : WF P b) (he : e.WF) : WF P (inflate b e) := ⟨hb.1, addUp_wf hb.2 he⟩

/-- `from_mag` -/
def ofMag (P : ℕ) (a : Mag) : Ball := ofInt P a.m a.e

lemma mem_ofMag (a : Mag) : a.val ∈ ofMag P a := by
  have := mem_ofInt (P := P) a.m a.e; simpa [ofMag, Mag.val] using this

lemma ofMag_wf (a : Mag) : WF P (ofMag P a) := ofInt_wf _ _

/-- `endpoints` -/
def ends (P : ℕ) (b : Ball) : Ball × Ball := (sub P (midB b) (ofMag P b.r), add P (midB b) (ofMag P b.r))

lemma mem_ends {b : Ball} (h : WF P b) :
    (b.mid - b.r.val ∈ (ends P b).1 ∧ WF P (ends P b).1) ∧ (b.mid + b.r.val ∈ (ends P b).2 ∧ WF P (ends P b).2) :=
  ⟨⟨mem_sub (midB_wf h) (ofMag_wf _) (mem_midB b) (mem_ofMag _), sub_wf (midB_wf h) (ofMag_wf _)⟩,
    mem_add (midB_wf h) (ofMag_wf _) (mem_midB b) (mem_ofMag _), add_wf (midB_wf h) (ofMag_wf _)⟩

/-! ### The hull -/

/-- `hull_b` -/
def hull (P : ℕ) (a b : Ball) : Ball :=
  if a.nan = true ∨ b.nan = true then nanB
  else
    let s := midB (scale (add P (midB a) (midB b)) (-1))
    let da := addUp (absUp P (sub P s (midB a))) a.r
    let db := addUp (absUp P (sub P s (midB b))) b.r
    inflate s (if gt db da = true then db else da)

/-- **`hull_b` holds everything between a point of one ball and a point of the other.** -/
theorem mem_hull {a b : Ball} (ha : WF P a) (hb : WF P b) {x y z : ℝ} (hx : x ∈ a) (hy : y ∈ b)
    (hz : (x ≤ z ∧ z ≤ y) ∨ (y ≤ z ∧ z ≤ x)) : z ∈ hull P a b := by
  unfold hull
  split
  · exact mem_nan _
  rename_i hn
  push Not at hn
  have na : a.nan = false := by simpa using hn.1
  have nb : b.nan = false := by simpa using hn.2
  dsimp only
  have hsw : WF P (midB (scale (add P (midB a) (midB b)) (-1))) := midB_wf (scale_wf (add_wf (midB_wf ha) (midB_wf hb)) _)
  have hsm := mem_midB (scale (add P (midB a) (midB b)) (-1))
  generalize midB (scale (add P (midB a) (midB b)) (-1)) = s at *
  generalize (scale (add P (midB a) (midB b)) (-1)).mid = c at *
  have key : ∀ {q : Ball} {w : ℝ}, WF P q → q.nan = false → w ∈ q → s.nan = false →
      |w - c| ≤ (addUp (absUp P (sub P s (midB q))) q.r).val := by
    intro q w hq nq hw ns
    have h1 : (sub P s (midB q)).nan = false := by
      have hN : ∀ n m e r, (norm P n m e r).nan = false := fun n m e r => by unfold norm; split <;> [rfl; (split <;> rfl)]
      have hm : (midB q).nan = false := by simp [midB, nq]
      unfold sub addSigned
      rw [ite_eq_right (by simp [ns, hm])]
      split
      · exact ns
      split
      · rfl
      have hC : ∀ xn xm xe yn ym ye r, (addCore P xn xm xe yn ym ye r).nan = false := by
        intro xn xm xe yn ym ye r; unfold addCore; dsimp only
        split_ifs <;> exact hN _ _ _ _
      split <;> exact hC _ _ _ _ _ _ _
    have h2 := le_absUp (sub_wf hsw (midB_wf hq)) h1 (mem_sub hsw (midB_wf hq) hsm (mem_midB q))
    have h3 : |w - q.mid| ≤ q.r.val := (mem_def.1 hw).resolve_left (by simp [nq])
    have h4 := add_up (absUp_wf (sub_wf hsw (midB_wf hq))) hq.2
    have h5 : |w - c| ≤ |w - q.mid| + |q.mid - c| := by simpa using abs_add_le (w - q.mid) (q.mid - c)
    rw [abs_sub_comm] at h2
    linarith
  have wa : (addUp (absUp P (sub P s (midB a))) a.r).WF := addUp_wf (absUp_wf (sub_wf hsw (midB_wf ha))) ha.2
  have wb : (addUp (absUp P (sub P s (midB b))) b.r).WF := addUp_wf (absUp_wf (sub_wf hsw (midB_wf hb))) hb.2
  refine mem_inflate hsw (Mag.max_wf _ wb wa) hsm fun ns => ?_
  have k1 := key ha na hx ns; have k2 := key hb nb hy ns
  generalize addUp (absUp P (sub P s (midB a))) a.r = da at *
  generalize addUp (absUp P (sub P s (midB b))) b.r = db at *
  have hm : da.val ≤ (if gt db da = true then db else da).val ∧ db.val ≤ (if gt db da = true then db else da).val := by
    by_cases hg : gt db da = true
    · rw [ite_eq_left hg]; exact ⟨((gt_iff wb wa).1 hg).le, le_rfl⟩
    · rw [ite_eq_right hg]; exact ⟨le_rfl, not_lt.1 fun h => hg ((gt_iff wb wa).2 h)⟩
  have k1 := abs_le.1 (k1.trans hm.1); have k2 := abs_le.1 (k2.trans hm.2)
  rw [abs_le]
  rcases hz with ⟨h1, h2⟩ | ⟨h1, h2⟩ <;> constructor <;> linarith [k1.1, k1.2, k2.1, k2.2]

lemma hull_wf {a b : Ball} (ha : WF P a) (hb : WF P b) : WF P (hull P a b) := by
  unfold hull
  split
  · exact wf_nan
  dsimp only
  have hsw : WF P (midB (scale (add P (midB a) (midB b)) (-1))) := midB_wf (scale_wf (add_wf (midB_wf ha) (midB_wf hb)) _)
  exact inflate_wf hsw (Mag.max_wf _ (addUp_wf (absUp_wf (sub_wf hsw (midB_wf hb))) hb.2)
    (addUp_wf (absUp_wf (sub_wf hsw (midB_wf ha))) ha.2))

/-! ### Sign, width, whole part -/

/-- `is_pos` -/
def isPos (P : ℕ) (b : Ball) : Bool := !b.nan && !b.neg && decide (b.m ≠ 0) && decide ((lowerAbs P b).m ≠ 0)

theorem isPos_sound {b : Ball} (hb : WF P b) (h : isPos P b = true) {x : ℝ} (hx : x ∈ b) : 0 < x := by
  simp only [isPos, Bool.and_eq_true, Bool.not_eq_true', decide_eq_true_eq] at h
  have := (sign_of_lower hb h.1.1.1 h.2 hx).1
  simpa [sgn, h.1.1.2] using this

/-- `widen` to a `P'`-bit midpoint, the low `s` bits of the significand dropped (`s = 0` when the target is wide enough) -/
def widen (P' s : ℕ) (b : Ball) : Ball :=
  if b.nan = true then nanB
  else norm P' b.neg (b.m / 2 ^ s) (b.e + s) (if b.m % 2 ^ s ≠ 0 then addUp b.r (pow2 (b.e + s)) else b.r)

theorem mem_widen {P' s : ℕ} {b : Ball} (hb : WF P b) {x : ℝ} (hx : x ∈ b) : x ∈ widen P' s b := by
  unfold widen
  split
  · exact mem_nan _
  rename_i hn
  have hx := (mem_def.1 hx).resolve_left hn
  have hr : (if b.m % 2 ^ s ≠ 0 then addUp b.r (pow2 (b.e + s)) else b.r).WF := by
    split
    · exact addUp_wf hb.2 (wf_pow2 _)
    · exact hb.2
  refine mem_norm hr ?_
  obtain ⟨c1, c2⟩ := cut (m := b.m) (s := s) b.e
  have e : x - sgn b.neg * (((b.m / 2 ^ s : ℕ) : ℝ) * 2 ^ (b.e + s)) =
      (x - b.mid) + sgn b.neg * ((b.m : ℝ) * 2 ^ b.e - (b.m / 2 ^ s : ℕ) * 2 ^ (b.e + s)) := by unfold mid mabs; ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, sgn_abs, one_mul, abs_of_nonneg c1]
  split
  · rename_i h
    rw [ite_eq_left h] at c2
    refine le_trans ?_ (add_up hb.2 (wf_pow2 _)); rw [val_pow2]; linarith
  · rename_i h
    rw [ite_eq_right h] at c2; linarith

lemma widen_wf {P' s : ℕ} {b : Ball} (hb : WF P b) : WF P' (widen P' s b) := by
  unfold widen
  split
  · exact wf_nan
  · refine norm_wf ?_
    split
    · exact addUp_wf hb.2 (wf_pow2 _)
    · exact hb.2

/-- `round_mid` for a fractional midpoint `m/2^s`: the bits above the point plus the first one below -/
def roundMag (m s : ℕ) : ℕ := m / 2 ^ s + m / 2 ^ (s - 1) % 2

/-- **`round_mid` is the nearest whole number**, halves away from zero. (With `s` above the bit length both parts are
0, as the code has it.) -/
theorem round_mid {m s : ℕ} (hs : 0 < s) :
    (roundMag m s : ℝ) - 1 / 2 ≤ m / 2 ^ s ∧ (m : ℝ) / 2 ^ s < roundMag m s + 1 / 2 := by
  obtain ⟨t, rfl⟩ : ∃ t, s = t + 1 := ⟨s - 1, by omega⟩
  have e : m / 2 ^ (t + 1) = m / 2 ^ t / 2 := by rw [pow_succ, Nat.div_div_eq_div_mul]
  have h1 := Nat.div_add_mod m (2 ^ t)
  have h2 := Nat.mod_lt m (show 0 < 2 ^ t by positivity)
  unfold roundMag
  rw [e, Nat.add_sub_cancel]
  generalize m / 2 ^ t = q at *
  generalize m % 2 ^ t = r at *
  have h3 := Nat.div_add_mod q 2
  have h4 := Nat.mod_lt q two_pos
  generalize q / 2 = a at *
  generalize q % 2 = b at *
  have hp : (0 : ℝ) < 2 ^ t := by positivity
  have hm : (m : ℝ) = 2 ^ t * (2 * a + b) + r := by rw [← h1, ← h3]; push_cast; ring
  have hr : (r : ℝ) < 2 ^ t := by exact_mod_cast h2
  have hr0 : (0 : ℝ) ≤ r := by positivity
  have hb : (b : ℝ) = 0 ∨ (b : ℝ) = 1 := by
    interval_cases b
    · left; simp
    · right; simp
  rw [pow_succ, hm, le_div_iff₀ (by positivity), div_lt_iff₀ (by positivity)]
  push_cast
  rcases hb with hb | hb <;> rw [hb] <;> constructor <;> nlinarith

end Ball

end GRKitChecks.Balls
