/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Carlson
import Mathlib.Analysis.Calculus.SmoothSeries
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Normed.Ring.InfiniteSum
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.Calculus.MeanValue

/-!
# Carlson's series and its error (GRKit `grkit-prec/ell.rs`, `carlson_rf`, `rj`)

Once duplication has pulled the arguments together, `x_i = A(1 − X_i)` with every `|X_i| ≤ ε` small, and

    ∏ (1 − X_i t)^(−b_i) = Σ T_N tᴺ,   N T_N = Σ_{k=1}^N s_k T_{N−k},   s_k = Σ b_i X_i^k.

`dirichlet` in the code runs that recurrence. This file proves that the recurrence gives the function, that
`|T_N| ≤ C_N εᴺ` with `C_N = (c)_N/N!`, `c = Σ b_i`, and so bounds the error of stopping after any number of terms,
the five that `carlson_rf` and `rj` keep among them.
-/

namespace GRKitChecks.Carlson

open Real Set MeasureTheory Finset

/-- `C_N = (c)_N/N!` -/
noncomputable def coef (c : ℝ) : ℕ → ℝ
  | 0 => 1
  | n + 1 => coef c n * (n + c) / (n + 1)

lemma coef_pos {c : ℝ} (hc : 0 < c) (n : ℕ) : 0 < coef c n := by
  induction n with
  | zero => simp [coef]
  | succ n ih => rw [coef]; positivity

/-- `c Σ_{j ≤ n} C_j = (n + 1) C_{n+1}` -/
lemma coef_sum (c : ℝ) (n : ℕ) : c * ∑ j ∈ range (n + 1), coef c j = (n + 1) * coef c (n + 1) := by
  have h : ∀ n : ℕ, ((n : ℝ) + 1) * coef c (n + 1) = coef c n * (n + c) := fun n => by rw [coef]; field_simp
  induction n with
  | zero => simp [coef]
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih, h (n + 1)]; push_cast; ring

/-- From the second on, each coefficient is at most `7/4` of the one before, for `c ≤ 5/2`. -/
lemma coef_ratio {c : ℝ} (hc : 0 < c) (hc2 : c ≤ 5 / 2) (n k : ℕ) (hn : 1 ≤ n) :
    coef c (n + k) ≤ coef c n * (7 / 4) ^ k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [← add_assoc, coef, pow_succ, ← mul_assoc, mul_div_assoc]
    have h0 := coef_pos hc (n + k)
    have hn' : (1 : ℝ) ≤ n := by exact_mod_cast hn
    refine mul_le_mul ih ?_ (by positivity) (by have := coef_pos hc n; positivity)
    rw [div_le_iff₀ (by positivity)]; push_cast; nlinarith [(Nat.cast_nonneg k : (0 : ℝ) ≤ k)]

section Series
variable {ι : Type*} [Fintype ι] {b X : ι → ℝ} {T : ℕ → ℝ} {c ε : ℝ}

/-- `s_k` -/
def psum (b X : ι → ℝ) (k : ℕ) : ℝ := ∑ i, b i * X i ^ k

omit [Fintype ι] in
/-- Differentiating a series term by term -/
lemma series_deriv {u : ℕ → ℝ} (hu : Summable u) {t : ℝ}
    (hbd : ∀ (n : ℕ) (y : ℝ), y ∈ Ioo (-2 : ℝ) 2 → ‖T n * (n * y ^ (n - 1))‖ ≤ u n)
    (hs0 : Summable fun n => T n * (0 : ℝ) ^ n) (ht : t ∈ Ioo (-2 : ℝ) 2) :
    HasDerivAt (fun z => ∑' n, T n * z ^ n) (∑' n : ℕ, T n * (n * t ^ (n - 1))) t := by
  have hdn : ∀ (n : ℕ) (y : ℝ), y ∈ Ioo (-2 : ℝ) 2 → HasDerivAt (fun y => T n * y ^ n) (T n * (n * y ^ (n - 1))) y :=
    fun n y _ => (hasDerivAt_pow n y).const_mul (T n)
  have := hasDerivAt_tsum_of_isPreconnected (𝕜 := ℝ) (F := ℝ) (g := fun n y => T n * y ^ n)
    (g' := fun n y => T n * (n * y ^ (n - 1))) hu isOpen_Ioo isPreconnected_Ioo hdn hbd (y₀ := 0) (by norm_num) hs0 ht
  exact this

/-- What `dirichlet` computes -/
structure Rec (b X : ι → ℝ) (T : ℕ → ℝ) : Prop where
  zero : T 0 = 1
  succ : ∀ n : ℕ, ((n : ℝ) + 1) * T (n + 1) = ∑ k ∈ range (n + 1), psum b X (k + 1) * T (n - k)

omit [Fintype ι] in
/-- The recurrence has a solution, whatever the `s_k`. -/
lemma rec_exists_aux (s : ℕ → ℝ) : ∃ T : ℕ → ℝ, T 0 = 1 ∧
    ∀ n : ℕ, ((n : ℝ) + 1) * T (n + 1) = ∑ k ∈ range (n + 1), s (k + 1) * T (n - k) := by
  let F : (n : ℕ) → ((m : ℕ) → m < n → ℝ) → ℝ := fun n f => match n, f with
    | 0, _ => 1
    | n + 1, f => (∑ k : Fin (n + 1), s (k + 1) * f (n - k) (by omega)) / ((n : ℝ) + 1)
  refine ⟨fun n => Nat.strongRec F n, ?_, fun n => ?_⟩
  · simp [Nat.strongRec_eq, F]
  · beta_reduce
    conv_lhs => rw [Nat.strongRec_eq]
    simp only [F]
    rw [mul_div_cancel₀ _ (by positivity), Finset.sum_range]

lemma rec_exists (b X : ι → ℝ) : ∃ T, Rec b X T :=
  let ⟨T, h0, h1⟩ := rec_exists_aux (psum b X)
  ⟨T, h0, h1⟩

lemma psum_le (hb : ∀ i, 0 ≤ b i) (hc : ∑ i, b i = c) (hX : ∀ i, |X i| ≤ ε) (k : ℕ) :
    |psum b X k| ≤ c * ε ^ k := by
  rw [← hc, sum_mul]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i _ => ?_)
  rw [abs_mul, abs_of_nonneg (hb i), abs_pow]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) (hX i) k) (hb i)

/-- **`|T_N| ≤ C_N εᴺ`** -/
theorem term_le (h : Rec b X T) (hb : ∀ i, 0 ≤ b i) (hc : ∑ i, b i = c) (hc0 : 0 < c) (hε : 0 ≤ ε)
    (hX : ∀ i, |X i| ≤ ε) (n : ℕ) : |T n| ≤ coef c n * ε ^ n := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    match n with
    | 0 => simp [h.zero, coef]
    | n + 1 =>
      have hn : (0 : ℝ) < n + 1 := by positivity
      refine le_of_mul_le_mul_left ?_ hn
      calc ((n : ℝ) + 1) * |T (n + 1)| = |∑ k ∈ range (n + 1), psum b X (k + 1) * T (n - k)| := by
            rw [← h.succ, abs_mul, abs_of_pos hn]
        _ ≤ ∑ k ∈ range (n + 1), c * ε ^ (n + 1) * coef c (n - k) := by
            refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun k hk => ?_)
            have hk : k ≤ n := by simpa [Nat.lt_succ_iff] using hk
            rw [abs_mul]
            refine (mul_le_mul (psum_le hb hc hX _) (ih (n - k) (by omega)) (abs_nonneg _) (by positivity)).trans ?_
            rw [show n + 1 = (k + 1) + (n - k) by omega, pow_add]
            have : k + 1 + (n - k) - 1 - k = n - k := by omega
            exact le_of_eq (by ring)
        _ = ((n : ℝ) + 1) * (coef c (n + 1) * ε ^ (n + 1)) := by
            rw [← mul_sum]
            have := coef_sum c n
            rw [← mul_assoc, ← this]
            have e : ∑ k ∈ range (n + 1), coef c (n - k) = ∑ j ∈ range (n + 1), coef c j := by
              simpa using sum_range_reflect (fun j => coef c j) (n + 1)
            rw [e]; ring

/-- The error left after the terms up to `K` -/
noncomputable def tail (c ε : ℝ) (K : ℕ) : ℝ := coef c (K + 1) * ε ^ (K + 1) / (1 - 7 / 4 * ε)

variable (h : Rec b X T) (hb : ∀ i, 0 ≤ b i) (hc : ∑ i, b i = c) (hc0 : 0 < c) (hc2 : c ≤ 5 / 2) (hε : 0 ≤ ε)
  (hε4 : ε ≤ 1 / 4) (hX : ∀ i, |X i| ≤ ε)
include h hb hc hc0 hc2 hε hε4 hX

lemma term_geom (n k : ℕ) (hn : 1 ≤ n) : |T (n + k)| ≤ coef c n * ε ^ n * (7 / 4 * ε) ^ k := by
  refine (term_le h hb hc hc0 hε hX _).trans ?_
  rw [mul_pow, pow_add]
  have := coef_ratio hc0 hc2 n k hn
  calc _ ≤ coef c n * (7 / 4) ^ k * (ε ^ n * ε ^ k) := by gcongr
    _ = _ := by ring

lemma term_two (n : ℕ) : |T (n + 1)| ≤ c * (7 / 16) ^ (n + 1) := by
  have h1 := term_geom h hb hc hc0 hc2 hε hε4 hX 1 n le_rfl
  rw [add_comm] at h1
  refine h1.trans ?_
  have e : coef c 1 = c := by simp [coef]
  rw [e, pow_one, pow_succ, mul_assoc]
  refine mul_le_mul_of_nonneg_left ?_ hc0.le
  rw [mul_comm]
  exact mul_le_mul (pow_le_pow_left₀ (by positivity) (by linarith) n) (by linarith) hε (by positivity)

lemma term_norm (n : ℕ) : |T n| ≤ (c + 1) * (7 / 16) ^ n := by
  match n with
  | 0 => simp [h.zero]; linarith
  | n + 1 =>
    refine (term_two h hb hc hc0 hc2 hε hε4 hX n).trans ?_
    gcongr; linarith

lemma summable_terms {t : ℝ} (ht : |t| < 2) : Summable fun n => ‖T n * t ^ n‖ := by
  refine Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun n => ?_)
    ((summable_geometric_of_lt_one (r := 7 / 8) (by norm_num) (by norm_num)).mul_left (c + 1))
  rw [norm_mul, norm_pow, Real.norm_eq_abs, Real.norm_eq_abs]
  calc _ ≤ (c + 1) * (7 / 16) ^ n * 2 ^ n :=
        mul_le_mul (term_norm h hb hc hc0 hc2 hε hε4 hX n) (pow_le_pow_left₀ (abs_nonneg _) ht.le n)
          (by positivity) (by positivity)
    _ = _ := by rw [mul_assoc, ← mul_pow]; norm_num

omit [Fintype ι] h hb hc hc0 hc2 in
lemma one_sub_pos {t : ℝ} (ht : |t| < 2) (i : ι) : 0 < 1 - X i * t := by
  have : |X i * t| ≤ 1 / 4 * 2 := by
    rw [abs_mul]; exact mul_le_mul ((hX i).trans hε4) ht.le (abs_nonneg _) (by norm_num)
  have := (abs_le.mp this).2
  linarith

/-- `Σ_k s_{k+1} t^k = Σ_i b_i X_i/(1 − X_i t)` -/
lemma psum_series {t : ℝ} (ht : |t| < 2) :
    HasSum (fun k => psum b X (k + 1) * t ^ k) (∑ i, b i * X i / (1 - X i * t)) ∧
      Summable fun k => ‖psum b X (k + 1) * t ^ k‖ := by
  constructor
  · have : ∀ i, HasSum (fun k => b i * X i * (X i * t) ^ k) (b i * X i / (1 - X i * t)) := fun i => by
      refine (hasSum_geometric_of_abs_lt_one ?_).mul_left _
      rw [abs_mul]
      calc |X i| * |t| ≤ 1 / 4 * 2 := mul_le_mul ((hX i).trans hε4) ht.le (abs_nonneg _) (by norm_num)
        _ < 1 := by norm_num
    refine (hasSum_sum fun i _ => this i).congr_fun fun k => ?_
    rw [psum, sum_mul]; exact sum_congr rfl fun i _ => by ring
  · refine Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun k => ?_)
      ((summable_geometric_of_lt_one (r := 1 / 2) (by norm_num) (by norm_num)).mul_left c)
    rw [norm_mul, norm_pow, Real.norm_eq_abs, Real.norm_eq_abs]
    calc _ ≤ c * ε ^ (k + 1) * 2 ^ k :=
          mul_le_mul (psum_le hb hc hX _) (pow_le_pow_left₀ (abs_nonneg _) ht.le k) (by positivity) (by positivity)
      _ ≤ c * (1 / 4) ^ k * 2 ^ k := by
          gcongr
          calc ε ^ (k + 1) = ε ^ k * ε := pow_succ _ _
            _ ≤ (1 / 4) ^ k * 1 := by gcongr; linarith
            _ = _ := mul_one _
      _ = _ := by rw [mul_assoc, ← mul_pow]; norm_num

/-- The generating function's reciprocal, `∏ (1 − X_i t)^{b_i}` -/
noncomputable def recip (b X : ι → ℝ) (t : ℝ) : ℝ := exp (∑ i, b i * log (1 - X i * t))

omit h hb hc hc0 hc2 in
lemma recip_deriv {t : ℝ} (ht : |t| < 2) :
    HasDerivAt (recip b X) (-(recip b X t * ∑ i, b i * X i / (1 - X i * t))) t := by
  have h1 : ∀ i, HasDerivAt (fun t => b i * log (1 - X i * t)) (b i * (-X i / (1 - X i * t))) t := fun i => by
    have h2 : HasDerivAt (fun t => 1 - X i * t) (-X i) t := by
      simpa using ((hasDerivAt_id' t).const_mul (X i)).const_sub 1
    exact (h2.log (one_sub_pos hε hε4 hX ht i).ne').const_mul (b i)
  refine (HasDerivAt.fun_sum fun i _ => h1 i).exp.congr_deriv ?_
  rw [recip, ← mul_neg, ← sum_neg_distrib]
  congr 1; exact sum_congr rfl fun i _ => by ring

/-- `Σ T_N tᴺ` solves `g' = (Σ s_{k+1} t^k) g`. -/
lemma gen_deriv {t : ℝ} (ht : |t| < 2) :
    HasDerivAt (fun t => ∑' n, T n * t ^ n) ((∑ i, b i * X i / (1 - X i * t)) * ∑' n, T n * t ^ n) t := by
  have hu : Summable fun n : ℕ => (c + 1) * ((n : ℝ) ^ 1 * (7 / 8 : ℝ) ^ n) := by
    have h78 : ‖(7 / 8 : ℝ)‖ < 1 := by rw [Real.norm_of_nonneg (by norm_num)]; norm_num
    exact (summable_pow_mul_geometric_of_norm_lt_one (R := ℝ) 1 h78).mul_left (c + 1)
  have hbd : ∀ (n : ℕ) (y : ℝ), y ∈ Ioo (-2 : ℝ) 2 →
      ‖T n * (n * y ^ (n - 1))‖ ≤ (c + 1) * ((n : ℝ) ^ 1 * (7 / 8) ^ n) := fun n y hy => by
    have hy : |y| ≤ 2 := (abs_lt.mpr hy).le
    match n with
    | 0 => simp
    | n + 1 =>
      rw [norm_mul, norm_mul, norm_pow, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs, Nat.abs_cast,
        Nat.add_sub_cancel]
      have h1 := term_norm h hb hc hc0 hc2 hε hε4 hX (n + 1)
      have h2 : |y| ^ n ≤ 2 ^ (n + 1) :=
        (pow_le_pow_left₀ (abs_nonneg _) hy n).trans (pow_le_pow_right₀ (by norm_num) (by omega))
      calc _ ≤ (c + 1) * (7 / 16) ^ (n + 1) * (((n + 1 : ℕ) : ℝ) * 2 ^ (n + 1)) := by gcongr
        _ = (c + 1) * (((n + 1 : ℕ) : ℝ) ^ 1 * (7 / 16 * 2) ^ (n + 1)) := by rw [mul_pow]; ring
        _ = _ := by norm_num
  have hs0 : Summable fun n => T n * (0 : ℝ) ^ n := (summable_terms h hb hc hc0 hc2 hε hε4 hX (by norm_num)).of_norm
  have hd := series_deriv hu hbd hs0 (abs_lt.mp ht)
  refine hd.congr_deriv ?_
  obtain ⟨hs, hsn⟩ := psum_series h hb hc hc0 hc2 hε hε4 hX ht
  have hsd : Summable fun n : ℕ => T n * (n * t ^ (n - 1)) := Summable.of_norm_bounded hu fun n => hbd n t (abs_lt.mp ht)
  rw [← hs.tsum_eq, tsum_mul_tsum_eq_tsum_sum_range_of_summable_norm hsn
    (summable_terms h hb hc hc0 hc2 hε hε4 hX ht), hsd.tsum_eq_zero_add]
  simp only [Nat.cast_zero, zero_mul, mul_zero, zero_add, Nat.add_sub_cancel]
  refine tsum_congr fun n => ?_
  have := h.succ n
  push_cast
  calc T (n + 1) * (((n : ℝ) + 1) * t ^ n) = (((n : ℝ) + 1) * T (n + 1)) * t ^ n := by ring
    _ = _ := by
      rw [this, sum_mul]
      refine sum_congr rfl fun k hk => ?_
      have hk : k ≤ n := by simpa [Nat.lt_succ_iff] using hk
      rw [show t ^ n = t ^ k * t ^ (n - k) by rw [← pow_add]; congr 1; omega]; ring

/-- **The recurrence gives the function**: `Σ T_N tᴺ = ∏ (1 − X_i t)^(−b_i)`. -/
theorem gen_eq {t : ℝ} (ht : |t| < 2) : ∑' n, T n * t ^ n = 1 / recip b X t := by
  have hd : ∀ y ∈ Ioo (-2 : ℝ) 2, HasDerivAt (fun t => (∑' n, T n * t ^ n) * recip b X t) 0 y := fun y hy => by
    have hy' : |y| < 2 := abs_lt.mpr hy
    refine ((gen_deriv h hb hc hc0 hc2 hε hε4 hX hy').mul (recip_deriv hε hε4 hX hy')).congr_deriv ?_
    ring
  have hconst := isOpen_Ioo.is_const_of_deriv_eq_zero (s := Ioo (-2 : ℝ) 2) isPreconnected_Ioo
    (fun y hy => (hd y hy).differentiableAt.differentiableWithinAt) (fun y hy => (hd y hy).deriv)
    (x := t) (y := 0) (abs_lt.mp ht) (by norm_num)
  have h0 : ∑' n, T n * (0 : ℝ) ^ n = 1 := by
    rw [tsum_eq_single 0 (fun n hn => by simp [hn])]; simp [h.zero]
  have h1 : recip b X 0 = 1 := by simp [recip]
  simp only [h0, h1, mul_one] at hconst
  rw [eq_div_iff (show recip b X t ≠ 0 from (exp_pos _).ne')]; exact hconst

/-- **What is left out after degree `K`** -/
theorem remainder {t : ℝ} (ht0 : 0 ≤ t) (ht1 : t ≤ 1) (K : ℕ) :
    |1 / recip b X t - ∑ n ∈ range (K + 1), T n * t ^ n| ≤ tail c ε K * t ^ (K + 1) := by
  have ht : |t| < 2 := by rw [abs_of_nonneg ht0]; linarith
  have hs := (summable_terms h hb hc hc0 hc2 hε hε4 hX ht).of_norm
  rw [← gen_eq h hb hc hc0 hc2 hε hε4 hX ht, ← hs.sum_add_tsum_nat_add (K + 1), add_sub_cancel_left]
  have hr : 7 / 4 * ε < 1 := by linarith
  have hg := (hasSum_geometric_of_lt_one (by positivity) hr).mul_left (coef c (K + 1) * ε ^ (K + 1) * t ^ (K + 1))
  have := tsum_of_norm_bounded hg fun n => (?_ : ‖T (n + (K + 1)) * t ^ (n + (K + 1))‖ ≤ _)
  · rw [Real.norm_eq_abs] at this
    refine this.trans (le_of_eq ?_)
    rw [tail]; ring
  · rw [norm_mul, Real.norm_eq_abs, Real.norm_of_nonneg (by positivity), add_comm n]
    calc _ ≤ coef c (K + 1) * ε ^ (K + 1) * (7 / 4 * ε) ^ n * t ^ (K + 1) := by
          refine mul_le_mul (term_geom h hb hc hc0 hc2 hε hε4 hX (K + 1) n (by omega)) ?_ (by positivity) ?_
          · rw [pow_add]; exact mul_le_of_le_one_right (by positivity) (pow_le_one₀ ht0 ht1)
          · have := coef_pos hc0 (K + 1); positivity
      _ = _ := by ring

/-- **And after integrating** `τ^{−(q+1)}` times it, term by term: `Σ T_N/(q + N)`, off by at most
`tail/(q + K + 1)`. `q = ½` gives `R_F` and `R_C`, `q = 3/2` gives `R_J`. -/
theorem integral_error {q : ℝ} (hq : 0 < q) (K : ℕ) :
    IntegrableOn (fun τ => τ ^ (-(q + 1)) * (1 / recip b X (1 / τ))) (Ioi 1) ∧
    |(∫ τ in Ioi (1 : ℝ), τ ^ (-(q + 1)) * (1 / recip b X (1 / τ))) - ∑ n ∈ range (K + 1), T n / (q + n)| ≤
      tail c ε K / (q + K + 1) := by
  have hpow : ∀ n : ℕ, IntegrableOn (fun τ : ℝ => τ ^ (-(q + 1) - n)) (Ioi 1) ∧
      ∫ τ in Ioi (1 : ℝ), τ ^ (-(q + 1) - n) = 1 / (q + n) := fun n => by
    have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    refine ⟨integrableOn_Ioi_rpow_of_lt (by linarith) one_pos, ?_⟩
    rw [integral_Ioi_rpow_of_lt (by linarith) one_pos, one_rpow]
    rw [show -(q + 1) - n + 1 = -(q + n) by ring, neg_div_neg_eq]
  have hP : ∀ τ ∈ Ioi (1 : ℝ), τ ^ (-(q + 1)) * ∑ n ∈ range (K + 1), T n * (1 / τ) ^ n =
      ∑ n ∈ range (K + 1), T n * τ ^ (-(q + 1) - n) := fun τ hτ => by
    have hτ0 : 0 < τ := lt_trans one_pos hτ
    rw [mul_sum]; refine sum_congr rfl fun n _ => ?_
    rw [rpow_sub hτ0, rpow_natCast, one_div, inv_pow]; ring
  have hPi : IntegrableOn (fun τ : ℝ => ∑ n ∈ range (K + 1), T n * τ ^ (-(q + 1) - n)) (Ioi 1) :=
    integrable_finsetSum _ fun n _ => (hpow n).1.const_mul _
  have hbound : ∀ τ ∈ Ioi (1 : ℝ), ‖τ ^ (-(q + 1)) * (1 / recip b X (1 / τ)) -
      ∑ n ∈ range (K + 1), T n * τ ^ (-(q + 1) - n)‖ ≤ tail c ε K * τ ^ (-(q + 1) - (K + 1 : ℕ)) := fun τ hτ => by
    have hτ0 : 0 < τ := lt_trans one_pos hτ
    have h1 := remainder h hb hc hc0 hc2 hε hε4 hX (t := 1 / τ) (by positivity)
      (by rw [div_le_one hτ0]; exact le_of_lt hτ) K
    rw [← hP τ hτ, ← mul_sub, norm_mul, Real.norm_of_nonneg (by positivity), Real.norm_eq_abs, rpow_sub hτ0,
      rpow_natCast]
    refine (mul_le_mul_of_nonneg_left h1 (by positivity)).trans (le_of_eq ?_)
    rw [one_div, inv_pow]; ring
  have hmeas : AEStronglyMeasurable (fun τ => τ ^ (-(q + 1)) * (1 / recip b X (1 / τ))) (volume.restrict (Ioi 1)) := by
    unfold recip; exact (by fun_prop : Measurable _).aestronglyMeasurable
  have hDi : IntegrableOn (fun τ => τ ^ (-(q + 1)) * (1 / recip b X (1 / τ)) -
      ∑ n ∈ range (K + 1), T n * τ ^ (-(q + 1) - n)) (Ioi 1) := by
    refine Integrable.mono' ((hpow (K + 1)).1.const_mul (tail c ε K)) (hmeas.sub hPi.aestronglyMeasurable) ?_
    exact (ae_restrict_iff' measurableSet_Ioi).mpr (Filter.Eventually.of_forall hbound)
  have hGi : IntegrableOn (fun τ => τ ^ (-(q + 1)) * (1 / recip b X (1 / τ))) (Ioi 1) := by
    refine (hDi.add hPi).congr_fun (fun τ _ => ?_) measurableSet_Ioi
    simp only [Pi.add_apply, sub_add_cancel]
  refine ⟨hGi, ?_⟩
  have e : ∑ n ∈ range (K + 1), T n / (q + n) = ∫ τ in Ioi (1 : ℝ), ∑ n ∈ range (K + 1), T n * τ ^ (-(q + 1) - n) := by
    rw [integral_finsetSum _ fun n _ => (hpow n).1.const_mul _]
    exact sum_congr rfl fun n _ => by rw [integral_const_mul, (hpow n).2]; ring
  rw [e, ← integral_sub hGi hPi]
  have := norm_integral_le_of_norm_le ((hpow (K + 1)).1.const_mul (tail c ε K))
    ((ae_restrict_iff' measurableSet_Ioi).mpr (Filter.Eventually.of_forall hbound))
  rw [integral_const_mul, (hpow (K + 1)).2, Real.norm_eq_abs] at this
  refine this.trans (le_of_eq ?_)
  push_cast; ring

end Series

/-! ### The three integrals in that form -/

lemma shift_onto {A : ℝ} (hA : 0 < A) : Onto (fun τ => A * (τ - 1)) (fun _ => A) 1 0 :=
  ⟨by fun_prop, by simp, fun t _ => by simpa using ((hasDerivAt_id' t).sub_const 1).const_mul A, fun _ _ => hA,
    fun y => ⟨max 1 (y / A + 1), le_max_left _ _, by
      have := le_max_right 1 (y / A + 1)
      have h : y / A ≤ max 1 (y / A + 1) - 1 := by linarith
      rwa [div_le_iff₀' hA] at h⟩⟩

lemma exp_half_log {u : ℝ} (hu : 0 < u) : exp (1 / 2 * log u) = √u := by
  rw [sqrt_eq_rpow, rpow_def_of_pos hu]; ring_nf

lemma root_split {A τ X : ℝ} (hA : 0 < A) (hτ : 0 < τ) :
    √(A * (τ - 1) + A * (1 - X)) = √A * √τ * √(1 - X * (1 / τ)) := by
  rw [← sqrt_mul hA.le, ← sqrt_mul (by positivity)]; congr 1; field_simp; ring

lemma one_sub_pos' {X τ ε : ℝ} (hε4 : ε ≤ 1 / 4) (hX : |X| ≤ ε) (hτ : 1 < τ) : 0 < 1 - X * (1 / τ) := by
  have h0 : 0 < τ := by linarith
  have h1 : 1 / τ ≤ 1 := by rw [div_le_one h0]; exact hτ.le
  have h2 : |X * (1 / τ)| ≤ 1 / 4 * 1 := by
    rw [abs_mul, abs_of_pos (by positivity : 0 < 1 / τ)]
    exact mul_le_mul (hX.trans hε4) h1 (by positivity) (by norm_num)
  linarith [(abs_le.mp h2).2]

lemma rpow_half {τ : ℝ} (hτ : 0 < τ) : τ ^ (-((1 / 2 : ℝ) + 1)) = 1 / (√τ * τ) := by
  rw [rpow_neg hτ.le, rpow_add hτ, rpow_one, ← sqrt_eq_rpow, one_div]

lemma rpow_three_half {τ : ℝ} (hτ : 0 < τ) : τ ^ (-((3 / 2 : ℝ) + 1)) = 1 / (√τ * τ * τ) := by
  rw [rpow_neg hτ.le, show (3 / 2 : ℝ) + 1 = 1 / 2 + 1 + 1 by norm_num, rpow_add hτ, rpow_add hτ, rpow_one,
    ← sqrt_eq_rpow, one_div]

section Apply
variable {A ε : ℝ} (hA : 0 < A) (hε : 0 ≤ ε) (hε4 : ε ≤ 1 / 4)
include hA hε hε4

/-- **`rf`, `carlson_rf`: the series and its error.** With the arguments `A(1 − X_i)`, `|X_i| ≤ ε`, stopping after
degree `K` is wrong by at most `tail (3/2) ε K/(2K + 3)`, before the division by `√A`. -/
theorem rf_series {X : Fin 3 → ℝ} (hX : ∀ i, |X i| ≤ ε) {T : ℕ → ℝ} (h : Rec (fun _ => 1 / 2) X T) (K : ℕ) :
    |√A * RF (A * (1 - X 0)) (A * (1 - X 1)) (A * (1 - X 2)) - ∑ n ∈ range (K + 1), T n / (2 * n + 1)| ≤
      tail (3 / 2) ε K / (2 * K + 3) := by
  have key := (integral_error h (fun _ => by norm_num) (by simp; norm_num : _ = (3 / 2 : ℝ))
    (by norm_num) (by norm_num) hε hε4 hX (q := 1 / 2) (by norm_num) K).2
  have e : √A * RF (A * (1 - X 0)) (A * (1 - X 1)) (A * (1 - X 2)) =
      1 / 2 * ∫ τ in Ioi (1 : ℝ), τ ^ (-((1 / 2 : ℝ) + 1)) * (1 / recip (fun _ => 1 / 2) X (1 / τ)) := by
    unfold RF
    rw [(shift_onto hA).integral, mul_left_comm, ← integral_const_mul]
    congr 1
    refine setIntegral_congr_fun measurableSet_Ioi fun τ hτ => ?_
    have hτ1 : 1 < τ := hτ
    have hτ0 : 0 < τ := by linarith
    have p := fun i => one_sub_pos' hε4 (hX i) hτ1
    simp only [recip, Fin.sum_univ_three, exp_add, exp_half_log (p _), root_split hA hτ0, rpow_half hτ0]
    have r := fun i => sqrt_pos.mpr (p i)
    have r0 := r 0; have r1 := r 1; have r2 := r 2
    have rA := sqrt_pos.mpr hA
    have rτ := sqrt_pos.mpr hτ0
    have sA := sq_sqrt hA.le
    have sτ := sq_sqrt hτ0.le
    generalize √(1 - X 0 * (1 / τ)) = a at *; generalize √(1 - X 1 * (1 / τ)) = b at *
    generalize √(1 - X 2 * (1 / τ)) = d at *; generalize √A = B at *; generalize √τ = s at *
    subst sA sτ; field_simp
  have e2 : ∑ n ∈ range (K + 1), T n / (2 * n + 1) = 1 / 2 * ∑ n ∈ range (K + 1), T n / (1 / 2 + n) := by
    rw [mul_sum]; exact sum_congr rfl fun n _ => by field_simp; ring
  rw [e, e2, ← mul_sub, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 1 / 2)]
  refine (mul_le_mul_of_nonneg_left key (by norm_num)).trans (le_of_eq ?_)
  field_simp; ring

/-- The weights of `R_J` -/
noncomputable def wJ : Fin 4 → ℝ := ![1 / 2, 1 / 2, 1 / 2, 1]

/-- **`rj`: the series and its error.** -/
theorem rj_series {X : Fin 4 → ℝ} (hX : ∀ i, |X i| ≤ ε) {T : ℕ → ℝ} (h : Rec wJ X T) (K : ℕ) :
    |A * √A * RJ (A * (1 - X 0)) (A * (1 - X 1)) (A * (1 - X 2)) (A * (1 - X 3)) -
      ∑ n ∈ range (K + 1), 3 * T n / (2 * n + 3)| ≤ 3 * tail (5 / 2) ε K / (2 * K + 5) := by
  have key := (integral_error h (fun i => by fin_cases i <;> simp [wJ])
    (by simp [Fin.sum_univ_four, wJ]; norm_num : _ = (5 / 2 : ℝ))
    (by norm_num) (by norm_num) hε hε4 hX (q := 3 / 2) (by norm_num) K).2
  have e : A * √A * RJ (A * (1 - X 0)) (A * (1 - X 1)) (A * (1 - X 2)) (A * (1 - X 3)) =
      3 / 2 * ∫ τ in Ioi (1 : ℝ), τ ^ (-((3 / 2 : ℝ) + 1)) * (1 / recip wJ X (1 / τ)) := by
    unfold RJ
    rw [(shift_onto hA).integral, mul_left_comm, ← integral_const_mul]
    congr 1
    refine setIntegral_congr_fun measurableSet_Ioi fun τ hτ => ?_
    have hτ1 : 1 < τ := hτ
    have hτ0 : 0 < τ := by linarith
    have p := fun i => one_sub_pos' hε4 (hX i) hτ1
    have hP : A * (τ - 1) + A * (1 - X 3) = A * τ * (1 - X 3 * (1 / τ)) := by field_simp; ring
    simp only [recip, Fin.sum_univ_four, wJ, Matrix.cons_val, exp_add, exp_half_log (p _), root_split hA hτ0,
      rpow_three_half hτ0, one_mul, exp_log (p _), hP]
    have r := fun i => sqrt_pos.mpr (p i)
    have r0 := r 0; have r1 := r 1; have r2 := r 2; have p3 := p 3
    have rA := sqrt_pos.mpr hA
    have rτ := sqrt_pos.mpr hτ0
    have sA := sq_sqrt hA.le
    have sτ := sq_sqrt hτ0.le
    generalize √(1 - X 0 * (1 / τ)) = a at *; generalize √(1 - X 1 * (1 / τ)) = b at *
    generalize √(1 - X 2 * (1 / τ)) = d at *; generalize 1 - X 3 * (1 / τ) = f at *
    generalize √A = B at *; generalize √τ = s at *
    subst sA sτ; field_simp
  have e2 : ∑ n ∈ range (K + 1), 3 * T n / (2 * n + 3) = 3 / 2 * ∑ n ∈ range (K + 1), T n / (3 / 2 + n) := by
    rw [mul_sum]; exact sum_congr rfl fun n _ => by field_simp; ring
  rw [e, e2, ← mul_sub, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 3 / 2)]
  refine (mul_le_mul_of_nonneg_left key (by norm_num)).trans (le_of_eq ?_)
  field_simp; ring

omit hA in
/-- **`rc`, `rc1` near `e = 0`**: `R_C(1, 1 + e) = Σ (−e)ᵏ/(2k + 1)`, with the error of stopping. -/
theorem rc_series {e : ℝ} (he : |e| ≤ ε) (K : ℕ) :
    |RC 1 (1 + e) - ∑ n ∈ range (K + 1), (-e) ^ n / (2 * n + 1)| ≤ tail 1 ε K / (2 * K + 3) := by
  have h : Rec (fun _ : Fin 1 => 1) (fun _ => -e) (fun n => (-e) ^ n) := by
    refine ⟨pow_zero _, fun n => ?_⟩
    rw [sum_congr rfl (g := fun _ => (-e) ^ (n + 1)) fun k hk => ?_]
    · simp
    · have hk : k ≤ n := by simpa [Nat.lt_succ_iff] using hk
      simp only [psum, Fin.sum_univ_one, one_mul]
      rw [← pow_add]; congr 1; omega
  have hX : ∀ _ : Fin 1, |(-e)| ≤ ε := fun _ => by rwa [abs_neg]
  have key := (integral_error h (fun _ => by norm_num) (by simp : _ = (1 : ℝ))
    (by norm_num) (by norm_num) hε hε4 hX (q := 1 / 2) (by norm_num) K).2
  have e1 : RC 1 (1 + e) =
      1 / 2 * ∫ τ in Ioi (1 : ℝ), τ ^ (-((1 / 2 : ℝ) + 1)) * (1 / recip (fun _ : Fin 1 => 1) (fun _ => -e) (1 / τ)) := by
    unfold RC
    rw [(shift_onto one_pos).integral]
    congr 1
    refine setIntegral_congr_fun measurableSet_Ioi fun τ hτ => ?_
    have hτ1 : 1 < τ := hτ
    have hτ0 : 0 < τ := by linarith
    have p := one_sub_pos' hε4 (hX 0) hτ1
    have hP : 1 * (τ - 1) + (1 + e) = τ * (1 - -e * (1 / τ)) := by field_simp; ring
    simp only [recip, Fin.sum_univ_one, one_mul, exp_log p, rpow_half hτ0]
    rw [one_mul] at hP
    rw [hP, sub_add_cancel]
    have rτ := sqrt_pos.mpr hτ0
    field_simp
  have e2 : ∑ n ∈ range (K + 1), (-e) ^ n / (2 * n + 1) = 1 / 2 * ∑ n ∈ range (K + 1), (-e) ^ n / (1 / 2 + n) := by
    rw [mul_sum]; exact sum_congr rfl fun n _ => by field_simp; ring
  rw [e1, e2, ← mul_sub, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 1 / 2)]
  refine (mul_le_mul_of_nonneg_left key (by norm_num)).trans (le_of_eq ?_)
  field_simp; ring

end Apply

/-! ### The bounds the code uses -/

lemma coef_le_lin {c : ℝ} (hc : 0 < c) (hc2 : c ≤ 2) (n : ℕ) : coef c n ≤ n + 1 := by
  induction n with
  | zero => simp [coef]
  | succ n ih =>
    rw [coef, div_le_iff₀ (by positivity)]
    have h0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    calc _ ≤ ((n : ℝ) + 1) * (n + c) := by gcongr
      _ ≤ _ := by push_cast; nlinarith

lemma coef_le_quad (n : ℕ) : coef (5 / 2) n ≤ (n + 1) * (n + 2) / 2 := by
  induction n with
  | zero => simp [coef]
  | succ n ih =>
    rw [coef, div_le_iff₀ (by positivity)]
    have h0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    calc _ ≤ ((n + 1) * (n + 2) / 2 : ℝ) * (n + 5 / 2) := by gcongr
      _ ≤ _ := by push_cast; nlinarith [mul_nonneg h0 h0, mul_nonneg h0 (mul_nonneg h0 h0)]

/-- `grkit-prec`: the tail of `R_F` is at most `2 ε^{K+1}`, of `R_J` at most `2 (K + 2) ε^{K+1}`, of the `R_C`
series at most `2 |t|^{K+1}`. -/
theorem tail_bounds {ε : ℝ} (hε : 0 ≤ ε) (hε4 : ε ≤ 1 / 4) (K : ℕ) :
    tail (3 / 2) ε K / (2 * K + 3) ≤ 2 * ε ^ (K + 1) ∧
      3 * tail (5 / 2) ε K / (2 * K + 5) ≤ 2 * (K + 2) * ε ^ (K + 1) ∧
      tail 1 ε K / (2 * K + 3) ≤ 2 * ε ^ (K + 1) := by
  have hk : (0 : ℝ) ≤ K := Nat.cast_nonneg K
  have h1 := coef_le_lin (c := 3 / 2) (by norm_num) (by norm_num) (K + 1)
  have h2 := coef_le_quad (K + 1)
  have h3 := coef_le_lin (c := 1) (by norm_num) (by norm_num) (K + 1)
  have hd : 9 / 16 ≤ 1 - 7 / 4 * ε := by linarith
  have hp : 0 ≤ ε ^ (K + 1) := by positivity
  push_cast at h1 h2 h3
  unfold tail
  refine ⟨?_, ?_, ?_⟩
  · rw [div_div, div_le_iff₀ (by positivity)]
    calc _ ≤ ((K : ℝ) + 1 + 1) * ε ^ (K + 1) := by gcongr
      _ ≤ (2 * (9 / 16 * (2 * K + 3))) * ε ^ (K + 1) := by gcongr; linarith
      _ ≤ (2 * ((1 - 7 / 4 * ε) * (2 * K + 3))) * ε ^ (K + 1) := by gcongr
      _ = _ := by ring
  · rw [mul_div_assoc', div_div, div_le_iff₀ (by positivity)]
    calc _ ≤ 3 * (((K : ℝ) + 1 + 1) * (K + 1 + 2) / 2 * ε ^ (K + 1)) := by gcongr
      _ ≤ (2 * (K + 2) * (9 / 16 * (2 * K + 5))) * ε ^ (K + 1) := by
        rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right (by nlinarith) hp
      _ ≤ (2 * (K + 2) * ((1 - 7 / 4 * ε) * (2 * K + 5))) * ε ^ (K + 1) := by gcongr
      _ = _ := by ring
  · rw [div_div, div_le_iff₀ (by positivity)]
    calc _ ≤ ((K : ℝ) + 1 + 1) * ε ^ (K + 1) := by gcongr
      _ ≤ (2 * (9 / 16 * (2 * K + 3))) * ε ^ (K + 1) := by gcongr; linarith
      _ ≤ (2 * ((1 - 7 / 4 * ε) * (2 * K + 3))) * ε ^ (K + 1) := by gcongr
      _ = _ := by ring

/-- **`carlson_rf`'s last line**: about the mean, so that `X + Y + Z = 0`, the terms to fifth order are the
polynomial in `E₂ = XY − Z²`, `E₃ = XYZ` that the code evaluates, and it is wrong by less than `ε⁶/4` for
`ε ≤ 1/380`: under `2⁻⁵³`. -/
theorem rf_poly {A ε x y z : ℝ} (hA : 0 < A) (hε : 0 ≤ ε) (hε4 : ε ≤ 1 / 380) (hx : |x| ≤ ε) (hy : |y| ≤ ε)
    (hz : |z| ≤ ε) (h0 : z = -(x + y)) :
    let e2 := x * y - z * z
    let e3 := x * y * z
    |√A * RF (A * (1 - x)) (A * (1 - y)) (A * (1 - z)) -
      (1 - e2 / 10 + e3 / 14 + e2 * e2 / 24 - 3 * e2 * e3 / 44)| ≤ 1 / 4 * ε ^ 6 ∧ 1 / 4 * ε ^ 6 < 1 / 2 ^ 53 := by
  intro e2 e3
  constructor
  · obtain ⟨T, hT⟩ : ∃ T, Rec (fun _ => 1 / 2) ![x, y, z] T := rec_exists _ _
    have hX : ∀ i, |(![x, y, z] : Fin 3 → ℝ) i| ≤ ε := fun i => by fin_cases i <;> simpa
    have h := rf_series hA hε (by linarith) hX hT 5
    simp only [Matrix.cons_val] at h
    have t0 := hT.zero
    have t1 := hT.succ 0; have t2 := hT.succ 1; have t3 := hT.succ 2; have t4 := hT.succ 3; have t5 := hT.succ 4
    simp only [sum_range_succ, range_zero, sum_empty, psum, Fin.sum_univ_three, Matrix.cons_val, t0] at t1 t2 t3 t4 t5 h
    norm_num at t1 t2 t3 t4 t5 h
    subst h0
    have T1 : T 1 = 0 := by linear_combination t1
    rw [T1] at t2 t3 t4 t5 h
    have T2 : T 2 = -e2 / 2 := by simp only [e2]; linear_combination (1 / 2) * t2
    rw [T2] at t3 t4 t5 h
    have T3 : T 3 = e3 / 2 := by simp only [e3]; linear_combination (1 / 3) * t3
    rw [T3] at t4 t5 h
    have T4 : T 4 = 3 / 8 * e2 ^ 2 := by simp only [e2]; simp only [e2] at t4; linear_combination (1 / 4) * t4
    rw [T4] at t5 h
    have T5 : T 5 = -(3 / 4) * e2 * e3 := by
      simp only [e2, e3]; simp only [e2, e3] at t5; linear_combination (1 / 5) * t5
    rw [T5] at h
    have hc : tail (3 / 2) ε 5 / 13 ≤ 1 / 4 * ε ^ 6 := by
      have hd : 0 < 1 - 7 / 4 * ε := by linarith
      have hp : 0 ≤ ε ^ 6 := by positivity
      simp only [tail, coef]
      norm_num
      rw [div_div, div_le_iff₀ (by positivity)]
      nlinarith
    refine le_trans (le_of_eq ?_) (h.trans hc)
    congr 1; ring
  · have : ε ^ 6 ≤ (1 / 380) ^ 6 := pow_le_pow_left₀ hε hε4 6
    norm_num at this ⊢; linarith

/-- **`rj`'s last line**, with `P = −(X + Y + Z)/2`: the terms to fifth order in `E₂ … E₅`, wrong by at most `3ε⁶`,
under `2⁻⁵³` where the loop stops. -/
theorem rj_poly {A ε x y z P : ℝ} (hA : 0 < A) (hε : 0 ≤ ε) (hε4 : ε ≤ 1 / 574) (hx : |x| ≤ ε) (hy : |y| ≤ ε)
    (hz : |z| ≤ ε) (hP : |P| ≤ ε) (h0 : P = -(1 / 2) * (x + y + z)) :
    let e2 := x * y + x * z + y * z - 3 * P * P
    let e3 := x * y * z + 2 * e2 * P + 4 * P * P * P
    let e4 := (2 * x * y * z + e2 * P + 3 * P * P * P) * P
    let e5 := x * y * z * P * P
    |A * √A * RJ (A * (1 - x)) (A * (1 - y)) (A * (1 - z)) (A * (1 - P)) -
      (1 - 3 * e2 / 14 + e3 / 6 + 9 * e2 * e2 / 88 - 3 * e4 / 22 - 9 * e2 * e3 / 52 + 3 * e5 / 26)| ≤ 3 * ε ^ 6 ∧
      3 * ε ^ 6 < 1 / 2 ^ 53 := by
  intro e2 e3 e4 e5
  constructor
  · obtain ⟨T, hT⟩ : ∃ T, Rec wJ ![x, y, z, P] T := rec_exists _ _
    have hX : ∀ i, |(![x, y, z, P] : Fin 4 → ℝ) i| ≤ ε := fun i => by fin_cases i <;> simpa
    have h := rj_series hA hε (by linarith) hX hT 5
    simp only [Matrix.cons_val] at h
    have t0 := hT.zero
    have t1 := hT.succ 0; have t2 := hT.succ 1; have t3 := hT.succ 2; have t4 := hT.succ 3; have t5 := hT.succ 4
    simp only [sum_range_succ, range_zero, sum_empty, psum, wJ, Fin.sum_univ_four, Matrix.cons_val, t0]
      at t1 t2 t3 t4 t5 h
    norm_num at t1 t2 t3 t4 t5 h
    obtain rfl : z = -2 * P - x - y := by linarith
    have T1 : T 1 = 0 := by linear_combination t1
    rw [T1] at t2 t3 t4 t5 h
    have T2 : T 2 = -e2 / 2 := by simp only [e2]; linear_combination (1 / 2) * t2
    rw [T2] at t3 t4 t5 h
    have T3 : T 3 = e3 / 2 := by simp only [e3, e2]; simp only [e2] at t3; linear_combination (1 / 3) * t3
    rw [T3] at t4 t5 h
    have T4 : T 4 = 3 / 8 * e2 ^ 2 - 1 / 2 * e4 := by
      simp only [e4, e2]; simp only [e3, e2] at t4; linear_combination (1 / 4) * t4
    rw [T4] at t5 h
    have T5 : T 5 = 1 / 2 * e5 - 3 / 4 * e2 * e3 := by
      simp only [e5, e3, e2]; simp only [e4, e3, e2] at t5; linear_combination (1 / 5) * t5
    rw [T5] at h
    have hc : 3 * tail (5 / 2) ε 5 / 15 ≤ 3 * ε ^ 6 := by
      have hd : 0 < 1 - 7 / 4 * ε := by linarith
      have hp : 0 ≤ ε ^ 6 := by positivity
      simp only [tail, coef]
      norm_num
      rw [← mul_div_assoc, div_div, div_le_iff₀ (by positivity)]
      nlinarith
    refine le_trans (le_of_eq ?_) (h.trans hc)
    congr 1; ring
  · have : ε ^ 6 ≤ (1 / 574) ^ 6 := pow_le_pow_left₀ hε hε4 6
    norm_num at this ⊢; linarith

/-! ### The loops -/

/-- The arguments after each duplication step -/
structure Run (x y z : ℕ → ℝ) : Prop where
  hx : ∀ n, x (n + 1) = (x n + lam (x n) (y n) (z n)) / 4
  hy : ∀ n, y (n + 1) = (y n + lam (x n) (y n) (z n)) / 4
  hz : ∀ n, z (n + 1) = (z n + lam (x n) (y n) (z n)) / 4
  hx0 : 0 ≤ x 0
  hy0 : 0 < y 0
  hz0 : 0 < z 0

namespace Run
variable {x y z p : ℕ → ℝ} (h : Run x y z)
include h

lemma pos (n : ℕ) : 0 ≤ x n ∧ 0 < y n ∧ 0 < z n := by
  induction n with
  | zero => exact ⟨h.hx0, h.hy0, h.hz0⟩
  | succ n ih =>
    obtain ⟨a, b, c⟩ := ih
    have := lam_nonneg (x n) (y n) (z n)
    rw [h.hx, h.hy, h.hz]
    exact ⟨by positivity, by positivity, by positivity⟩

theorem rf (n : ℕ) : RF (x n) (y n) (z n) = RF (x 0) (y 0) (z 0) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    obtain ⟨a, b, c⟩ := h.pos n
    rw [h.hx, h.hy, h.hz, rf_duplication a b.le c.le, ih]

/-- The mean of the three -/
lemma gap (n : ℕ) : (x n + y n + z n) / 3 - x n = ((x 0 + y 0 + z 0) / 3 - x 0) / 4 ^ n ∧
    (x n + y n + z n) / 3 - y n = ((x 0 + y 0 + z 0) / 3 - y 0) / 4 ^ n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [h.hx, h.hy, h.hz, pow_succ, ← div_div, ← div_div, ← ih.1, ← ih.2]
    constructor <;> ring

/-- Once positive, the smallest argument never falls: the mean stays above it while the gaps shrink by 4, so the
loop ends. -/
lemma floor {μ : ℝ} (hμ : 0 ≤ μ) (n : ℕ) (hx : μ ≤ x n) (hy : μ ≤ y n) (hz : μ ≤ z n) :
    μ ≤ x (n + 1) ∧ μ ≤ y (n + 1) ∧ μ ≤ z (n + 1) := by
  have h1 := sqrt_le_sqrt hx
  have h2 := sqrt_le_sqrt hy
  have h3 := sqrt_le_sqrt hz
  have h0 := sqrt_nonneg μ
  have hm := mul_self_sqrt hμ
  have : 3 * μ ≤ lam (x n) (y n) (z n) := by
    unfold lam
    have := mul_le_mul h1 h2 h0 (h0.trans h1)
    have := mul_le_mul h2 h3 h0 (h0.trans h2)
    have := mul_le_mul h3 h1 h0 (h0.trans h3)
    linarith
  rw [h.hx, h.hy, h.hz]
  exact ⟨by linarith, by linarith, by linarith⟩

/-- **`carlson_rf`, `rf`, whole**: when the loop stops, `Q 4⁻ⁿ < A` with `Q = 380 max|A₀ − x_i|`, what is returned is
`R_F` of the original arguments to a relative-scale error below `2⁻⁵³`. -/
theorem carlson_rf (n : ℕ) :
    let A := (x n + y n + z n) / 3
    let A₀ := (x 0 + y 0 + z 0) / 3
    let X := (A₀ - x 0) * (1 / 4 ^ n) / A
    let Y := (A₀ - y 0) * (1 / 4 ^ n) / A
    let Z := -(X + Y)
    let e2 := X * Y - Z * Z
    let e3 := X * Y * Z
    380 * max (max |A₀ - x 0| |A₀ - y 0|) |A₀ - z 0| * (1 / 4 ^ n) < A →
      |√A * RF (x 0) (y 0) (z 0) - (1 - e2 / 10 + e3 / 14 + e2 * e2 / 24 - 3 * e2 * e3 / 44)| < 1 / 2 ^ 53 := by
  intro A A₀ X Y Z e2 e3 hstop
  obtain ⟨a, b, c⟩ := h.pos n
  have hA : 0 < A := by simp only [A]; positivity
  obtain ⟨g1, g2⟩ := h.gap n
  have hX : x n = A * (1 - X) := by
    simp only [X]; field_simp; have := g1; field_simp at this; simp only [A, A₀]; linear_combination (-1 / 3) * this
  have hY : y n = A * (1 - Y) := by
    simp only [Y]; field_simp; have := g2; field_simp at this; simp only [A, A₀]; linear_combination (-1 / 3) * this
  have hZ : z n = A * (1 - Z) := by
    have : x n + y n + z n = 3 * A := by simp only [A]; ring
    simp only [Z]; linear_combination this - hX - hY
  have hZ0 : Z = (A₀ - z 0) * (1 / 4 ^ n) / A := by simp only [Z, X, Y, A₀]; field_simp; ring
  have bd : ∀ g, |g| ≤ max (max |A₀ - x 0| |A₀ - y 0|) |A₀ - z 0| → |g * (1 / 4 ^ n) / A| ≤ 1 / 380 := fun g hg => by
    rw [abs_div, abs_mul, abs_of_pos hA, abs_of_pos (by positivity : (0 : ℝ) < 1 / 4 ^ n), div_le_iff₀ hA]
    have : |g| * (1 / 4 ^ n) ≤ max (max |A₀ - x 0| |A₀ - y 0|) |A₀ - z 0| * (1 / 4 ^ n) := by gcongr
    linarith
  have key := rf_poly (x := X) (y := Y) (z := Z) hA (by norm_num : (0 : ℝ) ≤ 1 / 380) le_rfl
    (bd _ ((le_max_left _ _).trans (le_max_left _ _))) (bd _ ((le_max_right _ _).trans (le_max_left _ _)))
    (by rw [hZ0]; exact bd _ (le_max_right _ _)) rfl
  rw [← hX, ← hY, ← hZ, h.rf] at key
  exact key.1.trans_lt key.2

/-- **`rj`: the loop's sum.** `R_J` of the original arguments is `4⁻ⁿ` times that of the present ones plus
`6 Σ 4⁻ʲ/d_j R_C(1, 1 + e_j)`, with `d = (√p + √x)(√p + √y)(√p + √z)` and `e_j = δ 4⁻³ʲ/d_j²` where `δ` is fixed at
the start. -/
theorem rj (hp : ∀ n, p (n + 1) = (p n + lam (x n) (y n) (z n)) / 4) (hp0 : 0 < p 0) (n : ℕ) :
    let δ := (p 0 - x 0) * (p 0 - y 0) * (p 0 - z 0)
    let d := fun j => (√(p j) + √(x j)) * (√(p j) + √(y j)) * (√(p j) + √(z j))
    0 < p n ∧ (p n - x n) * (p n - y n) * (p n - z n) = δ * (1 / 4 ^ n) ^ 3 ∧
      RJ (x 0) (y 0) (z 0) (p 0) = 1 / 4 ^ n * RJ (x n) (y n) (z n) (p n) +
        6 * ∑ j ∈ range n, 1 / 4 ^ j / d j * RC 1 (1 + δ * (1 / 4 ^ j) ^ 3 / d j ^ 2) := by
  intro δ d
  induction n with
  | zero => simp [δ, hp0]
  | succ n ih =>
    obtain ⟨h1, h2, h3⟩ := ih
    obtain ⟨a, b, c⟩ := h.pos n
    have := lam_nonneg (x n) (y n) (z n)
    refine ⟨by rw [hp]; positivity, ?_, ?_⟩
    · rw [hp, h.hx, h.hy, h.hz, show (1 : ℝ) / 4 ^ (n + 1) = 1 / 4 ^ n * (1 / 4) by rw [pow_succ]; field_simp]
      linear_combination (1 / 64) * h2
    · have hα : 0 < alpha (x n) (y n) (z n) (p n) := by
        have := sqrt_pos.mpr b
        unfold alpha; positivity
      have hβ : 0 < beta (x n) (y n) (z n) (p n) := by
        have := sqrt_pos.mpr h1
        unfold beta; positivity
      have hs := alpha_add_beta (x := x n) (y := y n) (z := z n) h1.le
      have hb := beta_sq a b.le c.le h1.le
      rw [h3, rj_duplication a b c h1, ← h.hx, ← h.hy, ← h.hz, ← hp, rc_half hα hβ, sum_range_succ, hs, hb,
        add_sub_cancel_left, h2]
      simp only [d]
      rw [pow_succ]; field_simp; ring

end Run

/-! ### Closed forms of `R_C` (`rc`, `rc1`) -/

/-- `atan(√e)/√e` for `e > 0` -/
theorem rc_atan {e : ℝ} (he : 0 < e) : RC 1 (1 + e) = arctan √e / √e := by
  have h := rc_eq one_pos e
  rw [one_pow] at h
  have hs := sqrt_pos.mpr he
  have hs2 := sq_sqrt he.le
  rw [h, Q, integral_Ioi_of_hasDerivAt_of_tendsto' (f := fun u => arctan (u / √e) / √e) (m := π / 2 / √e)]
  · have := arctan_inv_of_pos hs
    rw [one_div, ← sub_div]; congr 1; linarith
  · intro u _
    refine (((hasDerivAt_id' u).div_const √e).arctan.div_const √e).congr_deriv ?_
    have : 0 < u ^ 2 + e := by positivity
    generalize √e = s at *
    subst hs2; field_simp; ring
  · have hi := (integrable_inv_one_add_sq.comp_div hs.ne').const_mul (1 / e)
    refine hi.integrableOn.congr_fun (fun u _ => ?_) measurableSet_Ioi
    have : 0 < u ^ 2 + e := by positivity
    beta_reduce
    rw [div_pow, hs2]; field_simp; ring
  · refine Filter.Tendsto.div_const ?_ _
    exact (tendsto_arctan_atTop.mono_right nhdsWithin_le_nhds).comp (Filter.tendsto_id.atTop_div_const hs)

/-- `ln((1 + w)/(1 − w))/(2w)`, `w = √−e`, for `−1 < e < 0` -/
theorem rc_log {w : ℝ} (h0 : 0 < w) (h1 : w < 1) : RC 1 (1 + -w ^ 2) = log ((1 + w) / (1 - w)) / (2 * w) := by
  have h := rc_eq one_pos (-w ^ 2)
  rw [one_pow] at h
  have hd : ∀ u ∈ Ici (1 : ℝ), HasDerivAt (fun u => log ((u - w) / (u + w)) / (2 * w)) (1 / (u ^ 2 + -w ^ 2)) u := by
    intro u hu
    have hu : 1 ≤ u := hu
    have a1 : 0 < u - w := by linarith
    have a2 : 0 < u + w := by linarith
    refine ((((hasDerivAt_id' u).sub_const w).div ((hasDerivAt_id' u).add_const w) a2.ne').log
      (div_pos a1 a2).ne' |>.div_const (2 * w)).congr_deriv ?_
    have : u ^ 2 + -w ^ 2 = (u - w) * (u + w) := by ring
    simp only [Pi.div_apply]
    rw [this]; field_simp; ring
  have hl : Filter.Tendsto (fun u => log ((u - w) / (u + w)) / (2 * w)) Filter.atTop (nhds (log 1 / (2 * w))) := by
    refine Filter.Tendsto.div_const (Filter.Tendsto.log ?_ one_ne_zero) _
    have e : (fun u => 1 - 2 * w / (u + w)) =ᶠ[Filter.atTop] fun u => (u - w) / (u + w) := by
      filter_upwards [Filter.eventually_ge_atTop (1 : ℝ)] with u hu
      have : 0 < u + w := by linarith
      field_simp; ring
    refine Filter.Tendsto.congr' e ?_
    simpa using (tendsto_const_nhds (x := (1 : ℝ))).sub
      ((tendsto_const_nhds (x := 2 * w)).div_atTop (Filter.tendsto_atTop_add_const_right _ w Filter.tendsto_id))
  rw [h, Q, integral_Ioi_of_hasDerivAt_of_nonneg' hd (fun u hu => ?_) hl]
  · rw [log_one, zero_div, zero_sub, ← neg_div, ← log_inv, inv_div]
  · have hu : 1 < u := hu
    have : 0 < u ^ 2 + -w ^ 2 := by nlinarith
    positivity

end GRKitChecks.Carlson
