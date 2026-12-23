/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Jacobi
import Mathlib.Analysis.SpecialFunctions.Gaussian.PoissonSummation
import Mathlib.Analysis.Normed.Group.Tannery

/-!
# `sn` from theta series (GRKit `grkit-prec/ell.rs`)

`Ell::new` takes the nome `q = exp(−π K'/K)` of a parameter `m`, and `Ell::sn` returns

    sn(u | m) = (θ₃/θ₂) θ₁(v)/θ₄(v),    v = π u/(2K),

from the first few terms of each series. Two sums over the whole numbers are enough:

    T q x = Σ q^(n²) cos 2nx = θ₃(x),        U q x = Σ q^(n(n+1)) cos (2n+1)x = q^(−1/4) θ₂(x),

with `θ₄(x) = T q (x + π/2)` and `θ₁(x) = q^(1/4) U q (x − π/2)`. Rearranging the double series of a product
(`T_mul`, `U_mul`) takes the nome from `q` to `q²`. In terms of `sn` that is Gauss's transformation, under which the
elliptic integral scales with `θ₃²`. Repeated, the nome goes to 0, the series to `sin v` and the integral to `v`: so the
integral up to the amplitude is `θ₃² v` (`amplitude`), and `K = π θ₃²/2` (`quarter`). That `q` is the nome of `m` follows from Poisson's
sum formula for `θ₃` (`nome`).
-/

namespace GRKitChecks.Theta

open Real Filter Topology

/-! ### The two series -/

/-- `q^k` for a whole number `k ≥ 0` -/
def P (q : ℝ) (k : ℤ) : ℝ := q ^ k.toNat

lemma P_mul {q : ℝ} {k l : ℤ} (hk : 0 ≤ k) (hl : 0 ≤ l) : P q k * P q l = P q (k + l) := by
  unfold P; rw [← pow_add, Int.toNat_add hk hl]
lemma P_sq {q : ℝ} {k : ℤ} (hk : 0 ≤ k) : P (q ^ 2) k = P q (2 * k) := by
  unfold P; rw [← pow_mul]; congr 1; omega
lemma P_nonneg {q : ℝ} (hq : 0 ≤ q) (k : ℤ) : 0 ≤ P q k := pow_nonneg hq _

lemma pronic (n : ℤ) : 0 ≤ n * (n + 1) := by
  rcases le_or_gt 0 n with h | h
  · positivity
  · nlinarith

lemma P_summable {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1) {e : ℤ → ℤ} (he : ∀ n, |n| - 1 ≤ e n) : Summable fun n => P q (e n) := by
  have hg : Summable fun n : ℕ => q ^ (n - 1) := by
    refine (summable_nat_add_iff 1).1 ?_
    simpa using summable_geometric_of_lt_one h0 h1
  have key : ∀ n : ℤ, P q (e n) ≤ q ^ (n.natAbs - 1) := fun n => by
    unfold P; exact pow_le_pow_of_le_one h0 h1.le (by have := he n; rw [Int.abs_eq_natAbs] at this; omega)
  refine Summable.of_nat_of_neg (Summable.of_nonneg_of_le (fun n => P_nonneg h0 _) (fun n => ?_) hg)
    (Summable.of_nonneg_of_le (fun n => P_nonneg h0 _) (fun n => ?_) hg)
  · simpa using key n
  · simpa using key (-n)

/-- `θ₃(x)` -/
noncomputable def T (q x : ℝ) : ℝ := ∑' n : ℤ, P q (n ^ 2) * cos (2 * n * x)
/-- `q^(−1/4) θ₂(x)` -/
noncomputable def U (q x : ℝ) : ℝ := ∑' n : ℤ, P q (n * (n + 1)) * cos ((2 * n + 1) * x)

section Fix
variable {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1)
include h0 h1

lemma sumT : Summable fun n : ℤ => P q (n ^ 2) := P_summable h0 h1 fun n => by
  have := sq_abs n; nlinarith [abs_nonneg n, sq_nonneg (|n| - 1)]
lemma sumU : Summable fun n : ℤ => P q (n * (n + 1)) := P_summable h0 h1 fun n => by
  rcases le_or_gt 0 n with h | h
  · rw [abs_of_nonneg h]; nlinarith
  · rw [abs_of_neg h]; nlinarith

end Fix

lemma sum_mul_cos {w α : ℤ → ℝ} (hw : Summable w) (hp : ∀ n, 0 ≤ w n) : Summable fun n => w n * cos (α n) :=
  Summable.of_norm_bounded hw fun n => by
    rw [norm_mul, norm_of_nonneg (hp n)]; exact mul_le_of_le_one_right (hp n) (abs_cos_le_one _)
lemma sum_mul_sin {w α : ℤ → ℝ} (hw : Summable w) (hp : ∀ n, 0 ≤ w n) : Summable fun n => w n * sin (α n) :=
  Summable.of_norm_bounded hw fun n => by
    rw [norm_mul, norm_of_nonneg (hp n)]; exact mul_le_of_le_one_right (hp n) (abs_sin_le_one _)

/-- The odd parts vanish -/
lemma sinT (q x : ℝ) : ∑' n : ℤ, P q (n ^ 2) * sin (2 * n * x) = 0 := by
  have h := (Equiv.neg ℤ).tsum_eq fun n : ℤ => P q (n ^ 2) * sin (2 * n * x)
  have e : ∀ n : ℤ, P q ((Equiv.neg ℤ n) ^ 2) * sin (2 * (Equiv.neg ℤ n : ℤ) * x) = -(P q (n ^ 2) * sin (2 * n * x)) := fun n => by
    simp only [Equiv.neg_apply, neg_sq, Int.cast_neg]
    rw [show 2 * -(n : ℝ) * x = -(2 * n * x) by ring, sin_neg]; ring
  rw [tsum_congr e, tsum_neg] at h; linarith
lemma sinU (q x : ℝ) : ∑' n : ℤ, P q (n * (n + 1)) * sin ((2 * n + 1) * x) = 0 := by
  have h := (Equiv.subLeft (-1 : ℤ)).tsum_eq fun n : ℤ => P q (n * (n + 1)) * sin ((2 * n + 1) * x)
  have e : ∀ n : ℤ, P q (Equiv.subLeft (-1 : ℤ) n * (Equiv.subLeft (-1 : ℤ) n + 1)) * sin ((2 * (Equiv.subLeft (-1 : ℤ) n : ℤ) + 1) * x) =
      -(P q (n * (n + 1)) * sin ((2 * n + 1) * x)) := fun n => by
    simp only [Equiv.subLeft_apply]
    rw [show (-1 - n) * (-1 - n + 1) = n * (n + 1) by ring]; push_cast
    rw [show (2 * (-1 - (n : ℝ)) + 1) * x = -((2 * n + 1) * x) by ring, sin_neg]; ring
  rw [tsum_congr e, tsum_neg] at h; linarith

/-- A product as one double series -/
lemma double {w v α β : ℤ → ℝ} (hw : Summable w) (hv : Summable v) (pw : ∀ n, 0 ≤ w n) (pv : ∀ n, 0 ≤ v n)
    (sw : ∑' n, w n * sin (α n) = 0) :
    HasSum (fun p : ℤ × ℤ => w p.1 * v p.2 * cos (α p.1 + β p.2)) ((∑' n, w n * cos (α n)) * ∑' n, v n * cos (β n)) := by
  have mul : ∀ {f g : ℤ → ℝ}, Summable f → Summable g → HasSum (fun p : ℤ × ℤ => f p.1 * g p.2) ((∑' n, f n) * ∑' n, g n) :=
    fun hf hg => hf.hasSum.mul hg.hasSum (summable_mul_of_summable_norm hf.norm hg.norm)
  have a := mul (sum_mul_cos (α := α) hw pw) (sum_mul_cos (α := β) hv pv)
  have b := mul (sum_mul_sin (α := α) hw pw) (sum_mul_sin (α := β) hv pv)
  rw [sw, zero_mul] at b
  have c := a.sub b
  rw [sub_zero] at c
  refine c.congr_fun fun p => ?_
  rw [cos_add]; ring

/-- The pairs whose sum is even, and those whose sum is odd -/
lemma parity {f : ℤ × ℤ → ℝ} {a b : ℝ} (c : ℤ) (ha : HasSum (fun p : ℤ × ℤ => f (p.1 + p.2, p.1 - p.2)) a)
    (hb : HasSum (fun p : ℤ × ℤ => f (p.1 + p.2 + 1 - c, p.1 - p.2 - c)) b) : HasSum f (a + b) := by
  let g₁ : ℤ × ℤ → ℤ × ℤ := fun p => (p.1 + p.2, p.1 - p.2)
  let g₂ : ℤ × ℤ → ℤ × ℤ := fun p => (p.1 + p.2 + 1 - c, p.1 - p.2 - c)
  have i₁ : Function.Injective g₁ := fun p r h => by
    simp only [g₁, Prod.mk.injEq] at h; ext <;> omega
  have i₂ : Function.Injective g₂ := fun p r h => by
    simp only [g₂, Prod.mk.injEq] at h; ext <;> omega
  refine HasSum.add_isCompl (s := Set.range g₁) (t := Set.range g₂) ?_ (i₁.hasSum_range_iff.2 ha) (i₂.hasSum_range_iff.2 hb)
  rw [isCompl_iff, Set.disjoint_iff, codisjoint_iff_le_sup]
  constructor
  · rintro _ ⟨⟨p, rfl⟩, ⟨r, hr⟩⟩
    simp only [g₁, g₂, Prod.mk.injEq] at hr; omega
  · rintro ⟨m, n⟩ _
    rcases Int.even_or_odd (m + n) with ⟨k, hk⟩ | ⟨k, hk⟩
    · exact Or.inl ⟨(k, m - k), by simp only [g₁, Prod.mk.injEq]; omega⟩
    · exact Or.inr ⟨(k + c, m - k - 1), by simp only [g₂, Prod.mk.injEq]; omega⟩

section Doubling
variable {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1)
include h0 h1

lemma sq_lt : 0 ≤ q ^ 2 ∧ q ^ 2 < 1 := ⟨sq_nonneg q, by nlinarith⟩

/-- `θ₃(x) θ₃(y)` in series of nome `q²` -/
theorem T_mul (x y : ℝ) : T q x * T q y = T (q ^ 2) (x + y) * T (q ^ 2) (x - y) + q * (U (q ^ 2) (x + y) * U (q ^ 2) (x - y)) := by
  obtain ⟨g0, g1⟩ := sq_lt h0 h1
  have nT : ∀ n : ℤ, 0 ≤ P q (n ^ 2) := fun n => P_nonneg h0 _
  have L := double (α := fun n => 2 * n * x) (β := fun n => 2 * n * y) (sumT h0 h1) (sumT h0 h1) nT nT (sinT q x)
  have a := double (α := fun n => 2 * n * (x + y)) (β := fun n => 2 * n * (x - y)) (sumT g0 g1) (sumT g0 g1)
    (fun _ => P_nonneg g0 _) (fun _ => P_nonneg g0 _) (sinT _ _)
  have b := (double (α := fun n => (2 * n + 1) * (x + y)) (β := fun n => (2 * n + 1) * (x - y)) (sumU g0 g1) (sumU g0 g1)
    (fun _ => P_nonneg g0 _) (fun _ => P_nonneg g0 _) (sinU _ _)).mul_left q
  refine L.unique (parity 0 (a.congr_fun fun p => ?_) (b.congr_fun fun p => ?_))
  · rw [P_mul (sq_nonneg _) (sq_nonneg _), P_sq (sq_nonneg _), P_sq (sq_nonneg _), P_mul (by positivity) (by positivity),
      show (p.1 + p.2) ^ 2 + (p.1 - p.2) ^ 2 = 2 * p.1 ^ 2 + 2 * p.2 ^ 2 by ring]
    congr 2; push_cast; ring
  · have k1 := pronic p.1; have k2 := pronic p.2
    rw [P_mul (sq_nonneg _) (sq_nonneg _), P_sq k1, P_sq k2, P_mul (by omega) (by omega), ← mul_assoc,
      show q = P q 1 by simp [P], show P (P q 1) = P q by simp [P], P_mul (by omega) (by omega),
      show (p.1 + p.2 + 1 - 0) ^ 2 + (p.1 - p.2 - 0) ^ 2 = 1 + (2 * (p.1 * (p.1 + 1)) + 2 * (p.2 * (p.2 + 1))) by ring]
    congr 2; push_cast; ring

/-- `θ₂(x) θ₂(y)` in series of nome `q²` -/
theorem U_mul (x y : ℝ) : U q x * U q y = U (q ^ 2) (x + y) * T (q ^ 2) (x - y) + T (q ^ 2) (x + y) * U (q ^ 2) (x - y) := by
  obtain ⟨g0, g1⟩ := sq_lt h0 h1
  have nU : ∀ n : ℤ, 0 ≤ P q (n * (n + 1)) := fun n => P_nonneg h0 _
  have L := double (α := fun n => (2 * n + 1) * x) (β := fun n => (2 * n + 1) * y) (sumU h0 h1) (sumU h0 h1) nU nU (sinU q x)
  have a := double (α := fun n => (2 * n + 1) * (x + y)) (β := fun n => 2 * n * (x - y)) (sumU g0 g1) (sumT g0 g1)
    (fun _ => P_nonneg g0 _) (fun _ => P_nonneg g0 _) (sinU _ _)
  have b := double (α := fun n => 2 * n * (x + y)) (β := fun n => (2 * n + 1) * (x - y)) (sumT g0 g1) (sumU g0 g1)
    (fun _ => P_nonneg g0 _) (fun _ => P_nonneg g0 _) (sinT _ _)
  refine L.unique (parity 1 (a.congr_fun fun p => ?_) (b.congr_fun fun p => ?_))
  · have k1 := pronic p.1
    rw [P_mul (pronic _) (pronic _), P_sq k1, P_sq (sq_nonneg _), P_mul (by omega) (by positivity),
      show (p.1 + p.2) * (p.1 + p.2 + 1) + (p.1 - p.2) * (p.1 - p.2 + 1) = 2 * (p.1 * (p.1 + 1)) + 2 * p.2 ^ 2 by ring]
    congr 2; push_cast; ring
  · have k2 := pronic p.2
    rw [P_mul (pronic _) (pronic _), P_sq k2, P_sq (sq_nonneg _), P_mul (by positivity) (by omega),
      show (p.1 + p.2 + 1 - 1) * (p.1 + p.2 + 1 - 1 + 1) + (p.1 - p.2 - 1) * (p.1 - p.2 - 1 + 1) = 2 * p.1 ^ 2 + 2 * (p.2 * (p.2 + 1)) by ring]
    congr 2; push_cast; ring

end Doubling

/-! ### Shifts and limits -/

lemma T_shift (q x : ℝ) : T q (x + π) = T q x := by
  unfold T; refine tsum_congr fun n => ?_
  rw [show 2 * (n : ℝ) * (x + π) = 2 * n * x + n * (2 * π) by ring, cos_add_int_mul_two_pi]
lemma U_shift (q x : ℝ) : U q (x + π) = -U q x := by
  unfold U; rw [← tsum_neg]; refine tsum_congr fun n => ?_
  rw [show (2 * (n : ℝ) + 1) * (x + π) = (2 * n + 1) * x + π + n * (2 * π) by ring, cos_add_int_mul_two_pi, cos_add_pi]; ring
lemma T_neg (q x : ℝ) : T q (-x) = T q x := by
  unfold T; refine tsum_congr fun n => ?_
  rw [show 2 * (n : ℝ) * -x = -(2 * n * x) by ring, cos_neg]
lemma U_neg (q x : ℝ) : U q (-x) = U q x := by
  unfold U; refine tsum_congr fun n => ?_
  rw [show (2 * (n : ℝ) + 1) * -x = -((2 * n + 1) * x) by ring, cos_neg]
lemma U_half (q : ℝ) : U q (π / 2) = 0 := by
  have h := U_shift q (-(π / 2)); rw [U_neg, show -(π / 2) + π = π / 2 by ring] at h; linarith

/-- The nome squared `n` times -/
def nome (q : ℝ) (n : ℕ) : ℝ := q ^ 2 ^ n
lemma nome_succ (q : ℝ) (n : ℕ) : nome q (n + 1) = nome q n ^ 2 := by unfold nome; rw [pow_succ, pow_mul]

section Limit
variable {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1)
include h0 h1

lemma nome_mem (n : ℕ) : 0 ≤ nome q n ∧ nome q n ≤ q ∧ nome q n < 1 := by
  have h2 : nome q n ≤ q := by
    unfold nome; calc q ^ 2 ^ n ≤ q ^ 1 := pow_le_pow_of_le_one h0 h1.le Nat.one_le_two_pow
      _ = q := pow_one q
  exact ⟨pow_nonneg h0 _, h2, h2.trans_lt h1⟩

lemma nome_tendsto : Tendsto (nome q) atTop (𝓝 0) :=
  (tendsto_pow_atTop_nhds_zero_of_lt_one h0 h1).comp (tendsto_pow_atTop_atTop_of_one_lt (one_lt_two (α := ℕ)))

lemma P_tendsto (k : ℤ) : Tendsto (fun n => P (nome q n) k) atTop (𝓝 (if k ≤ 0 then 1 else 0)) := by
  unfold P; split_ifs with h
  · rw [Int.toNat_of_nonpos h]; simp
  · have := (nome_tendsto h0 h1).pow k.toNat
    rwa [zero_pow (by omega)] at this

lemma lim {e : ℤ → ℤ} (hs : Summable fun n => P q (e n)) (α : ℤ → ℝ) :
    Tendsto (fun j => ∑' n, P (nome q j) (e n) * cos (α n)) atTop (𝓝 (∑' n, (if e n ≤ 0 then 1 else 0) * cos (α n))) := by
  refine tendsto_tsum_of_dominated_convergence hs (fun n => (P_tendsto h0 h1 _).mul_const _) (Eventually.of_forall fun j n => ?_)
  obtain ⟨a, b, -⟩ := nome_mem h0 h1 j
  rw [norm_mul, norm_of_nonneg (P_nonneg a _)]
  exact (mul_le_of_le_one_right (P_nonneg a _) (abs_cos_le_one _)).trans (pow_le_pow_left₀ a b _)

theorem T_lim (x : ℝ) : Tendsto (fun j => T (nome q j) x) atTop (𝓝 1) := by
  have h := lim h0 h1 (sumT h0 h1) fun n => 2 * n * x
  have e : (∑' n : ℤ, (if n ^ 2 ≤ 0 then (1 : ℝ) else 0) * cos (2 * n * x)) = 1 := by
    rw [tsum_eq_single 0]
    · simp
    · intro n hn; have : 0 < n ^ 2 := by positivity
      rw [ite_eq_right (by omega), zero_mul]
  rwa [e] at h

theorem U_lim (x : ℝ) : Tendsto (fun j => U (nome q j) x) atTop (𝓝 (2 * cos x)) := by
  have h := lim h0 h1 (sumU h0 h1) fun n => (2 * n + 1) * x
  have e : (∑' n : ℤ, (if n * (n + 1) ≤ 0 then (1 : ℝ) else 0) * cos ((2 * n + 1) * x)) = 2 * cos x := by
    rw [tsum_eq_sum (s := {0, -1})]
    · rw [Finset.sum_pair (by norm_num)]; norm_num; ring
    · intro n hn
      simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hn
      have : 0 < n * (n + 1) := by
        rcases lt_or_gt_of_ne hn.1 with h | h
        · have : n + 1 < 0 := by omega
          nlinarith
        · positivity
      rw [ite_eq_right (by omega), zero_mul]
  rwa [e] at h

/-- A property that holds deep down and passes from `q²` to `q` holds. -/
lemma descend {p : ℝ → Prop} (step : ∀ q, 0 ≤ q → q < 1 → p (q ^ 2) → p q) (deep : ∀ᶠ j in atTop, p (nome q j)) : p q := by
  obtain ⟨N, hN⟩ := deep.exists
  have : ∀ k ≤ N, p (nome q (N - k)) := by
    intro k
    induction k with
    | zero => intro _; exact hN
    | succ k ih =>
      intro hk
      obtain ⟨a, -, b⟩ := nome_mem h0 h1 (N - (k + 1))
      refine step _ a b ?_
      rw [← nome_succ, show N - (k + 1) + 1 = N - k by omega]; exact ih (by omega)
  simpa [nome] using this N le_rfl

lemma T_zero_ge : 1 ≤ T q 0 := by
  have := (sumT h0 h1).le_tsum 0 fun n _ => P_nonneg h0 _
  simpa [T, P] using this

/-- `θ₃` and `θ₄` never vanish. -/
theorem T_pos (x : ℝ) : 0 < T q x := by
  refine descend h0 h1 (p := fun q => 0 < T q x) (fun q g0 g1 h => ?_) ((T_lim h0 h1 x).eventually_const_lt one_pos)
  have e := T_mul g0 g1 x 0
  rw [add_zero, sub_zero] at e
  have : 0 < T q x * T q 0 := by rw [e]; have := mul_self_nonneg (U (q ^ 2) x); positivity
  exact pos_of_mul_pos_left this (by linarith [T_zero_ge g0 g1])

/-- `θ₂(x)` has the sign of `cos x`. -/
theorem U_pos {x : ℝ} (hx : 0 < cos x) : 0 < U q x := by
  have two : ∀ x, 0 < cos x → ∀ᶠ j in atTop, 0 < U (nome q j) x := fun x hx =>
    (U_lim h0 h1 x).eventually_const_lt (by positivity)
  have key := descend h0 h1 (p := fun q => 0 < U q x ∧ 0 < U q 0) (fun q g0 g1 h => ?_)
    ((two x hx).and (two 0 (by simp)))
  · exact key.1
  obtain ⟨a, b⟩ := sq_lt g0 g1
  have e := U_mul g0 g1 x 0; have e0 := U_mul g0 g1 0 0
  simp only [add_zero, sub_zero] at e e0
  have t := T_pos a b x; have t0 := T_pos a b 0
  have p0 : 0 < U q 0 := by
    have h1 : 0 < U q 0 * U q 0 := by rw [e0]; have := h.2; positivity
    have h2 : 0 ≤ U q 0 := tsum_nonneg fun n => by simpa using P_nonneg g0 _
    rcases h2.lt_or_eq with h | h
    · exact h
    · rw [← h] at h1; simp at h1
  refine ⟨?_, p0⟩
  have h1 : 0 < U q x * U q 0 := by rw [e]; have := h.1; positivity
  exact pos_of_mul_pos_left h1 p0.le

end Limit

/-! ### Gauss's transformation -/

/-- `θ₂²/θ₃²`, the modulus `k` -/
noncomputable def kk (q : ℝ) : ℝ := √q * U q 0 ^ 2 / T q 0 ^ 2
/-- What `Ell::sn` forms: `(θ₃/θ₂) θ₁(v)/θ₄(v)` -/
noncomputable def S (q v : ℝ) : ℝ := T q 0 / T q (v + π / 2) * (U q (v - π / 2) / U q 0)

/-- `s ↦ (1 + k)s/(1 + k s²)` -/
noncomputable def gauss (k s : ℝ) : ℝ := (1 + k) * s / (1 + k * s ^ 2)

section Step
variable {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1)
include h0 h1

/-- `θ₃²(q) = θ₃²(q²) + θ₂²(q²)` and `θ₂²(q) = 2 θ₂(q²) θ₃(q²)` -/
lemma squares : T q 0 ^ 2 = T (q ^ 2) 0 ^ 2 + q * U (q ^ 2) 0 ^ 2 ∧ U q 0 ^ 2 = 2 * U (q ^ 2) 0 * T (q ^ 2) 0 := by
  have a := T_mul h0 h1 0 0; have b := U_mul h0 h1 0 0
  simp only [add_zero, sub_zero] at a b
  exact ⟨by linear_combination a, by linear_combination b⟩

lemma kk_nonneg : 0 ≤ kk q := by unfold kk; positivity

lemma kk_sq : kk (q ^ 2) = q * U (q ^ 2) 0 ^ 2 / T (q ^ 2) 0 ^ 2 := by unfold kk; rw [sqrt_sq h0]

/-- `θ₃²(q) = (1 + k₁) θ₃²(q²)` -/
lemma T_scale : T q 0 ^ 2 = (1 + kk (q ^ 2)) * T (q ^ 2) 0 ^ 2 := by
  obtain ⟨g0, g1⟩ := sq_lt h0 h1
  rw [(squares h0 h1).1, kk_sq h0 h1]; have := T_pos g0 g1 0; field_simp

/-- `k² = 4k₁/(1 + k₁)²` -/
lemma kk_step : kk q ^ 2 * (1 + kk (q ^ 2)) ^ 2 = 4 * kk (q ^ 2) := by
  obtain ⟨g0, g1⟩ := sq_lt h0 h1
  have e := T_scale h0 h1
  have t := T_pos g0 g1 0; have t' := T_pos h0 h1 0
  have hk := kk_nonneg g0 g1
  have : kk q ^ 2 = q * (U q 0 ^ 2) ^ 2 / (T q 0 ^ 2) ^ 2 := by unfold kk; rw [div_pow, mul_pow, sq_sqrt h0]
  rw [this, e, (squares h0 h1).2]
  have k1 := kk_sq h0 h1
  generalize kk (q ^ 2) = k at *
  have : (1 + k) ≠ 0 := by positivity
  rw [mul_pow, div_mul_eq_mul_div, div_eq_iff (by positivity), k1]
  field_simp; ring

/-- **The series obey Gauss's transformation.** -/
theorem S_step (v : ℝ) : S q v = gauss (kk (q ^ 2)) (S (q ^ 2) v) := by
  obtain ⟨g0, g1⟩ := sq_lt h0 h1
  have a := T_mul h0 h1 (v + π / 2) 0; have b := U_mul h0 h1 (v - π / 2) 0
  simp only [add_zero, sub_zero] at a b
  have sT : T (q ^ 2) (v - π / 2) = T (q ^ 2) (v + π / 2) := by rw [← T_shift, show v - π / 2 + π = v + π / 2 by ring]
  have sU : U (q ^ 2) (v + π / 2) = -U (q ^ 2) (v - π / 2) := by rw [← U_shift, show v - π / 2 + π = v + π / 2 by ring]
  rw [sT] at b; rw [sU] at a
  obtain ⟨c, d⟩ := squares h0 h1
  have t0 := T_pos h0 h1 0; have t1 := T_pos h0 h1 (v + π / 2); have t2 := T_pos g0 g1 0; have t3 := T_pos g0 g1 (v + π / 2)
  have u0 := U_pos h0 h1 (x := 0) (by simp); have u2 := U_pos g0 g1 (x := 0) (by simp)
  have hS : S q v = T q 0 ^ 2 * (U q (v - π / 2) * U q 0) / ((T q (v + π / 2) * T q 0) * U q 0 ^ 2) := by unfold S; field_simp
  rw [hS, a, b, c, d]; unfold gauss S; rw [kk_sq h0 h1]
  generalize T (q ^ 2) 0 = A at *; generalize T (q ^ 2) (v + π / 2) = B at *
  generalize U (q ^ 2) 0 = C at *; generalize U (q ^ 2) (v - π / 2) = D at *
  have : 0 < B * B + q * (-D * -D) := by
    have h5 : 0 ≤ q * (-D * -D) := mul_nonneg h0 (mul_self_nonneg _)
    have h6 : 0 < B * B := mul_pos t3 t3
    linarith
  have h3 : 0 < A ^ 2 * (C ^ 2 * B ^ 2) + q * C ^ 2 * (A ^ 2 * D ^ 2) := by positivity
  have h4 : 0 < 1 + q * C ^ 2 / A ^ 2 * (A / B * (D / C)) ^ 2 := by positivity
  rw [div_eq_div_iff (mul_pos this (by positivity)).ne' h4.ne']
  field_simp
  ring

lemma kk_lt : kk q < 1 := by
  -- it holds deep down, and `k < 1` follows from `k₁ < 1`
  refine descend h0 h1 (p := fun q => kk q < 1) (fun q g0 g1 h => ?_) ?_
  · have e := kk_step g0 g1
    obtain ⟨a, b⟩ := sq_lt g0 g1
    have k0 := kk_nonneg g0 g1; have k1 := kk_nonneg a b
    by_contra hc; push Not at hc
    have : (1 + kk (q ^ 2)) ^ 2 ≤ 4 * kk (q ^ 2) := by
      rw [← e]; exact le_mul_of_one_le_left (by positivity) (by nlinarith)
    nlinarith [sq_pos_of_pos (sub_pos.2 h)]
  · have := ((nome_tendsto h0 h1).sqrt.mul ((U_lim h0 h1 0).pow 2)).div ((T_lim h0 h1 0).pow 2) (by norm_num)
    simp only [sqrt_zero, zero_mul, one_pow, div_one] at this
    exact this.eventually_lt_const one_pos

end Step

lemma gauss_mem {k s : ℝ} (hk : 0 ≤ k) (hk1 : k < 1) (h0 : 0 ≤ s) (h1 : s ≤ 1) :
    0 ≤ gauss k s ∧ gauss k s ≤ 1 ∧ (s < 1 → gauss k s < 1) := by
  have hd : 0 < 1 + k * s ^ 2 := by positivity
  have h2 : 0 < 1 - k * s := by nlinarith
  refine ⟨by unfold gauss; positivity, ?_, fun h => ?_⟩
  · unfold gauss; rw [div_le_one hd]; nlinarith [mul_nonneg (sub_nonneg.2 h1) h2.le]
  · unfold gauss; rw [div_lt_one hd]; nlinarith [mul_pos (sub_pos.2 h) h2]

open Jacobi in
/-- **Gauss's transformation of the integral**: `F(arcsin g(s) | k) = (1 + k₁) F(arcsin s | k₁)`. -/
theorem gauss_J {k k₁ : ℝ} (h0 : 0 ≤ k₁) (h1 : k₁ < 1) (hk0 : 0 ≤ k) (hk1 : k < 1) (hk : k ^ 2 * (1 + k₁) ^ 2 = 4 * k₁)
    {s : ℝ} (s0 : 0 ≤ s) (s1 : s ≤ 1) :
    J 1 √(1 - k ^ 2) (arcsin (gauss k₁ s)) = (1 + k₁) * J 1 √(1 - k₁ ^ 2) (arcsin s) := by
  have b0 : 0 < √(1 - k ^ 2) := sqrt_pos.2 (by nlinarith)
  have b1 : 0 < √(1 - k₁ ^ 2) := sqrt_pos.2 (by nlinarith)
  have ew : ∀ {κ x : ℝ}, 0 ≤ κ → κ < 1 → -1 ≤ x → x ≤ 1 → w 1 √(1 - κ ^ 2) (arcsin x) = √(1 - κ ^ 2 * x ^ 2) := fun {κ x} a b c d => by
    rw [w, sq_sqrt (by nlinarith), sin_arcsin c d, cos_sq', sin_arcsin c d]; congr 1; ring
  have hd : ∀ x ∈ Set.Ico 0 s, HasDerivAt (fun x => J 1 √(1 - k ^ 2) (arcsin (gauss k₁ x)) - (1 + k₁) * J 1 √(1 - k₁ ^ 2) (arcsin x)) 0 x := by
    rintro x ⟨x0, x1⟩
    have x1 : x < 1 := x1.trans_le s1
    obtain ⟨y0, -, y1⟩ := gauss_mem h0 h1 x0 x1.le
    have y1 := y1 x1
    have hD : 0 < 1 + k₁ * x ^ 2 := by positivity
    have hg : HasDerivAt (gauss k₁) ((1 + k₁) * (1 - k₁ * x ^ 2) / (1 + k₁ * x ^ 2) ^ 2) x := by
      have a : HasDerivAt (fun x => (1 + k₁) * x) (1 + k₁) x := by simpa using (hasDerivAt_id' x).const_mul (1 + k₁)
      have b : HasDerivAt (fun x => 1 + k₁ * x ^ 2) (k₁ * (2 * x)) x := by
        simpa using (((hasDerivAt_id' x).fun_pow 2).const_mul k₁).const_add 1
      refine (a.div b hD.ne').congr_deriv ?_
      field_simp; ring
    have d1 := (J_deriv one_pos b0 _).comp x ((hasDerivAt_arcsin (by linarith) y1.ne).comp x hg)
    have d2 := ((J_deriv one_pos b1 _).comp x (hasDerivAt_arcsin (by linarith) x1.ne)).const_mul (1 + k₁)
    refine (d1.sub d2).congr_deriv ?_
    simp only [Function.comp]
    rw [ew hk0 hk1 (by linarith) y1.le, ew h0 h1 (by linarith) x1.le]
    -- the two roots
    have p1 : 0 < 1 - x ^ 2 := by nlinarith
    have p2 : 0 < 1 - k₁ ^ 2 * x ^ 2 := by nlinarith [mul_self_nonneg (k₁ * x), mul_nonneg h0 x0, mul_lt_one_of_nonneg_of_lt_one_left h0 h1 x1.le]
    have p3 : 0 < 1 - k₁ * x ^ 2 := by nlinarith
    have e1 : 1 - gauss k₁ x ^ 2 = (1 - x ^ 2) * (1 - k₁ ^ 2 * x ^ 2) / (1 + k₁ * x ^ 2) ^ 2 := by
      unfold gauss; field_simp; ring
    have e2 : 1 - k ^ 2 * gauss k₁ x ^ 2 = ((1 - k₁ * x ^ 2) / (1 + k₁ * x ^ 2)) ^ 2 := by
      have : k ^ 2 * gauss k₁ x ^ 2 = 4 * k₁ * x ^ 2 / (1 + k₁ * x ^ 2) ^ 2 := by
        unfold gauss; rw [← hk]; field_simp
      rw [this]; field_simp; ring
    rw [e1, e2, sqrt_sq (by positivity), sqrt_div (by positivity), sqrt_sq hD.le, sqrt_mul p1.le]
    have r1 := sqrt_pos.2 p1; have r2 := sqrt_pos.2 p2
    field_simp; ring
  have c := constant_of_has_deriv_right_zero (f := fun x => J 1 √(1 - k ^ 2) (arcsin (gauss k₁ x)) - (1 + k₁) * J 1 √(1 - k₁ ^ 2) (arcsin x))
    (a := 0) (b := s) (by
      have cJ : ∀ {b : ℝ}, 0 < b → Continuous (J 1 b) := fun hb => continuous_iff_continuousAt.2 fun x => (J_deriv one_pos hb x).continuousAt
      have cg : ContinuousOn (gauss k₁) (Set.Icc 0 s) := by
        have c1 : Continuous fun x : ℝ => (1 + k₁) * x := by fun_prop
        have c2 : Continuous fun x : ℝ => 1 + k₁ * x ^ 2 := by fun_prop
        exact (c1.div c2 fun x => (by positivity : 0 < 1 + k₁ * x ^ 2).ne').continuousOn
      exact ((cJ b0).comp_continuousOn (continuous_arcsin.comp_continuousOn cg)).sub
        (continuousOn_const.mul ((cJ b1).comp continuous_arcsin).continuousOn)) (fun x hx => (hd x hx).hasDerivWithinAt) s ⟨s0, le_rfl⟩
  have z : ∀ a b, J a b 0 = 0 := fun a b => by rw [J, intervalIntegral.integral_same]
  simp only [gauss, mul_zero, zero_div, arcsin_zero, z, sub_zero] at c
  unfold gauss; linarith

/-! ### The amplitude -/

section Amplitude
open Jacobi
variable {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1)
include h0 h1

lemma S_lim (v : ℝ) : Tendsto (fun j => S (nome q j) v) atTop (𝓝 (sin v)) := by
  have := ((T_lim h0 h1 0).div (T_lim h0 h1 (v + π / 2)) one_ne_zero).mul
    ((U_lim h0 h1 (v - π / 2)).div (U_lim h0 h1 0) (by simp))
  rw [cos_sub_pi_div_two, cos_zero] at this
  simpa [S] using this

lemma kk_lim : Tendsto (fun j => kk (nome q j)) atTop (𝓝 0) := by
  have := ((nome_tendsto h0 h1).sqrt.mul ((U_lim h0 h1 0).pow 2)).div ((T_lim h0 h1 0).pow 2) (by norm_num)
  simp only [sqrt_zero, zero_mul, one_pow, div_one] at this
  exact this

lemma S_mem {v : ℝ} (v0 : 0 ≤ v) (v1 : v ≤ π / 2) : 0 ≤ S q v ∧ S q v ≤ 1 := by
  rcases v1.eq_or_lt with rfl | v1
  · have : S q (π / 2) = 1 := by
      unfold S
      rw [show π / 2 + π / 2 = 0 + π by ring, T_shift, sub_self, div_self (T_pos h0 h1 0).ne', div_self (U_pos h0 h1 (by simp)).ne', one_mul]
    rw [this]; norm_num
  have pos : ∀ q, 0 ≤ q → q < 1 → 0 ≤ S q v := fun q h0 h1 => by
    have t := T_pos h0 h1 0; have t' := T_pos h0 h1 (v + π / 2); have u := U_pos h0 h1 (x := 0) (by simp)
    have : 0 ≤ U q (v - π / 2) := by
      rcases v0.eq_or_lt with rfl | v0
      · rw [zero_sub, U_neg, U_half]
      · exact (U_pos h0 h1 (by rw [cos_sub_pi_div_two]; exact sin_pos_of_pos_of_lt_pi v0 (by linarith))).le
    unfold S; positivity
  refine ⟨pos q h0 h1, descend h0 h1 (p := fun q => S q v ≤ 1) (fun q g0 g1 h => ?_) ?_⟩
  · obtain ⟨a, b⟩ := sq_lt g0 g1
    rw [S_step g0 g1]; exact (gauss_mem (kk_nonneg a b) (kk_lt a b) (pos _ a b) h).2.1
  · have : sin v < 1 := by
      rw [← sin_pi_div_two]; exact sin_lt_sin_of_lt_of_le_pi_div_two (by linarith) le_rfl v1
    exact ((S_lim h0 h1 v).eventually_lt_const this).mono fun _ h => h.le

/-- **The elliptic integral up to the amplitude whose sine the series give is `θ₃² v`**, on the first quarter. -/
theorem amplitude {v : ℝ} (v0 : 0 ≤ v) (v1 : v ≤ π / 2) : J 1 √(1 - kk q ^ 2) (arcsin (S q v)) = T q 0 ^ 2 * v := by
  -- the ratio does not change with the level, and tends to `v`
  have step : ∀ q, 0 ≤ q → q < 1 → J 1 √(1 - kk q ^ 2) (arcsin (S q v)) / T q 0 ^ 2 =
      J 1 √(1 - kk (q ^ 2) ^ 2) (arcsin (S (q ^ 2) v)) / T (q ^ 2) 0 ^ 2 := fun q g0 g1 => by
    obtain ⟨a, b⟩ := sq_lt g0 g1
    obtain ⟨s0, s1⟩ := S_mem a b v0 v1
    have k0 := kk_nonneg a b
    rw [S_step g0 g1, gauss_J k0 (kk_lt a b) (kk_nonneg g0 g1) (kk_lt g0 g1) (kk_step g0 g1) s0 s1, T_scale g0 g1]
    have := T_pos a b 0; field_simp
  have const : ∀ j, J 1 √(1 - kk (nome q j) ^ 2) (arcsin (S (nome q j) v)) / T (nome q j) 0 ^ 2 =
      J 1 √(1 - kk q ^ 2) (arcsin (S q v)) / T q 0 ^ 2 := by
    intro j
    induction j with
    | zero => simp [nome]
    | succ j ih => obtain ⟨a, -, b⟩ := nome_mem h0 h1 j; rw [nome_succ, ← step _ a b, ih]
  have hφ : Tendsto (fun j => arcsin (S (nome q j) v)) atTop (𝓝 v) := by
    have := (continuous_arcsin.tendsto _).comp (S_lim h0 h1 v)
    rwa [arcsin_sin (by linarith) v1] at this
  have hb : Tendsto (fun j => √(1 - kk (nome q j) ^ 2)) atTop (𝓝 1) := by
    have := (((kk_lim h0 h1).pow 2).const_sub 1).sqrt; simpa using this
  have hJ : Tendsto (fun j => J 1 √(1 - kk (nome q j) ^ 2) (arcsin (S (nome q j) v))) atTop (𝓝 v) := by
    have key : ∀ j, arcsin (S (nome q j) v) ≤ J 1 √(1 - kk (nome q j) ^ 2) (arcsin (S (nome q j) v)) ∧
        J 1 √(1 - kk (nome q j) ^ 2) (arcsin (S (nome q j) v)) ≤ arcsin (S (nome q j) v) / √(1 - kk (nome q j) ^ 2) := fun j => by
      obtain ⟨a, -, b⟩ := nome_mem h0 h1 j
      have k0 := kk_nonneg a b; have k1 := kk_lt a b
      have := J_last (a := 1) (b := √(1 - kk (nome q j) ^ 2)) (sqrt_pos.2 (by nlinarith)) (sqrt_le_one.2 (by nlinarith))
        (arcsin_nonneg.2 (S_mem a b v0 v1).1)
      rwa [div_one] at this
    have up := hφ.div hb one_ne_zero
    rw [div_one] at up
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le hφ up (fun j => (key j).1) fun j => (key j).2
  have hT := hJ.div ((T_lim h0 h1 0).pow 2) (by norm_num)
  simp only [one_pow, div_one] at hT
  have := tendsto_nhds_unique (hT.congr const) tendsto_const_nhds
  have t := T_pos h0 h1 0
  rw [eq_comm, div_eq_iff (by positivity)] at this
  linarith

/-- `K = π θ₃²/2` -/
theorem quarter : J 1 √(1 - kk q ^ 2) (π / 2) = π / 2 * T q 0 ^ 2 := by
  have h := amplitude h0 h1 (v := π / 2) (by positivity) le_rfl
  have : S q (π / 2) = 1 := by
    unfold S
    rw [show π / 2 + π / 2 = 0 + π by ring, T_shift, sub_self, div_self (T_pos h0 h1 0).ne', div_self (U_pos h0 h1 (by simp)).ne', one_mul]
  rw [this, arcsin_one] at h; linarith

omit h0 h1 in
lemma J_odd (a b φ : ℝ) : J a b (-φ) = -J a b φ := by
  unfold J
  have e := intervalIntegral.integral_comp_neg (a := 0) (b := φ) fun θ => 1 / w a b θ
  have e2 : (∫ θ in (0 : ℝ)..φ, 1 / w a b (-θ)) = ∫ θ in (0 : ℝ)..φ, 1 / w a b θ :=
    intervalIntegral.integral_congr fun θ _ => by simp [w]
  rw [neg_zero, e2] at e
  rw [e, intervalIntegral.integral_symm]

omit h0 h1 in
lemma S_odd (q v : ℝ) : S q (-v) = -S q v := by
  unfold S
  rw [show -v + π / 2 = -(v - π / 2) by ring, show -v - π / 2 = -(v + π / 2) by ring, T_neg, U_neg,
    show v + π / 2 = v - π / 2 + π by ring, T_shift, U_shift]; ring
omit h0 h1 in
lemma S_shift (q v : ℝ) : S q (v + π) = -S q v := by
  unfold S
  rw [show v + π + π / 2 = v + π / 2 + π by ring, show v + π - π / 2 = v - π / 2 + π by ring, T_shift, U_shift]; ring

/-- **For every `v`**: the angle with `F(φ | k²) = θ₃² v` has the series' value as its sine. -/
theorem sn_series {v φ : ℝ} (h : J 1 √(1 - kk q ^ 2) φ = T q 0 ^ 2 * v) : sin φ = S q v := by
  have k0 := kk_nonneg h0 h1; have k1 := kk_lt h0 h1
  have hb : 0 < √(1 - kk q ^ 2) := sqrt_pos.2 (by nlinarith)
  have inj := (J_strictMono one_pos hb).injective
  -- within half a turn
  have half : ∀ {r ψ : ℝ}, |r| ≤ π / 2 → J 1 √(1 - kk q ^ 2) ψ = T q 0 ^ 2 * r → sin ψ = S q r := fun {r ψ} hr hψ => by
    rcases le_total 0 r with h | h
    · rw [abs_of_nonneg h] at hr
      obtain ⟨s0, s1⟩ := S_mem h0 h1 h hr
      rw [inj (hψ.trans (amplitude h0 h1 h hr).symm), sin_arcsin (by linarith) s1]
    · rw [abs_of_nonpos h] at hr
      obtain ⟨s0, s1⟩ := S_mem h0 h1 (by linarith : 0 ≤ -r) hr
      have : J 1 √(1 - kk q ^ 2) (-ψ) = J 1 √(1 - kk q ^ 2) (arcsin (S q (-r))) := by
        rw [J_odd, hψ, amplitude h0 h1 (by linarith) hr]; ring
      have := inj this
      rw [← neg_neg (sin ψ), ← sin_neg, this, sin_arcsin (by linarith) s1, S_odd, neg_neg]
  -- and any whole number of them away
  have whole : ∀ (j : ℤ) (r : ℝ), S q (r + j * π) = cos (j * π) * S q r := fun j r => by
    induction j using Int.induction_on with
    | zero => simp
    | succ j ih =>
      rw [show r + ((j : ℤ) + 1 : ℤ) * π = r + (j : ℤ) * π + π by push_cast; ring, S_shift, ih,
        show (((j : ℤ) + 1 : ℤ) : ℝ) * π = (j : ℤ) * π + π by push_cast; ring, cos_add_pi]; ring
    | pred j ih =>
      have := S_shift q (r + (-(j : ℤ) - 1 : ℤ) * π)
      rw [show r + ((-(j : ℤ) - 1 : ℤ) : ℝ) * π + π = r + (-(j : ℤ) : ℤ) * π by push_cast; ring, ih] at this
      rw [show ((-(j : ℤ) : ℤ) : ℝ) * π = ((-(j : ℤ) - 1 : ℤ) : ℝ) * π + π by push_cast; ring, cos_add_pi] at this
      linarith
  obtain ⟨j, hj⟩ : ∃ j : ℤ, |v - j * π| ≤ π / 2 := ⟨round (v / π), by
    have := abs_sub_round (v / π)
    have e : v - round (v / π) * π = (v / π - round (v / π)) * π := by field_simp
    rw [e, abs_mul, abs_of_pos pi_pos]; nlinarith [pi_pos]⟩
  have hs := half (ψ := φ - j * π) hj (by
    have := J_shift one_pos hb (φ - j * π) j
    rw [sub_add_cancel, h, J_pi one_pos hb, quarter h0 h1] at this
    linear_combination -this)
  have e := whole j (v - j * π)
  rw [sub_add_cancel] at e
  rw [e, ← hs, sin_sub_int_mul_pi]
  have h2 : cos (j * π) = (-1) ^ j := cos_int_mul_pi j
  rw [h2, ← mul_assoc, ← mul_zpow]; norm_num

end Amplitude

/-! ### The nome -/

section Nome
open Jacobi

private lemma exp_lt {x : ℝ} (h : x < 0) : exp x < 1 := by rw [← exp_zero]; exact exp_lt_exp.2 h

/-- `K(m)` -/
noncomputable def K (m : ℝ) : ℝ := J 1 √(1 - m) (π / 2)

/-- Poisson's sum formula, for the squares: `θ₃²(e^(−π/t)) = t θ₃²(e^(−πt))` -/
lemma poisson {t : ℝ} (ht : 0 < t) : T (exp (-π / t)) 0 ^ 2 = t * T (exp (-π * t)) 0 ^ 2 := by
  have e : ∀ a : ℝ, T (exp a) 0 = ∑' n : ℤ, exp (a * (n : ℝ) ^ 2) := fun a => by
    unfold T; refine tsum_congr fun n => ?_
    rw [mul_zero, cos_zero, mul_one, P, ← exp_nat_mul]; congr 1
    have : ((n ^ 2).toNat : ℝ) = (n : ℝ) ^ 2 := by
      have := Int.toNat_of_nonneg (sq_nonneg n); exact_mod_cast this
    rw [this]; ring
  have h := Real.tsum_exp_neg_mul_int_sq ht
  rw [← sqrt_eq_rpow] at h
  rw [e, e, h]
  have := sqrt_pos.2 ht
  rw [mul_pow, div_pow, sq_sqrt ht.le]; field_simp

variable {t : ℝ} (ht : 0 < t)
include ht

/-- The two moduli of `e^(−πt)` and `e^(−π/t)` are complementary, and their quarter periods have the ratio `t`. -/
theorem complementary :
    kk (exp (-π * t)) ^ 2 + kk (exp (-π / t)) ^ 2 = 1 ∧ K (kk (exp (-π / t)) ^ 2) = t * K (kk (exp (-π * t)) ^ 2) := by
  have lt : ∀ {s : ℝ}, 0 < s → 0 ≤ exp (-π * s) ∧ exp (-π * s) < 1 := fun hs => ⟨(exp_pos _).le, exp_lt (by nlinarith [pi_pos])⟩
  -- `θ₂²(p²) = θ₃²(p) − θ₃²(p²)`
  have two : ∀ {p : ℝ}, 0 ≤ p → p < 1 → kk (p ^ 2) * T (p ^ 2) 0 ^ 2 = T p 0 ^ 2 - T (p ^ 2) 0 ^ 2 := fun g0 g1 => by
    obtain ⟨a, b⟩ := sq_lt g0 g1
    rw [kk_sq g0 g1, div_mul_cancel₀ _ (pow_pos (T_pos a b 0) 2).ne', (squares g0 g1).1]; ring
  obtain ⟨q, hq⟩ : ∃ q, q = exp (-π * t) := ⟨_, rfl⟩
  obtain ⟨r, hr⟩ : ∃ r, r = exp (-π / t) := ⟨_, rfl⟩
  obtain ⟨p, hp⟩ : ∃ p, p = exp (-π / (2 * t)) := ⟨_, rfl⟩
  have q01 := lt ht; rw [← hq] at q01
  have r01 : 0 ≤ r ∧ r < 1 := by have := lt (inv_pos.2 ht); rwa [← div_eq_mul_inv, ← hr] at this
  have p01 : 0 ≤ p ∧ p < 1 := by have := lt (inv_pos.2 (by positivity : 0 < 2 * t)); rwa [← div_eq_mul_inv, ← hp] at this
  have pr : p ^ 2 = r := by rw [hp, hr, ← exp_nat_mul]; congr 1; push_cast; field_simp
  have q2 : q ^ 2 = exp (-π * (2 * t)) := by rw [hq, ← exp_nat_mul]; congr 1; push_cast; ring
  have P1 := poisson ht; have P2 := poisson (by positivity : 0 < 2 * t)
  rw [← hq, ← hr] at P1; rw [← hp, ← q2] at P2
  have k2 := two p01.1 p01.2
  rw [pr, P1, P2] at k2
  -- `k' = θ₄²/θ₃²`
  obtain ⟨g0, g1⟩ := sq_lt q01.1 q01.2
  have t0 := T_pos q01.1 q01.2 0; have tr := T_pos r01.1 r01.2 0
  obtain ⟨c, d⟩ := squares q01.1 q01.2
  have k3 : kk r * T q 0 ^ 2 = 2 * T (q ^ 2) 0 ^ 2 - T q 0 ^ 2 := by
    refine mul_left_cancel₀ ht.ne' ?_; linear_combination k2
  have k4 : kk q ^ 2 * (T q 0 ^ 2) ^ 2 = q * (U q 0 ^ 2) ^ 2 := by
    unfold kk; rw [div_pow, mul_pow, sq_sqrt q01.1]; field_simp
  rw [← hq, ← hr]
  constructor
  · have : (kk q ^ 2 + kk r ^ 2 - 1) * (T q 0 ^ 2) ^ 2 = 0 := by
      have e : kk r ^ 2 * (T q 0 ^ 2) ^ 2 = (2 * T (q ^ 2) 0 ^ 2 - T q 0 ^ 2) ^ 2 := by rw [← k3]; ring
      rw [sub_mul, add_mul, k4, e, d, c]; ring
    rcases mul_eq_zero.1 this with h | h
    · linarith
    · exact absurd h (by positivity)
  · unfold K; rw [quarter q01.1 q01.2, quarter r01.1 r01.2, P1]; ring

omit ht in
/-- `K` rises. -/
lemma K_strictMono {m m' : ℝ} (h : m < m') (h' : m' < 1) : K m < K m' := by
  have b : 0 < √(1 - m) := sqrt_pos.2 (by linarith)
  have b' : 0 < √(1 - m') := sqrt_pos.2 (by linarith)
  have hw : ∀ θ, w 1 √(1 - m') θ ≤ w 1 √(1 - m) θ := fun θ => by
    unfold w; rw [sq_sqrt (by linarith), sq_sqrt (by linarith)]; gcongr
  unfold K J
  refine intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt (by positivity)
    (J_cont one_pos b).continuousOn (J_cont one_pos b').continuousOn
    (fun θ _ => one_div_le_one_div_of_le (w_pos one_pos b' θ) (hw θ)) ⟨π / 2, ⟨by positivity, le_rfl⟩, ?_⟩
  refine one_div_lt_one_div_of_lt (w_pos one_pos b' _) ?_
  unfold w; rw [sq_sqrt (by linarith), sq_sqrt (by linarith)]
  simp only [cos_pi_div_two, sin_pi_div_two]; exact sqrt_lt_sqrt (by linarith) (by linarith)

end Nome

lemma K_pos {m : ℝ} (h : m < 1) : 0 < K m := by
  have := Jacobi.J_strictMono one_pos (sqrt_pos.2 (sub_pos.2 h)) (by positivity : (0 : ℝ) < π / 2)
  rwa [show Jacobi.J 1 √(1 - m) 0 = 0 by rw [Jacobi.J, intervalIntegral.integral_same]] at this

/-- **`Ell::new`'s nome is the right one**: for `0 < m < 1` and `q = exp(−π K(1 − m)/K(m))`, the thetas of `q` have
`θ₂⁴/θ₃⁴ = m`. -/
theorem nome_eq {m : ℝ} (h0 : 0 < m) (h1 : m < 1) :
    kk (exp (-π * (K (1 - m) / K m))) ^ 2 = m := by
  have ht : 0 < K (1 - m) / K m := div_pos (K_pos (by linarith)) (K_pos h1)
  obtain ⟨a, b⟩ := complementary ht
  have q0 : 0 < exp (-π * (K (1 - m) / K m)) := exp_pos _
  have q1 : exp (-π * (K (1 - m) / K m)) < 1 := exp_lt (by nlinarith [pi_pos])
  have k1 := kk_lt q0.le q1
  have k0 : 0 < kk (exp (-π * (K (1 - m) / K m))) := by
    have := U_pos q0.le q1 (x := 0) (by simp); have := T_pos q0.le q1 0; have := sqrt_pos.2 q0
    unfold kk; positivity
  obtain ⟨M, hM⟩ : ∃ M, M = kk (exp (-π * (K (1 - m) / K m))) ^ 2 := ⟨_, rfl⟩
  have M0 : 0 < M := by rw [hM]; positivity
  have M1 : M < 1 := by rw [hM]; nlinarith
  rw [← hM] at a b ⊢
  rw [show kk (exp (-π / (K (1 - m) / K m))) ^ 2 = 1 - M by linarith] at b
  -- `K(1 − M)/K(M) = K(1 − m)/K(m)`, and the ratio falls
  have pm := K_pos h1; have pM := K_pos M1
  have e : K (1 - M) * K m = K (1 - m) * K M := by rw [b]; field_simp
  have p1 := K_pos (by linarith : 1 - m < 1); have p2 := K_pos (by linarith : 1 - M < 1)
  rcases lt_trichotomy M m with h | h | h
  · have a1 := K_strictMono h h1; have a2 := K_strictMono (by linarith : 1 - m < 1 - M) (by linarith)
    nlinarith [mul_lt_mul'' a2 a1 p1.le pM.le]
  · exact h
  · have a1 := K_strictMono h M1; have a2 := K_strictMono (by linarith : 1 - M < 1 - m) (by linarith)
    nlinarith [mul_lt_mul'' a2 a1 p2.le pm.le]

/-- **`Ell::sn`**, before the series are cut: with `v = π u/(2K)`, the sine of the angle `φ` at which `F(φ | m) = u` is
`(θ₃/θ₂) θ₁(v)/θ₄(v)`. For every `u`; `m = 0` is `sn_series` with `q = 0`. -/
theorem sn_theta {m : ℝ} (h0 : 0 < m) (h1 : m < 1) {u φ : ℝ} (h : Jacobi.J 1 √(1 - m) φ = u) :
    sin φ = S (exp (-π * (K (1 - m) / K m))) (π / (2 * K m) * u) := by
  have ht : 0 < K (1 - m) / K m := div_pos (K_pos (by linarith)) (K_pos h1)
  have q0 := (exp_pos (-π * (K (1 - m) / K m))).le
  have q1 : exp (-π * (K (1 - m) / K m)) < 1 := exp_lt (by nlinarith [pi_pos])
  have hk := nome_eq h0 h1
  have hK := quarter q0 q1
  refine sn_series q0 q1 ?_
  rw [hk] at hK ⊢
  rw [h]
  have : K m = π / 2 * T (exp (-π * (K (1 - m) / K m))) 0 ^ 2 := hK
  have hp := K_pos h1
  generalize T (exp (-π * (K (1 - m) / K m))) 0 ^ 2 = X at *
  rw [eq_comm, mul_comm, mul_assoc, div_mul_eq_mul_div, div_eq_iff (by positivity)]
  rw [this]; ring

/-! ### Cutting the series -/

section Cut
variable {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1)
include h0 h1

/-- A tail of powers whose exponents rise by at least one a step -/
lemma tail {e : ℕ → ℕ} {N : ℕ} (he : ∀ i, e N + i ≤ e (N + i)) (α : ℕ → ℝ) (hs : Summable fun i => q ^ e i * cos (α i)) :
    |(∑' i, q ^ e i * cos (α i)) - ∑ i ∈ Finset.range N, q ^ e i * cos (α i)| ≤ q ^ e N / (1 - q) := by
  rw [← hs.sum_add_tsum_nat_add N, add_sub_cancel_left]
  have g := (hasSum_geometric_of_lt_one h0 h1).mul_left (q ^ e N)
  rw [← div_eq_mul_inv] at g
  rw [← norm_eq_abs]
  refine tsum_of_norm_bounded g fun i => ?_
  rw [norm_mul, norm_of_nonneg (pow_nonneg h0 _), ← pow_add, add_comm i N]
  exact (mul_le_of_le_one_right (pow_nonneg h0 _) (abs_cos_le_one _)).trans (pow_le_pow_of_le_one h0 h1.le (he i))

omit h0 h1 in
lemma P_nat (k : ℕ) {l : ℤ} (h : l = k) : P q l = q ^ k := by unfold P; rw [h, Int.toNat_natCast]

/-- **`tail1`**: `θ₁` and `θ₂` (over `2 q^(1/4)`) from the terms up to `n` -/
theorem U_cut (x : ℝ) (n : ℕ) :
    |U q x / 2 - ∑ i ∈ Finset.range (n + 1), q ^ (i * (i + 1)) * cos ((2 * i + 1) * x)| ≤ q ^ ((n + 1) * (n + 2)) / (1 - q) := by
  obtain ⟨f, hf⟩ : ∃ f : ℤ → ℝ, ∀ n, f n = P q (n * (n + 1)) * cos ((2 * n + 1) * x) := ⟨_, fun _ => rfl⟩
  have hs : Summable f := (summable_congr hf).2 (sum_mul_cos (sumU h0 h1) fun n => P_nonneg h0 _)
  have e1 : ∀ i : ℕ, f i = q ^ (i * (i + 1)) * cos ((2 * i + 1) * x) := fun i => by
    rw [hf, P_nat (i * (i + 1)) (by push_cast; ring), Int.cast_natCast]
  have e2 : ∀ i : ℕ, f (-(i + 1)) = q ^ (i * (i + 1)) * cos ((2 * i + 1) * x) := fun i => by
    rw [hf, P_nat (i * (i + 1)) (by push_cast; ring), show (2 * ((-((i : ℤ) + 1) : ℤ) : ℝ) + 1) * x = -((2 * i + 1) * x) by push_cast; ring, cos_neg]
  have hn : Summable fun i : ℕ => f i := hs.comp_injective Nat.cast_injective
  have hn' := (summable_congr e1).1 hn
  have hU : U q x = 2 * ∑' i : ℕ, q ^ (i * (i + 1)) * cos ((2 * i + 1) * x) := by
    unfold U
    rw [← tsum_congr hf, tsum_of_nat_of_neg_add_one hn ((summable_congr e2).2 hn'), tsum_congr e1, tsum_congr e2]; ring
  rw [hU, mul_div_cancel_left₀ _ two_ne_zero]
  exact tail h0 h1 (e := fun i => i * (i + 1)) (N := n + 1) (fun i => by nlinarith) _ hn'

/-- **`tail4`**: `θ₃` and `θ₄` -/
theorem T_cut (x : ℝ) (n : ℕ) :
    |T q x - (1 + 2 * ∑ i ∈ Finset.range n, q ^ ((i + 1) ^ 2) * cos (2 * (i + 1) * x))| ≤ 2 * (q ^ ((n + 1) ^ 2) / (1 - q)) := by
  obtain ⟨f, hf⟩ : ∃ f : ℤ → ℝ, ∀ n, f n = P q (n ^ 2) * cos (2 * n * x) := ⟨_, fun _ => rfl⟩
  have hs : Summable f := (summable_congr hf).2 (sum_mul_cos (sumT h0 h1) fun n => P_nonneg h0 _)
  have e1 : ∀ i : ℕ, f ((i + 1 : ℕ) : ℤ) = q ^ ((i + 1) ^ 2) * cos (2 * (i + 1) * x) := fun i => by
    rw [hf, P_nat ((i + 1) ^ 2) (by push_cast; ring), Int.cast_natCast, Nat.cast_succ]
  have e2 : ∀ i : ℕ, f (-(i + 1)) = q ^ ((i + 1) ^ 2) * cos (2 * (i + 1) * x) := fun i => by
    rw [hf, P_nat ((i + 1) ^ 2) (by push_cast; ring), show 2 * ((-((i : ℤ) + 1) : ℤ) : ℝ) * x = -(2 * (i + 1) * x) by push_cast; ring, cos_neg]
  have hn : Summable fun i : ℕ => f i := hs.comp_injective Nat.cast_injective
  have hn' := (summable_congr e1).1 ((summable_nat_add_iff 1).2 hn)
  have f0 : f ((0 : ℕ) : ℤ) = 1 := by rw [hf]; simp [P]
  have hT : T q x = 1 + 2 * ∑' i : ℕ, q ^ ((i + 1) ^ 2) * cos (2 * (i + 1) * x) := by
    unfold T
    rw [← tsum_congr hf, tsum_of_nat_of_neg_add_one hn ((summable_congr e2).2 hn'), hn.tsum_eq_zero_add, tsum_congr e1,
      tsum_congr e2, f0]; ring
  have := tail h0 h1 (e := fun i => (i + 1) ^ 2) (N := n) (fun i => by nlinarith [Nat.zero_le (n * i), Nat.zero_le (i * i)]) (fun i => 2 * (i + 1) * x) hn'
  rw [hT, add_sub_add_left_eq_sub, ← mul_sub, abs_mul, abs_two]
  linarith

end Cut

end GRKitChecks.Theta
