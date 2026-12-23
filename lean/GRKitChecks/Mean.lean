/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Jacobi

/-!
# `K` and `E` by the arithmetic–geometric mean, with the bounds that certify them (GRKit `grkit-prec/ell.rs`)

`agm` steps `a₀ = 1`, `b₀ = √(1 − m)`, `aₙ = ½(aₙ₋₁ + bₙ₋₁)`, `bₙ = √(aₙ₋₁bₙ₋₁)`, sums `Σ = ½m + Σ 2^(n−1) cₙ²`,
`cₙ = ½(aₙ₋₁ − bₙ₋₁)`, stops at some `n ≥ 1` and with `t = cₙ²/aₙ` returns `aₙ ± t` for `M` and `Σ ± 2^(n−1) t²`, from which
`K = π/(2M)`, `E = K(1 − Σ)`. `mean_bound` and `sum_bound` say that the true values lie inside, wherever it stops.

`J(φ; a, b)` is unchanged by a step (`landen`). The other integral, `W(φ; a, b) = ∫₀^φ √(a² cos² + b² sin²)`, changes by
`2W₁ − W₀ = a₀b₀ J` (`second`), so `W − a²J` doubles and loses `½c²J` at each step, and it is never more than `c²J`.
-/

namespace GRKitChecks.Mean

open Real MeasureTheory intervalIntegral Jacobi Carlson

/-- The second integral; `E(φ | m) = W(φ; 1, √(1 − m))` -/
noncomputable def W (a b φ : ℝ) : ℝ := ∫ θ in (0 : ℝ)..φ, w a b θ

theorem W_deriv (a b φ : ℝ) : HasDerivAt (W a b) (w a b φ) φ :=
  integral_hasDerivAt_right ((w_cont a b).intervalIntegrable _ _)
    ((w_cont a b).stronglyMeasurableAtFilter _ _) (w_cont a b).continuousAt

lemma w_flip (a b θ : ℝ) : w a b (π - θ) = w a b θ := by
  unfold w; rw [cos_pi_sub, sin_pi_sub, neg_sq]

theorem W_pi (a b : ℝ) : W a b π = 2 * W a b (π / 2) := by
  have h : ∫ θ in (π / 2)..π, w a b θ = ∫ θ in (0 : ℝ)..(π / 2), w a b θ := by
    have := integral_comp_sub_left (a := 0) (b := π / 2) (fun θ => w a b θ) π
    rw [show π - π / 2 = π / 2 by ring, sub_zero] at this
    rw [← this]
    exact integral_congr fun θ _ => w_flip a b θ
  unfold W
  rw [← integral_add_adjacent_intervals ((w_cont a b).intervalIntegrable 0 (π / 2))
    ((w_cont a b).intervalIntegrable (π / 2) π), h]; ring

section Step
variable {a b : ℝ}

/-- **Landen's step for the second integral** -/
theorem landen_W (hb : 0 < b) (hba : b ≤ a) (φ : ℝ) :
    W a b (up ((a - b) / (a + b)) φ) =
      W ((a + b) / 2) √(a * b) φ + (a - b) / 2 * sin φ - 1 / 2 * (a * b) * J ((a + b) / 2) √(a * b) φ := by
  have ha : 0 < a := hb.trans_le hba
  obtain ⟨k, hk⟩ : ∃ k, k = (a - b) / (a + b) := ⟨_, rfl⟩
  obtain ⟨A, hA⟩ : ∃ A, A = (a + b) / 2 := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g, g = √(a * b) := ⟨_, rfl⟩
  have hA0 : 0 < A := by rw [hA]; positivity
  have hk0 : 0 ≤ k := by rw [hk]; exact div_nonneg (by linarith) (by positivity)
  have hk1 : k < 1 := by rw [hk, div_lt_one (by positivity)]; linarith
  have hg0 : 0 < g := by rw [hg]; exact sqrt_pos.mpr (by positivity)
  have hgab : g ^ 2 = a * b := by rw [hg, sq_sqrt (by positivity)]
  have hg2 : g ^ 2 = A ^ 2 * (1 - k ^ 2) := by rw [hgab, hA, hk]; field_simp; ring
  have ea : a = A * (1 + k) := by rw [hA, hk]; field_simp; ring
  have eb : b = A * (1 - k) := by rw [hA, hk]; field_simp; ring
  have ec : (a - b) / 2 = A * k := by rw [ea, eb]; ring
  rw [← hk, ← hA, ← hg, ec, ← hgab]
  have hd : ∀ φ, HasDerivAt (fun φ => W a b (up k φ) - (W A g φ + A * k * sin φ - 1 / 2 * g ^ 2 * J A g φ)) 0 φ := fun φ => by
    obtain ⟨hD0, hkc, e1, e2⟩ := landen_w hA0 hk0 hk1 hg2 φ
    refine (((W_deriv a b _).comp φ (up_deriv hk0 hk1 φ)).sub (((W_deriv A g φ).add ((hasDerivAt_sin φ).const_mul (A * k))).sub
      ((J_deriv hA0 hg0 φ).const_mul (1 / 2 * g ^ 2)))).congr_deriv ?_
    rw [← ea, ← eb] at e2
    have hD2 : √(1 - (k * sin φ) ^ 2) ^ 2 = 1 - (k * sin φ) ^ 2 := sq_sqrt (by
      obtain ⟨s1, s2⟩ := k_sin hk0 hk1 φ; nlinarith)
    have hsc := cos_sq_add_sin_sq φ
    rw [e1, e2, hg2]
    generalize √(1 - (k * sin φ) ^ 2) = D at *
    field_simp
    linear_combination (-A) * hD2 + A * k ^ 2 * hsc
  have h := is_const_of_deriv_eq_zero (fun x => (hd x).differentiableAt) (fun x => (hd x).deriv) φ 0
  have h0 : up k 0 = 0 := by simp [up]
  have z : ∀ a b, J a b 0 = 0 := fun a b => by rw [J, integral_same]
  have z' : ∀ a b, W a b 0 = 0 := fun a b => by rw [W, integral_same]
  simp only [h0, z, z', sin_zero] at h
  linarith

/-- `K` and `E` up to the scale -/
noncomputable def KK (a b : ℝ) : ℝ := J a b (π / 2)
noncomputable def EE (a b : ℝ) : ℝ := W a b (π / 2)

lemma up_pi (k : ℝ) : up k π = π / 2 := by simp [up]; ring

theorem first (hb : 0 < b) (hba : b ≤ a) : KK ((a + b) / 2) √(a * b) = KK a b := by
  have ha := hb.trans_le hba
  have := landen hb hba π
  rw [up_pi, J_pi (by positivity) (sqrt_pos.mpr (by positivity))] at this
  unfold KK; linarith

theorem second (hb : 0 < b) (hba : b ≤ a) : 2 * EE ((a + b) / 2) √(a * b) - EE a b = a * b * KK a b := by
  have ha := hb.trans_le hba
  have := landen_W hb hba π
  rw [up_pi, J_pi (by positivity) (sqrt_pos.mpr (by positivity)), W_pi, sin_pi] at this
  rw [← first hb hba]
  unfold EE KK; linarith

/-- The ends of the range of the integrand -/
lemma w_mem (hb : 0 < b) (hba : b ≤ a) (θ : ℝ) : b ≤ w a b θ ∧ w a b θ ≤ a := by
  have ha := hb.trans_le hba
  have h := cos_sq_add_sin_sq θ
  have h2 : b ^ 2 ≤ a ^ 2 := by gcongr
  constructor
  · exact le_sqrt_of_sq_le (by nlinarith [sq_nonneg (cos θ), sq_nonneg (sin θ)])
  · exact sqrt_le_iff.mpr ⟨ha.le, by nlinarith [sq_nonneg (cos θ), sq_nonneg (sin θ)]⟩

/-- `b²K ≤ E ≤ a²K` in this scale -/
theorem EE_mem (hb : 0 < b) (hba : b ≤ a) : b ^ 2 * KK a b ≤ EE a b ∧ EE a b ≤ a ^ 2 * KK a b := by
  have ha := hb.trans_le hba
  have hi := (J_cont ha hb).intervalIntegrable (μ := volume) 0 (π / 2)
  have hw := (w_cont a b).intervalIntegrable (μ := volume) 0 (π / 2)
  have hp : (0 : ℝ) ≤ π / 2 := by positivity
  unfold EE KK W J
  rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul]
  constructor
  · refine integral_mono_on hp (hi.const_mul _) hw fun θ _ => ?_
    have h0 := w_pos ha hb θ
    rw [mul_one_div, div_le_iff₀ h0]
    nlinarith [(w_mem hb hba θ).1]
  · refine integral_mono_on hp hw (hi.const_mul _) fun θ _ => ?_
    have h0 := w_pos ha hb θ
    rw [mul_one_div, le_div_iff₀ h0]
    nlinarith [(w_mem hb hba θ).2]

/-- `π/(2a) ≤ K ≤ π/(2b)` in this scale -/
theorem KK_mem (hb : 0 < b) (hba : b ≤ a) : π / (2 * a) ≤ KK a b ∧ KK a b ≤ π / (2 * b) := by
  obtain ⟨h1, h2⟩ := J_last hb hba (φ := π / 2) (by positivity)
  exact ⟨by rw [← div_div]; exact h1, by rw [← div_div]; exact h2⟩

end Step

/-! ### The loop -/

section Loop
variable {a b : ℕ → ℝ} (h0 : 0 < b 0) (h1 : b 0 ≤ a 0) (ha : ∀ j, a (j + 1) = (a j + b j) / 2) (hb : ∀ j, b (j + 1) = √(a j * b j))

include h0 h1 ha hb

lemma ordered (n : ℕ) : 0 < b n ∧ b n ≤ a n := by
  induction n with
  | zero => exact ⟨h0, h1⟩
  | succ n ih =>
    obtain ⟨p1, p2⟩ := ih
    have p0 : 0 < a n := p1.trans_le p2
    refine ⟨by rw [hb]; exact sqrt_pos.mpr (by positivity), ?_⟩
    rw [ha, hb]; exact (sqrt_le_left (by positivity)).mpr (by nlinarith [sq_nonneg (a n - b n)])

/-- `cₙ₊₁² = aₙ₊₁² − bₙ₊₁²` -/
lemma gap (n : ℕ) : a (n + 1) ^ 2 - b (n + 1) ^ 2 = ((a n - b n) / 2) ^ 2 := by
  obtain ⟨p1, p2⟩ := ordered h0 h1 ha hb n
  rw [ha, hb, sq_sqrt (mul_nonneg (p1.le.trans p2) p1.le)]; ring

lemma same (n : ℕ) : KK (a n) (b n) = KK (a 0) (b 0) := by
  induction n with
  | zero => rfl
  | succ n ih => obtain ⟨p1, p2⟩ := ordered h0 h1 ha hb n; rw [ha, hb, first p1 p2, ih]

/-- **The mean.** `M = π/(2K)`, and at every level `|M − aₙ₊₁| ≤ cₙ₊₁²/aₙ₊₁`, the `t` that the code adds to the radius of `aₙ₊₁`. -/
theorem mean_bound (n : ℕ) :
    |π / (2 * KK (a 0) (b 0)) - a (n + 1)| ≤ ((a n - b n) / 2) ^ 2 / a (n + 1) := by
  obtain ⟨p1, p2⟩ := ordered h0 h1 ha hb (n + 1)
  have p0 := p1.trans_le p2
  obtain ⟨k1, k2⟩ := KK_mem p1 p2
  rw [same h0 h1 ha hb] at k1 k2
  obtain ⟨K, hK⟩ : ∃ K, K = KK (a 0) (b 0) := ⟨_, rfl⟩
  rw [← hK] at k1 k2 ⊢
  have hK0 : 0 < K := lt_of_lt_of_le (by positivity) k1
  have m1 : π / (2 * K) ≤ a (n + 1) := by
    rw [div_le_iff₀ (by positivity)] at k1 ⊢; linarith
  have m2 : b (n + 1) ≤ π / (2 * K) := by
    rw [le_div_iff₀ (by positivity)] at k2 ⊢; linarith
  rw [← gap h0 h1 ha hb, abs_sub_comm, abs_of_nonneg (by linarith), le_div_iff₀ p0]
  nlinarith

/-- What is left of `E/K` after `n` steps: `E = (a₀² − ½(a₀² − b₀²) − Σ_{j<n} 2ʲ cⱼ₊₁²) K + (a remainder)`, the remainder being `2ⁿ` times that of
level `n`. -/
theorem unroll (n : ℕ) :
    EE (a 0) (b 0) - a 0 ^ 2 * KK (a 0) (b 0) + (a 0 ^ 2 - b 0 ^ 2) / 2 * KK (a 0) (b 0) +
        (∑ j ∈ Finset.range n, 2 ^ j * ((a j - b j) / 2) ^ 2) * KK (a 0) (b 0) =
      2 ^ n * (EE (a n) (b n) - a n ^ 2 * KK (a 0) (b 0) + (a n ^ 2 - b n ^ 2) / 2 * KK (a 0) (b 0)) := by
  induction n with
  | zero => simp
  | succ n ih =>
    obtain ⟨p1, p2⟩ := ordered h0 h1 ha hb n
    have s := second p1 p2
    rw [← ha, ← hb, same h0 h1 ha hb] at s
    have g := gap h0 h1 ha hb n
    rw [Finset.sum_range_succ, add_mul, ← add_assoc, ih, pow_succ]
    clear ih
    generalize KK (a 0) (b 0) = K at s ⊢
    have e : EE (a n) (b n) = 2 * EE (a (n + 1)) (b (n + 1)) - a n * b n * K := by linarith
    have e2 : a (n + 1) ^ 2 = ((a n + b n) / 2) ^ 2 := by rw [ha]
    rw [e, g, e2]; ring

/-- **The sum.** `E = K (1 − Σ)` to within `2ⁿ t² K`, for `Σ` summed up to level `n + 1` and `t = cₙ₊₁²/aₙ₊₁`: exactly what
the code adds to the radius of `Σ` when it stops there (its `2^(n−1)` counts levels from 1). Here `a₀ = 1`. -/
theorem sum_bound (ha0 : a 0 = 1) (n : ℕ) :
    let S := (1 - b 0 ^ 2) / 2 + ∑ j ∈ Finset.range (n + 1), 2 ^ j * ((a j - b j) / 2) ^ 2
    let t := ((a n - b n) / 2) ^ 2 / a (n + 1)
    |1 - EE (a 0) (b 0) / KK (a 0) (b 0) - S| ≤ 2 ^ n * t ^ 2 := by
  intro S t
  obtain ⟨p1, p2⟩ := ordered h0 h1 ha hb (n + 1)
  obtain ⟨q1, q2⟩ := ordered h0 h1 ha hb (n + 2)
  have p0 := p1.trans_le p2
  have q0 := q1.trans_le q2
  have u := unroll h0 h1 ha hb (n + 2)
  rw [Finset.sum_range_succ] at u
  obtain ⟨l1, l2⟩ := EE_mem q1 q2
  rw [same h0 h1 ha hb] at l1 l2
  have g1 := gap h0 h1 ha hb n
  have g2 := gap h0 h1 ha hb (n + 1)
  have hK0 : 0 < KK (a 0) (b 0) := lt_of_lt_of_le (by have := h0.trans_le h1; positivity) (KK_mem h0 h1).1
  obtain ⟨K, hK⟩ : ∃ K, K = KK (a 0) (b 0) := ⟨_, rfl⟩
  obtain ⟨E, hE⟩ : ∃ E, E = EE (a 0) (b 0) := ⟨_, rfl⟩
  rw [← hK] at u l1 l2 hK0; rw [← hE] at u; rw [← hK, ← hE]; clear hK hE
  -- the next gap from this one: cₙ₊₂ = cₙ₊₁²/(4aₙ₊₂) ≤ ½ t
  have half : a (n + 1) ≤ 2 * a (n + 2) := by rw [ha (n + 1)]; linarith
  have ct : (a (n + 1) - b (n + 1)) / 2 ≤ t / 2 := by
    have e : (a (n + 1) - b (n + 1)) * a (n + 1) ≤ ((a n - b n) / 2) ^ 2 := by rw [← g1]; nlinarith
    have : a (n + 1) - b (n + 1) ≤ t := (le_div_iff₀ p0).mpr e
    linarith
  have c0 : 0 ≤ (a (n + 1) - b (n + 1)) / 2 := by linarith
  have c2 : ((a (n + 1) - b (n + 1)) / 2) ^ 2 ≤ t ^ 2 / 4 := by nlinarith
  have hp : (0 : ℝ) < 2 ^ n := by positivity
  have hS : (1 - E / K - S) * K = K - E - S * K := by field_simp
  have r : (1 - E / K - S) * K = 2 ^ (n + 1) * ((a (n + 1) - b (n + 1)) / 2) ^ 2 * K -
      2 ^ (n + 2) * (EE (a (n + 2)) (b (n + 2)) - a (n + 2) ^ 2 * K + (a (n + 2) ^ 2 - b (n + 2) ^ 2) / 2 * K) := by
    rw [hS, ← u, ha0]; simp only [S]; ring
  have e1 : (2 : ℝ) ^ (n + 1) = 2 * 2 ^ n := by ring
  have e2 : (2 : ℝ) ^ (n + 2) = 4 * 2 ^ n := by ring
  rw [e1, e2] at r
  have b1 : 0 ≤ (1 - E / K - S) * K := by
    rw [r, g2]
    have : EE (a (n + 2)) (b (n + 2)) - a (n + 2) ^ 2 * K ≤ 0 := by linarith
    have := mul_nonneg hp.le (neg_nonneg.mpr this)
    linarith
  have b2 : (1 - E / K - S) * K ≤ 2 ^ n * t ^ 2 * K := by
    rw [r, g2]
    have h3 : -(((a (n + 1) - b (n + 1)) / 2) ^ 2 * K) ≤ EE (a (n + 2)) (b (n + 2)) - a (n + 2) ^ 2 * K := by
      rw [← g2]; linarith
    have h4 := mul_le_mul_of_nonneg_left h3 hp.le
    have h5 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right c2 hK0.le) hp.le
    linarith
  rw [abs_of_nonneg (nonneg_of_mul_nonneg_left b1 hK0)]
  exact le_of_mul_le_mul_right b2 hK0

end Loop

/-! ### In Legendre's form -/

section Legendre
variable {m : ℝ}

lemma w_one (hm : m ≤ 1) (θ : ℝ) : w 1 √(1 - m) θ = √(1 - m * sin θ ^ 2) := by
  rw [w, sq_sqrt (by linarith), one_pow, one_mul, cos_sq']; congr 1; ring

theorem KK_eq (hm : m ≤ 1) : KK 1 √(1 - m) = F (π / 2) m := by
  rw [KK, J, F, integral_of_le (by positivity), integral_Ioc_eq_integral_Ioo]
  exact setIntegral_congr_fun measurableSet_Ioo fun θ _ => by rw [w_one hm]

theorem EE_eq (hm : m ≤ 1) : EE 1 √(1 - m) = E (π / 2) m := by
  rw [EE, W, E, integral_of_le (by positivity), integral_Ioc_eq_integral_Ioo]
  exact setIntegral_congr_fun measurableSet_Ioo fun θ _ => by rw [w_one hm]

/-- **`agm`, `Ell::new`.** For `0 ≤ m < 1` and wherever the loop stops, `K = π/(2M)` with `M` in the ball about `aₙ₊₁`, and
`E = K(1 − Σ)` with `Σ` in the ball about the sum. -/
theorem certified (h0 : 0 ≤ m) (h1 : m < 1) {a b : ℕ → ℝ} (a0 : a 0 = 1) (b0 : b 0 = √(1 - m))
    (ha : ∀ j, a (j + 1) = (a j + b j) / 2) (hb : ∀ j, b (j + 1) = √(a j * b j)) (n : ℕ) :
    let t := ((a n - b n) / 2) ^ 2 / a (n + 1)
    ∃ M S : ℝ, |M - a (n + 1)| ≤ t ∧ |S - (m / 2 + ∑ j ∈ Finset.range (n + 1), 2 ^ j * ((a j - b j) / 2) ^ 2)| ≤ 2 ^ n * t ^ 2 ∧
      0 < M ∧ F (π / 2) m = π / (2 * M) ∧ E (π / 2) m = F (π / 2) m * (1 - S) := by
  intro t
  have p0 : 0 < b 0 := by rw [b0]; exact sqrt_pos.mpr (by linarith)
  have p1 : b 0 ≤ a 0 := by rw [b0, a0]; exact sqrt_le_one.mpr (by linarith)
  have hK := KK_mem p0 p1
  have hK0 : 0 < KK (a 0) (b 0) := lt_of_lt_of_le (by have := p0.trans_le p1; positivity) hK.1
  have s := sum_bound p0 p1 ha hb a0 n
  have c := mean_bound p0 p1 ha hb n
  have eK : KK (a 0) (b 0) = F (π / 2) m := by rw [a0, b0, KK_eq h1.le]
  have eE : EE (a 0) (b 0) = E (π / 2) m := by rw [a0, b0, EE_eq h1.le]
  have em : 1 - b 0 ^ 2 = m := by rw [b0, sq_sqrt (by linarith)]; ring
  rw [em] at s
  rw [eK] at hK0 s c
  rw [eE] at s
  refine ⟨π / (2 * F (π / 2) m), 1 - E (π / 2) m / F (π / 2) m, c, s, by positivity, ?_, ?_⟩
  · field_simp
  · field_simp; ring

/-- The nome's exponent is a ratio of means, `K′/K = M(1, √(1 − m))/M(1, √m)`: `M = π/(2K)` for each. -/
theorem ratio {K K' : ℝ} (h : 0 < K) (h' : 0 < K') : K' / K = π / (2 * K) / (π / (2 * K')) := by field_simp

end Legendre

end GRKitChecks.Mean
