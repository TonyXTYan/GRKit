/-
Copyright (c) 2026 Tony Yan.
-/
import GRKitChecks.Jacobi
import SRKitChecks.Kerr
import Mathlib.Analysis.ODE.ExistUnique
import Mathlib.Analysis.Calculus.ContDiff.RCLike

/-!
# Light rays in Kerr by closed forms (GRKit `grkit-render/kerr/{ray, disc}`)

In Mino time `(dr/dτ)² = R(r)`, a quartic with roots `r₁ … r₄`. With `Yᵢ = √(r − rᵢ)` put
`U = Y₁Y₂ + Y₃Y₄`, `V = Y₁Y₃ + Y₂Y₄`, `W = Y₁Y₄ + Y₂Y₃`. Then

    dU/dr = V W/(2 √R),    U² − V², U² − W² constant,

so `t = U(r)² − U(y)²` turns `∫_y^∞ dr/√R` into Carlson's `2 R_F(U², V², W²)`.
-/

namespace GRKitChecks.KerrRays

open Real MeasureTheory Set GRKitChecks.Carlson

/-! ### Mino time to infinity -/

/-- The substitution, for any `U` with `U' = P/(2S)` (`S = √R`, `P = V W`) -/
theorem mino_integral {U P S N : ℝ → ℝ} {y : ℝ} (hc : ContinuousOn U (Ici y)) (h0 : 0 ≤ U y)
    (hd : ∀ r, y < r → HasDerivAt U (P r / (2 * S r)) r) (hP : ∀ r, y < r → 0 < P r) (hS : ∀ r, y < r → 0 < S r)
    (hu : ∀ c, ∃ r, y ≤ r ∧ c ≤ U r) (hN : ∀ r, y < r → N (U r ^ 2 - U y ^ 2) = P r) :
    ∫ r in Ioi y, 1 / S r = ∫ t in Ioi 0, 1 / (√(t + U y ^ 2) * N t) := by
  have hmono : StrictMonoOn U (Ici y) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici y) hc fun r hr => ?_
    rw [interior_Ici] at hr
    rw [(hd r hr).deriv]; exact div_pos (hP r hr) (mul_pos two_pos (hS r hr))
  have hpos : ∀ r, y < r → 0 < U r := fun r hr => h0.trans_lt (hmono self_mem_Ici (mem_Ici.mpr hr.le) hr)
  have ho : Onto (fun r => U r ^ 2 - U y ^ 2) (fun r => U r * P r / S r) y 0 := by
    refine ⟨(hc.pow 2).sub continuousOn_const, by simp, fun r hr => ?_, fun r hr => ?_, fun c => ?_⟩
    · refine (((hd r hr).fun_pow 2).sub_const _).congr_deriv ?_
      have := (hS r hr).ne'; push_cast; field_simp
    · exact div_pos (mul_pos (hpos r hr) (hP r hr)) (hS r hr)
    · obtain ⟨r, h1, h2⟩ := hu (max 1 (c + U y ^ 2))
      refine ⟨r, h1, ?_⟩
      have h3 := (le_max_left _ _).trans h2; have h4 := (le_max_right _ _).trans h2
      show c ≤ U r ^ 2 - U y ^ 2
      nlinarith
  rw [ho.integral]
  refine setIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
  have h1 := hpos r hr; have h2 := hP r hr; have h3 := hS r hr
  simp only [hN r hr, sub_add_cancel, sqrt_sq h1.le]
  field_simp

/-- **`Radial::mino`, whatever the roots**: three functions with `U' = V W/(2√R)` and constant `U² − V²`, `U² − W²` -/
theorem mino_rf {U V W S : ℝ → ℝ} {y : ℝ} (hc : ContinuousOn U (Ici y)) (h0 : 0 ≤ U y)
    (hd : ∀ r, y < r → HasDerivAt U (V r * W r / (2 * S r)) r) (hV : ∀ r, y < r → 0 < V r) (hW : ∀ r, y < r → 0 < W r)
    (hS : ∀ r, y < r → 0 < S r) (hu : ∀ c, ∃ r, y ≤ r ∧ c ≤ U r)
    (hv : ∀ r, y < r → U r ^ 2 - U y ^ 2 = V r ^ 2 - V y ^ 2)
    (hw : ∀ r, y < r → U r ^ 2 - U y ^ 2 = W r ^ 2 - W y ^ 2) :
    ∫ r in Ioi y, 1 / S r = 2 * RF (U y ^ 2) (V y ^ 2) (W y ^ 2) := by
  rw [mino_integral (P := fun r => V r * W r) (N := fun t => √(t + V y ^ 2) * √(t + W y ^ 2)) hc h0 hd
    (fun r hr => mul_pos (hV r hr) (hW r hr)) hS hu fun r hr => ?_]
  · rw [RF]; simp only [mul_assoc]; ring
  · rw [show U r ^ 2 - U y ^ 2 + V y ^ 2 = V r ^ 2 by rw [hv r hr]; ring,
      show U r ^ 2 - U y ^ 2 + W y ^ 2 = W r ^ 2 by rw [hw r hr]; ring, sqrt_sq (hV r hr).le, sqrt_sq (hW r hr).le]

/-- **Four real roots** -/
theorem mino_four {r₁ r₂ r₃ r₄ y : ℝ} (h1 : r₁ ≤ y) (h2 : r₂ ≤ y) (h3 : r₃ ≤ y) (h4 : r₄ ≤ y) :
    let Y := fun ρ r => √(r - ρ)
    ∫ r in Ioi y, 1 / √((r - r₁) * (r - r₂) * (r - r₃) * (r - r₄)) =
      2 * RF ((Y r₁ y * Y r₂ y + Y r₃ y * Y r₄ y) ^ 2) ((Y r₁ y * Y r₃ y + Y r₂ y * Y r₄ y) ^ 2)
        ((Y r₁ y * Y r₄ y + Y r₂ y * Y r₃ y) ^ 2) := by
  intro Y
  have hp : ∀ {ρ r}, ρ ≤ y → y < r → 0 < Y ρ r := fun h h' => sqrt_pos.mpr (by linarith)
  have hq : ∀ {ρ r}, ρ ≤ y → y ≤ r → Y ρ r ^ 2 = r - ρ := fun h h' => sq_sqrt (by linarith)
  have hd : ∀ {ρ r}, ρ ≤ y → y < r → HasDerivAt (Y ρ) (1 / (2 * Y ρ r)) r := fun {ρ r} h h' =>
    ((hasDerivAt_id' r).sub_const ρ).sqrt (by linarith)
  have hS : ∀ r, y < r → √((r - r₁) * (r - r₂) * (r - r₃) * (r - r₄)) = Y r₁ r * Y r₂ r * Y r₃ r * Y r₄ r :=
    fun r hr => by
      rw [sqrt_mul (by have := h1; have := h2; have := h3; exact mul_nonneg (mul_nonneg (by linarith) (by linarith)) (by linarith)),
        sqrt_mul (mul_nonneg (by linarith) (by linarith)), sqrt_mul (by linarith)]
  have hc : ∀ ρ, Continuous (Y ρ) := fun ρ => by unfold Y; fun_prop
  rw [← mino_rf (U := fun r => Y r₁ r * Y r₂ r + Y r₃ r * Y r₄ r) (V := fun r => Y r₁ r * Y r₃ r + Y r₂ r * Y r₄ r)
    (W := fun r => Y r₁ r * Y r₄ r + Y r₂ r * Y r₃ r) (S := fun r => Y r₁ r * Y r₂ r * Y r₃ r * Y r₄ r) (y := y)]
  · exact setIntegral_congr_fun measurableSet_Ioi fun r hr => by simp only [hS r hr]
  · have := hc r₁; have := hc r₂; have := hc r₃; have := hc r₄
    fun_prop
  · positivity
  · intro r hr
    have a1 := hp h1 hr; have a2 := hp h2 hr; have a3 := hp h3 hr; have a4 := hp h4 hr
    refine (((hd h1 hr).mul (hd h2 hr)).add ((hd h3 hr).mul (hd h4 hr))).congr_deriv ?_
    generalize Y r₁ r = A at *; generalize Y r₂ r = B at *; generalize Y r₃ r = C at *; generalize Y r₄ r = D at *
    field_simp; ring
  · intro r hr; have a1 := hp h1 hr; have a2 := hp h2 hr; have a3 := hp h3 hr; have a4 := hp h4 hr; positivity
  · intro r hr; have a1 := hp h1 hr; have a2 := hp h2 hr; have a3 := hp h3 hr; have a4 := hp h4 hr; positivity
  · intro r hr; have a1 := hp h1 hr; have a2 := hp h2 hr; have a3 := hp h3 hr; have a4 := hp h4 hr; positivity
  · intro c
    obtain ⟨M, hM⟩ : ∃ M, M = max 1 c := ⟨_, rfl⟩
    have m1 : 1 ≤ M := by rw [hM]; exact le_max_left _ _
    have m2 : c ≤ M := by rw [hM]; exact le_max_right _ _
    refine ⟨y + M ^ 2, by have := sq_nonneg M; linarith, ?_⟩
    have e : ∀ {ρ}, ρ ≤ y → M ≤ Y ρ (y + M ^ 2) := fun h => le_sqrt_of_sq_le (by linarith)
    have := e h1; have := e h2
    have : 0 ≤ Y r₃ (y + M ^ 2) * Y r₄ (y + M ^ 2) := by positivity
    show c ≤ _
    nlinarith
  · intro r hr
    have a1 := hq h1 hr.le; have a2 := hq h2 hr.le; have a3 := hq h3 hr.le; have a4 := hq h4 hr.le
    have b1 := hq h1 le_rfl; have b2 := hq h2 le_rfl; have b3 := hq h3 le_rfl; have b4 := hq h4 le_rfl
    simp only [add_sq, mul_pow, a1, a2, a3, a4, b1, b2, b3, b4]; ring
  · intro r hr
    have a1 := hq h1 hr.le; have a2 := hq h2 hr.le; have a3 := hq h3 hr.le; have a4 := hq h4 hr.le
    have b1 := hq h1 le_rfl; have b2 := hq h2 le_rfl; have b3 := hq h3 le_rfl; have b4 := hq h4 le_rfl
    simp only [add_sq, mul_pow, a1, a2, a3, a4, b1, b2, b3, b4]; ring

/-- The square root of `r − (p + i q)`: `u + i v` with `u > 0`, `u² − v² = r − p`, `2 u v = −q`; along `r`,
`u' = u/(2|z|²)`, `v' = −v/(2|z|²)`, `|z|² = u² + v²`. -/
structure CRoot (p q : ℝ) (y : ℝ) (u v : ℝ → ℝ) : Prop where
  pos : ∀ r, y ≤ r → 0 < u r
  re : ∀ r, y ≤ r → u r ^ 2 - v r ^ 2 = r - p
  im : ∀ r, y ≤ r → 2 * u r * v r = -q
  du : ∀ r, y < r → HasDerivAt u (u r / (2 * (u r ^ 2 + v r ^ 2))) r
  dv : ∀ r, y < r → HasDerivAt v (-(v r) / (2 * (u r ^ 2 + v r ^ 2))) r
  cont : ContinuousOn u (Ici y) ∧ ContinuousOn v (Ici y)

/-- which exist for `q ≠ 0` -/
theorem croot_exists (p : ℝ) {q : ℝ} (hq : q ≠ 0) (y : ℝ) : ∃ u v, CRoot p q y u v := by
  have hm : ∀ r, 0 < (r - p) ^ 2 + q ^ 2 := fun r => by positivity
  have habs : ∀ r, |r - p| < √((r - p) ^ 2 + q ^ 2) := fun r => by
    rw [← sqrt_sq_eq_abs]; exact sqrt_lt_sqrt (sq_nonneg _) (by have := sq_pos_of_ne_zero hq; linarith)
  have hpos : ∀ r, 0 < (√((r - p) ^ 2 + q ^ 2) + (r - p)) / 2 := fun r => by
    have := (abs_lt.mp (habs r)).1; linarith
  let u := fun r => √((√((r - p) ^ 2 + q ^ 2) + (r - p)) / 2)
  let v := fun r => -q / (2 * u r)
  have u0 : ∀ r, 0 < u r := fun r => sqrt_pos.mpr (hpos r)
  have u2 : ∀ r, u r ^ 2 = (√((r - p) ^ 2 + q ^ 2) + (r - p)) / 2 := fun r => sq_sqrt (hpos r).le
  have hre : ∀ r, u r ^ 2 - v r ^ 2 = r - p := fun r => by
    have h1 := u2 r; have h2 := sq_sqrt (hm r).le; have h3 := u0 r
    have h4 : 4 * u r ^ 4 - 4 * (r - p) * u r ^ 2 = q ^ 2 := by
      rw [show u r ^ 4 = (u r ^ 2) ^ 2 by ring, h1]; linear_combination h2
    simp only [v]; field_simp; linear_combination h4
  have him : ∀ r, 2 * u r * v r = -q := fun r => by have := (u0 r).ne'; simp only [v]; field_simp
  have hsum : ∀ r, u r ^ 2 + v r ^ 2 = √((r - p) ^ 2 + q ^ 2) := fun r => by
    linarith [hre r, u2 r]
  have hdu : ∀ r, HasDerivAt u (u r / (2 * (u r ^ 2 + v r ^ 2))) r := fun r => by
    have h1 := (((((hasDerivAt_id' r).sub_const p).fun_pow 2).add_const (q ^ 2)).sqrt (hm r).ne').add
      ((hasDerivAt_id' r).sub_const p)
    refine ((h1.div_const 2).sqrt (hpos r).ne').congr_deriv ?_
    have h3 := sqrt_pos.mpr (hm r); have h4 := u0 r
    rw [hsum]
    change _ / (2 * u r) = _
    have h5 := u2 r
    generalize √((r - p) ^ 2 + q ^ 2) = m at *
    push_cast; field_simp
    linear_combination (-2) * h5
  have hdv : ∀ r, HasDerivAt v (-(v r) / (2 * (u r ^ 2 + v r ^ 2))) r := fun r => by
    have h4 := (u0 r).ne'
    refine ((hasDerivAt_const r (-q)).div ((hdu r).const_mul 2) (by positivity)).congr_deriv ?_
    have h6 : u r ^ 2 + v r ^ 2 ≠ 0 := by rw [hsum]; exact (sqrt_pos.mpr (hm r)).ne'
    rw [← him r]
    generalize v r = V at *; generalize u r = U at *
    field_simp; ring
  exact ⟨u, v, fun r _ => u0 r, fun r _ => hre r, fun r _ => him r, fun r _ => hdu r, fun r _ => hdv r,
    (continuous_iff_continuousAt.mpr fun r => (hdu r).continuousAt).continuousOn,
    (continuous_iff_continuousAt.mpr fun r => (hdv r).continuousAt).continuousOn⟩

section Pairs
variable {p q p' q' y : ℝ} {u v u' v' : ℝ → ℝ} (h : CRoot p q y u v)
include h

lemma CRoot.sq {r : ℝ} (hr : y ≤ r) : (u r ^ 2 + v r ^ 2) ^ 2 = (r - p) ^ 2 + q ^ 2 := by
  have h1 := h.re r hr; have h2 := h.im r hr
  rw [← h1, show q = -(2 * u r * v r) by linarith]; ring

lemma CRoot.sum_pos {r : ℝ} (hr : y ≤ r) : 0 < u r ^ 2 + v r ^ 2 := by have := h.pos r hr; positivity

/-- `|z|² ≥ r − p`, unbounded -/
lemma CRoot.sum_ge {r : ℝ} (hr : y ≤ r) : r - p ≤ u r ^ 2 + v r ^ 2 := by
  rw [← h.re r hr]; nlinarith [sq_nonneg (v r)]

/-- **Two conjugate pairs**: `Y₁ = u + iv`, `Y₃ = u' + iv'`; `U = |Y₁|² + |Y₃|²`, `V = 2 Re(Y₁Y₃)`,
`W = 2 Re(Y₁ Ȳ₃)`. The code squares `V` and `W`, so their signs at `y` do not matter; between them `V W > 0` needs
`|v v'| < u u'`, that is `(r − p)` large enough, which `hpos` states. -/
theorem mino_none (h' : CRoot p' q' y u' v') (hpos : ∀ r, y < r → |v r * v' r| < u r * u' r) :
    ∫ r in Ioi y, 1 / √(((r - p) ^ 2 + q ^ 2) * ((r - p') ^ 2 + q' ^ 2)) =
      2 * RF ((u y ^ 2 + v y ^ 2 + (u' y ^ 2 + v' y ^ 2)) ^ 2) ((2 * (u y * u' y - v y * v' y)) ^ 2)
        ((2 * (u y * u' y + v y * v' y)) ^ 2) := by
  rw [← mino_rf (U := fun r => u r ^ 2 + v r ^ 2 + (u' r ^ 2 + v' r ^ 2)) (V := fun r => 2 * (u r * u' r - v r * v' r))
    (W := fun r => 2 * (u r * u' r + v r * v' r)) (S := fun r => (u r ^ 2 + v r ^ 2) * (u' r ^ 2 + v' r ^ 2)) (y := y)]
  · refine setIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
    have hr' : y ≤ r := le_of_lt hr
    rw [← h.sq hr', ← h'.sq hr', ← mul_pow, sqrt_sq (mul_nonneg (h.sum_pos hr').le (h'.sum_pos hr').le)]
  · obtain ⟨a, b⟩ := h.cont; obtain ⟨c, d⟩ := h'.cont
    exact ((a.pow 2).add (b.pow 2)).add ((c.pow 2).add (d.pow 2))
  · positivity
  · intro r hr
    have s1 := (h.sum_pos hr.le).ne'; have s2 := (h'.sum_pos hr.le).ne'
    refine ((((h.du r hr).fun_pow 2).add ((h.dv r hr).fun_pow 2)).add
      (((h'.du r hr).fun_pow 2).add ((h'.dv r hr).fun_pow 2))).congr_deriv ?_
    generalize u r = a at *; generalize v r = b at *; generalize u' r = c at *; generalize v' r = d at *
    push_cast; field_simp; ring
  · intro r hr; have := abs_lt.mp (hpos r hr); linarith [this.2]
  · intro r hr; have := abs_lt.mp (hpos r hr); linarith [this.1]
  · intro r hr; exact mul_pos (h.sum_pos hr.le) (h'.sum_pos hr.le)
  · intro c
    refine ⟨max y (c + p), le_max_left _ _, ?_⟩
    have h1 := h.sum_ge (le_max_left y (c + p)); have h2 := h'.sum_pos (le_max_left y (c + p))
    have := le_max_right y (c + p)
    show c ≤ _
    linarith
  · intro r hr
    have a1 := h.re r hr.le; have a2 := h.im r hr.le; have a3 := h'.re r hr.le; have a4 := h'.im r hr.le
    have b1 := h.re y le_rfl; have b2 := h.im y le_rfl; have b3 := h'.re y le_rfl; have b4 := h'.im y le_rfl
    have k : ∀ a b c d : ℝ, (a ^ 2 + b ^ 2 + (c ^ 2 + d ^ 2)) ^ 2 - (2 * (a * c - b * d)) ^ 2 =
        ((a ^ 2 - b ^ 2) - (c ^ 2 - d ^ 2)) ^ 2 + (2 * a * b + 2 * c * d) ^ 2 := fun a b c d => by ring
    have k1 := k (u r) (v r) (u' r) (v' r); have k2 := k (u y) (v y) (u' y) (v' y)
    rw [a1, a2, a3, a4] at k1; rw [b1, b2, b3, b4] at k2
    linear_combination k1 - k2
  · intro r hr
    have a1 := h.re r hr.le; have a2 := h.im r hr.le; have a3 := h'.re r hr.le; have a4 := h'.im r hr.le
    have b1 := h.re y le_rfl; have b2 := h.im y le_rfl; have b3 := h'.re y le_rfl; have b4 := h'.im y le_rfl
    have k : ∀ a b c d : ℝ, (a ^ 2 + b ^ 2 + (c ^ 2 + d ^ 2)) ^ 2 - (2 * (a * c + b * d)) ^ 2 =
        ((a ^ 2 - b ^ 2) - (c ^ 2 - d ^ 2)) ^ 2 + (2 * a * b - 2 * c * d) ^ 2 := fun a b c d => by ring
    have k1 := k (u r) (v r) (u' r) (v' r); have k2 := k (u y) (v y) (u' y) (v' y)
    rw [a1, a2, a3, a4] at k1; rw [b1, b2, b3, b4] at k2
    linear_combination k1 - k2

/-- `u²`, `v²` by `|z|²` -/
lemma CRoot.u_sq {r : ℝ} (hr : y ≤ r) : u r ^ 2 = (√((r - p) ^ 2 + q ^ 2) + (r - p)) / 2 ∧
    v r ^ 2 = (√((r - p) ^ 2 + q ^ 2) - (r - p)) / 2 := by
  have h1 := h.sq hr; have h2 := h.re r hr
  rw [← h1, sqrt_sq (h.sum_pos hr).le, ← h2]; constructor <;> ring

/-- **and that condition always holds in Kerr**: the roots add up to zero, `p' = −p`, and the linear coefficient
`2p(q² − q'²) = 2(η + (λ − a)²)` is never negative (`linear_nonneg`), so with `p ≥ 0` named first `q'² ≤ q²`. -/
theorem none_pos (h' : CRoot (-p) q' y u' v') (hq : q ≠ 0) (hp : 0 ≤ p) (hqq : q' ^ 2 ≤ q ^ 2) (hy : 0 ≤ y) :
    ∀ r, y < r → |v r * v' r| < u r * u' r := fun r hr => by
  have hr0 : 0 < r := hy.trans_lt hr
  have hq2 := sq_pos_of_ne_zero hq
  obtain ⟨a1, a2⟩ := h.u_sq hr.le; obtain ⟨b1, b2⟩ := h'.u_sq hr.le
  refine abs_lt_of_sq_lt_sq ?_ (mul_pos (h.pos r hr.le) (h'.pos r hr.le)).le
  rw [mul_pow, mul_pow, a1, a2, b1, b2]
  have hm := sq_sqrt (show 0 ≤ (r - p) ^ 2 + q ^ 2 by positivity)
  have hm' := sq_sqrt (show 0 ≤ (r - -p) ^ 2 + q' ^ 2 by positivity)
  have m0 : 0 < √((r - p) ^ 2 + q ^ 2) := sqrt_pos.mpr (by positivity)
  have m0' : 0 ≤ √((r - -p) ^ 2 + q' ^ 2) := sqrt_nonneg _
  generalize √((r - p) ^ 2 + q ^ 2) = m at *
  generalize √((r - -p) ^ 2 + q' ^ 2) = m' at *
  suffices H : m' * (p - r) < m * (p + r) by nlinarith
  rcases le_or_gt p r with h1 | h1
  · nlinarith [mul_nonneg m0' (sub_nonneg.mpr h1), mul_pos m0 (show 0 < p + r by linarith)]
  · refine lt_of_pow_lt_pow_left₀ 2 (by nlinarith) ?_
    rw [mul_pow, mul_pow, hm, hm']
    have k1 : (p - r) ^ 2 < (p + r) ^ 2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_right hqq (sq_nonneg (p - r)), mul_lt_mul_of_pos_left k1 hq2]

/-! One pair -/

/-- `R_F` with two conjugate arguments, `R_F(x, A + iB, A − iB)`: `√(t + A + iB) √(t + A − iB) = |t + A + iB|` -/
noncomputable def RFc (x A B : ℝ) : ℝ := 1 / 2 * ∫ t in Ioi 0, 1 / (√(t + x) * √((t + A) ^ 2 + B ^ 2))

omit h in
lemma RFc_real (x : ℝ) {A : ℝ} (hA : 0 ≤ A) : RFc x A 0 = RF x A A := by
  rw [RFc, RF]; congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  have : 0 ≤ t + A := add_nonneg (le_of_lt ht) hA
  rw [mul_assoc, mul_self_sqrt this, zero_pow two_ne_zero, add_zero, sqrt_sq this]

/-- **Two real roots and a conjugate pair**: `V = Y₁z + Y₂z̄`, `W = V̄`, and `V² = A + iB`. Here `U' > 0` always. -/
theorem mino_two {r₁ r₂ : ℝ} (h1 : r₁ ≤ y) (h2 : r₂ ≤ y) :
    let Y := fun ρ r => √(r - ρ)
    ∫ r in Ioi y, 1 / √((r - r₁) * (r - r₂) * ((r - p) ^ 2 + q ^ 2)) =
      2 * RFc ((Y r₁ y * Y r₂ y + (u y ^ 2 + v y ^ 2)) ^ 2)
        ((u y * (Y r₁ y + Y r₂ y)) ^ 2 - (v y * (Y r₁ y - Y r₂ y)) ^ 2)
        (2 * (u y * (Y r₁ y + Y r₂ y)) * (v y * (Y r₁ y - Y r₂ y))) := by
  intro Y
  rw [RFc]
  have hp : ∀ {ρ r}, ρ ≤ y → y < r → 0 < Y ρ r := fun h h' => sqrt_pos.mpr (by linarith)
  have hq : ∀ {ρ r}, ρ ≤ y → y ≤ r → Y ρ r ^ 2 = r - ρ := fun h h' => sq_sqrt (by linarith)
  have hd : ∀ {ρ r}, ρ ≤ y → y < r → HasDerivAt (Y ρ) (1 / (2 * Y ρ r)) r := fun {ρ r} h h' =>
    ((hasDerivAt_id' r).sub_const ρ).sqrt (by linarith)
  have hc : ∀ ρ, Continuous (Y ρ) := fun ρ => by unfold Y; fun_prop
  have hS : ∀ r, y < r → √((r - r₁) * (r - r₂) * ((r - p) ^ 2 + q ^ 2)) = Y r₁ r * Y r₂ r * (u r ^ 2 + v r ^ 2) :=
    fun r hr => by
      rw [sqrt_mul (mul_nonneg (by linarith) (by linarith)), sqrt_mul (by linarith), ← h.sq hr.le,
        sqrt_sq (h.sum_pos hr.le).le]
  have hP : ∀ r, y < r → 0 < (u r * (Y r₁ r + Y r₂ r)) ^ 2 + (v r * (Y r₁ r - Y r₂ r)) ^ 2 := fun r hr => by
    have a1 := hp h1 hr; have a2 := hp h2 hr; have := h.pos r hr.le; positivity
  rw [← mul_assoc, show (2 : ℝ) * (1 / 2) = 1 by norm_num, one_mul]
  rw [← mino_integral (U := fun r => Y r₁ r * Y r₂ r + (u r ^ 2 + v r ^ 2))
    (P := fun r => (u r * (Y r₁ r + Y r₂ r)) ^ 2 + (v r * (Y r₁ r - Y r₂ r)) ^ 2)
    (S := fun r => Y r₁ r * Y r₂ r * (u r ^ 2 + v r ^ 2)) (y := y)
    (N := fun t => √((t + ((u y * (Y r₁ y + Y r₂ y)) ^ 2 - (v y * (Y r₁ y - Y r₂ y)) ^ 2)) ^ 2 +
      (2 * (u y * (Y r₁ y + Y r₂ y)) * (v y * (Y r₁ y - Y r₂ y))) ^ 2))]
  · exact setIntegral_congr_fun measurableSet_Ioi fun r hr => by simp only [hS r hr]
  · obtain ⟨a, b⟩ := h.cont
    exact (((hc r₁).mul (hc r₂)).continuousOn).add ((a.pow 2).add (b.pow 2))
  · have := h.sum_pos (le_refl y); positivity
  · intro r hr
    have a1 := hp h1 hr; have a2 := hp h2 hr; have s1 := (h.sum_pos hr.le).ne'
    refine (((hd h1 hr).mul (hd h2 hr)).add (((h.du r hr).fun_pow 2).add ((h.dv r hr).fun_pow 2))).congr_deriv ?_
    generalize Y r₁ r = A at *; generalize Y r₂ r = B at *
    generalize u r = a at *; generalize v r = b at *
    push_cast; field_simp; ring
  · exact hP
  · intro r hr
    have a1 := hp h1 hr; have a2 := hp h2 hr; exact mul_pos (mul_pos a1 a2) (h.sum_pos hr.le)
  · intro c
    refine ⟨max y (c + p), le_max_left _ _, ?_⟩
    have h1 := h.sum_ge (le_max_left y (c + p))
    have := le_max_right y (c + p)
    have h3 : 0 ≤ Y r₁ (max y (c + p)) * Y r₂ (max y (c + p)) := by positivity
    show c ≤ _
    linarith
  · intro r hr
    have a1 := h.re r hr.le; have a2 := h.im r hr.le; have a3 := hq h1 hr.le; have a4 := hq h2 hr.le
    have b1 := h.re y le_rfl; have b2 := h.im y le_rfl; have b3 := hq h1 le_rfl; have b4 := hq h2 le_rfl
    have k : ∀ a b c d : ℝ, (c * d + (a ^ 2 + b ^ 2)) ^ 2 - ((a * (c + d)) ^ 2 - (b * (c - d)) ^ 2) =
        c ^ 2 * d ^ 2 + (a ^ 2 - b ^ 2) ^ 2 + (2 * a * b) ^ 2 - (a ^ 2 - b ^ 2) * (c ^ 2 + d ^ 2) :=
      fun a b c d => by ring
    have k1 := k (u r) (v r) (Y r₁ r) (Y r₂ r); have k2 := k (u y) (v y) (Y r₁ y) (Y r₂ y)
    rw [a1, a2, a3, a4] at k1; rw [b1, b2, b3, b4] at k2
    have l : ∀ a b c d : ℝ, 2 * (a * (c + d)) * (b * (c - d)) = 2 * a * b * (c ^ 2 - d ^ 2) := fun a b c d => by ring
    have l1 := l (u r) (v r) (Y r₁ r) (Y r₂ r); have l2 := l (u y) (v y) (Y r₁ y) (Y r₂ y)
    rw [a2, a3, a4] at l1; rw [b2, b3, b4] at l2
    have e1 : 2 * (u y * (Y r₁ y + Y r₂ y)) * (v y * (Y r₁ y - Y r₂ y)) =
        2 * (u r * (Y r₁ r + Y r₂ r)) * (v r * (Y r₁ r - Y r₂ r)) := by rw [l1, l2]; ring
    have e2 : (Y r₁ r * Y r₂ r + (u r ^ 2 + v r ^ 2)) ^ 2 - (Y r₁ y * Y r₂ y + (u y ^ 2 + v y ^ 2)) ^ 2 +
        ((u y * (Y r₁ y + Y r₂ y)) ^ 2 - (v y * (Y r₁ y - Y r₂ y)) ^ 2) =
        (u r * (Y r₁ r + Y r₂ r)) ^ 2 - (v r * (Y r₁ r - Y r₂ r)) ^ 2 := by linear_combination k1 - k2
    simp only [e1, e2]
    rw [← sqrt_sq (hP r hr).le]; congr 1; ring

end Pairs

/-- **`rf_c`'s step** keeps the arguments conjugate and is the same duplication,
`λ = X(C + C̄) + |C|²`, `X = √x`, `C = u + iv = √(A + iB)`: `R_Fc(x, A, B) = R_Fc((x + λ)/4, (A + λ)/4, B/4)`. -/
theorem rfc_duplication {x A B : ℝ} (hx : 0 ≤ x) {u v : ℝ → ℝ} (h : CRoot (-A) (-B) 0 u v) :
    let L := 2 * √x * u 0 + (u 0 ^ 2 + v 0 ^ 2)
    RFc x A B = RFc ((x + L) / 4) ((A + L) / 4) (B / 4) := by
  intro L
  have hX : ∀ {t}, 0 < t → 0 < √(t + x) := fun ht => sqrt_pos.mpr (by linarith)
  have hX2 : ∀ {t}, 0 ≤ t → √(t + x) ^ 2 = t + x := fun ht => sq_sqrt (by linarith)
  have ho : Onto (fun t => (t + (2 * √(t + x) * u t + (u t ^ 2 + v t ^ 2)) - L) / 4)
      (fun t => ((√(t + x) + u t) ^ 2 + v t ^ 2) * u t / (4 * √(t + x) * (u t ^ 2 + v t ^ 2))) 0 0 := by
    refine ⟨?_, by simp [L], fun t ht => ?_, fun t ht => ?_, fun c => ?_⟩
    · obtain ⟨a, b⟩ := h.cont
      have : ContinuousOn (fun t => √(t + x)) (Ici 0) := by fun_prop
      exact (((continuousOn_id.add (((continuousOn_const.mul this).mul a).add ((a.pow 2).add (b.pow 2)))).sub
        continuousOn_const).div_const 4)
    · have a1 := hX ht; have s1 := (h.sum_pos (le_of_lt ht)).ne'
      refine (((((hasDerivAt_id' t).add ((((hasDerivAt_root (x := x) (t := t) (by linarith)).const_mul 2).mul
        (h.du t ht)).add (((h.du t ht).fun_pow 2).add ((h.dv t ht).fun_pow 2))))).sub_const L).div_const 4).congr_deriv ?_
      generalize √(t + x) = X at *; generalize u t = a at *; generalize v t = b at *
      push_cast; field_simp; ring
    · have a1 := hX ht; have a2 := h.pos t (le_of_lt ht); positivity
    · refine ⟨max 0 (4 * c + L), le_max_left _ _, ?_⟩
      have h1 := le_max_right 0 (4 * c + L)
      have h2 := h.pos _ (le_max_left 0 (4 * c + L))
      have : 0 ≤ 2 * √(max 0 (4 * c + L) + x) * u (max 0 (4 * c + L)) := by positivity
      have := sq_nonneg (u (max 0 (4 * c + L))); have := sq_nonneg (v (max 0 (4 * c + L)))
      show c ≤ _ / 4
      linarith
  rw [RFc, RFc, ho.integral fun t => 1 / (√(t + (x + L) / 4) * √((t + (A + L) / 4) ^ 2 + (B / 4) ^ 2))]; congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  have ht0 : (0 : ℝ) ≤ t := le_of_lt ht
  have a1 := hX ht; have a2 := h.pos t ht0; have a3 := h.sum_pos ht0
  have b1 := hX2 ht0; have b2 := h.re t ht0; have b3 := h.im t ht0
  have hN : 0 < (√(t + x) + u t) ^ 2 + v t ^ 2 := by positivity
  have e0 : √((t + A) ^ 2 + B ^ 2) = u t ^ 2 + v t ^ 2 := by
    rw [← sqrt_sq a3.le, h.sq ht0]; congr 1; ring
  have e1 : (t + (2 * √(t + x) * u t + (u t ^ 2 + v t ^ 2)) - L) / 4 + (x + L) / 4 =
      ((√(t + x) + u t) ^ 2 + v t ^ 2) / 2 ^ 2 := by linear_combination (-1 / 4) * b1
  have e2 : (t + (2 * √(t + x) * u t + (u t ^ 2 + v t ^ 2)) - L) / 4 + (A + L) / 4 = u t * (√(t + x) + u t) / 2 := by
    linear_combination (-1 / 4) * b2
  have e3 : B / 4 = u t * v t / 2 := by linarith
  have e4 : (u t * (√(t + x) + u t) / 2) ^ 2 + (u t * v t / 2) ^ 2 =
      (u t / 2) ^ 2 * ((√(t + x) + u t) ^ 2 + v t ^ 2) := by ring
  simp only [e0, e1, e2]
  rw [e3, e4, sqrt_div hN.le, sqrt_sq two_pos.le, sqrt_mul (sq_nonneg _), sqrt_sq (by positivity)]
  have hm := sq_sqrt hN.le
  have hm0 := sqrt_pos.mpr hN
  generalize √((√(t + x) + u t) ^ 2 + v t ^ 2) = M at *
  rw [← hm]
  field_simp
  norm_num

/-! ### The ray from the camera: constants of the motion and the potentials -/

section Launch
variable {M a r s c α ω ϖ : ℝ}

/-- **`Station::new`: the ZAMO frame**, `g_tt = −α² + ω²ϖ²`, `g_tφ = −ωϖ²`, `g_φφ = ϖ²`, with `α² = ΣΔ/A`, `ω = 2Mar/A`,
`ϖ² = A s²/Σ` -/
theorem station (hsc : s ^ 2 + c ^ 2 = 1) (hS : SRKitChecks.Kerr.Sig a r c ≠ 0) (hA : SRKitChecks.Kerr.bigA M a 0 r s ≠ 0)
    (hα : α ^ 2 = SRKitChecks.Kerr.Sig a r c * SRKitChecks.Kerr.Del M a 0 r / SRKitChecks.Kerr.bigA M a 0 r s) (hω : ω = 2 * M * a * r / SRKitChecks.Kerr.bigA M a 0 r s)
    (hϖ : ϖ ^ 2 = SRKitChecks.Kerr.bigA M a 0 r s / SRKitChecks.Kerr.Sig a r c * s ^ 2) :
    SRKitChecks.Kerr.gtt M a 0 r c = -α ^ 2 + ω ^ 2 * ϖ ^ 2 ∧ SRKitChecks.Kerr.gtp M a 0 r s c = -(ω * ϖ ^ 2) ∧ SRKitChecks.Kerr.gpp M a 0 r s c = ϖ ^ 2 := by
  have hc : c ^ 2 = 1 - s ^ 2 := by linarith
  have e1 : SRKitChecks.Kerr.Sig a r c = r * r + a * a * (1 - s ^ 2) := by rw [SRKitChecks.Kerr.Sig, ← hc]; ring
  have e2 : SRKitChecks.Kerr.wf M 0 r = 2 * M * r := by rw [SRKitChecks.Kerr.wf]; ring
  have eA : SRKitChecks.Kerr.bigA M a 0 r s = (r * r + a * a) * SRKitChecks.Kerr.Sig a r c + 2 * M * r * a * a * s ^ 2 := by
    rw [e1, SRKitChecks.Kerr.bigA, SRKitChecks.Kerr.Del]; ring
  refine ⟨?_, ?_, ?_⟩
  · rw [hα, hϖ, hω, SRKitChecks.Kerr.gtt, e2]
    generalize hG : SRKitChecks.Kerr.bigA M a 0 r s = G at *
    generalize hT : SRKitChecks.Kerr.Sig a r c = T at *
    field_simp
    rw [eA, SRKitChecks.Kerr.Del]
    have : T = r * r + a * a * (1 - s ^ 2) := e1
    rw [this]; ring
  · rw [hϖ, hω, SRKitChecks.Kerr.gtp, e2]; field_simp
  · rw [hϖ, SRKitChecks.Kerr.gpp, e2, eA]; field_simp

/-- **`trace`: energy and angular momentum of the photon.** It travels along `−d` with unit local energy, so
`k = (1/α)(∂_t + ω ∂_φ) − d_φ/ϖ ∂_φ + …`; then `E = −k_t = α − ωϖ d_φ`, `L = k_φ = −ϖ d_φ`. -/
theorem launch_constants {gtt gtp gpp d : ℝ} (hα : α ≠ 0) (hϖ : ϖ ≠ 0) (h1 : gtt = -α ^ 2 + ω ^ 2 * ϖ ^ 2)
    (h2 : gtp = -(ω * ϖ ^ 2)) (h3 : gpp = ϖ ^ 2) :
    -(gtt * (1 / α) + gtp * (ω / α - d / ϖ)) = α - ω * ϖ * d ∧ gtp * (1 / α) + gpp * (ω / α - d / ϖ) = -(ϖ * d) := by
  rw [h1, h2, h3]; constructor <;> field_simp <;> ring

/-- `R(r)` as the code's quartic, per `E²`: `(r² + a² − aλ)² − Δ(η + (λ − a)²)` -/
theorem quartic (a l e r : ℝ) :
    ((r * r + (a * a - e - l * l)) * r + 2 * (e + (l - a) * (l - a))) * r + -a * a * e =
      (r ^ 2 + a ^ 2 - a * l) ^ 2 - SRKitChecks.Kerr.Del 1 a 0 r * (e + (l - a) ^ 2) := by
  rw [SRKitChecks.Kerr.Del]; ring

/-- **The linear coefficient is never negative**: `η + (λ − a)² = q_θ² + (λ/s − a s)²` where
`η = q_θ² + c²(λ²/s² − a²)`. -/
theorem linear_nonneg {l e q : ℝ} (hs : s ≠ 0) (hsc : s ^ 2 + c ^ 2 = 1) (he : e = q * q + c * c * (l * l / (s * s) - a * a)) :
    e + (l - a) ^ 2 = q ^ 2 + (l / s - a * s) ^ 2 := by
  have hc : c * c = 1 - s ^ 2 := by linear_combination hsc
  rw [he, hc]; field_simp; ring

/-- The polar potential in `u = cos θ`, `(du/dτ)² = η − (η + λ² − a²)u² − a²u⁴ = a²(u₊ − u²)(u² − u₋)` -/
theorem polar_potential {l e up um u : ℝ} (h1 : a ^ 2 * (up + um) = -(e + l ^ 2 - a ^ 2)) (h2 : a ^ 2 * (up * um) = -e) :
    (1 - u ^ 2) * (e + a ^ 2 * u ^ 2) - l ^ 2 * u ^ 2 = a ^ 2 * (up - u ^ 2) * (u ^ 2 - um) := by
  linear_combination (-u ^ 2) * h1 + h2

/-- its roots without cancellation: `a²u₋ = x₋`, `a²u₊ = −a²η/x₋`, `x₋ = −½(Σ + √(Σ² + 4a²η))` -/
theorem polar_roots {S D e x : ℝ} (hD : D ^ 2 = S ^ 2 + 4 * a ^ 2 * e) (hx : x = -(1 / 2) * (S + D)) (h0 : x ≠ 0) :
    x + -a ^ 2 * e / x = -S ∧ x * (-a ^ 2 * e / x) = -a ^ 2 * e := by
  have : x ^ 2 + S * x - a ^ 2 * e = 0 := by rw [hx]; linear_combination (1 / 4) * hD
  constructor
  · field_simp; linear_combination this
  · field_simp

/-- `1 − u₊ = 2λ²η/((t + D)(−x₋))`, `t = η − λ² + a²`: no cancellation near the pole -/
theorem polar_complement {l e D x : ℝ} (hD : D ^ 2 = (e + l ^ 2 - a ^ 2) ^ 2 + 4 * a ^ 2 * e)
    (hx : x = -(1 / 2) * (e + l ^ 2 - a ^ 2 + D)) (h0 : x ≠ 0) (h1 : e - l ^ 2 + a ^ 2 + D ≠ 0) :
    1 - -e / x = 2 * l * l * e / ((e - l ^ 2 + a ^ 2 + D) * -x) ∧ 1 - -e / x = (D - (e - l ^ 2 + a ^ 2)) / (2 * -x) := by
  have k : 1 - -e / x = (D - (e - l ^ 2 + a ^ 2)) / (2 * -x) := by field_simp; rw [hx]; ring
  refine ⟨?_, k⟩
  rw [k]; field_simp; linear_combination -hD

/-- **`∫ (f − f(r_c))/√R`**: the remainder's integrand, with `r − r_c` divided out -/
theorem remainder_factor {l rc k2 dc : ℝ} (hk : k2 = 2 * rc - a * l) (hdc : dc = SRKitChecks.Kerr.Del 1 a 0 rc) (h1 : dc ≠ 0)
    (h2 : SRKitChecks.Kerr.Del 1 a 0 r ≠ 0) :
    a * (2 * r - a * l) / SRKitChecks.Kerr.Del 1 a 0 r - a * k2 / dc =
      (r - rc) * (a * (2 * dc - k2 * (r + rc - 2)) / (SRKitChecks.Kerr.Del 1 a 0 r * dc)) := by
  field_simp; rw [hk, hdc, SRKitChecks.Kerr.Del, SRKitChecks.Kerr.Del]; ring

/-- `dφ/dτ = a(2r − aλ)/Δ + λ/sin²θ`, from Carter's form -/
theorem phi_rate {l : ℝ} (hs : s ≠ 0) (h2 : SRKitChecks.Kerr.Del 1 a 0 r ≠ 0) :
    a * (r ^ 2 + a ^ 2 - a * l) / SRKitChecks.Kerr.Del 1 a 0 r - a + l / s ^ 2 = a * (2 * r - a * l) / SRKitChecks.Kerr.Del 1 a 0 r + l / s ^ 2 := by
  have : SRKitChecks.Kerr.Del 1 a 0 r = r * r - 2 * 1 * r + (a * a + 0 * 0) := rfl
  field_simp; rw [this]; ring

end Launch

/-! ### Quarter periods, crossings and the polar part of `φ` -/

section Quarter
open Jacobi
variable {m : ℝ} {s c d : ℝ → ℝ}

/-- Jacobi's functions are fixed by their values at one point. -/
theorem jacobi_unique {s' c' d' : ℝ → ℝ} (h : SnCnDn m s c d) (h' : SnCnDn m s' c' d') {u₀ : ℝ} (e1 : s u₀ = s' u₀)
    (e2 : c u₀ = c' u₀) (e3 : d u₀ = d' u₀) : s = s' ∧ c = c' ∧ d = d' := by
  have bs : ∀ {s c d : ℝ → ℝ}, SnCnDn m s c d → ∀ u, (s u, c u, d u) ∈ Metric.closedBall (0 : ℝ × ℝ × ℝ) (1 + |m|) := by
    intro s c d h u
    have a1 := h.sc u; have a2 := h.sd u
    have b0 := abs_nonneg m
    have b1 : |s u| ≤ 1 := abs_le_one_iff_mul_self_le_one.mpr (by nlinarith [sq_nonneg (c u)])
    have b2 : |c u| ≤ 1 := abs_le_one_iff_mul_self_le_one.mpr (by nlinarith [sq_nonneg (s u)])
    have b3 : |d u| ≤ 1 + |m| := by
      refine abs_le_of_sq_le_sq ?_ (by positivity)
      have : -(m * s u ^ 2) ≤ |m| := by
        have h1 := neg_abs_le m
        nlinarith [sq_nonneg (s u), sq_nonneg (c u)]
      nlinarith
    rw [mem_closedBall_zero_iff, Prod.norm_def, Prod.norm_def, norm_eq_abs, norm_eq_abs, norm_eq_abs]
    exact max_le (by linarith) (max_le (by linarith) b3)
  let f : ℝ × ℝ × ℝ → ℝ × ℝ × ℝ := fun x => (x.2.1 * x.2.2, -(x.1 * x.2.2), -(m * x.1 * x.2.1))
  have hf : ContDiff ℝ 1 f := by fun_prop
  obtain ⟨K, hK⟩ := hf.contDiffOn.exists_lipschitzOnWith one_ne_zero (convex_closedBall (0 : ℝ × ℝ × ℝ) (1 + |m|))
    (isCompact_closedBall _ _)
  have key : (fun u => (s u, c u, d u)) = fun u => (s' u, c' u, d' u) :=
    ODE_solution_unique_univ (v := fun _ => f) (s := fun _ => Metric.closedBall 0 (1 + |m|)) (K := K) (t₀ := u₀)
      (fun _ => hK) (fun u => ⟨(h.ds u).prodMk ((h.dc u).prodMk (h.dd u)), bs h u⟩)
      (fun u => ⟨(h'.ds u).prodMk ((h'.dc u).prodMk (h'.dd u)), bs h' u⟩) (by rw [e1, e2, e3])
  have k := fun u => congrFun key u
  simp only [Prod.mk.injEq] at k
  exact ⟨funext fun u => (k u).1, funext fun u => (k u).2.1, funext fun u => (k u).2.2⟩

/-- **A quarter period on**: `sn(u + K) = cn/dn`, `cn(u + K) = −√(1 − m) sn/dn`, `dn(u + K) = √(1 − m)/dn` -/
theorem quarter {k q : ℝ} (h : SnCnDn m s c d) (h0 : s 0 = 0) (hc : c 0 = 1) (hd0 : d 0 = 1) (hd : ∀ u, d u ≠ 0) (hq : q ^ 2 = 1 - m)
    (k1 : s k = 1) (k2 : d k = q) (u : ℝ) : s (u + k) = c u / d u ∧ c (u + k) = -(q * s u / d u) ∧ d (u + k) = q / d u := by
  have k3 : c k = 0 := by have := h.sc k; rw [k1] at this; nlinarith [sq_nonneg (c k)]
  have hs : SnCnDn m (fun u => s (u + k)) (fun u => c (u + k)) (fun u => d (u + k)) :=
    ⟨fun u => (h.ds (u + k)).comp_add_const u k, fun u => (h.dc (u + k)).comp_add_const u k,
      fun u => (h.dd (u + k)).comp_add_const u k, fun u => h.sc _, fun u => h.sd _⟩
  have hc2 : ∀ u, c u ^ 2 = 1 - s u ^ 2 := fun u => by linarith [h.sc u]
  have ht : SnCnDn m (fun u => c u / d u) (fun u => -(q * s u / d u)) (fun u => q / d u) := by
    refine ⟨fun u => ?_, fun u => ?_, fun u => ?_, fun u => ?_, fun u => ?_⟩
    · refine ((h.dc u).div (h.dd u) (hd u)).congr_deriv ?_
      have := hd u; field_simp; rw [h.sd u, hc2, hq]; ring
    · refine ((((h.ds u).const_mul q).div (h.dd u) (hd u)).neg).congr_deriv ?_
      have := hd u; field_simp; rw [h.sd u]; ring
    · refine ((hasDerivAt_const u q).div (h.dd u) (hd u)).congr_deriv ?_
      have := hd u; field_simp; ring
    · have := hd u; field_simp; rw [h.sd u, hc2, hq]; ring
    · have := hd u; field_simp; rw [h.sd u, hc2, hq]; ring
  obtain ⟨a, b, e⟩ := jacobi_unique hs ht (u₀ := 0) (by simp [k1, hc, hd0]) (by simp [k3, h0]) (by simp [k2, hd0])
  exact ⟨congrFun a u, congrFun b u, congrFun e u⟩

/-- **`crossing`**: `cos θ = √u₊ cn ψ` vanishes at `ψ = K(2j + 1)`, and the ray comes back to the same height a half
period later with the other sign: `cn(ψ + 2K) = −cn ψ`. -/
theorem crossing {k q : ℝ} (h : SnCnDn m s c d) (h0 : s 0 = 0) (hc : c 0 = 1) (hd0 : d 0 = 1) (hd : ∀ u, d u ≠ 0)
    (hq : q ^ 2 = 1 - m) (hq0 : q ≠ 0) (k1 : s k = 1) (k2 : d k = q) :
    (∀ u, s (u + 2 * k) = -s u) ∧ (∀ u, c (u + 2 * k) = -c u) ∧ ∀ j : ℤ, c (k * (2 * j + 1)) = 0 := by
  have Q := quarter h h0 hc hd0 hd hq k1 k2
  have H : ∀ u, c (u + 2 * k) = -c u := fun u => by
    have e := (Q (u + k)).2.1
    rw [(Q u).1, (Q u).2.2, show u + k + k = u + 2 * k by ring] at e
    rw [e]; have := hd u; field_simp
  refine ⟨fun u => ?_, H, fun j => ?_⟩
  · have e := (Q (u + k)).1
    rw [(Q u).2.1, (Q u).2.2, show u + k + k = u + 2 * k by ring] at e
    rw [e]; have := hd u; field_simp
  have k3 : c k = 0 := by have := h.sc k; rw [k1] at this; nlinarith [sq_nonneg (c k)]
  induction j using Int.induction_on with
  | zero => simpa using k3
  | succ i ih => rw [show k * (2 * ((i + 1 : ℤ) : ℝ) + 1) = k * (2 * ((i : ℤ) : ℝ) + 1) + 2 * k by push_cast; ring, H, ih, neg_zero]
  | pred i ih =>
    have e := H (k * (2 * ((-i - 1 : ℤ) : ℝ) + 1))
    rw [show k * (2 * ((-i - 1 : ℤ) : ℝ) + 1) + 2 * k = k * (2 * ((-i : ℤ) : ℝ) + 1) by push_cast; ring, ih] at e
    linarith

/-- **`λ∫dτ/sin²θ`**: with `χ = ψ − K` and `n = m + u₊(1 − m)`,
`1/(1 − u₊cn²ψ) = m/n + (u₊(1 − m)/n)/(1 − n sn²χ)`, both terms positive. -/
theorem phi_polar {k q up n : ℝ} (h : SnCnDn m s c d) (h0 : s 0 = 0) (hc : c 0 = 1) (hd0 : d 0 = 1) (hd : ∀ u, d u ≠ 0)
    (hq : q ^ 2 = 1 - m) (k1 : s k = 1) (k2 : d k = q) (hn : n = m + up * (1 - m)) (hn0 : n ≠ 0) (χ : ℝ)
    (h1 : 1 - n * s χ ^ 2 ≠ 0) :
    1 / (1 - up * c (χ + k) ^ 2) = m / n + up * (1 - m) / n * (1 / (1 - n * s χ ^ 2)) := by
  rw [(quarter h h0 hc hd0 hd hq k1 k2 χ).2.1]
  have hD := hd χ
  have e : 1 - up * (-(q * s χ / d χ)) ^ 2 = (1 - n * s χ ^ 2) / d χ ^ 2 := by
    field_simp; rw [h.sd χ, hq, hn]; ring
  rw [e, one_div_div, h.sd χ, div_eq_iff h1, add_mul, mul_assoc, one_div_mul_cancel h1]
  field_simp; linear_combination hn

end Quarter

/-! ### Bound orbits: `dt/dλ` and `dφ/dλ` in partial fractions (GRKit `grkit-prec/kerr_cf.rs`) -/

section Bound
variable {a E L r rp rm R : ℝ}

/-- `dt/dλ = (r² + a²)P/Δ − a(aE(1 − z²) − L)` and `dφ/dλ = aP/Δ − aE + L/(1 − z²)`, `P = E(r² + a²) − aL`, with
`r± = 1 ± R`, `A± = ±2r± P(r±)/(r₊ − r₋)`, `B± = ±a P(r±)/(r₊ − r₋)` -/
theorem partial_fractions (hR : R ^ 2 = 1 - a ^ 2) (hR0 : R ≠ 0) (h1 : r - (1 + R) ≠ 0) (h2 : r - (1 - R) ≠ 0) (z : ℝ) :
    let P := fun r => E * (r ^ 2 + a ^ 2) - a * L
    let D := (1 + R) - (1 - R)
    (r ^ 2 + a ^ 2) * P r / SRKitChecks.Kerr.Del 1 a 0 r - a * (a * E * (1 - z ^ 2) - L) =
        E * r ^ 2 + 2 * E * r + 4 * E + 2 * (1 + R) * P (1 + R) / D / (r - (1 + R)) +
          -(2 * (1 - R) * P (1 - R) / D) / (r - (1 - R)) + a ^ 2 * E * z ^ 2 ∧
      a * P r / SRKitChecks.Kerr.Del 1 a 0 r - a * E = a * P (1 + R) / D / (r - (1 + R)) + -(a * P (1 - R) / D) / (r - (1 - R)) := by
  intro P D
  have hD : D = 2 * R := by simp only [D]; ring
  have hΔ : SRKitChecks.Kerr.Del 1 a 0 r = (r - (1 + R)) * (r - (1 - R)) := by rw [SRKitChecks.Kerr.Del]; linear_combination hR
  have ha : a ^ 2 = 1 - R ^ 2 := by linarith
  rw [hΔ, hD]
  generalize hx : r - (1 + R) = x at *
  generalize hy : r - (1 - R) = y at *
  have ey : y = x + 2 * R := by rw [← hx, ← hy]; ring
  have er : r = x + 1 + R := by rw [← hx]; ring
  have ea : ∀ e : ℝ, e * a ^ 2 = e * (1 - R ^ 2) := fun e => by rw [ha]
  simp only [P]
  constructor
  · field_simp
    rw [ey, er]
    have a3 : a ^ 3 = a * (1 - R ^ 2) := by rw [← ha]; ring
    have a4 : a ^ 4 = (1 - R ^ 2) ^ 2 := by rw [← ha]; ring
    ring_nf
    simp only [a3, a4, ha]
    ring
  · field_simp
    rw [ey, er]
    ring_nf

/-- The vertical turning points `u± = z±²`, roots of `βu² − (Q + L² + β)u + Q`, as formed without cancellation:
`u₋ = 2Q/(C + √(C² − 4Qβ))`, `u₊ = C/β − u₋`. -/
theorem polar_turning {β C Q D um up : ℝ} (hβ : β ≠ 0) (hD : D ^ 2 = C ^ 2 - 4 * Q * β) (h0 : C + D ≠ 0)
    (h1 : um = 2 * Q / (C + D)) (h2 : up = C / β - um) :
    β * um ^ 2 - C * um + Q = 0 ∧ β * up ^ 2 - C * up + Q = 0 ∧ um + up = C / β ∧ um * up = Q / β := by
  have k1 : β * um ^ 2 - C * um + Q = 0 := by rw [h1]; field_simp; linear_combination Q * hD
  have e : β * up = C - β * um := by rw [h2]; field_simp
  have k2' : um * up * β = Q := by linear_combination um * e - k1
  have k2 : um * up = Q / β := by rw [eq_div_iff hβ, k2']
  refine ⟨k1, ?_, by rw [h2]; ring, k2⟩
  linear_combination up * e - k2'

/-- **`brackets`**: with `r = r₃ + (r₂ − r₃)/(1 − n sn²)` along the orbit, the combination the code forms from `u`,
`E(u)`, `Π(n; u)`, `Π(n₊; u)`, `Π(n₋; u)` and `sn cn dn/(1 − n sn²)` has derivative
`E(r² + 2r + 4) + A₊/(r − r₊) + A₋/(r − r₋)`; the same with `B±` for `φ`. -/
theorem brackets {m n np nm r₂ r₃ hp hm Ap Am u : ℝ} {s c d Eu Pn Pp Pm : ℝ → ℝ} (h : Jacobi.SnCnDn m s c d)
    (hn1 : n - 1 ≠ 0) (hmn : m - n ≠ 0) (hn0 : n ≠ 0) (hE : HasDerivAt Eu (d u ^ 2) u)
    (hP : HasDerivAt Pn (1 / (1 - n * s u ^ 2)) u) (hPp : HasDerivAt Pp (1 / (1 - np * s u ^ 2)) u)
    (hPm : HasDerivAt Pm (1 / (1 - nm * s u ^ 2)) u) (hne : 1 - n * s u ^ 2 ≠ 0) (h1 : 1 - np * s u ^ 2 ≠ 0)
    (h2 : 1 - nm * s u ^ 2 ≠ 0) (p2 : r₂ - hp ≠ 0) (p3 : r₃ - hp ≠ 0) (m2 : r₂ - hm ≠ 0) (m3 : r₃ - hm ≠ 0)
    (enp : np = (r₃ - hp) * n / (r₂ - hp)) (enm : nm = (r₃ - hm) * n / (r₂ - hm)) :
    let I1 := fun u => r₃ * u + (r₂ - r₃) * Pn u
    let V := fun u => (n * Eu u + (m - n) * u + (2 * n * m + 2 * n - n ^ 2 - 3 * m) * Pn u -
      n ^ 2 * (s u * c u * d u / (1 - n * s u ^ 2))) / (2 * (m - n) * (n - 1))
    let I2 := fun u => r₃ * r₃ * u + 2 * (r₃ * (r₂ - r₃) * Pn u) + (r₂ - r₃) * (r₂ - r₃) * V u
    let j := fun (q z : ℝ) (P : ℝ → ℝ) u => (n / q * u + (1 - n / q) * P u) / (r₂ - z)
    let r := r₃ + (r₂ - r₃) / (1 - n * s u ^ 2)
    HasDerivAt (fun u => E * (I2 u + 2 * I1 u + 4 * u) + Ap * j np hp Pp u + Am * j nm hm Pm u)
      (E * (r ^ 2 + 2 * r + 4) + Ap * (1 / (r - hp)) + Am * (1 / (r - hm))) u := by
  intro I1 V I2 j r
  have hV : HasDerivAt V (1 / (1 - n * s u ^ 2) ^ 2) u := Jacobi.double_pole h hn1 hmn u hE hP hne
  have hj : ∀ {q z : ℝ} {P : ℝ → ℝ}, HasDerivAt P (1 / (1 - q * s u ^ 2)) u → 1 - q * s u ^ 2 ≠ 0 → r₂ - z ≠ 0 →
      r₃ - z ≠ 0 → q = (r₃ - z) * n / (r₂ - z) → HasDerivAt (j q z P) (1 / (r - z)) u := fun hP hq a b e => by
    rw [Jacobi.simple_pole a b hn0 e hne hq]
    exact ((((hasDerivAt_id' u).const_mul _).add (hP.const_mul _)).div_const _).congr_deriv (by ring)
  have h1' : HasDerivAt I1 r u :=
    (((hasDerivAt_id' u).const_mul r₃).add (hP.const_mul (r₂ - r₃))).congr_deriv (by simp only [r]; ring)
  have h2' : HasDerivAt I2 (r ^ 2) u :=
    ((((hasDerivAt_id' u).const_mul (r₃ * r₃)).add ((hP.const_mul (r₃ * (r₂ - r₃))).const_mul 2)).add
      (hV.const_mul ((r₂ - r₃) * (r₂ - r₃)))).congr_deriv (by simp only [r]; field_simp; ring)
  exact (((((h2'.add (h1'.const_mul 2)).add ((hasDerivAt_id' u).const_mul 4)).const_mul E).add
    ((hj hPp h1 p2 p3 enp).const_mul Ap)).add ((hj hPm h2 m2 m3 enm).const_mul Am)).congr_deriv (by ring)

/-- The vertical part: `a²E z²` integrates to `c_z(u − E(u))`, since `m sn² = 1 − dn²`. -/
theorem polar_time {m : ℝ} {s c d Eu : ℝ → ℝ} (h : Jacobi.SnCnDn m s c d) (u : ℝ) (hE : HasDerivAt Eu (d u ^ 2) u) :
    HasDerivAt (fun u => u - Eu u) (m * s u ^ 2) u :=
  ((hasDerivAt_id' u).sub hE).congr_deriv (by rw [h.sd u]; ring)

end Bound

end GRKitChecks.KerrRays
