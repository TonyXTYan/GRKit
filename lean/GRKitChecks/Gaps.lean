/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# Pieces the other files leave out

`bl_to_ks` and `lz` (`grkit-metric/kerr_schild.rs`), the fixed-point conversions (`grkit-prec/cells.rs`), the legs of
`normal_tetrad`, and SRKit's patch as GRKit writes it (`sweep_from_turning_by_quadrature`, `patch_series`).
-/

namespace GRKitChecks.Gaps

open Real Finset

/-! ### Kerr–Schild and Boyer–Lindquist -/

section KerrSchild
variable (a w r s c S C : ℝ)

/-- The three Cartesian parts of `J v` for `v = (T, R, Θ, Φ)`; `s, c` are `sin θ, cos θ`, `S, C` are `sin φ, cos φ`, and
`w = 2Mr − Q²`, `Δ = r² + a² − w` -/
noncomputable def jx (R Θ Φ : ℝ) : ℝ :=
  (s * C) * R + (c * (r * C - a * S)) * Θ + (s * (-r * S - a * C)) * (Φ + a / (r ^ 2 + a ^ 2 - w) * R)
@[inherit_doc jx] noncomputable def jy (R Θ Φ : ℝ) : ℝ :=
  (s * S) * R + (c * (r * S + a * C)) * Θ + (s * (r * C - a * S)) * (Φ + a / (r ^ 2 + a ^ 2 - w) * R)
@[inherit_doc jx] noncomputable def jz (R Θ : ℝ) : ℝ := c * R - r * s * Θ

variable {a w r s c S C}

/-- **`bl_to_ks`'s Jacobian carries one metric to the other**: the Kerr–Schild form `η + f l⊗l` of `J v` is the
Boyer–Lindquist form of `v`, for every vector `v`, off the horizons and the ring. -/
theorem bl_to_ks_metric (h1 : s ^ 2 + c ^ 2 = 1) (h2 : S ^ 2 + C ^ 2 = 1) (hr : r ≠ 0) (hD : r ^ 2 + a ^ 2 - w ≠ 0)
    (T R Θ Φ : ℝ) :
    let x := s * (r * C - a * S)
    let y := s * (r * S + a * C)
    let z := r * c
    let D := r ^ 2 + a ^ 2 - w
    let Sg := r ^ 2 + a ^ 2 * c ^ 2
    let vt := T + w / D * R
    let X := jx a w r s c S C R Θ Φ
    let Y := jy a w r s c S C R Θ Φ
    let Z := jz r s c R Θ
    let l := vt + (r * x + a * y) / (r ^ 2 + a ^ 2) * X + (r * y - a * x) / (r ^ 2 + a ^ 2) * Y + z / r * Z
    X ^ 2 + Y ^ 2 + Z ^ 2 - vt ^ 2 + r ^ 2 * w / (r ^ 4 + a ^ 2 * z ^ 2) * l ^ 2 =
      -(D / Sg) * (T - a * s ^ 2 * Φ) ^ 2 + s ^ 2 / Sg * ((r ^ 2 + a ^ 2) * Φ - a * T) ^ 2 + Sg / D * R ^ 2 + Sg * Θ ^ 2 := by
  intro x y z D Sg vt X Y Z l
  have hra : r ^ 2 + a ^ 2 ≠ 0 := by positivity
  have hS : Sg ≠ 0 := by simp only [Sg]; positivity
  have hD' : D ≠ 0 := hD
  set ψ := Φ + a / D * R with hψ
  -- the Cartesian length, in `r, θ, φ`
  have e1 : X ^ 2 + Y ^ 2 + Z ^ 2 = R ^ 2 + Sg * Θ ^ 2 + (r ^ 2 + a ^ 2) * s ^ 2 * ψ ^ 2 - 2 * a * s ^ 2 * R * ψ := by
    have hX : X = (s * C) * R + (c * (r * C - a * S)) * Θ + (s * (-r * S - a * C)) * ψ := rfl
    have hY : Y = (s * S) * R + (c * (r * S + a * C)) * Θ + (s * (r * C - a * S)) * ψ := rfl
    have hZ : Z = c * R - r * s * Θ := rfl
    have : X ^ 2 + Y ^ 2 = (S ^ 2 + C ^ 2) * ((s * R + c * r * Θ - s * a * ψ) ^ 2 + (c * a * Θ + s * r * ψ) ^ 2) := by
      rw [hX, hY]; ring
    rw [this, h2, one_mul, hZ]; simp only [Sg]
    linear_combination (R ^ 2 + r ^ 2 * Θ ^ 2) * h1
  -- the null direction
  have e2 : l = vt + R - a * s ^ 2 * ψ := by
    have hX : X = (s * C) * R + (c * (r * C - a * S)) * Θ + (s * (-r * S - a * C)) * ψ := rfl
    have hY : Y = (s * S) * R + (c * (r * S + a * C)) * Θ + (s * (r * C - a * S)) * ψ := rfl
    have q1 : (r * x + a * y) / (r ^ 2 + a ^ 2) = s * C := by simp only [x, y]; field_simp; ring
    have q2 : (r * y - a * x) / (r ^ 2 + a ^ 2) = s * S := by simp only [x, y]; field_simp; ring
    have q3 : z / r = c := by simp only [z]; field_simp
    simp only [l]; rw [q1, q2, q3, hX, hY]
    have hZ : Z = c * R - r * s * Θ := rfl
    rw [hZ]
    linear_combination R * h1 + s * (s * R + c * r * Θ - s * a * ψ) * h2
  have e3 : r ^ 2 * w / (r ^ 4 + a ^ 2 * z ^ 2) = w / Sg := by
    have : r ^ 4 + a ^ 2 * z ^ 2 = r ^ 2 * Sg := by simp only [z, Sg]; ring
    rw [this]; field_simp
  rw [e1, e2, e3]
  have hc : c ^ 2 = 1 - s ^ 2 := by linarith
  have hw : w = r ^ 2 + a ^ 2 - D := by simp only [D]; ring
  have hSg : Sg = r ^ 2 + a ^ 2 - a ^ 2 * s ^ 2 := by simp only [Sg]; rw [hc]; ring
  simp only [vt, hψ]
  clear_value D Sg
  rw [hSg] at hS ⊢
  rw [hw]
  generalize s ^ 2 = q at *
  field_simp
  ring

/-- **`lz`**: the `φ` component of the covector pulled back to Boyer–Lindquist is `x p_y − y p_x`. -/
theorem lz_eq (px py : ℝ) :
    px * jx a w r s c S C 0 0 1 + py * jy a w r s c S C 0 0 1 =
      s * (r * C - a * S) * py - s * (r * S + a * C) * px := by unfold jx jy; ring

end KerrSchild

/-! ### Fixed point: whole multiples of `2⁻¹²⁸` -/

/-- `from_i128_pow2`: the bits of `m 2^k` moved to units of `2^-F` (`F = 128` in the kit); the right shift rounds down -/
def fromPow2 (F m k : ℤ) : ℤ := if 0 ≤ F + k then m * 2 ^ (F + k).toNat else m / 2 ^ (-(F + k)).toNat

/-- **`from_i128_pow2` (and so `from_f64`) cuts toward `−∞` by less than one unit, and not at all when `m 2^k` is a
multiple of `2^-F`.** -/
theorem fromPow2_spec (F m k : ℤ) :
    (fromPow2 F m k : ℝ) * 2 ^ (-F) ≤ m * 2 ^ k ∧ (m : ℝ) * 2 ^ k < (fromPow2 F m k + 1) * 2 ^ (-F) ∧
      ((∃ n : ℤ, (m : ℝ) * 2 ^ k = n * 2 ^ (-F)) → (fromPow2 F m k : ℝ) * 2 ^ (-F) = m * 2 ^ k) := by
  have hu : (0 : ℝ) < 2 ^ (-F) := by positivity
  have hb : (fromPow2 F m k : ℝ) * 2 ^ (-F) ≤ m * 2 ^ k ∧ (m : ℝ) * 2 ^ k < (fromPow2 F m k + 1) * 2 ^ (-F) := by
    unfold fromPow2; split_ifs with h
    · have : ((m * 2 ^ (F + k).toNat : ℤ) : ℝ) * 2 ^ (-F) = m * 2 ^ k := by
        push_cast
        rw [mul_assoc, ← zpow_natCast, Int.toNat_of_nonneg h, ← zpow_add₀ two_ne_zero]; congr 2; ring
      rw [add_mul, this]; constructor <;> linarith
    · have hd : (0 : ℤ) < 2 ^ (-(F + k)).toNat := by positivity
      have e : (m : ℝ) * 2 ^ k = (m : ℝ) / ((2 ^ (-(F + k)).toNat : ℤ) : ℝ) * 2 ^ (-F) := by
        push_cast
        rw [div_mul_eq_mul_div, eq_div_iff (by positivity), mul_assoc, ← zpow_natCast, Int.toNat_of_nonneg (by omega),
          ← zpow_add₀ two_ne_zero]; congr 2; ring
      have h1 := Int.ediv_mul_le m hd.ne'
      have h2 := Int.lt_ediv_add_one_mul_self m hd
      have hd' : (0 : ℝ) < ((2 ^ (-(F + k)).toNat : ℤ) : ℝ) := by exact_mod_cast hd
      rw [e]
      generalize (2 : ℤ) ^ (-(F + k)).toNat = D at *
      constructor
      · refine mul_le_mul_of_nonneg_right ?_ hu.le
        rw [le_div_iff₀ hd']; exact_mod_cast h1
      · refine mul_lt_mul_of_pos_right ?_ hu
        rw [div_lt_iff₀ hd']; exact_mod_cast h2
  refine ⟨hb.1, hb.2, ?_⟩
  rintro ⟨n, hn⟩
  rw [hn] at hb ⊢
  have h1 : (fromPow2 F m k : ℝ) ≤ n := le_of_mul_le_mul_right hb.1 hu
  have h2 : (n : ℝ) < fromPow2 F m k + 1 := lt_of_mul_lt_mul_right hb.2 hu.le
  have h1' : fromPow2 F m k ≤ n := by exact_mod_cast h1
  have h2' : n < fromPow2 F m k + 1 := by exact_mod_cast h2
  have : fromPow2 F m k = n := by omega
  rw [this]

/-- **Rounding once** (`Fixed::to_f64`, `mid_f64`): keep the top bits of `A = t 2^s + r` and set the last one if anything
was dropped. Against every even number `2B` of the units kept, so against every halfway point and every float at
least two bits coarser, the shortened number compares as `A` does: the one rounding that follows is `A`'s. -/
theorem sticky (t s r B : ℕ) (hr : r < 2 ^ s) :
    let t' := if r ≠ 0 then t ||| 1 else t
    (t' < 2 * B ↔ t * 2 ^ s + r < 2 * B * 2 ^ s) ∧ (2 * B < t' ↔ 2 * B * 2 ^ s < t * 2 ^ s + r) := by
  intro t'
  have hs : 0 < 2 ^ s := by positivity
  have k1 : ∀ n, t * 2 ^ s + r < n * 2 ^ s ↔ t < n := fun n => by
    constructor
    · intro h; exact lt_of_mul_lt_mul_right (by omega : t * 2 ^ s < n * 2 ^ s) hs.le
    · intro h; have := Nat.mul_le_mul_right (2 ^ s) h; rw [Nat.succ_mul] at this; omega
  have k2 : ∀ n, n * 2 ^ s < t * 2 ^ s + r ↔ n < t ∨ n = t ∧ r ≠ 0 := fun n => by
    constructor
    · intro h
      rcases lt_trichotomy n t with h1 | h1 | h1
      · exact Or.inl h1
      · subst h1; exact Or.inr ⟨rfl, by omega⟩
      · have := (k1 n).2 h1; omega
    · rintro (h | ⟨rfl, h⟩)
      · have := Nat.mul_lt_mul_of_pos_right h hs; omega
      · omega
  rw [k1, k2]
  simp only [t']
  split_ifs with h
  · have ho : t ||| 1 = 2 * (t / 2) + 1 := by
      have h1 : (t ||| 1) / 2 = t / 2 := by simp [Nat.or_div_two]
      have h2 : (t ||| 1) % 2 = 1 := by simp [Nat.or_mod_two_eq_one]
      omega
    rw [ho]; constructor <;> omega
  · constructor <;> omega

/-! ### Gram and Schmidt -/

section Gram
variable {V : Type*} [AddCommGroup V] [Module ℝ V] (g : V →ₗ[ℝ] V →ₗ[ℝ] ℝ)

/-- `normal_tetrad`'s inner loop: take away the part along each earlier leg in turn -/
def strip (e : ℕ → V) : ℕ → V → V
  | 0, v => v
  | k + 1, v => strip e k v - g (strip e k v) (e k) • e k

/-- **What is left is at right angles to every leg so far**, and to the time leg if `v` was; scaled to unit length it is
the next leg, so by induction the four are orthonormal. -/
theorem strip_orth {e : ℕ → V} (n : ℕ) (he : ∀ i < n, ∀ j < n, g (e i) (e j) = if i = j then 1 else 0)
    (v : V) : (∀ j < n, g (strip g e n v) (e j) = 0) ∧
      ∀ u, g v u = 0 → (∀ j < n, g (e j) u = 0) → g (strip g e n v) u = 0 := by
  constructor
  · have key : ∀ k ≤ n, ∀ j < k, g (strip g e k v) (e j) = 0 := by
      intro k
      induction k with
      | zero => intro _ j hj; omega
      | succ k ih =>
        intro hk j hj
        rw [strip, map_sub, LinearMap.sub_apply, map_smul, LinearMap.smul_apply, he k (by omega) j (by omega), smul_eq_mul]
        rcases Nat.lt_succ_iff_lt_or_eq.mp hj with h | rfl
        · rw [ih (by omega) j h, ite_eq_right (by omega)]; ring
        · rw [ite_eq_left rfl]; ring
    exact key n le_rfl
  · intro u hv hu
    have key : ∀ k ≤ n, g (strip g e k v) u = 0 := by
      intro k
      induction k with
      | zero => intro _; exact hv
      | succ k ih =>
        intro hk
        rw [strip, map_sub, LinearMap.sub_apply, map_smul, LinearMap.smul_apply, ih (by omega), hu k (by omega)]; simp
    exact key n le_rfl

/-- The scaling -/
theorem unit_leg {v : V} (h : 0 < g v v) : g ((1 / √(g v v)) • v) ((1 / √(g v v)) • v) = 1 := by
  simp only [map_smul, LinearMap.smul_apply, smul_eq_mul]
  have := sq_sqrt h.le; have h2 := sqrt_pos.2 h
  field_simp; linarith

end Gram

/-! ### The patch's bend -/

/-- **`sweep_from_turning_by_quadrature` is `sweep_from_turning`**: the integral over `w = √(x_t − x)` is the closed form.
`A = b² − 4m²`. -/
theorem sweep_quadrature {m b y : ℝ} (hb : 2 * m < b) (hm : 0 ≤ m) (h0 : 0 ≤ y) (h1 : (b ^ 2 - 4 * m ^ 2) * y < 2 * b) :
    ∫ w in (0 : ℝ)..√y, 2 * b / √(2 * b - (b ^ 2 - 4 * m ^ 2) * w ^ 2) =
      2 * b / √((b - 2 * m) * (b + 2 * m)) * arcsin √((b ^ 2 - 4 * m ^ 2) * y / (2 * b)) := by
  have hbp : 0 < b := by linarith
  have hA : 0 < b ^ 2 - 4 * m ^ 2 := by nlinarith
  have eA : (b - 2 * m) * (b + 2 * m) = b ^ 2 - 4 * m ^ 2 := by ring
  rw [eA]
  generalize b ^ 2 - 4 * m ^ 2 = A at *
  obtain ⟨k, hk⟩ : ∃ k, k = √(A / (2 * b)) := ⟨_, rfl⟩
  have hk2 : k ^ 2 = A / (2 * b) := by rw [hk]; exact sq_sqrt (by positivity)
  have hkp : 0 < k := by rw [hk]; positivity
  have hpos : ∀ w ∈ Set.uIcc 0 √y, (k * w) ^ 2 < 1 := fun w hw => by
    rw [Set.uIcc_of_le (sqrt_nonneg y)] at hw
    have : w ^ 2 ≤ y := by have := pow_le_pow_left₀ hw.1 hw.2 2; rwa [sq_sqrt h0] at this
    rw [mul_pow, hk2, div_mul_eq_mul_div, div_lt_one (by positivity)]
    nlinarith
  have hd : ∀ w ∈ Set.uIcc 0 √y, HasDerivAt (fun w => 2 * b / √A * arcsin (k * w)) (2 * b / √(2 * b - A * w ^ 2)) w := fun w hw => by
    have h2 := hpos w hw
    have h3 := abs_lt.1 ((sq_lt_one_iff_abs_lt_one _).1 h2)
    have := ((hasDerivAt_arcsin (by linarith [h3.1] : k * w ≠ -1) (by linarith [h3.2] : k * w ≠ 1)).comp w
      ((hasDerivAt_id' w).const_mul k)).const_mul (2 * b / √A)
    refine this.congr_deriv ?_
    have e : 2 * b - A * w ^ 2 = 2 * b * (1 - (k * w) ^ 2) := by rw [mul_pow, hk2]; field_simp
    have e2 : √A = k * √(2 * b) := by
      rw [hk, ← sqrt_mul (by positivity)]; congr 1; field_simp
    have h4 : 0 < √(1 - (k * w) ^ 2) := sqrt_pos.2 (by linarith)
    rw [e, sqrt_mul (by positivity), e2]
    field_simp
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd]
  · have : k * √y = √(A * y / (2 * b)) := by
      rw [hk, ← sqrt_mul (by positivity)]; congr 1; ring
    simp [this]
  · refine ContinuousOn.intervalIntegrable fun w hw => ContinuousAt.continuousWithinAt ?_
    have h2 := hpos w hw
    have : 0 < 2 * b - A * w ^ 2 := by
      rw [mul_pow, hk2, div_mul_eq_mul_div, div_lt_one (by positivity)] at h2; linarith
    exact continuousAt_const.div (by fun_prop) (sqrt_pos.2 this).ne'

/-- `y = (ρ − ρ_t)/(ρ ρ_t)` with `ρ_t = b − 2m` gives the argument the closed form has. -/
theorem sweep_argument {m b ρ : ℝ} (hb : 2 * m < b) (hρ : ρ ≠ 0) (h0 : b ≠ 0) :
    (b ^ 2 - 4 * m ^ 2) * ((ρ - (b - 2 * m)) / (ρ * (b - 2 * m))) / (2 * b) =
      (b + 2 * m) * (ρ - (b - 2 * m)) / (2 * b * ρ) := by
  have : b - 2 * m ≠ 0 := by linarith
  rw [show b ^ 2 - 4 * m ^ 2 = (b - 2 * m) * (b + 2 * m) by ring]
  generalize b - 2 * m = t at *
  field_simp

/-- The whole bend, twice the sweep out to infinity less `π`, with `x = m/b` -/
noncomputable def patchBend (x : ℝ) : ℝ := 4 / √(1 - (2 * x) ^ 2) * arcsin √((1 + 2 * x) / 2) - π

theorem patchBend_eq {m b : ℝ} (hb : 0 < b) (h : 2 * m < b) (h' : 0 ≤ m) :
    2 * (2 * b / √((b - 2 * m) * (b + 2 * m)) * arcsin √((b + 2 * m) / (2 * b))) - π = patchBend (m / b) := by
  unfold patchBend
  have e1 : (b - 2 * m) * (b + 2 * m) = b ^ 2 * (1 - (2 * (m / b)) ^ 2) := by field_simp; ring
  have e2 : (b + 2 * m) / (2 * b) = (1 + 2 * (m / b)) / 2 := by field_simp
  have h1 : 0 < 1 - (2 * (m / b)) ^ 2 := by
    have : 2 * (m / b) < 1 := by rw [← mul_div_assoc, div_lt_one hb]; exact h
    have : 0 ≤ m / b := by positivity
    nlinarith
  have := sqrt_pos.2 h1
  rw [e1, e2, sqrt_mul (by positivity), sqrt_sq hb.le]; field_simp; ring

/-- With `sin u = 2x` the bend is `(π + 2u)/cos u − π`. -/
lemma patchBend_sin {u : ℝ} (h1 : -(π / 2) < u) (h2 : u < π / 2) : patchBend (sin u / 2) = (π + 2 * u) / cos u - π := by
  have hc := cos_pos_of_mem_Ioo ⟨h1, h2⟩
  have e1 : √(1 - (2 * (sin u / 2)) ^ 2) = cos u := by
    rw [show 1 - (2 * (sin u / 2)) ^ 2 = cos u ^ 2 by linear_combination -(sin_sq_add_cos_sq u), sqrt_sq hc.le]
  have e2 : √((1 + 2 * (sin u / 2)) / 2) = sin (π / 4 + u / 2) := by
    rw [show (1 + 2 * (sin u / 2)) / 2 = sin (π / 4 + u / 2) ^ 2 by
      rw [sin_sq_eq_half_sub, show 2 * (π / 4 + u / 2) = u + π / 2 by ring, cos_add_pi_div_two]; ring]
    exact sqrt_sq (sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith))
  unfold patchBend
  rw [e1, e2, arcsin_sin (by linarith) (by linarith)]; ring

open Asymptotics Filter Topology in
/-- **`patch_series`**: `4x + 2πx² + (32/3)x³` is the patch's bend to third order. -/
theorem patch_series : (fun x => patchBend x - (4 * x + 2 * π * x ^ 2 + 32 / 3 * x ^ 3)) =O[𝓝 0] fun x : ℝ => x ^ 4 := by
  -- in `u` first
  have small : ∀ {f : ℝ → ℝ} {C : ℝ} {n : ℕ}, (∀ u, |u| ≤ 1 → |f u| ≤ C * |u| ^ n) → f =O[𝓝 0] fun u : ℝ => u ^ n := fun {f C n} h => by
    refine IsBigO.of_bound C ?_
    filter_upwards [Metric.ball_mem_nhds (0 : ℝ) one_pos] with u hu
    rw [mem_ball_zero_iff, norm_eq_abs] at hu
    simpa [norm_eq_abs, abs_pow] using h u hu.le
  have o4 : ∀ (c : ℝ → ℝ), ContinuousAt c 0 → (fun u : ℝ => c u * u ^ 4) =O[𝓝 0] fun u : ℝ => u ^ 4 := fun c hc => by
    simpa using (hc.isBigO_one ℝ).mul (isBigO_refl (fun u : ℝ => u ^ 4) (𝓝 0))
  have es : (fun u => sin u - (u - u ^ 3 / 6)) =O[𝓝 0] fun u : ℝ => u ^ 4 :=
    small (C := 1 / 100) fun u hu => (sin_bound hu).trans (by
      have := mul_le_mul_of_nonneg_left hu (by positivity : 0 ≤ |u| ^ 4)
      rw [pow_succ]; linarith)
  have ec : (fun u => cos u - (1 - u ^ 2 / 2)) =O[𝓝 0] fun u : ℝ => u ^ 4 :=
    small fun u hu => (cos_bound hu).trans (le_of_eq (mul_comm _ _))
  have mulc : ∀ {f : ℝ → ℝ} (c : ℝ → ℝ), f =O[𝓝 0] (fun u : ℝ => u ^ 4) → ContinuousAt c 0 →
      (fun u => c u * f u) =O[𝓝 0] fun u : ℝ => u ^ 4 := fun {f} c hf hc => by
    simpa using (hc.isBigO_one ℝ).mul hf
  -- the series in `u`
  have k1 : (fun u => (2 * sin u + π / 2 * sin u ^ 2 + 4 / 3 * sin u ^ 3) - (2 * u + π / 2 * u ^ 2 + u ^ 3)) =O[𝓝 0]
      fun u : ℝ => u ^ 4 := by
    have c1 : Continuous fun u : ℝ =>
        2 + π / 2 * (sin u + (u - u ^ 3 / 6)) + 4 / 3 * (sin u ^ 2 + sin u * (u - u ^ 3 / 6) + (u - u ^ 3 / 6) ^ 2) := by
      fun_prop
    have c2 : Continuous fun u : ℝ => π / 2 * (-(1 / 3) + u ^ 2 / 36) + 4 / 3 * (-(u / 2) + u ^ 3 / 12 - u ^ 5 / 216) := by
      fun_prop
    refine ((mulc _ es c1.continuousAt).add (o4 _ c2.continuousAt)).congr_left fun u => ?_
    ring
  have k2 : (fun u => ((π + 2 * u) / cos u - π) - (2 * u + π / 2 * u ^ 2 + u ^ 3)) =O[𝓝 0] fun u : ℝ => u ^ 4 := by
    have h0 : cos (0 : ℝ) ≠ 0 := by simp
    have c1 : Continuous fun u : ℝ => -(π + (2 * u + π / 2 * u ^ 2 + u ^ 3)) := by fun_prop
    have c2 : Continuous fun u : ℝ => π / 4 + u / 2 := by fun_prop
    have a := mulc _ ec (c1.continuousAt.div continuous_cos.continuousAt h0)
    have b := o4 _ (c2.continuousAt.div continuous_cos.continuousAt h0)
    refine (IsBigO.add (f₁ := fun u => -(π + (2 * u + π / 2 * u ^ 2 + u ^ 3)) / cos u * (cos u - (1 - u ^ 2 / 2)))
      (f₂ := fun u => (π / 4 + u / 2) / cos u * u ^ 4) a b).congr' ?_ EventuallyEq.rfl
    have : ∀ᶠ u in 𝓝 (0 : ℝ), cos u ≠ 0 := continuous_cos.continuousAt.eventually_ne (by simp)
    filter_upwards [this] with u hu
    field_simp; ring
  have k3 := k2.sub k1
  -- back to `x = sin u / 2`
  have hu : Tendsto (fun x : ℝ => arcsin (2 * x)) (𝓝 0) (𝓝 0) := by
    have : ContinuousAt (fun x : ℝ => arcsin (2 * x)) 0 := by fun_prop
    simpa using this.tendsto
  have hx : (fun x : ℝ => arcsin (2 * x)) =O[𝓝 0] fun x : ℝ => x := by
    have h1 : HasDerivAt (fun x : ℝ => arcsin (2 * x)) (1 / √(1 - (2 * (0 : ℝ)) ^ 2) * (2 * 1)) 0 :=
      (hasDerivAt_arcsin (by norm_num : 2 * (0 : ℝ) ≠ -1) (by norm_num)).comp 0 ((hasDerivAt_id' (0 : ℝ)).const_mul 2)
    simpa using h1.isBigO_sub
  have k4 := (k3.comp_tendsto hu).trans (hx.pow 4)
  refine k4.congr' ?_ EventuallyEq.rfl
  filter_upwards [Metric.ball_mem_nhds (0 : ℝ) (by norm_num : (0 : ℝ) < 1 / 2)] with x hx
  rw [mem_ball_zero_iff, norm_eq_abs, abs_lt] at hx
  have e : sin (arcsin (2 * x)) = 2 * x := sin_arcsin (by linarith) (by linarith)
  have h := patchBend_sin (neg_pi_div_two_lt_arcsin.2 (by linarith : -1 < 2 * x)) (arcsin_lt_pi_div_two.2 (by linarith : 2 * x < 1))
  rw [e, mul_div_cancel_left₀ x two_ne_zero] at h
  simp only [Function.comp]
  rw [← h, e]; ring

end GRKitChecks.Gaps
