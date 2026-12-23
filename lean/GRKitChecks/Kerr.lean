/-
Copyright (c) 2026 Tony Yan.
-/
import SRKitChecks.Kerr
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.LinearCombination

/-!
# Kerr–Newman geodesics: separation, Carter's constant, the shadow

`grkit-metric/kerr_newman.rs`, `kerr_schild.rs`, `grkit-render/shift.rs`. The metric (`Del`, `Sig`, `gtt`, …), horizons, circular
orbits and the ISCO, which SRKit has too, are `SRKitChecks.Kerr`.

Geometric units, signature `(−,+,+,+)`, mass `M`, spin `a`, charge `Q`, `s = sin θ`, `c = cos θ`. The metric itself is the
starting point; that it solves Einstein's equations is not proved here.
-/

namespace GRKitChecks.Kerr

open Real SRKitChecks.Kerr

/-! ### The inverse metric and the separated Hamiltonian -/

section Metric
variable {M a Q r s c E L p_r p_θ μ2 : ℝ}

/-- `inverse_components`: the closed form is the inverse of the `(t, φ)` block. (The other two entries are
reciprocals.) -/
theorem inverse (hs : s ≠ 0) (hsc : s ^ 2 + c ^ 2 = 1) (hS : Sig a r c ≠ 0) (hD : Del M a Q r ≠ 0) :
    let ra := r * r + a * a
    let sd := Sig a r c * Del M a Q r
    let tt := -(ra * ra - a * a * Del M a Q r * (s * s)) / sd
    let tp := -(a * wf M Q r) / sd
    let pp := (Del M a Q r - a * a * (s * s)) / (sd * (s * s))
    gtt M a Q r c * tt + gtp M a Q r s c * tp = 1 ∧ gtt M a Q r c * tp + gtp M a Q r s c * pp = 0 ∧
      gtp M a Q r s c * tt + gpp M a Q r s c * tp = 0 ∧ gtp M a Q r s c * tp + gpp M a Q r s c * pp = 1 := by
  have hc : c * c = 1 - s * s := by linear_combination hsc
  simp only [gtt, gtp, gpp]
  have e1 : Sig a r c = r * r + a * a * (1 - s * s) := by rw [Sig, mul_assoc, hc]
  have e2 : wf M Q r = r * r + a * a - Del M a Q r := by rw [wf, Del]; ring
  rw [e2]
  generalize Del M a Q r = D at *
  generalize hSg : Sig a r c = S at *
  have e3 : S = r * r + a * a - a * a * (s * s) := by rw [e1]; ring
  refine ⟨?_, ?_, ?_, ?_⟩ <;> field_simp <;> rw [e3] <;> ring

/-- **The Hamiltonian separates**: `Σ g^{μν} p_μ p_ν` is a function of `(r, p_r)` plus one of `(θ, p_θ)`. -/
theorem separation (hs : s ≠ 0) (_hsc : s ^ 2 + c ^ 2 = 1) (hS : Sig a r c ≠ 0) (hD : Del M a Q r ≠ 0) :
    let ra := r * r + a * a
    let sd := Sig a r c * Del M a Q r
    let tt := -(ra * ra - a * a * Del M a Q r * (s * s)) / sd
    let tp := -(a * wf M Q r) / sd
    let pp := (Del M a Q r - a * a * (s * s)) / (sd * (s * s))
    let P := E * (r * r + a * a) - a * L
    Sig a r c * (tt * E ^ 2 + 2 * tp * (-E * L) + pp * L ^ 2 + Del M a Q r / Sig a r c * p_r ^ 2 +
        1 / Sig a r c * p_θ ^ 2) =
      (Del M a Q r * p_r ^ 2 - P ^ 2 / Del M a Q r) + (p_θ ^ 2 + (a * E * s - L / s) ^ 2) := by
  have e2 : wf M Q r = r * r + a * a - Del M a Q r := by rw [wf, Del]; ring
  simp only [e2]
  generalize Del M a Q r = D at *
  generalize Sig a r c = S at *
  field_simp; ring

/-- `carter`, `radial_potential`, `polar_potential`: with `𝒬 = p_θ² + c² (a² (μ² − E²) + L²/s²)`, a body of
mass² `μ²` has `(Δ p_r)² = R(r)` and `p_θ² = Θ(θ)`. (`Δ p_r = dr/dλ` and `p_θ = dθ/dλ` in Mino time.) -/
theorem potentials (hs : s ≠ 0) (hsc : s ^ 2 + c ^ 2 = 1) (hD : Del M a Q r ≠ 0)
    (hH : (Del M a Q r * p_r ^ 2 - (E * (r * r + a * a) - a * L) ^ 2 / Del M a Q r) +
      (p_θ ^ 2 + (a * E * s - L / s) ^ 2) = -μ2 * Sig a r c) :
    let C := p_θ ^ 2 + c * c * (a * a * (μ2 - E * E) + L * L / (s * s))
    let P := E * (r * r + a * a) - a * L
    (Del M a Q r * p_r) ^ 2 = P * P - Del M a Q r * (μ2 * r * r + ((L - a * E) * (L - a * E) + C)) ∧
      p_θ ^ 2 = C - c * c * (a * a * (μ2 - E * E) + L * L / (s * s)) := by
  intro C P
  refine ⟨?_, by simp only [C]; ring⟩
  have hc : c * c = 1 - s * s := by linear_combination hsc
  rw [Sig, show a * a * c * c = a * a * (c * c) by ring, hc] at hH
  simp only [C, P, hc]
  generalize Del M a Q r = D at *
  field_simp at hH ⊢
  linear_combination hH

/-- `mino_rhs`: `Σ ṫ` and `Σ φ̇` in the code's form. -/
theorem mino_t_phi (hs : s ≠ 0) (_hsc : s ^ 2 + c ^ 2 = 1) (hS : Sig a r c ≠ 0) (hD : Del M a Q r ≠ 0) :
    let ra := r * r + a * a
    let sd := Sig a r c * Del M a Q r
    let tt := -(ra * ra - a * a * Del M a Q r * (s * s)) / sd
    let tp := -(a * wf M Q r) / sd
    let pp := (Del M a Q r - a * a * (s * s)) / (sd * (s * s))
    let P := E * (r * r + a * a) - a * L
    Sig a r c * (tt * -E + tp * L) = ra * P / Del M a Q r - a * (a * E * (s * s) - L) ∧
      Sig a r c * (tp * -E + pp * L) = a * P / Del M a Q r - (a * E - L / (s * s)) := by
  have e2 : wf M Q r = r * r + a * a - Del M a Q r := by rw [wf, Del]; ring
  simp only [e2]
  generalize Del M a Q r = D at *
  generalize Sig a r c = S at *
  constructor <;> field_simp <;> ring

end Metric

/-! ### Carter's constant is conserved -/

/-- Twice the Hamiltonian at fixed `r, p_r`: `H = (N_r + p_θ² + (aE sin θ − L/sin θ)²)/Σ`. -/
noncomputable def ham2 (Nr a r E L θ p : ℝ) : ℝ :=
  (Nr + (p ^ 2 + (a * E * sin θ - L / sin θ) ^ 2)) / Sig a r (cos θ)

/-- What Hamilton's equation for `p_θ` needs: `∂(2H)/∂θ` where `2H = −μ²`. -/
theorem ham2_deriv_theta {Nr a r E L θ p μ2 : ℝ} (hs : sin θ ≠ 0) (hS : Sig a r (cos θ) ≠ 0)
    (hH : ham2 Nr a r E L θ p = -μ2) :
    HasDerivAt (fun θ => ham2 Nr a r E L θ p)
      ((2 * (a * E * sin θ - L / sin θ) * (a * E * cos θ + L * cos θ / sin θ ^ 2) +
        μ2 * -(2 * a * a * cos θ * sin θ)) / Sig a r (cos θ)) θ := by
  have h1 : HasDerivAt (fun θ => a * E * sin θ - L / sin θ) (a * E * cos θ + L * cos θ / sin θ ^ 2) θ :=
    (((hasDerivAt_sin θ).const_mul (a * E)).sub ((hasDerivAt_const θ L).div (hasDerivAt_sin θ) hs)).congr_deriv
      (by field_simp; ring)
  have h2 : HasDerivAt (fun θ => Sig a r (cos θ)) (-(2 * a * a * cos θ * sin θ)) θ := by
    have := (((hasDerivAt_cos θ).const_mul (a * a)).mul (hasDerivAt_cos θ)).const_add (r * r)
    exact this.congr_deriv (by ring)
  refine ((((h1.fun_pow 2).const_add (p ^ 2)).const_add Nr).div h2 hS).congr_deriv ?_
  rw [ham2, div_eq_iff hS] at hH
  rw [hH]; push_cast; field_simp; ring

/-- **Carter's constant is conserved**: along Hamilton's equations `Σ θ̇ = p_θ`, `ṗ_θ = −½ ∂(2H)/∂θ`, with `E`, `L`
and `μ²` fixed. `r` may move in any way that keeps `2H = −μ²`. -/
theorem carter_conserved {a E L μ2 S : ℝ} {θ p : ℝ → ℝ} {l : ℝ} (hs : sin (θ l) ≠ 0) (hS : S ≠ 0)
    (hθ : HasDerivAt θ (p l / S) l)
    (hp : HasDerivAt p (-(1 / 2) * ((2 * (a * E * sin (θ l) - L / sin (θ l)) *
      (a * E * cos (θ l) + L * cos (θ l) / sin (θ l) ^ 2) +
        μ2 * -(2 * a * a * cos (θ l) * sin (θ l))) / S)) l) :
    HasDerivAt (fun l => p l ^ 2 + cos (θ l) * cos (θ l) *
      (a * a * (μ2 - E * E) + L * L / (sin (θ l) * sin (θ l)))) 0 l := by
  have hss := hθ.sin.mul hθ.sin
  refine ((hp.fun_pow 2).add ((hθ.cos.mul hθ.cos).mul
    (((hasDerivAt_const l (L * L)).div hss (mul_ne_zero hs hs)).const_add (a * a * (μ2 - E * E))))).congr_deriv ?_
  have h := sin_sq_add_cos_sq (θ l)
  simp only [Pi.mul_apply, Pi.div_apply]
  push_cast
  field_simp
  generalize sin (θ l) = s at *
  generalize cos (θ l) = c at *
  linear_combination (-2 * c * p l * L ^ 2) * h

/-! ### Equatorial circular orbits

Written with `x = √r`, as in Bardeen, Press & Teukolsky (1972). `a > 0` is prograde, `a < 0` retrograde. -/

section Circular
variable {a x : ℝ}

/-- `photon_orbit_residual` for a charged hole: `r² − 3Mr + 2Q² ± 2a√(Mr − Q²) = 0` is where a circular orbit has
zero norm. `y = √(Mr − Q²)`, and `Ω = y/(r² + a y)` is its angular velocity. -/
theorem photon_residual {M Q r y : ℝ} (hr : r ≠ 0) (hy : y ^ 2 = M * r - Q ^ 2) (h : r ^ 2 + a * y ≠ 0) :
    let w := 2 * M * r - Q ^ 2
    let W := y / (r ^ 2 + a * y)
    (-(1 - w / r ^ 2) + 2 * W * -(a * w / r ^ 2) + W ^ 2 * (r ^ 2 + a ^ 2 + a ^ 2 * w / r ^ 2)) *
        (r ^ 2 + a * y) ^ 2 = -(r ^ 2 * (r ^ 2 - 3 * M * r + 2 * Q ^ 2 + 2 * a * y)) := by
  intro w W
  have e : ∀ A B C : ℝ, (A + 2 * W * B + W ^ 2 * C) * (r ^ 2 + a * y) ^ 2 =
      A * (r ^ 2 + a * y) ^ 2 + 2 * y * B * (r ^ 2 + a * y) + y ^ 2 * C := by
    intro A B C; simp only [W]; generalize r ^ 2 + a * y = k at *; field_simp
  rw [e]; simp only [w]
  have hM : M * r = y ^ 2 + Q ^ 2 := by linarith
  rw [show 2 * M * r - Q ^ 2 = 2 * y ^ 2 + Q ^ 2 by linarith, show 3 * M * r = 3 * y ^ 2 + 3 * Q ^ 2 by linarith]
  field_simp; ring

end Circular

/-! ### Spherical photon orbits and the shadow -/

/-- `spherical_photon_constants`: `ξ = (r² + a² − 4rΔ/Δ')/a` and `K = η + (ξ − a)² = 16r²Δ/Δ'²` make `R` and `R'`
vanish together, for any charge. -/
theorem spherical_photon {M Q a r : ℝ} (ha : a ≠ 0) (hd : 2 * r - 2 * M ≠ 0) :
    let D := Del M a Q r
    let D' := 2 * r - 2 * M
    let ξ := (r * r + a * a - 4 * r * D / D') / a
    let K := 16 * r * r * D / (D' * D')
    let P := r * r + a * a - a * ξ
    P * P - D * K = 0 ∧ 2 * P * (2 * r) - D' * K = 0 := by
  intro D D' ξ K P
  have hP : P = 4 * r * D / D' := by simp only [P, ξ]; field_simp; ring
  rw [hP]; simp only [K]
  have : D' ≠ 0 := hd
  constructor <;> field_simp <;> ring

/-- For Kerr these are Bardeen's formulas. -/
theorem bardeen_xi_eta {M a r : ℝ} (ha : a ≠ 0) (hd : r - M ≠ 0) :
    let D := Del M a 0 r
    let D' := 2 * r - 2 * M
    let ξ := (r * r + a * a - 4 * r * D / D') / a
    let K := 16 * r * r * D / (D' * D')
    ξ = (r ^ 2 * (3 * M - r) - a ^ 2 * (r + M)) / (a * (r - M)) ∧
      K - (ξ - a) * (ξ - a) = r ^ 3 * (4 * a ^ 2 * M - r * (r - 3 * M) ^ 2) / (a ^ 2 * (r - M) ^ 2) := by
  intro D D' ξ K
  have hd' : D' = 2 * (r - M) := by simp only [D']; ring
  simp only [ξ, K, D, Del, hd']
  constructor <;> field_simp <;> ring

/-- `shadow_point`: `β² = p_θ²` at the observer, `Θ(θ_o)/E²` for light. -/
theorem shadow_beta {a ξ η s c : ℝ} (hs : s ≠ 0) :
    η + a * a * c * c - ξ * ξ * c * c / (s * s) = η - c * c * (a * a * (0 - 1) + ξ * ξ / (s * s)) := by
  field_simp; ring

/-! ### Observers around the hole (`shift.rs`) -/

section Observers
variable {M a Q r s c : ℝ}

/-- `energy_per_e`, `g_stationary`: the frequency an observer `u = u^t (1, 0, 0, Ω)` measures. -/
theorem frequency (ut W E L : ℝ) (hE : E ≠ 0) :
    -(ut * -E + ut * W * L) = E * (ut * (1 - W * (L / E))) := by field_simp; ring

/-- `v_zamo`: the observer's norm is `−α²(1 − v²)`, `v = ϖ(Ω − ω)/α`. -/
theorem v_zamo {α ϖ ω W : ℝ} (hα : α ≠ 0) :
    α ^ 2 - ϖ ^ 2 * (W - ω) ^ 2 = α ^ 2 * (1 - (ϖ * (W - ω) / α) ^ 2) := by field_simp

end Observers

/-! ### The ISCO of a hole that spins either way -/

/-- `isco_kerr` in units of `M`, from the two cube roots. `prograde` asks for an orbit in `+φ`, whichever way the hole turns. -/
noncomputable def iscoKerr (a p q : ℝ) (prograde : Prop) [Decidable prograde] : ℝ :=
  let Z₁ := 1 + p * q * (p + q)
  let Z₂ := √(3 * a * a + Z₁ * Z₁)
  3 + Z₂ + (if prograde ↔ 0 ≤ a then -1 else 1) * √((3 - Z₁) * (3 + Z₁ + 2 * Z₂))

/-- **`isco_kerr` is the ISCO for both signs of the spin**: at `x = √r` the orbits in `+φ` satisfy `isco_condition` with `a`, those in
`−φ` with `−a`. -/
theorem isco_signed {a p q x : ℝ} (ha : |a| ≤ 1) (hp0 : 0 ≤ p) (hq0 : 0 ≤ q) (hp : p ^ 3 = 1 + a) (hq : q ^ 3 = 1 - a)
    (prograde : Prop) [Decidable prograde] (hx : 0 ≤ x) (hr : x ^ 2 = iscoKerr a p q prograde) :
    x ^ 4 - 6 * x ^ 2 + 8 * (if prograde then a else -a) * x - 3 * a ^ 2 = 0 := by
  obtain ⟨hZ, h1, h3⟩ := isco_Z1 hp0 hq0 hp hq
  simp only [iscoKerr] at hr
  set Z := 1 + p * q * (p + q)
  have hY := sq_sqrt (by nlinarith [mul_self_nonneg a, mul_self_nonneg Z] : 0 ≤ 3 * a * a + Z * Z)
  have hY0 := sqrt_nonneg (3 * a * a + Z * Z)
  set Y := √(3 * a * a + Z * Z)
  have hW := sq_sqrt (mul_nonneg (by linarith) (by linarith) : 0 ≤ (3 - Z) * (3 + Z + 2 * Y))
  have hW0 := sqrt_nonneg ((3 - Z) * (3 + Z + 2 * Y))
  set W := √((3 - Z) * (3 + Z + 2 * Y))
  have hY' : Y ^ 2 = 3 * |a| ^ 2 + Z ^ 2 := by rw [hY, sq_abs]; ring
  have key := isco_eq (abs_nonneg a) ha (by rwa [sq_abs]) h1 h3 hY' hY0 hW hW0
  rw [sq_abs] at key
  by_cases h : 0 ≤ a <;> by_cases hpr : prograde <;>
    simp only [h, hpr, iff_true, iff_false, not_true_eq_false, ite_true, ite_false] at hr ⊢
  · have := key.1 x hx (by rw [hr]; ring); rw [abs_of_nonneg h] at this; linear_combination this
  · have := key.2 x hx (by rw [hr]; ring); rw [abs_of_nonneg h] at this; linear_combination this
  · have := key.2 x hx (by rw [hr]; ring); rw [abs_of_neg (not_le.mp h)] at this; linear_combination this
  · have := key.1 x hx (by rw [hr]; ring); rw [abs_of_neg (not_le.mp h)] at this; linear_combination this

/-! ### Kerr–Schild radius -/

/-- `KerrSchild::radius`: `r² = ½(k + √(k² + 4a²z²))`, `k = x² + y² + z² − a²`, puts the point on the ellipsoid
`(x² + y²)/(r² + a²) + z²/r² = 1`. -/
theorem kerrSchild_radius {x y z a k T r2 : ℝ} (hk : k = x ^ 2 + y ^ 2 + z ^ 2 - a ^ 2)
    (hT : T ^ 2 = k ^ 2 + 4 * a ^ 2 * z ^ 2) (hr : r2 = 1 / 2 * (k + T)) (h0 : 0 < r2) :
    (x ^ 2 + y ^ 2) / (r2 + a ^ 2) + z ^ 2 / r2 = 1 := by
  have h1 : r2 + a ^ 2 ≠ 0 := by positivity
  have h2 : r2 ^ 2 - k * r2 - a ^ 2 * z ^ 2 = 0 := by rw [hr]; linear_combination (1 / 4) * hT
  field_simp
  rw [hk] at h2
  linear_combination -h2

end GRKitChecks.Kerr
