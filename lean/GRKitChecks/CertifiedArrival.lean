/-
Copyright (c) 2026 Tony Yan.
-/
import Mathlib.Data.Nat.Size
import GRKitChecks.Quadrature
import GRKitChecks.RaySweep

/-!
# GRKit's certified arrival, end to end

`grkit-arrival::image` brackets the light ray between two static points of a Schwarzschild field and encloses
its flight time; `arrival` compares that enclosure with whole clock ticks. Here the chain is closed: given a
processor that follows IEEE 754 (`Arith`), the returned intervals hold the periapsis, impact parameter, sweep
and flight time of the one ray of that order, and a decision `Arrived` or `NotYet` is right.

**Why the bracket works.** The sweep `Φ(r_p)` is continuous and falls as `r_p` rises. The loop moves an end only
when the enclosure of `Φ` there lies wholly on one side of the target, so `Φ(lo) > target > Φ(hi)` survives every
step, and the ray with `Φ = target` stays between them. Every quantity computed with the *interval* `[lo, hi]`
then holds its value at that ray.

**Any interval that holds `3m`.** The leg integrals need one, so the results are stated for any `M3 ∋ 3m`. The code's
own `three_m` is one (`Roots.three_m`), and so is `p(3.0) * p(m)` (`Ivl.three_mul_mem`). The rounded float `3.0 * m`,
which the code passed before, is one only when `3m` is a float (`Ivl.three_mul_not_mem`).

* `sweepLeg_mem`, `timeLeg_mem`, `sweepBetween_mem`, `timeBetween_mem` : the four integrals.
* `bracket_spec` : the loop's invariant; `turning_ray`, `direct_ray` : the two branches of `image`.
* `time_leg_pointwise`, `time_integrand_null` : the time integrand is `dt/dr` along the null ray.
* `ceilScaled_spec`, `arrival_sound` : the tick decision, over whole numbers.
-/

namespace GRKitChecks.CertifiedArrival

open GRKitChecks.Interval GRKitChecks.Interval.Fl
  GRKitChecks.Interval.Ivl GRKitChecks.Quadrature
  GRKitChecks.RaySweep Set intervalIntegral PhysLibRelativity.GR

variable (A : Arith)

/-! ### The four integrals -/

/-- `2.0`. -/
def two : Fl := natFl 2

lemma mem_two : (2 : ℝ) ∈ point two := by
  have h := mem_natFl (n := 2) (by norm_num) (by norm_num)
  rwa [Nat.cast_ofNat] at h

/-- `d` in `leg_from_periapsis`: `p(r) - rp`, its lower end raised to `0`. -/
noncomputable def gapIvl (R rp : Ivl) : Ivl :=
  Ivl.new (fmax (Ivl.sub A R rp).lo ⟨false, 0⟩) (Ivl.sub A R rp).hi

/-- `k0 = 2 rp² (rp - 3m)/(rp - 2m)`, in the code's order. -/
noncomputable def k0Ivl (M2 M3 rp : Ivl) : Ivl :=
  Ivl.div A (Ivl.mul A (Ivl.mul A (Ivl.mul A (point two) rp) rp) (Ivl.sub A rp M3)) (Ivl.sub A rp M2)

/-- The closure `w`: `r` and `W` as series in `σ`. -/
noncomputable def wTay (M2 M3 R rp : Ivl) (s : Tay) : Tay × Tay :=
  let s2d := Tay.scale A (Tay.mul A s s) (gapIvl A R rp)
  let r := Tay.shift A s2d rp
  (r, Tay.shift A (Tay.mul A s2d (Tay.shift A r (Ivl.add A rp rp))) (k0Ivl A M2 M3 rp))

/-- The sweep integrand of `leg_from_periapsis`. -/
noncomputable def sweepLegG (M2 M3 R rp : Ivl) (s : Tay) : Tay :=
  Tay.div A
    (Tay.constant (Ivl.mul A (Ivl.mul A (point two)
      (Ivl.sqrt A (Ivl.div A (Ivl.mul A (Ivl.mul A rp rp) rp) (Ivl.sub A rp M2))))
      (Ivl.sqrt A (gapIvl A R rp))))
    (Tay.mul A (Tay.sqrt A (wTay A M2 M3 R rp s).1) (Tay.sqrt A (wTay A M2 M3 R rp s).2))

/-- The time integrand of `leg_from_periapsis`. -/
noncomputable def timeLegG (M2 M3 R rp : Ivl) (s : Tay) : Tay :=
  let r := (wTay A M2 M3 R rp s).1
  Tay.div A
    (Tay.scale A (Tay.mul A (Tay.mul A r r) (Tay.sqrt A r))
      (Ivl.mul A (point two) (Ivl.sqrt A (gapIvl A R rp))))
    (Tay.mul A (Tay.shift A r (Ivl.neg M2)) (Tay.sqrt A (wTay A M2 M3 R rp s).2))

/-- `c Δt` from the periapsis out to `re`, after the code's substitution. -/
noncomputable def legTime (m rp re : ℝ) : ℝ :=
  ∫ σ in (0 : ℝ)..1, (rp + σ ^ 2 * (re - rp)) * (rp + σ ^ 2 * (re - rp)) * √(rp + σ ^ 2 * (re - rp)) *
    (2 * √(re - rp)) /
      ((rp + σ ^ 2 * (re - rp) + -(2 * m)) * √(codeW m rp (rp + σ ^ 2 * (re - rp))))

variable {A} {M2 M3 R P : Ivl} {m rp re : ℝ}

lemma gap_mem (hR : re ∈ R) (hP : rp ∈ P) (hre : rp ≤ re) : re - rp ∈ gapIvl A R P := by
  have h := mem_sub A hR hP
  refine mem_new fun _ _ => ⟨?_, h.2.2.2⟩
  unfold fmax; split
  · rw [val_zero]; exact_mod_cast sub_nonneg.2 hre
  · exact h.2.2.1

lemma k0_mem (hM2 : 2 * m ∈ M2) (hM3 : 3 * m ∈ M3) (hP : rp ∈ P) :
    2 * rp * rp * (rp - 3 * m) / (rp - 2 * m) ∈ k0Ivl A M2 M3 P :=
  mem_div A (mem_mul A (mem_mul A (mem_mul A mem_two hP) hP) (mem_sub A hP hM3)) (mem_sub A hP hM2)

lemma w_jet (hM2 : 2 * m ∈ M2) (hM3 : 3 * m ∈ M3) (hR : re ∈ R) (hP : rp ∈ P) (hre : rp ≤ re)
    {σ : ℝ} {T : Tay} (hT : Jet T (fun x => x) σ) :
    Jet (wTay A M2 M3 R P T).1 (fun s => rp + s ^ 2 * (re - rp)) σ ∧
      Jet (wTay A M2 M3 R P T).2 (fun s => codeW m rp (rp + s ^ 2 * (re - rp))) σ := by
  have h1 := (hT.mul (A := A) hT).scale (A := A) (gap_mem (A := A) hR hP hre)
  have h2 := h1.shift (A := A) hP
  have h3 := (h1.mul (A := A) (h2.shift (A := A) (mem_add A hP hP))).shift (A := A)
    (k0_mem (A := A) hM2 hM3 hP)
  have e1 : (fun s => rp + s ^ 2 * (re - rp)) = fun s => s * s * (re - rp) + rp := by funext s; ring
  have e2 : (fun s => codeW m rp (rp + s ^ 2 * (re - rp))) = fun s => s * s * (re - rp) *
      (s * s * (re - rp) + rp + (rp + rp)) + 2 * rp * rp * (rp - 3 * m) / (rp - 2 * m) := by
    funext s; unfold codeW; ring
  rw [e1, e2]; exact ⟨h2, h3⟩

/-- On the range of integration nothing vanishes. -/
lemma leg_pos (hm : 0 ≤ m) (h3 : 3 * m < rp) (hre : rp ≤ re) (s : ℝ) :
    0 < rp ∧ 0 < rp - 2 * m ∧ 0 < rp + s ^ 2 * (re - rp) ∧ 0 < rp + s ^ 2 * (re - rp) + -(2 * m) ∧
      0 < codeW m rp (rp + s ^ 2 * (re - rp)) := by
  have h0 : 0 < rp := by linarith
  have hs : 0 ≤ s ^ 2 * (re - rp) := mul_nonneg (sq_nonneg s) (by linarith)
  exact ⟨h0, by linarith, by linarith, by linarith, W_pos h0 h3 (by linarith)⟩

lemma sweepLeg_follows (hm : 0 ≤ m) (hM2 : 2 * m ∈ M2) (hM3 : 3 * m ∈ M3) (hR : re ∈ R) (hP : rp ∈ P)
    (h3 : 3 * m < rp) (hre : rp ≤ re) (s : Set ℝ) :
    Follows (sweepLegG A M2 M3 R P) (fun σ => 2 * √(edgeSq m rp) * √(re - rp) /
      (√(rp + σ ^ 2 * (re - rp)) * √(codeW m rp (rp + σ ^ 2 * (re - rp))))) s := by
  intro σ _ T hT
  obtain ⟨g1, g2, g3, -, g5⟩ := leg_pos hm h3 hre σ
  obtain ⟨j1, j2⟩ := w_jet (A := A) hM2 hM3 hR hP hre hT
  have hb : edgeSq m rp = rp * rp * rp / (rp - 2 * m) := by unfold edgeSq; ring
  refine Jet.div (Jet.constant (mem_mul A (mem_mul A mem_two ?_) (mem_sqrt A (gap_mem hR hP hre))) σ)
    ((j1.sqrt g3).mul (j2.sqrt g5)) (by positivity)
  rw [hb]
  exact mem_sqrt A (mem_div A (mem_mul A (mem_mul A hP hP) hP) (mem_sub A hP hM2))

lemma timeLeg_follows (hm : 0 ≤ m) (hM2 : 2 * m ∈ M2) (hM3 : 3 * m ∈ M3) (hR : re ∈ R) (hP : rp ∈ P)
    (h3 : 3 * m < rp) (hre : rp ≤ re) (s : Set ℝ) :
    Follows (timeLegG A M2 M3 R P) (fun σ => (rp + σ ^ 2 * (re - rp)) * (rp + σ ^ 2 * (re - rp)) *
      √(rp + σ ^ 2 * (re - rp)) * (2 * √(re - rp)) /
      ((rp + σ ^ 2 * (re - rp) + -(2 * m)) * √(codeW m rp (rp + σ ^ 2 * (re - rp))))) s := by
  intro σ _ T hT
  obtain ⟨g1, g2, g3, g4, g5⟩ := leg_pos hm h3 hre σ
  obtain ⟨j1, j2⟩ := w_jet (A := A) hM2 hM3 hR hP hre hT
  exact Jet.div (((j1.mul j1).mul (j1.sqrt g3)).scale
      (mem_mul A mem_two (mem_sqrt A (gap_mem hR hP hre))))
    ((j1.shift (mem_neg hM2)).mul (j2.sqrt g5)) (by positivity)

open Classical in
/-- `leg_from_periapsis`, with the early exit for an end at the periapsis. -/
noncomputable def legIvl (A : Arith) (G : Ivl → Ivl → Ivl → Ivl → Tay → Tay) (done : Ivl → Prop)
    (stuck : Ivl → Ivl → Prop) (M2 M3 P : Ivl) (r : Fl) : Ivl :=
  if (Ivl.sub A (point r) P).hi.val ≤ 0 then zero
  else integrate A (G M2 M3 (point r) P) done stuck ⟨false, 0⟩ (natFl 1)

lemma ok_zero : Ok ⟨false, 0⟩ ∧ (⟨false, 0⟩ : Fl).r = 0 := by
  have h0 : (⟨false, 0⟩ : Fl).r = 0 := by simp [r, units_zero]
  have h1 : (0 : ℝ) < (⟨false, INF - 1⟩ : Fl).r := by
    have hI : 1 < INF := by norm_num [INF]
    rw [r_pos_iff (by simp only [fin]; omega)]; simp only [key, Bool.false_eq_true, ite_false]; omega
  exact ⟨⟨fin_zero, by rw [h0, abs_zero]; unfold big; linarith⟩, h0⟩

lemma ok_one : Ok (natFl 1) ∧ (natFl 1).r = 1 := by
  obtain ⟨h1, h2⟩ := natFl_spec (n := 1) (by norm_num) (by norm_num)
  have h2' : (natFl 1).r = 1 := by simpa using h2
  refine ⟨⟨h1, ?_⟩, h2'⟩
  have e4 := (natFl_spec (n := 4) (by norm_num) (by norm_num)).2
  have f4 := (natFl_spec (n := 4) (by norm_num) (by norm_num)).1
  have : (4 : ℝ) ≤ (⟨false, INF - 1⟩ : Fl).r := by
    have hI := INF_pos
    have hf : (⟨false, INF - 1⟩ : Fl).fin := by simp only [fin]; omega
    have e4' : (natFl 4).r = 4 := by simpa using e4
    rw [← e4', ← EReal.coe_le_coe_iff, ← val_of_fin f4, ← val_of_fin hf,
      val_le_iff (not_nan_of_fin f4) (not_nan_of_fin hf)]
    have := (fin_iff_key.1 f4).1
    simp only [key, Bool.false_eq_true, ite_false] at this ⊢; omega
  rw [h2', abs_one]; unfold big; linarith

lemma legIvl_mem {G : Ivl → Ivl → Ivl → Ivl → Tay → Tay} {g : ℝ → ℝ} {done : Ivl → Prop}
    {stuck : Ivl → Ivl → Prop} {r : Fl} (hr : r.fin) (hP : rp ∈ P) (hre : rp ≤ r.r)
    (hG : Follows (G M2 M3 (point r) P) g (Icc 0 1))
    (h0 : rp = r.r → ∫ σ in (0 : ℝ)..1, g σ = 0) :
    ∫ σ in (0 : ℝ)..1, g σ ∈ legIvl A G done stuck M2 M3 P r := by
  unfold legIvl
  split
  · rename_i h
    have := (mem_sub A (mem_point hr) hP).2.2.2.trans h
    have h1 : r.r - rp ≤ 0 := by exact_mod_cast this
    rw [h0 (by linarith)]; exact mem_zero
  · have := integrate_mem A done stuck ok_zero.1 ok_one.1 (by rw [ok_zero.2, ok_one.2]; norm_num)
      (G := G M2 M3 (point r) P) (g := g) (by rw [ok_zero.2, ok_one.2]; exact hG)
    rwa [ok_zero.2, ok_one.2] at this

/-- **`sweep_from_periapsis` holds the azimuth.** -/
theorem sweepLeg_mem {done : Ivl → Prop} {stuck : Ivl → Ivl → Prop} {r : Fl} (hr : r.fin) (hm : 0 ≤ m)
    (hM2 : 2 * m ∈ M2) (hM3 : 3 * m ∈ M3) (hP : rp ∈ P) (h3 : 3 * m < rp) (hre : rp ≤ r.r) :
    sweepTurning m rp r.r ∈ legIvl A (sweepLegG A) done stuck M2 M3 P r := by
  have h0 : 0 < rp := by linarith
  have key : ∫ σ in (0 : ℝ)..1, 2 * √(edgeSq m rp) * √(r.r - rp) /
      (√(rp + σ ^ 2 * (r.r - rp)) * √(codeW m rp (rp + σ ^ 2 * (r.r - rp)))) =
      sweepTurning m rp r.r := by
    rcases hre.lt_or_eq with h | h
    · exact legCode_eq h0 h3 h
    · rw [← h, sweepTurning_self h0.ne']; simp
  rw [← key]
  refine legIvl_mem hr hP hre (sweepLeg_follows hm hM2 hM3 (mem_point hr) hP h3 hre _) fun h => ?_
  rw [h]; simp

/-- **`time_from_periapsis` holds the coordinate time.** -/
theorem timeLeg_mem {done : Ivl → Prop} {stuck : Ivl → Ivl → Prop} {r : Fl} (hr : r.fin) (hm : 0 ≤ m)
    (hM2 : 2 * m ∈ M2) (hM3 : 3 * m ∈ M3) (hP : rp ∈ P) (h3 : 3 * m < rp) (hre : rp ≤ r.r) :
    legTime m rp r.r ∈ legIvl A (timeLegG A) done stuck M2 M3 P r := by
  refine legIvl_mem hr hP hre (timeLeg_follows hm hM2 hM3 (mem_point hr) hP h3 hre _) fun h => ?_
  rw [h]; simp

/-! ### Rays that do not turn -/

/-- `q` in `leg_between`: `r³ - b² r + 2m b²` as a series in `r`. -/
noncomputable def qTay (A : Arith) (M2 B : Ivl) (r : Tay) : Tay :=
  Tay.shift A (Tay.sub A (Tay.mul A (Tay.mul A r r) r) (Tay.scale A r (Ivl.mul A B B)))
    (Ivl.mul A M2 (Ivl.mul A B B))

/-- The sweep integrand of `leg_between`. -/
noncomputable def sweepBetweenG (A : Arith) (M2 B : Ivl) (r : Tay) : Tay :=
  Tay.div A (Tay.constant B) (Tay.sqrt A (Tay.mul A r (qTay A M2 B r)))

/-- The time integrand of `leg_between`. -/
noncomputable def timeBetweenG (A : Arith) (M2 B : Ivl) (r : Tay) : Tay :=
  Tay.div A (Tay.mul A (Tay.mul A r r) (Tay.sqrt A r))
    (Tay.mul A (Tay.shift A r (Ivl.neg M2)) (Tay.sqrt A (qTay A M2 B r)))

/-- `c Δt` along a leg on which `r` only rises. -/
noncomputable def timeDirect (m near far b : ℝ) : ℝ :=
  ∫ r in near..far, r * r * √r / ((r + -(2 * m)) * √(cubicQ m b r))

lemma q_jet {B : Ivl} {b r : ℝ} (hM2 : 2 * m ∈ M2) (hB : b ∈ B) {T : Tay} (hT : Jet T (fun x => x) r) :
    Jet (qTay A M2 B T) (cubicQ m b) r := by
  have h := ((((hT.mul (A := A) hT).mul (A := A) hT).sub (A := A)
    (hT.scale (A := A) (mem_mul A hB hB)))).shift (A := A) (mem_mul A hM2 (mem_mul A hB hB))
  have e : cubicQ m b = fun x => x * x * x - x * (b * b) + 2 * m * (b * b) := by
    funext x; unfold cubicQ; ring
  rw [e]; exact h

/-- **`sweep_between` holds the azimuth.** -/
theorem sweepBetween_mem {done : Ivl → Prop} {stuck : Ivl → Ivl → Prop} {near far : Fl} {B : Ivl} {b : ℝ}
    (hn : Ok near) (hf : Ok far) (hnf : near.r ≤ far.r) (hm : 0 ≤ m) (h3 : 3 * m < near.r)
    (hM2 : 2 * m ∈ M2) (hB : b ∈ B) (hb : b ^ 2 < edgeSq m near.r) :
    sweepDirect m near.r far.r b ∈ integrate A (sweepBetweenG A M2 B) done stuck near far := by
  have hn0 : 0 < near.r := by linarith
  refine integrate_mem A done stuck hn hf hnf fun r hr T hT => ?_
  have hr0 : 0 < r := by linarith [hr.1]
  have hQ := cubicQ_pos hn0 h3 hb hr.1
  exact Jet.div (Jet.constant hB r) ((hT.mul (q_jet hM2 hB hT)).sqrt (mul_pos hr0 hQ))
    (Real.sqrt_pos.2 (mul_pos hr0 hQ)).ne'

/-- **`time_between` holds the coordinate time.** -/
theorem timeBetween_mem {done : Ivl → Prop} {stuck : Ivl → Ivl → Prop} {near far : Fl} {B : Ivl} {b : ℝ}
    (hn : Ok near) (hf : Ok far) (hnf : near.r ≤ far.r) (hm : 0 ≤ m) (h3 : 3 * m < near.r)
    (hM2 : 2 * m ∈ M2) (hB : b ∈ B) (hb : b ^ 2 < edgeSq m near.r) :
    timeDirect m near.r far.r b ∈ integrate A (timeBetweenG A M2 B) done stuck near far := by
  have hn0 : 0 < near.r := by linarith
  refine integrate_mem A done stuck hn hf hnf fun r hr T hT => ?_
  have hr0 : 0 < r := by linarith [hr.1]
  have hQ := cubicQ_pos hn0 h3 hb hr.1
  have h2 : 0 < r + -(2 * m) := by linarith [hr.1]
  exact Jet.div ((hT.mul hT).mul (hT.sqrt hr0))
    ((hT.shift (mem_neg hM2)).mul ((q_jet hM2 hB hT).sqrt hQ)) (by positivity)

/-! ### What the time integrands are -/

/-- `dt/dr` of a null geodesic with `L/E = b`: from `dt/dλ = E/(1 - 2m/r)` and
`(dr/dλ)² = E² - (1 - 2m/r) L²/r²`. -/
theorem time_integrand_null {b E r : ℝ} (hr : 0 < r) (hE : E ≠ 0) (h2 : 2 * m < r)
    (hQ : 0 < cubicQ m b r) :
    (E / lapse m r) ^ 2 / (E ^ 2 - lapse m r * ((b * E) ^ 2 / r ^ 2)) =
      (r * r * √r / ((r + -(2 * m)) * √(cubicQ m b r))) ^ 2 := by
  have h : E ^ 2 - lapse m r * ((b * E) ^ 2 / r ^ 2) = E ^ 2 * cubicQ m b r / r ^ 3 := by
    unfold lapse cubicQ; field_simp; ring
  have h3 : r - 2 * m ≠ 0 := by linarith
  have h4 : lapse m r = (r - 2 * m) / r := by unfold lapse; field_simp
  have h5 : (r * r * √r / ((r + -(2 * m)) * √(cubicQ m b r))) ^ 2 =
      (r * r) ^ 2 * √r ^ 2 / ((r - 2 * m) ^ 2 * √(cubicQ m b r) ^ 2) := by
    rw [← sub_eq_add_neg, div_pow]; ring
  rw [h, h4, h5, Real.sq_sqrt hr.le, Real.sq_sqrt hQ.le]
  field_simp

/-- The turning leg's time integrand is that `dt/dr` times `dr/dσ`, `r = r_p + σ²(r_e - r_p)`. -/
theorem time_leg_pointwise {b σ r : ℝ} (hm : 0 ≤ m) (h3 : 3 * m < rp) (hre : rp < re) (hσ : 0 < σ)
    (hb : b ^ 2 = edgeSq m rp) (hr : r = rp + σ ^ 2 * (re - rp)) :
    r * r * √r * (2 * √(re - rp)) / ((r + -(2 * m)) * √(codeW m rp r)) =
      r * r * √r / ((r + -(2 * m)) * √(cubicQ m b r)) * (2 * σ * (re - rp)) := by
  have hd : 0 < re - rp := by linarith
  obtain ⟨g1, g2, g3, g4, g5⟩ := leg_pos hm h3 hre.le σ
  rw [← hr] at g3 g4 g5
  have hf : cubicQ m b r = σ ^ 2 * (re - rp) * codeW m rp r := by
    rw [cubic_factor g2.ne' hb]; congr 1; rw [hr]; ring
  have hs : √(cubicQ m b r) = σ * √(re - rp) * √(codeW m rp r) := by
    rw [hf, Real.sqrt_mul (by positivity), Real.sqrt_mul (by positivity), Real.sqrt_sq hσ.le]
  have h5 : 0 < √(codeW m rp r) := Real.sqrt_pos.2 g5
  have h6 : 0 < √(re - rp) := Real.sqrt_pos.2 hd
  have h7 : √(re - rp) * √(re - rp) = re - rp := Real.mul_self_sqrt hd.le
  rw [hs, show 2 * σ * (re - rp) = 2 * σ * (√(re - rp) * √(re - rp)) by rw [h7]]
  generalize √(re - rp) = w at h6
  field_simp

/-! ### The bracket -/

/-- An integral over a fixed range depends continuously on a parameter. -/
lemma cont_param {F : ℝ → ℝ → ℝ} {a b c d : ℝ} (hab : a ≤ b) (hcd : c ≤ d)
    (hF : ContinuousOn (Function.uncurry F) (Icc a b ×ˢ Icc c d)) :
    ContinuousOn (fun x => ∫ t in c..d, F x t) (Icc a b) := by
  have h : Continuous fun q : ℝ × ℝ =>
      F (projIcc a b hab q.1) (projIcc c d hcd q.2) := by
    refine hF.comp_continuous (f := fun q : ℝ × ℝ =>
      ((projIcc a b hab q.1 : ℝ), (projIcc c d hcd q.2 : ℝ))) ?_ fun q => ?_
    · exact ((continuous_subtype_val.comp continuous_projIcc).comp continuous_fst).prodMk
        ((continuous_subtype_val.comp continuous_projIcc).comp continuous_snd)
    · exact ⟨(projIcc a b hab q.1).2, (projIcc c d hcd q.2).2⟩
  have h2 := intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (μ := MeasureTheory.volume)
    (f := fun x t => F (projIcc a b hab x) (projIcc c d hcd t)) h c d
  refine h2.continuousOn.congr fun x hx => ?_
  refine intervalIntegral.integral_congr fun t ht => ?_
  rw [uIcc_of_le hcd] at ht
  simp only [projIcc_of_mem hab hx, projIcc_of_mem hcd ht]

/-- The code's leg integrand is continuous in periapsis and `σ` together. -/
lemma leg_integrand_cont {a b r : ℝ} (hm : 0 ≤ m) (ha : 3 * m < a) (hbr : b ≤ r) :
    ContinuousOn (fun q : ℝ × ℝ => 2 * √(edgeSq m q.1) * √(r - q.1) /
      (√(q.1 + q.2 ^ 2 * (r - q.1)) * √(codeW m q.1 (q.1 + q.2 ^ 2 * (r - q.1)))))
      (Icc a b ×ˢ Icc (0 : ℝ) 1) := by
  have hpos : ∀ q ∈ Icc a b ×ˢ Icc (0 : ℝ) 1, 0 < q.1 ∧ 0 < q.1 - 2 * m ∧
      0 < q.1 + q.2 ^ 2 * (r - q.1) ∧ 0 < codeW m q.1 (q.1 + q.2 ^ 2 * (r - q.1)) := fun q hq => by
    obtain ⟨g1, g2, g3, -, g5⟩ := leg_pos hm (ha.trans_le hq.1.1) (hq.1.2.trans hbr) q.2
    exact ⟨g1, g2, g3, g5⟩
  have n0 : ContinuousOn (fun q : ℝ × ℝ => q.1 ^ 3) (Icc a b ×ˢ Icc (0 : ℝ) 1) := by fun_prop
  have n1 : ContinuousOn (fun q : ℝ × ℝ => 2 * q.1 ^ 2 * (q.1 - 3 * m))
    (Icc a b ×ˢ Icc (0 : ℝ) 1) := by fun_prop
  have n2 : ContinuousOn (fun q : ℝ × ℝ => q.1 - 2 * m) (Icc a b ×ˢ Icc (0 : ℝ) 1) := by fun_prop
  have hne : ∀ q ∈ Icc a b ×ˢ Icc (0 : ℝ) 1, q.1 - 2 * m ≠ 0 := fun q hq => (hpos q hq).2.1.ne'
  have c1 : ContinuousOn (fun q : ℝ × ℝ => √(edgeSq m q.1)) (Icc a b ×ˢ Icc (0 : ℝ) 1) := by
    unfold edgeSq; exact (n0.div n2 hne).sqrt
  have c2 : ContinuousOn (fun q : ℝ × ℝ => √(r - q.1)) (Icc a b ×ˢ Icc (0 : ℝ) 1) := by fun_prop
  have c3 : ContinuousOn (fun q : ℝ × ℝ => √(q.1 + q.2 ^ 2 * (r - q.1)))
    (Icc a b ×ˢ Icc (0 : ℝ) 1) := by fun_prop
  have hR : Continuous (fun q : ℝ × ℝ => q.1 + q.2 ^ 2 * (r - q.1)) := by fun_prop
  have h1 : ContinuousOn (fun q : ℝ × ℝ => (q.1 + q.2 ^ 2 * (r - q.1) - q.1) *
      (q.1 + q.2 ^ 2 * (r - q.1) + 2 * q.1)) (Icc a b ×ˢ Icc (0 : ℝ) 1) :=
    ((hR.sub continuous_fst).mul (hR.add (continuous_const.mul continuous_fst))).continuousOn
  have c4 : ContinuousOn (fun q : ℝ × ℝ => √(codeW m q.1 (q.1 + q.2 ^ 2 * (r - q.1))))
    (Icc a b ×ˢ Icc (0 : ℝ) 1) := by
    unfold codeW; exact (h1.add (n1.div n2 hne)).sqrt
  refine ((continuousOn_const.mul c1).mul c2).div (c3.mul c4) fun q hq => ?_
  have p1 := Real.sqrt_pos.2 (hpos q hq).2.2.1
  have p2 := Real.sqrt_pos.2 (hpos q hq).2.2.2
  exact (mul_pos p1 p2).ne'

lemma sweepTurning_cont {a b r : ℝ} (hm : 0 ≤ m) (ha : 3 * m < a) (hab : a ≤ b) (hbr : b ≤ r) :
    ContinuousOn (fun p => sweepTurning m p r) (Icc a b) := by
  have h := cont_param (F := fun p σ => 2 * √(edgeSq m p) * √(r - p) /
      (√(p + σ ^ 2 * (r - p)) * √(codeW m p (p + σ ^ 2 * (r - p))))) hab zero_le_one
      (leg_integrand_cont hm ha hbr)
  refine h.congr fun p hp => ?_
  have h3 : 3 * m < p := ha.trans_le hp.1
  have h0 : 0 < p := by linarith
  rcases (hp.2.trans hbr).lt_or_eq with h | h
  · exact (legCode_eq h0 h3 h).symm
  · simp only [h]; rw [sweepTurning_self (by linarith)]; simp

lemma sweepDirect_cont {near far c : ℝ} (h0 : 0 < near) (h3 : 3 * m < near) (hnf : near ≤ far)
    (hc0 : 0 ≤ c) (hc : c ^ 2 < edgeSq m near) :
    ContinuousOn (sweepDirect m near far) (Icc 0 c) := by
  refine cont_param (F := fun b r => b / √(r * cubicQ m b r)) hc0 hnf ?_
  unfold Function.uncurry
  refine ContinuousOn.div (by fun_prop) (by unfold cubicQ; fun_prop) fun q hq => ?_
  have hb : q.1 ^ 2 < edgeSq m near := lt_of_le_of_lt (by
    have := hq.1.1; have := hq.1.2; gcongr) hc
  exact (Real.sqrt_pos.2 (mul_pos (by linarith [hq.2.1]) (cubicQ_pos h0 h3 hb hq.2.1))).ne'

variable (A) in
open Classical in
/-- `bracket`: `f` encloses the sweep at a float, `rising` says which way it goes. -/
noncomputable def bracket (f : Fl → Ivl) (target : Ivl) (rising : Prop) : ℕ → Fl → Fl → Fl × Fl
  | 0, lo, hi => (lo, hi)
  | n + 1, lo, hi =>
    if (mid A lo hi).val ≤ lo.val ∨ hi.val ≤ (mid A lo hi).val then (lo, hi)
    else if ¬ ((f (mid A lo hi)).hi.val < target.lo.val ∨ target.hi.val < (f (mid A lo hi)).lo.val) then
      (lo, hi)
    else if ((f (mid A lo hi)).hi.val < target.lo.val) = rising then
      bracket f target rising n (mid A lo hi) hi
    else bracket f target rising n lo (mid A lo hi)

/-- `x` is on the near side of the crossing: below `θ` if `Φ` rises, above if it falls. -/
def Before (Φ : ℝ → ℝ) (θ : ℝ) (rising : Prop) (x : ℝ) : Prop :=
  (rising → Φ x < θ) ∧ (¬ rising → θ < Φ x)

/-- **The loop keeps the crossing between its ends**, whatever number of steps it takes. -/
theorem bracket_spec {f : Fl → Ivl} {target : Ivl} {rising : Prop} {Φ : ℝ → ℝ} {θ : ℝ} (hθ : θ ∈ target)
    (n : ℕ) : ∀ {lo hi : Fl}, Ok lo → Ok hi → lo.r < hi.r →
      (∀ x : Fl, x.fin → lo.r ≤ x.r → x.r ≤ hi.r → Φ x.r ∈ f x) →
      Before Φ θ rising lo.r → Before Φ θ (¬ rising) hi.r →
      let p := bracket A f target rising n lo hi
      Ok p.1 ∧ Ok p.2 ∧ lo.r ≤ p.1.r ∧ p.1.r < p.2.r ∧ p.2.r ≤ hi.r ∧
        Before Φ θ rising p.1.r ∧ Before Φ θ (¬ rising) p.2.r := by
  induction n with
  | zero => intro lo hi h1 h2 h3 _ h5 h6; exact ⟨h1, h2, le_rfl, h3, le_rfl, h5, h6⟩
  | succ n ih =>
    intro lo hi h1 h2 h3 h4 h5 h6
    obtain ⟨hm, hm1, hm2⟩ := mid_mem A h1 h2 h3
    dsimp only
    unfold bracket
    split
    · exact ⟨h1, h2, le_rfl, h3, le_rfl, h5, h6⟩
    rename_i hs
    push Not at hs
    rw [val_of_fin h1.1, val_of_fin h2.1, val_of_fin hm.1, EReal.coe_lt_coe_iff,
      EReal.coe_lt_coe_iff] at hs
    split
    · exact ⟨h1, h2, le_rfl, h3, le_rfl, h5, h6⟩
    rename_i hba
    push Not at hba
    have hv := h4 _ hm.1 hm1 hm2
    have below : (f (mid A lo hi)).hi.val < target.lo.val → Φ (mid A lo hi).r < θ := fun h => by
      have := (hv.2.2.2.trans_lt h).trans_le hθ.2.2.1; exact_mod_cast this
    have above : target.hi.val < (f (mid A lo hi)).lo.val → θ < Φ (mid A lo hi).r := fun h => by
      have := (hθ.2.2.2.trans_lt h).trans_le hv.2.2.1; exact_mod_cast this
    split
    · rename_i he
      have hside : Before Φ θ rising (mid A lo hi).r :=
        ⟨fun h => below (he.symm ▸ h), fun h => above (hba.resolve_left (he.symm ▸ h))⟩
      obtain ⟨g1, g2, g3, g4, g5, g6, g7⟩ := ih hm h2 hs.2
        (fun x hx ha hb => h4 x hx (hm1.trans ha) hb) hside h6
      exact ⟨g1, g2, hm1.trans g3, g4, g5, g6, g7⟩
    · rename_i he
      have hside : Before Φ θ (¬ rising) (mid A lo hi).r := by
        constructor
        · intro h
          by_cases hb : (f (mid A lo hi)).hi.val < target.lo.val
          · exact below hb
          · exact absurd (propext ⟨fun h' => absurd h' hb, fun h' => absurd h' h⟩) he
        · intro h
          rw [not_not] at h
          by_cases hb : (f (mid A lo hi)).hi.val < target.lo.val
          · exact absurd (propext ⟨fun _ => h, fun _ => hb⟩) he
          · exact above (hba.resolve_left hb)
      obtain ⟨g1, g2, g3, g4, g5, g6, g7⟩ := ih h1 hm hs.1
        (fun x hx ha hb => h4 x hx ha (hb.trans hm2)) h5 hside
      exact ⟨g1, g2, g3, g4, g5.trans hm2, g6, g7⟩

/-- Ends on opposite sides of a continuous function have the crossing between them. -/
lemma crossing {Φ : ℝ → ℝ} {θ a b : ℝ} {rising : Prop} (hab : a ≤ b) (hc : ContinuousOn Φ (Icc a b))
    (h1 : Before Φ θ rising a) (h2 : Before Φ θ (¬ rising) b) : ∃ x ∈ Icc a b, Φ x = θ := by
  by_cases h : rising
  · obtain ⟨x, hx, he⟩ := intermediate_value_Icc hab hc ⟨(h1.1 h).le, (h2.2 (not_not.2 h)).le⟩
    exact ⟨x, hx, he⟩
  · obtain ⟨x, hx, he⟩ := intermediate_value_Icc' hab hc ⟨(h2.1 h).le, (h1.2 h).le⟩
    exact ⟨x, hx, he⟩

lemma mem_new_ends {lo hi : Fl} {x : ℝ} (h1 : lo.fin) (h2 : hi.fin) (hx : x ∈ Icc lo.r hi.r) :
    x ∈ Ivl.new lo hi := mem_new fun _ _ => by
  rw [val_of_fin h1, val_of_fin h2, EReal.coe_le_coe_iff, EReal.coe_le_coe_iff]; exact hx

/-! ### `image` -/

/-- **The turning branch.** `lo`, `hi` are what the brackets return, started from ends whose enclosures lie on
the two sides of the target. The ray that sweeps `θ` is unique, and each returned interval holds its value. -/
theorem turning_ray {done : Ivl → Prop} {stuck : Ivl → Ivl → Prop} {lo hi e o : Fl} {θ : ℝ}
    (hlo : Ok lo) (hhi : Ok hi) (he : e.fin) (ho : o.fin) (hm : 0 ≤ m)
    (hM2 : 2 * m ∈ M2) (hM3 : 3 * m ∈ M3) (h3 : 3 * m < lo.r) (hlh : lo.r < hi.r)
    (hne : hi.r ≤ e.r) (hno : hi.r ≤ o.r)
    (h1 : θ < sweepTurning m lo.r e.r + sweepTurning m lo.r o.r)
    (h2 : sweepTurning m hi.r e.r + sweepTurning m hi.r o.r < θ) :
    ∃ ρ, 3 * m < ρ ∧ sweepTurning m ρ e.r + sweepTurning m ρ o.r = θ ∧
      (∀ ρ', 3 * m < ρ' → ρ' ≤ e.r → ρ' ≤ o.r →
        sweepTurning m ρ' e.r + sweepTurning m ρ' o.r = θ → ρ' = ρ) ∧
      ρ ∈ Ivl.new lo hi ∧
      √(edgeSq m ρ) ∈ Ivl.sqrt A (Ivl.div A (Ivl.mul A (Ivl.mul A (Ivl.new lo hi) (Ivl.new lo hi))
        (Ivl.new lo hi)) (Ivl.sub A (Ivl.new lo hi) M2)) ∧
      θ ∈ Ivl.add A (legIvl A (sweepLegG A) done stuck M2 M3 (Ivl.new lo hi) e)
        (legIvl A (sweepLegG A) done stuck M2 M3 (Ivl.new lo hi) o) ∧
      legTime m ρ e.r + legTime m ρ o.r ∈
        Ivl.add A (legIvl A (timeLegG A) done stuck M2 M3 (Ivl.new lo hi) e)
          (legIvl A (timeLegG A) done stuck M2 M3 (Ivl.new lo hi) o) := by
  have hc : ContinuousOn (fun ρ => sweepTurning m ρ e.r + sweepTurning m ρ o.r) (Icc lo.r hi.r) :=
    (sweepTurning_cont hm h3 hlh.le hne).add (sweepTurning_cont hm h3 hlh.le hno)
  obtain ⟨ρ, hρ, hs⟩ := crossing (rising := False) hlh.le hc ⟨False.elim, fun _ => h1⟩
    ⟨fun _ => h2, fun h => absurd not_false h⟩
  have hρ3 : 3 * m < ρ := h3.trans_le hρ.1
  have hρe := hρ.2.trans hne
  have hρo := hρ.2.trans hno
  have hP := mem_new_ends hlo.1 hhi.1 hρ
  refine ⟨ρ, hρ3, hs, fun ρ' h h' h'' hs' => ?_, hP, ?_, ?_, ?_⟩
  · have hanti : StrictAntiOn (fun ρ => sweepTurning m ρ e.r + sweepTurning m ρ o.r)
        (Ioc (3 * m) (min e.r o.r)) := fun x hx y hy hxy =>
      add_lt_add (sweepTurning_strictAnti hm ⟨hx.1, hx.2.trans (min_le_left _ _)⟩
          ⟨hy.1, hy.2.trans (min_le_left _ _)⟩ hxy)
        (sweepTurning_strictAnti hm ⟨hx.1, hx.2.trans (min_le_right _ _)⟩
          ⟨hy.1, hy.2.trans (min_le_right _ _)⟩ hxy)
    exact hanti.injOn ⟨h, le_min h' h''⟩ ⟨hρ3, le_min hρe hρo⟩ (hs'.trans hs.symm)
  · have hb : edgeSq m ρ = ρ * ρ * ρ / (ρ - 2 * m) := by unfold edgeSq; ring
    rw [hb]
    exact mem_sqrt A (mem_div A (mem_mul A (mem_mul A hP hP) hP) (mem_sub A hP hM2))
  · rw [← hs]
    exact mem_add A (sweepLeg_mem he hm hM2 hM3 hP hρ3 hρe) (sweepLeg_mem ho hm hM2 hM3 hP hρ3 hρo)
  · exact mem_add A (timeLeg_mem he hm hM2 hM3 hP hρ3 hρe) (timeLeg_mem ho hm hM2 hM3 hP hρ3 hρo)

/-- **The branch that does not turn.** `hi` starts below the grazing ray's impact parameter, where the code
starts it. -/
theorem direct_ray {done : Ivl → Prop} {stuck : Ivl → Ivl → Prop} {lo hi near far : Fl} {θ : ℝ}
    (hlo : Ok lo) (hhi : Ok hi) (hn : Ok near) (hf : Ok far) (hm : 0 ≤ m)
    (hM2 : 2 * m ∈ M2) (h3 : 3 * m < near.r) (hnf : near.r < far.r) (h0 : 0 ≤ lo.r) (hlh : lo.r < hi.r)
    (hedge : hi.r ^ 2 < edgeSq m near.r)
    (h1 : sweepDirect m near.r far.r lo.r < θ) (h2 : θ < sweepDirect m near.r far.r hi.r) :
    ∃ b, 0 ≤ b ∧ b ^ 2 < edgeSq m near.r ∧ sweepDirect m near.r far.r b = θ ∧
      (∀ b', 0 ≤ b' → b' ^ 2 < edgeSq m near.r → sweepDirect m near.r far.r b' = θ → b' = b) ∧
      b ∈ Ivl.new lo hi ∧
      θ ∈ integrate A (sweepBetweenG A M2 (Ivl.new lo hi)) done stuck near far ∧
      timeDirect m near.r far.r b ∈
        integrate A (timeBetweenG A M2 (Ivl.new lo hi)) done stuck near far := by
  have hn0 : 0 < near.r := by linarith
  have hc := (sweepDirect_cont hn0 h3 hnf.le (h0.trans hlh.le) hedge).mono
    (Icc_subset_Icc_left h0)
  obtain ⟨b, hb, hs⟩ := crossing (rising := True) hlh.le hc ⟨fun _ => h1, fun h => absurd trivial h⟩
    ⟨fun h => absurd trivial h, fun _ => h2⟩
  have hb0 := h0.trans hb.1
  have hbe : b ^ 2 < edgeSq m near.r := lt_of_le_of_lt (by have := hb.2; gcongr) hedge
  have hB := mem_new_ends hlo.1 hhi.1 hb
  refine ⟨b, hb0, hbe, hs, fun b' h h' hs' => ?_, hB, ?_, ?_⟩
  · exact (sweepDirect_strictMono hn0 h3 hnf).injOn ⟨h, h'⟩ ⟨hb0, hbe⟩ (hs'.trans hs.symm)
  · rw [← hs]; exact sweepBetween_mem hn hf hnf.le hm h3 hM2 hB hbe
  · exact timeBetween_mem hn hf hnf.le hm h3 hM2 hB hbe

/-! ### Whole ticks -/

/-- `ceil_scaled` for a float `x ≥ 0` and `f` ticks per second, with `N` 64-bit limbs: significand and
exponent from the bits, then a shift one way or a rounded-up division the other. -/
def ceilScaled (N : ℕ) (x : Fl) (f : ℕ) : Option ℕ :=
  if x.n = 0 then some 0
  else
    let mant := if x.n / 2 ^ 52 = 0 then x.n % 2 ^ 52 else x.n % 2 ^ 52 + 2 ^ 52
    let prod := mant * f
    if 1075 ≤ x.n / 2 ^ 52 then
      if 64 * N < Nat.size prod + (x.n / 2 ^ 52 - 1075) then none
      else some (prod * 2 ^ (x.n / 2 ^ 52 - 1075))
    else
      let sh := if x.n / 2 ^ 52 = 0 then 1074 else 1075 - x.n / 2 ^ 52
      let q := if 128 ≤ sh then 1 else (prod + 2 ^ sh - 1) / 2 ^ sh
      if q < 2 ^ (64 * N) then some q else none

lemma ceil_div_pow {p s : ℕ} : ⌈(p : ℝ) * (2 ^ s)⁻¹⌉₊ = (p + 2 ^ s - 1) / 2 ^ s := by
  have hs : 0 < 2 ^ s := by positivity
  have hs' : (0 : ℝ) < 2 ^ s := by positivity
  apply le_antisymm
  · rw [Nat.ceil_le, ← div_eq_mul_inv, div_le_iff₀ hs']
    have : p ≤ (p + 2 ^ s - 1) / 2 ^ s * 2 ^ s := by
      have h1 := Nat.div_add_mod (p + 2 ^ s - 1) (2 ^ s)
      have h2 := Nat.mod_lt (p + 2 ^ s - 1) hs
      rw [mul_comm] at h1; omega
    exact_mod_cast this
  · rw [Nat.div_le_iff_le_mul_add_pred hs]
    have h := Nat.le_ceil ((p : ℝ) * (2 ^ s)⁻¹)
    rw [← div_eq_mul_inv, div_le_iff₀ hs'] at h
    have h' : p ≤ ⌈(p : ℝ) / 2 ^ s⌉₊ * 2 ^ s := by exact_mod_cast h
    rw [← div_eq_mul_inv, mul_comm]; omega

/-- **`ceil_scaled` is `⌈x f⌉`**, or `None` exactly when that does not fit. -/
theorem ceilScaled_spec {N : ℕ} {x : Fl} (hx : x.fin) (h0 : 0 ≤ x.r) {f : ℕ}
    (hf0 : 0 < f) (hf : f < 2 ^ 64) :
    ceilScaled N x f = if ⌈x.r * f⌉₊ < 2 ^ (64 * N) then some ⌈x.r * f⌉₊ else none := by
  rcases x with ⟨s, n⟩
  have hn : n < 2047 * 2 ^ 52 := by have : n < INF := hx; rwa [INF] at this
  unfold ceilScaled
  simp only
  split
  · rename_i h; subst h; simp [r, units_zero]
  rename_i hn0
  obtain rfl : s = false := by
    have hk := not_lt.1 (fun h => h0.not_gt ((r_neg_iff hx).2 h))
    cases s
    · rfl
    · simp only [key, ite_true] at hk; omega
  -- the value as significand times a power of two
  have hval : ∀ {mant e : ℕ}, units n = mant * 2 ^ e →
      (⟨false, n⟩ : Fl).r * f = ((mant * f : ℕ) : ℝ) * (2 ^ e * ulp0) := fun h => by
    simp only [r, h, Bool.false_eq_true, ite_false]; push_cast; ring
  have hmod : n % 2 ^ 52 < 2 ^ 52 := Nat.mod_lt _ (by positivity)
  split
  · -- whole number of grid units
    rename_i hb
    have hb0 : ¬ n / 2 ^ 52 = 0 := by omega
    rw [ite_eq_right hb0]
    have hu : units n = (n % 2 ^ 52 + 2 ^ 52) * 2 ^ (n / 2 ^ 52 - 1) := by
      unfold units; rw [ite_eq_right (by omega), Nat.add_comm (2 ^ 52)]
    rw [hval hu]
    generalize hP : (n % 2 ^ 52 + 2 ^ 52) * f = P
    have hP0 : 0 < P := by rw [← hP]; positivity
    obtain ⟨e, he⟩ : ∃ e, n / 2 ^ 52 = 1075 + e := ⟨n / 2 ^ 52 - 1075, by omega⟩
    have hz : (2 : ℝ) ^ (n / 2 ^ 52 - 1) * ulp0 = 2 ^ e := by
      rw [show n / 2 ^ 52 - 1 = e + 1074 by omega, pow_add, mul_assoc,
        two_pow_ulp0 (e := 1074) (k := 0) (by norm_num)]; simp
    have hc : ⌈(P : ℝ) * (2 ^ (n / 2 ^ 52 - 1) * ulp0)⌉₊ = P * 2 ^ e := by
      rw [hz, show (P : ℝ) * 2 ^ e = ((P * 2 ^ e : ℕ) : ℝ) by push_cast; ring, Nat.ceil_natCast]
    rw [hc, show n / 2 ^ 52 - 1075 = e by omega]
    have hsz : 64 * N < Nat.size P + e ↔ ¬ P * 2 ^ e < 2 ^ (64 * N) := by
      rw [not_lt]
      constructor
      · intro h
        rcases Nat.lt_or_ge (64 * N) e with h' | h'
        · calc 2 ^ (64 * N) ≤ 2 ^ e := Nat.pow_le_pow_right (by norm_num) h'.le
            _ ≤ P * 2 ^ e := Nat.le_mul_of_pos_left _ hP0
        · have : 2 ^ (64 * N - e) ≤ P := Nat.lt_size.1 (by omega)
          calc 2 ^ (64 * N) = 2 ^ (64 * N - e) * 2 ^ e := by rw [← pow_add]; congr 1; omega
            _ ≤ P * 2 ^ e := Nat.mul_le_mul_right _ this
      · intro h
        by_contra hc'
        have h1 : Nat.size P ≤ 64 * N - e := by omega
        have h2 := Nat.size_le.1 h1
        have h3 : e ≤ 64 * N := by omega
        have : P * 2 ^ e < 2 ^ (64 * N) := by
          calc P * 2 ^ e < 2 ^ (64 * N - e) * 2 ^ e := Nat.mul_lt_mul_of_pos_right h2 (by positivity)
            _ = 2 ^ (64 * N) := by rw [← pow_add]; congr 1; omega
        omega
    by_cases h : P * 2 ^ e < 2 ^ (64 * N)
    · rw [ite_eq_right (by rw [hsz]; exact not_not.2 h), ite_eq_left h]
    · rw [ite_eq_left (hsz.2 h), ite_eq_right h]
  · rename_i hb
    -- a fraction: divide, rounding up
    generalize hsh : (if n / 2 ^ 52 = 0 then 1074 else 1075 - n / 2 ^ 52) = sh
    generalize hmt : (if n / 2 ^ 52 = 0 then n % 2 ^ 52 else n % 2 ^ 52 + 2 ^ 52) = mant
    have hmant : 0 < mant ∧ mant < 2 ^ 53 := by
      rw [← hmt]; split <;> omega
    have hr : (⟨false, n⟩ : Fl).r * f = ((mant * f : ℕ) : ℝ) * (2 ^ sh)⁻¹ := by
      by_cases h : n / 2 ^ 52 = 0
      · rw [ite_eq_left h] at hsh hmt
        have hu : units n = mant * 2 ^ 0 := by unfold units; rw [ite_eq_left (by omega)]; omega
        rw [hval hu, two_pow_ulp0 (k := sh) (by omega)]
      · rw [ite_eq_right h] at hsh hmt
        have hu : units n = mant * 2 ^ (n / 2 ^ 52 - 1) := by
          unfold units; rw [ite_eq_right (by omega), ← hmt, Nat.add_comm (2 ^ 52)]
        rw [hval hu, two_pow_ulp0 (k := sh) (by omega)]
    have hq : (if 128 ≤ sh then 1 else (mant * f + 2 ^ sh - 1) / 2 ^ sh) =
        ⌈(⟨false, n⟩ : Fl).r * f⌉₊ := by
      rw [hr, ceil_div_pow]
      split
      · rename_i h
        have h1 : mant * f ≤ 2 ^ sh := by
          calc mant * f ≤ 2 ^ 53 * 2 ^ 64 := Nat.mul_le_mul hmant.2.le hf.le
            _ ≤ 2 ^ 128 := by norm_num
            _ ≤ 2 ^ sh := Nat.pow_le_pow_right (by norm_num) h
        have h2 : 0 < mant * f := Nat.mul_pos hmant.1 hf0
        have h3 : 0 < 2 ^ sh := by positivity
        symm
        rw [Nat.div_eq_iff h3]; omega
      · rfl
    rw [hq]

/-- `Arrival`. -/
inductive Verdict
  /-- the tick is certainly at or after the arrival -/
  | arrived
  /-- the tick is certainly before the arrival -/
  | notYet
  /-- a tick boundary lies inside the enclosure -/
  | undecided

open Classical in
/-- `arrival`: `c` metres per second, `f` ticks per second, stamps in whole ticks. -/
noncomputable def arrival (N c f : ℕ) (time : Ivl) (emitted now : ℤ) : Verdict :=
  if ¬ (time.lo.fin ∧ time.hi.fin) ∨ time.lo.val < 0 then .undecided
  else if now < emitted then .notYet
  else
    let n := (now - emitted).natAbs * c
    match (if n < 2 ^ (64 * N) then some n else none), ceilScaled N time.hi f,
      ceilScaled N time.lo f with
    | none, some _, _ => .arrived
    | none, none, _ => .undecided
    | some n, some k, lo =>
      if k ≤ n then .arrived else match lo with
        | none => .notYet
        | some k' => if n < k' then .notYet else .undecided
    | some _, none, none => .notYet
    | some n, none, some k' => if n < k' then .notYet else .undecided

/-- **The decision is right.** `T = c Δt` in metres is any number in the enclosure; `n` ticks after emission
light has gone `n c/f` metres, so it has arrived iff `T f ≤ n c`. -/
theorem arrival_sound {N c f : ℕ} (hc : 0 < c) (hf0 : 0 < f) (hf : f < 2 ^ 64) {time : Ivl} {T : ℝ}
    (hT : T ∈ time) (emitted now : ℤ) :
    (arrival N c f time emitted now = .arrived → T * f ≤ ((now - emitted : ℤ) : ℝ) * c) ∧
      (arrival N c f time emitted now = .notYet → ((now - emitted : ℤ) : ℝ) * c < T * f) := by
  unfold arrival
  split
  · simp
  rename_i h0
  push Not at h0
  obtain ⟨⟨hlo, hhi⟩, hpos⟩ := h0
  have hfr : (0 : ℝ) < f := by exact_mod_cast hf0
  have h1 : time.lo.r ≤ T := by
    have := hT.2.2.1; rwa [val_of_fin hlo, EReal.coe_le_coe_iff] at this
  have h2 : T ≤ time.hi.r := by
    have := hT.2.2.2; rwa [val_of_fin hhi, EReal.coe_le_coe_iff] at this
  have h3 : 0 ≤ time.lo.r := by rw [val_of_fin hlo] at hpos; exact_mod_cast hpos
  have h4 := h1.trans h2
  have hTf : 0 ≤ T * f := mul_nonneg (h3.trans h1) hfr.le
  -- the two whole-number thresholds
  have khi : T * f ≤ ⌈time.hi.r * f⌉₊ :=
    (mul_le_mul_of_nonneg_right h2 hfr.le).trans (Nat.le_ceil _)
  have klo : ∀ n : ℕ, n < ⌈time.lo.r * f⌉₊ → (n : ℝ) < T * f := fun n hn =>
    (Nat.lt_ceil.1 hn).trans_le (mul_le_mul_of_nonneg_right h1 hfr.le)
  by_cases hc0 : now < emitted
  · rw [ite_eq_left hc0]
    refine ⟨by simp, fun _ => ?_⟩
    have hd : ((now - emitted : ℤ) : ℝ) < 0 := by exact_mod_cast sub_neg.2 hc0
    have : (0 : ℝ) < c := by exact_mod_cast hc
    nlinarith
  rw [ite_eq_right hc0]
  have hn : (((now - emitted).natAbs * c : ℕ) : ℝ) = ((now - emitted : ℤ) : ℝ) * c := by
    have h5 : (((now - emitted).natAbs : ℕ) : ℤ) = now - emitted := Int.natAbs_of_nonneg (by omega)
    have h6 : (((now - emitted).natAbs : ℕ) : ℝ) = ((now - emitted : ℤ) : ℝ) := 
      (Int.cast_natCast _).symm.trans (congrArg (Int.cast : ℤ → ℝ) h5)
    rw [Nat.cast_mul, h6]
  rw [← hn, ceilScaled_spec hhi (h3.trans h4) hf0 hf, ceilScaled_spec hlo h3 hf0 hf]
  generalize (now - emitted).natAbs * c = n
  generalize ⌈time.hi.r * f⌉₊ = K at khi
  generalize ⌈time.lo.r * f⌉₊ = K' at klo
  dsimp only
  have use1 : K ≤ n → T * f ≤ (n : ℝ) := fun h => khi.trans (by exact_mod_cast h)
  by_cases a1 : n < 2 ^ (64 * N) <;> by_cases a2 : K < 2 ^ (64 * N) <;>
    by_cases a3 : K' < 2 ^ (64 * N) <;> by_cases a4 : K ≤ n <;> by_cases a5 : n < K' <;>
    simp only [a1, a2, a3, a4, a5, ite_true, ite_false, reduceCtorEq, false_imp_iff, true_imp_iff,
      and_true, true_and] <;>
    first
      | exact use1 (by omega)
      | exact klo n (by omega)

end GRKitChecks.CertifiedArrival
