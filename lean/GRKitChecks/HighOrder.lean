/-
Copyright (c) 2026 Tony Yan.
-/

/-!
# DOP853: every order condition of the stored table

`grkit-metric/src/dop853.rs` holds the pair of order 8(5,3) of Dormand and Prince as decimals, rounded from the 30-digit values.
So its order conditions hold only nearly, and what can be proved is how nearly. A method has order `p` when for every rooted tree
`t` of at most `p` vertices `Σ bᵢ Φᵢ(t) = 1/γ(t)` (Butcher; Hairer, Nørsett and Wanner, *Solving ODEs I*, §II.2): 200 conditions
for order 8, of which the kit's own test forms the 36 that are quadratures or once nested.

`order8`: on the numbers in the source, taken as the decimals they are written as, every one holds to `5 × 10⁻¹⁶`. `error5`, `error3`:
the two rows that estimate the error vanish on all trees up to order 5 and order 3, to `3 × 10⁻¹⁶` and `10⁻¹⁵`, and `estimates` says
that neither vanishes at the next order, nor is the method of order 9. Everything is whole numbers, checked by Lean's kernel.

Not proved: Butcher's theorem, the step control, and rounding of the decimals to binary64 (which moves each by at most one part in
`10¹⁶` again).
-/

namespace GRKitChecks.HighOrder

/-- A row of the table: stage and coefficient, in units of `10⁻¹⁸`, which makes every one of them whole. -/
abbrev Row := List (Nat × Int)

/-- The unit. -/
def one : Int := 10 ^ 18

/-- `A`: stages 2 to 13. -/
def A : List Row := [
  [(0, 52600151958767730)],
  [(0, 19725056984537900), (1, 59175170953613700)],
  [(0, 29587585476806850), (2, 88762756430420540)],
  [(0, 241365134159266700), (2, -884549479328286100), (3, 924834003261792000)],
  [(0, 37037037037037035), (3, 170828608729473860), (4, 125467687566822420)],
  [(0, 37109375000000000), (3, 170252211019544050), (4, 60216538980455960), (5, -17578125000000000)],
  [(0, 37092000118504790), (3, 170383925712239980), (4, 107262030446373280), (5, -15319437748624402),
   (6, 8273789163814023)],
  [(0, 624110958716075700), (3, -3360892629446941400), (4, -868219346841726000), (5, 27592099699446710000),
   (6, 20154067550477894000), (7, -43489884181069960000)],
  [(0, 477662536438264340), (3, -2488114619971667700), (4, -590290826836843000), (5, 21230051448181193000),
   (6, 15279233632882423000), (7, -33288210968984860000), (8, -20331201708508627)],
  [(0, -937142430085987300), (3, 5186372428844064000), (4, 1091437348996729500), (5, -8149787010746927000),
   (6, -18520065659996960000), (7, 22739487099350505000), (8, 2493605552679652300), (9, -3046764471898219600)],
  [(0, 2273310147516538000), (3, -10534495466737250000), (4, -2000872058224862500), (5, -17958931863118800000),
   (6, 27948884529419960000), (7, -2858998277135023500), (8, -8872856933530630000), (9, 12360567175794303000),
   (10, 643392746015763600)],
  [(0, 54293734116568765), (5, 4450312892752409000), (6, 1891517899314500300), (7, -5801203960010585000),
   (8, 311164366957819900), (9, -152160949662516100), (10, 201365400804030340), (11, 44710615727772590)]]

/-- `E5`. -/
def E5 : Row :=
  [(0, 13120044994194880), (5, -1225156446376204400), (6, -495758949657250200), (7, 1664377182454986400),
   (8, -350328848749973660), (9, 334179118713017500), (10, 81923206485115710), (11, -22355307863886294)]

/-- `E3`. -/
def E3 : Row :=
  [(0, -189800754072407620), (5, 4450312892752409000), (6, 1891517899314500300), (7, -5801203960010585000),
   (8, -422682321323791970), (9, -152160949662516100), (10, 201365400804030340), (11, 22651792198360825)]

/-- `b`, the weights of the propagated solution: the last row, so its last stage is `f` at the new point. -/
def b : Row := A.getLast!

/-- Rooted trees, by Butcher's product: `graft u v` hangs `v` on the root of `u`. Every rooted tree arises, most in several ways. -/
inductive Tree
  | dot
  | graft (u v : Tree)
  deriving DecidableEq

namespace Tree

/-- The number of vertices. -/
def order : Tree → Nat
  | dot => 1
  | graft u v => u.order + v.order

/-- `γ(t)` is the order times the `γ` of the branches at the root; this is their product. -/
def branches : Tree → Nat
  | dot => 1
  | graft u v => u.branches * (v.order * v.branches)

/-- `γ(t)`. -/
def density (t : Tree) : Nat := t.order * t.branches

/-- All products with `n` vertices, by recursion on a bound `k ≥ n`. -/
def upTo : Nat → Nat → List Tree
  | 0, _ => []
  | k + 1, n => (if n = 1 then [dot] else []) ++
      (List.range n).flatMap fun i => (upTo k i).flatMap fun u => (upTo k (n - i)).map (graft u)

theorem order_pos : ∀ t : Tree, 0 < t.order
  | dot => Nat.one_pos
  | graft u _ => Nat.add_pos_left u.order_pos _

/-- Nothing is left out. -/
theorem mem_upTo : ∀ (k : Nat) (t : Tree), t.order ≤ k → t ∈ upTo k t.order
  | 0, t, h => absurd h (Nat.not_le.mpr t.order_pos)
  | k + 1, dot, _ => by simp [upTo, order]
  | k + 1, graft u v, h => by
    have hu := u.order_pos
    have hv := v.order_pos
    simp only [order] at h
    simp only [upTo, order, List.mem_append, List.mem_flatMap, List.mem_map, List.mem_range]
    refine Or.inr ⟨u.order, by omega, u, mem_upTo k u (by omega), v, ?_, rfl⟩
    rw [Nat.add_sub_cancel_left]
    exact mem_upTo k v (by omega)

end Tree

/-- `Σ wⱼ xⱼ` over a row; `x` lists the stages in order. -/
def Row.dot (w : Row) (x : List Int) : Int := w.foldl (fun s p => s + p.2 * x.getD p.1 0) 0

/-- `Φᵢ(t)` for the 13 stages, in units of `10^(-18 (|t| - 1))`: 1 for a vertex alone, and for `graft u v` the product of `Φ(u)`
with `A Φ(v)`. The nodes `c = A 1` are those of the autonomous form. -/
def weights : Tree → List Int
  | .dot => List.replicate 13 1
  | .graft u v => let y := weights v
    List.zipWith (· * ·) (weights u) (0 :: A.map (Row.dot · y))

/-- `|Σ wᵢ Φᵢ(t) − z/γ(t)| ≤ m × 10⁻¹⁶`, times `γ(t) × 10^(18 |t|)`. -/
def Near (w : Row) (z : Int) (m : Nat) (t : Tree) : Prop :=
  (t.density * Row.dot w (weights t) - z * one ^ t.order).natAbs * 10 ^ 16 ≤ m * t.density * (one ^ t.order).natAbs

instance (w z m t) : Decidable (Near w z m t) := by unfold Near; infer_instance

/-- The method is explicit: each stage uses only earlier ones. -/
theorem explicit : ∀ p ∈ A.zipIdx, ∀ q ∈ p.1, q.1 ≤ p.2 := by decide +kernel

/-- **All conditions up to order 8**, on the coefficients as stored. -/
theorem order8 (t : Tree) (h : t.order ≤ 8) : Near b 1 5 t := by
  have all : ∀ n ∈ List.range 9, ∀ t ∈ Tree.upTo 8 n, Near b 1 5 t := by decide +kernel
  exact all _ (List.mem_range.mpr (by omega)) t (Tree.mem_upTo 8 t h)

/-- The row for the order-5 error is blind to everything up to order 5 … -/
theorem error5 (t : Tree) (h : t.order ≤ 5) : Near E5 0 3 t := by
  have all : ∀ n ∈ List.range 6, ∀ t ∈ Tree.upTo 5 n, Near E5 0 3 t := by decide +kernel
  exact all _ (List.mem_range.mpr (by omega)) t (Tree.mem_upTo 5 t h)

/-- … and the one for the order-3 error to everything up to order 3. -/
theorem error3 (t : Tree) (h : t.order ≤ 3) : Near E3 0 10 t := by
  have all : ∀ n ∈ List.range 4, ∀ t ∈ Tree.upTo 3 n, Near E3 0 10 t := by decide +kernel
  exact all _ (List.mem_range.mpr (by omega)) t (Tree.mem_upTo 3 t h)

/-- At the next order all three see something: an error of `10⁻⁵` and more, 10 orders above the bounds here. -/
theorem estimates : (∃ t ∈ Tree.upTo 6 6, ¬ Near E5 0 (10 ^ 11) t) ∧ (∃ t ∈ Tree.upTo 4 4, ¬ Near E3 0 (10 ^ 11) t) ∧
    ∃ t ∈ Tree.upTo 9 9, ¬ Near b 1 (10 ^ 11) t := by decide +kernel

end GRKitChecks.HighOrder
