# Number types and coordinates for GRKit: what to store, what to decide exactly

Date: 17 Dec 2026. Status: research for Tony to decide; nothing here is settled or built.
Asked by Tony (17 Dec 2026): "before further work goes into GRKit, can we investigate possible datatypes?
ie how to keep track of ridiculus precise small space and time scale across time much longer than age of
universe. btw GR might add many complications, espically if we allow things like wormhole or alcubierre?"
Also: "for the GRKit are we using the same U318-1024 method?" Answer: no. GRKit on `claude/dev` is plain
`f64` (with dual numbers for derivatives); SRKit's exact integer clocks (`Timestamp<N>`, 384 to 1,024 bits) and
grid (`GridVec`, `i128`) are not used anywhere in GRKit yet.

Checks are in `checks/` (Python 3 + mpmath 1.4.1, run with `python3 -I checks/eN_*.py`). Each claim below is
marked **tested** (a check here reproduces it), **literature** (a published result I did not re-derive here),
or **inferred** (argued, not tested).

## 1. The principle SRKit already uses, and why it has to change shape in GR

SRKit splits the work the way computational geometry does: *inexact constructions, exact predicates*.
Positions and worldlines are computed in floating point; then endpoints are rounded to an integer grid and
integer ticks, and the question "has the signal arrived by tick n?" is the integer inequality

    (c·Δt)² ≥ k·|Δx|²        (all integers, c = 299,792,458 m/s exactly)

which is decided with no rounding at all. Two facts make this work, and GR removes both:

1. **The predicate is a polynomial with integer coefficients.** In flat spacetime light travels on straight
   lines, so arrival is algebraic in the inputs. In GR, arrival is the solution of the geodesic equation: in
   Schwarzschild it involves a logarithm (radial light) or elliptic integrals (general rays); in Kerr, elliptic
   integrals in Mino time; in a general metric (Alcubierre, arbitrary wormholes) an ODE with no closed form. A
   transcendental number cannot be compared with an integer tick by finitely many integer operations, so
   *exact* predicates are replaced by *certified* ones: compute an enclosure [lo, hi] guaranteed to contain
   the true arrival time; if it lies on one side of the tick, the answer is proven; if it straddles, raise
   the precision and repeat (§4).
2. **There is a global inertial time.** Every SR observer's ticks map to the global t by an algebraic Lorentz
   factor. In GR there is in general no preferred time; horizons make the static (Killing) time infinite for
   infalling bodies; closed timelike curves (CTCs) can destroy any global time at all (§6).

So "the same U384–1024 method" carries over to GR for *storage and scheduling* (integers are still the right
way to hold "when" and "where"), but not for *deciding*: the decision becomes "certify, then compare".

## 2. How much range is really needed (check E1, tested)

A fixed-point integer needs ⌈log₂(range/resolution)⌉ bits per coordinate (one more for a sign).

| range / resolution | bits |
|---|---|
| age of universe (13.8 Gyr) / Planck time | 203 |
| 10¹⁰⁰ yr / Planck time | **501** |
| 10¹⁰⁰ yr / 1 ns | 388 |
| 10¹⁰⁰ yr / 1 ms | 368 |
| 10¹⁰⁰⁰ yr / Planck time | 3,491 |
| observable-universe radius / Planck length | 205 |
| light travel over 10¹⁰⁰ yr / Planck length | **501** |
| Milky Way (10²¹ m) / Planck length | 186 |
| 100 m warp bubble / Planck-thick wall | 123 |

So Tony's literal question has a small answer: **512-bit integers hold Planck resolution out to 2.3×10¹⁰³
years, in time and (because c = 1 in Planck units) in light-travel distance.** SRKit's `Time512` at a
Planck tick reaches 2.3e103 yr; `Time1024` at a Planck tick reaches 3.1e257 yr. Storage is not the hard part.

What is hard is everything that is *not* storage:

- **Floats cannot hold absolute times.** f64 has 53 bits: at t = 10¹⁰⁰ yr (3e107 s) one unit in the last place
  is ~1e91 s. Any absolute time or position in a float is a bug at these spans; floats are only for
  differences from a nearby integer origin (SRKit's `MAX_LOCAL_MILLIS = 2⁵³` rule already says this).
- **Expansion is exponential, not polynomial.** With a cosmological constant, proper distances grow as
  e^{H_Λ t}, 1/H_Λ = 17.4 Gyr. Over 10¹⁰⁰ yr that is 5.7×10⁸⁹ e-folds: writing a proper distance needs ~8×10⁸⁹
  bits, and even its *binary exponent* needs a ~300-bit integer, beyond MPFR's maximum exponent (2⁶²). No
  positional number type survives this. (tested, E1)
- **But comoving coordinates with conformal time are bounded.** In flat ΛCDM (Planck 2018 parameters) the whole
  infinite future adds only a finite comoving distance, the event horizon, **16.6 Gly** (the whole past adds the
  particle horizon, 46.2 Gly). Anything not inside that today can never be reached or seen, ever. So in an
  expanding universe the natural coordinates *compactify* the future, and a few hundred bits are plenty; the
  causal structure itself caps the needed range. (tested, E2) Kottler (Schwarzschild–de Sitter), which GRKit
  already has, has the same cosmological horizon.

## 3. How fast precision is *used up* (the real budget)

Storage bits are fixed; what drains them is evolution. Three regimes, which give the whole budget:

    bits needed ≈ log₂(range/resolution)                 (static, §2)
                + log₂(t / T_orbit)                       (integrable motion: secular phase drift)
                + λ t / ln 2                              (chaotic motion: Lyapunov exponent λ)

- **Integrable motion** (any geodesic of Schwarzschild, Kerr, Kerr–Newman: they have enough constants of
  motion, E, L_z and Carter's Q): the orbit is a closed form in the constants and a phase. An error ε in a
  frequency gives a phase error ε·ω·t, so the bits needed grow only *logarithmically* in time: 10¹⁰⁰ orbits
  cost 333 bits on top of the phase resolution. **Nothing needs to be step-integrated across eons**: evaluate
  the closed form at the target time. (inferred from the standard integrability results; GRKit's Kerr code
  already separates the Carter constant.)
- **Near the photon sphere** precision is spent at a fixed rate per winding. The exact Schwarzschild bend for
  b = b_c(1 + δ) obeys α = −ln δ + b̄ with b̄ = ln[216(7 − 4√3)] − π = −0.400230 (Bozza's strong-deflection constant) to
  within 1e-9 for δ ≤ 1e-10 (below that the residual is at the 12-digit print limit). So one more winding (α += 2π) needs δ smaller by e^{2π} = 535:
  **every photon-sphere winding costs 9.06 bits** of the impact parameter. (tested, E3, 60 digits) Physically
  this is the Lyapunov exponent of the unstable circular photon orbit, and it is why each higher-order Einstein
  ring is e^{−2π} ≈ 1/535 as bright. A game drawing k image orders spends ~9k bits on them.
- **Chaotic motion** (generic N-body, a geodesic in a perturbed or non-integrable metric) spends bits
  *linearly* in time. Over 10¹⁰⁰ years no representation can follow the true orbit. The honest goal there is
  *determinism*, not truth: every machine computes the same reproducible pseudo-orbit (shadowing theory says,
  for well-behaved hyperbolic systems, a true orbit stays nearby; literature, not checked here).

## 4. Deciding exactly anyway: certified comparisons

**Check E6 (tested).** Radial light in Schwarzschild from r₁ = 3M to r₂ (an exact rational, chosen so the true
Killing-time travel exceeds tick N = 1000 by 2e-31): f64 says "arrived" (wrong). Interval arithmetic with
outward rounding straddles the tick at 53, 64, 80 and 100 bits and **certifies "not arrived" at 128 bits**.

Three properties make this a sound replacement for SRKit's exact predicate:

1. **A certified decision is machine-independent by construction.** If two machines each certify, both equal
   the truth, so they agree, whatever library, rounding of radii, CPU or GPU produced the enclosure. Only the
   *uncertified* cases need a fixed rule, and only that rule has to be bit-reproducible.
2. **Rounding must be one-sided, or rounding creates faster-than-light signals.** Check E4 (tested): relay a
   signal through stations 0.4 ticks of light-time apart, each re-emitting on receipt. Rounding arrivals to the
   nearest tick makes every hop 0 ticks, so 1,000 hops (400 ticks of light) arrive at tick 0. Rounding up
   ("arrived by n" only when the arrival is certainly ≤ n) makes the simulated causal relation a *subset* of the
   true one: composition can never beat light; it can only be late, by up to one tick per hop (1,000 hops take
   1,000 ticks instead of 400), so ticks must be short compared with hop times. SRKit's integer inequality is
   already this rule; GR must keep it explicitly.
3. **Termination.** For radial Schwarzschild light the refinement provably ends: Δt is a rational plus 2M·ln q
   with q a rational ≠ 1, and ln q is transcendental (Lindemann), so Δt is never exactly a tick. For Kerr's
   elliptic integrals no such theorem is known (inferred), so an implementation needs a precision cap
   (say 512 bits) and a tie rule at the cap, e.g. "decide on the correctly rounded value at the cap, rounded up".

Cost (inferred, no benchmark; Tony has said enough benchmarks): an interval/ball operation is 2–4× the point
operation at the same precision; most decisions certify at 53 bits, so the expensive path is rare. Escalation
schedule 53 → 128 → 256 → cap.

## 5. Candidate representations

| type | range | exact? | determinism across machines | GPU | cost | role |
|---|---|---|---|---|---|---|
| fixed-width integer (bnum `BUint<N>`, SRKit) | fixed, 2^N | add/sub/mul exact | bit-identical everywhere | yes, u32 limbs (SRKit's WGSL clocks already byte-identical on M5 Max Metal) | O(N²) mul | storage, ticks, grid, decisions |
| variable bigint (num-bigint, GMP) | unbounded | exact | identical | no (heap) | slower, allocates | offline, rare |
| f64 | 1e±308, 53-bit mantissa | no | identical for + − × ÷ √ if no FMA contraction and same libm; transcendentals only with the same implementation (SRKit uses pure-Rust libm) | **Metal has no `double`; core WGSL has no f64** (from the specs, not tested here) | 1 | local constructions, rendering |
| f32 | 1e±38, 24-bit | no | GPU fast-math differs per vendor | yes | 1 | rendering only |
| double-double / quad-double | f64 range, 106 / 212 bits | no | deterministic only with FMA either always or never | float-float (two f32, ~48 bits) on GPU | 10–20× / 50–100× (literature) | mid-precision without bigints |
| MPFR (via `rug`, LGPL, C) | exponent to ±2⁶² bits | no, but every op incl. transcendentals is correctly rounded | **bit-identical by specification** | no | 10–100× f64 at 128 bits (inferred) | the tie rule at the cap |
| Arb / FLINT ball arithmetic (C, LGPL) | as MPFR | certified enclosures | certified answers identical; radii may differ by version | no | ~2× MPFR | certified predicates; has certified Carlson elliptic integrals |
| `inari` (Rust, f64 intervals, IEEE 1788) | f64 | certified | yes | no | 2–4× f64 | the first, 53-bit pass |
| exact rationals | unbounded | field ops exact; no √, no log | identical | no | **explodes**: E5 (tested) shows bits doubling every step for a degree-2 force (Hénon–Heiles leapfrog: 75 → 194,448 bits in 12 steps) and growing linearly for a linear one | algebraic checks only |
| level-index / logarithmic | super-exponential (e^e^…) | no | as underlying float | possible | moderate | only if proper distances under expansion must be shown |
| hierarchical: integer cell + local f64 offset ("floating origin") | integer × local | cell changes exact in flat space | yes | yes (offset relative to camera) | ~1 | how state should be held |
| atlas of charts: (chart id, cell, local coords) + transition maps | anything a manifold needs | transitions transcendental in GR (e.g. Schwarzschild t → Eddington–Finkelstein v = t + r + 2M ln|r/2M − 1|) | needs certified transitions | local parts yes | moderate | GR state |

Two observations decide the table:

- **On the GPU, integers are the only exact and portable type.** No f64 on Apple GPUs or in WGSL, vendor
  fast-math for transcendentals, and no per-operation directed rounding. So the GPU does constructions and
  drawing in f32/float-float relative to a camera, and any decision that must be bit-identical runs on integers
  (as SRKit's GPU clocks do) or on the CPU. A GPU *interval* can be emulated by widening each result by one ulp
  (conservative, portable), but its decisions are only safe when they certify; ties go to the CPU.
- **Carry state across charts by invariants, not coordinates.** A geodesic's E, L_z, Q and rest mass are the
  same in every chart. Transition maps in GR are transcendental, so converting coordinates chart-to-chart loses
  bits each time; converting invariants loses nothing. (inferred)

## 6. What GR adds, case by case

**No global time.** A spacetime has a global time function (a function increasing along every future causal
curve) iff it is stably causal, and a Cauchy time function iff it is globally hyperbolic (Hawking 1968;
Geroch 1970; Bernal–Sánchez 2003–05: literature). When one exists, its integer ticks are the *server clock*:
the order in which the simulation processes events, compatible with every causal relation. Each body also
keeps its own **proper-time ticks**, which are invariant (chart-free) and are what its clock face shows.

**Horizons.** Schwarzschild/Kerr Killing time t is a good time function outside the horizon, but along an
infalling worldline t → ∞ at the horizon while proper time stays finite (r* = r + 2M ln|r/2M − 1| → −∞;
standard). A Killing-time `Timestamp` therefore cannot represent the crossing. Use a horizon-penetrating time:
ingoing Eddington–Finkelstein v = t + r* (on which ingoing radial light is v = constant, so its "arrival" is an
equality of v), Kerr–Schild time (GRKit already has `kerr_schild.rs`) or Painlevé–Gullstrand. An outside
observer receives the last signal emitted before crossing at a finite but logarithmically late tick, and the
signal emitted *at* the horizon never; "never" must be a value (`Option<Tick>` / ∞), not a huge integer.

**Ergoregions.** Inside Kerr's ergoregion the Killing vector ∂_t is spacelike (nobody can hover), but
g^{tt} < 0 still holds wherever Δ > 0, so the t = const slices stay spacelike and t is still a valid time
function there. It is a UI issue ("no static observer"), not a number-type issue. Derivation: in
Boyer–Lindquist g^{tt} = −[(r² + a²)² − a²Δ sin²θ]/(ΣΔ), and Δ = r² − 2Mr + a² < r² + a² for r > 0, so the bracket exceeds
(r² + a²)² − a²(r² + a²) = r²(r² + a²) ≥ 0; hence g^{tt} < 0 for Δ > 0. (derived, not yet a GRKit test)

**Multiple images.** In curved space an emission event is seen several times, along several null geodesics
(direct, around the far side, each extra winding). "Who saw what when" becomes a set of (image order, arrival
tick, brightness); orders beyond k are dropped (each costs ~9 bits and is 535× dimmer, §3).

**Wormholes.** A wormhole between two places in one universe makes space multiply connected: a position is
(chart or side, coordinates), and the mouths are identified by an isometry plus a time shift Δτ. Two mouths a
distance D apart (outside path) with time shift Δτ admit a closed null curve exactly when c·Δτ ≥ D: go back
Δτ through the throat, return outside in D/c (Morris–Thorne–Yurtsever 1988: literature; the inequality is the
flat-ambient, short-throat derivation). **With mouths on the integer grid and Δτ in integer ticks, that is
SRKit's own arrival predicate, decided exactly.** Moving one mouth at high speed accumulates Δτ by time
dilation, which is how a time machine forms; the game can check the inequality each tick. Hawking's chronology
protection conjecture (1992) says quantum effects destroy the wormhole as the inequality is approached
(literature), which gives a physically motivated, deterministic rule: the wormhole collapses at the tick the
inequality would first hold. The Ellis wormhole in GRKit is a single throat between two asymptotic regions and
cannot form a time machine by itself.

**Alcubierre and warp metrics.** ds² = −dt² + (dx − v_s f(r_s) dt)² + dy² + dz². The lapse is 1 and the spatial
metric flat, so g^{tt} = −1 everywhere: t is a global time function, and it is the proper time of every Eulerian
observer, passengers included. **One bubble alone makes no CTC, even at v_s > c** (Alcubierre 1994 notes global
hyperbolicity: literature; the lapse argument is a two-line derivation). Two bubbles moving superluminally in
*different* frames can build a CTC, exactly as tachyons do in SR (Everett 1996: literature). Two well-known
obstructions sit beside the numerics: the bubble needs negative energy density (violates the weak energy
condition), and quantum inequalities force a Planck-thin wall with an enormous negative energy (Pfenning–Ford
1997); and a superluminal bubble's front is causally disconnected from its inside, so passengers cannot steer
or stop it (Krasnikov 1998). (literature) A game can keep warp well-posed by fixing **one preferred frame**:
every bubble's worldline must be future-directed in that frame's t, which is then the global time function.
The price is a preferred frame, i.e. warp breaks Lorentz invariance in the game's rules. Numerically, a
Planck-thin wall around a 100 m bubble is 123 bits of local range, so bubble-centred local coordinates are
needed; across a galaxy the bubble's own position is 186 bits on a Planck grid (E1).

**Closed timelike curves allowed as gameplay.** With CTCs there is no time function, the causal relation has
cycles, and "who saw what when" needs self-consistency (Novikov). Consistent solutions can be several or none
(the billiard-ball paradox, Echeverria–Klinkhammer–Thorne 1991), so a deterministic selection rule is needed, and
deciding consistency is computationally hard in general: classical computation with CTCs equals PSPACE
(Aaronson–Watrous 2009). (literature) That is an argument for keeping CTCs out of play, or showing them only as
visualisations with no gameplay decisions (Gödel, the Kerr interior r < 0).

**Topology change.** Making a wormhole where there was none, inside a compact region, forces either CTCs or a
non-time-orientable spacetime (Geroch 1967), or a singularity (literature). So wormholes either exist from the
start of a scenario or appear by a scripted discrete event outside GR.

**Black-hole interiors.** Kerr's inner horizon r₋ is a Cauchy horizon; beyond it predictability fails and the
region r < 0 has CTCs. A simulation can stop worldlines at r₋ (or at r = 0 for Schwarzschild).

## 7. What a game could restrict to stay well-posed

1. Every scenario is globally hyperbolic, with a named global time function T whose integer ticks are the server
   clock (inertial t in SR; Kerr–Schild or Eddington–Finkelstein time near holes; the preferred frame's t with
   warp).
2. Every body carries its own proper-time ticks (exact integers) and its geodesic invariants at high precision.
3. Causal decisions are certified comparisons, rounded up, with a precision cap and one tie rule.
4. Wormholes are pre-existing; the chronology inequality c·Δτ < D is checked exactly each tick; violation
   collapses the wormhole.
5. Warp bubbles move forward in one preferred frame; no CTCs in play.
6. Image orders capped at k; worldlines end at inner horizons or singularities.
7. If cosmological expansion is ever in scope: comoving coordinates and conformal time, never proper distance.

## 8. Recommendation (Tony to decide)

Keep SRKit's integers as the single source of truth for *when* and *where*, and add one new layer, a certified
evaluator, between GRKit's f64 physics and those integers:

- **Store**: proper-time ticks per body (`Timestamp<N>`), global time-function ticks per scenario, positions as
  (chart, integer cell, local f64 offset), geodesics as invariants plus phase. 512 bits reach Planck resolution
  over 10¹⁰⁰ yr; most scenarios need far less, so the tick and grid stay per-scenario `Resolution`s as in SRKit.
- **Decide**: certified enclosures (53-bit intervals first, ball arithmetic above), rounded up, cap and tie
  rule. Kerr-family arrivals via Carlson forms (already in `grkit-num` in f64; they need ball versions);
  non-integrable metrics need validated ODE integration (Taylor models, e.g. the CAPD approach), which is much
  heavier: defer until a scenario needs it.
- **Draw**: f64 on CPU, f32/float-float on GPU, always relative to a local origin. GPU never decides.
- **Evolve over eons by closed forms**, not by stepping; spend precision as §3 says.

## 9. Open questions for Tony

1. **Truth or determinism?** For integrable motion we can have both; for chaotic or N-body evolution over long
   times only determinism is possible. Is a reproducible, causality-safe answer the goal?
2. **Pure Rust or C libraries?** SRKit's contract is pure-Rust `libm`. Arb/FLINT and MPFR are C (LGPL). A small
   pure-Rust ball type on `bnum` (sqrt, log, Carlson R_F/R_D/R_J are all square-root iterations) is feasible and
   keeps the contract; the alternative is `rug` (MPFR) for the tie rule only.
3. **Which exotic physics is in scope?** Pre-existing wormholes with chronology collapse? Warp with a preferred
   frame (which breaks the SR game's Lorentz symmetry)? CTCs only as visualisations?
4. **Which global time** near black holes: Kerr–Schild or ingoing Eddington–Finkelstein?
5. **Is cosmological expansion in scope**, or only asymptotically flat (plus Kottler) scenes?
6. **How many image orders** should be physical (each costs ~9 bits)?

## References (not re-derived here unless a check says so)

Darwin 1959; Bozza 2002 (strong deflection); Hawking 1968, Geroch 1970, Bernal & Sánchez 2003–2005 (time
functions); Geroch 1967 (topology change); Morris, Thorne & Yurtsever 1988 (wormhole time machines); Hawking 1992
(chronology protection); Echeverria, Klinkhammer & Thorne 1991 (billiard-ball paradox); Aaronson & Watrous 2009
(CTC computation); Alcubierre 1994; Everett 1996; Pfenning & Ford 1997; Krasnikov 1998; Clenshaw & Olver 1984
(level-index arithmetic); Planck 2018 cosmological parameters.
