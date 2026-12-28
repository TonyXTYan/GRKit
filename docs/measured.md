# Measured holes, units and sign conventions

GRKit computes in one system: $G=c=1$, lengths in any one unit, signature (−, +, +, +). This page is about what goes in and what comes out. Every number below is printed by `cargo run --release -p grkit-metric --example measured`.

## Units

SRKit's `systems::UnitSystem` turns SI, particle-physics or Planck units into lengths. Two rules matter here.

**Give a mass as GM.** Newton's G is known to 22 parts in a million, and the Sun's GM to 8 in 10¹³. The dimension of GM is length³/time², with no mass in it, so its factor to geometrised units, 1/c², has no G. A mass in kilograms has a G in its factor and its error with it.

**Don't measure in units of a mass that has an error bar.** M would be 1 exactly, and its error lost from everything measured in it. Work in metres, and divide by M at the end if a ratio is wanted.

Charge is Gaussian: $Q^2=GQ_{\mathrm{SI}}^2/(4\pi\varepsilon_0 c^4)$, so that Reissner–Nordström reads $1-2M/r+Q^2/r^2$. In Heaviside–Lorentz units the number for the same charge is $\sqrt{4\pi}$ times larger. `UnitSystem` asks which is meant.

## Measured parameters

`measured::MeasuredHole` holds M, a and Q as values with a one-sigma spread. Behind it is `srkit-uncertain`: inputs are $x=m+L\xi$ with $LL^\mathsf T$ their covariance and ξ independent, each result keeps its slopes d along ξ, and the covariance of two results is d·d′ = JΣJ′ᵀ.

The spin that is measured is $\chi=a/M$. `MeasuredHole::from_spin` forms $a=\chi M$, so the error of M is in both and cancels where only the ratio counts.

```rust
let [m, chi] = Uncertain::independent([6.345e9, 0.5], [0.018e9, 0.1]);
let hole = MeasuredHole::from_spin(m, chi);
let t = hole.through(|h| [h.isco_kerr(true), h.photon_orbit_kerr(true)]);
let in_m = t.out[0] / m;                       // the error of M drops out
```

For Sagittarius A* (M and D from GRAVITY 2022; their correlation 0.9 and the spin 0.5 ± 0.1 are made up for the example):

| | value |
|---|---|
| ISCO in M | 4.23 ± 0.39, all of it from the spin |
| shadow 2√27 M/D | 53.25 ± 0.10 µas |
| the same, with the correlation of M and D forgotten | 53.25 ± 0.16 µas |

## An uncertain point

`Uncertain` is a scalar of the metric code, so the connection, curvature and geodesic equations take an uncertain radius or momentum as it is, with exact derivatives. `geodesic::trace_wide` then carries the spread of a starting point along the orbit. To first order that is geodesic deviation.

## Where a σ does not work

The second derivatives come along, and a result is flagged when they would add more than a tenth to the linear spread, in quadrature: $q=\sqrt{\frac12\operatorname{tr}H^2}/|d|>0.1$.

| Case | Why | What happens |
|---|---|---|
| a static clock near a horizon | $\sqrt{1-2M/r}$ has an edge there | flagged within 3.5σ of it; NaN within 2σ |
| the ISCO near χ = 1 | $r/M\approx1+(4(1-\chi))^{1/3}$ | flagged |
| light near the critical ray | $\alpha\approx-\ln(b-b_c)$ | flagged |
| a turning point | no slope | q = ∞ |

For these there is `MeasuredHole::monte_carlo`. At $\chi=0.99\pm0.004$ the linear answer is 1.454 ± 0.076 M, flagged. Sampled, 68% lies between 1.368 and 1.525, and 0.7% of the draws have no horizon at all. A closed form may go on where the hole does not (the ISCO formula has values past χ = 1), so ask for a horizon if that matters.

A σ is not a bound. `Ball` and `Iv` in `grkit-prec` enclose the rounding error for given parameters, with proof. `Uncertain` says how well the parameters are known, and one draw in three lies outside 1σ. Nothing converts one into the other.

## Signs

Three signs are free (Misner, Thorne & Wheeler). `conventions::Conventions` holds them, and `sign(object)` is the factor on GRKit's value.

| | S1 (metric) | S2 (Riemann) | S3 (Einstein) |
|---|---|---|---|
| Misner, Thorne & Wheeler; Wald; Carroll; **GRKit** | + | + | + |
| Weinberg 1972 | + | − | − |
| Landau & Lifshitz; Peebles 1980 | − | + | + |
| Rindler; Peacock 1999 | − | + | − |

| Object | Factor | Why |
|---|---|---|
| x^μ, u^μ, p^μ, τ, Γ^ρ_μν, T_μν, R_ρσμν R^ρσμν | 1 | no metric left over |
| g_μν, g^μν, p_μ, ds², g^μν p_μ p_ν | S1 | one metric |
| R^ρ_σμν | S2 | by definition |
| R_ρσμν | S1 S2 | one index lowered |
| R_μν, G_μν | S3 | R_μν = S2 S3 R^α_μαν, and R^α_μαν has an S2 already |
| R | S1 S3 | one more metric |

So G_μν = S3 · 8πT_μν everywhere. SRKit's flat metric has S1 = −; its `conventions::Signature` does the same job there.

## How it was checked

- `f64` results are unchanged: the pinned hashes of `tests/f64_bits.rs` hold.
- Slopes against derivatives by hand, SymPy (`oracle/cas`, `MEA-1`) and displaced runs; spreads against sampling.
- Signs by running the whole curvature code on −g, by Einstein's equation for the field of a charge in all eight conventions, and in SymPy (`CNV-1`).

Taken from the literature and not checked against the books here: which author uses which signs.
