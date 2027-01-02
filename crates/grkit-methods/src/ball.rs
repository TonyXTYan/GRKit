//! Balls of gas at rest: by Newton (Lane and Emden) as clouds begin, and by Einstein (Tolman, Oppenheimer, Volkoff) for how much mass one can carry before it gives way.
//!
//! The gas is the same all through, `P = K ρ^Γ`, and its energy is `ρ + P/(Γ − 1)`. G = c = 1.

/// Steps from the middle to the edge.
pub const STEPS: usize = 2000;

/// Lane and Emden's ball, `θ″ + 2θ′/ξ = −θⁿ` with `n = 1/(Γ − 1)`, out to where `θ` comes to nothing.
#[derive(Clone, Debug)]
pub struct Ball {
    /// `n`.
    pub index: f64,
    /// Where it ends, `ξ₁`.
    pub end: f64,
    /// `−θ′(ξ₁)`.
    pub slope: f64,
    /// `θ` at even steps from 0 to `ξ₁`.
    theta: Vec<f64>,
}
impl Ball {
    /// For `Γ` above 6/5, where the ball ends. Otherwise, and where it only ends beyond `ξ` = 1000, which is as close to 6/5 as 1.2012, all of it is NaN.
    pub fn new(gamma: f64) -> Ball {
        let index = 1.0 / (gamma - 1.0);
        let none = Ball {
            index,
            end: f64::NAN,
            slope: f64::NAN,
            theta: vec![f64::NAN; STEPS + 1],
        };
        if !(gamma > 1.2 && gamma.is_finite()) {
            return none;
        }
        // near the middle θ = 1 − ξ²/6 + nξ⁴/120
        let f = |x: f64, [t, s]: [f64; 2]| -> [f64; 2] {
            let bend = -libm::pow(t.max(0.0), index);
            [
                s,
                if x > 0.0 {
                    bend - 2.0 * s / x
                } else {
                    bend / 3.0
                },
            ]
        };
        let step = |x: f64, y: [f64; 2], h: f64| -> [f64; 2] {
            let on = |k: [f64; 2], h: f64| [y[0] + h * k[0], y[1] + h * k[1]];
            let a = f(x, y);
            let b = f(x + 0.5 * h, on(a, 0.5 * h));
            let c = f(x + 0.5 * h, on(b, 0.5 * h));
            let d = f(x + h, on(c, h));
            core::array::from_fn(|i| y[i] + h / 6.0 * (a[i] + 2.0 * b[i] + 2.0 * c[i] + d[i]))
        };
        // once to find the end, by steps that are cut in half there, and once more to keep it
        let (mut x, mut y, mut h) = (0.0, [1.0, 0.0], 5e-3);
        while h > 1e-13 {
            if x > 1e3 {
                return none;
            }
            let next = step(x, y, h);
            if next[0] > 0.0 {
                (x, y) = (x + h, next);
            } else {
                h *= 0.5;
            }
        }
        let (end, slope) = (x, -y[1]);
        let h = end / STEPS as f64;
        let mut y = [1.0, 0.0];
        let mut theta = vec![1.0];
        for k in 0..STEPS {
            y = step(k as f64 * h, y, h);
            theta.push(y[0].max(0.0));
        }
        theta[STEPS] = 0.0;
        Ball {
            index,
            end,
            slope,
            theta,
        }
    }
    /// `θ` at [`STEPS`] even steps from the middle to the edge, both with it.
    pub fn shape(&self) -> &[f64] {
        &self.theta
    }
    /// The density in the middle over the mean one.
    pub fn dense(&self) -> f64 {
        self.end / (3.0 * self.slope)
    }
    /// Density and pressure at the distance `r` from the middle of a ball of the mass `m` and the radius `radius`.
    pub fn at(&self, m: f64, radius: f64, r: f64) -> [f64; 2] {
        let x = r / radius * STEPS as f64;
        if !(x < STEPS as f64) {
            return [0.0; 2];
        }
        let k = x as usize;
        let theta = self.theta[k] + (x - k as f64) * (self.theta[k + 1] - self.theta[k]);
        let pi = core::f64::consts::PI;
        let middle = self.dense() * m / (4.0 / 3.0 * pi * radius * radius * radius);
        let scale = radius / self.end;
        let pressure = 4.0 * pi * scale * scale * middle * middle / (self.index + 1.0);
        let gas = libm::pow(theta, self.index);
        [middle * gas, pressure * gas * theta]
    }
    /// The mass within `r` over all of it, and that over `r/radius`: how compact it is there, beside what it is at its edge.
    pub fn within(&self, r: f64) -> f64 {
        // −ξ²θ′ by the sum of ξ²θⁿ
        let h = 1.0 / STEPS as f64;
        let of = |k: usize| {
            let x = k as f64 * h;
            x * x * libm::pow(self.theta[k], self.index)
        };
        let sum = |to: usize| (1..to).map(of).sum::<f64>() + 0.5 * of(to);
        sum(((r * STEPS as f64) as usize).min(STEPS)) / sum(STEPS)
    }
    /// The most that `(m(r)/r)/(m/R)` comes to inside. What is left of a collision is measured against this.
    pub fn deepest(&self) -> f64 {
        let h = 1.0 / STEPS as f64;
        let (mut sum, mut most) = (0.0, 0.0_f64);
        for k in 1..=STEPS {
            let of = |k: usize| {
                let x = k as f64 * h;
                x * x * libm::pow(self.theta[k], self.index)
            };
            sum += 0.5 * h * (of(k - 1) + of(k));
            most = most.max(sum / (k as f64 * h));
        }
        most * self.end * self.end * self.end / (self.end * self.end * self.slope)
    }
}

/// A ball at rest by Einstein's equations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Star {
    /// The pressure over the density of rest mass in the middle.
    pub warm: f64,
    /// Its mass, as it pulls from far away, for `K = 1`.
    pub mass: f64,
    /// Where it ends, in Schwarzschild's `r`, for `K = 1`.
    pub radius: f64,
}
impl Star {
    /// From the pressure over the density in its middle, by Runge and Kutta's rule in steps that are a small share of how fast the pressure falls. NaN unless `gamma` is above 1 and `warm`
    /// above 0.
    pub fn new(gamma: f64, warm: f64) -> Star {
        if !(gamma > 1.0 && warm > 0.0 && (gamma * warm).is_finite()) {
            return Star {
                warm: f64::NAN,
                mass: f64::NAN,
                radius: f64::NAN,
            };
        }
        let pi = core::f64::consts::PI;
        let rho = libm::pow(warm, 1.0 / (gamma - 1.0));
        let middle = warm * rho;
        // over the density and the length that go with the middle, so that nothing gets too large or small
        let scale = 1.0 / libm::sqrt(4.0 * pi * rho);
        // u = ln(P/P_middle) as r goes on, with m in units of `scale`
        let f = |r: f64, [p, m]: [f64; 2]| -> [f64; 2] {
            let p = p.max(0.0);
            let energy = libm::pow(p, 1.0 / gamma) + warm * p / (gamma - 1.0);
            let pull = (m + warm * p * r * r * r) / (r * (r - 2.0 * m));
            [-(energy / warm + p) * pull, r * r * energy]
        };
        let energy = 1.0 + warm / (gamma - 1.0);
        let mut r = 1e-4 * libm::sqrt(warm);
        let mut y = [1.0, energy * r * r * r / 3.0];
        loop {
            let a = f(r, y);
            // no further than where an even slope would leave a tenth less, and not past the edge
            let h = (0.04 * y[0] / -a[0]).min(0.05 * r);
            if y[0] < 1e-12 || !(h > 1e-9 * r) {
                break;
            }
            let on = |k: [f64; 2], h: f64| [y[0] + h * k[0], y[1] + h * k[1]];
            let b = f(r + 0.5 * h, on(a, 0.5 * h));
            let c = f(r + 0.5 * h, on(b, 0.5 * h));
            let d = f(r + h, on(c, h));
            y = core::array::from_fn(|i| y[i] + h / 6.0 * (a[i] + 2.0 * b[i] + 2.0 * c[i] + d[i]));
            r += h;
        }
        debug_assert!(middle > 0.0);
        Star {
            warm,
            mass: y[1] * scale,
            radius: r * scale,
        }
    }
    /// `2m/R`.
    pub fn compact(&self) -> f64 {
        2.0 * self.mass / self.radius
    }
}
/// The last ball that is stable: that of the most mass along the line of those with more and more pressure in the middle (Harrison, Thorne, Wakano and Wheeler 1965). Any more, and it falls together. `Γ` has to be above 4/3: below that
/// none is stable, and the answer is NaN.
pub fn last(gamma: f64) -> Star {
    if !(gamma > 4.0 / 3.0) {
        return Star::new(gamma, f64::NAN);
    }
    // the golden section, in the logarithm
    let share = 0.5 * (libm::sqrt(5.0) - 1.0);
    let at = |x: f64| Star::new(gamma, libm::exp(x));
    let (mut low, mut high) = (libm::log(1e-4), libm::log(3.0));
    let mut one = (high - share * (high - low), low + share * (high - low));
    let (mut a, mut b) = (at(one.0), at(one.1));
    while high - low > 1e-5 {
        if a.mass > b.mass {
            high = one.1;
            one = (high - share * (high - low), one.0);
            (b, a) = (a, at(one.0));
        } else {
            low = one.0;
            one = (one.1, low + share * (high - low));
            (a, b) = (b, at(one.1));
        }
    }
    at(0.5 * (low + high))
}
