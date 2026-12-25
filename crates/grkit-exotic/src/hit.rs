//! What a ray meets, and how far two engines disagree about it.

/// Where a ray, followed back in time from the eye, ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Fate {
    /// Nothing is assumed to shine there: a past singularity, or a horizon that the ray never leaves.
    Dark = 0,
    /// The far sky of the observer's own universe.
    Sky = 1,
    /// A surface that shines: the emitting sphere of a white hole, the dust, the ship.
    Surface = 2,
    /// The far sky of another universe.
    OtherSky = 3,
}

/// The end of a ray.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hit {
    /// What it meets.
    pub fate: Fate,
    /// Unit vector: to the point of the sky, or from the centre of the surface to the point met. Zero if dark.
    pub dir: [f64; 3],
    /// Frequency at the eye over frequency at the source, 0 if dark.
    pub g: f64,
}

impl Hit {
    /// Nothing seen.
    pub const DARK: Hit = Hit {
        fate: Fate::Dark,
        dir: [0.0; 3],
        g: 0.0,
    };
}

/// Angle between two unit vectors, from the chord: good for small angles.
pub fn angle(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let c = libm::sqrt((0..3).map(|i| (a[i] - b[i]) * (a[i] - b[i])).sum::<f64>());
    2.0 * libm::asin((0.5 * c).min(1.0))
}

/// Median, 99th percentile and maximum.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Spread {
    pub median: f64,
    pub p99: f64,
    pub max: f64,
}

/// The [`Spread`] of a list, which it sorts. Zeros if it is empty.
pub fn spread(v: &mut [f64]) -> Spread {
    if v.is_empty() {
        return Spread::default();
    }
    v.sort_by(f64::total_cmp);
    let at = |p: f64| v[((v.len() - 1) as f64 * p).round() as usize];
    Spread {
        median: at(0.5),
        p99: at(0.99),
        max: at(1.0),
    }
}

/// How two engines differ on the same rays.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Difference {
    /// Rays compared.
    pub rays: usize,
    /// Rays that end on different things.
    pub fate: usize,
    /// Angle between the points met, radians, where the fates agree.
    pub angle: Spread,
    /// Relative difference of the frequency ratio, where the fates agree.
    pub shift: Spread,
}

/// `a` against `b`, ray by ray.
pub fn compare(a: &[Hit], b: &[Hit]) -> Difference {
    assert_eq!(a.len(), b.len());
    let (mut ang, mut sh, mut fate) = (Vec::new(), Vec::new(), 0);
    for (x, y) in a.iter().zip(b) {
        if x.fate != y.fate {
            fate += 1;
        } else if x.fate != Fate::Dark {
            ang.push(angle(&x.dir, &y.dir));
            sh.push((x.g / y.g - 1.0).abs());
        }
    }
    Difference {
        rays: a.len(),
        fate,
        angle: spread(&mut ang),
        shift: spread(&mut sh),
    }
}
