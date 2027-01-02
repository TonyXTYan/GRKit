//! Gas that only falls round two black holes, for the lab that shows it from above: `grkit-methods`' [`falling`](grkit_methods::falling) for many bodies, and maps of where they are.
//!
//! The bodies come in batches, each of which goes its way alone. So a lab begins with few and adds more while there is time for it, and those that come later catch up. All of a batch is kept at the
//! beginnings of [blocks](BLOCK) of time. What is shown at a moment between two is carried there from the earlier one and not kept, so where a body is depends on the time alone and not on
//! how often anybody looked.

use grkit_methods::coalescence::Coalescence;
use grkit_methods::falling::{Block, Start, BLOCK};
use grkit_methods::nested::{Body, Held, Nested, Pair};

/// How long after the peak of the signal the picture goes on, M.
pub const AFTER: f64 = 300.0;
/// How many rounds holes that are held go on for.
pub const ROUNDS: f64 = 20.0;
/// Gas farther from the middle than this is taken as gone for good, M.
pub const AWAY: f64 = 400.0;
/// So many states of a batch are kept on the way, to go back to.
pub const KEPT: usize = 24;
/// Gas that belongs to none of the two holes' neighbourhoods, in [`Now::where_`], and the radius of these, in Roche lobes: as far as a small disc may reach at the start, and a little more.
pub const BESIDE: f64 = 0.92;

/// How many rings the gas is counted in round the middle, and from where to where they reach, M. They are evenly wide in `ln r`.
pub const RINGS: usize = 60;
/// See [`RINGS`].
pub const REACH: [f64; 2] = [2.0, 160.0];

/// What somebody asks for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Asked {
    /// The heavier hole's mass over the lighter one's.
    pub ratio: f64,
    /// How many rounds before the peak it begins.
    pub rounds: f64,
    /// Whether the holes stay as far apart as they begin.
    pub held: bool,
    /// Whether the gas goes round against the orbit.
    pub against: bool,
    /// How far the small discs reach at first, in the Roche lobes of their holes.
    pub lobe: f64,
    /// Both edges of the ring, in separations.
    pub ring: [f64; 2],
}

/// From where a map is seen: straight from above, `half` M up and down from the middle of the picture and as much to the sides as its shape has.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sight {
    /// What stays in the middle: 0 and 1 a hole, 2 the middle of both.
    pub at: usize,
    /// Whether the picture turns along, with the lighter hole to the right.
    pub turning: bool,
    /// Half of its height, M.
    pub half: f64,
    /// How many points it has, each way.
    pub size: [usize; 2],
}
impl Sight {
    /// The place in the middle of the picture, and the cosine and sine by which it is turned.
    pub fn frame(&self, space: &Nested) -> ([f64; 2], [f64; 2]) {
        let at = [0, 1].map(|k: usize| space.drawn(space.0[k].at));
        let to = [at[1][0] - at[0][0], at[1][1] - at[0][1]];
        let d = libm::hypot(to[0], to[1]);
        let middle = if self.at < 2 { at[self.at] } else { [0.0; 2] };
        if self.turning && d > 1e-6 {
            (middle, [to[0] / d, to[1] / d])
        } else {
            (middle, [1.0, 0.0])
        }
    }
}

/// Bodies that go together.
#[derive(Clone, Debug)]
struct Batch {
    first: u64,
    bodies: Vec<Body>,
    /// 0 for one that goes round, 1 and 2 for one that is in a hole, 3 for one that has left, 4 for one that was never there.
    fate: Vec<u8>,
    /// At the beginning of which block they are.
    block: usize,
    kept: Vec<(usize, Vec<Body>, Vec<u8>)>,
}

/// What there is at a moment.
#[derive(Clone, Debug, PartialEq)]
pub struct Now {
    /// For each point and each gas the gas there, over what there was everywhere at the start: row by row from above, one gas after the other.
    pub map: Vec<f64>,
    /// For each gas the shares of it that are beside hole 0, beside hole 1, elsewhere, in hole 0, in hole 1, and away.
    pub where_: [[f64; 6]; 3],
    /// For each gas how much there is in each of the [rings](RINGS) round the middle, over what there was everywhere at the start.
    pub rings: [[f64; RINGS]; 3],
    /// How many bodies went into this.
    pub count: usize,
}

/// So much gas, over what there was at the start, is where a picture begins to show any, and so much is as bright as it gets.
pub const TONE: [f64; 2] = [0.02, 12.0];
impl Now {
    /// The map in one number for each point: in the upper 12 bits how bright it is, evenly in the logarithm between the two of [`TONE`], and then, 10 bits each, the shares of the
    /// heavier hole's gas and of the lighter one's.
    pub fn packed(&self) -> impl Iterator<Item = u32> + '_ {
        let n = self.map.len() / 3;
        let gain = 1.0 / libm::log(1.0 + TONE[1] / TONE[0]);
        (0..n).map(move |k| {
            let [a, b, c] = [self.map[k], self.map[k + n], self.map[k + 2 * n]];
            let all = a + b + c;
            if !(all > 1e-6) {
                return 0;
            }
            let bright = (gain * libm::log(1.0 + all / TONE[0])).min(1.0);
            let part = |v: f64, n: f64| libm::floor(v * n + 0.5) as u32;
            (part(bright, 4095.0) << 20) | (part(a / all, 1023.0) << 10) | part(b / all, 1023.0)
        })
    }
}

/// A run: the two holes, and the gas that there is so far.
pub struct Run {
    pub asked: Asked,
    pair: Coalescence,
    held: Option<Held>,
    pub start: Start,
    /// When it begins, M before the peak.
    pub from: f64,
    /// How long it goes on, M.
    pub long: f64,
    batches: Vec<Batch>,
}
impl Run {
    /// `None` where there is no model of such a pair.
    pub fn new(asked: Asked) -> Option<Run> {
        let pair = Coalescence::new(asked.ratio, 0.0, 0.0, asked.rounds, AFTER)?;
        let from = pair.start;
        let held = asked.held.then(|| Held::at(&pair, from));
        let long = match &held {
            Some(h) => ROUNDS * core::f64::consts::TAU / h.omega,
            None => AFTER - from,
        };
        let it = held.map_or(Pair::Falling(&pair), Pair::Held);
        let share =
            [asked.ratio, 1.0 / asked.ratio].map(|q| asked.lobe * grkit_methods::gas::roche(q));
        let start = Start::new(&it, from, share, asked.ring, asked.against);
        Some(Run {
            asked,
            start,
            held,
            from,
            long,
            batches: Vec::new(),
            pair,
        })
    }
    /// How far from each hole gas is still beside it, in separations.
    pub fn beside(&self) -> [f64; 2] {
        let q = self.asked.ratio;
        [q, 1.0 / q].map(|q| BESIDE * grkit_methods::gas::roche(q))
    }
    /// The binary whose holes these are.
    pub fn pair(&self) -> &Coalescence {
        &self.pair
    }
    /// The circle on which they are held, if they are.
    pub fn held(&self) -> Option<&Held> {
        self.held.as_ref()
    }
    fn holes(&self) -> Pair<'_> {
        self.held.map_or(Pair::Falling(&self.pair), Pair::Held)
    }
    /// The space round both so long after the beginning.
    pub fn space(&self, t: f64) -> Nested {
        self.holes().nested(self.from + t)
    }
    /// The stretch of time of so many M from `t` on.
    pub fn block(&self, t: f64, long: f64) -> Block {
        Block::new(&self.holes(), self.from + t, long)
    }
    /// How far apart the holes are, in the coordinates in which they are drawn.
    pub fn apart(&self, t: f64) -> f64 {
        let s = self.space(t);
        let [a, b] = [0, 1].map(|k: usize| s.drawn(s.0[k].at));
        libm::hypot(a[0] - b[0], a[1] - b[1])
    }
    /// `n` more bodies, at the beginning. Gives the number of their batch.
    pub fn add(&mut self, n: usize) -> usize {
        let first = self
            .batches
            .last()
            .map_or(0, |b| b.first + b.bodies.len() as u64);
        let all: Vec<_> = (0..n as u64).map(|i| self.start.body(first + i)).collect();
        self.batches.push(Batch {
            first,
            fate: all
                .iter()
                .map(|b| if b.is_some() { 0 } else { 4 })
                .collect(),
            bodies: all.into_iter().map(|b| b.unwrap_or([0.0; 4])).collect(),
            block: 0,
            kept: Vec::new(),
        });
        self.batches.len() - 1
    }
    /// Takes a batch towards the time `t`, by no more than `most` blocks. Gives how many are still to go.
    pub fn go(&mut self, k: usize, t: f64, most: usize) -> usize {
        let goal = (t / BLOCK) as usize;
        let apart = ((self.long / BLOCK) as usize / KEPT).max(1);
        let mut batch = std::mem::replace(
            &mut self.batches[k],
            Batch {
                first: 0,
                bodies: Vec::new(),
                fate: Vec::new(),
                block: 0,
                kept: Vec::new(),
            },
        );
        if batch.kept.is_empty() {
            batch
                .kept
                .push((0, batch.bodies.clone(), batch.fate.clone()));
        }
        if batch.block > goal {
            // the last state that is not too late
            let i = batch.kept.partition_point(|s| s.0 <= goal) - 1;
            let (block, bodies, fate) = &batch.kept[i];
            batch.block = *block;
            batch.bodies.clone_from(bodies);
            batch.fate.clone_from(fate);
        }
        for _ in 0..most.min(goal - batch.block) {
            let block = self.block(batch.block as f64 * BLOCK, BLOCK);
            for (b, fate) in batch.bodies.iter_mut().zip(&mut batch.fate) {
                if *fate == 0 {
                    *fate = onwards(&block, b);
                }
            }
            batch.block += 1;
            if batch.block % apart == 0 && batch.kept.last().is_some_and(|s| s.0 < batch.block) {
                batch
                    .kept
                    .push((batch.block, batch.bodies.clone(), batch.fate.clone()));
            }
        }
        let left = goal - batch.block;
        self.batches[k] = batch;
        left
    }
    /// What the first `n` batches show at the time `t`, to which they have gone.
    pub fn look(&self, n: usize, t: f64, sight: &Sight) -> Now {
        let [w, h] = sight.size;
        let space = self.space(t);
        let (middle, turn) = sight.frame(&space);
        let step = 2.0 * sight.half / h as f64;
        let mut map = vec![0.0; 3 * w * h];
        let mut tally = [[0usize; 6]; 3];
        let mut rings = [[0.0; RINGS]; 3];
        let by = RINGS as f64 / libm::log(REACH[1] / REACH[0]);
        let holes = [0, 1].map(|k: usize| space.drawn(space.0[k].at));
        let (mut count, mut partial) = (0, None::<(usize, Block)>);
        let beside = self.beside().map(|b| b * self.apart(t));
        for batch in &self.batches[..n.min(self.batches.len())] {
            let at = batch.block as f64 * BLOCK;
            if partial.as_ref().is_none_or(|p| p.0 != batch.block) {
                partial = Some((batch.block, self.block(at, (t - at).max(0.0))));
            }
            let block = &partial.as_ref().expect("just made").1;
            for (i, (b, fate)) in batch.bodies.iter().zip(&batch.fate).enumerate() {
                if *fate == 4 {
                    continue;
                }
                count += 1;
                let which = Start::which(batch.first + i as u64);
                let (mut b, mut fate) = (*b, *fate);
                if fate == 0 && block.long > 0.0 {
                    fate = onwards(block, &mut b);
                }
                if fate > 0 {
                    tally[which][2 + fate as usize] += 1;
                    continue;
                }
                let p = space.drawn([b[0], b[1]]);
                let near = (0..2)
                    .find(|&k| libm::hypot(p[0] - holes[k][0], p[1] - holes[k][1]) < beside[k]);
                tally[which][near.unwrap_or(2)] += 1;
                let ring = by * libm::log(libm::hypot(p[0], p[1]) / REACH[0]);
                if ring >= 0.0 && ring < RINGS as f64 {
                    rings[which][ring as usize] += 1.0;
                }
                let d = [p[0] - middle[0], p[1] - middle[1]];
                let (x, y) = (
                    d[0] * turn[0] + d[1] * turn[1],
                    d[1] * turn[0] - d[0] * turn[1],
                );
                // shared out among the four points round it
                let u = x / step + 0.5 * w as f64 - 0.5;
                let v = 0.5 * h as f64 - 0.5 - y / step;
                let (i, j) = (libm::floor(u), libm::floor(v));
                if i >= 0.0 && j >= 0.0 && i < (w - 1) as f64 && j < (h - 1) as f64 {
                    let (s, r) = (u - i, v - j);
                    let k = which * w * h + j as usize * w + i as usize;
                    map[k] += (1.0 - s) * (1.0 - r);
                    map[k + 1] += s * (1.0 - r);
                    map[k + w] += (1.0 - s) * r;
                    map[k + w + 1] += s * r;
                }
            }
        }
        self.finish(map, tally.map(|t| t.map(|n| n as f64)), rings, count, sight)
    }
    /// Counts of bodies at the points of a map, made into how much gas there is. Few bodies are spread over as much room as each had at the start.
    pub fn finish(
        &self,
        mut map: Vec<f64>,
        mut tally: [[f64; 6]; 3],
        mut rings: [[f64; RINGS]; 3],
        count: usize,
        sight: &Sight,
    ) -> Now {
        let [w, h] = sight.size;
        let step = 2.0 * sight.half / h as f64;
        for which in 0..3 {
            let all: f64 = tally[which].iter().sum();
            if all == 0.0 {
                continue;
            }
            let room = self.start.area(which) / all;
            let part = &mut map[which * w * h..][..w * h];
            let by = room / (step * step);
            part.iter_mut().for_each(|v| *v *= by);
            smooth(part, [w, h], SPREAD * libm::sqrt(room) / step);
            tally[which].iter_mut().for_each(|n| *n /= all);
            let wide = libm::pow(REACH[1] / REACH[0], 1.0 / RINGS as f64);
            let mut r = REACH[0];
            for n in &mut rings[which] {
                *n *= room / (core::f64::consts::PI * r * r * (wide * wide - 1.0));
                r *= wide;
            }
        }
        Now {
            map,
            rings,
            where_: tally,
            count,
        }
    }
}
/// How wide the spot of a body is, as the spread of a bell curve over the side of the square that each had at the start.
pub const SPREAD: f64 = 0.7;

fn onwards(block: &Block, b: &mut Body) -> u8 {
    match block.carry(b) {
        Some(k) => 1 + k as u8,
        None if !(b[0] * b[0] + b[1] * b[1] < AWAY * AWAY) => 3,
        None => 0,
    }
}
/// Smears a map by a bell curve `wide` points wide, in place and without losing any, but over the edges. Wide ones are four even smears one after the other, which
/// come to nearly the same and take no longer however wide they are.
fn smooth(map: &mut [f64], [w, h]: [usize; 2], wide: f64) {
    if !(wide > 0.35) {
        return;
    }
    let even = wide > 2.0;
    // half the width of each of the four: 4 · ((2k + 1)² − 1)/12 is the square of the whole
    let half = 0.5 * (libm::sqrt(3.0 * wide * wide + 1.0) - 1.0);
    let k = half as usize;
    let part = {
        // the outermost points count by a share, chosen so that the spread is right
        let k = k as f64;
        let n = 2.0 * k + 1.0;
        let inner = n * (n * n - 1.0) / 12.0;
        let (edge, want) = (2.0 * (k + 1.0) * (k + 1.0), 0.25 * wide * wide);
        ((want * n - inner) / (edge - 2.0 * want)).clamp(0.0, 1.0)
    };
    let reach = (3.0 * wide) as usize + 1;
    let mut by: Vec<f64> = (0..=reach)
        .map(|i| libm::exp(-0.5 * (i as f64 / wide) * (i as f64 / wide)))
        .collect();
    let sum = 2.0 * by.iter().sum::<f64>() - by[0];
    by.iter_mut().for_each(|v| *v /= sum);
    let pad = if even { 4 * (k + 1) } else { reach };
    let mut line = vec![0.0; w.max(h) + 2 * pad];
    let mut next = line.clone();
    for (n, m, along, across) in [(w, h, 1, w), (h, w, w, 1)] {
        for row in 0..m {
            let at = |i: usize| row * across + i * along;
            if (0..n).all(|i| map[at(i)] == 0.0) {
                continue;
            }
            line.fill(0.0);
            for i in 0..n {
                line[pad + i] = map[at(i)];
            }
            let all = n + 2 * pad;
            if even {
                let over = 1.0 / (2.0 * k as f64 + 1.0 + 2.0 * part);
                for _ in 0..4 {
                    // a running sum of the 2k + 1 points, and a share of the two beside them
                    let mut sum: f64 = line[..k.min(all)].iter().sum();
                    for i in 0..all {
                        sum += line.get(i + k).unwrap_or(&0.0);
                        let beside = line.get(i + k + 1).unwrap_or(&0.0)
                            + if i > k { line[i - k - 1] } else { 0.0 };
                        next[i] = over * (sum + part * beside);
                        if i >= k {
                            sum -= line[i - k];
                        }
                    }
                    std::mem::swap(&mut line, &mut next);
                }
            } else {
                next[..all].fill(0.0);
                for i in pad..pad + n {
                    let v = line[i];
                    if v == 0.0 {
                        continue;
                    }
                    next[i] += v * by[0];
                    for (j, b) in by.iter().enumerate().skip(1) {
                        next[i - j] += v * b;
                        next[i + j] += v * b;
                    }
                }
                std::mem::swap(&mut line, &mut next);
            }
            for i in 0..n {
                map[at(i)] = line[pad + i].max(0.0);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_smear_keeps_all_of_it_and_is_as_wide_as_it_says() {
        for wide in [0.5, 1.3, 2.1, 3.0, 4.7, 9.6] {
            let (w, h) = (121, 91);
            let mut map = vec![0.0; w * h];
            map[45 * w + 60] = 1.0;
            smooth(&mut map, [w, h], wide);
            let sum: f64 = map.iter().sum();
            let spread: f64 = map
                .iter()
                .enumerate()
                .map(|(k, v)| v * ((k % w) as f64 - 60.0).powi(2))
                .sum();
            assert!((sum - 1.0).abs() < 2e-3, "{wide}: {sum}");
            assert!(
                (spread.sqrt() / wide - 1.0).abs() < if wide < 1.0 { 0.1 } else { 0.02 },
                "{wide}: {}",
                spread.sqrt()
            );
        }
    }
}
