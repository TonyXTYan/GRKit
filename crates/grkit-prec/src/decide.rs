//! Escalation: answer a decision with the cheapest certified type that can prove it, and only then pay for more
//! bits. `Iv` (53 bits) → `Ball<4>` (128) → `Ball<8>` (256) → `Ball<16>` (512). If even 512 bits cannot separate
//! the value from the integer, the tie rule answers "not yet" (`false`): a signal is never counted as arrived
//! before it is proven to have arrived, which is the one-sided rounding that keeps relays from going faster than
//! light (research notes, check e4). Every rung that answers gives the true answer, so the result is the same on
//! every machine, whichever rung answered.

use crate::{Ball, Iv, Scalar};

/// A decision problem `value ≤ n`, written once over [`Scalar`].
pub trait Decision {
    fn value<S: Scalar>(&self) -> S;
    fn n(&self) -> i64;
}

impl Decision for crate::problems::Arrival {
    fn value<S: Scalar>(&self) -> S {
        crate::problems::arrival_ticks(self)
    }
    fn n(&self) -> i64 {
        self.n
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rung {
    Iv64,
    Ball128,
    Ball256,
    Ball512,
    TieRule,
}

/// `(answer, rung that answered)`.
pub fn escalate<D: Decision>(d: &D) -> (bool, Rung) {
    if let Some(b) = d.value::<Iv>().le_int(d.n()) {
        return (b, Rung::Iv64);
    }
    if let Some(b) = d.value::<Ball<4>>().le_int(d.n()) {
        return (b, Rung::Ball128);
    }
    if let Some(b) = d.value::<Ball<8>>().le_int(d.n()) {
        return (b, Rung::Ball256);
    }
    if let Some(b) = d.value::<Ball<16>>().le_int(d.n()) {
        return (b, Rung::Ball512);
    }
    (false, Rung::TieRule)
}
