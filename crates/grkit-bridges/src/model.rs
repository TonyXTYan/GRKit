//! What each spacetime here is, in words that can be printed beside its numbers.

/// How far a model is from something that is known to exist.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Standing {
    /// An exact vacuum or electrovacuum solution, extended beyond what a collapsing star would make.
    Idealised,
    /// A metric whose matter breaks the null energy condition. No such matter is known in bulk.
    Speculative,
}

impl Standing {
    /// The label to show.
    pub fn as_str(self) -> &'static str {
        match self {
            Standing::Idealised => "exact solution, idealised extension",
            Standing::Speculative => "speculative",
        }
    }
}

/// One spacetime and its answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Model {
    pub id: &'static str,
    pub name: &'static str,
    pub standing: Standing,
    /// What gets through.
    pub passes: &'static str,
    /// What stops it, or would.
    pub stopped_by: &'static str,
    /// The matter it needs.
    pub matter: &'static str,
}

/// Every model of this crate, with `grkit-metric`'s Ellis wormhole.
pub const MODELS: [Model; 7] = [
    Model {
        id: "kruskal",
        name: "maximal Schwarzschild",
        standing: Standing::Idealised,
        passes: "white hole to either exterior; nothing from one exterior to the other",
        stopped_by: "the bridge pinches off before light can cross; collapse makes no white hole",
        matter: "none (vacuum)",
    },
    Model {
        id: "kerr-white-hole",
        name: "time-reversed Kerr",
        standing: Standing::Idealised,
        passes: "outflow only",
        stopped_by: "infalling light piles up on the past horizon, blueshifted as 1/(kappa tau)",
        matter: "none (vacuum)",
    },
    Model {
        id: "rn-bounce",
        name: "maximal Reissner-Nordstrom",
        standing: Standing::Idealised,
        passes: "in through r+ and r-, out through a white hole into another universe",
        stopped_by: "infinite blueshift at r-; perturbed, it becomes a singularity",
        matter: "an electric field",
    },
    Model {
        id: "black-bounce",
        name: "black bounce, a < 2M",
        standing: Standing::Speculative,
        passes: "one way, through a moment of least area into another universe",
        stopped_by: "no source is known; its second horizon has an inner horizon's blueshift",
        matter: "breaks the null energy condition everywhere",
    },
    Model {
        id: "bounce-wormhole",
        name: "black bounce, a > 2M",
        standing: Standing::Speculative,
        passes: "both ways",
        stopped_by: "no source is known; stability not shown here",
        matter: "breaks the null energy condition everywhere",
    },
    Model {
        id: "ellis",
        name: "Ellis wormhole",
        standing: Standing::Speculative,
        passes: "both ways",
        stopped_by: "unstable with its phantom scalar: it collapses or inflates",
        matter: "a massless scalar with negative kinetic energy",
    },
    Model {
        id: "compact-throat",
        name: "compact throat",
        standing: Standing::Speculative,
        passes: "both ways",
        stopped_by: "no source is known; stability not shown here",
        matter: "breaks the null energy condition between l = -a and a; flat outside",
    },
];
