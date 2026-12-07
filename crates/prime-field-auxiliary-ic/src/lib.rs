//! Bounded elliptic-curve index calculus over Mersenne prime fields.
//!
//! The auxiliary curve supplies a low-degree rational-map encoding of the
//! factor base. Its group order does not replace the target curve's order.
//! Candidate zeros are checked by target-curve addition before becoming rows.
//! This is research code for small instances, not a cryptographic primitive.
#![doc = include_str!("../README.md")]
#![deny(missing_docs)]

mod circuit;
mod field;
mod graph;
mod half_sum_index;
mod kernel;
mod orbit_index;
mod pair_index;
mod partial_pairs;
mod phases;
mod solve;
mod split_cubic;
mod torus_ratio;

pub use circuit::{
    AuxiliaryMap, Backend, CandidateWorkspace, FactorBase, FactorBaseEncoding, MultiSignedRelation,
    RandomBaseStats, SignedRelation, SignedTerm,
};
pub use field::{BatchScratch, Curve, Point};
pub use half_sum_index::ToyHalfSumIndex;
pub use orbit_index::{CubicAction, OrbitPairIndex};
pub use pair_index::{
    FixedPrefix, PairIndex, PairIndexStats, PairWorkspace, PrefixBatchStats, PrefixSplitStats,
    ThreeResiduals,
};
pub use partial_pairs::PartialCollisionStats;
pub use phases::SearchPhases;
pub use solve::{
    solve, solve_multi, verify_certificate, verify_multi_certificate, verify_orbit_certificate,
    verify_partial_collision_certificate, verify_ratio_certificate, Certificate, Config,
    MultiCertificate, MultiRelation, MultiSolveOutcome, PreparedSolver, Relation, SearchStats,
    SolveOutcome, StopReason,
};

pub use split_cubic::CubicTorusBase;
pub use torus_ratio::TorusRatioOracle;

const MAX_SUMMANDS: usize = 9;

/// Invalid parameters, unsupported execution, or a rejected certificate.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    /// An input fails a mathematical or resource precondition.
    Invalid(&'static str),
    /// The requested SIMD backend is unavailable on this build or machine.
    UnsupportedBackend,
    /// A configured memory or proof-arena budget was reached.
    ResourceLimit(&'static str),
    /// A public relation or recovery certificate fails replay.
    InvalidCertificate(&'static str),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Invalid(message) => write!(f, "invalid auxiliary IC input: {message}"),
            Self::UnsupportedBackend => write!(f, "requested auxiliary IC backend is unavailable"),
            Self::ResourceLimit(message) => write!(f, "auxiliary IC resource limit: {message}"),
            Self::InvalidCertificate(message) => {
                write!(f, "invalid auxiliary IC certificate: {message}")
            }
        }
    }
}

impl std::error::Error for Error {}

/// Result of a checked public API operation.
pub type Result<T> = std::result::Result<T, Error>;
