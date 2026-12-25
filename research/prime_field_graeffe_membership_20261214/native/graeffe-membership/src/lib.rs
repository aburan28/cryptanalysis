//! Graeffe membership for Kummer / Dickson tower factor bases over prime fields.
//!
//! Standalone, zero-dependency. The frozen protocol is `../../PROTOCOL.md`; the frozen seeds are
//! `../../SEEDS.json`. Every number this crate produces is an unverified assertion tagged
//! `[pcc:unverified]`, and the crate mints no `PCC-*` id: it builds no coordinate-input
//! evaluator `f(E, G, x(Q), y(Q))`.

#![forbid(unsafe_code)]

pub mod draw;
pub mod ec;
pub mod field;
pub mod hash;
pub mod json;
pub mod msolve;
pub mod pdf;
pub mod poly;
pub mod rho;
pub mod run;
pub mod svg;
pub mod symbolic;
pub mod tables;
pub mod tower;
