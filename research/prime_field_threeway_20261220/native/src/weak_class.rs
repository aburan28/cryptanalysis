#![forbid(unsafe_code)]

use crate::curve::Curve;
use crate::field::pow_mod_raw;

#[derive(Clone, Debug)]
pub struct WeakClassReport {
    pub is_anomalous: bool,
    pub is_cm_j0: bool,
    pub is_cm_j1728: bool,
    pub has_rational_2_torsion: bool,
    pub small_embedding_degree: Option<u32>,
    pub is_supersingular: bool,
    pub is_trace_2: bool,
    pub has_subfield_weil_descent: bool,
    pub eligible: bool,
    pub trace_t: i64,
}

/// Family 2: exact programmatic descent / cover / weak-class applicability screen.
pub fn screen_weak_class(curve: &Curve, order_n: u64, max_k: u32) -> WeakClassReport {
    let p = curve.p;
    let trace_t = (p as i64) + 1 - (order_n as i64);
    let j = curve.j_invariant().unwrap_or(u64::MAX);

    let is_anomalous = order_n == p;
    let is_cm_j0 = j == 0;
    let is_cm_j1728 = j == (1728 % p);
    let has_rational_2_torsion = order_n.is_multiple_of(2);
    let is_supersingular = trace_t == 0;
    let is_trace_2 = trace_t == 2;
    let has_subfield_weil_descent = false; // Prime field F_p has extension degree 1.

    let mut small_embedding_degree = None;
    for k in 1..=max_k {
        if pow_mod_raw(p % order_n, k as u64, order_n) == 1 {
            small_embedding_degree = Some(k);
            break;
        }
    }

    let eligible = is_anomalous
        || is_cm_j0
        || is_cm_j1728
        || has_rational_2_torsion
        || small_embedding_degree.is_some()
        || is_supersingular
        || is_trace_2
        || has_subfield_weil_descent;

    WeakClassReport {
        is_anomalous,
        is_cm_j0,
        is_cm_j1728,
        has_rational_2_torsion,
        small_embedding_degree,
        is_supersingular,
        is_trace_2,
        has_subfield_weil_descent,
        eligible,
        trace_t,
    }
}
