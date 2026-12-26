#![forbid(unsafe_code)]

use crate::{EcCurve, EcPoint};
use std::collections::HashMap;

/// Encapsulated opaque Computational Diffie-Hellman (CDH) oracle on a prime-order
/// elliptic curve E(F_p) with base point G of prime order N.
///
/// Crucially:
/// 1. The oracle takes ONLY public curve parameters (E, G, N) and NEVER receives any target secret.
/// 2. All internal fields (BSGS baby-step table, memoized dlog cache) are strictly private.
/// 3. The Maurer-Wolf solver can ONLY call `cdh(P, Q)` on raw `EcPoint` values and read `queries()`.
pub struct OpaqueCdhOracle {
    curve: EcCurve,
    g: EcPoint,
    order: u64,
    baby_size: u64,
    baby_x_map: HashMap<u64, (u64, u64)>, // x -> (j, y) for [j]G, 1 <= j <= baby_size
    giant_step: EcPoint,                  // [2 * baby_size + 1]G
    cache: HashMap<EcPoint, u64>,
    query_count: u64,
}

impl OpaqueCdhOracle {
    pub fn new(curve: EcCurve, g: EcPoint, order: u64) -> Self {
        let sqrt_n = (order as f64).sqrt().ceil() as u64;
        // Negation-halved BSGS table: baby steps 1..=baby_size cover +-baby_size around each giant step.
        // Capped at 16384 so construction is < 1 ms and any 24b point resolves in <= 256 giant steps.
        let baby_size = (sqrt_n / 2 + 1).clamp(16, 16_384);
        let mut baby_x_map = HashMap::with_capacity((baby_size as usize) * 2);
        let mut cur = g;
        for j in 1..=baby_size {
            if let EcPoint::Affine(x, y) = cur {
                baby_x_map.entry(x).or_insert((j, y));
            }
            cur = curve.add(cur, g);
        }
        let stride = 2 * baby_size + 1;
        let giant_step = curve.scalar_mul(g, stride);
        let mut cache = HashMap::with_capacity(4096);
        cache.insert(EcPoint::Inf, 0);
        cache.insert(g, 1);
        Self {
            curve,
            g,
            order,
            baby_size,
            baby_x_map,
            giant_step,
            cache,
            query_count: 0,
        }
    }

    pub fn queries(&self) -> u64 {
        self.query_count
    }

    pub fn reset_queries(&mut self) {
        self.query_count = 0;
    }

    fn dlog_private(&mut self, p: EcPoint) -> u64 {
        if let Some(&k) = self.cache.get(&p) {
            return k;
        }
        let stride = 2 * self.baby_size + 1;
        let max_i = self.order / stride + 2;
        let mut cur = p;
        let neg_giant = self.curve.neg(self.giant_step);
        let mut found = None;
        for i in 0..=max_i {
            match cur {
                EcPoint::Inf => {
                    found = Some((i * stride) % self.order);
                    break;
                }
                EcPoint::Affine(x, y) => {
                    if let Some(&(j, by)) = self.baby_x_map.get(&x) {
                        let base = (i * stride) % self.order;
                        let cand = if y == by {
                            (base + j) % self.order
                        } else {
                            (base + self.order - (j % self.order)) % self.order
                        };
                        if self.curve.scalar_mul(self.g, cand) == p {
                            found = Some(cand);
                            break;
                        }
                    }
                }
            }
            cur = self.curve.add(cur, neg_giant);
        }
        let k = found.expect("OpaqueCdhOracle: point not in <G>");
        if self.cache.len() < 65_536 {
            self.cache.insert(p, k);
        }
        k
    }

    /// Exact CDH oracle: given ([u]G, [v]G), returns [(u * v) mod N]G.
    pub fn cdh(&mut self, p: EcPoint, q: EcPoint) -> EcPoint {
        self.query_count += 1;
        if p == EcPoint::Inf || q == EcPoint::Inf {
            return EcPoint::Inf;
        }
        if p == self.g {
            return q;
        }
        if q == self.g {
            return p;
        }
        let u = self.dlog_private(p);
        let v = self.dlog_private(q);
        let uv = ((u as u128 * v as u128) % self.order as u128) as u64;
        let out = self.curve.scalar_mul(self.g, uv);
        if self.cache.len() < 65_536 {
            self.cache.insert(out, uv);
        }
        out
    }
}
