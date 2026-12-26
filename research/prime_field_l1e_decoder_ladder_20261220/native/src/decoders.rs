//! Four exact decoders on identical factor bases V and targets T:
//! (a) Direct enumeration O(B^{m-1})
//! (b) Pair-table MITM O(B^{ceil(m/2)})
//! (c) Structured-3SUM / NTT cyclic-convolution over Z/rZ (oracle-ceiling control)
//! (d) Algebraic split-graph m = 3 Semaev S_3 Horner

use std::collections::HashMap;

use crate::arith::{mod_add, mod_mul, mod_neg, mod_sub, OpCounter};
use crate::ec::{Curve, Point};
use crate::ntt::{cyclic_conv_ntt, cyclic_conv_sq_ntt};

#[derive(Clone, Debug)]
pub struct DecodeResult {
    pub count: u64,
    pub witness: Option<Vec<usize>>,
    pub ops: OpCounter,
}

/// (a) Direct enumeration decoder O(B^{m-1}).
pub struct DirectEnumDecoder {
    v_map: HashMap<Point, usize>,
    pub setup_ops: OpCounter,
}

impl DirectEnumDecoder {
    pub fn new(fb: &[Point]) -> Self {
        let mut v_map = HashMap::with_capacity(fb.len() * 2);
        for (idx, &pt) in fb.iter().enumerate() {
            v_map.insert(pt, idx);
        }
        Self {
            v_map,
            setup_ops: OpCounter::default(),
        }
    }

    pub fn decode_m3(&self, curve: &Curve, fb: &[Point], target: Point) -> DecodeResult {
        let mut ops = OpCounter::default();
        let mut count = 0u64;
        let mut witness = None;
        for (i, &vi) in fb.iter().enumerate() {
            let r_i = curve.sub(target, vi, &mut ops);
            for (j, &vj) in fb.iter().enumerate() {
                let need = curve.sub(r_i, vj, &mut ops);
                ops.table_lookups += 1;
                if let Some(&k) = self.v_map.get(&need) {
                    count += 1;
                    if witness.is_none() {
                        witness = Some(vec![i, j, k]);
                    }
                }
            }
        }
        DecodeResult {
            count,
            witness,
            ops,
        }
    }

    pub fn decode_m4(&self, curve: &Curve, fb: &[Point], target: Point) -> DecodeResult {
        let mut ops = OpCounter::default();
        let mut count = 0u64;
        let mut witness = None;
        for (i, &vi) in fb.iter().enumerate() {
            let r_i = curve.sub(target, vi, &mut ops);
            for (j, &vj) in fb.iter().enumerate() {
                let r_ij = curve.sub(r_i, vj, &mut ops);
                for (k, &vk) in fb.iter().enumerate() {
                    let need = curve.sub(r_ij, vk, &mut ops);
                    ops.table_lookups += 1;
                    if let Some(&l) = self.v_map.get(&need) {
                        count += 1;
                        if witness.is_none() {
                            witness = Some(vec![i, j, k, l]);
                        }
                    }
                }
            }
        }
        DecodeResult {
            count,
            witness,
            ops,
        }
    }
}

/// (b) Pair-table MITM decoder O(B^{ceil(m/2)}).
pub struct PairMitmDecoder {
    pair_map: HashMap<Point, (u64, (usize, usize))>,
    pair_list: Vec<(Point, usize, usize)>,
    pub setup_ops: OpCounter,
}

impl PairMitmDecoder {
    pub fn new(curve: &Curve, fb: &[Point]) -> Self {
        let b = fb.len();
        let mut ops = OpCounter::default();
        let mut pair_map: HashMap<Point, (u64, (usize, usize))> = HashMap::with_capacity(b * b * 2);
        let mut pair_list = Vec::with_capacity(b * b);
        for (i, &vi) in fb.iter().enumerate() {
            for (j, &vj) in fb.iter().enumerate() {
                let s = curve.add(vi, vj, &mut ops);
                pair_list.push((s, i, j));
                pair_map
                    .entry(s)
                    .and_modify(|e| e.0 += 1)
                    .or_insert((1, (i, j)));
            }
        }
        Self {
            pair_map,
            pair_list,
            setup_ops: ops,
        }
    }

    pub fn decode_m3(&self, curve: &Curve, fb: &[Point], target: Point) -> DecodeResult {
        let mut ops = OpCounter::default();
        let mut count = 0u64;
        let mut witness = None;
        for (k, &vk) in fb.iter().enumerate() {
            let need = curve.sub(target, vk, &mut ops);
            ops.table_lookups += 1;
            if let Some(&(c, (i, j))) = self.pair_map.get(&need) {
                count += c;
                if witness.is_none() {
                    witness = Some(vec![i, j, k]);
                }
            }
        }
        DecodeResult {
            count,
            witness,
            ops,
        }
    }

    pub fn decode_m4(&self, curve: &Curve, target: Point) -> DecodeResult {
        let mut ops = OpCounter::default();
        let mut count = 0u64;
        let mut witness = None;
        for &(s_kl, k, l) in &self.pair_list {
            let need = curve.sub(target, s_kl, &mut ops);
            ops.table_lookups += 1;
            if let Some(&(c, (i, j))) = self.pair_map.get(&need) {
                count += c;
                if witness.is_none() {
                    witness = Some(vec![i, j, k, l]);
                }
            }
        }
        DecodeResult {
            count,
            witness,
            ops,
        }
    }
}

/// (c) Structured-3SUM / NTT cyclic-convolution decoder over Z/rZ.
/// ORACLE-CEILING CONTROL: requires oracle discrete logs log_G(V) and log_G(T).
pub struct NttConvDecoder {
    pub conv2: Vec<u64>,
    pub conv_m: Vec<u64>,
    pub setup_ops: OpCounter,
    pub n_ntt: usize,
}

impl NttConvDecoder {
    pub fn new(fb_logs: &[u64], r: usize, m: usize) -> Self {
        assert!(m == 3 || m == 4);
        let mut ind = vec![0u64; r];
        for &lg in fb_logs {
            ind[lg as usize] += 1;
        }
        let mut ops = OpCounter::default();
        let conv2 = cyclic_conv_sq_ntt(&ind, r, &mut ops);
        let conv_m = if m == 3 {
            cyclic_conv_ntt(&conv2, &ind, r, &mut ops)
        } else {
            cyclic_conv_sq_ntt(&conv2, r, &mut ops)
        };
        Self {
            conv2,
            conv_m,
            setup_ops: ops,
            n_ntt: (2 * r).next_power_of_two(),
        }
    }

    pub fn decode(&self, target_log: u64) -> DecodeResult {
        let ops = OpCounter {
            table_lookups: 1,
            ..OpCounter::default()
        };
        DecodeResult {
            count: self.conv_m[target_log as usize],
            witness: None,
            ops,
        }
    }

    /// Exact verification: conv2[s] == #{(u, v) in V^2 : (u + v) mod r == s} for all s in 0..r.
    pub fn verify_conv2_identity(&self, fb_logs: &[u64], r: usize) -> usize {
        let mut expected = vec![0u64; r];
        for &u in fb_logs {
            for &v in fb_logs {
                let s = ((u + v) % (r as u64)) as usize;
                expected[s] += 1;
            }
        }
        let mut mismatches = 0usize;
        for (&got, &exp) in self.conv2.iter().zip(expected.iter()) {
            if got != exp {
                mismatches += 1;
            }
        }
        mismatches
    }
}

/// (d) Algebraic split-graph m = 3 Semaev S_3 Horner decoder.
/// Precomputes S_3(x_i, x_j, X) = c2 * X^2 + c1 * X + c0 for all unordered pairs i < j
/// and 2 * V_i for i == j. Evaluates via Horner's rule at x(T - V_k) and checks affine sign.
pub struct SplitHornerM3Decoder {
    /// (i, j, c2, c1, c0) for 0 <= i < j < B
    pair_polys: Vec<(usize, usize, u64, u64, u64)>,
    /// 2 * V_i for 0 <= i < B
    doubles: Vec<Point>,
    pub setup_ops: OpCounter,
}

impl SplitHornerM3Decoder {
    pub fn new(curve: &Curve, fb: &[Point]) -> Self {
        let b = fb.len();
        let p = curve.p;
        let a = curve.a;
        let bc = curve.b;
        let mut ops = OpCounter::default();

        let mut doubles = Vec::with_capacity(b);
        for &vi in fb {
            doubles.push(curve.add(vi, vi, &mut ops));
        }

        let mut pair_polys = Vec::with_capacity(b * b.saturating_sub(1) / 2);
        let two_bc = mod_add(bc, bc, p);
        let four_bc = mod_add(two_bc, two_bc, p);
        ops.fp_adds += 2;

        for i in 0..b {
            let x1 = match fb[i] {
                Point::Affine(x, _) => x,
                Point::Inf => unreachable!("factor base contains only affine points"),
            };
            for (j, &vj) in fb.iter().enumerate().skip(i + 1) {
                let x2 = match vj {
                    Point::Affine(x, _) => x,
                    Point::Inf => unreachable!("factor base contains only affine points"),
                };
                // S_3(x1, x2, X) = (x1 - x2)^2 X^2 - 2((x1 + x2)(x1 x2 + A) + 2 B) X
                //                  + ((x1 x2 - A)^2 - 4 B (x1 + x2))
                let dx = mod_sub(x1, x2, p);
                let c2 = mod_mul(dx, dx, p);
                let sx = mod_add(x1, x2, p);
                let px = mod_mul(x1, x2, p);
                let px_plus_a = mod_add(px, a, p);
                let inner = mod_add(mod_mul(sx, px_plus_a, p), two_bc, p);
                let c1 = mod_neg(mod_add(inner, inner, p), p);
                let px_minus_a = mod_sub(px, a, p);
                let c0 = mod_sub(mod_mul(px_minus_a, px_minus_a, p), mod_mul(four_bc, sx, p), p);
                ops.fp_muls += 5;
                ops.fp_adds += 7;
                pair_polys.push((i, j, c2, c1, c0));
            }
        }

        Self {
            pair_polys,
            doubles,
            setup_ops: ops,
        }
    }

    pub fn decode_m3(&self, curve: &Curve, fb: &[Point], target: Point) -> DecodeResult {
        let p = curve.p;
        let mut ops = OpCounter::default();
        let mut count = 0u64;
        let mut witness = None;

        for (k, &vk) in fb.iter().enumerate() {
            let r_k = curve.sub(target, vk, &mut ops);
            match r_k {
                Point::Inf => {
                    // Since V is negation-free and r is odd prime, V_i + V_j != Inf for all i, j.
                }
                Point::Affine(xk, _) => {
                    // Check i == j
                    for (i, &dbl) in self.doubles.iter().enumerate() {
                        ops.table_lookups += 1;
                        if dbl == r_k {
                            count += 1;
                            if witness.is_none() {
                                witness = Some(vec![i, i, k]);
                            }
                        }
                    }
                    // Check i < j via Horner evaluation of S_3(x_i, x_j, x_k)
                    for &(i, j, c2, c1, c0) in &self.pair_polys {
                        let h1 = mod_add(mod_mul(c2, xk, p), c1, p);
                        let val = mod_add(mod_mul(h1, xk, p), c0, p);
                        ops.fp_muls += 2;
                        ops.fp_adds += 2;
                        if val == 0 {
                            // Verify exact affine sign V_i + V_j == R_k
                            let s = curve.add(fb[i], fb[j], &mut ops);
                            if s == r_k {
                                count += 2; // (i, j, k) and (j, i, k)
                                if witness.is_none() {
                                    witness = Some(vec![i, j, k]);
                                }
                            }
                        }
                    }
                }
            }
        }

        DecodeResult {
            count,
            witness,
            ops,
        }
    }
}
