//! Exact Semaev summation polynomials `f_3` (`m = 2`) and `f_4` (`m = 3`) over `F_p`,
//! target-independent open-addressed `x`-coordinate pair index, and batch-inverted
//! coordinate-only `S_2` / `S_3` point decomposition collectors.

use crate::ec::{CurveFp, EcPoint};
use crate::field::{add_mod, batch_inv_mod, mul_mod, sub_mod, SplitMix64};

/// Semaev's 3-variable summation polynomial `f_3(X_1, X_2, X_3) mod p` on `y^2 = x^3 + a x + b`.
/// Vanishes iff there exist `P_1, P_2, P_3 in E(\bar{F}_p)` with `x(P_i) = X_i` and `P_1 + P_2 + P_3 = O`.
#[inline]
pub fn semaev_f3(curve: &CurveFp, x1: u64, x2: u64, x3: u64) -> u64 {
    let p = curve.p;
    let x12 = mul_mod(x1, x2, p);
    let x13 = mul_mod(x1, x3, p);
    let x23 = mul_mod(x2, x3, p);
    let sym2 = add_mod(add_mod(x12, x13, p), x23, p);
    let term1_root = sub_mod(sym2, curve.a, p);
    let term1 = mul_mod(term1_root, term1_root, p);

    let sym1 = add_mod(add_mod(x1, x2, p), x3, p);
    let sym3 = mul_mod(x12, x3, p);
    let four_sym1 = mul_mod(4 % p, sym1, p);
    let term2 = mul_mod(four_sym1, add_mod(sym3, curve.b, p), p);
    sub_mod(term1, term2, p)
}

/// Coefficients `(A_2, A_1, A_0)` of `f_3(X_1, X_2, Z) = A_2 Z^2 + A_1 Z + A_0 (mod p)`.
#[inline]
fn f3_quad_coeffs(curve: &CurveFp, x1: u64, x2: u64) -> (u64, u64, u64) {
    let p = curve.p;
    let diff = sub_mod(x1, x2, p);
    let a2 = mul_mod(diff, diff, p);
    let sum = add_mod(x1, x2, p);
    let prod = mul_mod(x1, x2, p);
    let prod_plus_a = add_mod(prod, curve.a, p);
    let two_b = add_mod(curve.b, curve.b, p);
    let inner1 = add_mod(mul_mod(prod_plus_a, sum, p), two_b, p);
    let a1 = sub_mod(0, add_mod(inner1, inner1, p), p);
    let prod_minus_a = sub_mod(prod, curve.a, p);
    let four_b = add_mod(two_b, two_b, p);
    let a0 = sub_mod(
        mul_mod(prod_minus_a, prod_minus_a, p),
        mul_mod(four_b, sum, p),
        p,
    );
    (a2, a1, a0)
}

/// Semaev's 4-variable summation polynomial `f_4(X_1, X_2, X_3, X_4) = Res_Z(f_3(X_1, X_2, Z), f_3(X_3, X_4, Z)) mod p`.
#[inline]
pub fn semaev_f4(curve: &CurveFp, x1: u64, x2: u64, x3: u64, x4: u64) -> u64 {
    let p = curve.p;
    let (a2, a1, a0) = f3_quad_coeffs(curve, x1, x2);
    let (b2, b1, b0) = f3_quad_coeffs(curve, x3, x4);
    let c20 = sub_mod(mul_mod(a2, b0, p), mul_mod(a0, b2, p), p);
    let c21 = sub_mod(mul_mod(a2, b1, p), mul_mod(a1, b2, p), p);
    let c10 = sub_mod(mul_mod(a1, b0, p), mul_mod(a0, b1, p), p);
    sub_mod(mul_mod(c20, c20, p), mul_mod(c21, c10, p), p)
}

#[derive(Clone, Copy, Debug)]
struct PairSlot {
    x_key: u64,
    y_val: u64,
    i: u16,
    j: u16,
    s1: i8,
    s2: i8,
}

const EMPTY_KEY: u64 = u64::MAX;

/// Target-independent `S_2` pair lookup table over `FB = {P_0, ..., P_{B-1}}`.
pub struct SemaevIndex {
    pub curve: CurveFp,
    pub fb: Vec<EcPoint>,
    slots: Vec<PairSlot>,
    mask: usize,
    pub setup_fp_muls: u64,
}

impl SemaevIndex {
    pub fn build(curve: CurveFp, fb: Vec<EcPoint>) -> Self {
        let b = fb.len();
        let num_pairs = b * (b.saturating_sub(1)); // (P_i + P_j) and (P_i - P_j) for i < j
        let cap = (num_pairs * 2).next_power_of_two().max(64);
        let mask = cap - 1;
        let mut slots = vec![
            PairSlot {
                x_key: EMPTY_KEY,
                y_val: 0,
                i: 0,
                j: 0,
                s1: 0,
                s2: 0,
            };
            cap
        ];

        // Batch-invert differences x_j - x_i in chunks of 512 for fast setup.
        let mut setup_fp_muls = 0u64;
        let mut chunk_pairs: Vec<(u16, u16, u64, u64, u64, u64)> = Vec::with_capacity(512);
        let mut diffs: Vec<u64> = Vec::with_capacity(512);

        let flush = |chunk: &mut Vec<(u16, u16, u64, u64, u64, u64)>,
                     ds: &mut Vec<u64>,
                     table: &mut [PairSlot],
                     muls_acc: &mut u64| {
            if chunk.is_empty() {
                return;
            }
            let (invs, inv_muls) = batch_inv_mod(ds, curve.p);
            *muls_acc += inv_muls;
            let p = curve.p;
            for (idx, &(i, j, x1, y1, x2, y2)) in chunk.iter().enumerate() {
                let inv_dx = invs[idx];
                // 1) P_i + P_j (s1 = +1, s2 = +1)
                let lam_plus = mul_mod(sub_mod(y2, y1, p), inv_dx, p);
                let xp = sub_mod(sub_mod(mul_mod(lam_plus, lam_plus, p), x1, p), x2, p);
                let yp = sub_mod(mul_mod(lam_plus, sub_mod(x1, xp, p), p), y1, p);
                Self::insert_slot(
                    table,
                    mask,
                    PairSlot {
                        x_key: xp,
                        y_val: yp,
                        i,
                        j,
                        s1: 1,
                        s2: 1,
                    },
                );

                // 2) P_i - P_j (s1 = +1, s2 = -1), y(-P_j) = p - y2
                let neg_y2 = p - y2;
                let lam_minus = mul_mod(sub_mod(neg_y2, y1, p), inv_dx, p);
                let xm = sub_mod(sub_mod(mul_mod(lam_minus, lam_minus, p), x1, p), x2, p);
                let ym = sub_mod(mul_mod(lam_minus, sub_mod(x1, xm, p), p), y1, p);
                Self::insert_slot(
                    table,
                    mask,
                    PairSlot {
                        x_key: xm,
                        y_val: ym,
                        i,
                        j,
                        s1: 1,
                        s2: -1,
                    },
                );
                *muls_acc += 6;
            }
            chunk.clear();
            ds.clear();
        };

        for i in 0..b {
            let (x1, y1) = match fb[i] {
                EcPoint::Affine { x, y } => (x, y),
                EcPoint::Infinity => unreachable!(),
            };
            for (j, fb_j) in fb.iter().enumerate().skip(i + 1) {
                let (x2, y2) = match *fb_j {
                    EcPoint::Affine { x, y } => (x, y),
                    EcPoint::Infinity => unreachable!(),
                };
                chunk_pairs.push((i as u16, j as u16, x1, y1, x2, y2));
                diffs.push(sub_mod(x2, x1, curve.p));
                if chunk_pairs.len() == 512 {
                    flush(&mut chunk_pairs, &mut diffs, &mut slots, &mut setup_fp_muls);
                }
            }
        }
        flush(&mut chunk_pairs, &mut diffs, &mut slots, &mut setup_fp_muls);

        Self {
            curve,
            fb,
            slots,
            mask,
            setup_fp_muls,
        }
    }

    #[inline]
    fn insert_slot(table: &mut [PairSlot], mask: usize, entry: PairSlot) {
        let mut pos = (SplitMix64::hash_u64(entry.x_key) as usize) & mask;
        loop {
            if table[pos].x_key == EMPTY_KEY {
                table[pos] = entry;
                return;
            }
            pos = (pos + 1) & mask;
        }
    }

    #[inline]
    fn lookup_pair(&self, rx: u64, ry: u64, forbid_k: Option<u16>) -> Option<(u16, u16, i8, i8)> {
        let mut pos = (SplitMix64::hash_u64(rx) as usize) & self.mask;
        let p = self.curve.p;
        loop {
            let slot = self.slots[pos];
            if slot.x_key == EMPTY_KEY {
                return None;
            }
            if slot.x_key == rx && forbid_k != Some(slot.i) && forbid_k != Some(slot.j) {
                if slot.y_val == ry {
                    return Some((slot.i, slot.j, slot.s1, slot.s2));
                }
                if add_mod(slot.y_val, ry, p) == 0 {
                    return Some((slot.i, slot.j, -slot.s1, -slot.s2));
                }
            }
            pos = (pos + 1) & self.mask;
        }
    }

    fn signed_fb_point(&self, idx: u16, sign: i8) -> EcPoint {
        let pt = self.fb[idx as usize];
        if sign >= 0 {
            pt
        } else {
            self.curve.neg(pt)
        }
    }

    /// Exact `m = 2` Semaev `S_2` decomposition: returns `(sorted [(col, sign); 2], fp_muls, f3_ok)`.
    pub fn decompose_m2(&self, target: EcPoint) -> (Option<[(u16, i8); 2]>, u64) {
        let (rx, ry) = match target {
            EcPoint::Affine { x, y } => (x, y),
            EcPoint::Infinity => return (None, 0),
        };
        if let Some((i, j, s1, s2)) = self.lookup_pair(rx, ry, None) {
            let xi = match self.fb[i as usize] {
                EcPoint::Affine { x, .. } => x,
                EcPoint::Infinity => unreachable!(),
            };
            let xj = match self.fb[j as usize] {
                EcPoint::Affine { x, .. } => x,
                EcPoint::Infinity => unreachable!(),
            };
            let f3 = semaev_f3(&self.curve, rx, xi, xj);
            assert_eq!(f3, 0, "Semaev f_3 algebraic check failed");
            let sum = self
                .curve
                .add(self.signed_fb_point(i, s1), self.signed_fb_point(j, s2));
            assert_eq!(sum, target, "EC m=2 decomposition replay mismatch");
            // Charge Semaev f_3 evaluation (11 F_p muls)
            (Some([(i, s1), (j, s2)]), 11)
        } else {
            (None, 2)
        }
    }

    /// Exact `m = 3` Semaev `S_3` decomposition over 3 distinct factor-base columns.
    /// Uses coordinate-only cyclic shift `k0 = hash(x(R)) mod B` for `S_B` column symmetry
    /// and mini-batch Montgomery inversion of `16` shifts at a time.
    pub fn decompose_m3(&self, target: EcPoint) -> (Option<[(u16, i8); 3]>, u64) {
        let (rx, ry) = match target {
            EcPoint::Affine { x, y } => (x, y),
            EcPoint::Infinity => return (None, 0),
        };
        let b = self.fb.len();
        let p = self.curve.p;
        let k0 = (SplitMix64::hash_u64(rx) as usize) % b;
        let mut fp_muls = 0u64;
        const BATCH: usize = 16;
        let mut offset = 0usize;
        let mut dx_buf = [0u64; BATCH];
        let mut k_buf = [0usize; BATCH];

        while offset < b {
            let chunk_len = (b - offset).min(BATCH);
            for slot in 0..chunk_len {
                let k = (k0 + offset + slot) % b;
                k_buf[slot] = k;
                let xk = match self.fb[k] {
                    EcPoint::Affine { x, .. } => x,
                    EcPoint::Infinity => unreachable!(),
                };
                dx_buf[slot] = sub_mod(xk, rx, p);
            }
            let (invs, inv_muls) = batch_inv_mod(&dx_buf[..chunk_len], p);
            fp_muls += inv_muls;

            for slot in 0..chunk_len {
                let k = k_buf[slot];
                let ku = k as u16;
                let (xk, yk) = match self.fb[k] {
                    EcPoint::Affine { x, y } => (x, y),
                    EcPoint::Infinity => unreachable!(),
                };
                if xk == rx {
                    continue;
                }
                let inv_dx = invs[slot];

                // Test s3 = +1: R - P_k = R + (-P_k), where -P_k = (xk, p - yk)
                let neg_yk = p - yk;
                let lam_minus = mul_mod(sub_mod(neg_yk, ry, p), inv_dx, p);
                let xm = sub_mod(sub_mod(mul_mod(lam_minus, lam_minus, p), rx, p), xk, p);
                let ym = sub_mod(mul_mod(lam_minus, sub_mod(rx, xm, p), p), ry, p);
                fp_muls += 3;
                if let Some((i, j, s1, s2)) = self.lookup_pair(xm, ym, Some(ku)) {
                    let triple = self.verify_and_sort_m3(target, rx, (i, s1), (j, s2), (ku, 1));
                    return (Some(triple), fp_muls + 17);
                }

                // Test s3 = -1: R + P_k
                let lam_plus = mul_mod(sub_mod(yk, ry, p), inv_dx, p);
                let xp = sub_mod(sub_mod(mul_mod(lam_plus, lam_plus, p), rx, p), xk, p);
                let yp = sub_mod(mul_mod(lam_plus, sub_mod(rx, xp, p), p), ry, p);
                fp_muls += 3;
                if let Some((i, j, s1, s2)) = self.lookup_pair(xp, yp, Some(ku)) {
                    let triple = self.verify_and_sort_m3(target, rx, (i, s1), (j, s2), (ku, -1));
                    return (Some(triple), fp_muls + 17);
                }
            }
            offset += chunk_len;
        }
        (None, fp_muls)
    }

    fn verify_and_sort_m3(
        &self,
        target: EcPoint,
        rx: u64,
        a: (u16, i8),
        b: (u16, i8),
        c: (u16, i8),
    ) -> [(u16, i8); 3] {
        let mut arr = [a, b, c];
        arr.sort_by_key(|x| x.0);
        debug_assert!(arr[0].0 < arr[1].0 && arr[1].0 < arr[2].0);
        let x0 = match self.fb[arr[0].0 as usize] {
            EcPoint::Affine { x, .. } => x,
            EcPoint::Infinity => unreachable!(),
        };
        let x1 = match self.fb[arr[1].0 as usize] {
            EcPoint::Affine { x, .. } => x,
            EcPoint::Infinity => unreachable!(),
        };
        let x2 = match self.fb[arr[2].0 as usize] {
            EcPoint::Affine { x, .. } => x,
            EcPoint::Infinity => unreachable!(),
        };
        let f4 = semaev_f4(&self.curve, rx, x0, x1, x2);
        assert_eq!(f4, 0, "Semaev f_4 algebraic check failed");
        let p01 = self.curve.add(
            self.signed_fb_point(arr[0].0, arr[0].1),
            self.signed_fb_point(arr[1].0, arr[1].1),
        );
        let p012 = self
            .curve
            .add(p01, self.signed_fb_point(arr[2].0, arr[2].1));
        assert_eq!(p012, target, "EC m=3 decomposition replay mismatch");
        arr
    }
}
