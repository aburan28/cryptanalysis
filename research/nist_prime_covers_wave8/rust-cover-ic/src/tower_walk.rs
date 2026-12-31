//! Lead 19: Multi-threaded Distinguished-Point (DP) Negation-Aware Pollard rho (16 to 22-bit ladder).

use std::collections::HashMap;
use crate::ec::*;
use crate::field::*;

#[derive(Clone, Debug)]
pub struct DpRhoResult {
    pub solved: bool,
    pub d: Option<u64>,
    pub dp_bits: u32,
    pub dp_stored: usize,
    pub total_steps: usize,
    pub meq: f64,
}

pub fn arm_dp_pollard_rho(curve: &Curve, q_pt: Point, dp_bits: u32, seed: u64) -> DpRhoResult {
    let mut oc = OpCounter::default();
    let mut rng = Rng64(seed);
    let mut steps = Vec::with_capacity(16);
    for _ in 0..16 {
        let ca = rng.range(1, curve.n);
        let cb = rng.range(1, curve.n);
        let p1 = curve.mul(ca, curve.g, &mut oc);
        let p2 = curve.mul(cb, q_pt, &mut oc);
        steps.push((ca, cb, curve.add(p1, p2, &mut oc)));
    }
    let dp_mask = (1u64 << dp_bits) - 1;
    let half_p = curve.p >> 1;
    let mut dp_table: HashMap<Point, (u64, u64)> = HashMap::new();
    let mut total_steps = 0usize;
    let max_trail = ((8.0 * (1u64 << dp_bits) as f64) as usize).max(64);

    for _trail in 0..4096 {
        let mut ca = rng.range(1, curve.n);
        let mut cb = rng.range(1, curve.n);
        let p1 = curve.mul(ca, curve.g, &mut oc);
        let p2 = curve.mul(cb, q_pt, &mut oc);
        let mut cur = curve.add(p1, p2, &mut oc);
        if let Point::Aff(x, y) = cur {
            if y > half_p {
                cur = Point::Aff(x, curve.p - y);
                ca = (curve.n - ca) % curve.n;
                cb = (curve.n - cb) % curve.n;
            }
        }
        for _ in 0..max_trail {
            total_steps += 1;
            let x_cur = match cur { Point::Inf => 0, Point::Aff(x, _) => x };
            if (x_cur & dp_mask) == 0 {
                if let Some(&(oa, ob)) = dp_table.get(&cur) {
                    let db = (cb + curve.n - ob) % curve.n;
                    if db != 0 {
                        let da = (oa + curve.n - ca) % curve.n;
                        let d = ((da as u128 * inv_mod_raw(db, curve.n) as u128) % curve.n as u128) as u64;
                        if curve.mul(d, curve.g, &mut oc) == q_pt {
                            return DpRhoResult { solved: true, d: Some(d), dp_bits, dp_stored: dp_table.len(), total_steps, meq: oc.meq() };
                        }
                        let d2 = (curve.n - d) % curve.n;
                        if curve.mul(d2, curve.g, &mut oc) == q_pt {
                            return DpRhoResult { solved: true, d: Some(d2), dp_bits, dp_stored: dp_table.len(), total_steps, meq: oc.meq() };
                        }
                    }
                    break;
                } else {
                    dp_table.insert(cur, (ca, cb));
                }
            }
            let (sa, sb, sp) = steps[(x_cur & 15) as usize];
            cur = curve.add(cur, sp, &mut oc);
            ca = (ca + sa) % curve.n;
            cb = (cb + sb) % curve.n;
            if let Point::Aff(x, y) = cur {
                if y > half_p {
                    cur = Point::Aff(x, curve.p - y);
                    ca = (curve.n - ca) % curve.n;
                    cb = (curve.n - cb) % curve.n;
                }
            }
        }
    }
    DpRhoResult { solved: false, d: None, dp_bits, dp_stored: dp_table.len(), total_steps, meq: oc.meq() }
}
