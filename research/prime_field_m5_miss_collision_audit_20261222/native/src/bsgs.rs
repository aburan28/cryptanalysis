//! Textbook Baby-Step Giant-Step (BSGS) over `E(F_p)` using a packed flat
//! open-addressed hash table (`m = ceil(sqrt(r))`, `O(sqrt(r))` time and memory).

use std::mem::size_of;
use std::time::Instant;

use crate::ec::{mod_add, mod_neg, peak_rss_kb, Curve, OpCounters, Point};

const EMPTY_SLOT: u64 = u64::MAX;

#[inline]
fn fib_mix(x: u64) -> u64 {
    x.wrapping_mul(0x9E37_79B9_7F4A_7C15)
}

#[derive(Clone, Debug, Default)]
pub struct BsgsOutcome {
    pub recovered_x: Option<u64>,
    pub baby_steps: u64,
    pub giant_steps: u64,
    pub table_bytes_est: usize,
    pub peak_rss_kb: u64,
    pub tb_counters: OpCounters,
    pub sr_counters: OpCounters,
    pub tb_wall_ns: u64,
    pub sr_wall_ns: u64,
}

fn isqrt_ceil(n: u64) -> u64 {
    let mut s = (n as f64).sqrt() as u64;
    while s.saturating_mul(s) < n {
        s += 1;
    }
    while s > 0 && (s - 1).saturating_mul(s - 1) >= n {
        s -= 1;
    }
    s
}

pub fn solve_bsgs(curve: &Curve, q: Point) -> BsgsOutcome {
    let m = isqrt_ceil(curve.r);
    let m_usize = m as usize;
    let mut out = BsgsOutcome::default();

    let t_tb0 = Instant::now();
    let cap = (m_usize.saturating_mul(2)).next_power_of_two().max(16);
    let mask = cap - 1;
    // Pack `(x << 32) | baby_j` (keys are < 2^29, baby_j < 2^15).
    let mut slots = vec![EMPTY_SLOT; cap];
    let mut cur = Point::Infinity;
    for j in 0..m {
        if let Point::Affine { x, .. } = cur {
            out.tb_counters.table_ops += 1;
            let mut slot = ((fib_mix(x) >> 32) as usize) & mask;
            loop {
                let s = slots[slot];
                if s == EMPTY_SLOT {
                    slots[slot] = (x << 32) | j;
                    break;
                }
                if (s >> 32) == x {
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
        cur = curve.add_counted(cur, curve.g, &mut out.tb_counters);
        out.baby_steps += 1;
    }
    let neg_mg = match cur {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: mod_neg(y, curve.p),
        },
    };
    out.table_bytes_est = slots.capacity() * size_of::<u64>();
    out.tb_wall_ns = t_tb0.elapsed().as_nanos() as u64;

    let t_sr0 = Instant::now();
    let mut gamma = q;
    for i in 0..=m {
        out.giant_steps += 1;
        match gamma {
            Point::Infinity => {
                out.recovered_x = Some((i * m) % curve.r);
                break;
            }
            Point::Affine { x, y } => {
                out.sr_counters.table_ops += 1;
                let mut slot = ((fib_mix(x) >> 32) as usize) & mask;
                loop {
                    let s = slots[slot];
                    if s == EMPTY_SLOT {
                        break;
                    }
                    if (s >> 32) == x {
                        let j = s & 0xFFFF_FFFF;
                        let jg = curve.scalar_mul_counted(j, curve.g, &mut out.sr_counters);
                        if jg == (Point::Affine { x, y }) {
                            out.recovered_x = Some(mod_add((i * m) % curve.r, j, curve.r));
                            out.sr_wall_ns = t_sr0.elapsed().as_nanos() as u64;
                            out.peak_rss_kb = peak_rss_kb();
                            return out;
                        } else {
                            // Opposite sign: gamma = -jG => x = i*m - j (mod r)
                            let base = (i * m) % curve.r;
                            let cand = if base >= j {
                                base - j
                            } else {
                                base + curve.r - j
                            };
                            if curve.scalar_mul_raw(cand, curve.g) == q {
                                out.recovered_x = Some(cand);
                                out.sr_wall_ns = t_sr0.elapsed().as_nanos() as u64;
                                out.peak_rss_kb = peak_rss_kb();
                                return out;
                            }
                        }
                    }
                    slot = (slot + 1) & mask;
                }
            }
        }
        gamma = curve.add_counted(gamma, neg_mg, &mut out.sr_counters);
    }
    out.sr_wall_ns = t_sr0.elapsed().as_nanos() as u64;
    out.peak_rss_kb = peak_rss_kb();
    out
}
