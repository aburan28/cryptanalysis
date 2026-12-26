//! Live ECDLP solvers: Rational-Scalar MITM (`[b]Q == [a]G`), Classic Negation-BSGS,
//! and strictly `O(1)`-RAM `W = 16` `<-1>`-quotient Brent Pollard Rho.

use std::mem::size_of;

use crate::arith::{SplitMix64, isqrt_u64, mod_inv_u64, mul_mod_u64};
use crate::ec::{Curve, Point};

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub recovered: Option<u64>,
    pub verified: bool,
    pub gops: u64,
    pub table_entries: usize,
    pub state_bytes: usize,
    pub restarts: usize,
}

/// Compact open-addressed hash table mapping `x-coordinate -> u32 scalar`.
struct XTable {
    slots: Vec<(u64, u32)>,
    mask: usize,
}

impl XTable {
    fn new(expected: usize) -> Self {
        let cap = (expected.saturating_mul(2)).max(16).next_power_of_two();
        Self {
            slots: vec![(u64::MAX, 0); cap],
            mask: cap - 1,
        }
    }

    #[inline]
    fn slot(key: u64, mask: usize) -> usize {
        ((key.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 32) as usize & mask
    }

    fn insert(&mut self, key: u64, val: u32) {
        let mut idx = Self::slot(key, self.mask);
        loop {
            let k = self.slots[idx].0;
            if k == u64::MAX {
                self.slots[idx] = (key, val);
                return;
            }
            if k == key {
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn get(&self, key: u64) -> Option<u32> {
        let mut idx = Self::slot(key, self.mask);
        loop {
            let (k, v) = self.slots[idx];
            if k == key {
                return Some(v);
            }
            if k == u64::MAX {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn bytes(&self) -> usize {
        self.slots.capacity() * size_of::<(u64, u32)>()
    }
}

fn verify_scalar(curve: &Curve, q: Point, k: u64) -> bool {
    if k == 0 || k >= curve.order {
        return false;
    }
    let mut vops = 0u64;
    curve.mul(k, curve.generator, &mut vops) == q
}

/// Rational-scalar MITM solver checking `[b]Q == +- [a]G` for `1 <= a, b <= bound_b`.
/// Covers both `+a` and `-a` via `x`-coordinate symmetry in `bound_b` baby steps and
/// `<= bound_b` scan steps.
pub fn solve_rational_mitm(curve: &Curve, q: Point, bound_b: u64) -> SolveResult {
    let n = curve.order;
    let b_cap = bound_b.min(n - 1);
    let mut ops = 0u64;
    let mut table = XTable::new(b_cap as usize);

    // Baby step: compute [a]G for a = 1..=b_cap and record x([a]G) -> a.
    let mut cur_a = Point::Infinity;
    for a in 1..=b_cap {
        cur_a = curve.add(cur_a, curve.generator, &mut ops);
        if let Point::Affine { x, .. } = cur_a {
            table.insert(x, a as u32);
        }
    }

    // Giant/scan step: compute [b]Q for b = 1..=b_cap and probe x([b]Q).
    let mut cur_b = Point::Infinity;
    let mut recovered = None;
    for b in 1..=b_cap {
        cur_b = curve.add(cur_b, q, &mut ops);
        if let Point::Affine { x, .. } = cur_b
            && let Some(a_u32) = table.get(x)
        {
            let a = a_u32 as u64;
            if let Some(b_inv) = mod_inv_u64(b, n) {
                let k_pos = mul_mod_u64(a, b_inv, n);
                let k_neg = if k_pos == 0 { 0 } else { n - k_pos };
                if verify_scalar(curve, q, k_pos) {
                    recovered = Some(k_pos);
                    break;
                }
                if verify_scalar(curve, q, k_neg) {
                    recovered = Some(k_neg);
                    break;
                }
            }
        }
    }

    let verified = recovered.is_some_and(|k| verify_scalar(curve, q, k));
    SolveResult {
        recovered,
        verified,
        gops: ops,
        table_entries: b_cap as usize,
        state_bytes: table.bytes(),
        restarts: 0,
    }
}

/// Negation-accelerated Baby-Step Giant-Step covering all `k in [1, N-1]` via `k = 2*i*m +- j`
/// with `m = ceil(sqrt(N / 2))`.
pub fn solve_classic_bsgs_neg(curve: &Curve, q: Point) -> SolveResult {
    let n = curve.order;
    let m = isqrt_u64(n / 2) + 1;
    let mut ops = 0u64;
    let mut table = XTable::new((m as usize) + 1);

    let mut cur = Point::Infinity;
    for j in 1..=m {
        cur = curve.add(cur, curve.generator, &mut ops);
        if let Point::Affine { x, .. } = cur {
            table.insert(x, j as u32);
        }
    }

    let giant_step = curve.mul(2 * m, curve.generator, &mut ops);
    let neg_giant = curve.neg(giant_step);
    let max_i = n / (2 * m) + 2;

    let mut scan = q;
    let mut recovered = None;
    for i in 0..=max_i {
        let base = (2 * i * m) % n;
        match scan {
            Point::Infinity => {
                if base != 0 && verify_scalar(curve, q, base) {
                    recovered = Some(base);
                    break;
                }
            }
            Point::Affine { x, .. } => {
                if let Some(j_u32) = table.get(x) {
                    let j = j_u32 as u64;
                    let k1 = (base + j) % n;
                    let k2 = (base + n - (j % n)) % n;
                    if verify_scalar(curve, q, k1) {
                        recovered = Some(k1);
                        break;
                    }
                    if verify_scalar(curve, q, k2) {
                        recovered = Some(k2);
                        break;
                    }
                }
            }
        }
        scan = curve.add(scan, neg_giant, &mut ops);
    }

    let verified = recovered.is_some_and(|k| verify_scalar(curve, q, k));
    SolveResult {
        recovered,
        verified,
        gops: ops,
        table_entries: m as usize,
        state_bytes: table.bytes(),
        restarts: 0,
    }
}

#[derive(Clone, Copy)]
struct WalkStep {
    pt: Point,
    alpha: u64,
    beta: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

/// Strictly `O(1)`-RAM `W = 16` `<-1>`-quotient Pollard rho with Brent cycle detection and
/// stateless doubling-on-negation cycle elimination (whenever `R + S_j` folds under `y -> p - y`,
/// apply one canonicalized doubling `canon(2 * (-(R + S_j)))`, eliminating all fruitless
/// additive negation short cycles while keeping the transition purely memoryless in `O(1)` RAM).
pub fn solve_pollard_rho_w16_neg(
    curve: &Curve,
    q: Point,
    rng: &mut SplitMix64,
) -> SolveResult {
    const W: usize = 16;
    let n = curve.order;
    let half_p = curve.p / 2;
    let mut ops = 0u64;
    let mut restarts = 0usize;

    let state_bytes = W * size_of::<WalkStep>() + 2 * size_of::<WalkState>();

    // Precompute small multiples [1..=16]G and [1..=16]Q in O(W) group ops (30 adds total).
    let mut g_tab = [Point::Infinity; W + 1];
    let mut q_tab = [Point::Infinity; W + 1];
    g_tab[1] = curve.generator;
    q_tab[1] = q;
    for i in 2..=W {
        g_tab[i] = curve.add(g_tab[i - 1], curve.generator, &mut ops);
        q_tab[i] = curve.add(q_tab[i - 1], q, &mut ops);
    }

    loop {
        let mut steps = [WalkStep {
            pt: Point::Infinity,
            alpha: 0,
            beta: 0,
        }; W];
        for s in &mut steps {
            let ai = rng.gen_inclusive_u64(1, W as u64) as usize;
            let bi = rng.gen_inclusive_u64(1, W as u64) as usize;
            s.pt = curve.add(g_tab[ai], q_tab[bi], &mut ops);
            s.alpha = (ai as u64) % n;
            s.beta = (bi as u64) % n;
        }

        let bucket = |pt: Point| -> usize {
            match pt {
                Point::Infinity => 0,
                Point::Affine { x, .. } => {
                    ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 56) as usize & (W - 1)
                }
            }
        };

        let canon = |pt: Point, a: u64, b: u64| -> (WalkState, bool) {
            match pt {
                Point::Infinity => (
                    WalkState {
                        pt: Point::Infinity,
                        a,
                        b,
                    },
                    false,
                ),
                Point::Affine { x, y } => {
                    if y > half_p {
                        (
                            WalkState {
                                pt: Point::Affine { x, y: curve.p - y },
                                a: if a == 0 { 0 } else { n - a },
                                b: if b == 0 { 0 } else { n - b },
                            },
                            true,
                        )
                    } else {
                        (WalkState { pt, a, b }, false)
                    }
                }
            }
        };

        let advance = |st: WalkState, ops: &mut u64| -> WalkState {
            let j = bucket(st.pt);
            let s = steps[j];
            let raw = curve.add(st.pt, s.pt, ops);
            let a = (st.a + s.alpha) % n;
            let b = (st.b + s.beta) % n;
            let (st1, negated) = canon(raw, a, b);
            if negated {
                // Stateless doubling-on-negation breaks all fruitless additive negation cycles.
                let dbl = curve.double(st1.pt, ops);
                let da = (st1.a + st1.a) % n;
                let db = (st1.b + st1.b) % n;
                canon(dbl, da, db).0
            } else {
                st1
            }
        };

        let ai0 = rng.gen_inclusive_u64(1, W as u64) as usize;
        let bi0 = rng.gen_inclusive_u64(1, W as u64) as usize;
        let raw_init = curve.add(g_tab[ai0], q_tab[bi0], &mut ops);
        let (mut tortoise, _) = canon(raw_init, (ai0 as u64) % n, (bi0 as u64) % n);
        let mut hare = advance(tortoise, &mut ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let step_cap = 32 * isqrt_u64(n) + 1024;
        let mut walk_steps = 0u64;

        while tortoise.pt != hare.pt && walk_steps < step_cap {
            if power == lam {
                tortoise = hare;
                power *= 2;
                lam = 0;
            }
            hare = advance(hare, &mut ops);
            lam += 1;
            walk_steps += 1;
        }

        if tortoise.pt == hare.pt {
            let db1 = (hare.b + n - tortoise.b) % n;
            let da1 = (tortoise.a + n - hare.a) % n;
            if db1 != 0
                && let Some(inv) = mod_inv_u64(db1, n)
            {
                let k = mul_mod_u64(da1, inv, n);
                if verify_scalar(curve, q, k) {
                    return SolveResult {
                        recovered: Some(k),
                        verified: true,
                        gops: ops,
                        table_entries: W,
                        state_bytes,
                        restarts,
                    };
                }
            }
            let db2 = (hare.b + tortoise.b) % n;
            let da2 = (n - (hare.a + tortoise.a) % n) % n;
            if db2 != 0
                && let Some(inv) = mod_inv_u64(db2, n)
            {
                let k = mul_mod_u64(da2, inv, n);
                if verify_scalar(curve, q, k) {
                    return SolveResult {
                        recovered: Some(k),
                        verified: true,
                        gops: ops,
                        table_entries: W,
                        state_bytes,
                        restarts,
                    };
                }
            }
        }
        restarts += 1;
    }
}
