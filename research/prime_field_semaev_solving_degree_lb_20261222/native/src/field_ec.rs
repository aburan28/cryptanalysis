#![forbid(unsafe_code)]

use std::collections::HashSet;

/// Deterministic SplitMix64 stream keyed by master seed and domain tag.
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn from_seed_and_domain(master: u64, domain: u64, salt: u64) -> Self {
        let mut r = Self {
            state: master ^ domain.rotate_left(17) ^ salt.wrapping_mul(0x9E37_79B9_7F4A_7C15),
        };
        let _ = r.next_u64();
        let _ = r.next_u64();
        r
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn range_usize(&mut self, upper: usize) -> usize {
        assert!(upper > 0);
        (self.next_u64() % (upper as u64)) as usize
    }

    #[inline]
    pub fn nonzero_fp(&mut self, p: u64) -> u64 {
        1 + (self.next_u64() % (p - 1))
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - (a % p) }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

#[inline]
pub fn fp_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    fp_pow(a % p, p - 2, p)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub class_name: &'static str,
    pub expected_j: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt {
    Inf,
    Aff(u64, u64),
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64, class_name: &'static str, expected_j: u64) -> Self {
        let c = Self {
            p,
            a: a % p,
            b: b % p,
            class_name,
            expected_j: expected_j % p,
        };
        assert_eq!(c.j_invariant(), Some(c.expected_j));
        c
    }

    pub fn j_invariant(&self) -> Option<u64> {
        let p = self.p;
        let a3 = fp_mul(fp_mul(self.a, self.a, p), self.a, p);
        let b2 = fp_mul(self.b, self.b, p);
        let disc = fp_add(fp_mul(4 % p, a3, p), fp_mul(27 % p, b2, p), p);
        if disc == 0 {
            return None;
        }
        let num = fp_mul(1728 % p, fp_mul(4 % p, a3, p), p);
        Some(fp_mul(num, fp_inv(disc, p), p))
    }

    pub fn is_on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::Inf => true,
            Pt::Aff(x, y) => {
                let p = self.p;
                let lhs = fp_mul(y, y, p);
                let x2 = fp_mul(x, x, p);
                let x3 = fp_mul(x2, x, p);
                let rhs = fp_add(fp_add(x3, fp_mul(self.a, x, p), p), self.b, p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Pt) -> Pt {
        match pt {
            Pt::Inf => Pt::Inf,
            Pt::Aff(x, y) => Pt::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        let p = self.p;
        match (p1, p2) {
            (Pt::Inf, q) => q,
            (q, Pt::Inf) => q,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Pt::Inf;
                    }
                    let num = fp_add(fp_mul(3 % p, fp_mul(x1, x1, p), p), self.a, p);
                    let den = fp_inv(fp_add(y1, y1, p), p);
                    let lam = fp_mul(num, den, p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Pt::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_inv(fp_sub(x2, x1, p), p);
                    let lam = fp_mul(num, den, p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Pt::Aff(x3, y3)
                }
            }
        }
    }

    /// Enumerate one canonical representative `(x, y)` (`1 <= y <= (p-1)/2`) for every
    /// non-zero, non-2-torsion rational abscissa `x in [1, p-1]` on `E(F_p)`.
    pub fn enumerate_canonical_abscissa_points(&self) -> Vec<(u64, u64)> {
        let p = self.p;
        // Build quadratic residue square-root lookup table in O(p)
        let mut sqrt_tbl = vec![0u64; p as usize];
        let half = (p - 1) / 2;
        for y in 1..=half {
            let sq = fp_mul(y, y, p) as usize;
            sqrt_tbl[sq] = y;
        }
        let mut out = Vec::with_capacity((p / 2) as usize);
        for x in 1..p {
            let x2 = fp_mul(x, x, p);
            let x3 = fp_mul(x2, x, p);
            let rhs = fp_add(fp_add(x3, fp_mul(self.a, x, p), p), self.b, p);
            if rhs != 0 {
                let y = sqrt_tbl[rhs as usize];
                if y != 0 {
                    out.push((x, y));
                }
            }
        }
        out
    }
}

/// Sample `d` distinct non-2-torsion curve points `(x_j, y_j)` with distinct abscissae `x_j != 0`.
pub fn sample_factor_base(pool: &[(u64, u64)], d: usize, rng: &mut Rng) -> Vec<(u64, u64)> {
    assert!(pool.len() >= d + 16);
    let mut indices: Vec<usize> = (0..pool.len()).collect();
    for i in 0..d {
        let j = i + rng.range_usize(pool.len() - i);
        indices.swap(i, j);
    }
    let mut fb: Vec<(u64, u64)> = indices[..d].iter().map(|&idx| pool[idx]).collect();
    fb.sort_unstable_by_key(|pt| pt.0);
    fb
}

/// Compute the exact set of all non-zero abscissae `x(R)` reachable as `-(±P_{i_1} ± ... ± P_{i_m})`
/// from the `2d` signed points above `B` (exact ground-truth decomposition oracle).
pub fn exhaust_decomposable_abscissae(curve: &Curve, fb_pts: &[(u64, u64)], m: usize) -> HashSet<u64> {
    let mut signed = Vec::with_capacity(fb_pts.len() * 2);
    for &(x, y) in fb_pts {
        signed.push(Pt::Aff(x, y));
        signed.push(Pt::Aff(x, fp_neg(y, curve.p)));
    }
    let mut out = HashSet::new();
    fn rec(
        curve: &Curve,
        signed: &[Pt],
        start: usize,
        rem: usize,
        acc: Pt,
        out: &mut HashSet<u64>,
    ) {
        if rem == 0 {
            if let Pt::Aff(x, _) = acc {
                out.insert(x);
            }
            return;
        }
        for idx in start..signed.len() {
            let nxt = curve.add(acc, signed[idx]);
            rec(curve, signed, idx, rem - 1, nxt, out);
        }
    }
    rec(curve, &signed, 0, m, Pt::Inf, &mut out);
    out
}

/// Sample a guaranteed decomposing `SAT` tuple `(R, [Q_1, ..., Q_m])` with `Q_1 + ... + Q_m + R = O`,
/// `Q_i in pi_x^{-1}(B)`, `R = (x_R, y_R)` finite (`x_R != 0, y_R != 0`), and pairwise distinct abscissae
/// among `(Q_1, ..., Q_m, R)` whenever `d >= m` (or non-opposite pairs when `d < m`) so Riemann-Roch
/// curve section construction is non-degenerate.
pub fn sample_sat_target(
    curve: &Curve,
    fb_pts: &[(u64, u64)],
    m: usize,
    rng: &mut Rng,
) -> ((u64, u64), Vec<(u64, u64)>) {
    let d = fb_pts.len();
    for _attempt in 0..4096 {
        let mut chosen = Vec::with_capacity(m);
        if d >= m {
            let mut perm: Vec<usize> = (0..d).collect();
            for i in 0..m {
                let j = i + rng.range_usize(d - i);
                perm.swap(i, j);
            }
            for &idx in &perm[..m] {
                let (x, y) = fb_pts[idx];
                let sy = if (rng.next_u64() & 1) == 0 { y } else { fp_neg(y, curve.p) };
                chosen.push((x, sy));
            }
        } else {
            for _ in 0..m {
                let (x, y) = fb_pts[rng.range_usize(d)];
                // Keep consistent sign for repeated x so P_i + P_j != O!
                chosen.push((x, y));
            }
        }
        let mut sum = Pt::Inf;
        let mut bad_prefix = false;
        for &(x, y) in &chosen {
            sum = curve.add(sum, Pt::Aff(x, y));
            if matches!(sum, Pt::Inf) {
                bad_prefix = true;
                break;
            }
        }
        if bad_prefix {
            continue;
        }
        if let Pt::Aff(xs, ys) = sum {
            if xs != 0 && ys != 0 && !chosen.iter().any(|&(qx, _)| qx == xs) {
                let r_pt = (xs, fp_neg(ys, curve.p));
                debug_assert!(curve.is_on_curve(Pt::Aff(r_pt.0, r_pt.1)));
                return (r_pt, chosen);
            }
        }
    }
    panic!("failed to sample non-degenerate SAT target");
}

/// Sample a guaranteed non-decomposing `UNSAT` target `R = (x_R, y_R) in E(F_p)` with
/// `x_R notin decomposable_x`, together with an off-base reference curve decomposition
/// `Q'_1 + ... + Q'_m + R' = O` for the planted curve-syzygy control on UNSAT.
pub fn sample_unsat_target(
    curve: &Curve,
    pool: &[(u64, u64)],
    decomposable_x: &HashSet<u64>,
    m: usize,
    rng: &mut Rng,
) -> ((u64, u64), Vec<(u64, u64)>) {
    let mut r_unsat = None;
    for _ in 0..8192 {
        let cand = pool[rng.range_usize(pool.len())];
        if cand.0 != 0 && !decomposable_x.contains(&cand.0) {
            r_unsat = Some(cand);
            break;
        }
    }
    let r_pt = r_unsat.unwrap_or_else(|| {
        pool.iter()
            .copied()
            .find(|&(x, _)| x != 0 && !decomposable_x.contains(&x))
            .expect("pool must contain non-decomposable UNSAT target")
    });

    // Pick m distinct off-base pool points outside decomposable/base to build a genuine curve tuple
    // whose e^* is outside B^m so adding its curve RR quadratics stays UNSAT on B^m.
    let off_pool: Vec<(u64, u64)> = pool
        .iter()
        .copied()
        .filter(|&(x, _)| !decomposable_x.contains(&x) && x != r_pt.0)
        .take(32)
        .collect();
    let (_, ref_tuple) = sample_sat_target(curve, &off_pool, m, rng);
    (r_pt, ref_tuple)
}
