#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122008;
const PRIMES: [u64; 3] = [100_003, 131_071, 199_999];
const SUMMANDS: [usize; 2] = [3, 4];
const MAIN_SEEDS: [u64; 10] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
const AA_SEEDS: [u64; 10] = [100, 101, 102, 103, 104, 105, 106, 107, 108, 109];
const TARGETS_PER_SEED: usize = 100;

#[derive(Clone, Copy, Debug, Default)]
struct OpsCounter {
    group_ops: u64,
    field_muls: u64,
    field_invs: u64,
    table_lookups: u64,
}

impl OpsCounter {
    fn add_assign(&mut self, other: OpsCounter) {
        self.group_ops += other.group_ops;
        self.field_muls += other.field_muls;
        self.field_invs += other.field_invs;
        self.table_lookups += other.table_lookups;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Point {
    Inf,
    Affine(u64, u64),
}

impl Point {
    #[inline]
    fn pack(self) -> u64 {
        match self {
            Point::Inf => u64::MAX,
            Point::Affine(x, y) => (x << 32) | y,
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    j_inv: u64,
}

#[inline]
fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

fn mod_inv(a: u64, p: u64) -> u64 {
    debug_assert!(a != 0 && a < p);
    // Extended Euclidean algorithm
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = a as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

/// Tonelli-Shanks square root mod odd prime p.
fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

impl Curve {
    fn select_ordinary_prime_order(p: u64) -> Self {
        let a = 3u64;
        // Precompute quadratic residue table mod p for exact point counting.
        let mut legendre = vec![-1i8; p as usize];
        legendre[0] = 0;
        for y in 1..=(p - 1) / 2 {
            let sq = mod_mul(y, y, p) as usize;
            legendre[sq] = 1;
        }
        for b in 1..p {
            // Discriminant check: 4*a^3 + 27*b^2 != 0 (mod p)
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let four_a3 = mod_mul(4, a3, p);
            let b2 = mod_mul(b, b, p);
            let term2 = mod_mul(27, b2, p);
            let denom = mod_add(four_a3, term2, p);
            if denom == 0 {
                continue;
            }
            let j_num = mod_mul(1728 % p, four_a3, p);
            let j_inv = mod_mul(j_num, mod_inv(denom, p), p);
            if j_inv == 0 || j_inv == (1728 % p) {
                continue;
            }
            // Exact point count #E(F_p) = 1 + sum_{x=0}^{p-1} (1 + legendre(x^3 + ax + b))
            let mut count: i64 = 1 + p as i64;
            for x in 0..p {
                let x2 = mod_mul(x, x, p);
                let x3 = mod_mul(x2, x, p);
                let ax = mod_mul(a, x, p);
                let rhs = mod_add(mod_add(x3, ax, p), b, p);
                count += legendre[rhs as usize] as i64;
            }
            let r = count as u64;
            if r != p && is_prime_u64(r) {
                return Curve { p, a, b, r, j_inv };
            }
        }
        panic!("no ordinary prime-order curve found for p={p}");
    }

    #[inline]
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpsCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                ops.group_ops += 1;
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = (3 x1^2 + a) / (2 y1)
                    let x1_sq = mod_mul(x1, x1, self.p);
                    let num = mod_add(mod_mul(3, x1_sq, self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv(den, self.p);
                    let lam = mod_mul(num, inv, self.p);
                    let lam2 = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(lam2, mod_add(x1, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    ops.field_invs += 1;
                    ops.field_muls += 5; // x1^2, 3*x1^2, num*inv, lam^2, lam*(x1-x3)
                    Point::Affine(x3, y3)
                } else {
                    // Point addition: lambda = (y2 - y1) / (x2 - x1)
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p);
                    let lam = mod_mul(num, inv, self.p);
                    let lam2 = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    ops.field_invs += 1;
                    ops.field_muls += 3; // num*inv, lam^2, lam*(x1-x3)
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    #[inline]
    fn add_unchecked(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpsCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    #[inline]
    fn signed_point(&self, pt: Point, sign: i8) -> Point {
        if sign >= 0 {
            pt
        } else {
            self.neg(pt)
        }
    }
}

struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

fn make_cell_rng(p: u64, m: usize, seed: u64) -> SplitMix64 {
    let mixed = ROOT_SEED
        ^ p.wrapping_mul(0x517c_c1b7_2722_0a95)
        ^ ((m as u64).wrapping_mul(0x2545_f491_4f6c_dd1d))
        ^ seed.wrapping_mul(0x94d0_49bb_1331_11eb);
    SplitMix64::new(mixed)
}

fn sample_factor_base(curve: &Curve, b_size: usize, rng: &mut SplitMix64) -> Vec<Point> {
    let mut used_x = vec![false; curve.p as usize];
    let mut base = Vec::with_capacity(b_size);
    while base.len() < b_size {
        let x = rng.next_u64() % curve.p;
        if used_x[x as usize] {
            continue;
        }
        let x2 = mod_mul(x, x, curve.p);
        let x3 = mod_mul(x2, x, curve.p);
        let ax = mod_mul(curve.a, x, curve.p);
        let rhs = mod_add(mod_add(x3, ax, curve.p), curve.b, curve.p);
        if let Some(y_root) = mod_sqrt(rhs, curve.p) {
            if y_root == 0 {
                continue; // prime-order curve has no 2-torsion anyway
            }
            let y = y_root.min(curve.p - y_root);
            used_x[x as usize] = true;
            let pt = Point::Affine(x, y);
            debug_assert!(curve.is_on_curve(pt));
            base.push(pt);
        }
    }
    base
}

fn sample_targets(curve: &Curve, count: usize, rng: &mut SplitMix64) -> Vec<Point> {
    let mut targets = Vec::with_capacity(count);
    while targets.len() < count {
        let x = rng.next_u64() % curve.p;
        let x2 = mod_mul(x, x, curve.p);
        let x3 = mod_mul(x2, x, curve.p);
        let ax = mod_mul(curve.a, x, curve.p);
        let rhs = mod_add(mod_add(x3, ax, curve.p), curve.b, curve.p);
        if let Some(y_root) = mod_sqrt(rhs, curve.p) {
            if y_root == 0 {
                continue;
            }
            let y = if (rng.next_u64() & 1) == 0 {
                y_root
            } else {
                curve.p - y_root
            };
            let pt = Point::Affine(x, y);
            debug_assert!(curve.is_on_curve(pt));
            targets.push(pt);
        }
    }
    targets
}

struct SmoothSets {
    s_free: Vec<u64>,
    s_rep: Vec<u64>,
    d_rep_only_tuples: Vec<u64>,
    s_rep_with_cancel_size: usize,
}

fn enumerate_smooth_sets(curve: &Curve, base: &[Point], m: usize) -> SmoothSets {
    let b = base.len();
    let signed: Vec<[Point; 2]> = base.iter().map(|&pt| [pt, curve.neg(pt)]).collect();
    let mut free_pts = Vec::new();
    let mut dbl_pts = Vec::new();
    let mut cancel_pts = Vec::new();

    match m {
        3 => {
            // Distinct triples: i1 < i2 < i3
            for i1 in 0..b {
                for &p1 in &signed[i1] {
                    for i2 in (i1 + 1)..b {
                        for &p2 in &signed[i2] {
                            let p12 = curve.add_unchecked(p1, p2);
                            for s_pair in &signed[(i2 + 1)..] {
                                for &p3 in s_pair {
                                    free_pts.push(curve.add_unchecked(p12, p3).pack());
                                }
                            }
                        }
                    }
                }
            }
            // Repeated non-cancelling triples:
            // (2,1): +-2*P_i + +-P_j (i != j)
            for (i, s_i) in signed.iter().enumerate() {
                for &pi in s_i {
                    let p2i = curve.add_unchecked(pi, pi);
                    // (3): +-3*P_i
                    dbl_pts.push(curve.add_unchecked(p2i, pi).pack());
                    for (j, s_j) in signed.iter().enumerate() {
                        if j == i {
                            continue;
                        }
                        for &pj in s_j {
                            dbl_pts.push(curve.add_unchecked(p2i, pj).pack());
                        }
                    }
                }
            }
            // Diagnostic cancelling triples: P_i - P_i + +-P_j = +-P_j
            for s_j in &signed {
                cancel_pts.push(s_j[0].pack());
                cancel_pts.push(s_j[1].pack());
            }
        }
        4 => {
            // Precompute all distinct pairs i1 < i2
            let mut pairs_distinct = Vec::with_capacity(2 * b * (b - 1));
            for i1 in 0..b {
                for &p1 in &signed[i1] {
                    for (i2, s_2) in signed.iter().enumerate().skip(i1 + 1) {
                        for &p2 in s_2 {
                            let sum = curve.add_unchecked(p1, p2);
                            pairs_distinct.push((i1, i2, sum));
                        }
                    }
                }
            }
            // Distinct 4-tuples: i1 < i2 < i3 < i4
            for i1 in 0..b {
                for &p1 in &signed[i1] {
                    for i2 in (i1 + 1)..b {
                        for &p2 in &signed[i2] {
                            let p12 = curve.add_unchecked(p1, p2);
                            for i3 in (i2 + 1)..b {
                                for &p3 in &signed[i3] {
                                    let p123 = curve.add_unchecked(p12, p3);
                                    for s_4 in &signed[(i3 + 1)..] {
                                        for &p4 in s_4 {
                                            free_pts.push(curve.add_unchecked(p123, p4).pack());
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            // Repeated non-cancelling 4-tuples:
            // (2,1,1): +-2*P_i + +-P_j + +-P_k (j < k, j != i, k != i)
            let p2_all: Vec<[Point; 2]> = signed
                .iter()
                .map(|s_i| {
                    [
                        curve.add_unchecked(s_i[0], s_i[0]),
                        curve.add_unchecked(s_i[1], s_i[1]),
                    ]
                })
                .collect();
            for i in 0..b {
                for si in 0..2 {
                    let p2i = p2_all[i][si];
                    // (3,1): +-3*P_i + +-P_j (j != i) and (4): +-4*P_i
                    let p3i = curve.add_unchecked(p2i, signed[i][si]);
                    let p4i = curve.add_unchecked(p3i, signed[i][si]);
                    dbl_pts.push(p4i.pack());
                    for (j, s_j) in signed.iter().enumerate() {
                        if j == i {
                            continue;
                        }
                        for &pj in s_j {
                            dbl_pts.push(curve.add_unchecked(p3i, pj).pack());
                        }
                    }
                    // (2,2): +-2*P_i + +-2*P_j (i < j)
                    for p2_j in &p2_all[(i + 1)..] {
                        for &p2j in p2_j {
                            dbl_pts.push(curve.add_unchecked(p2i, p2j).pack());
                        }
                    }
                    // (2,1,1)
                    for &(j, k, pjk) in &pairs_distinct {
                        if j != i && k != i {
                            dbl_pts.push(curve.add_unchecked(p2i, pjk).pack());
                        }
                    }
                }
            }
            // Diagnostic cancelling 4-tuples: P_i - P_i + S_2^rep = S_2^rep U {O}
            cancel_pts.push(Point::Inf.pack());
            for &(_, _, sum) in &pairs_distinct {
                cancel_pts.push(sum.pack());
            }
            for p2_i in &p2_all {
                cancel_pts.push(p2_i[0].pack());
                cancel_pts.push(p2_i[1].pack());
            }
        }
        _ => panic!("unsupported m={m}"),
    }

    free_pts.sort_unstable();
    free_pts.dedup();
    dbl_pts.sort_unstable();
    dbl_pts.dedup();

    let mut s_rep = Vec::with_capacity(free_pts.len() + dbl_pts.len());
    s_rep.extend_from_slice(&free_pts);
    s_rep.extend_from_slice(&dbl_pts);
    s_rep.sort_unstable();
    s_rep.dedup();

    let mut s_rep_cancel = Vec::with_capacity(s_rep.len() + cancel_pts.len());
    s_rep_cancel.extend_from_slice(&s_rep);
    s_rep_cancel.extend_from_slice(&cancel_pts);
    s_rep_cancel.sort_unstable();
    s_rep_cancel.dedup();

    SmoothSets {
        s_free: free_pts,
        s_rep,
        d_rep_only_tuples: dbl_pts,
        s_rep_with_cancel_size: s_rep_cancel.len(),
    }
}

#[derive(Clone, Copy, Debug)]
struct PairEntry {
    i1: u16,
    e1: i8,
    i2: u16,
    e2: i8,
    sum: Point,
}

#[derive(Clone, Copy, Debug)]
struct DecodeSummary {
    build_ops: OpsCounter,
    online_ops: OpsCounter,
    total_ops: OpsCounter,
    decoded_count: usize,
    invalid_relations: usize,
    exact_mismatches: usize,
}

fn verify_relation(curve: &Curve, base: &[Point], target: Point, terms: &[(u16, i8)]) -> bool {
    let mut acc = Point::Inf;
    for &(idx, sign) in terms {
        let pt = curve.signed_point(base[idx as usize], sign);
        acc = curve.add_unchecked(acc, pt);
    }
    acc == target
}

fn run_mitm_decoder(
    curve: &Curve,
    base: &[Point],
    m: usize,
    rep_free: bool,
    targets: &[Point],
    exact_smooth_set: Option<&[u64]>,
) -> DecodeSummary {
    let b = base.len();
    let mut build_ops = OpsCounter::default();
    let mut pairs = Vec::with_capacity(if rep_free {
        2 * b * (b - 1)
    } else {
        2 * b * b
    });

    // Build left table L (charged once per seed)
    for i1 in 0..b {
        for &e1 in &[1i8, -1i8] {
            let p1 = curve.signed_point(base[i1], e1);
            if !rep_free {
                // Doubling entry: e1 * P_i1 + e1 * P_i1
                let sum = curve.add_counted(p1, p1, &mut build_ops);
                pairs.push(PairEntry {
                    i1: i1 as u16,
                    e1,
                    i2: i1 as u16,
                    e2: e1,
                    sum,
                });
            }
            for (i2, &b2) in base.iter().enumerate().skip(i1 + 1) {
                for &e2 in &[1i8, -1i8] {
                    let p2 = curve.signed_point(b2, e2);
                    let sum = curve.add_counted(p1, p2, &mut build_ops);
                    pairs.push(PairEntry {
                        i1: i1 as u16,
                        e1,
                        i2: i2 as u16,
                        e2,
                        sum,
                    });
                }
            }
        }
    }

    let mut table: HashMap<u64, Vec<usize>> = HashMap::with_capacity(pairs.len());
    for (idx, entry) in pairs.iter().enumerate() {
        table.entry(entry.sum.pack()).or_default().push(idx);
    }

    let mut online_ops = OpsCounter::default();
    let mut decoded_count = 0usize;
    let mut invalid_relations = 0usize;
    let mut exact_mismatches = 0usize;

    for &target in targets {
        let mut found: Option<Vec<(u16, i8)>> = None;
        match m {
            3 => {
                'probe3: for (i3, &b3) in base.iter().enumerate() {
                    for &e3 in &[1i8, -1i8] {
                        let neg_p3 = curve.signed_point(b3, -e3);
                        let q = curve.add_counted(target, neg_p3, &mut online_ops);
                        online_ops.table_lookups += 1;
                        if let Some(bucket) = table.get(&q.pack()) {
                            for &pidx in bucket {
                                let pe = pairs[pidx];
                                let valid = if rep_free {
                                    (i3 as u16) != pe.i1 && (i3 as u16) != pe.i2
                                } else {
                                    let c1 = (i3 as u16) != pe.i1 || e3 == pe.e1;
                                    let c2 = (i3 as u16) != pe.i2 || e3 == pe.e2;
                                    c1 && c2
                                };
                                if valid {
                                    found = Some(vec![(pe.i1, pe.e1), (pe.i2, pe.e2), (i3 as u16, e3)]);
                                    break 'probe3;
                                }
                            }
                        }
                    }
                }
            }
            4 => {
                'probe4: for rpair in &pairs {
                    let q = curve.add_counted(target, curve.neg(rpair.sum), &mut online_ops);
                    online_ops.table_lookups += 1;
                    if let Some(bucket) = table.get(&q.pack()) {
                        for &pidx in bucket {
                            let lp = pairs[pidx];
                            let valid = if rep_free {
                                rpair.i1 != lp.i1
                                    && rpair.i1 != lp.i2
                                    && rpair.i2 != lp.i1
                                    && rpair.i2 != lp.i2
                            } else {
                                let c1 = rpair.i1 != lp.i1 || rpair.e1 == lp.e1;
                                let c2 = rpair.i1 != lp.i2 || rpair.e1 == lp.e2;
                                let c3 = rpair.i2 != lp.i1 || rpair.e2 == lp.e1;
                                let c4 = rpair.i2 != lp.i2 || rpair.e2 == lp.e2;
                                c1 && c2 && c3 && c4
                            };
                            if valid {
                                found = Some(vec![
                                    (lp.i1, lp.e1),
                                    (lp.i2, lp.e2),
                                    (rpair.i1, rpair.e1),
                                    (rpair.i2, rpair.e2),
                                ]);
                                break 'probe4;
                            }
                        }
                    }
                }
            }
            _ => panic!("unsupported m={m}"),
        }

        if let Some(terms) = &found {
            decoded_count += 1;
            if !verify_relation(curve, base, target, terms) {
                invalid_relations += 1;
            }
            if rep_free {
                // Verify all indices are pairwise distinct
                for a in 0..terms.len() {
                    for b_i in (a + 1)..terms.len() {
                        if terms[a].0 == terms[b_i].0 {
                            invalid_relations += 1;
                        }
                    }
                }
            }
        }
        if let Some(exact) = exact_smooth_set {
            let in_exact = exact.binary_search(&target.pack()).is_ok();
            if found.is_some() != in_exact {
                exact_mismatches += 1;
            }
        }
    }

    let mut total_ops = build_ops;
    total_ops.add_assign(online_ops);

    DecodeSummary {
        build_ops,
        online_ops,
        total_ops,
        decoded_count,
        invalid_relations,
        exact_mismatches,
    }
}

fn round_root(r: u64, m: usize) -> usize {
    (r as f64).powf(1.0 / (m as f64)).round() as usize
}

fn run_otto_seed(arm: &str, seed: u64) {
    let rep_free = match arm {
        "rep_free" => true,
        "rep_allowed" => false,
        _ => panic!("unknown arm: {arm}"),
    };
    let mut total_group_ops = 0u64;
    let mut total_field_muls = 0u64;
    let mut total_field_invs = 0u64;
    let mut total_decoded = 0u64;
    let mut total_invalid = 0u64;

    for &p in &PRIMES {
        let curve = Curve::select_ordinary_prime_order(p);
        for &m in &SUMMANDS {
            let b_size = round_root(curve.r, m);
            let mut rng = make_cell_rng(p, m, seed);
            let base = sample_factor_base(&curve, b_size, &mut rng);
            let targets = sample_targets(&curve, TARGETS_PER_SEED, &mut rng);
            let res = run_mitm_decoder(&curve, &base, m, rep_free, &targets, None);
            total_group_ops += res.total_ops.group_ops;
            total_field_muls += res.total_ops.field_muls;
            total_field_invs += res.total_ops.field_invs;
            total_decoded += res.decoded_count as u64;
            total_invalid += res.invalid_relations as u64;
        }
    }

    println!(
        "{{\"decoder_group_ops\":{total_group_ops},\"decoder_field_muls\":{total_field_muls},\"decoder_field_invs\":{total_field_invs},\"decoded_targets\":{total_decoded},\"invalid_relations\":{total_invalid}}}"
    );
}

fn run_full_experiment(out_path: Option<&str>) {
    let t0 = Instant::now();
    let mut cell_jsons = Vec::new();
    let mut total_invalid = 0usize;
    let mut total_mismatches = 0usize;
    let mut min_cost_ratio = f64::INFINITY;
    let mut max_cost_ratio = 0.0f64;
    let mut falsifier_fired = false;

    for &p in &PRIMES {
        let curve = Curve::select_ordinary_prime_order(p);
        for &m in &SUMMANDS {
            let b_size = round_root(curve.r, m);

            let mut sum_s_free = 0u64;
            let mut sum_s_rep = 0u64;
            let mut sum_s_rep_cancel = 0u64;
            let mut sum_d_size = 0u64;
            let mut sum_density_ratio = 0.0f64;
            let mut sum_q_excl = 0.0f64;
            let mut sum_q_dbl = 0.0f64;

            let mut free_total_ops = OpsCounter::default();
            let mut rep_total_ops = OpsCounter::default();
            let mut free_online_ops = OpsCounter::default();
            let mut rep_online_ops = OpsCounter::default();
            let mut free_build_ops = OpsCounter::default();
            let mut rep_build_ops = OpsCounter::default();
            let mut free_decoded = 0usize;
            let mut rep_decoded = 0usize;

            let mut seed_half0_rep_ops = 0u64;
            let mut seed_half1_rep_ops = 0u64;

            for (idx, &seed) in MAIN_SEEDS.iter().enumerate() {
                let mut rng = make_cell_rng(p, m, seed);
                let base = sample_factor_base(&curve, b_size, &mut rng);
                let targets = sample_targets(&curve, TARGETS_PER_SEED, &mut rng);

                let sets = enumerate_smooth_sets(&curve, &base, m);
                let sf = sets.s_free.len() as u64;
                let sr = sets.s_rep.len() as u64;
                let sd = sets.d_rep_only_tuples.len() as u64;
                let dr = (sf as f64) / (sr as f64);
                let qe = 1.0 - dr;
                let qd = (sd as f64) / (sr as f64);

                sum_s_free += sf;
                sum_s_rep += sr;
                sum_s_rep_cancel += sets.s_rep_with_cancel_size as u64;
                sum_d_size += sd;
                sum_density_ratio += dr;
                sum_q_excl += qe;
                sum_q_dbl += qd;

                let res_free =
                    run_mitm_decoder(&curve, &base, m, true, &targets, Some(&sets.s_free));
                let res_rep =
                    run_mitm_decoder(&curve, &base, m, false, &targets, Some(&sets.s_rep));

                free_total_ops.add_assign(res_free.total_ops);
                rep_total_ops.add_assign(res_rep.total_ops);
                free_online_ops.add_assign(res_free.online_ops);
                rep_online_ops.add_assign(res_rep.online_ops);
                free_build_ops.add_assign(res_free.build_ops);
                rep_build_ops.add_assign(res_rep.build_ops);
                free_decoded += res_free.decoded_count;
                rep_decoded += res_rep.decoded_count;
                total_invalid += res_free.invalid_relations + res_rep.invalid_relations;
                total_mismatches += res_free.exact_mismatches + res_rep.exact_mismatches;

                if idx < 5 {
                    seed_half0_rep_ops += res_rep.total_ops.group_ops;
                } else {
                    seed_half1_rep_ops += res_rep.total_ops.group_ops;
                }
            }

            // Disjoint A/A control on baseline (rep_allowed)
            let mut aa_rep_ops = OpsCounter::default();
            for &seed in &AA_SEEDS {
                let mut rng = make_cell_rng(p, m, seed);
                let base = sample_factor_base(&curve, b_size, &mut rng);
                let targets = sample_targets(&curve, TARGETS_PER_SEED, &mut rng);
                let res_aa = run_mitm_decoder(&curve, &base, m, false, &targets, None);
                aa_rep_ops.add_assign(res_aa.total_ops);
                total_invalid += res_aa.invalid_relations;
            }

            let n_seeds = MAIN_SEEDS.len() as f64;
            let mean_s_free = (sum_s_free as f64) / n_seeds;
            let mean_s_rep = (sum_s_rep as f64) / n_seeds;
            let mean_s_rep_cancel = (sum_s_rep_cancel as f64) / n_seeds;
            let mean_d_size = (sum_d_size as f64) / n_seeds;
            let delta_free = mean_s_free / (curve.r as f64);
            let delta_rep = mean_s_rep / (curve.r as f64);
            let mean_density_ratio = sum_density_ratio / n_seeds;
            let mean_q_excl = sum_q_excl / n_seeds;
            let mean_q_dbl = sum_q_dbl / n_seeds;

            let cost_ratio_total =
                (free_total_ops.group_ops as f64) / (rep_total_ops.group_ops as f64);
            let cost_ratio_online =
                (free_online_ops.group_ops as f64) / (rep_online_ops.group_ops as f64);
            let cost_ratio_build =
                (free_build_ops.group_ops as f64) / (rep_build_ops.group_ops as f64);
            let cost_ratio_muls =
                (free_total_ops.field_muls as f64) / (rep_total_ops.field_muls as f64);
            let cost_ratio_invs =
                (free_total_ops.field_invs as f64) / (rep_total_ops.field_invs as f64);
            let aa_ratio = (aa_rep_ops.group_ops as f64) / (rep_total_ops.group_ops as f64);
            let split_ratio = (seed_half0_rep_ops as f64) / (seed_half1_rep_ops as f64);

            if cost_ratio_total < min_cost_ratio {
                min_cost_ratio = cost_ratio_total;
            }
            if cost_ratio_total > max_cost_ratio {
                max_cost_ratio = cost_ratio_total;
            }
            if cost_ratio_total <= 0.50 {
                falsifier_fired = true;
            }

            cell_jsons.push(format!(
                concat!(
                    "    {{\n",
                    "      \"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"j_inv\": {}, \"m\": {}, \"B\": {},\n",
                    "      \"seeds\": {}, \"targets_per_seed\": {},\n",
                    "      \"mean_s_free\": {:.2}, \"mean_s_rep\": {:.2}, \"mean_s_rep_with_cancel\": {:.2}, \"mean_d_size\": {:.2},\n",
                    "      \"delta_free\": {:.6}, \"delta_rep\": {:.6},\n",
                    "      \"density_ratio\": {:.6}, \"doubling_quotient_excl\": {:.6}, \"doubling_share_total\": {:.6},\n",
                    "      \"free_decoded\": {}, \"rep_decoded\": {},\n",
                    "      \"free_total_group_ops\": {}, \"rep_total_group_ops\": {},\n",
                    "      \"free_build_group_ops\": {}, \"rep_build_group_ops\": {},\n",
                    "      \"free_online_group_ops\": {}, \"rep_online_group_ops\": {},\n",
                    "      \"free_total_field_muls\": {}, \"rep_total_field_muls\": {},\n",
                    "      \"free_total_field_invs\": {}, \"rep_total_field_invs\": {},\n",
                    "      \"cost_ratio_total\": {:.6}, \"cost_ratio_online\": {:.6}, \"cost_ratio_build\": {:.6},\n",
                    "      \"cost_ratio_field_muls\": {:.6}, \"cost_ratio_field_invs\": {:.6},\n",
                    "      \"aa_baseline_group_ops\": {}, \"aa_ratio\": {:.6}, \"split_half_ratio\": {:.6}\n",
                    "    }}"
                ),
                curve.p,
                curve.a,
                curve.b,
                curve.r,
                curve.j_inv,
                m,
                b_size,
                MAIN_SEEDS.len(),
                TARGETS_PER_SEED,
                mean_s_free,
                mean_s_rep,
                mean_s_rep_cancel,
                mean_d_size,
                delta_free,
                delta_rep,
                mean_density_ratio,
                mean_q_excl,
                mean_q_dbl,
                free_decoded,
                rep_decoded,
                free_total_ops.group_ops,
                rep_total_ops.group_ops,
                free_build_ops.group_ops,
                rep_build_ops.group_ops,
                free_online_ops.group_ops,
                rep_online_ops.group_ops,
                free_total_ops.field_muls,
                rep_total_ops.field_muls,
                free_total_ops.field_invs,
                rep_total_ops.field_invs,
                cost_ratio_total,
                cost_ratio_online,
                cost_ratio_build,
                cost_ratio_muls,
                cost_ratio_invs,
                aa_rep_ops.group_ops,
                aa_ratio,
                split_ratio
            ));
        }
    }

    let elapsed_s = t0.elapsed().as_secs_f64();
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"L8-REP-FREE-20261220\",\n",
            "  \"root_seed\": {},\n",
            "  \"cells\": [\n",
            "{}\n",
            "  ],\n",
            "  \"controls\": {{\n",
            "    \"invalid_relations\": {},\n",
            "    \"exact_mismatches\": {},\n",
            "    \"min_cost_ratio\": {:.6},\n",
            "    \"max_cost_ratio\": {:.6},\n",
            "    \"falsifier_fired\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        ROOT_SEED,
        cell_jsons.join(",\n"),
        total_invalid,
        total_mismatches,
        min_cost_ratio,
        max_cost_ratio,
        falsifier_fired
    );

    if let Some(path) = out_path {
        fs::write(path, &json).expect("failed to write output json");
        eprintln!("Wrote {path} in {elapsed_s:.3} s (invalid={total_invalid}, mismatches={total_mismatches}, falsifier={falsifier_fired})");
    } else {
        print!("{json}");
        eprintln!("Completed in {elapsed_s:.3} s (invalid={total_invalid}, mismatches={total_mismatches}, falsifier={falsifier_fired})");
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() > 1 && args[1] == "--otto-seed" {
        let arm = args.get(2).expect("missing arm").as_str();
        let seed: u64 = args
            .get(3)
            .expect("missing seed")
            .parse()
            .expect("invalid seed");
        run_otto_seed(arm, seed);
        return;
    }
    let out_path = if args.len() > 2 && args[1] == "--out" {
        Some(args[2].as_str())
    } else {
        None
    };
    run_full_experiment(out_path);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn selected_curves_are_ordinary_prime_order_non_special() {
        for &p in &PRIMES {
            let c = Curve::select_ordinary_prime_order(p);
            assert_eq!(c.a, 3);
            assert!(c.b >= 1 && c.b < p);
            assert!(is_prime_u64(c.r));
            assert_ne!(c.r, p);
            assert_ne!(c.j_inv, 0);
            assert_ne!(c.j_inv, 1728 % p);
            // Hasse bound check: |r - (p + 1)| <= 2 * sqrt(p)
            let diff = (c.r as i64 - (p as i64 + 1)).unsigned_abs();
            let bound = (2.0 * (p as f64).sqrt()).ceil() as u64;
            assert!(diff <= bound);
        }
    }

    #[test]
    fn mitm_matches_exhaustive_exact_on_small_curve() {
        let curve = Curve::select_ordinary_prime_order(1009);
        for m in [3usize, 4] {
            let b_size = round_root(curve.r, m).max(6);
            let mut rng = make_cell_rng(curve.p, m, 42);
            let base = sample_factor_base(&curve, b_size, &mut rng);
            let targets = sample_targets(&curve, 200, &mut rng);
            let sets = enumerate_smooth_sets(&curve, &base, m);
            assert!(sets.s_free.len() <= sets.s_rep.len());
            assert!(sets.s_rep.len() <= sets.s_rep_with_cancel_size);

            let res_free =
                run_mitm_decoder(&curve, &base, m, true, &targets, Some(&sets.s_free));
            let res_rep =
                run_mitm_decoder(&curve, &base, m, false, &targets, Some(&sets.s_rep));

            assert_eq!(res_free.invalid_relations, 0);
            assert_eq!(res_rep.invalid_relations, 0);
            assert_eq!(res_free.exact_mismatches, 0);
            assert_eq!(res_rep.exact_mismatches, 0);
            assert!(res_free.decoded_count <= res_rep.decoded_count);
            assert!(res_free.total_ops.group_ops > 0);
            assert!(res_rep.total_ops.group_ops > 0);
        }
    }

    #[test]
    fn replay_is_deterministic() {
        let curve = Curve::select_ordinary_prime_order(1009);
        let b_size = round_root(curve.r, 3);
        let mut rng1 = make_cell_rng(curve.p, 3, 7);
        let base1 = sample_factor_base(&curve, b_size, &mut rng1);
        let targets1 = sample_targets(&curve, 50, &mut rng1);
        let res1 = run_mitm_decoder(&curve, &base1, 3, true, &targets1, None);

        let mut rng2 = make_cell_rng(curve.p, 3, 7);
        let base2 = sample_factor_base(&curve, b_size, &mut rng2);
        let targets2 = sample_targets(&curve, 50, &mut rng2);
        let res2 = run_mitm_decoder(&curve, &base2, 3, true, &targets2, None);

        assert_eq!(res1.total_ops.group_ops, res2.total_ops.group_ops);
        assert_eq!(res1.total_ops.field_muls, res2.total_ops.field_muls);
        assert_eq!(res1.total_ops.field_invs, res2.total_ops.field_invs);
        assert_eq!(res1.decoded_count, res2.decoded_count);
    }
}
