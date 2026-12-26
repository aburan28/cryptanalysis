#![forbid(unsafe_code)]

use std::env;
use std::fs;

const STUDY_ID: &str = "L3-STRIDE-CALCULUS-20261221";
const ROOT_SEED: u64 = 2_026_122_103;
const SEEDS_PER_CELL: usize = 10;
const AA_SEED_OFFSET: u64 = 1000;
const MAX_QUERIES: usize = 50_000;

#[derive(Clone, Copy, Debug)]
struct CellSpec {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    gx: u64,
    gy: u64,
    b_size: usize,
    scale_label: &'static str,
    paley_q: u64,
}

const CELLS: [CellSpec; 6] = [
    CellSpec {
        p: 16411,
        a: 3,
        b: 46,
        r: 16603,
        gx: 0,
        gy: 5113,
        b_size: 26,
        scale_label: "1x_cbrt_r",
        paley_q: 59,
    },
    CellSpec {
        p: 16411,
        a: 3,
        b: 46,
        r: 16603,
        gx: 0,
        gy: 5113,
        b_size: 52,
        scale_label: "2x_cbrt_r",
        paley_q: 107,
    },
    CellSpec {
        p: 65537,
        a: 3,
        b: 73,
        r: 65983,
        gx: 1,
        gy: 8894,
        b_size: 40,
        scale_label: "1x_cbrt_r",
        paley_q: 83,
    },
    CellSpec {
        p: 65537,
        a: 3,
        b: 73,
        r: 65983,
        gx: 1,
        gy: 8894,
        b_size: 80,
        scale_label: "2x_cbrt_r",
        paley_q: 163,
    },
    CellSpec {
        p: 131071,
        a: 3,
        b: 2,
        r: 131321,
        gx: 0,
        gy: 512,
        b_size: 51,
        scale_label: "1x_cbrt_r",
        paley_q: 103,
    },
    CellSpec {
        p: 131071,
        a: 3,
        b: 2,
        r: 131321,
        gx: 0,
        gy: 512,
        b_size: 102,
        scale_label: "2x_cbrt_r",
        paley_q: 211,
    },
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum StrideArm {
    Ap,
    Paley,
    Random,
    Hybrid,
    RandomAa,
    PlantedCirculant,
}

impl StrideArm {
    fn as_str(self) -> &'static str {
        match self {
            Self::Ap => "ap",
            Self::Paley => "paley",
            Self::Random => "random",
            Self::Hybrid => "hybrid",
            Self::RandomAa => "random_aa",
            Self::PlantedCirculant => "planted_circulant",
        }
    }

    fn from_name(s: &str) -> Option<Self> {
        match s {
            "ap" => Some(Self::Ap),
            "paley" => Some(Self::Paley),
            "random" => Some(Self::Random),
            "hybrid" => Some(Self::Hybrid),
            "random_aa" => Some(Self::RandomAa),
            "planted_circulant" => Some(Self::PlantedCirculant),
            _ => None,
        }
    }
}

#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn from_domain(tag: &str, root_seed: u64, p: u64, b_size: usize, seed_idx: u64) -> Self {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        for byte in STUDY_ID.as_bytes() {
            h ^= u64::from(*byte);
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
        h ^= 0xff;
        h = h.wrapping_mul(0x0100_0000_01b3);
        for byte in tag.as_bytes() {
            h ^= u64::from(*byte);
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
        for word in [root_seed, p, b_size as u64, seed_idx] {
            for byte in word.to_le_bytes() {
                h ^= u64::from(byte);
                h = h.wrapping_mul(0x0100_0000_01b3);
            }
        }
        let mut sm = Self { state: h };
        let _ = sm.next_u64();
        let _ = sm.next_u64();
        sm
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn next_bounded(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    fn next_nonzero_mod(&mut self, modulus: u64) -> u64 {
        assert!(modulus > 1);
        1 + self.next_bounded(modulus - 1)
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct FieldCounters {
    muls_excl_inv: u64,
    invs: u64,
    muls_incl_inv: u64,
    adds: u64,
}

impl FieldCounters {
    fn add_assign(&mut self, rhs: Self) {
        self.muls_excl_inv += rhs.muls_excl_inv;
        self.invs += rhs.invs;
        self.muls_incl_inv += rhs.muls_incl_inv;
        self.adds += rhs.adds;
    }
}

#[derive(Clone, Debug)]
struct ModField {
    q: u64,
    counts: FieldCounters,
}

impl ModField {
    fn new(q: u64) -> Self {
        Self {
            q,
            counts: FieldCounters::default(),
        }
    }

    #[inline]
    fn add(&mut self, a: u64, b: u64) -> u64 {
        self.counts.adds += 1;
        let s = a + b;
        if s >= self.q {
            s - self.q
        } else {
            s
        }
    }

    #[inline]
    fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.counts.adds += 1;
        if a >= b {
            a - b
        } else {
            self.q - (b - a)
        }
    }

    #[inline]
    fn neg(&mut self, a: u64) -> u64 {
        self.counts.adds += 1;
        if a == 0 {
            0
        } else {
            self.q - a
        }
    }

    #[inline]
    fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.counts.muls_excl_inv += 1;
        self.counts.muls_incl_inv += 1;
        (a * b) % self.q
    }

    #[inline]
    fn inv(&mut self, a: u64) -> u64 {
        assert!(a != 0 && a < self.q, "division by zero in ModField");
        self.counts.invs += 1;
        let mut base = a;
        let mut exp = self.q - 2;
        let mut acc = 1u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                self.counts.muls_incl_inv += 1;
                acc = (acc * base) % self.q;
            }
            exp >>= 1;
            if exp > 0 {
                self.counts.muls_incl_inv += 1;
                base = (base * base) % self.q;
            }
        }
        acc
    }

    fn batch_inv(&mut self, vals: &[u64]) -> Vec<u64> {
        let n = vals.len();
        if n == 0 {
            return Vec::new();
        }
        let mut pref = Vec::with_capacity(n);
        pref.push(vals[0]);
        for &v in &vals[1..] {
            let last = *pref.last().unwrap();
            pref.push(self.mul(last, v));
        }
        let mut inv_acc = self.inv(pref[n - 1]);
        let mut out = vec![0u64; n];
        for i in (1..n).rev() {
            out[i] = self.mul(inv_acc, pref[i - 1]);
            inv_acc = self.mul(inv_acc, vals[i]);
        }
        out[0] = inv_acc;
        out
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
}

impl Curve {
    fn on_curve(self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = (y * y) % self.p;
                let x2 = (x * x) % self.p;
                let x3 = (x2 * x) % self.p;
                let rhs = (x3 + self.a * x + self.b) % self.p;
                lhs == rhs
            }
        }
    }

    #[inline]
    fn neg(self, pt: Point, fp: &mut ModField) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, fp.neg(y)),
        }
    }

    fn double(self, pt: Point, fp: &mut ModField) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Infinity;
                }
                let x2 = fp.mul(x, x);
                let two_x2 = fp.add(x2, x2);
                let three_x2 = fp.add(two_x2, x2);
                let num = fp.add(three_x2, self.a % self.p);
                let den = fp.add(y, y);
                let inv_den = fp.inv(den);
                let lam = fp.mul(num, inv_den);
                let lam2 = fp.mul(lam, lam);
                let two_x = fp.add(x, x);
                let x3 = fp.sub(lam2, two_x);
                let dx = fp.sub(x, x3);
                let lam_dx = fp.mul(lam, dx);
                let y3 = fp.sub(lam_dx, y);
                Point::Affine(x3, y3)
            }
        }
    }

    fn add(self, p1: Point, p2: Point, fp: &mut ModField) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        self.double(p1, fp)
                    } else {
                        Point::Infinity
                    }
                } else {
                    let num = fp.sub(y2, y1);
                    let den = fp.sub(x2, x1);
                    let inv_den = fp.inv(den);
                    let lam = fp.mul(num, inv_den);
                    let lam2 = fp.mul(lam, lam);
                    let t = fp.sub(lam2, x1);
                    let x3 = fp.sub(t, x2);
                    let dx = fp.sub(x1, x3);
                    let lam_dx = fp.mul(lam, dx);
                    let y3 = fp.sub(lam_dx, y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn scalar_mul(self, mut k: u64, pt: Point, fp: &mut ModField) -> Point {
        let mut acc = Point::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, fp);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base, fp);
            }
        }
        acc
    }
}

struct Window4 {
    table: [Point; 16],
}

impl Window4 {
    fn new(curve: Curve, base: Point, fp: &mut ModField) -> Self {
        let mut table = [Point::Infinity; 16];
        table[1] = base;
        table[2] = curve.double(base, fp);
        for d in 3..16 {
            table[d] = curve.add(table[d - 1], base, fp);
        }
        Self { table }
    }
}

fn eval_comb_window4(
    curve: Curve,
    a: u64,
    b: u64,
    win_g: &Window4,
    win_q: &Window4,
    fp: &mut ModField,
) -> Point {
    let mut acc = Point::Infinity;
    let mut started = false;
    for nib in (0..5).rev() {
        let shift = nib * 4;
        let da = ((a >> shift) & 0x0f) as usize;
        let db = ((b >> shift) & 0x0f) as usize;
        if started {
            for _ in 0..4 {
                acc = curve.double(acc, fp);
            }
        }
        if da != 0 {
            acc = curve.add(acc, win_g.table[da], fp);
            started = true;
        }
        if db != 0 {
            acc = curve.add(acc, win_q.table[db], fp);
            started = true;
        }
    }
    acc
}

fn legendre_is_qr(val: u64, p: u64) -> bool {
    if val == 0 {
        return false;
    }
    let mut base = val % p;
    let mut exp = (p - 1) / 2;
    let mut acc = 1u64;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (acc * base) % p;
        }
        base = (base * base) % p;
        exp >>= 1;
    }
    acc == 1
}

fn sqrt_mod_prime(val: u64, p: u64) -> Option<u64> {
    if val == 0 {
        return Some(0);
    }
    if !legendre_is_qr(val, p) {
        return None;
    }
    if p % 4 == 3 {
        let mut base = val % p;
        let mut exp = (p + 1) / 4;
        let mut r = 1u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                r = (r * base) % p;
            }
            base = (base * base) % p;
            exp >>= 1;
        }
        let canon = r.min(p - r);
        return Some(canon);
    }
    // Tonelli-Shanks (for p = 65537 = 1 mod 4)
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_is_qr(z, p) {
        z += 1;
    }
    let mod_pow = |mut b: u64, mut e: u64| -> u64 {
        let mut res = 1u64;
        while e > 0 {
            if (e & 1) == 1 {
                res = (res * b) % p;
            }
            b = (b * b) % p;
            e >>= 1;
        }
        res
    };
    let mut m = s;
    let mut c = mod_pow(z, q);
    let mut t = mod_pow(val, q);
    let mut r = mod_pow(val, q.div_ceil(2));
    loop {
        if t == 1 {
            return Some(r.min(p - r));
        }
        let mut i = 1u32;
        let mut tt = (t * t) % p;
        while tt != 1 {
            tt = (tt * tt) % p;
            i += 1;
            assert!(i < m);
        }
        let b = mod_pow(c, 1u64 << (m - i - 1));
        m = i;
        c = (b * b) % p;
        t = (t * c) % p;
        r = (r * b) % p;
    }
}

fn build_factor_base(cell: &CellSpec) -> Vec<(u64, u64)> {
    let curve = Curve {
        p: cell.p,
        a: cell.a,
        b: cell.b,
    };
    let g = (cell.gx, cell.gy);
    assert!(curve.on_curve(Point::Affine(g.0, g.1)));
    let mut fb = Vec::with_capacity(cell.b_size);
    fb.push(g);
    let mut x = g.0 + 1;
    while fb.len() < cell.b_size {
        assert!(x < cell.p, "ran out of curve points building factor base");
        let x2 = (x * x) % cell.p;
        let x3 = (x2 * x) % cell.p;
        let rhs = (x3 + cell.a * x + cell.b) % cell.p;
        if rhs != 0 {
            if let Some(y) = sqrt_mod_prime(rhs, cell.p) {
                assert!(y > 0);
                fb.push((x, y));
            }
        }
        x += 1;
    }
    fb
}

struct MitmTable {
    curve: Curve,
    fb: Vec<(u64, u64)>,
    buckets: Vec<Vec<(u64, u16, u16)>>,
    setup_counts: FieldCounters,
}

impl MitmTable {
    fn build(curve: Curve, fb: Vec<(u64, u64)>) -> Self {
        let mut fp = ModField::new(curve.p);
        let b_len = fb.len();
        let mut buckets: Vec<Vec<(u64, u16, u16)>> = vec![Vec::new(); curve.p as usize];
        for i1 in 0..b_len {
            let p1 = Point::Affine(fb[i1].0, fb[i1].1);
            for (i2, &(x2, y2)) in fb.iter().enumerate().skip(i1) {
                let p2 = Point::Affine(x2, y2);
                let sum2 = curve.add(p1, p2, &mut fp);
                match sum2 {
                    Point::Affine(sx, sy) => {
                        buckets[sx as usize].push((sy, i1 as u16, i2 as u16));
                    }
                    Point::Infinity => panic!("unexpected infinity in 2-sum of canonical FB"),
                }
            }
        }
        Self {
            curve,
            fb,
            buckets,
            setup_counts: fp.counts,
        }
    }

    fn decompose_m3(&self, r_pt: Point, fp: &mut ModField) -> Option<[usize; 3]> {
        let (rx, ry) = match r_pt {
            Point::Infinity => return None,
            Point::Affine(x, y) => (x, y),
        };
        let b_len = self.fb.len();
        let mut special_hit: Option<(usize, Point)> = None;
        let mut batch_idx = Vec::with_capacity(b_len);
        let mut batch_dx = Vec::with_capacity(b_len);
        for (i3, &(x3, y3)) in self.fb.iter().enumerate() {
            if rx == x3 {
                if fp.add(ry, y3) == 0 {
                    // R_j == -P_{i3} => R_j - P_{i3} = -2 P_{i3}
                    let dbl = self.curve.double(Point::Affine(x3, y3), fp);
                    let neg_dbl = self.curve.neg(dbl, fp);
                    special_hit = Some((i3, neg_dbl));
                }
                // If R_j == +P_{i3}, R_j - P_{i3} = O, impossible for P_{i1} + P_{i2}.
            } else {
                let dx = fp.sub(rx, x3);
                batch_idx.push(i3);
                batch_dx.push(dx);
            }
        }

        if let Some((i3, Point::Affine(wx, wy))) = special_hit {
            for &(by, i1, i2) in &self.buckets[wx as usize] {
                if usize::from(i2) <= i3 && by == wy {
                    return Some([usize::from(i1), usize::from(i2), i3]);
                }
            }
        }

        let invs = fp.batch_inv(&batch_dx);
        for (&i3, &inv_dx) in batch_idx.iter().zip(invs.iter()) {
            let (x3, y3) = self.fb[i3];
            // R_j - P_{i3} = (rx, ry) + (x3, -y3): slope = (ry - (-y3)) / (rx - x3)
            let num = fp.add(ry, y3);
            let lam = fp.mul(num, inv_dx);
            let lam2 = fp.mul(lam, lam);
            let t = fp.sub(lam2, rx);
            let wx = fp.sub(t, x3);
            let bucket = &self.buckets[wx as usize];
            if !bucket.is_empty() {
                let dx_w = fp.sub(rx, wx);
                let lam_dx = fp.mul(lam, dx_w);
                let wy = fp.sub(lam_dx, ry);
                for &(by, i1, i2) in bucket {
                    if usize::from(i2) <= i3 && by == wy {
                        return Some([usize::from(i1), usize::from(i2), i3]);
                    }
                }
            }
        }
        None
    }
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

fn paley_qr_difference_set(q: u64) -> Vec<u64> {
    assert!(is_prime_u64(q) && q % 4 == 3, "Paley q must be prime = 3 mod 4");
    let half = (q - 1) / 2;
    let mut set = Vec::with_capacity(half as usize);
    for s in 1..=half {
        set.push((s * s) % q);
    }
    set.sort_unstable();
    set.dedup();
    assert_eq!(set.len(), half as usize);
    set
}

#[inline]
fn mod_add(a: u64, b: u64, r: u64) -> u64 {
    let s = a + b;
    if s >= r {
        s - r
    } else {
        s
    }
}

#[inline]
fn mod_sub(a: u64, b: u64, r: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        r - (b - a)
    }
}

struct ApWalk {
    curve: Curve,
    r: u64,
    cur_pt: Point,
    cur_a: u64,
    cur_b: u64,
    step_pt: Point,
    step_a: u64,
    step_b: u64,
    started: bool,
}

impl ApWalk {
    fn new(
        curve: Curve,
        r: u64,
        win_g: &Window4,
        win_q: &Window4,
        rng: &mut SplitMix64,
        fp: &mut ModField,
    ) -> Self {
        let (cur_pt, cur_a, cur_b) = loop {
            let a0 = rng.next_nonzero_mod(r);
            let b0 = rng.next_nonzero_mod(r);
            let pt = eval_comb_window4(curve, a0, b0, win_g, win_q, fp);
            if pt != Point::Infinity {
                break (pt, a0, b0);
            }
        };
        let (step_pt, step_a, step_b) = loop {
            let u = rng.next_nonzero_mod(r);
            let v = rng.next_nonzero_mod(r);
            let pt = eval_comb_window4(curve, u, v, win_g, win_q, fp);
            if pt != Point::Infinity {
                break (pt, u, v);
            }
        };
        Self {
            curve,
            r,
            cur_pt,
            cur_a,
            cur_b,
            step_pt,
            step_a,
            step_b,
            started: false,
        }
    }

    fn next_target(&mut self, fp: &mut ModField) -> (Point, u64, u64) {
        loop {
            if !self.started {
                self.started = true;
            } else {
                self.cur_pt = self.curve.add(self.cur_pt, self.step_pt, fp);
                self.cur_a = mod_add(self.cur_a, self.step_a, self.r);
                self.cur_b = mod_add(self.cur_b, self.step_b, self.r);
            }
            if self.cur_pt != Point::Infinity {
                return (self.cur_pt, self.cur_a, self.cur_b);
            }
        }
    }
}

struct PaleyWalk {
    curve: Curve,
    r: u64,
    cur_pt: Point,
    cur_a: u64,
    cur_b: u64,
    deltas_pt: Vec<Point>,
    deltas_a: Vec<u64>,
    deltas_b: Vec<u64>,
    step_idx: usize,
    started: bool,
}

impl PaleyWalk {
    fn new(
        curve: Curve,
        r: u64,
        paley_q: u64,
        win_g: &Window4,
        win_q: &Window4,
        rng: &mut SplitMix64,
        fp: &mut ModField,
    ) -> Self {
        let d_set = paley_qr_difference_set(paley_q);
        let l_len = d_set.len();
        let (cur_pt, cur_a, cur_b) = loop {
            let a0 = rng.next_nonzero_mod(r);
            let b0 = rng.next_nonzero_mod(r);
            let pt = eval_comb_window4(curve, a0, b0, win_g, win_q, fp);
            if pt != Point::Infinity {
                break (pt, a0, b0);
            }
        };
        let (t1_pt, u1, v1) = loop {
            let u = rng.next_nonzero_mod(r);
            let v = rng.next_nonzero_mod(r);
            let pt = eval_comb_window4(curve, u, v, win_g, win_q, fp);
            if pt != Point::Infinity {
                break (pt, u, v);
            }
        };
        let (t2_pt, u2, v2) = loop {
            let u = rng.next_nonzero_mod(r);
            let v = rng.next_nonzero_mod(r);
            if (u1 * v) % r == (u * v1) % r {
                continue;
            }
            let pt = eval_comb_window4(curve, u, v, win_g, win_q, fp);
            if pt != Point::Infinity {
                break (pt, u, v);
            }
        };

        let span = (d_set[l_len - 1] - d_set[0]) as usize;
        assert!(span >= 1);
        let mut mults = vec![Point::Infinity; span + 1];
        mults[1] = t1_pt;
        if span >= 2 {
            mults[2] = curve.double(t1_pt, fp);
            for g in 3..=span {
                mults[g] = curve.add(mults[g - 1], t1_pt, fp);
            }
        }

        let mut deltas_pt = vec![Point::Infinity; l_len];
        let mut deltas_a = vec![0u64; l_len];
        let mut deltas_b = vec![0u64; l_len];

        // Wraparound Delta_0 = T_2 - [d_{L-1} - d_0] T_1
        let neg_span_t1 = curve.neg(mults[span], fp);
        deltas_pt[0] = curve.add(t2_pt, neg_span_t1, fp);
        let span_u1 = ((span as u64) * u1) % r;
        let span_v1 = ((span as u64) * v1) % r;
        deltas_a[0] = mod_sub(u2, span_u1, r);
        deltas_b[0] = mod_sub(v2, span_v1, r);

        for m in 1..l_len {
            let gap = (d_set[m] - d_set[m - 1]) as usize;
            deltas_pt[m] = mults[gap];
            deltas_a[m] = ((gap as u64) * u1) % r;
            deltas_b[m] = ((gap as u64) * v1) % r;
        }

        Self {
            curve,
            r,
            cur_pt,
            cur_a,
            cur_b,
            deltas_pt,
            deltas_a,
            deltas_b,
            step_idx: 0,
            started: false,
        }
    }

    fn next_target(&mut self, fp: &mut ModField) -> (Point, u64, u64) {
        let l_len = self.deltas_pt.len();
        loop {
            if !self.started {
                self.started = true;
                self.step_idx = 0;
            } else {
                self.step_idx = (self.step_idx + 1) % l_len;
                let idx = self.step_idx;
                self.cur_pt = self.curve.add(self.cur_pt, self.deltas_pt[idx], fp);
                self.cur_a = mod_add(self.cur_a, self.deltas_a[idx], self.r);
                self.cur_b = mod_add(self.cur_b, self.deltas_b[idx], self.r);
            }
            if self.cur_pt != Point::Infinity {
                return (self.cur_pt, self.cur_a, self.cur_b);
            }
        }
    }
}

struct RandomWalk {
    curve: Curve,
    r: u64,
    cur_pt: Point,
    cur_a: u64,
    cur_b: u64,
    jumps_pt: Vec<Point>,
    jumps_a: Vec<u64>,
    jumps_b: Vec<u64>,
    started: bool,
}

impl RandomWalk {
    fn new(
        curve: Curve,
        r: u64,
        table_len: usize,
        win_g: &Window4,
        win_q: &Window4,
        rng: &mut SplitMix64,
        fp: &mut ModField,
    ) -> Self {
        let (cur_pt, cur_a, cur_b) = loop {
            let a0 = rng.next_nonzero_mod(r);
            let b0 = rng.next_nonzero_mod(r);
            let pt = eval_comb_window4(curve, a0, b0, win_g, win_q, fp);
            if pt != Point::Infinity {
                break (pt, a0, b0);
            }
        };
        let mut jumps_pt = Vec::with_capacity(table_len);
        let mut jumps_a = Vec::with_capacity(table_len);
        let mut jumps_b = Vec::with_capacity(table_len);
        while jumps_pt.len() < table_len {
            let u = rng.next_nonzero_mod(r);
            let v = rng.next_nonzero_mod(r);
            let pt = eval_comb_window4(curve, u, v, win_g, win_q, fp);
            if pt != Point::Infinity {
                jumps_pt.push(pt);
                jumps_a.push(u);
                jumps_b.push(v);
            }
        }
        Self {
            curve,
            r,
            cur_pt,
            cur_a,
            cur_b,
            jumps_pt,
            jumps_a,
            jumps_b,
            started: false,
        }
    }

    fn next_target(&mut self, rng: &mut SplitMix64, fp: &mut ModField) -> (Point, u64, u64) {
        let l_len = self.jumps_pt.len() as u64;
        loop {
            if !self.started {
                self.started = true;
            } else {
                let idx = rng.next_bounded(l_len) as usize;
                self.cur_pt = self.curve.add(self.cur_pt, self.jumps_pt[idx], fp);
                self.cur_a = mod_add(self.cur_a, self.jumps_a[idx], self.r);
                self.cur_b = mod_add(self.cur_b, self.jumps_b[idx], self.r);
            }
            if self.cur_pt != Point::Infinity {
                return (self.cur_pt, self.cur_a, self.cur_b);
            }
        }
    }
}

enum StrideEngine {
    Ap(ApWalk),
    Paley(PaleyWalk),
    Random(RandomWalk),
    Hybrid {
        ap: ApWalk,
        paley: PaleyWalk,
        toggle: bool,
    },
}

impl StrideEngine {
    fn new(
        arm: StrideArm,
        cell: &CellSpec,
        curve: Curve,
        win_g: &Window4,
        win_q: &Window4,
        rng: &mut SplitMix64,
        fp: &mut ModField,
    ) -> Self {
        let paley_l = ((cell.paley_q - 1) / 2) as usize;
        match arm {
            StrideArm::Ap => Self::Ap(ApWalk::new(curve, cell.r, win_g, win_q, rng, fp)),
            StrideArm::Paley => Self::Paley(PaleyWalk::new(
                curve,
                cell.r,
                cell.paley_q,
                win_g,
                win_q,
                rng,
                fp,
            )),
            StrideArm::Random | StrideArm::RandomAa => {
                Self::Random(RandomWalk::new(curve, cell.r, paley_l, win_g, win_q, rng, fp))
            }
            StrideArm::Hybrid => {
                let ap = ApWalk::new(curve, cell.r, win_g, win_q, rng, fp);
                let paley = PaleyWalk::new(curve, cell.r, cell.paley_q, win_g, win_q, rng, fp);
                Self::Hybrid {
                    ap,
                    paley,
                    toggle: false,
                }
            }
            StrideArm::PlantedCirculant => panic!("planted_circulant uses algebraic control builder"),
        }
    }

    fn next_target(&mut self, rng: &mut SplitMix64, fp: &mut ModField) -> (Point, u64, u64) {
        match self {
            Self::Ap(w) => w.next_target(fp),
            Self::Paley(w) => w.next_target(fp),
            Self::Random(w) => w.next_target(rng, fp),
            Self::Hybrid { ap, paley, toggle } => {
                let use_paley = *toggle;
                *toggle = !*toggle;
                if use_paley {
                    paley.next_target(fp)
                } else {
                    ap.next_target(fp)
                }
            }
        }
    }
}

/// Sparse row storing sorted `(col, coeff_mod_r)` entries with `coeff != 0`.
type SparseRow = Vec<(usize, u64)>;

fn triple_to_sparse_row(triple: [usize; 3], r: u64) -> SparseRow {
    let mut row: SparseRow = Vec::with_capacity(3);
    for col in triple {
        if let Some(entry) = row.iter_mut().find(|(c, _)| *c == col) {
            entry.1 = (entry.1 + 1) % r;
        } else {
            row.push((col, 1));
        }
    }
    row.retain(|&(_, v)| v != 0);
    row.sort_unstable_by_key(|&(c, _)| c);
    row
}

/// Online incremental echelon basis over `F_r` (measurement instrument).
struct RankTracker {
    dim: usize,
    pivots: Vec<Option<SparseRow>>,
    rank: usize,
    instrument_fr: ModField,
}

impl RankTracker {
    fn new(dim: usize, r: u64) -> Self {
        Self {
            dim,
            pivots: vec![None; dim],
            rank: 0,
            instrument_fr: ModField::new(r),
        }
    }

    fn try_insert(&mut self, row: &SparseRow) -> bool {
        let mut cur = row.clone();
        while let Some(&(lead_col, lead_val)) = cur.first() {
            assert!(lead_col < self.dim);
            if let Some(piv_row) = &self.pivots[lead_col] {
                // Eliminate lead_col using normalized piv_row (where piv_row[0].1 == 1)
                let mut merged = Vec::with_capacity(cur.len() + piv_row.len());
                let mut i = 1usize;
                let mut j = 1usize;
                while i < cur.len() && j < piv_row.len() {
                    let (ci, vi) = cur[i];
                    let (cj, vj) = piv_row[j];
                    if ci < cj {
                        merged.push((ci, vi));
                        i += 1;
                    } else if cj < ci {
                        let prod = self.instrument_fr.mul(lead_val, vj);
                        let neg_p = self.instrument_fr.neg(prod);
                        if neg_p != 0 {
                            merged.push((cj, neg_p));
                        }
                        j += 1;
                    } else {
                        let prod = self.instrument_fr.mul(lead_val, vj);
                        let diff = self.instrument_fr.sub(vi, prod);
                        if diff != 0 {
                            merged.push((ci, diff));
                        }
                        i += 1;
                        j += 1;
                    }
                }
                while i < cur.len() {
                    merged.push(cur[i]);
                    i += 1;
                }
                while j < piv_row.len() {
                    let (cj, vj) = piv_row[j];
                    let prod = self.instrument_fr.mul(lead_val, vj);
                    let neg_p = self.instrument_fr.neg(prod);
                    if neg_p != 0 {
                        merged.push((cj, neg_p));
                    }
                    j += 1;
                }
                cur = merged;
            } else {
                let inv_lead = self.instrument_fr.inv(lead_val);
                cur[0].1 = 1;
                for entry in &mut cur[1..] {
                    entry.1 = self.instrument_fr.mul(entry.1, inv_lead);
                }
                self.pivots[lead_col] = Some(cur);
                self.rank += 1;
                return true;
            }
        }
        false
    }
}

/// Dense matrix rank over `F_r` used strictly for exact cyclic displacement rank `rank(Z M - M Z)`.
fn dense_rank_mod_r(mut mat: Vec<Vec<u64>>, r: u64) -> usize {
    let nrows = mat.len();
    if nrows == 0 {
        return 0;
    }
    let ncols = mat[0].len();
    let mut fr = ModField::new(r);
    let mut rank = 0usize;
    for col in 0..ncols {
        let mut piv = None;
        for (row_idx, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(row_idx);
                break;
            }
        }
        let Some(piv_idx) = piv else {
            continue;
        };
        mat.swap(rank, piv_idx);
        let inv_p = fr.inv(mat[rank][col]);
        mat[rank][col] = 1;
        for entry in &mut mat[rank][(col + 1)..ncols] {
            if *entry != 0 {
                *entry = fr.mul(*entry, inv_p);
            }
        }
        let piv_tail: Vec<u64> = mat[rank][(col + 1)..ncols].to_vec();
        for row in mat.iter_mut().skip(rank + 1) {
            let factor = row[col];
            if factor != 0 {
                row[col] = 0;
                for (offset, &pv) in piv_tail.iter().enumerate() {
                    if pv != 0 {
                        let prod = fr.mul(factor, pv);
                        row[col + 1 + offset] = fr.sub(row[col + 1 + offset], prod);
                    }
                }
            }
        }
        rank += 1;
        if rank == nrows {
            break;
        }
    }
    rank
}

/// Exact cyclic displacement rank `rank_{F_r}(Z M - M Z)`, where `(Z v)_i = v_{(i + B - 1) mod B}`.
fn cyclic_displacement_rank(rows: &[SparseRow], b_dim: usize, r: u64) -> usize {
    assert_eq!(rows.len(), b_dim);
    let mut disp = vec![vec![0u64; b_dim]; b_dim];
    // (Z M)_{i, j} = M_{(i - 1) mod B, j}: row `src` of M shifts down to row `(src + 1) % B`.
    // (M Z)_{i, j} = M_{i, (j + 1) mod B}: entry (src, col) of M shifts left to col `(col + B - 1) % B`.
    for (src_row, srow) in rows.iter().enumerate() {
        let dst_row = (src_row + 1) % b_dim;
        for &(col, val) in srow {
            disp[dst_row][col] = mod_add(disp[dst_row][col], val, r);
            let shifted_col = (col + b_dim - 1) % b_dim;
            disp[src_row][shifted_col] = mod_sub(disp[src_row][shifted_col], val, r);
        }
    }
    dense_rank_mod_r(disp, r)
}

fn transpose_sparse(rows: &[SparseRow], b_dim: usize) -> Vec<SparseRow> {
    let mut mt = vec![Vec::new(); b_dim];
    for (row_idx, srow) in rows.iter().enumerate() {
        for &(col, val) in srow {
            mt[col].push((row_idx, val));
        }
    }
    for trow in &mut mt {
        trow.sort_unstable_by_key(|&(c, _)| c);
    }
    mt
}

fn sparse_matvec(mat: &[SparseRow], v: &[u64], fr: &mut ModField) -> Vec<u64> {
    let mut out = vec![0u64; mat.len()];
    for (i, row) in mat.iter().enumerate() {
        let mut acc = 0u64;
        for &(col, coeff) in row {
            let vj = v[col];
            if vj != 0 {
                let prod = fr.mul(coeff, vj);
                acc = fr.add(acc, prod);
            }
        }
        out[i] = acc;
    }
    out
}

/// Exact Berlekamp-Massey over `F_r`: returns connection polynomial `C[0..=L]` with `C[0] = 1`
/// satisfying `s[n] + sum_{i=1..L} C[i] * s[n - i] == 0 (mod r)` for all `L <= n < s.len()`.
fn berlekamp_massey(seq: &[u64], fr: &mut ModField) -> Vec<u64> {
    let mut c_poly = vec![1u64];
    let mut b_poly = vec![1u64];
    let mut l_deg = 0usize;
    let mut m_shift = 1usize;
    let mut b_disc = 1u64;

    for n in 0..seq.len() {
        let mut disc = seq[n];
        for i in 1..=l_deg {
            let s_val = seq[n - i];
            let c_val = c_poly[i];
            if c_val != 0 && s_val != 0 {
                let prod = fr.mul(c_val, s_val);
                disc = fr.add(disc, prod);
            }
        }
        if disc == 0 {
            m_shift += 1;
        } else {
            let saved_c = c_poly.clone();
            let inv_b = fr.inv(b_disc);
            let coef = fr.mul(disc, inv_b);
            let needed = b_poly.len() + m_shift;
            if c_poly.len() < needed {
                c_poly.resize(needed, 0);
            }
            for (j, &bj) in b_poly.iter().enumerate() {
                if bj != 0 {
                    let prod = fr.mul(coef, bj);
                    c_poly[j + m_shift] = fr.sub(c_poly[j + m_shift], prod);
                }
            }
            if 2 * l_deg <= n {
                l_deg = n + 1 - l_deg;
                b_poly = saved_c;
                b_disc = disc;
                m_shift = 1;
            } else {
                m_shift += 1;
            }
        }
    }
    c_poly.truncate(l_deg + 1);
    c_poly
}

struct WiedemannSolveResult {
    w: Vec<u64>,
    minpoly_deg: usize,
    attempts: usize,
}

/// Scalar Sparse Wiedemann solver for nonsingular `A w = rhs` (`A = M^T`, `B x B`) over `F_r`.
fn solve_sparse_wiedemann(
    a_mat: &[SparseRow],
    rhs: &[u64],
    rng: &mut SplitMix64,
    fr: &mut ModField,
) -> WiedemannSolveResult {
    let b_dim = a_mat.len();
    assert_eq!(rhs.len(), b_dim);

    for attempt in 1..=16 {
        let mut u = Vec::with_capacity(b_dim);
        for _ in 0..b_dim {
            u.push(rng.next_nonzero_mod(fr.q));
        }

        // Build 2*B Krylov vectors v_0 = rhs, v_{t+1} = A v_t (2*B - 1 matvecs) + 1 check matvec = 2*B matvecs.
        let mut krylov = Vec::with_capacity(2 * b_dim);
        let mut seq = Vec::with_capacity(2 * b_dim);
        let mut cur = rhs.to_vec();
        for t in 0..(2 * b_dim) {
            let mut dot = 0u64;
            for i in 0..b_dim {
                if cur[i] != 0 {
                    let prod = fr.mul(u[i], cur[i]);
                    dot = fr.add(dot, prod);
                }
            }
            seq.push(dot);
            if t + 1 < 2 * b_dim {
                let nxt = sparse_matvec(a_mat, &cur, fr);
                krylov.push(cur);
                cur = nxt;
            } else {
                krylov.push(cur);
                break;
            }
        }

        let c_poly = berlekamp_massey(&seq, fr);
        let l_deg = c_poly.len() - 1;
        if l_deg == 0 || l_deg > b_dim {
            continue;
        }
        let c_l = c_poly[l_deg];
        if c_l == 0 {
            continue;
        }

        // z = v_{L-1} + C_1 v_{L-2} + ... + C_{L-1} v_0; verify A z == -C_L rhs (1 sparse matvec).
        let mut z = krylov[l_deg - 1].clone();
        for idx in 1..l_deg {
            let ci = c_poly[idx];
            if ci != 0 {
                let vec_ref = &krylov[l_deg - 1 - idx];
                for j in 0..b_dim {
                    let vj = vec_ref[j];
                    if vj != 0 {
                        let prod = fr.mul(ci, vj);
                        z[j] = fr.add(z[j], prod);
                    }
                }
            }
        }

        let az = sparse_matvec(a_mat, &z, fr);
        let neg_cl = fr.neg(c_l);
        let mut exact = true;
        for i in 0..b_dim {
            let target_i = if rhs[i] == 0 {
                0
            } else {
                fr.mul(neg_cl, rhs[i])
            };
            if az[i] != target_i {
                exact = false;
                break;
            }
        }
        if !exact {
            continue;
        }

        let inv_neg_cl = fr.inv(neg_cl);
        let mut w = vec![0u64; b_dim];
        for i in 0..b_dim {
            if z[i] != 0 {
                w[i] = fr.mul(z[i], inv_neg_cl);
            }
        }
        return WiedemannSolveResult {
            w,
            minpoly_deg: l_deg,
            attempts: attempt,
        };
    }
    panic!("scalar sparse Wiedemann failed to find full annihilator in 16 projections");
}

struct MarkowitzSolveResult {
    w: Vec<u64>,
    fill_nnz_peak: usize,
}

/// Exact Markowitz Sparse Gaussian Elimination for `A w = rhs` (`B x B`) over `F_r`.
fn solve_markowitz_gauss(
    a_mat: &[SparseRow],
    rhs: &[u64],
    fr: &mut ModField,
) -> MarkowitzSolveResult {
    let b_dim = a_mat.len();
    let mut rows: Vec<SparseRow> = a_mat.to_vec();
    let mut b_vec: Vec<u64> = rhs.to_vec();
    let mut row_active = vec![true; b_dim];
    let mut col_active = vec![true; b_dim];
    let mut piv_order: Vec<(usize, usize)> = Vec::with_capacity(b_dim);

    let mut fill_nnz_peak: usize = rows.iter().map(Vec::len).sum();

    for _step in 0..b_dim {
        let mut col_counts = vec![0usize; b_dim];
        for (r_idx, row) in rows.iter().enumerate() {
            if row_active[r_idx] {
                for &(c_idx, _) in row {
                    if col_active[c_idx] {
                        col_counts[c_idx] += 1;
                    }
                }
            }
        }

        let mut best: Option<(usize, usize, usize)> = None; // (score, row, col)
        for (r_idx, row) in rows.iter().enumerate() {
            if !row_active[r_idx] {
                continue;
            }
            let r_deg = row.len();
            assert!(r_deg > 0, "singular matrix in Markowitz solver");
            for &(c_idx, _) in row {
                let c_deg = col_counts[c_idx];
                let score = (r_deg - 1) * (c_deg - 1);
                let replace = match best {
                    None => true,
                    Some((b_score, b_r, b_c)) => {
                        score < b_score
                            || (score == b_score && (r_idx < b_r || (r_idx == b_r && c_idx < b_c)))
                    }
                };
                if replace {
                    best = Some((score, r_idx, c_idx));
                }
            }
        }

        let (_, piv_r, piv_c) = best.expect("no active pivot found in Markowitz solver");
        let piv_val = rows[piv_r]
            .iter()
            .find(|&&(c, _)| c == piv_c)
            .expect("pivot entry missing")
            .1;
        let inv_piv = fr.inv(piv_val);

        for entry in &mut rows[piv_r] {
            if entry.0 == piv_c {
                entry.1 = 1;
            } else {
                entry.1 = fr.mul(entry.1, inv_piv);
            }
        }
        if b_vec[piv_r] != 0 {
            b_vec[piv_r] = fr.mul(b_vec[piv_r], inv_piv);
        }

        let piv_row_tail: SparseRow = rows[piv_r]
            .iter()
            .copied()
            .filter(|&(c, _)| c != piv_c)
            .collect();
        let piv_rhs = b_vec[piv_r];

        row_active[piv_r] = false;
        col_active[piv_c] = false;
        piv_order.push((piv_r, piv_c));

        for r_idx in 0..b_dim {
            if !row_active[r_idx] {
                continue;
            }
            let Some(pos) = rows[r_idx].iter().position(|&(c, _)| c == piv_c) else {
                continue;
            };
            let factor = rows[r_idx][pos].1;
            let mut cur_no_piv = Vec::with_capacity(rows[r_idx].len() - 1);
            for (idx, &entry) in rows[r_idx].iter().enumerate() {
                if idx != pos {
                    cur_no_piv.push(entry);
                }
            }

            let mut merged = Vec::with_capacity(cur_no_piv.len() + piv_row_tail.len());
            let mut i = 0usize;
            let mut j = 0usize;
            while i < cur_no_piv.len() && j < piv_row_tail.len() {
                let (ci, vi) = cur_no_piv[i];
                let (cj, vj) = piv_row_tail[j];
                if ci < cj {
                    merged.push((ci, vi));
                    i += 1;
                } else if cj < ci {
                    let prod = fr.mul(factor, vj);
                    let neg_p = fr.neg(prod);
                    if neg_p != 0 {
                        merged.push((cj, neg_p));
                    }
                    j += 1;
                } else {
                    let prod = fr.mul(factor, vj);
                    let diff = fr.sub(vi, prod);
                    if diff != 0 {
                        merged.push((ci, diff));
                    }
                    i += 1;
                    j += 1;
                }
            }
            while i < cur_no_piv.len() {
                merged.push(cur_no_piv[i]);
                i += 1;
            }
            while j < piv_row_tail.len() {
                let (cj, vj) = piv_row_tail[j];
                let prod = fr.mul(factor, vj);
                let neg_p = fr.neg(prod);
                if neg_p != 0 {
                    merged.push((cj, neg_p));
                }
                j += 1;
            }
            rows[r_idx] = merged;

            if piv_rhs != 0 {
                let prod = fr.mul(factor, piv_rhs);
                b_vec[r_idx] = fr.sub(b_vec[r_idx], prod);
            }
        }

        let current_nnz: usize = rows.iter().map(Vec::len).sum();
        if current_nnz > fill_nnz_peak {
            fill_nnz_peak = current_nnz;
        }
    }

    let mut w = vec![0u64; b_dim];
    for &(piv_r, piv_c) in piv_order.iter().rev() {
        let mut acc = b_vec[piv_r];
        for &(c, val) in &rows[piv_r] {
            if c != piv_c && w[c] != 0 {
                let prod = fr.mul(val, w[c]);
                acc = fr.sub(acc, prod);
            }
        }
        w[piv_c] = acc;
    }

    MarkowitzSolveResult { w, fill_nnz_peak }
}

fn recover_dlp_from_w(
    w: &[u64],
    rel_a: &[u64],
    rel_b: &[u64],
    rhs_a_star: u64,
    rhs_b_star: u64,
    fr: &mut ModField,
) -> Option<u64> {
    let mut wt_a = 0u64;
    let mut wt_b = 0u64;
    for i in 0..w.len() {
        let wi = w[i];
        if wi != 0 {
            if rel_a[i] != 0 {
                let pa = fr.mul(wi, rel_a[i]);
                wt_a = fr.add(wt_a, pa);
            }
            if rel_b[i] != 0 {
                let pb = fr.mul(wi, rel_b[i]);
                wt_b = fr.add(wt_b, pb);
            }
        }
    }
    let denom = fr.sub(wt_b, rhs_b_star);
    if denom == 0 {
        return None;
    }
    let numer = fr.sub(rhs_a_star, wt_a);
    let inv_d = fr.inv(denom);
    Some(fr.mul(numer, inv_d))
}

/// Find deterministic weight-3 cyclic-circulant offsets `(0, c1, c2)` whose `B x B` circulant
/// is nonsingular over `F_r`.
fn build_full_rank_circulant(b_dim: usize, r: u64) -> Vec<SparseRow> {
    for c1 in 1..b_dim {
        for c2 in (c1 + 1)..b_dim {
            let mut rows = Vec::with_capacity(b_dim);
            for i in 0..b_dim {
                let mut row = vec![(i, 1u64), ((i + c1) % b_dim, 1u64), ((i + c2) % b_dim, 1u64)];
                row.sort_unstable_by_key(|&(c, _)| c);
                rows.push(row);
            }
            let mut tracker = RankTracker::new(b_dim, r);
            let mut ok = true;
            for row in &rows {
                if !tracker.try_insert(row) {
                    ok = false;
                    break;
                }
            }
            if ok && tracker.rank == b_dim {
                return rows;
            }
        }
    }
    panic!("no weight-3 full-rank cyclic circulant found for B={b_dim}, r={r}");
}

#[derive(Clone, Debug)]
struct RunRecord {
    p: u64,
    r: u64,
    b_size: usize,
    scale_label: &'static str,
    arm: &'static str,
    seed_idx: u64,
    queries_to_full_rank: u64,
    queries_at_50pct: u64,
    queries_at_75pct: u64,
    queries_at_90pct: u64,
    smooth_hits_total: u64,
    dependent_smooth_hits: u64,
    matrix_nnz: u64,
    displacement_rank: u64,
    wiedemann_minpoly_deg: u64,
    wiedemann_attempts: u64,
    markowitz_peak_nnz: u64,
    collection_ops: u64,
    collection_adds: u64,
    collection_invs: u64,
    wiedemann_la_ops: u64,
    wiedemann_la_adds: u64,
    gauss_la_ops: u64,
    gauss_la_adds: u64,
    combined_wiedemann_ops: u64,
    combined_gauss_ops: u64,
    rank_tracker_instrument_ops: u64,
    verified_wiedemann: bool,
    verified_gauss: bool,
    solvers_agree: bool,
}

fn run_single_instance(cell: &CellSpec, arm: StrideArm, seed_idx: u64) -> RunRecord {
    let curve = Curve {
        p: cell.p,
        a: cell.a,
        b: cell.b,
    };
    let g_pt = Point::Affine(cell.gx, cell.gy);
    assert!(curve.on_curve(g_pt));

    // Draw target Q = [k_secret] G using instance stream (shared across all arms).
    let mut inst_rng = SplitMix64::from_domain("instance", ROOT_SEED, cell.p, cell.b_size, seed_idx);
    let k_secret = 2 + inst_rng.next_bounded(cell.r - 3);
    let mut setup_target_fp = ModField::new(cell.p);
    let q_pt = curve.scalar_mul(k_secret, g_pt, &mut setup_target_fp);
    assert!(curve.on_curve(q_pt) && q_pt != Point::Infinity);

    if arm == StrideArm::PlantedCirculant {
        let rows = build_full_rank_circulant(cell.b_size, cell.r);
        let disp_rank = cyclic_displacement_rank(&rows, cell.b_size, cell.r) as u64;
        let nnz: usize = rows.iter().map(Vec::len).sum();

        // Plant consistent FB logs x_0 = 1, x_1..x_{B-1} from seeded control stream, and set a_i + b_i k = (C x)_i.
        let mut ctrl_rng =
            SplitMix64::from_domain("arm-planted", ROOT_SEED, cell.p, cell.b_size, seed_idx);
        let mut x_logs = Vec::with_capacity(cell.b_size);
        x_logs.push(1u64);
        for _ in 1..cell.b_size {
            x_logs.push(ctrl_rng.next_nonzero_mod(cell.r));
        }
        let mut rel_a = Vec::with_capacity(cell.b_size);
        let mut rel_b = Vec::with_capacity(cell.b_size);
        for row in &rows {
            let mut sum_cx = 0u64;
            for &(col, val) in row {
                sum_cx = (sum_cx + val * x_logs[col]) % cell.r;
            }
            let bi = ctrl_rng.next_nonzero_mod(cell.r);
            let bk = (bi * k_secret) % cell.r;
            let ai = mod_sub(sum_cx, bk, cell.r);
            rel_a.push(ai);
            rel_b.push(bi);
        }

        let mt = transpose_sparse(&rows, cell.b_size);
        let mut e0 = vec![0u64; cell.b_size];
        e0[0] = 1;

        let mut wied_rng =
            SplitMix64::from_domain("wiedemann-planted", ROOT_SEED, cell.p, cell.b_size, seed_idx);
        let mut wied_fr = ModField::new(cell.r);
        let wied_res = solve_sparse_wiedemann(&mt, &e0, &mut wied_rng, &mut wied_fr);
        let k_wied = recover_dlp_from_w(&wied_res.w, &rel_a, &rel_b, 1, 0, &mut wied_fr)
            .expect("planted circulant denominator nonzero");

        let mut gauss_fr = ModField::new(cell.r);
        let gauss_res = solve_markowitz_gauss(&mt, &e0, &mut gauss_fr);
        let k_gauss = recover_dlp_from_w(&gauss_res.w, &rel_a, &rel_b, 1, 0, &mut gauss_fr)
            .expect("planted circulant gauss denominator nonzero");

        let mut chk_fp = ModField::new(cell.p);
        let ok_wied = curve.scalar_mul(k_wied, g_pt, &mut chk_fp) == q_pt && k_wied == k_secret;
        let ok_gauss = curve.scalar_mul(k_gauss, g_pt, &mut chk_fp) == q_pt && k_gauss == k_secret;
        let agree = k_wied == k_gauss && wied_res.w == gauss_res.w;
        assert!(ok_wied && ok_gauss && agree);

        return RunRecord {
            p: cell.p,
            r: cell.r,
            b_size: cell.b_size,
            scale_label: cell.scale_label,
            arm: arm.as_str(),
            seed_idx,
            queries_to_full_rank: cell.b_size as u64,
            queries_at_50pct: (cell.b_size / 2) as u64,
            queries_at_75pct: ((cell.b_size * 3).div_ceil(4)) as u64,
            queries_at_90pct: ((cell.b_size * 9).div_ceil(10)) as u64,
            smooth_hits_total: cell.b_size as u64,
            dependent_smooth_hits: 0,
            matrix_nnz: nnz as u64,
            displacement_rank: disp_rank,
            wiedemann_minpoly_deg: wied_res.minpoly_deg as u64,
            wiedemann_attempts: wied_res.attempts as u64,
            markowitz_peak_nnz: gauss_res.fill_nnz_peak as u64,
            collection_ops: 0,
            collection_adds: 0,
            collection_invs: 0,
            wiedemann_la_ops: wied_fr.counts.muls_incl_inv,
            wiedemann_la_adds: wied_fr.counts.adds,
            gauss_la_ops: gauss_fr.counts.muls_incl_inv,
            gauss_la_adds: gauss_fr.counts.adds,
            combined_wiedemann_ops: wied_fr.counts.muls_incl_inv,
            combined_gauss_ops: gauss_fr.counts.muls_incl_inv,
            rank_tracker_instrument_ops: 0,
            verified_wiedemann: ok_wied,
            verified_gauss: ok_gauss,
            solvers_agree: agree,
        };
    }

    // Real curve collection + LA pipeline (coordinate-only access to Q = q_pt).
    let fb = build_factor_base(cell);
    let mitm = MitmTable::build(curve, fb);

    let mut coll_fp = ModField::new(cell.p);
    coll_fp.counts.add_assign(mitm.setup_counts);

    let win_g = Window4::new(curve, g_pt, &mut coll_fp);
    let win_q = Window4::new(curve, q_pt, &mut coll_fp);

    let (arm_tag, eff_seed) = match arm {
        StrideArm::Ap => ("arm-ap", seed_idx),
        StrideArm::Paley => ("arm-paley", seed_idx),
        StrideArm::Random => ("arm-random", seed_idx),
        StrideArm::Hybrid => ("arm-hybrid", seed_idx),
        StrideArm::RandomAa => ("arm-random", seed_idx + AA_SEED_OFFSET),
        StrideArm::PlantedCirculant => unreachable!(),
    };
    let mut stride_rng =
        SplitMix64::from_domain(arm_tag, ROOT_SEED, cell.p, cell.b_size, eff_seed);
    let mut engine = StrideEngine::new(
        arm,
        cell,
        curve,
        &win_g,
        &win_q,
        &mut stride_rng,
        &mut coll_fp,
    );

    let mut tracker = RankTracker::new(cell.b_size, cell.r);
    let mut rows: Vec<SparseRow> = Vec::with_capacity(cell.b_size);
    let mut rel_a: Vec<u64> = Vec::with_capacity(cell.b_size);
    let mut rel_b: Vec<u64> = Vec::with_capacity(cell.b_size);
    let mut query_at_rank = vec![0u64; cell.b_size + 1];

    let mut queries = 0u64;
    let mut smooth_hits = 0u64;
    let mut dependent_hits = 0u64;

    while tracker.rank < cell.b_size {
        queries += 1;
        assert!(
            (queries as usize) <= MAX_QUERIES,
            "exceeded MAX_QUERIES on p={} B={} arm={} seed={}",
            cell.p,
            cell.b_size,
            arm.as_str(),
            seed_idx
        );
        let (r_pt, aj, bj) = engine.next_target(&mut stride_rng, &mut coll_fp);
        if let Some(triple) = mitm.decompose_m3(r_pt, &mut coll_fp) {
            // Soundness check (uncounted sanity assertion on curve identity)
            let mut verify_fp = ModField::new(cell.p);
            let p1 = Point::Affine(mitm.fb[triple[0]].0, mitm.fb[triple[0]].1);
            let p2 = Point::Affine(mitm.fb[triple[1]].0, mitm.fb[triple[1]].1);
            let p3 = Point::Affine(mitm.fb[triple[2]].0, mitm.fb[triple[2]].1);
            let sum12 = curve.add(p1, p2, &mut verify_fp);
            let sum123 = curve.add(sum12, p3, &mut verify_fp);
            assert_eq!(sum123, r_pt, "MITM witness failed exact curve sum identity");

            smooth_hits += 1;
            let srow = triple_to_sparse_row(triple, cell.r);
            if tracker.try_insert(&srow) {
                rows.push(srow);
                rel_a.push(aj);
                rel_b.push(bj);
                query_at_rank[tracker.rank] = queries;
            } else {
                dependent_hits += 1;
            }
        }
    }

    let disp_rank = cyclic_displacement_rank(&rows, cell.b_size, cell.r) as u64;
    let nnz: usize = rows.iter().map(Vec::len).sum();
    let mt = transpose_sparse(&rows, cell.b_size);

    let mut e0 = vec![0u64; cell.b_size];
    e0[0] = 1;

    let mut wied_rng =
        SplitMix64::from_domain("wiedemann", ROOT_SEED, cell.p, cell.b_size, eff_seed);
    let mut wied_fr = ModField::new(cell.r);
    let mut gauss_fr = ModField::new(cell.r);

    let wied_res = solve_sparse_wiedemann(&mt, &e0, &mut wied_rng, &mut wied_fr);
    let gauss_res = solve_markowitz_gauss(&mt, &e0, &mut gauss_fr);

    let (k_wied, k_gauss, mut solvers_agree) = match (
        recover_dlp_from_w(&wied_res.w, &rel_a, &rel_b, 1, 0, &mut wied_fr),
        recover_dlp_from_w(&gauss_res.w, &rel_a, &rel_b, 1, 0, &mut gauss_fr),
    ) {
        (Some(kw), Some(kg)) => (kw, kg, wied_res.w == gauss_res.w && kw == kg),
        _ => {
            // Fallback (< 1/r probability) if w^T b == 0 mod r: draw one auxiliary off-line smooth relation.
            let mut aux_rng = SplitMix64::from_domain(
                "aux-fallback",
                ROOT_SEED,
                cell.p,
                cell.b_size,
                eff_seed,
            );
            let mut aux_walk = RandomWalk::new(
                curve,
                cell.r,
                16,
                &win_g,
                &win_q,
                &mut aux_rng,
                &mut coll_fp,
            );
            loop {
                queries += 1;
                let (r_pt, a_star, b_star) = aux_walk.next_target(&mut aux_rng, &mut coll_fp);
                if let Some(triple) = mitm.decompose_m3(r_pt, &mut coll_fp) {
                    let srow = triple_to_sparse_row(triple, cell.r);
                    let mut m_star = vec![0u64; cell.b_size];
                    for &(c, v) in &srow {
                        m_star[c] = v;
                    }
                    let wr2 = solve_sparse_wiedemann(&mt, &m_star, &mut wied_rng, &mut wied_fr);
                    let gr2 = solve_markowitz_gauss(&mt, &m_star, &mut gauss_fr);
                    if let (Some(kw), Some(kg)) = (
                        recover_dlp_from_w(&wr2.w, &rel_a, &rel_b, a_star, b_star, &mut wied_fr),
                        recover_dlp_from_w(&gr2.w, &rel_a, &rel_b, a_star, b_star, &mut gauss_fr),
                    ) {
                        break (kw, kg, wr2.w == gr2.w && kw == kg);
                    }
                }
            }
        }
    };

    // Coordinate-only verification: [k_recovered] G == Q (charged to each solver's verification check?
    // Curve check is an O(log r) scalar mul; verify exact curve equality and planted agreement).
    let mut chk_fp = ModField::new(cell.p);
    let ok_wied = curve.scalar_mul(k_wied, g_pt, &mut chk_fp) == q_pt && k_wied == k_secret;
    let ok_gauss = curve.scalar_mul(k_gauss, g_pt, &mut chk_fp) == q_pt && k_gauss == k_secret;
    solvers_agree = solvers_agree && (k_wied == k_gauss);
    assert!(
        ok_wied && ok_gauss && solvers_agree,
        "DLP recovery mismatch on p={} B={} arm={} seed={}",
        cell.p,
        cell.b_size,
        arm.as_str(),
        seed_idx
    );

    let r50 = cell.b_size.div_ceil(2);
    let r75 = (cell.b_size * 3).div_ceil(4);
    let r90 = (cell.b_size * 9).div_ceil(10);

    let collection_ops = coll_fp.counts.muls_incl_inv;
    let wiedemann_la_ops = wied_fr.counts.muls_incl_inv;
    let gauss_la_ops = gauss_fr.counts.muls_incl_inv;

    RunRecord {
        p: cell.p,
        r: cell.r,
        b_size: cell.b_size,
        scale_label: cell.scale_label,
        arm: arm.as_str(),
        seed_idx,
        queries_to_full_rank: queries,
        queries_at_50pct: query_at_rank[r50],
        queries_at_75pct: query_at_rank[r75],
        queries_at_90pct: query_at_rank[r90],
        smooth_hits_total: smooth_hits,
        dependent_smooth_hits: dependent_hits,
        matrix_nnz: nnz as u64,
        displacement_rank: disp_rank,
        wiedemann_minpoly_deg: wied_res.minpoly_deg as u64,
        wiedemann_attempts: wied_res.attempts as u64,
        markowitz_peak_nnz: gauss_res.fill_nnz_peak as u64,
        collection_ops,
        collection_adds: coll_fp.counts.adds,
        collection_invs: coll_fp.counts.invs,
        wiedemann_la_ops,
        wiedemann_la_adds: wied_fr.counts.adds,
        gauss_la_ops,
        gauss_la_adds: gauss_fr.counts.adds,
        combined_wiedemann_ops: collection_ops + wiedemann_la_ops,
        combined_gauss_ops: collection_ops + gauss_la_ops,
        rank_tracker_instrument_ops: tracker.instrument_fr.counts.muls_incl_inv,
        verified_wiedemann: ok_wied,
        verified_gauss: ok_gauss,
        solvers_agree,
    }
}

/// Matched negation-map 32-adding Pollard rho solver on `(E, G, Q)` for distance-to-rho reporting.
fn run_matched_pollard_rho(cell: &CellSpec, seed_idx: u64) -> (u64, u64, bool) {
    let curve = Curve {
        p: cell.p,
        a: cell.a,
        b: cell.b,
    };
    let g_pt = Point::Affine(cell.gx, cell.gy);
    let mut inst_rng = SplitMix64::from_domain("instance", ROOT_SEED, cell.p, cell.b_size, seed_idx);
    let k_secret = 2 + inst_rng.next_bounded(cell.r - 3);
    let mut tmp_fp = ModField::new(cell.p);
    let q_pt = curve.scalar_mul(k_secret, g_pt, &mut tmp_fp);

    let mut rho_fp = ModField::new(cell.p);
    let win_g = Window4::new(curve, g_pt, &mut rho_fp);
    let win_q = Window4::new(curve, q_pt, &mut rho_fp);

    let mut rng = SplitMix64::from_domain("matched-rho", ROOT_SEED, cell.p, cell.b_size, seed_idx);
    let r_size = 32usize;
    let mut table_pt = Vec::with_capacity(r_size);
    let mut table_c = Vec::with_capacity(r_size);
    let mut table_d = Vec::with_capacity(r_size);
    while table_pt.len() < r_size {
        let c = rng.next_nonzero_mod(cell.r);
        let d = rng.next_nonzero_mod(cell.r);
        let pt = eval_comb_window4(curve, c, d, &win_g, &win_q, &mut rho_fp);
        if pt != Point::Infinity {
            table_pt.push(pt);
            table_c.push(c);
            table_d.push(d);
        }
    }

    let half_p = (cell.p - 1) / 2;
    let canon = |pt: Point, a: u64, b: u64, fp: &mut ModField| -> (Point, u64, u64) {
        match pt {
            Point::Affine(x, y) if y > half_p => (
                Point::Affine(x, fp.neg(y)),
                mod_sub(0, a, cell.r),
                mod_sub(0, b, cell.r),
            ),
            other => (other, a, b),
        }
    };

    // Direct x-indexed visited table (p <= 131071, canonical y <= (p-1)/2 determines point uniquely!).
    let mut visited: Vec<Option<(u64, u64, u64)>> = vec![None; (cell.p as usize) + 1];
    let fresh = |rng: &mut SplitMix64, fp: &mut ModField| -> (Point, u64, u64) {
        loop {
            let a = rng.next_nonzero_mod(cell.r);
            let b = rng.next_nonzero_mod(cell.r);
            let pt = eval_comb_window4(curve, a, b, &win_g, &win_q, fp);
            if pt != Point::Infinity {
                return canon(pt, a, b, fp);
            }
        }
    };

    let (mut pt, mut a, mut b) = fresh(&mut rng, &mut rho_fp);
    let mut last_j = usize::MAX;
    let mut steps = 0u64;
    loop {
        let key = match pt {
            Point::Infinity => cell.p as usize,
            Point::Affine(x, _) => x as usize,
        };
        let cur_y = match pt {
            Point::Infinity => 0,
            Point::Affine(_, y) => y,
        };
        if let Some((vy, a2, b2)) = visited[key] {
            if vy == cur_y {
                let db = mod_sub(b, b2, cell.r);
                if db != 0 {
                    let da = mod_sub(a2, a, cell.r);
                    let mut fr = ModField::new(cell.r);
                    let inv_db = fr.inv(db);
                    let k_found = fr.mul(da, inv_db);
                    let total_ops = rho_fp.counts.muls_incl_inv + fr.counts.muls_incl_inv;
                    let mut v_fp = ModField::new(cell.p);
                    let ok =
                        curve.scalar_mul(k_found, g_pt, &mut v_fp) == q_pt && k_found == k_secret;
                    assert!(ok, "Pollard rho recovered wrong discrete log");
                    return (steps, total_ops, ok);
                }
                (pt, a, b) = fresh(&mut rng, &mut rho_fp);
                last_j = usize::MAX;
                continue;
            }
        }
        visited[key] = Some((cur_y, a, b));
        let mut j = (key.wrapping_mul(0x9e37_79b1)) % r_size;
        if j == last_j {
            j = (j + 1) % r_size;
        }
        last_j = j;
        let next_raw = curve.add(pt, table_pt[j], &mut rho_fp);
        let na = mod_add(a, table_c[j], cell.r);
        let nb = mod_add(b, table_d[j], cell.r);
        (pt, a, b) = canon(next_raw, na, nb, &mut rho_fp);
        steps += 1;
    }
}

fn mean_f64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let s: u128 = vals.iter().map(|&v| u128::from(v)).sum();
    (s as f64) / (vals.len() as f64)
}

fn median_f64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut v = vals.to_vec();
    v.sort_unstable();
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2] as f64
    } else {
        (v[n / 2 - 1] as f64 + v[n / 2] as f64) * 0.5
    }
}

fn run_otto_mode(arm: StrideArm, seed_idx: u64) {
    let mut queries_sum = 0u64;
    let mut disp_rank_sum = 0u64;
    let mut collection_ops_sum = 0u64;
    let mut wiedemann_la_ops_sum = 0u64;
    let mut gauss_la_ops_sum = 0u64;
    let mut combined_wiedemann_ops_sum = 0u64;
    let mut verified_count = 0u64;

    for cell in &CELLS {
        let rec = run_single_instance(cell, arm, seed_idx);
        queries_sum += rec.queries_to_full_rank;
        disp_rank_sum += rec.displacement_rank;
        collection_ops_sum += rec.collection_ops;
        wiedemann_la_ops_sum += rec.wiedemann_la_ops;
        gauss_la_ops_sum += rec.gauss_la_ops;
        combined_wiedemann_ops_sum += rec.combined_wiedemann_ops;
        if rec.verified_wiedemann && rec.verified_gauss && rec.solvers_agree {
            verified_count += 1;
        }
    }

    println!(
        "{{\"collection_ops\":{},\"combined_wiedemann_ops\":{},\"displacement_rank\":{},\"gauss_la_ops\":{},\"queries_to_full_rank\":{},\"verified_solves\":{},\"wiedemann_la_ops\":{}}}",
        collection_ops_sum,
        combined_wiedemann_ops_sum,
        disp_rank_sum,
        gauss_la_ops_sum,
        queries_sum,
        verified_count,
        wiedemann_la_ops_sum
    );
}

fn run_full_experiment(out_path: &str) {
    let stride_arms = [
        StrideArm::Ap,
        StrideArm::Paley,
        StrideArm::Random,
        StrideArm::Hybrid,
        StrideArm::RandomAa,
        StrideArm::PlantedCirculant,
    ];

    let mut all_records: Vec<RunRecord> =
        Vec::with_capacity(CELLS.len() * stride_arms.len() * SEEDS_PER_CELL);
    let mut cell_json_entries: Vec<String> = Vec::new();

    // Run matched Pollard rho per cell (10 paired seeds each).
    let mut rho_means_by_cell = Vec::with_capacity(CELLS.len());
    for cell in &CELLS {
        let mut rho_ops_vec = Vec::with_capacity(SEEDS_PER_CELL);
        let mut rho_steps_vec = Vec::with_capacity(SEEDS_PER_CELL);
        for s in 0..(SEEDS_PER_CELL as u64) {
            let (steps, ops, ok) = run_matched_pollard_rho(cell, s);
            assert!(ok);
            rho_steps_vec.push(steps);
            rho_ops_vec.push(ops);
        }
        rho_means_by_cell.push((mean_f64(&rho_steps_vec), mean_f64(&rho_ops_vec)));
    }

    for (cell_idx, cell) in CELLS.iter().enumerate() {
        let (rho_mean_steps, rho_mean_ops) = rho_means_by_cell[cell_idx];
        for &arm in &stride_arms {
            let mut cell_recs = Vec::with_capacity(SEEDS_PER_CELL);
            for s in 0..(SEEDS_PER_CELL as u64) {
                let rec = run_single_instance(cell, arm, s);
                cell_recs.push(rec.clone());
                all_records.push(rec);
            }
            for (expected_s, rec) in cell_recs.iter().enumerate() {
                assert_eq!(rec.p, cell.p);
                assert_eq!(rec.r, cell.r);
                assert_eq!(rec.b_size, cell.b_size);
                assert_eq!(rec.scale_label, cell.scale_label);
                assert_eq!(rec.seed_idx, expected_s as u64);
            }
            let q_vals: Vec<u64> = cell_recs.iter().map(|r| r.queries_to_full_rank).collect();
            let q50_vals: Vec<u64> = cell_recs.iter().map(|r| r.queries_at_50pct).collect();
            let q75_vals: Vec<u64> = cell_recs.iter().map(|r| r.queries_at_75pct).collect();
            let q90_vals: Vec<u64> = cell_recs.iter().map(|r| r.queries_at_90pct).collect();
            let sm_vals: Vec<u64> = cell_recs.iter().map(|r| r.smooth_hits_total).collect();
            let dep_vals: Vec<u64> = cell_recs.iter().map(|r| r.dependent_smooth_hits).collect();
            let nnz_vals: Vec<u64> = cell_recs.iter().map(|r| r.matrix_nnz).collect();
            let dr_vals: Vec<u64> = cell_recs.iter().map(|r| r.displacement_rank).collect();
            let mp_vals: Vec<u64> = cell_recs.iter().map(|r| r.wiedemann_minpoly_deg).collect();
            let att_vals: Vec<u64> = cell_recs.iter().map(|r| r.wiedemann_attempts).collect();
            let mk_vals: Vec<u64> = cell_recs.iter().map(|r| r.markowitz_peak_nnz).collect();
            let col_vals: Vec<u64> = cell_recs.iter().map(|r| r.collection_ops).collect();
            let cadd_vals: Vec<u64> = cell_recs.iter().map(|r| r.collection_adds).collect();
            let cinv_vals: Vec<u64> = cell_recs.iter().map(|r| r.collection_invs).collect();
            let wla_vals: Vec<u64> = cell_recs.iter().map(|r| r.wiedemann_la_ops).collect();
            let wadd_vals: Vec<u64> = cell_recs.iter().map(|r| r.wiedemann_la_adds).collect();
            let gla_vals: Vec<u64> = cell_recs.iter().map(|r| r.gauss_la_ops).collect();
            let gadd_vals: Vec<u64> = cell_recs.iter().map(|r| r.gauss_la_adds).collect();
            let cw_vals: Vec<u64> = cell_recs.iter().map(|r| r.combined_wiedemann_ops).collect();
            let cg_vals: Vec<u64> = cell_recs.iter().map(|r| r.combined_gauss_ops).collect();
            let inst_vals: Vec<u64> = cell_recs
                .iter()
                .map(|r| r.rank_tracker_instrument_ops)
                .collect();
            let ver_cnt = cell_recs
                .iter()
                .filter(|r| r.verified_wiedemann && r.verified_gauss && r.solvers_agree)
                .count();

            let q_mean = mean_f64(&q_vals);
            let cw_mean = mean_f64(&cw_vals);
            let stuck_tail_ratio = if mean_f64(&q90_vals) > 0.0 {
                (q_mean - mean_f64(&q90_vals)) / q_mean
            } else {
                0.0
            };

            cell_json_entries.push(format!(
                "    {{\n      \"p\": {},\n      \"r\": {},\n      \"B\": {},\n      \"scale_label\": \"{}\",\n      \"paley_q\": {},\n      \"arm\": \"{}\",\n      \"n_seeds\": {},\n      \"verified_both_solvers\": {},\n      \"queries_mean\": {:.4},\n      \"queries_median\": {:.4},\n      \"queries_per_B_mean\": {:.4},\n      \"queries_at_50pct_mean\": {:.4},\n      \"queries_at_75pct_mean\": {:.4},\n      \"queries_at_90pct_mean\": {:.4},\n      \"last_10pct_rank_query_fraction\": {:.4},\n      \"smooth_hits_mean\": {:.4},\n      \"dependent_hits_mean\": {:.4},\n      \"matrix_nnz_mean\": {:.2},\n      \"displacement_rank_mean\": {:.4},\n      \"displacement_rank_max\": {},\n      \"wiedemann_minpoly_deg_mean\": {:.4},\n      \"wiedemann_attempts_mean\": {:.2},\n      \"markowitz_peak_nnz_mean\": {:.4},\n      \"collection_ops_mean\": {:.2},\n      \"collection_adds_mean\": {:.2},\n      \"collection_invs_mean\": {:.2},\n      \"wiedemann_la_ops_mean\": {:.2},\n      \"wiedemann_la_adds_mean\": {:.2},\n      \"gauss_la_ops_mean\": {:.2},\n      \"gauss_la_adds_mean\": {:.2},\n      \"combined_wiedemann_ops_mean\": {:.2},\n      \"combined_wiedemann_ops_median\": {:.2},\n      \"combined_gauss_ops_mean\": {:.2},\n      \"rank_tracker_instrument_ops_mean\": {:.2},\n      \"matched_rho_steps_mean\": {:.2},\n      \"matched_rho_ops_mean\": {:.2},\n      \"distance_to_matched_rho_ratio\": {:.4}\n    }}",
                cell.p,
                cell.r,
                cell.b_size,
                cell.scale_label,
                cell.paley_q,
                arm.as_str(),
                SEEDS_PER_CELL,
                ver_cnt,
                q_mean,
                median_f64(&q_vals),
                q_mean / (cell.b_size as f64),
                mean_f64(&q50_vals),
                mean_f64(&q75_vals),
                mean_f64(&q90_vals),
                stuck_tail_ratio,
                mean_f64(&sm_vals),
                mean_f64(&dep_vals),
                mean_f64(&nnz_vals),
                mean_f64(&dr_vals),
                dr_vals.iter().copied().max().unwrap_or(0),
                mean_f64(&mp_vals),
                mean_f64(&att_vals),
                mean_f64(&mk_vals),
                mean_f64(&col_vals),
                mean_f64(&cadd_vals),
                mean_f64(&cinv_vals),
                mean_f64(&wla_vals),
                mean_f64(&wadd_vals),
                mean_f64(&gla_vals),
                mean_f64(&gadd_vals),
                cw_mean,
                median_f64(&cw_vals),
                mean_f64(&cg_vals),
                mean_f64(&inst_vals),
                rho_mean_steps,
                rho_mean_ops,
                cw_mean / rho_mean_ops
            ));
        }
    }

    // Pooled comparison ratios relative to `random` across the 6 (p, B) cells (60 runs per arm).
    let arm_totals = |target_arm: StrideArm| -> (u64, u64, u64, u64, u64, usize) {
        let recs: Vec<&RunRecord> = all_records
            .iter()
            .filter(|r| r.arm == target_arm.as_str())
            .collect();
        let q: u64 = recs.iter().map(|r| r.queries_to_full_rank).sum();
        let dr: u64 = recs.iter().map(|r| r.displacement_rank).sum();
        let col: u64 = recs.iter().map(|r| r.collection_ops).sum();
        let wla: u64 = recs.iter().map(|r| r.wiedemann_la_ops).sum();
        let cw: u64 = recs.iter().map(|r| r.combined_wiedemann_ops).sum();
        let ok = recs
            .iter()
            .filter(|r| r.verified_wiedemann && r.verified_gauss && r.solvers_agree)
            .count();
        (q, dr, col, wla, cw, ok)
    };

    let (rand_q, rand_dr, rand_col, rand_wla, rand_cw, rand_ok) = arm_totals(StrideArm::Random);
    let mut pooled_entries = Vec::new();
    for &arm in &[
        StrideArm::Ap,
        StrideArm::Paley,
        StrideArm::Random,
        StrideArm::Hybrid,
        StrideArm::RandomAa,
    ] {
        let (q, dr, col, wla, cw, ok) = arm_totals(arm);
        pooled_entries.push(format!(
            "    \"{}\": {{\n      \"runs\": 60,\n      \"verified_both_solvers\": {},\n      \"queries_total\": {},\n      \"queries_ratio_vs_random\": {:.6},\n      \"displacement_rank_total\": {},\n      \"displacement_rank_ratio_vs_random\": {:.6},\n      \"collection_ops_total\": {},\n      \"collection_ops_ratio_vs_random\": {:.6},\n      \"wiedemann_la_ops_total\": {},\n      \"wiedemann_la_ops_ratio_vs_random\": {:.6},\n      \"combined_wiedemann_ops_total\": {},\n      \"combined_wiedemann_ops_ratio_vs_random\": {:.6}\n    }}",
            arm.as_str(),
            ok,
            q,
            (q as f64) / (rand_q as f64),
            dr,
            (dr as f64) / (rand_dr as f64),
            col,
            (col as f64) / (rand_col as f64),
            wla,
            (wla as f64) / (rand_wla as f64),
            cw,
            (cw as f64) / (rand_cw as f64)
        ));
    }

    // Check P1, P2, P3, and falsifier (>= 2.0x speedup over random across >= 2 primes).
    let four_arms = [
        StrideArm::Ap,
        StrideArm::Paley,
        StrideArm::Random,
        StrideArm::Hybrid,
    ];
    let curve_verified = all_records
        .iter()
        .filter(|r| four_arms.iter().any(|a| a.as_str() == r.arm))
        .filter(|r| r.verified_wiedemann && r.verified_gauss && r.solvers_agree)
        .count();
    let planted_recs: Vec<&RunRecord> = all_records
        .iter()
        .filter(|r| r.arm == StrideArm::PlantedCirculant.as_str())
        .collect();
    let planted_verified = planted_recs
        .iter()
        .filter(|r| r.verified_wiedemann && r.verified_gauss && r.solvers_agree)
        .count();
    let planted_max_disp = planted_recs
        .iter()
        .map(|r| r.displacement_rank)
        .max()
        .unwrap_or(999);

    let p1_pass = curve_verified == 240 && planted_verified == 60 && rand_ok == 60;
    let p2_pass = planted_max_disp <= 2;

    let mut p3_pass = true;
    for &arm in &[StrideArm::Ap, StrideArm::Paley, StrideArm::Hybrid] {
        let (q, dr, _, _, cw, _) = arm_totals(arm);
        let rq = (q as f64) / (rand_q as f64);
        let rdr = (dr as f64) / (rand_dr as f64);
        let rcw = (cw as f64) / (rand_cw as f64);
        if !(0.85..=1.15).contains(&rq)
            || !(0.85..=1.15).contains(&rdr)
            || !(0.85..=1.15).contains(&rcw)
        {
            p3_pass = false;
        }
    }

    let mut falsifier_fired = false;
    for &arm in &[StrideArm::Ap, StrideArm::Paley, StrideArm::Hybrid] {
        let mut primes_beaten_2x = 0usize;
        for &p_val in &[16411u64, 65537u64, 131071u64] {
            let arm_cw: u64 = all_records
                .iter()
                .filter(|r| r.p == p_val && r.arm == arm.as_str())
                .map(|r| r.combined_wiedemann_ops)
                .sum();
            let rnd_cw: u64 = all_records
                .iter()
                .filter(|r| r.p == p_val && r.arm == StrideArm::Random.as_str())
                .map(|r| r.combined_wiedemann_ops)
                .sum();
            if (arm_cw as f64) <= 0.50 * (rnd_cw as f64) {
                primes_beaten_2x += 1;
            }
        }
        if primes_beaten_2x >= 2 {
            falsifier_fired = true;
        }
    }

    let json = format!(
        "{{\n  \"schema\": \"l3-stride-calculus-results/v1\",\n  \"study_id\": \"{}\",\n  \"root_seed\": {},\n  \"p1_exact_dlp_recovery_240_of_240\": {},\n  \"p1_planted_recovery_60_of_60\": {},\n  \"p1_pass\": {},\n  \"p2_planted_circulant_max_displacement_rank\": {},\n  \"p2_pass\": {},\n  \"p3_within_15pct_pass\": {},\n  \"falsifier_2x_fired\": {},\n  \"pooled_vs_random\": {{\n{}\n  }},\n  \"cells\": [\n{}\n  ]\n}}\n",
        STUDY_ID,
        ROOT_SEED,
        curve_verified,
        planted_verified,
        p1_pass,
        planted_max_disp,
        p2_pass,
        p3_pass,
        falsifier_fired,
        pooled_entries.join(",\n"),
        cell_json_entries.join(",\n")
    );

    fs::write(out_path, json).expect("failed to write results-summary.json");
    println!(
        "L3-STRIDE-CALCULUS complete: curve_verified={}/240 planted_verified={}/60 planted_max_disp={} p1={} p2={} p3={} falsifier_fired={}",
        curve_verified, planted_verified, planted_max_disp, p1_pass, p2_pass, p3_pass, falsifier_fired
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--otto") {
        let mut arm_opt: Option<StrideArm> = None;
        let mut seed_opt: Option<u64> = None;
        let mut i = 1usize;
        while i < args.len() {
            match args[i].as_str() {
                "--otto" => i += 1,
                "--arm" => {
                    assert!(i + 1 < args.len(), "--arm requires a value");
                    arm_opt = StrideArm::from_name(&args[i + 1]);
                    assert!(arm_opt.is_some(), "unknown --arm {}", args[i + 1]);
                    i += 2;
                }
                "--seed" => {
                    assert!(i + 1 < args.len(), "--seed requires an integer");
                    seed_opt = Some(args[i + 1].parse().expect("invalid --seed integer"));
                    i += 2;
                }
                other => panic!("unexpected argument in --otto mode: {other}"),
            }
        }
        run_otto_mode(
            arm_opt.expect("missing --arm"),
            seed_opt.expect("missing --seed"),
        );
        return;
    }

    let mut out_path = String::from("results-summary.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" {
            assert!(i + 1 < args.len(), "--out requires a path");
            out_path.clone_from(&args[i + 1]);
            i += 2;
        } else {
            panic!("unexpected argument: {}", args[i]);
        }
    }
    run_full_experiment(&out_path);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_paley_qr_difference_sets_exact_multiplicity() {
        for &q in &[7u64, 11, 19, 59, 83, 103, 107, 163, 211] {
            let d_set = paley_qr_difference_set(q);
            let k = (q - 1) / 2;
            let lambda = (q - 3) / 4;
            assert_eq!(d_set.len() as u64, k);
            let mut mult = vec![0u64; q as usize];
            for &a in &d_set {
                for &b in &d_set {
                    let diff = (a + q - b) % q;
                    mult[diff as usize] += 1;
                }
            }
            assert_eq!(mult[0], k);
            for d in 1..q {
                assert_eq!(
                    mult[d as usize], lambda,
                    "Paley difference-set multiplicity failed at q={q}, d={d}"
                );
            }
        }
    }

    #[test]
    fn test_paley_walk_exact_telescoping_identity() {
        let cell = &CELLS[0];
        let curve = Curve {
            p: cell.p,
            a: cell.a,
            b: cell.b,
        };
        let g = Point::Affine(cell.gx, cell.gy);
        let mut fp = ModField::new(cell.p);
        let q_pt = curve.scalar_mul(1234, g, &mut fp);
        let win_g = Window4::new(curve, g, &mut fp);
        let win_q = Window4::new(curve, q_pt, &mut fp);
        let mut rng = SplitMix64::from_domain("test-paley", ROOT_SEED, cell.p, cell.b_size, 0);
        let mut walk = PaleyWalk::new(curve, cell.r, cell.paley_q, &win_g, &win_q, &mut rng, &mut fp);

        for _ in 0..200 {
            let (pt, a, b) = walk.next_target(&mut fp);
            let expected = eval_comb_window4(curve, a, b, &win_g, &win_q, &mut fp);
            assert_eq!(pt, expected, "PaleyWalk point diverged from [a]G + [b]Q");
        }
    }

    #[test]
    fn test_batch_mitm_matches_exhaustive_triple_table() {
        let cell = &CELLS[0]; // p = 16411, B = 26
        let curve = Curve {
            p: cell.p,
            a: cell.a,
            b: cell.b,
        };
        let fb = build_factor_base(cell);
        let mitm = MitmTable::build(curve, fb.clone());
        let mut fp = ModField::new(cell.p);

        // Exhaustively compute every unordered 3-sum P_{i1} + P_{i2} + P_{i3}
        let mut is_smooth = vec![false; (cell.p as usize) * 2];
        let encode = |pt: Point| -> Option<usize> {
            match pt {
                Point::Infinity => None,
                Point::Affine(x, y) => {
                    let sign = usize::from(y > (cell.p - 1) / 2);
                    Some((x as usize) * 2 + sign)
                }
            }
        };
        for i1 in 0..fb.len() {
            let p1 = Point::Affine(fb[i1].0, fb[i1].1);
            for i2 in i1..fb.len() {
                let p2 = Point::Affine(fb[i2].0, fb[i2].1);
                let s12 = curve.add(p1, p2, &mut fp);
                for &(x3, y3) in fb.iter().skip(i2) {
                    let p3 = Point::Affine(x3, y3);
                    let s123 = curve.add(s12, p3, &mut fp);
                    if let Some(code) = encode(s123) {
                        is_smooth[code] = true;
                    }
                }
            }
        }

        // Probe 300 curve multiples [t]G and verify exact zero-false-negative / zero-false-positive agreement
        let g = Point::Affine(cell.gx, cell.gy);
        let mut cur = Point::Infinity;
        for _t in 1..=300 {
            cur = curve.add(cur, g, &mut fp);
            let got = mitm.decompose_m3(cur, &mut fp);
            let expected = encode(cur).is_some_and(|c| is_smooth[c]);
            assert_eq!(got.is_some(), expected);
            if let Some(tr) = got {
                let s12 = curve.add(
                    Point::Affine(fb[tr[0]].0, fb[tr[0]].1),
                    Point::Affine(fb[tr[1]].0, fb[tr[1]].1),
                    &mut fp,
                );
                let s123 = curve.add(s12, Point::Affine(fb[tr[2]].0, fb[tr[2]].1), &mut fp);
                assert_eq!(s123, cur);
            }
        }
    }

    #[test]
    fn test_displacement_rank_circulant_toeplitz_and_random() {
        let r = 16603u64;
        let b_dim = 26usize;
        // 1. Cyclic circulant => exact displacement rank 0
        let circ = build_full_rank_circulant(b_dim, r);
        assert_eq!(cyclic_displacement_rank(&circ, b_dim, r), 0);

        // 2. Non-cyclic banded Toeplitz T_{i, i} = 1, T_{i, i+1} = 2, T_{i, i+3} = 5 (no wraparound) => rank <= 2
        let mut toep: Vec<SparseRow> = Vec::with_capacity(b_dim);
        for i in 0..b_dim {
            let mut row = vec![(i, 1u64)];
            if i + 1 < b_dim {
                row.push((i + 1, 2u64));
            }
            if i + 3 < b_dim {
                row.push((i + 3, 5u64));
            }
            toep.push(row);
        }
        let toep_dr = cyclic_displacement_rank(&toep, b_dim, r);
        assert!(toep_dr <= 2, "Toeplitz cyclic displacement rank was {toep_dr} > 2");
    }

    #[test]
    fn test_end_to_end_wiedemann_and_markowitz_across_all_arms() {
        let cell = &CELLS[0];
        for arm in [
            StrideArm::Ap,
            StrideArm::Paley,
            StrideArm::Random,
            StrideArm::Hybrid,
            StrideArm::PlantedCirculant,
        ] {
            let rec = run_single_instance(cell, arm, 0);
            assert!(rec.verified_wiedemann);
            assert!(rec.verified_gauss);
            assert!(rec.solvers_agree);
            if arm == StrideArm::PlantedCirculant {
                assert_eq!(rec.displacement_rank, 0);
            }
        }
    }
}
