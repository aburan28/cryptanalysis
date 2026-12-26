//! Fixed-six implicit-hash micro-screen. No tensor contractor or ECDLP solver.
//! Curve selection is separated from relation trials so FactorDB can certify
//! each candidate order before the selected curve is used.

use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug)]
pub struct CurveCandidate {
    pub index: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
}

/// Enumerate nonsingular curves and exact orders; makes no primality decision.
pub fn curve_candidates(p: u64, seed: u64, count: usize) -> Vec<CurveCandidate> {
    assert!(p > 3 && p % 4 == 3);
    let mut residues = vec![false; p as usize];
    for y in 0..p {
        residues[((y as u128 * y as u128) % p as u128) as usize] = true;
    }
    let mut rng = SplitMix64(seed);
    let mut out = Vec::new();
    let mut index = 0;
    while out.len() < count {
        let a = rng.next_u64() % p;
        let b = rng.next_u64() % p;
        let d = (4 * (a as u128).pow(3) + 27 * (b as u128).pow(2)) % p as u128;
        if d != 0 {
            let mut order = 1;
            for x in 0..p {
                let z = ((x as u128).pow(3) + a as u128 * x as u128 + b as u128) % p as u128;
                order += if z == 0 {
                    1
                } else if residues[z as usize] {
                    2
                } else {
                    0
                };
            }
            out.push(CurveCandidate {
                index,
                p,
                a,
                b,
                order,
            });
        }
        index += 1;
        assert!(index < 1024, "too many singular candidates");
    }
    out
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    const O: Point = Point {
        x: 0,
        y: 0,
        inf: true,
    };
    fn code(self) -> u64 {
        assert!(!self.inf);
        2 * self.x + self.y % 2
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Cost {
    pub add: u64,
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
    pub legendre: u64,
    pub root: u64,
    pub vertical: u64,
    pub doubling: u64,
    pub hash_mul: u64,
    pub hash_div: u64,
    pub hash_trial: u64,
    pub hash_reject: u64,
    pub probes: u64,
}

impl Cost {
    pub fn fp(self) -> u64 {
        self.add + self.mul + self.sqr
    }
}

#[derive(Clone, Copy)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
}

pub struct Field {
    pub c: Curve,
    pub cost: Cost,
}

impl Field {
    fn new(c: Curve) -> Self {
        Self {
            c,
            cost: Cost::default(),
        }
    }
    fn add(&mut self, x: u64, y: u64) -> u64 {
        self.cost.add += 1;
        (x + y) % self.c.p
    }
    fn sub(&mut self, x: u64, y: u64) -> u64 {
        self.cost.add += 1;
        (x + self.c.p - y) % self.c.p
    }
    fn mul(&mut self, x: u64, y: u64) -> u64 {
        self.cost.mul += 1;
        ((x as u128 * y as u128) % self.c.p as u128) as u64
    }
    fn sqr(&mut self, x: u64) -> u64 {
        self.cost.sqr += 1;
        ((x as u128 * x as u128) % self.c.p as u128) as u64
    }
    fn pow(&mut self, mut x: u64, mut e: u64) -> u64 {
        let mut z = 1;
        while e != 0 {
            if e & 1 != 0 {
                z = self.mul(z, x);
            }
            e >>= 1;
            if e != 0 {
                x = self.sqr(x);
            }
        }
        z
    }
    fn inv(&mut self, x: u64) -> u64 {
        assert_ne!(x, 0);
        self.cost.inv += 1;
        self.pow(x, self.c.p - 2)
    }
    fn rhs(&mut self, x: u64) -> u64 {
        let x2 = self.sqr(x);
        let x3 = self.mul(x2, x);
        let ax = self.mul(self.c.a, x);
        let t = self.add(x3, ax);
        self.add(t, self.c.b)
    }
    fn lift_parity(&mut self, x: u64, parity: Option<u64>) -> Option<Point> {
        self.cost.root += 1;
        let z = self.rhs(x);
        let mut y = if z == 0 {
            0
        } else {
            self.cost.legendre += 1;
            if self.pow(z, (self.c.p - 1) / 2) != 1 {
                return None;
            }
            let root = self.pow(z, (self.c.p + 1) / 4);
            assert_eq!(self.sqr(root), z);
            root
        };
        match parity {
            Some(bit) if y % 2 != bit => y = self.sub(0, y),
            None if y > self.c.p - y && y != 0 => y = self.sub(0, y),
            _ => {}
        }
        if parity.is_some_and(|bit| y % 2 != bit) {
            return None;
        }
        Some(Point { x, y, inf: false })
    }
    fn neg(&mut self, p: Point) -> Point {
        if p.inf {
            p
        } else {
            Point {
                y: self.sub(0, p.y),
                ..p
            }
        }
    }
    fn point_add(&mut self, p: Point, q: Point) -> Point {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x && self.add(p.y, q.y) == 0 {
            self.cost.vertical += 1;
            return Point::O;
        }
        let (num, den) = if p == q {
            self.cost.doubling += 1;
            let x2 = self.sqr(p.x);
            let two = self.add(x2, x2);
            let three = self.add(two, x2);
            (self.add(three, self.c.a), self.add(p.y, p.y))
        } else {
            (self.sub(q.y, p.y), self.sub(q.x, p.x))
        };
        let den_inv = self.inv(den);
        let m = self.mul(num, den_inv);
        let m2 = self.sqr(m);
        let t = self.sub(m2, p.x);
        let x = self.sub(t, q.x);
        let dx = self.sub(p.x, x);
        let mdx = self.mul(m, dx);
        let y = self.sub(mdx, p.y);
        Point { x, y, inf: false }
    }
    fn scalar(&mut self, p: Point, mut k: u64) -> Point {
        let mut z = Point::O;
        let mut base = p;
        while k != 0 {
            if k & 1 != 0 {
                z = self.point_add(z, base);
            }
            k >>= 1;
            if k != 0 {
                base = self.point_add(base, base);
            }
        }
        z
    }
}

fn inverse_word(x: u64, modulus: u64, cost: &mut Cost) -> u64 {
    let (mut a, mut b) = (modulus as i128, x as i128);
    let (mut u, mut v) = (0i128, 1i128);
    while b != 0 {
        cost.hash_div += 1;
        let q = a / b;
        (a, b) = (b, a - q * b);
        (u, v) = (v, u - q * v);
    }
    assert_eq!(a, 1);
    u.rem_euclid(modulus as i128) as u64
}

#[derive(Clone)]
pub struct RepSeed {
    pub source: u64,
    pub hash: [(u64, u64); 6],
}

pub struct Seeds {
    pub target: u64,
    pub generator: u64,
    pub reps: Vec<RepSeed>,
}

pub fn parse_manifest(manifest: &str, p: u64, h: u64) -> Seeds {
    assert!(manifest.starts_with("schema m6-hashed-btn-seeds-v2\n"));
    let mut field = None;
    let mut reps = Vec::new();
    for line in manifest.lines() {
        let words: Vec<_> = line.split_whitespace().collect();
        if words.len() == 6 && words[0] == "field" && words[1] == p.to_string() {
            assert_eq!(words[2].parse::<u64>().unwrap(), h);
            field = Some((
                words[4].parse::<u64>().unwrap(),
                words[5].parse::<u64>().unwrap(),
            ));
        }
        if words.len() == 16 && words[0] == "rep" && words[1] == p.to_string() {
            assert_eq!(words[2].parse::<usize>().unwrap(), reps.len());
            let mut hash = [(0, 0); 6];
            for i in 0..6 {
                hash[i] = (
                    words[4 + 2 * i].parse().unwrap(),
                    words[5 + 2 * i].parse().unwrap(),
                );
            }
            reps.push(RepSeed {
                source: words[3].parse().unwrap(),
                hash,
            });
        }
    }
    let (target, generator) = field.expect("field manifest line");
    assert_eq!(reps.len(), 8);
    Seeds {
        target,
        generator,
        reps,
    }
}

fn base(c: Curve, h: u64, tau: u64, seed: (u64, u64)) -> (Vec<Point>, Cost) {
    let mut f = Field::new(c);
    let (alpha, beta) = seed;
    assert!(alpha > 0 && alpha < h && beta < h);
    let inv = inverse_word(alpha, h, &mut f.cost);
    let mut points = Vec::new();
    for t in 0..tau {
        f.cost.hash_trial += 1;
        f.cost.hash_mul += 1;
        let z = ((inv as u128 * ((t + h - beta) % h) as u128) % h as u128) as u64;
        if z >= 2 * c.p {
            f.cost.hash_reject += 1;
            continue;
        }
        if let Some(p) = f.lift_parity(z / 2, Some(z % 2)) {
            points.push(p);
        } else {
            f.cost.hash_reject += 1;
        }
    }
    points.sort_by_key(|p| p.code());
    assert!(points.windows(2).all(|p| p[0] != p[1]));
    (points, f.cost)
}

fn sample_lift(c: Curve, seed: u64, excluded: &HashSet<u64>) -> (Point, Cost, u64) {
    let mut rng = SplitMix64(seed);
    let mut f = Field::new(c);
    for trial in 1..=8 * c.p {
        let x = rng.next_u64() % c.p;
        if let Some(p) = f.lift_parity(x, None) {
            if !excluded.contains(&p.code()) {
                return (p, f.cost, trial);
            }
        }
    }
    panic!("lift stream exhausted")
}

fn triples(f: &mut Field, a: &[Point], b: &[Point], c: &[Point]) -> Vec<(Point, [usize; 3])> {
    let mut out = Vec::new();
    for (i, p) in a.iter().enumerate() {
        for (j, q) in b.iter().enumerate() {
            let pair = f.point_add(*p, *q);
            for (k, z) in c.iter().enumerate() {
                out.push((f.point_add(pair, *z), [i, j, k]));
            }
        }
    }
    out
}

/// Candidate path: enumerate all eight public hashed-base replicates and
/// query eight source shifts each. Exact support and rho belong to audit mode.
pub fn screen(c: Curve, h: u64, manifest: &str) -> Vec<String> {
    assert!(c.p % 4 == 3 && c.r != c.p && c.r != c.p + 1 && h >= 2 * c.p && h < 4 * c.p);
    let seeds = parse_manifest(manifest, c.p, h);
    let mut n = 1u64;
    while (n as u128).pow(6) < c.r as u128 {
        n += 1;
    }
    let tau = (h * n).div_ceil(c.r);
    let mut rows = Vec::new();
    let mut all_bases = Vec::new();
    let mut excluded = HashSet::new();
    for (rep, params) in seeds.reps.iter().enumerate() {
        let mut bases = Vec::new();
        for (slot, hash) in params.hash.iter().enumerate() {
            let (points, cost) = base(c, h, tau, *hash);
            for p in &points {
                excluded.insert(p.code());
            }
            rows.push(format!(
                "base\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                rep,
                slot,
                points.len(),
                cost.fp(),
                cost.add,
                cost.mul,
                cost.sqr,
                cost.inv,
                cost.legendre,
                cost.root,
                cost.hash_trial,
                cost.hash_reject,
                cost.hash_mul,
                cost.hash_div
            ));
            bases.push(points);
        }
        all_bases.push(bases);
    }
    let (g, g_cost, g_trials) = sample_lift(c, seeds.generator, &HashSet::new());
    let (q, q_cost, q_trials) = sample_lift(c, seeds.target, &excluded);
    rows.insert(
        0,
        format!(
            "field\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.p,
            c.a,
            c.b,
            c.r,
            h,
            n,
            tau,
            g.x,
            g.y,
            q.x,
            q.y,
            g_cost.fp(),
            q_cost.fp(),
            g_trials,
            q_trials
        ),
    );
    for (rep, bases) in all_bases.iter().enumerate() {
        let mut setup = Field::new(c);
        let left = triples(&mut setup, &bases[0], &bases[1], &bases[2]);
        let right = triples(&mut setup, &bases[3], &bases[4], &bases[5]);
        let mut table: HashMap<Point, Vec<[usize; 3]>> = HashMap::new();
        for (sum, labels) in &right {
            table.entry(*sum).or_default().push(*labels);
        }
        let payload = left.capacity() * std::mem::size_of::<(Point, [usize; 3])>()
            + right.capacity() * std::mem::size_of::<(Point, [usize; 3])>()
            + table.capacity()
                * (std::mem::size_of::<Point>() + std::mem::size_of::<Vec<[usize; 3]>>() + 16)
            + table
                .values()
                .map(|v| v.capacity() * std::mem::size_of::<[usize; 3]>())
                .sum::<usize>();
        rows.push(format!(
            "table\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            rep,
            left.len(),
            right.len(),
            table.len(),
            setup.cost.fp(),
            setup.cost.add,
            setup.cost.mul,
            setup.cost.sqr,
            setup.cost.inv,
            setup.cost.vertical,
            setup.cost.doubling,
            payload
        ));
        let mut rng = SplitMix64(seeds.reps[rep].source);
        let mut used = HashSet::new();
        let mut accepted = 0;
        let mut draws = 0;
        while accepted < 8 {
            assert!(draws < 8 * c.r, "source stream exhausted");
            draws += 1;
            let u = rng.next_u64() % c.r;
            if u == 0 || !used.insert(u) {
                continue;
            }
            let mut f = Field::new(c);
            let ug = f.scalar(g, u);
            let target = f.point_add(q, ug);
            if target.inf {
                continue;
            }
            let mut matches = 0u64;
            let mut witness = "-".to_string();
            for (l, labels) in &left {
                let neg = f.neg(*l);
                let need = f.point_add(target, neg);
                f.cost.probes += 1;
                if let Some(rs) = table.get(&need) {
                    for rlabels in rs {
                        let indices = [
                            labels[0], labels[1], labels[2], rlabels[0], rlabels[1], rlabels[2],
                        ];
                        let mut check = Point::O;
                        for i in 0..6 {
                            check = f.point_add(check, bases[i][indices[i]]);
                        }
                        assert_eq!(check, target);
                        if matches == 0 {
                            witness = indices
                                .iter()
                                .map(usize::to_string)
                                .collect::<Vec<_>>()
                                .join(",");
                        }
                        matches += 1;
                    }
                }
            }
            rows.push(format!(
                "query\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                rep,
                accepted,
                u,
                target.x,
                target.y,
                u64::from(matches > 0),
                matches,
                f.cost.fp(),
                f.cost.add,
                f.cost.mul,
                f.cost.sqr,
                f.cost.inv,
                f.cost.probes,
                f.cost.vertical,
                f.cost.doubling,
                witness
            ));
            accepted += 1;
        }
        rows.push(format!("draws\t{}\t{}", rep, draws));
    }
    rows
}

fn rem(x: i128, p: u64) -> u64 {
    x.rem_euclid(p as i128) as u64
}

fn ref_inv(x: u64, p: u64) -> u64 {
    let (mut a, mut b) = (p as i128, x as i128);
    let (mut u, mut v) = (0i128, 1i128);
    while b != 0 {
        let q = a / b;
        (a, b) = (b, a - q * b);
        (u, v) = (v, u - q * v);
    }
    assert_eq!(a, 1);
    rem(u, p)
}

fn ref_add(c: Curve, p: Point, q: Point) -> Point {
    if p.inf {
        return q;
    }
    if q.inf {
        return p;
    }
    if p.x == q.x && (p.y + q.y).is_multiple_of(c.p) {
        return Point::O;
    }
    let (num, den) = if p == q {
        (
            rem(3 * (p.x as i128).pow(2) + c.a as i128, c.p),
            rem(2 * p.y as i128, c.p),
        )
    } else {
        (
            rem(q.y as i128 - p.y as i128, c.p),
            rem(q.x as i128 - p.x as i128, c.p),
        )
    };
    let m = rem(num as i128 * ref_inv(den, c.p) as i128, c.p);
    let x = rem((m as i128).pow(2) - p.x as i128 - q.x as i128, c.p);
    let y = rem(m as i128 * (p.x as i128 - x as i128) - p.y as i128, c.p);
    Point { x, y, inf: false }
}

fn ref_scalar(c: Curve, p: Point, mut k: u64) -> Point {
    let mut z = Point::O;
    let mut base = p;
    while k != 0 {
        if k & 1 != 0 {
            z = ref_add(c, z, base);
        }
        k >>= 1;
        if k != 0 {
            base = ref_add(c, base, base);
        }
    }
    z
}

fn ref_bases(c: Curve, h: u64, tau: u64, seeds: &Seeds) -> Vec<Vec<Vec<Point>>> {
    let mut roots = vec![None; c.p as usize];
    for y in 0..c.p {
        let z = ((y as u128 * y as u128) % c.p as u128) as usize;
        let canonical = y.min(if y == 0 { 0 } else { c.p - y });
        roots[z] = Some(canonical);
    }
    let mut points = Vec::new();
    for x in 0..c.p {
        let z =
            (((x as u128).pow(3) + c.a as u128 * x as u128 + c.b as u128) % c.p as u128) as usize;
        if let Some(y) = roots[z] {
            points.push(Point { x, y, inf: false });
            if y != 0 {
                points.push(Point {
                    x,
                    y: c.p - y,
                    inf: false,
                });
            }
        }
    }
    assert_eq!(points.len() as u64 + 1, c.r);
    let mut result = Vec::new();
    for rep in &seeds.reps {
        let mut lists = Vec::new();
        for &(alpha, beta) in &rep.hash {
            let mut list: Vec<_> = points
                .iter()
                .copied()
                .filter(|p| {
                    ((alpha as u128 * p.code() as u128 + beta as u128) % h as u128) < tau as u128
                })
                .collect();
            list.sort_by_key(|p| p.code());
            lists.push(list);
        }
        result.push(lists);
    }
    result
}

fn ref_triples(c: Curve, a: &[Point], b: &[Point], d: &[Point]) -> Vec<Point> {
    let mut out = Vec::new();
    for p in a {
        for q in b {
            let pair = ref_add(c, *p, *q);
            for z in d {
                out.push(ref_add(c, pair, *z));
            }
        }
    }
    out
}

#[derive(Clone, Copy, Debug)]
struct Walk {
    p: Point,
    a: u64,
    b: u64,
}

fn rho_step(c: Curve, jumps: &[(Point, u64, u64)], mut w: Walk, f: &mut Field) -> Walk {
    let index = if w.p.inf {
        0
    } else {
        ((w.p.x ^ (w.p.x >> 7) ^ (w.p.y << 1)) & 15) as usize
    };
    let (jump, a, b) = jumps[index];
    w.p = f.point_add(w.p, jump);
    w.a = (w.a + a) % c.r;
    w.b = (w.b + b) % c.r;
    w
}

fn rho(c: Curve, g: Point, q: Point) -> (u64, Cost, u64, u64) {
    let mut f = Field::new(c);
    let mut steps = 0;
    let limit = 40 * (c.r as f64).sqrt().ceil() as u64 + 1000;
    let mut jump_rng = SplitMix64(0xd1b54a32d192ed03 ^ c.p ^ c.r);
    let mut jumps = Vec::new();
    for _ in 0..16 {
        let a = 1 + jump_rng.next_u64() % (c.r - 1);
        let b = 1 + jump_rng.next_u64() % (c.r - 1);
        let ag = f.scalar(g, a);
        let bq = f.scalar(q, b);
        jumps.push((f.point_add(ag, bq), a, b));
    }
    let mut start_rng = SplitMix64(0x94d049bb133111eb ^ c.p ^ c.r);
    for attempt in 0..64u64 {
        let a = 1 + start_rng.next_u64() % (c.r - 1);
        let b = 1 + start_rng.next_u64() % (c.r - 1);
        let ag = f.scalar(g, a);
        let bq = f.scalar(q, b);
        let start = Walk {
            p: f.point_add(ag, bq),
            a,
            b,
        };
        let mut slow = start;
        let mut fast = start;
        for _ in 0..limit {
            slow = rho_step(c, &jumps, slow, &mut f);
            fast = rho_step(c, &jumps, fast, &mut f);
            fast = rho_step(c, &jumps, fast, &mut f);
            steps += 3;
            if slow.p.x == fast.p.x && (slow.p.inf == fast.p.inf) {
                let opposite = slow.p != fast.p;
                if opposite {
                    assert_eq!(f.add(slow.p.y, fast.p.y), 0);
                }
                let fast_a = if opposite && fast.a != 0 {
                    c.r - fast.a
                } else {
                    fast.a
                };
                let fast_b = if opposite && fast.b != 0 {
                    c.r - fast.b
                } else {
                    fast.b
                };
                let den = rem(slow.b as i128 - fast_b as i128, c.r);
                if den != 0 {
                    let num = rem(fast_a as i128 - slow.a as i128, c.r);
                    let d = rem(num as i128 * ref_inv(den, c.r) as i128, c.r);
                    if ref_scalar(c, g, d) == q {
                        return (d, f.cost, steps, attempt + 1);
                    }
                }
                break;
            }
        }
    }
    panic!("rho did not recover log in frozen restart budget")
}

/// Independent post-freeze support scan and same-target negation-aware rho.
/// Exact support uses a y-square table and Euclidean group law, not candidate
/// inverse hashing or candidate field arithmetic.
pub fn audit(c: Curve, h: u64, manifest: &str, candidate: &str) -> Vec<String> {
    let seeds = parse_manifest(manifest, c.p, h);
    let mut n = 1u64;
    while (n as u128).pow(6) < c.r as u128 {
        n += 1;
    }
    let tau = (h * n).div_ceil(c.r);
    let bases = ref_bases(c, h, tau, &seeds);
    let mut rows = Vec::new();
    let mut g = None;
    let mut q = None;
    let mut sizes = HashMap::new();
    let mut queries = Vec::new();
    for line in candidate.lines() {
        let w: Vec<_> = line.split('\t').collect();
        match w[0] {
            "field" => {
                assert_eq!(
                    (
                        w[1].parse::<u64>().unwrap(),
                        w[4].parse::<u64>().unwrap(),
                        w[5].parse::<u64>().unwrap()
                    ),
                    (c.p, c.r, h)
                );
                g = Some(Point {
                    x: w[8].parse().unwrap(),
                    y: w[9].parse().unwrap(),
                    inf: false,
                });
                q = Some(Point {
                    x: w[10].parse().unwrap(),
                    y: w[11].parse().unwrap(),
                    inf: false,
                });
            }
            "base" => {
                sizes.insert(
                    (
                        w[1].parse::<usize>().unwrap(),
                        w[2].parse::<usize>().unwrap(),
                    ),
                    w[3].parse::<usize>().unwrap(),
                );
            }
            "query" => {
                queries.push(w.iter().map(|s| s.to_string()).collect::<Vec<_>>());
            }
            _ => {}
        }
    }
    let g = g.expect("candidate generator");
    let q = q.expect("candidate target");
    assert_eq!(ref_scalar(c, g, c.r), Point::O);
    assert_eq!(ref_scalar(c, q, c.r), Point::O);
    assert!(!bases.iter().flatten().flatten().any(|p| *p == q));
    for (rep, lists) in bases.iter().enumerate() {
        for (slot, list) in lists.iter().enumerate() {
            assert_eq!(sizes[&(rep, slot)], list.len(), "base enumeration mismatch");
        }
        let left = ref_triples(c, &lists[0], &lists[1], &lists[2]);
        let right = ref_triples(c, &lists[3], &lists[4], &lists[5]);
        let mut support = HashSet::new();
        for l in &left {
            for r in &right {
                support.insert(ref_add(c, *l, *r));
            }
        }
        let mut observed = 0;
        for w in queries
            .iter()
            .filter(|w| w[1].parse::<usize>().unwrap() == rep)
        {
            let u = w[3].parse::<u64>().unwrap();
            let target = Point {
                x: w[4].parse().unwrap(),
                y: w[5].parse().unwrap(),
                inf: false,
            };
            let hit = w[6].parse::<u64>().unwrap() != 0;
            assert_eq!(ref_add(c, q, ref_scalar(c, g, u)), target);
            assert_eq!(
                support.contains(&target),
                hit,
                "candidate hit/miss mismatch"
            );
            if hit {
                observed += 1;
                let labels: Vec<usize> = w[16].split(',').map(|s| s.parse().unwrap()).collect();
                assert_eq!(labels.len(), 6);
                let mut sum = Point::O;
                for slot in 0..6 {
                    sum = ref_add(c, sum, lists[slot][labels[slot]]);
                }
                assert_eq!(sum, target, "witness mismatch");
            }
        }
        let eligible_support = support.iter().filter(|p| !p.inf && **p != q).count();
        assert_eq!(
            queries
                .iter()
                .filter(|w| w[1].parse::<usize>().unwrap() == rep)
                .count(),
            8
        );
        rows.push(format!(
            "support\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            rep,
            eligible_support,
            c.r - 2,
            observed,
            left.len(),
            right.len(),
            support.len()
        ));
    }
    let (d, cost, steps, restarts) = rho(c, g, q);
    rows.push(format!(
        "rho\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        d,
        cost.fp(),
        cost.add,
        cost.mul,
        cost.sqr,
        cost.inv,
        cost.vertical,
        cost.doubling,
        steps,
        restarts
    ));
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitmix_vector_and_curve_count() {
        assert_eq!(SplitMix64(0).next_u64(), 0xe220a8397b1dcdaf);
        let c = curve_candidates(7, 1, 12);
        assert_eq!(c.len(), 12);
        assert!(c.iter().all(|v| v.order >= 1));
    }

    #[test]
    fn inverse_hash_matches_full_point_predicate() {
        let c = Curve {
            p: 2027,
            a: 1086,
            b: 64,
            r: 2069,
        };
        let h = 4057;
        let tau = 8;
        let seed = (2910, 1781);
        let (points, _) = base(c, h, tau, seed);
        let mut expected = HashSet::new();
        let mut f = Field::new(c);
        for x in 0..c.p {
            for parity in 0..2 {
                if let Some(p) = f.lift_parity(x, Some(parity)) {
                    if (seed.0 * p.code() + seed.1) % h < tau {
                        expected.insert(p);
                    }
                }
            }
        }
        assert_eq!(points.into_iter().collect::<HashSet<_>>(), expected);
    }

    #[test]
    fn rho_walk_preserves_linear_coordinates() {
        let c = Curve {
            p: 2027,
            a: 1086,
            b: 64,
            r: 2069,
        };
        let g = Point {
            x: 458,
            y: 183,
            inf: false,
        };
        let q = Point {
            x: 2009,
            y: 440,
            inf: false,
        };
        let mut f = Field::new(c);
        let mut rng = SplitMix64(0xd1b54a32d192ed03 ^ c.p ^ c.r);
        let mut jumps = Vec::new();
        for _ in 0..16 {
            let a = 1 + rng.next_u64() % (c.r - 1);
            let b = 1 + rng.next_u64() % (c.r - 1);
            let ag = f.scalar(g, a);
            let bq = f.scalar(q, b);
            jumps.push((f.point_add(ag, bq), a, b));
        }
        let mut w = Walk { p: g, a: 1, b: 0 };
        for _ in 0..1000 {
            assert_eq!(
                ref_add(c, ref_scalar(c, g, w.a), ref_scalar(c, q, w.b)),
                w.p
            );
            w = rho_step(c, &jumps, w, &mut f);
        }
        let (d, _, steps, _) = rho(c, g, q);
        assert!(steps > 0);
        assert_eq!(ref_scalar(c, g, d), q);
    }

    #[test]
    fn exceptional_full_point_branches() {
        let c = Curve {
            p: 7,
            a: 0,
            b: 1,
            r: 12,
        };
        let p = Point {
            x: 0,
            y: 1,
            inf: false,
        };
        let minus = Point {
            x: 0,
            y: 6,
            inf: false,
        };
        let torsion = Point {
            x: 3,
            y: 0,
            inf: false,
        };
        let mut f = Field::new(c);
        assert_eq!(f.point_add(p, minus), Point::O);
        assert_eq!(f.point_add(torsion, torsion), Point::O);
        assert_eq!(f.point_add(Point::O, p), p);
        assert_eq!(f.point_add(p, Point::O), p);
        assert_eq!(f.point_add(p, p), ref_add(c, p, p));
        let triple = triples(&mut f, &[p], &[p], &[p]);
        assert_eq!(triple[0].0, ref_add(c, ref_add(c, p, p), p));
        assert!(f.cost.vertical >= 2 && f.cost.doubling >= 1);
        let prime = Curve {
            p: 2027,
            a: 1086,
            b: 64,
            r: 2069,
        };
        let g = Point {
            x: 458,
            y: 183,
            inf: false,
        };
        let q = Point {
            x: 2009,
            y: 440,
            inf: false,
        };
        assert_eq!(ref_scalar(prime, g, 1087), q);
        assert_ne!(ref_scalar(prime, g, prime.r - 1087), q);
    }
}
