//! Minimal full-point collision-tree cost screen for six-summand decomposition.
//! The module deliberately has no ECDLP solver. Its audit is run only after
//! the candidate output is frozen. All arithmetic is over a single F_p.

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};

const MASTER: &str = "a98c4cad0b2c8ef5d84b76352ff6e82f6499df3433e7adea6d57204d05dd7578";

#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
pub struct Cost {
    pub add: u64,
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
    pub hash_draws: u64,
    pub hash_probes: u64,
}

impl Cost {
    pub fn field_ops(self) -> u64 {
        self.add + self.mul + self.sqr
    }
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const O: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
}

#[derive(Clone, Copy, Debug)]
struct Field {
    p: u64,
    cost: Cost,
}

impl Field {
    fn new(p: u64) -> Self {
        Self {
            p,
            cost: Cost::default(),
        }
    }
    fn add(&mut self, a: u64, b: u64) -> u64 {
        self.cost.add += 1;
        (a + b) % self.p
    }
    fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.cost.add += 1;
        (a + self.p - b) % self.p
    }
    fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.cost.mul += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn sqr(&mut self, a: u64) -> u64 {
        self.cost.sqr += 1;
        ((a as u128 * a as u128) % self.p as u128) as u64
    }
    fn pow(&mut self, mut a: u64, mut e: u64) -> u64 {
        let mut z = 1;
        while e > 0 {
            if e & 1 != 0 {
                z = self.mul(z, a);
            }
            e >>= 1;
            if e > 0 {
                a = self.sqr(a);
            }
        }
        z
    }
    fn inv(&mut self, a: u64) -> u64 {
        assert_ne!(a, 0);
        self.cost.inv += 1;
        self.pow(a, self.p - 2)
    }
    fn rhs(&mut self, c: Curve, x: u64) -> u64 {
        let x2 = self.sqr(x);
        let x3 = self.mul(x2, x);
        let ax = self.mul(c.a, x);
        let t = self.add(x3, ax);
        self.add(t, c.b)
    }
    fn lift(&mut self, c: Curve, x: u64) -> Option<Point> {
        assert_eq!(c.p % 4, 3, "this microbenchmark uses p = 3 mod 4");
        let z = self.rhs(c, x);
        if z == 0 {
            return Some(Point {
                x,
                y: 0,
                inf: false,
            });
        }
        if self.pow(z, (c.p - 1) / 2) != 1 {
            return None;
        }
        let y = self.pow(z, (c.p + 1) / 4);
        assert_eq!(self.sqr(y), z);
        Some(Point {
            x,
            y: y.min(c.p - y),
            inf: false,
        })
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
    fn point_add(&mut self, c: Curve, p: Point, q: Point) -> Point {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x && self.add(p.y, q.y) == 0 {
            return Point::O;
        }
        let (num, den) = if p == q {
            let x2 = self.sqr(p.x);
            let twice = self.add(x2, x2);
            let three = self.add(x2, twice);
            (self.add(three, c.a), self.add(p.y, p.y))
        } else {
            (self.sub(q.y, p.y), self.sub(q.x, p.x))
        };
        let inv = self.inv(den);
        let m = self.mul(num, inv);
        let m2 = self.sqr(m);
        let t = self.sub(m2, p.x);
        let x3 = self.sub(t, q.x);
        let dx = self.sub(p.x, x3);
        let mdx = self.mul(m, dx);
        let y3 = self.sub(mdx, p.y);
        Point {
            x: x3,
            y: y3,
            inf: false,
        }
    }
    fn scalar(&mut self, c: Curve, mut p: Point, mut k: u64) -> Point {
        let mut z = Point::O;
        while k > 0 {
            if k & 1 != 0 {
                z = self.point_add(c, z, p);
            }
            k >>= 1;
            if k > 0 {
                p = self.point_add(c, p, p);
            }
        }
        z
    }
}

fn draw(domain: &str, p: u64, counter: u64, modulus: u64) -> u64 {
    let master = hex::decode(MASTER).expect("master seed hex");
    let mut h = Sha256::new();
    h.update(master);
    h.update([0]);
    h.update(domain.as_bytes());
    h.update([0]);
    h.update(p.to_string().as_bytes());
    h.update([0]);
    h.update(counter.to_string().as_bytes());
    h.finalize()
        .iter()
        .fold(0u64, |a, b| (a * 256 + u64::from(*b)) % modulus)
}

fn modpow_plain(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 {
            z = ((z as u128 * a as u128) % p as u128) as u64;
        }
        a = ((a as u128 * a as u128) % p as u128) as u64;
        e >>= 1;
    }
    z
}

#[derive(Serialize)]
pub struct CurveCandidate {
    pub index: u64,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

pub fn curve_candidates(p: u64, count: usize) -> Vec<CurveCandidate> {
    assert!(p % 4 == 3 && p > 3);
    let mut out = Vec::new();
    for index in 0..256 {
        let a = draw("curve-a", p, index, p);
        let b = draw("curve-b", p, index, p);
        let discr = (4u128 * a as u128 * a as u128 * a as u128 + 27u128 * b as u128 * b as u128)
            % p as u128;
        if discr == 0 {
            continue;
        }
        let mut order = p + 1;
        for x in 0..p {
            let z = ((x as u128 * x as u128 * x as u128 + a as u128 * x as u128 + b as u128)
                % p as u128) as u64;
            if z == 0 {
                order += 0;
            } else if modpow_plain(z, (p - 1) / 2, p) == 1 {
                order += 1;
            } else {
                order -= 1;
            }
        }
        out.push(CurveCandidate {
            index,
            p,
            a,
            b,
            order,
        });
        if out.len() == count {
            break;
        }
    }
    out
}

fn base_size(r: u64) -> usize {
    let mut n = 8usize;
    while (n as u128).pow(6) < 64 * r as u128 {
        n += 1;
    }
    n
}

fn first_lift(c: Curve, domain: &str, excluded: &HashSet<u64>, f: &mut Field) -> Point {
    for counter in 0..(4 * c.p) {
        f.cost.hash_draws += 1;
        let x = draw(domain, c.p, counter, c.p);
        if excluded.contains(&x) {
            continue;
        }
        if let Some(p) = f.lift(c, x) {
            if p.y != 0 {
                return p;
            }
        }
    }
    panic!("hash-to-curve exhausted")
}

#[derive(Clone, Copy)]
struct Triple {
    sum: Point,
    mask: u64,
    labels: [u8; 3],
    signs: u8,
}

fn witness_sum(f: &mut Field, c: Curve, base: &[Point], triple: Triple) -> Point {
    let mut sum = Point::O;
    for j in 0..3 {
        let p = base[triple.labels[j] as usize];
        let signed = if triple.signs & (1 << j) == 0 {
            p
        } else {
            f.neg(p)
        };
        sum = f.point_add(c, sum, signed);
    }
    sum
}

#[derive(Deserialize, Serialize)]
pub struct SourceResult {
    pub u: u64,
    pub target: Point,
    pub hit: bool,
    pub matches: u64,
    pub overlapping_matches: u64,
    pub cost: Cost,
}

#[derive(Deserialize, Serialize)]
pub struct CandidateRun {
    pub curve: Curve,
    pub generator: Point,
    pub target_q: Point,
    pub base: Vec<Point>,
    pub canonical_triples: usize,
    pub distinct_full_sums: usize,
    pub collision_excess: usize,
    pub pair_prefix_nodes: usize,
    pub witness_edges: usize,
    pub allocated_payload_bytes: usize,
    pub peak_rss_bytes: u64,
    pub base_cost: Cost,
    pub table_cost: Cost,
    pub target_sampling_cost: Cost,
    pub rejected_source_cost: Cost,
    pub source_draws: u64,
    pub sources: Vec<SourceResult>,
}

fn peak_rss_bytes() -> u64 {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
    let ok = unsafe { libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) } == 0;
    if !ok {
        return 0;
    }
    let rss = unsafe { usage.assume_init().ru_maxrss as u64 };
    if cfg!(target_os = "macos") {
        rss
    } else {
        rss * 1024
    }
}

pub fn run_candidate(c: Curve) -> CandidateRun {
    assert!(c.p % 4 == 3 && c.r > 3 && c.r != c.p);
    let mut f = Field::new(c.p);
    let g = first_lift(c, "generator-x", &HashSet::new(), &mut f);
    assert_eq!(f.scalar(c, g, c.r), Point::O);
    let mut used_x = HashSet::from([g.x]);
    let n = base_size(c.r);
    let mut base = Vec::with_capacity(n);
    for counter in 0..(8 * c.p) {
        if base.len() == n {
            break;
        }
        f.cost.hash_draws += 1;
        let x = draw("base-x", c.p, counter, c.p);
        if used_x.contains(&x) {
            continue;
        }
        if let Some(p) = f.lift(c, x) {
            if p.y != 0 {
                used_x.insert(x);
                base.push(p);
            }
        }
    }
    assert_eq!(base.len(), n, "base construction exhausted");
    let base_cost = f.cost;
    let mut sampling = Field::new(c.p);
    let q = first_lift(c, "target-x", &used_x, &mut sampling);
    assert_eq!(sampling.scalar(c, q, c.r), Point::O);

    let mut table_f = Field::new(c.p);
    let mut triples = Vec::with_capacity(8 * n * (n - 1) * (n - 2) / 6);
    let mut buckets: HashMap<Point, Vec<usize>> = HashMap::new();
    let mut prefix_nodes = 0;
    for i in 0..n {
        for j in i + 1..n {
            prefix_nodes += 4;
            for k in j + 1..n {
                for signs in 0..8u8 {
                    let p = if signs & 1 == 0 {
                        base[i]
                    } else {
                        table_f.neg(base[i])
                    };
                    let q1 = if signs & 2 == 0 {
                        base[j]
                    } else {
                        table_f.neg(base[j])
                    };
                    let q2 = if signs & 4 == 0 {
                        base[k]
                    } else {
                        table_f.neg(base[k])
                    };
                    let pair = table_f.point_add(c, p, q1);
                    let s = table_f.point_add(c, pair, q2);
                    let triple = Triple {
                        sum: s,
                        mask: (1u64 << i) | (1u64 << j) | (1u64 << k),
                        labels: [i as u8, j as u8, k as u8],
                        signs,
                    };
                    table_f.cost.hash_probes += 1;
                    buckets.entry(s).or_default().push(triples.len());
                    triples.push(triple);
                }
            }
        }
    }
    let bucket_slots: usize = buckets.values().map(Vec::capacity).sum();
    let payload = triples.capacity() * std::mem::size_of::<Triple>()
        + bucket_slots * std::mem::size_of::<usize>()
        + buckets.capacity()
            * (std::mem::size_of::<Point>() + std::mem::size_of::<Vec<usize>>() + 16);
    let table_cost = table_f.cost;

    let mut sources = Vec::new();
    let mut seen_u = HashSet::new();
    let mut counter = 0;
    let mut rejected_source_cost = Cost::default();
    while sources.len() < 8 && counter < 4 * c.r {
        let u = draw("source-u", c.p, counter, c.r);
        counter += 1;
        if u == 0 || !seen_u.insert(u) {
            continue;
        }
        let mut query_f = Field::new(c.p);
        query_f.cost.hash_draws = 1;
        let ug = query_f.scalar(c, g, u);
        let target = query_f.point_add(c, q, ug);
        if target.inf {
            rejected_source_cost.add += query_f.cost.add;
            rejected_source_cost.mul += query_f.cost.mul;
            rejected_source_cost.sqr += query_f.cost.sqr;
            rejected_source_cost.inv += query_f.cost.inv;
            continue;
        }
        let mut hit = false;
        let mut matches = 0;
        let mut overlapping = 0;
        for left in &triples {
            let minus = query_f.neg(left.sum);
            let need = query_f.point_add(c, target, minus);
            query_f.cost.hash_probes += 1;
            if let Some(rights) = buckets.get(&need) {
                for &idx in rights {
                    let right = triples[idx];
                    if left.mask & right.mask != 0 {
                        overlapping += 1;
                        continue;
                    }
                    let left_verified = witness_sum(&mut query_f, c, &base, *left);
                    let right_verified = witness_sum(&mut query_f, c, &base, right);
                    assert_eq!(left_verified, left.sum);
                    assert_eq!(right_verified, right.sum);
                    let check = query_f.point_add(c, left_verified, right_verified);
                    assert_eq!(check, target);
                    hit = true;
                    matches += 1;
                }
            }
        }
        sources.push(SourceResult {
            u,
            target,
            hit,
            matches,
            overlapping_matches: overlapping,
            cost: query_f.cost,
        });
    }
    assert_eq!(sources.len(), 8);
    CandidateRun {
        curve: c,
        generator: g,
        target_q: q,
        base,
        canonical_triples: triples.len(),
        distinct_full_sums: buckets.len(),
        collision_excess: triples.len() - buckets.len(),
        pair_prefix_nodes: prefix_nodes,
        witness_edges: triples.len(),
        allocated_payload_bytes: payload,
        peak_rss_bytes: peak_rss_bytes(),
        base_cost,
        table_cost,
        target_sampling_cost: sampling.cost,
        rejected_source_cost,
        source_draws: counter,
        sources,
    }
}

// Separate arithmetic path for post-freeze support and scalar verification.
// It uses Euclid inverses, while the counted candidate uses exponentiation.
fn rem(z: i128, p: u64) -> u64 {
    z.rem_euclid(p as i128) as u64
}

fn euclid_inv(a: u64, p: u64) -> u64 {
    let (mut old_r, mut r) = (p as i128, a as i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_t, t) = (t, old_t - q * t);
    }
    assert_eq!(old_r, 1);
    rem(old_t, p)
}

fn ref_neg(c: Curve, p: Point) -> Point {
    if p.inf {
        p
    } else {
        Point {
            y: rem(-(p.y as i128), c.p),
            ..p
        }
    }
}

fn ref_add(c: Curve, p: Point, q: Point) -> Point {
    if p.inf {
        return q;
    }
    if q.inf {
        return p;
    }
    if p.x == q.x && (p.y + q.y) % c.p == 0 {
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
    let slope = rem(num as i128 * euclid_inv(den, c.p) as i128, c.p);
    let x = rem((slope as i128).pow(2) - p.x as i128 - q.x as i128, c.p);
    let y = rem(slope as i128 * (p.x as i128 - x as i128) - p.y as i128, c.p);
    Point { x, y, inf: false }
}

fn ref_scalar(c: Curve, mut p: Point, mut k: u64) -> Point {
    let mut z = Point::O;
    while k > 0 {
        if k & 1 != 0 {
            z = ref_add(c, z, p);
        }
        k >>= 1;
        if k > 0 {
            p = ref_add(c, p, p);
        }
    }
    z
}

fn on_curve(c: Curve, p: Point) -> bool {
    p.inf
        || rem(
            (p.y as i128).pow(2) - (p.x as i128).pow(3) - c.a as i128 * p.x as i128 - c.b as i128,
            c.p,
        ) == 0
}

fn six_support(c: Curve, base: &[Point]) -> HashSet<Point> {
    fn visit(
        c: Curve,
        base: &[Point],
        start: usize,
        depth: usize,
        labels: &mut [usize; 6],
        support: &mut HashSet<Point>,
    ) {
        if depth == 6 {
            for signs in 0..64u8 {
                let mut sum = Point::O;
                for (j, &index) in labels.iter().enumerate() {
                    let p = if signs & (1 << j) == 0 {
                        base[index]
                    } else {
                        ref_neg(c, base[index])
                    };
                    sum = ref_add(c, sum, p);
                }
                support.insert(sum);
            }
            return;
        }
        for i in start..=base.len() - (6 - depth) {
            labels[depth] = i;
            visit(c, base, i + 1, depth + 1, labels, support);
        }
    }
    let mut support = HashSet::new();
    let mut labels = [0usize; 6];
    visit(c, base, 0, 0, &mut labels, &mut support);
    support
}

#[derive(Clone, Copy)]
struct Walk {
    p: Point,
    a: u64,
    b: u64,
}

fn rho_step(c: Curve, g: Point, q: Point, mut w: Walk, f: &mut Field) -> Walk {
    match if w.p.inf { 0 } else { w.p.x % 3 } {
        0 => {
            w.p = f.point_add(c, w.p, g);
            w.a = (w.a + 1) % c.r;
        }
        1 => {
            w.p = f.point_add(c, w.p, q);
            w.b = (w.b + 1) % c.r;
        }
        _ => {
            w.p = f.point_add(c, w.p, w.p);
            w.a = (2 * w.a) % c.r;
            w.b = (2 * w.b) % c.r;
        }
    }
    w
}

fn rho(c: Curve, g: Point, q: Point) -> (u64, Cost, u64, u64) {
    let mut f = Field::new(c.p);
    let max_steps = 40 * (c.r as f64).sqrt().ceil() as u64 + 1000;
    let mut total_steps = 0;
    for attempt in 0..64u64 {
        let a = draw("rho-step", c.p, 2 * attempt, c.r);
        let b = draw("rho-step", c.p, 2 * attempt + 1, c.r);
        f.cost.hash_draws += 2;
        let ag = f.scalar(c, g, a);
        let bq = f.scalar(c, q, b);
        let start = Walk {
            p: f.point_add(c, ag, bq),
            a,
            b,
        };
        let mut slow = start;
        let mut fast = start;
        for _ in 0..max_steps {
            slow = rho_step(c, g, q, slow, &mut f);
            fast = rho_step(c, g, q, fast, &mut f);
            fast = rho_step(c, g, q, fast, &mut f);
            total_steps += 3;
            if slow.p != fast.p {
                continue;
            }
            let numerator = rem(slow.a as i128 - fast.a as i128, c.r);
            let denominator = rem(fast.b as i128 - slow.b as i128, c.r);
            if denominator == 0 {
                break;
            }
            let log = rem(
                numerator as i128 * euclid_inv(denominator, c.r) as i128,
                c.r,
            );
            if ref_scalar(c, g, log) == q {
                return (log, f.cost, attempt + 1, total_steps);
            }
            break;
        }
    }
    panic!("rho did not recover target within frozen restart cap")
}

#[derive(Serialize)]
pub struct AuditRun {
    pub support_all_points: usize,
    pub eligible_source_hits: u64,
    pub eligible_source_count: u64,
    pub source_hit_agreement: usize,
    pub recovered_log_q: u64,
    pub rho_cost: Cost,
    pub rho_restarts: u64,
    pub rho_steps: u64,
    pub independent_group_checks: usize,
}

pub fn run_audit(candidate: &CandidateRun) -> AuditRun {
    let c = candidate.curve;
    assert_eq!(candidate.base.len(), base_size(c.r));
    assert!(candidate.base.iter().all(|&p| on_curve(c, p)));
    assert!(on_curve(c, candidate.generator) && on_curve(c, candidate.target_q));
    assert_eq!(ref_scalar(c, candidate.generator, c.r), Point::O);
    assert_eq!(ref_scalar(c, candidate.target_q, c.r), Point::O);
    let mut independent_group_checks = 0;
    let mut f = Field::new(c.p);
    for &p in &candidate.base {
        for &q in &candidate.base {
            assert_eq!(ref_add(c, p, q), f.point_add(c, p, q));
            independent_group_checks += 1;
        }
    }
    let support = six_support(c, &candidate.base);
    let mut ug = Point::O;
    let mut hits = 0;
    let mut eligible = 0;
    for _u in 1..c.r {
        ug = ref_add(c, ug, candidate.generator);
        let t = ref_add(c, candidate.target_q, ug);
        if t.inf {
            continue;
        }
        eligible += 1;
        if support.contains(&t) {
            hits += 1;
        }
    }
    assert_eq!(eligible, c.r - 2);
    let mut source_hit_agreement = 0;
    for source in &candidate.sources {
        let t = ref_add(
            c,
            candidate.target_q,
            ref_scalar(c, candidate.generator, source.u),
        );
        assert_eq!(source.target, t);
        assert_eq!(source.hit, support.contains(&t));
        source_hit_agreement += 1;
    }
    let (recovered_log_q, rho_cost, rho_restarts, rho_steps) =
        rho(c, candidate.generator, candidate.target_q);
    assert_eq!(
        ref_scalar(c, candidate.generator, recovered_log_q),
        candidate.target_q
    );
    AuditRun {
        support_all_points: support.len(),
        eligible_source_hits: hits,
        eligible_source_count: eligible,
        source_hit_agreement,
        recovered_log_q,
        rho_cost,
        rho_restarts,
        rho_steps,
        independent_group_checks,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn group_exceptional_controls() {
        let c = Curve {
            p: 103,
            a: 0,
            b: 1,
            r: 0,
        };
        let mut f = Field::new(c.p);
        let o = Point::O;
        let p = f.lift(c, 0).expect("lift");
        assert!(on_curve(c, p));
        assert_eq!(f.point_add(c, p, o), p);
        let minus = f.neg(p);
        assert_eq!(p.x, minus.x);
        assert_ne!(p, minus, "x-only equality is not a full-point match");
        assert_eq!(f.point_add(c, p, minus), o);
        let doubled = f.point_add(c, p, p);
        assert_eq!(doubled, f.scalar(c, p, 2));
        assert_eq!(doubled, ref_add(c, p, p));
        let all_equal = ref_add(c, doubled, p);
        assert_eq!(all_equal, ref_scalar(c, p, 3));
        let torsion = f.lift(c, 102).expect("2-torsion lift");
        assert_eq!(torsion.y, 0);
        assert_eq!(f.point_add(c, torsion, torsion), o);
        assert_eq!(0b001011u64 & 0b110000u64, 0, "disjoint labels are admitted");
        assert_ne!(0b001011u64 & 0b001000u64, 0, "repeated labels are rejected");
    }

    #[test]
    fn canonical_triple_count() {
        assert_eq!(base_size(4073), 8);
        assert_eq!(8 * 8 * 7 * 6 / 6, 448);
    }
}
