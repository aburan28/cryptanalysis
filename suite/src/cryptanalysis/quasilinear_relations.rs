use std::cell::Cell;
use std::collections::HashMap;

use serde::{Deserialize, Serialize};

pub use super::residual_walk::generate_instance;
use super::residual_walk::{Curve as RawCurve, Instance, Pt};

pub const STUDY_ID: &str = "QUASILINEAR-RELATIONS-20261224";
pub const DEFAULT_WORK_CAP: u64 = 2_000_000_000;

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Arm {
    PairIncumbent,
    Multipoint,
    PartialPool,
    SemaevSlice,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct OperationCounts {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_add: u64,
    pub fp_inv: u64,
    pub scalar_ops: u64,
    pub hash_ops: u64,
    pub bucket_probes: u64,
    pub filter_ops: u64,
    pub poly_ops: u64,
    pub graph_ops: u64,
    pub dsu_ops: u64,
    pub cycle_path_ops: u64,
    pub replay_ops: u64,
    pub sge_la_ops: u64,
}

impl OperationCounts {
    pub fn f_mul_eq(self) -> u64 {
        self.fp_mul
            + self.fp_sqr
            + 16 * self.fp_inv
            + self.scalar_ops
            + self.hash_ops
            + self.bucket_probes
            + self.filter_ops
    }

    pub fn f_mul_eq_with_inversion_weight(self, weight: u64) -> u64 {
        self.f_mul_eq() - 16 * self.fp_inv + weight * self.fp_inv
    }

    pub fn complete_work(self) -> u64 {
        self.complete_work_with_inversion_weight(16)
    }

    pub fn complete_work_with_inversion_weight(self, weight: u64) -> u64 {
        self.fp_mul
            + self.fp_sqr
            + self.fp_add
            + weight * self.fp_inv
            + self.scalar_ops
            + self.hash_ops
            + self.bucket_probes
            + self.filter_ops
            + self.poly_ops
            + self.graph_ops
            + self.dsu_ops
            + self.cycle_path_ops
            + self.replay_ops
            + self.sge_la_ops
    }

    pub fn checked_add(self, other: Self) -> Option<Self> {
        Some(Self {
            fp_mul: self.fp_mul.checked_add(other.fp_mul)?,
            fp_sqr: self.fp_sqr.checked_add(other.fp_sqr)?,
            fp_add: self.fp_add.checked_add(other.fp_add)?,
            fp_inv: self.fp_inv.checked_add(other.fp_inv)?,
            scalar_ops: self.scalar_ops.checked_add(other.scalar_ops)?,
            hash_ops: self.hash_ops.checked_add(other.hash_ops)?,
            bucket_probes: self.bucket_probes.checked_add(other.bucket_probes)?,
            filter_ops: self.filter_ops.checked_add(other.filter_ops)?,
            poly_ops: self.poly_ops.checked_add(other.poly_ops)?,
            graph_ops: self.graph_ops.checked_add(other.graph_ops)?,
            dsu_ops: self.dsu_ops.checked_add(other.dsu_ops)?,
            cycle_path_ops: self.cycle_path_ops.checked_add(other.cycle_path_ops)?,
            replay_ops: self.replay_ops.checked_add(other.replay_ops)?,
            sge_la_ops: self.sge_la_ops.checked_add(other.sge_la_ops)?,
        })
    }

    pub fn saturating_sub(self, earlier: Self) -> Self {
        Self {
            fp_mul: self.fp_mul.saturating_sub(earlier.fp_mul),
            fp_sqr: self.fp_sqr.saturating_sub(earlier.fp_sqr),
            fp_add: self.fp_add.saturating_sub(earlier.fp_add),
            fp_inv: self.fp_inv.saturating_sub(earlier.fp_inv),
            scalar_ops: self.scalar_ops.saturating_sub(earlier.scalar_ops),
            hash_ops: self.hash_ops.saturating_sub(earlier.hash_ops),
            bucket_probes: self.bucket_probes.saturating_sub(earlier.bucket_probes),
            filter_ops: self.filter_ops.saturating_sub(earlier.filter_ops),
            poly_ops: self.poly_ops.saturating_sub(earlier.poly_ops),
            graph_ops: self.graph_ops.saturating_sub(earlier.graph_ops),
            dsu_ops: self.dsu_ops.saturating_sub(earlier.dsu_ops),
            cycle_path_ops: self.cycle_path_ops.saturating_sub(earlier.cycle_path_ops),
            replay_ops: self.replay_ops.saturating_sub(earlier.replay_ops),
            sge_la_ops: self.sge_la_ops.saturating_sub(earlier.sge_la_ops),
        }
    }
}

#[derive(Debug, Default)]
pub struct Work {
    fp_mul: Cell<u64>,
    fp_sqr: Cell<u64>,
    fp_add: Cell<u64>,
    fp_inv: Cell<u64>,
    scalar_ops: Cell<u64>,
    hash_ops: Cell<u64>,
    bucket_probes: Cell<u64>,
    filter_ops: Cell<u64>,
    poly_ops: Cell<u64>,
    graph_ops: Cell<u64>,
    dsu_ops: Cell<u64>,
    cycle_path_ops: Cell<u64>,
    replay_ops: Cell<u64>,
    sge_la_ops: Cell<u64>,
}

impl Work {
    fn bump(cell: &Cell<u64>) {
        cell.set(cell.get() + 1);
    }

    pub fn snapshot(&self) -> OperationCounts {
        OperationCounts {
            fp_mul: self.fp_mul.get(),
            fp_sqr: self.fp_sqr.get(),
            fp_add: self.fp_add.get(),
            fp_inv: self.fp_inv.get(),
            scalar_ops: self.scalar_ops.get(),
            hash_ops: self.hash_ops.get(),
            bucket_probes: self.bucket_probes.get(),
            filter_ops: self.filter_ops.get(),
            poly_ops: self.poly_ops.get(),
            graph_ops: self.graph_ops.get(),
            dsu_ops: self.dsu_ops.get(),
            cycle_path_ops: self.cycle_path_ops.get(),
            replay_ops: self.replay_ops.get(),
            sge_la_ops: self.sge_la_ops.get(),
        }
    }

    pub fn f_mul_eq(&self) -> u64 {
        self.snapshot().f_mul_eq()
    }

    pub fn complete_work(&self) -> u64 {
        self.snapshot().complete_work()
    }

    fn mul(&self) {
        Self::bump(&self.fp_mul);
    }

    fn sqr(&self) {
        Self::bump(&self.fp_sqr);
    }

    fn add(&self) {
        Self::bump(&self.fp_add);
    }

    fn inv(&self) {
        Self::bump(&self.fp_inv);
    }

    pub fn count_mul(&self) {
        Self::bump(&self.fp_mul);
    }

    pub fn count_sqr(&self) {
        Self::bump(&self.fp_sqr);
    }

    pub fn count_add(&self) {
        Self::bump(&self.fp_add);
    }

    pub fn count_inv(&self) {
        Self::bump(&self.fp_inv);
    }

    pub fn scalar(&self) {
        Self::bump(&self.scalar_ops);
    }

    pub fn hash(&self) {
        Self::bump(&self.hash_ops);
    }

    pub fn probe(&self) {
        Self::bump(&self.bucket_probes);
    }

    pub fn filter(&self) {
        Self::bump(&self.filter_ops);
    }

    pub fn poly(&self) {
        Self::bump(&self.poly_ops);
    }

    pub fn graph(&self) {
        Self::bump(&self.graph_ops);
    }

    pub fn dsu(&self) {
        Self::bump(&self.dsu_ops);
    }

    pub fn cycle_path(&self) {
        Self::bump(&self.cycle_path_ops);
    }

    pub fn replay(&self) {
        Self::bump(&self.replay_ops);
    }

    pub fn sge_la(&self) {
        Self::bump(&self.sge_la_ops);
    }
}

fn add_raw(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 + b as u128) % modulus as u128) as u64
}

fn sub_raw(a: u64, b: u64, modulus: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        modulus - (b - a)
    }
}

fn mul_raw(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 * b as u128) % modulus as u128) as u64
}

fn inv_raw(a: u64, modulus: u64) -> Option<u64> {
    if a.is_multiple_of(modulus) {
        return None;
    }
    let (mut old_r, mut r) = (a % modulus, modulus);
    let (mut old_s, mut s) = (1u64, 0u64);
    let mut odd = false;
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_s, s) = (s, old_s + q * s);
        odd = !odd;
    }
    if old_r != 1 {
        None
    } else if odd && old_s != 0 {
        Some(modulus - old_s)
    } else {
        Some(old_s)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WorkCapExceeded;

fn cap_guard(work: &Work, cap: u64) -> Result<(), WorkCapExceeded> {
    if work.f_mul_eq() > cap {
        Err(WorkCapExceeded)
    } else {
        Ok(())
    }
}

#[derive(Debug)]
pub struct CountedCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: Pt,
    pub work: Work,
}

impl CountedCurve {
    pub fn from_raw(raw: &RawCurve) -> Self {
        Self {
            p: raw.p,
            a: raw.a,
            b: raw.b,
            r: raw.n,
            g: raw.g,
            work: Work::default(),
        }
    }

    pub fn add_f(&self, a: u64, b: u64) -> u64 {
        self.work.add();
        add_raw(a, b, self.p)
    }

    pub fn sub_f(&self, a: u64, b: u64) -> u64 {
        self.work.add();
        sub_raw(a, b, self.p)
    }

    pub fn neg_f(&self, a: u64) -> u64 {
        self.work.add();
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    pub fn mul_f(&self, a: u64, b: u64) -> u64 {
        self.work.mul();
        mul_raw(a, b, self.p)
    }

    pub fn sqr_f(&self, a: u64) -> u64 {
        self.work.sqr();
        mul_raw(a, a, self.p)
    }

    pub fn inv_f(&self, a: u64) -> Option<u64> {
        self.work.inv();
        inv_raw(a, self.p)
    }

    pub fn pow_f(&self, mut base: u64, mut exponent: u64) -> u64 {
        let mut acc = 1 % self.p;
        base %= self.p;
        while exponent > 0 {
            if exponent & 1 == 1 {
                acc = self.mul_f(acc, base);
            }
            base = self.sqr_f(base);
            exponent >>= 1;
        }
        acc
    }

    pub fn sqrt_f(&self, value: u64) -> Option<u64> {
        let n = value % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.p % 4 == 3 {
            let root = self.pow_f(n, (self.p + 1) / 4);
            return (self.sqr_f(root) == n).then_some(root);
        }
        if self.pow_f(n, (self.p - 1) / 2) != 1 {
            return None;
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow_f(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow_f(z, q);
        let mut t = self.pow_f(n, q);
        let mut root = self.pow_f(n, q.div_ceil(2));
        loop {
            if t == 1 {
                return Some(root);
            }
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                tt = self.sqr_f(tt);
                i += 1;
                if i == m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr_f(b);
            }
            m = i;
            c = self.sqr_f(b);
            t = self.mul_f(t, c);
            root = self.mul_f(root, b);
        }
    }

    pub fn is_on_curve(&self, point: &Pt) -> bool {
        self.work.filter();
        if point.inf {
            return true;
        }
        let lhs = self.sqr_f(point.y);
        let x2 = self.sqr_f(point.x);
        let rhs = self.add_f(
            self.add_f(self.mul_f(x2, point.x), self.mul_f(self.a, point.x)),
            self.b,
        );
        lhs == rhs
    }

    pub fn neg(&self, point: &Pt) -> Pt {
        if point.inf || point.y == 0 {
            *point
        } else {
            Pt::affine(point.x, self.p - point.y)
        }
    }

    pub fn add_point(&self, u: &Pt, v: &Pt) -> Pt {
        self.work.filter();
        if u.inf {
            return *v;
        }
        if v.inf {
            return *u;
        }
        self.work.filter();
        if u.x == v.x {
            if self.add_f(u.y, v.y) == 0 {
                return Pt::INFINITY;
            }
            return self.double(u);
        }
        let dx = self.sub_f(v.x, u.x);
        let dy = self.sub_f(v.y, u.y);
        let lambda = self.mul_f(dy, self.inv_f(dx).expect("distinct x has invertible dx"));
        let x3 = self.sub_f(self.sub_f(self.sqr_f(lambda), u.x), v.x);
        let y3 = self.sub_f(self.mul_f(lambda, self.sub_f(u.x, x3)), u.y);
        Pt::affine(x3, y3)
    }

    pub fn double(&self, u: &Pt) -> Pt {
        self.work.filter();
        if u.inf || u.y == 0 {
            return Pt::INFINITY;
        }
        let num = self.add_f(self.mul_f(3 % self.p, self.sqr_f(u.x)), self.a);
        let den = self.add_f(u.y, u.y);
        let lambda = self.mul_f(num, self.inv_f(den).expect("non-two-torsion denominator"));
        let x3 = self.sub_f(self.sub_f(self.sqr_f(lambda), u.x), u.x);
        let y3 = self.sub_f(self.mul_f(lambda, self.sub_f(u.x, x3)), u.y);
        Pt::affine(x3, y3)
    }

    pub fn sub_point(&self, u: &Pt, v: &Pt) -> Pt {
        self.add_point(u, &self.neg(v))
    }

    pub fn sub_points_batch(&self, u: &Pt, points: &[Pt]) -> Vec<Pt> {
        let mut output = Vec::with_capacity(points.len());
        let mut denominators = Vec::new();
        let mut batched_indices = Vec::new();
        for (index, point) in points.iter().enumerate() {
            if u.inf || point.inf || u.x == point.x {
                output.push((index, self.sub_point(u, point)));
                continue;
            }
            self.work.filter();
            self.work.filter();
            denominators.push(self.sub_f(u.x, point.x));
            batched_indices.push((index, point));
        }
        let inverses =
            batch_invert(self, &denominators).expect("distinct abscissas are invertible");
        for ((index, point), inverse) in batched_indices.into_iter().zip(inverses) {
            let lambda = self.mul_f(self.add_f(u.y, point.y), inverse);
            let x = self.sub_f(self.sub_f(self.sqr_f(lambda), u.x), point.x);
            let y = self.sub_f(self.mul_f(lambda, self.sub_f(u.x, x)), u.y);
            output.push((index, Pt::affine(x, y)));
        }
        output.sort_unstable_by_key(|(index, _)| *index);
        output.into_iter().map(|(_, point)| point).collect()
    }

    pub fn add_points_batch(&self, pairs: &[(Pt, Pt)]) -> Vec<Pt> {
        let mut output = Vec::with_capacity(pairs.len());
        let mut denominators = Vec::new();
        let mut batched_indices = Vec::new();
        for (index, (u, v)) in pairs.iter().enumerate() {
            if u.inf || v.inf || u.x == v.x {
                output.push((index, self.add_point(u, v)));
                continue;
            }
            self.work.filter();
            let dx = self.sub_f(v.x, u.x);
            let dy = self.sub_f(v.y, u.y);
            denominators.push(dx);
            batched_indices.push((index, u, v, dy));
        }
        let inverses =
            batch_invert(self, &denominators).expect("distinct abscissas are invertible");
        for ((index, u, v, dy), inverse) in batched_indices.into_iter().zip(inverses) {
            let lambda = self.mul_f(dy, inverse);
            let x = self.sub_f(self.sub_f(self.sqr_f(lambda), u.x), v.x);
            let y = self.sub_f(self.mul_f(lambda, self.sub_f(u.x, x)), u.y);
            output.push((index, Pt::affine(x, y)));
        }
        output.sort_unstable_by_key(|(index, _)| *index);
        output.into_iter().map(|(_, point)| point).collect()
    }

    pub fn mul_point(&self, point: &Pt, scalar: u64) -> Pt {
        let mut acc = Pt::INFINITY;
        if scalar == 0 || point.inf {
            return acc;
        }
        let top = 63 - scalar.leading_zeros();
        for i in (0..=top).rev() {
            acc = self.double(&acc);
            if (scalar >> i) & 1 == 1 {
                acc = self.add_point(&acc, point);
            }
        }
        acc
    }

    pub fn mul_point_capped(
        &self,
        point: &Pt,
        scalar: u64,
        cap: u64,
    ) -> Result<Pt, WorkCapExceeded> {
        let mut acc = Pt::INFINITY;
        if scalar == 0 || point.inf {
            return Ok(acc);
        }
        let top = 63 - scalar.leading_zeros();
        for i in (0..=top).rev() {
            cap_guard(&self.work, cap)?;
            acc = self.double(&acc);
            if (scalar >> i) & 1 == 1 {
                acc = self.add_point(&acc, point);
            }
            cap_guard(&self.work, cap)?;
        }
        Ok(acc)
    }

    pub fn mul_signed(&self, point: &Pt, coefficient: i64) -> Pt {
        if coefficient >= 0 {
            self.mul_point(point, coefficient as u64)
        } else {
            self.mul_point(&self.neg(point), coefficient.unsigned_abs())
        }
    }

    pub fn combine(&self, q: &Pt, a: u64, b: u64) -> Pt {
        self.add_point(&self.mul_point(&self.g, a), &self.mul_point(q, b))
    }

    pub fn lift_x(&self, x: u64) -> Option<Pt> {
        let rhs = self.add_f(
            self.add_f(self.mul_f(self.sqr_f(x), x), self.mul_f(self.a, x)),
            self.b,
        );
        let y = self.sqrt_f(rhs)?;
        let y = if y < self.p - y { y } else { self.p - y };
        Some(Pt::affine(x, y))
    }
}

#[derive(Debug)]
pub struct PublicInstance {
    pub curve: CountedCurve,
    pub q: Pt,
}

impl PublicInstance {
    pub fn from_raw(raw: &Instance) -> Self {
        Self {
            curve: CountedCurve::from_raw(&raw.curve),
            q: raw.q,
        }
    }
}

#[derive(Clone, Debug)]
pub struct FactorBase {
    pub points: Vec<Pt>,
    by_x: HashMap<u64, usize>,
}

impl FactorBase {
    pub fn build(curve: &CountedCurve, size: usize) -> Option<Self> {
        let mut points = Vec::with_capacity(size);
        let mut by_x = HashMap::with_capacity(size);
        let mut x = 1u64;
        while points.len() < size && x < curve.p {
            if let Some(point) = curve.lift_x(x) {
                if point.y != 0 {
                    curve.work.hash();
                    curve.work.probe();
                    by_x.insert(x, points.len());
                    points.push(point);
                }
            }
            x += 1;
        }
        (points.len() == size).then_some(Self { points, by_x })
    }

    pub fn from_points(curve: &CountedCurve, points: Vec<Pt>) -> Option<Self> {
        let mut by_x = HashMap::with_capacity(points.len());
        for (index, point) in points.iter().enumerate() {
            if point.inf || point.y == 0 || !curve.is_on_curve(point) {
                return None;
            }
            curve.work.hash();
            curve.work.probe();
            if by_x.insert(point.x, index).is_some() {
                return None;
            }
        }
        Some(Self { points, by_x })
    }

    pub fn build_root_linked(
        curve: &CountedCurve,
        size: usize,
        candidate_size: usize,
    ) -> Option<Self> {
        let candidates = Self::build(curve, candidate_size)?;
        let mut scores = vec![0u64; candidates.len()];
        let mut square_pairs = Vec::new();
        let mut denominators = Vec::new();
        for (left, first) in candidates.points.iter().enumerate() {
            for (right, second) in candidates.points.iter().enumerate().skip(left + 1) {
                let (a, b, c) = s3_coefficients(curve, first.x, second.x);
                let discriminant = curve.sub_f(curve.sqr_f(b), curve.mul_f(4, curve.mul_f(a, c)));
                let Some(root) = curve.sqrt_f(discriminant) else {
                    continue;
                };
                square_pairs.push((left, right, b, root));
                denominators.push(curve.mul_f(2, a));
            }
        }
        let inverses =
            batch_invert(curve, &denominators).expect("distinct abscissas are invertible");
        for ((left, right, b, root), inverse) in square_pairs.into_iter().zip(inverses) {
            let minus_b = curve.neg_f(b);
            let mut roots = vec![curve.mul_f(curve.sub_f(minus_b, root), inverse)];
            if root != 0 {
                roots.push(curve.mul_f(curve.add_f(minus_b, root), inverse));
            }
            for x in roots {
                let Some(root_index) = candidates.lookup_x(curve, x) else {
                    continue;
                };
                curve.work.filter();
                scores[left] += 1;
                curve.work.filter();
                scores[right] += 1;
                curve.work.filter();
                scores[root_index] += 1;
            }
        }
        let mut selected: Vec<(u64, Pt)> = candidates
            .points
            .iter()
            .copied()
            .zip(scores)
            .map(|(point, score)| (score, point))
            .collect();
        selected.sort_unstable_by(|(left_score, left), (right_score, right)| {
            curve.work.filter();
            right_score.cmp(left_score).then_with(|| {
                curve.work.filter();
                left.x.cmp(&right.x)
            })
        });
        for _ in size..selected.len() {
            curve.work.filter();
        }
        selected.truncate(size);
        selected.sort_unstable_by(|(_, left), (_, right)| {
            curve.work.filter();
            left.x.cmp(&right.x)
        });
        let mut points = Vec::with_capacity(size);
        let mut by_x = HashMap::with_capacity(size);
        for (_, point) in selected {
            curve.work.hash();
            curve.work.probe();
            by_x.insert(point.x, points.len());
            points.push(point);
        }
        (points.len() == size).then_some(Self { points, by_x })
    }

    pub fn lookup(&self, curve: &CountedCurve, point: &Pt) -> Option<(usize, i64)> {
        if point.inf {
            return None;
        }
        curve.work.hash();
        curve.work.probe();
        let &index = self.by_x.get(&point.x)?;
        curve.work.filter();
        Some((
            index,
            if self.points[index].y == point.y {
                1
            } else {
                -1
            },
        ))
    }

    pub fn lookup_x(&self, curve: &CountedCurve, x: u64) -> Option<usize> {
        curve.work.hash();
        curve.work.probe();
        self.by_x.get(&x).copied()
    }

    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
}

pub fn build_disjoint_pool(
    curve: &CountedCurve,
    base: &FactorBase,
    size: usize,
) -> Option<FactorBase> {
    let mut points = Vec::with_capacity(size);
    let mut by_x = HashMap::with_capacity(size);
    let mut x = 1u64;
    while points.len() < size && x < curve.p {
        if base.lookup_x(curve, x).is_none() {
            if let Some(point) = curve.lift_x(x) {
                if point.y != 0 {
                    curve.work.hash();
                    curve.work.probe();
                    by_x.insert(x, points.len());
                    points.push(point);
                }
            }
        }
        x += 1;
    }
    (points.len() == size).then_some(FactorBase { points, by_x })
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct Relation {
    pub da: u64,
    pub db: u64,
    pub coeffs: Vec<(usize, i64)>,
}

impl Relation {
    pub fn new(work: &Work, r: u64, da: u64, db: u64, mut coeffs: Vec<(usize, i64)>) -> Self {
        work.scalar();
        work.scalar();
        work.filter();
        coeffs.sort_unstable_by_key(|term| term.0);
        let mut combined: Vec<(usize, i64)> = Vec::new();
        for (index, coefficient) in coeffs {
            work.scalar();
            if let Some(last) = combined.last_mut() {
                if last.0 == index {
                    last.1 += coefficient;
                    continue;
                }
            }
            combined.push((index, coefficient));
        }
        combined.retain(|term| term.1 != 0);
        Self {
            da: da % r,
            db: db % r,
            coeffs: combined,
        }
    }

    pub fn subtract(work: &Work, r: u64, left: &Self, right: &Self) -> Self {
        work.scalar();
        work.scalar();
        let mut coeffs = left.coeffs.clone();
        coeffs.extend(right.coeffs.iter().map(|&(i, c)| (i, -c)));
        Self::new(
            work,
            r,
            sub_raw(left.da, right.da, r),
            sub_raw(left.db, right.db, r),
            coeffs,
        )
    }

    pub fn row(&self, work: &Work, r: u64, columns: usize) -> (Vec<u64>, u64) {
        let mut row = vec![0; columns];
        for &(index, coefficient) in &self.coeffs {
            work.scalar();
            let magnitude = coefficient.unsigned_abs() % r;
            row[index] = if coefficient >= 0 {
                magnitude
            } else {
                (r - magnitude) % r
            };
        }
        work.scalar();
        work.scalar();
        row[columns - 1] = (r - self.db % r) % r;
        (row, self.da % r)
    }
}

pub fn verify_relation(instance: &PublicInstance, base: &FactorBase, relation: &Relation) -> bool {
    verify_relation_capped(instance, base, relation, u64::MAX).unwrap_or(false)
}

pub fn verify_relation_capped(
    instance: &PublicInstance,
    base: &FactorBase,
    relation: &Relation,
    cap: u64,
) -> Result<bool, WorkCapExceeded> {
    instance.curve.work.replay();
    if !instance.curve.is_on_curve(&instance.q) {
        return Ok(false);
    }
    let a = instance
        .curve
        .mul_point_capped(&instance.curve.g, relation.da, cap)?;
    let b = instance
        .curve
        .mul_point_capped(&instance.q, relation.db, cap)?;
    let mut acc = instance.curve.add_point(&a, &b);
    for &(index, coefficient) in &relation.coeffs {
        cap_guard(&instance.curve.work, cap)?;
        let Some(point) = base.points.get(index) else {
            return Ok(false);
        };
        let signed = if coefficient >= 0 {
            instance
                .curve
                .mul_point_capped(point, coefficient as u64, cap)?
        } else {
            instance.curve.mul_point_capped(
                &instance.curve.neg(point),
                coefficient.unsigned_abs(),
                cap,
            )?
        };
        acc = instance.curve.sub_point(&acc, &signed);
    }
    cap_guard(&instance.curve.work, cap)?;
    Ok(acc.inf)
}

#[derive(Debug)]
pub struct RankSystem {
    r: u64,
    columns: usize,
    pivots: Vec<(usize, Vec<u64>, u64)>,
}

impl RankSystem {
    pub fn new(r: u64, columns: usize) -> Self {
        Self {
            r,
            columns,
            pivots: Vec::new(),
        }
    }

    fn mul(&self, work: &Work, a: u64, b: u64) -> u64 {
        work.scalar();
        mul_raw(a, b, self.r)
    }

    fn sub(&self, work: &Work, a: u64, b: u64) -> u64 {
        work.scalar();
        sub_raw(a, b, self.r)
    }

    fn inv(&self, work: &Work, a: u64) -> Option<u64> {
        work.scalar();
        inv_raw(a, self.r)
    }

    pub fn rank(&self) -> usize {
        self.pivots.len()
    }

    pub fn solution(&self) -> Option<Vec<u64>> {
        if self.rank() != self.columns {
            return None;
        }
        let mut solution = vec![0; self.columns];
        for (column, _, rhs) in &self.pivots {
            solution[*column] = *rhs;
        }
        Some(solution)
    }

    pub fn insert(&mut self, work: &Work, row: Vec<u64>, rhs: u64) -> bool {
        self.insert_impl(work, row, rhs, false, false, false, false, false)
    }

    pub fn insert_sparse_normalized(&mut self, work: &Work, row: Vec<u64>, rhs: u64) -> bool {
        self.insert_impl(work, row, rhs, true, false, false, false, false)
    }

    pub fn insert_reduced(&mut self, work: &Work, row: Vec<u64>, rhs: u64) -> bool {
        self.insert_impl(work, row, rhs, true, true, false, false, false)
    }

    pub fn insert_signed(&mut self, work: &Work, row: Vec<u64>, rhs: u64) -> bool {
        self.insert_impl(work, row, rhs, true, true, true, false, false)
    }

    pub fn insert_cancelling(&mut self, work: &Work, row: Vec<u64>, rhs: u64) -> bool {
        self.insert_impl(work, row, rhs, true, true, true, true, false)
    }

    pub fn insert_reciprocal(&mut self, work: &Work, row: Vec<u64>, rhs: u64) -> bool {
        self.insert_impl(work, row, rhs, true, true, true, true, true)
    }

    fn mul_reduced(&self, work: &Work, a: u64, b: u64, reduced: bool, signed: bool) -> u64 {
        if signed && a == self.r - 1 {
            return (self.r - b) % self.r;
        }
        if signed && b == self.r - 1 {
            return (self.r - a) % self.r;
        }
        if reduced {
            if a == 0 || b == 0 {
                return 0;
            }
            if a == 1 {
                return b;
            }
            if b == 1 {
                return a;
            }
        }
        self.mul(work, a, b)
    }

    fn sub_reduced(&self, work: &Work, a: u64, b: u64, reduced: bool, cancel: bool) -> u64 {
        if cancel && a == b {
            return 0;
        }
        if reduced && b == 0 {
            return a;
        }
        self.sub(work, a, b)
    }

    fn insert_impl(
        &mut self,
        work: &Work,
        mut row: Vec<u64>,
        mut rhs: u64,
        sparse: bool,
        reduced: bool,
        signed: bool,
        cancel: bool,
        reciprocal: bool,
    ) -> bool {
        work.sge_la();
        assert_eq!(row.len(), self.columns);
        for (column, pivot, pivot_rhs) in &self.pivots {
            let factor = row[*column];
            if factor != 0 {
                for (value, &pivot_value) in row.iter_mut().zip(pivot.iter()) {
                    if pivot_value != 0 {
                        let product = self.mul_reduced(work, factor, pivot_value, reduced, signed);
                        *value = self.sub_reduced(work, *value, product, reduced, cancel);
                    }
                }
                let product = self.mul_reduced(work, factor, *pivot_rhs, reduced, signed);
                rhs = self.sub_reduced(work, rhs, product, reduced, cancel);
            }
        }
        let Some(column) = row.iter().position(|&value| value != 0) else {
            return false;
        };
        let inverse = self.inv(work, row[column]).expect("prime modulus pivot");
        for (index, value) in row.iter_mut().enumerate() {
            if reciprocal && index == column {
                *value = 1;
            } else if !sparse || *value != 0 {
                *value = self.mul_reduced(work, inverse, *value, reduced, signed);
            }
        }
        rhs = self.mul_reduced(work, inverse, rhs, reduced, signed);
        let support: Vec<(usize, u64)> = row
            .iter()
            .enumerate()
            .filter(|&(_, &value)| value != 0)
            .map(|(index, &value)| (index, value))
            .collect();
        let r = self.r;
        for (_, pivot, pivot_rhs) in &mut self.pivots {
            let factor = pivot[column];
            if factor != 0 {
                for &(index, value) in &support {
                    let product = scalar_mul_reduced(work, r, factor, value, reduced, signed);
                    pivot[index] =
                        scalar_sub_reduced(work, r, pivot[index], product, reduced, cancel);
                }
                let product = scalar_mul_reduced(work, r, factor, rhs, reduced, signed);
                *pivot_rhs = scalar_sub_reduced(work, r, *pivot_rhs, product, reduced, cancel);
            }
        }
        self.pivots.push((column, row, rhs));
        true
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct SemaevTrace {
    pub family: &'static str,
    pub d_solv: u32,
    pub degree_depends_on_factor_base: bool,
    pub coefficient_nodes: u32,
    pub elimination: &'static str,
}

pub fn record_s3_trace() -> SemaevTrace {
    SemaevTrace {
        family: "prime-field short-Weierstrass S3",
        d_solv: 2,
        degree_depends_on_factor_base: false,
        coefficient_nodes: 18,
        elimination: "resultant in x3; quadratic formula; batched denominator inversion",
    }
}

pub fn s3_coefficients(curve: &CountedCurve, x1: u64, x2: u64) -> (u64, u64, u64) {
    let product = curve.mul_f(x1, x2);
    let sum = curve.add_f(x1, x2);
    let difference = curve.sub_f(x1, x2);
    let a = curve.sqr_f(difference);
    let inner = curve.add_f(
        curve.mul_f(sum, curve.add_f(product, curve.a)),
        curve.mul_f(2, curve.b),
    );
    let b = curve.neg_f(curve.mul_f(2, inner));
    let part = curve.sub_f(product, curve.a);
    let c = curve.sub_f(curve.sqr_f(part), curve.mul_f(curve.mul_f(4, curve.b), sum));
    (a, b, c)
}

pub fn s3_on_curve_trace(curve: &CountedCurve, left: &Pt, right: &Pt) -> (u64, u64, u64) {
    let product = curve.mul_f(left.x, right.x);
    let sum = curve.add_f(left.x, right.x);
    let difference = curve.sub_f(left.x, right.x);
    let a = curve.sqr_f(difference);
    let inner = curve.add_f(
        curve.mul_f(sum, curve.add_f(product, curve.a)),
        curve.mul_f(2, curve.b),
    );
    let b = curve.neg_f(curve.mul_f(2, inner));
    let root = curve.mul_f(4, curve.mul_f(left.y, right.y));
    (a, b, root)
}

pub fn batch_invert(curve: &CountedCurve, values: &[u64]) -> Option<Vec<u64>> {
    if values.is_empty() {
        return Some(Vec::new());
    }
    let mut prefix = Vec::with_capacity(values.len());
    let mut product = 1u64;
    for &value in values {
        if value == 0 {
            return None;
        }
        product = curve.mul_f(product, value);
        prefix.push(product);
    }
    let mut inverse = curve.inv_f(product)?;
    let mut output = vec![0; values.len()];
    for index in (0..values.len()).rev() {
        let previous = if index == 0 { 1 } else { prefix[index - 1] };
        output[index] = curve.mul_f(inverse, previous);
        inverse = curve.mul_f(inverse, values[index]);
    }
    Some(output)
}

pub fn scalar_inverse(work: &Work, value: u64, modulus: u64) -> Option<u64> {
    work.scalar();
    inv_raw(value, modulus)
}

#[derive(Clone, Debug)]
struct SparseRow {
    entries: Vec<(usize, u64)>,
    rhs: u64,
}

#[derive(Clone, Debug)]
struct Elimination {
    column: usize,
    row: SparseRow,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct LinearAlgebraStats {
    pub input_rows: usize,
    pub input_columns: usize,
    pub peeled_columns: usize,
    pub leaf_fill_columns: usize,
    pub core_rows: usize,
    pub core_columns: usize,
    pub spmv: u64,
    pub bm_steps: u64,
    pub wiedemann_attempts: u64,
    pub fill_bound: usize,
}

fn scalar_mul(work: &Work, r: u64, a: u64, b: u64) -> u64 {
    work.scalar();
    mul_raw(a, b, r)
}

fn scalar_mul_reduced(work: &Work, r: u64, a: u64, b: u64, reduced: bool, signed: bool) -> u64 {
    if signed && a == r - 1 {
        return (r - b) % r;
    }
    if signed && b == r - 1 {
        return (r - a) % r;
    }
    if reduced {
        if a == 0 || b == 0 {
            return 0;
        }
        if a == 1 {
            return b;
        }
        if b == 1 {
            return a;
        }
    }
    scalar_mul(work, r, a, b)
}

fn scalar_sub_reduced(work: &Work, r: u64, a: u64, b: u64, reduced: bool, cancel: bool) -> u64 {
    if cancel && a == b {
        return 0;
    }
    if reduced && b == 0 {
        return a;
    }
    scalar_sub(work, r, a, b)
}

fn scalar_add(work: &Work, r: u64, a: u64, b: u64) -> u64 {
    work.scalar();
    add_raw(a, b, r)
}

fn scalar_sub(work: &Work, r: u64, a: u64, b: u64) -> u64 {
    work.scalar();
    sub_raw(a, b, r)
}

fn scalar_inv(work: &Work, r: u64, a: u64) -> Option<u64> {
    work.scalar();
    inv_raw(a, r)
}

fn sparse_mat_vec(work: &Work, r: u64, rows: &[SparseRow], vector: &[u64]) -> Vec<u64> {
    let mut output = Vec::with_capacity(rows.len());
    for row in rows {
        let mut value = 0;
        for &(column, coefficient) in &row.entries {
            value = scalar_add(
                work,
                r,
                value,
                scalar_mul(work, r, coefficient, vector[column]),
            );
        }
        output.push(value);
    }
    output
}

fn sparse_transpose_vec(
    work: &Work,
    r: u64,
    rows: &[SparseRow],
    vector: &[u64],
    columns: usize,
) -> Vec<u64> {
    let mut output = vec![0; columns];
    for (row_index, row) in rows.iter().enumerate() {
        for &(column, coefficient) in &row.entries {
            output[column] = scalar_add(
                work,
                r,
                output[column],
                scalar_mul(work, r, coefficient, vector[row_index]),
            );
        }
    }
    output
}

fn dot(work: &Work, r: u64, left: &[u64], right: &[u64]) -> u64 {
    let mut output = 0;
    for (&a, &b) in left.iter().zip(right) {
        output = scalar_add(work, r, output, scalar_mul(work, r, a, b));
    }
    output
}

fn splitmix(work: &Work, state: &mut u64) -> u64 {
    work.hash();
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum LinearAlgebraError {
    CapExceeded,
    Singular,
    ExhaustedAttempts,
    Inconsistent,
}

impl From<WorkCapExceeded> for LinearAlgebraError {
    fn from(_: WorkCapExceeded) -> Self {
        Self::CapExceeded
    }
}

fn berlekamp_massey(
    work: &Work,
    r: u64,
    sequence: &[u64],
    stats: &mut LinearAlgebraStats,
    cap: u64,
) -> Result<Option<Vec<u64>>, LinearAlgebraError> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut length = 0usize;
    let mut shift = 1usize;
    let mut previous_delta = 1u64;
    for (index, &value) in sequence.iter().enumerate() {
        cap_guard(work, cap)?;
        stats.bm_steps += 1;
        let mut delta = value;
        for j in 1..=length.min(c.len() - 1).min(index) {
            delta = scalar_add(
                work,
                r,
                delta,
                scalar_mul(work, r, c[j], sequence[index - j]),
            );
        }
        if delta == 0 {
            shift += 1;
            continue;
        }
        let Some(inverse) = scalar_inv(work, r, previous_delta) else {
            return Ok(None);
        };
        let factor = scalar_mul(work, r, delta, inverse);
        let old_c = c.clone();
        if c.len() < b.len() + shift {
            c.resize(b.len() + shift, 0);
        }
        for (j, &coefficient) in b.iter().enumerate() {
            c[j + shift] = scalar_sub(
                work,
                r,
                c[j + shift],
                scalar_mul(work, r, factor, coefficient),
            );
        }
        if 2 * length <= index {
            length = index + 1 - length;
            b = old_c;
            previous_delta = delta;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    cap_guard(work, cap)?;
    Ok(Some(c))
}

fn wiedemann(
    work: &Work,
    r: u64,
    rows: &[SparseRow],
    rhs: &[u64],
    columns: usize,
    seed: u64,
    stats: &mut LinearAlgebraStats,
    cap: u64,
) -> Result<Vec<u64>, LinearAlgebraError> {
    if columns == 0 {
        return Ok(Vec::new());
    }
    if rows.len() < columns || rows.len() != rhs.len() {
        return Err(LinearAlgebraError::Singular);
    }
    for attempt in 0..8u64 {
        cap_guard(work, cap)?;
        stats.wiedemann_attempts += 1;
        let square = rows.len() == columns;
        let mut rng = seed ^ attempt.wrapping_mul(0xD1B5_4A32_D192_ED03);
        let row_weights: Vec<u64> = if square {
            vec![1; rows.len()]
        } else {
            (0..rows.len())
                .map(|_| splitmix(work, &mut rng) % (r - 1) + 1)
                .collect()
        };
        let weighted_rhs: Vec<u64> = rhs
            .iter()
            .zip(&row_weights)
            .map(|(&value, &weight)| scalar_mul(work, r, value, weight))
            .collect();
        let (operator_rows, operator_rhs) = if square {
            (rows.to_vec(), weighted_rhs)
        } else {
            (
                Vec::new(),
                sparse_transpose_vec(work, r, rows, &weighted_rhs, columns),
            )
        };
        let apply = |vector: &[u64], work: &Work, stats: &mut LinearAlgebraStats| {
            stats.spmv += if square { 1 } else { 2 };
            if square {
                sparse_mat_vec(work, r, &operator_rows, vector)
            } else {
                let product = sparse_mat_vec(work, r, rows, vector);
                let weighted: Vec<u64> = product
                    .iter()
                    .zip(&row_weights)
                    .map(|(&value, &weight)| scalar_mul(work, r, value, weight))
                    .collect();
                sparse_transpose_vec(work, r, rows, &weighted, columns)
            }
        };
        let projection: Vec<u64> = (0..columns).map(|_| splitmix(work, &mut rng) % r).collect();
        let mut sequence = Vec::with_capacity(2 * columns + 1);
        let mut vector = operator_rhs.clone();
        for _ in 0..=2 * columns {
            cap_guard(work, cap)?;
            sequence.push(dot(work, r, &projection, &vector));
            vector = apply(&vector, work, stats);
        }
        let Some(mut connection) = berlekamp_massey(work, r, &sequence, stats, cap)? else {
            continue;
        };
        while connection.len() > 1 && connection.last() == Some(&0) {
            connection.pop();
        }
        let degree = connection.len().saturating_sub(1);
        if degree == 0 || degree > columns {
            continue;
        }
        let minimal: Vec<u64> = connection.iter().rev().copied().collect();
        let Some(leading_inverse) = scalar_inv(work, r, minimal[0]) else {
            continue;
        };
        let mut solution = vec![0; columns];
        vector = operator_rhs.clone();
        for coefficient in minimal.iter().skip(1) {
            cap_guard(work, cap)?;
            for (output, &v) in solution.iter_mut().zip(&vector) {
                *output = scalar_add(work, r, *output, scalar_mul(work, r, *coefficient, v));
            }
            vector = apply(&vector, work, stats);
        }
        for output in &mut solution {
            *output = scalar_mul(work, r, *output, (r - leading_inverse) % r);
        }
        cap_guard(work, cap)?;
        let check = sparse_mat_vec(work, r, rows, &solution);
        if check == rhs {
            return Ok(solution);
        }
    }
    Err(LinearAlgebraError::ExhaustedAttempts)
}

pub fn solve_sge_wiedemann(
    work: &Work,
    r: u64,
    relations: &[Relation],
    base_size: usize,
    hub_size: usize,
    seed: u64,
    cap: u64,
) -> Result<(Vec<u64>, LinearAlgebraStats), LinearAlgebraError> {
    cap_guard(work, cap)?;
    let columns = base_size + 1;
    let mut rows: Vec<SparseRow> = relations
        .iter()
        .map(|relation| {
            let mut entries: Vec<(usize, u64)> = relation
                .coeffs
                .iter()
                .map(|&(index, coefficient)| {
                    work.scalar();
                    let magnitude = coefficient.unsigned_abs() % r;
                    (
                        index,
                        if coefficient >= 0 {
                            magnitude
                        } else {
                            (r - magnitude) % r
                        },
                    )
                })
                .filter(|&(_, value)| value != 0)
                .collect();
            let target = (r - relation.db % r) % r;
            if target != 0 {
                entries.push((base_size, target));
            }
            entries.sort_unstable_by_key(|entry| entry.0);
            SparseRow {
                entries,
                rhs: relation.da % r,
            }
        })
        .collect();
    let mut active: Vec<bool> = vec![true; columns];
    let mut eliminations = Vec::new();
    let mut stats = LinearAlgebraStats {
        input_rows: rows.len(),
        input_columns: columns,
        fill_bound: 16,
        ..LinearAlgebraStats::default()
    };
    loop {
        cap_guard(work, cap)?;
        let mut column_weights = vec![0usize; columns];
        for row in &rows {
            for &(column, _) in &row.entries {
                column_weights[column] += 1;
            }
        }
        let singleton = (0..columns).find(|&column| active[column] && column_weights[column] == 1);
        let leaf_candidate = (hub_size..base_size).find(|&column| {
            if !active[column] || column_weights[column] == 0 || column_weights[column] > 4 {
                return false;
            }
            rows.iter()
                .filter(|row| row.entries.iter().any(|entry| entry.0 == column))
                .any(|row| row.entries.len() <= 8)
        });
        let Some(column) = singleton.or(leaf_candidate) else {
            break;
        };
        let (pivot_index, _) = rows
            .iter()
            .enumerate()
            .filter(|(_, row)| row.entries.iter().any(|entry| entry.0 == column))
            .min_by_key(|(_, row)| row.entries.len())
            .ok_or(LinearAlgebraError::Singular)?;
        let mut pivot = rows.remove(pivot_index);
        let pivot_position = pivot
            .entries
            .iter()
            .position(|entry| entry.0 == column)
            .ok_or(LinearAlgebraError::Singular)?;
        let pivot_value = pivot.entries[pivot_position].1;
        let inverse = scalar_inv(work, r, pivot_value).ok_or(LinearAlgebraError::Singular)?;
        for entry in &mut pivot.entries {
            entry.1 = scalar_mul(work, r, entry.1, inverse);
        }
        pivot.rhs = scalar_mul(work, r, pivot.rhs, inverse);
        let pivot_entries = pivot.entries.clone();
        let pivot_rhs = pivot.rhs;
        for row in &mut rows {
            cap_guard(work, cap)?;
            let Some(position) = row.entries.iter().position(|entry| entry.0 == column) else {
                continue;
            };
            let factor = row.entries[position].1;
            row.entries.remove(position);
            for &(pivot_column, value) in &pivot_entries {
                if pivot_column == column {
                    continue;
                }
                let update = scalar_mul(work, r, factor, value);
                if let Some(existing) = row.entries.iter_mut().find(|entry| entry.0 == pivot_column)
                {
                    existing.1 = scalar_sub(work, r, existing.1, update);
                } else {
                    row.entries.push((pivot_column, (r - update) % r));
                }
            }
            row.rhs = scalar_sub(work, r, row.rhs, scalar_mul(work, r, factor, pivot_rhs));
            row.entries.retain(|entry| entry.1 != 0);
            row.entries.sort_unstable_by_key(|entry| entry.0);
            if row.entries.len() > 16 {
                return Err(LinearAlgebraError::Singular);
            }
        }
        active[column] = false;
        stats.peeled_columns += 1;
        if column >= hub_size && column < base_size && singleton != Some(column) {
            stats.leaf_fill_columns += 1;
        }
        eliminations.push(Elimination { column, row: pivot });
    }
    let core_columns: Vec<usize> = (0..columns).filter(|&column| active[column]).collect();
    let mut core_solution = Vec::new();
    if !core_columns.is_empty() {
        let mapping: HashMap<usize, usize> = core_columns
            .iter()
            .enumerate()
            .map(|(index, &column)| (column, index))
            .collect();
        let core_rows: Vec<SparseRow> = rows
            .iter()
            .map(|row| SparseRow {
                entries: row
                    .entries
                    .iter()
                    .map(|&(column, value)| (mapping[&column], value))
                    .collect(),
                rhs: row.rhs,
            })
            .collect();
        let core_rhs: Vec<u64> = core_rows.iter().map(|row| row.rhs).collect();
        stats.core_rows = core_rows.len();
        stats.core_columns = core_columns.len();
        core_solution = wiedemann(
            work,
            r,
            &core_rows,
            &core_rhs,
            core_columns.len(),
            seed,
            &mut stats,
            cap,
        )?;
    }
    let mut solution = vec![0; columns];
    for (index, &column) in core_columns.iter().enumerate() {
        solution[column] = core_solution[index];
    }
    for elimination in eliminations.iter().rev() {
        cap_guard(work, cap)?;
        let mut value = elimination.row.rhs;
        for &(column, coefficient) in &elimination.row.entries {
            if column != elimination.column {
                value = scalar_sub(
                    work,
                    r,
                    value,
                    scalar_mul(work, r, coefficient, solution[column]),
                );
            }
        }
        solution[elimination.column] = value;
    }
    for relation in relations {
        cap_guard(work, cap)?;
        let (row, rhs) = relation.row(work, r, columns);
        if dot(work, r, &row, &solution) != rhs {
            return Err(LinearAlgebraError::Inconsistent);
        }
    }
    cap_guard(work, cap)?;
    Ok((solution, stats))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn s3_trace_matches_incumbent_formula() {
        let raw = generate_instance(16, 11);
        let curve = CountedCurve::from_raw(&raw.curve);
        for x1 in [1, 7, 19, 31] {
            for x2 in [2, 11, 23, 37] {
                let expected = super::super::residual_walk::s3_in_x3(&raw.curve, x1, x2);
                assert_eq!(s3_coefficients(&curve, x1, x2), expected);
            }
        }
        let trace = record_s3_trace();
        assert_eq!(trace.d_solv, 2);
        assert!(!trace.degree_depends_on_factor_base);
    }

    #[test]
    fn on_curve_trace_factors_the_s3_discriminant() {
        let raw = generate_instance(16, 53);
        let curve = CountedCurve::from_raw(&raw.curve);
        let base = FactorBase::build(&curve, 4).unwrap();
        for left in [raw.curve.g, raw.q] {
            for right in base.points.iter().copied() {
                if left.x == right.x {
                    continue;
                }
                let (a, b, c) = s3_coefficients(&curve, left.x, right.x);
                let (trace_a, trace_b, root) = s3_on_curve_trace(&curve, &left, &right);
                assert_eq!((trace_a, trace_b), (a, b));
                let discriminant = sub_raw(
                    mul_raw(b, b, curve.p),
                    mul_raw(4, mul_raw(a, c, curve.p), curve.p),
                    curve.p,
                );
                assert_eq!(mul_raw(root, root, curve.p), discriminant);
            }
        }
    }

    #[test]
    fn batch_inverse_matches_individual() {
        let raw = generate_instance(16, 23);
        let curve = CountedCurve::from_raw(&raw.curve);
        let values = [2, 7, 19, 101, 1009];
        let batched = batch_invert(&curve, &values).unwrap();
        for (&value, &inverse) in values.iter().zip(&batched) {
            assert_eq!(mul_raw(value, inverse, curve.p), 1);
            assert_eq!(inverse, curve.inv_f(value).unwrap());
        }
    }

    #[test]
    fn batched_additions_match_individual_and_share_one_inverse() {
        let raw = generate_instance(12, 11);
        let curve = CountedCurve::from_raw(&raw.curve);
        let points: Vec<_> = (0..=24)
            .map(|scalar| curve.mul_point(&curve.g, scalar))
            .collect();
        let mut pairs = Vec::new();
        for (index, point) in points.iter().enumerate() {
            pairs.push((*point, *point));
            pairs.push((Pt::INFINITY, *point));
            for other in &points[index + 1..] {
                pairs.push((*point, *other));
            }
        }
        let before = curve.work.snapshot();
        let expected: Vec<_> = pairs.iter().map(|(u, v)| curve.add_point(u, v)).collect();
        let sequential = curve.work.snapshot();
        let actual = curve.add_points_batch(&pairs);
        let after = curve.work.snapshot();
        assert_eq!(actual, expected);
        assert!(after.fp_inv - sequential.fp_inv < sequential.fp_inv - before.fp_inv);
        for (u, v) in [
            (points[1], curve.neg(&points[1])),
            (Pt::INFINITY, points[1]),
            (points[1], Pt::INFINITY),
            (points[1], points[2]),
        ] {
            let expected = curve.add_point(&u, &v);
            assert_eq!(curve.add_points_batch(&[(u, v)]), vec![expected]);
        }
        let empty_before = curve.work.snapshot();
        assert!(curve.add_points_batch(&[]).is_empty());
        assert_eq!(curve.work.snapshot().fp_inv, empty_before.fp_inv);
    }

    #[test]
    fn root_linked_factor_base_is_deterministic_and_on_curve() {
        let raw = generate_instance(12, 11);
        let curve = CountedCurve::from_raw(&raw.curve);
        let before = curve.work.snapshot();
        let selected = FactorBase::build_root_linked(&curve, 4, 8).unwrap();
        let after = curve.work.snapshot();
        assert!(after.hash_ops > before.hash_ops);
        assert!(after.bucket_probes > before.bucket_probes);
        assert!(after.filter_ops > before.filter_ops);
        let repeated = FactorBase::build_root_linked(&curve, 4, 8).unwrap();
        assert_eq!(selected.len(), 4);
        assert_eq!(selected.by_x.len(), 4);
        assert_eq!(selected.points, repeated.points);
        assert!(selected.points.iter().all(|point| {
            !point.inf && point.y != 0 && point.x <= 8 && curve.is_on_curve(point)
        }));
        assert!(selected.points.windows(2).all(|pair| pair[0].x < pair[1].x));
    }

    #[test]
    fn batched_residuals_match_individual_and_share_one_inverse() {
        let raw = generate_instance(12, 11);
        let curve = CountedCurve::from_raw(&raw.curve);
        let points: Vec<_> = (0..=16)
            .map(|scalar| curve.mul_point(&curve.g, scalar))
            .collect();
        for scalar in 0..curve.r {
            let point = curve.mul_point(&curve.g, scalar);
            let expected: Vec<_> = points
                .iter()
                .map(|other| curve.sub_point(&point, other))
                .collect();
            let doubling_exceptions = points
                .iter()
                .filter(|other| {
                    !point.inf && !other.inf && point.x == other.x && point.y != other.y
                })
                .count() as u64;
            let before = curve.work.snapshot();
            let actual = curve.sub_points_batch(&point, &points);
            let after = curve.work.snapshot();
            assert_eq!(actual, expected);
            assert!(
                after.fp_inv - before.fp_inv <= 1 + doubling_exceptions,
                "scalar={scalar}, inverses={}, doubling_exceptions={doubling_exceptions}",
                after.fp_inv - before.fp_inv
            );
        }
    }

    #[test]
    fn reduced_scalar_identities_skip_only_noops() {
        let work = Work::default();
        let system = RankSystem::new(101, 1);
        let before = work.snapshot();
        assert_eq!(system.mul_reduced(&work, 0, 37, true, false), 0);
        assert_eq!(system.mul_reduced(&work, 37, 0, true, false), 0);
        assert_eq!(system.mul_reduced(&work, 1, 37, true, false), 37);
        assert_eq!(system.mul_reduced(&work, 37, 1, true, false), 37);
        assert_eq!(system.sub_reduced(&work, 37, 0, true, false), 37);
        assert_eq!(work.snapshot().scalar_ops, before.scalar_ops);
        assert_eq!(system.mul_reduced(&work, 7, 8, true, false), 56);
        assert_eq!(system.sub_reduced(&work, 7, 8, true, false), 100);
        assert_eq!(work.snapshot().scalar_ops, before.scalar_ops + 2);
    }

    #[test]
    fn signed_multiplication_is_exact_modular_negation() {
        let work = Work::default();
        let system = RankSystem::new(101, 1);
        let before = work.snapshot();
        assert_eq!(system.mul_reduced(&work, 100, 0, true, true), 0);
        assert_eq!(system.mul_reduced(&work, 0, 100, true, true), 0);
        assert_eq!(system.mul_reduced(&work, 100, 37, true, true), 64);
        assert_eq!(system.mul_reduced(&work, 37, 100, true, true), 64);
        assert_eq!(system.mul_reduced(&work, 100, 100, true, true), 1);
        assert_eq!(work.snapshot().scalar_ops, before.scalar_ops);
        assert_eq!(system.mul_reduced(&work, 7, 8, true, true), 56);
        assert_eq!(work.snapshot().scalar_ops, before.scalar_ops + 1);
    }

    #[test]
    fn cancelling_subtraction_is_exact_zero_without_work() {
        let work = Work::default();
        let system = RankSystem::new(101, 1);
        let before = work.snapshot();
        assert_eq!(system.sub_reduced(&work, 0, 0, true, true), 0);
        assert_eq!(system.sub_reduced(&work, 1, 1, true, true), 0);
        assert_eq!(system.sub_reduced(&work, 100, 100, true, true), 0);
        assert_eq!(system.sub_reduced(&work, 37, 37, true, true), 0);
        assert_eq!(work.snapshot().scalar_ops, before.scalar_ops);
        assert_eq!(system.sub_reduced(&work, 7, 8, true, true), 100);
        assert_eq!(work.snapshot().scalar_ops, before.scalar_ops + 1);
    }

    #[test]
    fn reciprocal_pivot_assignment_skips_only_generic_self_products() {
        let work = Work::default();
        for (pivot, expected_saving) in [(1, 0), (100, 0), (2, 1), (37, 1)] {
            let mut baseline = RankSystem::new(101, 1);
            let mut reciprocal = RankSystem::new(101, 1);
            let before = work.snapshot();
            assert!(baseline.insert_cancelling(&work, vec![pivot], 0));
            let after_baseline = work.snapshot();
            assert!(reciprocal.insert_reciprocal(&work, vec![pivot], 0));
            let after_reciprocal = work.snapshot();
            assert_eq!(baseline.pivots, reciprocal.pivots);
            let baseline_cost = after_baseline.scalar_ops - before.scalar_ops;
            let reciprocal_cost = after_reciprocal.scalar_ops - after_baseline.scalar_ops;
            assert_eq!(baseline_cost - reciprocal_cost, expected_saving);
            let before_dependent = work.snapshot();
            assert!(!baseline.insert_cancelling(&work, vec![0], 0));
            assert!(!reciprocal.insert_reciprocal(&work, vec![0], 0));
            assert_eq!(work.snapshot().scalar_ops, before_dependent.scalar_ops);
        }
    }

    #[test]
    fn arithmetic_paths_preserve_rref_and_charge_only_real_work() {
        let work = Work::default();
        let mut baseline = RankSystem::new(101, 6);
        let mut sparse = RankSystem::new(101, 6);
        let mut reduced = RankSystem::new(101, 6);
        let mut signed = RankSystem::new(101, 6);
        let mut cancelling = RankSystem::new(101, 6);
        let mut reciprocal = RankSystem::new(101, 6);
        let mut saved = 0u64;
        let mut reduced_saved = 0u64;
        let mut signed_saved = 0u64;
        let mut cancelling_saved = 0u64;
        let mut reciprocal_saved = 0u64;
        for row_index in 0..16 {
            let mut row = Vec::new();
            let mut state = (row_index + 1) as u64;
            for column in 0..6 {
                state = state
                    .wrapping_mul(6_364_136_226_846_795_805)
                    .wrapping_add(column + 1);
                row.push(if state % 5 < 2 { 0 } else { state % 101 });
            }
            if row_index % 3 == 0 {
                row[row_index % 6] = 0;
            }
            if row_index % 4 == 0 {
                row[(row_index + 1) % 6] = 100;
            }
            if row_index > 0 && row_index % 5 == 0 {
                row = baseline.pivots[0].1.clone();
            }
            let rhs = if row_index % 4 == 0 {
                0
            } else {
                (row_index + 7) as u64
            };
            let before_baseline = work.snapshot();
            let baseline_independent = baseline.insert(&work, row.clone(), rhs);
            let after_baseline = work.snapshot();
            let before_sparse = work.snapshot();
            let sparse_independent = sparse.insert_sparse_normalized(&work, row.clone(), rhs);
            let after_sparse = work.snapshot();
            let before_reduced = work.snapshot();
            let reduced_independent = reduced.insert_reduced(&work, row.clone(), rhs);
            let after_reduced = work.snapshot();
            let before_signed = work.snapshot();
            let signed_independent = signed.insert_signed(&work, row.clone(), rhs);
            let after_signed = work.snapshot();
            let before_cancelling = work.snapshot();
            let cancelling_independent = cancelling.insert_cancelling(&work, row.clone(), rhs);
            let after_cancelling = work.snapshot();
            let before_reciprocal = work.snapshot();
            let reciprocal_independent = reciprocal.insert_reciprocal(&work, row, rhs);
            let after_reciprocal = work.snapshot();
            assert_eq!(baseline_independent, sparse_independent);
            assert_eq!(baseline_independent, reduced_independent);
            assert_eq!(baseline_independent, signed_independent);
            assert_eq!(baseline_independent, cancelling_independent);
            assert_eq!(baseline_independent, reciprocal_independent);
            assert_eq!(baseline.pivots, sparse.pivots);
            assert_eq!(baseline.pivots, reduced.pivots);
            assert_eq!(baseline.pivots, signed.pivots);
            assert_eq!(baseline.pivots, cancelling.pivots);
            assert_eq!(baseline.pivots, reciprocal.pivots);
            assert_eq!(baseline.solution(), sparse.solution());
            assert_eq!(baseline.solution(), reduced.solution());
            assert_eq!(baseline.solution(), signed.solution());
            assert_eq!(baseline.solution(), cancelling.solution());
            assert_eq!(baseline.solution(), reciprocal.solution());
            let baseline_cost = after_baseline.scalar_ops - before_baseline.scalar_ops;
            let sparse_cost = after_sparse.scalar_ops - before_sparse.scalar_ops;
            let reduced_cost = after_reduced.scalar_ops - before_reduced.scalar_ops;
            let signed_cost = after_signed.scalar_ops - before_signed.scalar_ops;
            let cancelling_cost = after_cancelling.scalar_ops - before_cancelling.scalar_ops;
            let reciprocal_cost = after_reciprocal.scalar_ops - before_reciprocal.scalar_ops;
            assert!(sparse_cost <= baseline_cost);
            assert!(reduced_cost <= sparse_cost);
            assert!(signed_cost <= reduced_cost);
            assert!(cancelling_cost <= signed_cost);
            let reciprocal_saving = cancelling_cost - reciprocal_cost;
            assert!(reciprocal_saving <= u64::from(reciprocal_independent));
            reciprocal_saved += reciprocal_saving;
            saved += baseline_cost - sparse_cost;
            reduced_saved += sparse_cost - reduced_cost;
            signed_saved += reduced_cost - signed_cost;
            cancelling_saved += signed_cost - cancelling_cost;
        }
        assert!(saved > 0);
        assert!(reduced_saved > 0);
        assert!(signed_saved > 0);
        assert!(cancelling_saved > 0);
        assert!(reciprocal_saved > 0);
        assert_eq!(baseline.rank(), 6);
        assert_eq!(baseline.solution(), sparse.solution());
        assert_eq!(baseline.solution(), reduced.solution());
        assert_eq!(baseline.solution(), signed.solution());
        assert_eq!(baseline.solution(), cancelling.solution());
        assert_eq!(baseline.solution(), reciprocal.solution());
    }

    #[test]
    fn relation_replay_rejects_mutation() {
        let raw = generate_instance(16, 37);
        let public = PublicInstance::from_raw(&raw);
        let base = FactorBase::build(&public.curve, 3).unwrap();
        let point = public.curve.add_point(&public.curve.g, &public.q);
        let relation = Relation::new(&public.curve.work, public.curve.r, 1, 1, vec![(0, 1)]);
        let expected = public
            .curve
            .add_point(&point, &public.curve.neg(&base.points[0]));
        if expected.inf {
            assert!(verify_relation(&public, &base, &relation));
        } else {
            assert!(!verify_relation(&public, &base, &relation));
        }
        let valid = Relation::new(
            &public.curve.work,
            public.curve.r,
            0,
            0,
            vec![(0, 1), (0, -1)],
        );
        assert!(verify_relation(&public, &base, &valid));
    }

    #[test]
    fn sparse_wiedemann_solves_unpeeled_core() {
        let r = 101;
        let work = Work::default();
        let relations = vec![
            Relation::new(&work, r, 7, r - 1, vec![(0, 2)]),
            Relation::new(&work, r, 11, r - 3, vec![(0, 1)]),
        ];
        let (solution, stats) =
            solve_sge_wiedemann(&work, r, &relations, 1, 1, 19, u64::MAX).unwrap();
        assert_eq!(solution, [2, 3]);
        assert_eq!(stats.peeled_columns, 0);
        assert!(stats.spmv > 0);
        assert!(stats.bm_steps > 0);
    }

    #[test]
    fn sge_wiedemann_recovers_coordinate_free_system() {
        let r = 101;
        let work = Work::default();
        let expected = [17, 29, 43, 71];
        let relations = vec![
            Relation::new(&work, r, 17, 0, vec![(0, 1)]),
            Relation::new(&work, r, 29, 0, vec![(1, 1)]),
            Relation::new(&work, r, 43, 0, vec![(2, 1)]),
            Relation::new(&work, r, 59, r - 1, vec![(0, 1), (1, 1), (2, 1)]),
        ];
        let (solution, stats) =
            solve_sge_wiedemann(&work, r, &relations, 3, 2, 7, u64::MAX).unwrap();
        assert_eq!(solution, expected);
        assert_eq!(solution[3], 71);
        assert!(work.f_mul_eq() > 0);
        assert_eq!(stats.input_columns, 4);
    }

    #[test]
    fn wiedemann_handles_a_zero_eigenvalue() {
        let work = Work::default();
        let rows = vec![
            SparseRow {
                entries: vec![],
                rhs: 0,
            },
            SparseRow {
                entries: vec![(1, 1)],
                rhs: 1,
            },
        ];
        let rhs = vec![0, 1];
        let mut stats = LinearAlgebraStats::default();
        let solution = wiedemann(&work, 101, &rows, &rhs, 2, 9, &mut stats, u64::MAX).unwrap();
        assert_eq!(solution[1], 1);
        assert_eq!(sparse_mat_vec(&work, 101, &rows, &solution), rhs);
    }

    #[test]
    fn wiedemann_handles_singular_rectangular_normal_equations() {
        let work = Work::default();
        let rows = vec![
            SparseRow {
                entries: vec![(0, 1)],
                rhs: 3,
            },
            SparseRow {
                entries: vec![(0, 2)],
                rhs: 1,
            },
            SparseRow {
                entries: vec![(1, 1)],
                rhs: 4,
            },
        ];
        let rhs = vec![3, 1, 4];
        let mut stats = LinearAlgebraStats::default();
        let solution = wiedemann(&work, 5, &rows, &rhs, 2, 17, &mut stats, u64::MAX).unwrap();
        assert_eq!(solution, [3, 4]);
    }

    #[test]
    fn wiedemann_reports_exhaustion_and_cap() {
        let work = Work::default();
        let rows = vec![SparseRow {
            entries: vec![],
            rhs: 1,
        }];
        let rhs = vec![1];
        let mut stats = LinearAlgebraStats::default();
        assert_eq!(
            wiedemann(&work, 101, &rows, &rhs, 1, 7, &mut stats, u64::MAX),
            Err(LinearAlgebraError::ExhaustedAttempts)
        );
        work.scalar();
        assert_eq!(
            wiedemann(&work, 101, &rows, &rhs, 1, 7, &mut stats, 0),
            Err(LinearAlgebraError::CapExceeded)
        );
    }

    #[test]
    fn relation_bookkeeping_is_charged() {
        let work = Work::default();
        let relation = Relation::new(&work, 101, 103, 205, vec![(0, 2), (0, -1)]);
        let before = work.f_mul_eq();
        let _ = relation.row(&work, 101, 2);
        assert!(before > 0);
        assert!(work.f_mul_eq() > before);
    }
}
