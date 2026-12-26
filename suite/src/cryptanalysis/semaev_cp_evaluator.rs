//! Charged fixed-target S5 CP-split, direct-grid, Secant-join, expanded-F4, and tropical-shift evaluators.

pub mod tropical;

use super::f4_fp::{
    normalise, solve, with_field_op_counting, F4Options, FieldOpCounts, Ordering, Poly, Verdict,
};
use crate::ecc::{field::FieldElement, point::Point as EccPoint};
use num_bigint::BigUint;
use serde::Serialize;
use std::collections::BTreeMap;
use std::time::Duration;

pub type RelationKey = [u64; 4];
pub type Witness = [u64; 4];
pub type RelationMap = BTreeMap<RelationKey, Witness>;

const SPLIT_MATRIX: [[i64; 15]; 15] = [
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, -2, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 3, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 2, 0, 0, -2, 0, 1, 0, 0, 0, 0, 0],
    [0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, -4, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 3, 0, -1, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 1, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
];

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PublicInstance {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub base: Vec<u64>,
    pub target: (u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EvaluatorArm {
    CpSplit,
    DirectGrid,
    SecantJoin,
    ExpandedF4,
}

impl EvaluatorArm {
    pub const ALL: [Self; 4] = [
        Self::DirectGrid,
        Self::CpSplit,
        Self::SecantJoin,
        Self::ExpandedF4,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Self::CpSplit => "cp_split",
            Self::DirectGrid => "direct_grid",
            Self::SecantJoin => "secant_join",
            Self::ExpandedF4 => "expanded_f4",
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct Work {
    pub field_adds: u64,
    pub field_muls: u64,
    pub field_inversions: u64,
    pub key_inserts: u64,
    pub key_lookups: u64,
    pub candidate_pair_visits: u64,
    pub grid_cells: u64,
    pub root_gcds: u64,
    pub root_field_scans: u64,
    pub sign_trials: u64,
    pub relation_verifications: u64,
    pub group_adds: u64,
    pub point_lifts: u64,
    pub f4_runs: u64,
    pub f4_solver_key_inserts: u64,
    pub f4_candidates: u64,
    pub f4_candidate_rejections: u64,
    pub f4_matrix_rows: u64,
    pub f4_pair_payloads: Vec<usize>,
    pub f4_max_rows: usize,
    pub f4_max_cols: usize,
    pub finite_inner_cells: u64,
    pub identity_inner_cells: u64,
    pub nonrational_inner_cells: u64,
    pub retained_field_elements: u64,
    pub retained_point_records: u64,
    pub retained_pair_records: u64,
    pub retained_bucket_keys: u64,
    pub retained_relation_entries: u64,
}

impl Work {
    pub fn charged_work(&self) -> u64 {
        self.field_adds
            + self.field_muls
            + self.field_inversions
            + self.key_inserts
            + self.key_lookups
            + self.candidate_pair_visits
    }

    pub fn logical_retained_bytes(&self) -> u64 {
        8 * self.retained_field_elements
            + 24 * self.retained_point_records
            + 32 * self.retained_pair_records
            + 16 * self.retained_bucket_keys
            + 64 * self.retained_relation_entries
    }

    fn add_f4_counts(&mut self, counts: FieldOpCounts) {
        self.field_adds += counts.field_adds;
        self.field_muls += counts.field_muls;
        self.field_inversions += counts.field_inversions;
        self.key_inserts += counts.key_inserts;
        self.f4_solver_key_inserts += counts.key_inserts;
    }
}

#[derive(Clone, Debug)]
pub struct EvalOutput {
    pub relations: RelationMap,
    pub work: Work,
    pub complete: bool,
    pub errors: Vec<String>,
}

impl EvalOutput {
    pub fn relation_records(&self) -> Vec<(RelationKey, Witness)> {
        self.relations.iter().map(|(&k, &w)| (k, w)).collect()
    }
}

#[derive(Clone, Debug)]
struct CounterField {
    p: u64,
    work: Work,
}

impl CounterField {
    fn new(p: u64) -> Self {
        Self {
            p,
            work: Work::default(),
        }
    }

    fn add(&mut self, a: u64, b: u64) -> u64 {
        self.work.field_adds += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.work.field_adds += 1;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    fn neg(&mut self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.work.field_adds += 1;
            self.p - a
        }
    }

    fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.work.field_muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn constant(&mut self, c: i64) -> u64 {
        if c < 0 {
            self.neg((-c) as u64 % self.p)
        } else {
            c as u64 % self.p
        }
    }

    fn pow(&mut self, mut a: u64, mut e: u64) -> u64 {
        let mut out = 1;
        while e > 0 {
            if e & 1 == 1 {
                out = self.mul(out, a);
            }
            e >>= 1;
            if e > 0 {
                a = self.mul(a, a);
            }
        }
        out
    }

    fn inv(&mut self, a: u64) -> u64 {
        assert_ne!(a, 0, "division by zero");
        self.work.field_inversions += 1;
        self.pow(a, self.p - 2)
    }

    fn sqrt(&mut self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if self.pow(a, (self.p - 1) / 2) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            let r = self.pow(a, (self.p + 1) / 4);
            return Some(r.min(self.p - r));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2;
        while self.pow(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != 1 {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(b, b);
            }
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r.min(self.p - r))
    }

    fn poly_eval(&mut self, poly: &[u64], x: u64) -> u64 {
        let mut it = poly.iter().rev();
        let mut acc = *it.next().unwrap_or(&0);
        for &c in it {
            acc = self.mul(acc, x);
            acc = self.add(acc, c);
        }
        acc
    }

    fn make_monic(&mut self, poly: &[u64]) -> Vec<u64> {
        let mut out = trim(poly.to_vec());
        let Some(&lc) = out.last() else {
            return out;
        };
        if lc != 1 {
            let inv = self.inv(lc);
            for c in &mut out {
                *c = self.mul(*c, inv);
            }
        }
        out
    }

    fn poly_rem(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut u = trim(a.to_vec());
        let v = self.make_monic(b);
        assert!(!v.is_empty(), "polynomial division by zero");
        let degree = v.len() - 1;
        if degree == 0 {
            return Vec::new();
        }
        while u.len() > degree {
            let lead = *u.last().unwrap();
            let pos = u.len() - 1;
            u[pos] = 0;
            let shift = pos - degree;
            for j in 0..degree {
                let prod = self.mul(lead, v[j]);
                u[shift + j] = self.sub(u[shift + j], prod);
            }
            u = trim(u);
        }
        u
    }

    fn poly_gcd(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        self.work.root_gcds += 1;
        let mut u = self.make_monic(a);
        let mut v = trim(b.to_vec());
        if u.is_empty() {
            return self.make_monic(&v);
        }
        while !v.is_empty() {
            let r = self.poly_rem(&u, &v);
            u = self.make_monic(&v);
            v = r;
        }
        u
    }
}

fn trim(mut poly: Vec<u64>) -> Vec<u64> {
    while poly.last() == Some(&0) {
        poly.pop();
    }
    poly
}

fn addmod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[cfg(test)]
fn submod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[cfg(test)]
fn invmod(a: u64, p: u64) -> u64 {
    let mut out = 1;
    let mut base = a;
    let mut e = p - 2;
    while e > 0 {
        if e & 1 == 1 {
            out = mulmod(out, base, p);
        }
        e >>= 1;
        if e > 0 {
            base = mulmod(base, base, p);
        }
    }
    out
}

fn rhs(instance: &PublicInstance, x: u64) -> u64 {
    addmod(
        addmod(
            mulmod(mulmod(x, x, instance.p), x, instance.p),
            mulmod(instance.a, x, instance.p),
            instance.p,
        ),
        instance.b,
        instance.p,
    )
}

fn point_neg_counted(cf: &mut CounterField, point: Point) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine(x, y) => Point::Affine(x, cf.neg(y)),
    }
}

#[cfg(test)]
fn point_add_uncharged(instance: &PublicInstance, u: Point, v: Point) -> Point {
    match (u, v) {
        (Point::Infinity, q) => q,
        (q, Point::Infinity) => q,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 && addmod(y1, y2, instance.p) == 0 {
                return Point::Infinity;
            }
            let slope = if u == v {
                mulmod(
                    addmod(
                        mulmod(3, mulmod(x1, x1, instance.p), instance.p),
                        instance.a,
                        instance.p,
                    ),
                    invmod(mulmod(2, y1, instance.p), instance.p),
                    instance.p,
                )
            } else {
                mulmod(
                    submod(y2, y1, instance.p),
                    invmod(submod(x2, x1, instance.p), instance.p),
                    instance.p,
                )
            };
            let x3 = submod(
                submod(mulmod(slope, slope, instance.p), x1, instance.p),
                x2,
                instance.p,
            );
            let y3 = submod(
                mulmod(slope, submod(x1, x3, instance.p), instance.p),
                y1,
                instance.p,
            );
            Point::Affine(x3, y3)
        }
    }
}

fn point_add_counted(
    instance: &PublicInstance,
    cf: &mut CounterField,
    u: Point,
    v: Point,
) -> Point {
    cf.work.group_adds += 1;
    match (u, v) {
        (Point::Infinity, q) => q,
        (q, Point::Infinity) => q,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 && cf.add(y1, y2) == 0 {
                return Point::Infinity;
            }
            let slope = if u == v {
                let x2 = cf.mul(x1, x1);
                let three_x2 = cf.mul(3 % instance.p, x2);
                let num = cf.add(three_x2, instance.a);
                let den = cf.add(y1, y1);
                let inv = cf.inv(den);
                cf.mul(num, inv)
            } else {
                let num = cf.sub(y2, y1);
                let den = cf.sub(x2, x1);
                let inv = cf.inv(den);
                cf.mul(num, inv)
            };
            let slope2 = cf.mul(slope, slope);
            let t = cf.sub(slope2, x1);
            let x3 = cf.sub(t, x2);
            let dx = cf.sub(x1, x3);
            let mdx = cf.mul(slope, dx);
            let y3 = cf.sub(mdx, y1);
            Point::Affine(x3, y3)
        }
    }
}

fn prepare(
    instance: &PublicInstance,
    cf: &mut CounterField,
) -> Result<BTreeMap<u64, [Point; 2]>, String> {
    if !is_prime(instance.p) || instance.p <= 7 {
        return Err("instance field is not an odd prime greater than seven".into());
    }
    let a2 = cf.mul(instance.a, instance.a);
    let a3 = cf.mul(a2, instance.a);
    let b2 = cf.mul(instance.b, instance.b);
    let four_a3 = cf.mul(4 % instance.p, a3);
    let twenty_seven_b2 = cf.mul(27 % instance.p, b2);
    let disc = cf.add(four_a3, twenty_seven_b2);
    if disc == 0 {
        return Err("singular curve".into());
    }
    let target_rhs = {
        let x2 = cf.mul(instance.target.0, instance.target.0);
        let x3 = cf.mul(x2, instance.target.0);
        let ax = cf.mul(instance.a, instance.target.0);
        let x3_ax = cf.add(x3, ax);
        cf.add(x3_ax, instance.b)
    };
    let y2 = cf.mul(instance.target.1, instance.target.1);
    if y2 != target_rhs {
        return Err("target is off curve".into());
    }
    if instance.base.is_empty()
        || !instance.base.windows(2).all(|w| w[0] < w[1])
        || instance.base.contains(&instance.target.0)
    {
        return Err("base must be sorted, distinct, and disjoint from target".into());
    }
    let mut lifts = BTreeMap::new();
    for &x in &instance.base {
        let x2 = cf.mul(x, x);
        let x3 = cf.mul(x2, x);
        let ax = cf.mul(instance.a, x);
        let x3_ax = cf.add(x3, ax);
        let value = cf.add(x3_ax, instance.b);
        cf.work.point_lifts += 1;
        let y = cf
            .sqrt(value)
            .ok_or_else(|| format!("base abscissa {x} is not liftable"))?;
        if y == 0 {
            return Err(format!("base abscissa {x} does not have two lifts"));
        }
        let other = cf.neg(y);
        cf.work.key_inserts += 1;
        lifts.insert(
            x,
            [
                Point::Affine(x, y.min(other)),
                Point::Affine(x, y.max(other)),
            ],
        );
    }
    Ok(lifts)
}

fn s3_coeffs_counted(cf: &mut CounterField, instance: &PublicInstance, u: u64, v: u64) -> [u64; 3] {
    let du = cf.sub(u, v);
    let c2 = cf.mul(du, du);
    let s = cf.add(u, v);
    let prod = cf.mul(u, v);
    let prod_a = cf.add(prod, instance.a);
    let sp = cf.mul(s, prod_a);
    let two_b = cf.add(instance.b, instance.b);
    let inner = cf.add(sp, two_b);
    let twice_inner = cf.add(inner, inner);
    let c1 = cf.neg(twice_inner);
    let pm = cf.sub(prod, instance.a);
    let pm2 = cf.mul(pm, pm);
    let four_b = cf.add(two_b, two_b);
    let four_bs = cf.mul(four_b, s);
    let c0 = cf.sub(pm2, four_bs);
    [c0, c1, c2]
}

fn m3_counted(cf: &mut CounterField, instance: &PublicInstance, xr: u64) -> [[u64; 3]; 3] {
    let xr2 = cf.mul(xr, xr);
    let a2 = cf.mul(instance.a, instance.a);
    let two_b = cf.add(instance.b, instance.b);
    let four_b = cf.add(two_b, two_b);
    let four_b_xr = cf.mul(four_b, xr);
    let m00 = cf.sub(a2, four_b_xr);
    let two_a = cf.add(instance.a, instance.a);
    let two_a_xr = cf.mul(two_a, xr);
    let m01_inner = cf.add(two_a_xr, four_b);
    let m01 = cf.neg(m01_inner);
    let two_xr2 = cf.add(xr2, xr2);
    let m11_inner = cf.add(two_xr2, two_a);
    let m11 = cf.neg(m11_inner);
    let two_xr = cf.add(xr, xr);
    let m12 = cf.neg(two_xr);
    [[m00, m01, xr2], [m01, m11, m12], [xr2, m12, 1]]
}

fn conv3_counted(cf: &mut CounterField, u: &[u64; 3], scalar: u64) -> [u64; 3] {
    let mut out = [0; 3];
    for (i, slot) in out.iter_mut().enumerate() {
        *slot = cf.mul(u[i], scalar);
    }
    out
}

fn conv3(cf: &mut CounterField, u: &[u64; 3], v: &[u64; 3]) -> [u64; 5] {
    let mut out = [0; 5];
    for i in 0..3 {
        for j in 0..3 {
            let prod = cf.mul(u[i], v[j]);
            out[i + j] = cf.add(out[i + j], prod);
        }
    }
    out
}

fn sub5(cf: &mut CounterField, u: &[u64; 5], v: &[u64; 5]) -> [u64; 5] {
    let mut out = [0; 5];
    for i in 0..5 {
        out[i] = cf.sub(u[i], v[i]);
    }
    out
}

fn s4_coeffs_counted(cf: &mut CounterField, instance: &PublicInstance, z: u64, w: u64) -> [u64; 5] {
    let m = m3_counted(cf, instance, z);
    let mut a = [[0; 3]; 3];
    for r in 0..3 {
        for k in 0..3 {
            a[r][k] = m[k][r];
        }
    }
    let b = s3_coeffs_counted(cf, instance, w, instance.target.0);
    let a2b0 = conv3_counted(cf, &a[2], b[0]);
    let a0b2 = conv3_counted(cf, &a[0], b[2]);
    let a2b1 = conv3_counted(cf, &a[2], b[1]);
    let a1b2 = conv3_counted(cf, &a[1], b[2]);
    let a1b0 = conv3_counted(cf, &a[1], b[0]);
    let a0b1 = conv3_counted(cf, &a[0], b[1]);
    let mut d20 = [0; 3];
    let mut d21 = [0; 3];
    let mut d10 = [0; 3];
    for i in 0..3 {
        d20[i] = cf.sub(a2b0[i], a0b2[i]);
        d21[i] = cf.sub(a2b1[i], a1b2[i]);
        d10[i] = cf.sub(a1b0[i], a0b1[i]);
    }
    let h = conv3(cf, &d20, &d20);
    let jk = conv3(cf, &d21, &d10);
    sub5(cf, &h, &jk)
}

fn resultant_quadratic_quartic(cf: &mut CounterField, a: &[u64; 3], d: &[u64; 5]) -> u64 {
    if a[2] != 0 {
        let remainder = cf.poly_rem(d, a);
        let r0 = remainder.first().copied().unwrap_or(0);
        let r1 = remainder.get(1).copied().unwrap_or(0);
        let r1_squared = cf.mul(r1, r1);
        let r0_squared = cf.mul(r0, r0);
        let left = cf.mul(a[0], r1_squared);
        let r1r0 = cf.mul(r1, r0);
        let cross = cf.mul(a[1], r1r0);
        let right = cf.mul(a[2], r0_squared);
        let difference = cf.sub(left, cross);
        let bracket = cf.add(difference, right);
        let a2_squared = cf.mul(a[2], a[2]);
        let a2_cubed = cf.mul(a2_squared, a[2]);
        return cf.mul(a2_cubed, bracket);
    }
    if a[1] != 0 {
        let inverse = cf.inv(a[1]);
        let scaled = cf.mul(a[0], inverse);
        let root = cf.neg(scaled);
        let value = cf.poly_eval(d, root);
        let a1_squared = cf.mul(a[1], a[1]);
        let a1_fourth = cf.mul(a1_squared, a1_squared);
        let padded = cf.mul(d[4], a1_fourth);
        return cf.mul(padded, value);
    }
    let a0_squared = cf.mul(a[0], a[0]);
    let a0_fourth = cf.mul(a0_squared, a0_squared);
    let d4_squared = cf.mul(d[4], d[4]);
    cf.mul(a0_fourth, d4_squared)
}

fn left_features_counted(cf: &mut CounterField, a: &[u64; 3]) -> [u64; 15] {
    let values = [a[2], a[1], a[0]];
    let mut powers = [[1u64; 5]; 3];
    for k in 0..3 {
        for j in 1..5 {
            powers[k][j] = cf.mul(powers[k][j - 1], values[k]);
        }
    }
    let mut out = [0; 15];
    let mut index = 0;
    for i in (0..=4).rev() {
        for j in (0..=(4 - i)).rev() {
            let k = 4 - i - j;
            let uv = cf.mul(powers[0][i], powers[1][j]);
            out[index] = cf.mul(uv, powers[2][k]);
            index += 1;
        }
    }
    out
}

fn right_features_counted(
    cf: &mut CounterField,
    d: &[u64; 5],
    matrix: &[[i64; 15]; 15],
) -> [u64; 15] {
    let mut products = [0; 15];
    let mut index = 0;
    for i in 0..5 {
        for j in i..5 {
            products[index] = cf.mul(d[i], d[j]);
            index += 1;
        }
    }
    let mut out = [0; 15];
    for (i, row) in matrix.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            if c != 0 {
                let coefficient = cf.constant(c);
                let prod = cf.mul(coefficient, products[j]);
                out[i] = cf.add(out[i], prod);
            }
        }
    }
    out
}

fn split_value_counted(cf: &mut CounterField, left: &[u64; 15], right: &[u64; 15]) -> u64 {
    let mut out = 0;
    for i in 0..15 {
        let prod = cf.mul(left[i], right[i]);
        out = cf.add(out, prod);
    }
    out
}

fn insert_min(work: &mut Work, relations: &mut RelationMap, key: RelationKey, witness: Witness) {
    work.key_inserts += 1;
    relations
        .entry(key)
        .and_modify(|current| *current = (*current).min(witness))
        .or_insert(witness);
}

fn extract_signs(
    instance: &PublicInstance,
    cf: &mut CounterField,
    lifts: &BTreeMap<u64, [Point; 2]>,
    key: RelationKey,
    relations: &mut RelationMap,
) -> Result<(), String> {
    let target = Point::Affine(instance.target.0, instance.target.1);
    cf.work.key_lookups += 4;
    let left0 = lifts[&key[0]];
    let left1 = lifts[&key[1]];
    let right0 = lifts[&key[2]];
    let right1 = lifts[&key[3]];
    let mut found = false;
    for u in left0 {
        for v in left1 {
            for z in right0 {
                for w in right1 {
                    cf.work.sign_trials += 1;
                    let uv = point_add_counted(instance, cf, u, v);
                    let uvz = point_add_counted(instance, cf, uv, z);
                    let sum = point_add_counted(instance, cf, uvz, w);
                    if sum == target {
                        found = true;
                        insert_min(
                            &mut cf.work,
                            relations,
                            key,
                            [u.into_y(), v.into_y(), z.into_y(), w.into_y()],
                        );
                    }
                }
            }
        }
    }
    if found {
        Ok(())
    } else {
        Err(format!(
            "polynomial-zero cell {key:?} has no signed group witness"
        ))
    }
}

trait IntoY {
    fn into_y(self) -> u64;
}

impl IntoY for Point {
    fn into_y(self) -> u64 {
        match self {
            Point::Affine(_, y) => y,
            Point::Infinity => 0,
        }
    }
}

fn verify_output(
    instance: &PublicInstance,
    cf: &mut CounterField,
    relations: &RelationMap,
) -> Result<(), String> {
    let target = Point::Affine(instance.target.0, instance.target.1);
    for (key, witness) in relations {
        cf.work.relation_verifications += 1;
        let points = [
            Point::Affine(key[0], witness[0]),
            Point::Affine(key[1], witness[1]),
            Point::Affine(key[2], witness[2]),
            Point::Affine(key[3], witness[3]),
        ];
        let left = point_add_counted(instance, cf, points[0], points[1]);
        let right = point_add_counted(instance, cf, points[2], points[3]);
        let sum = point_add_counted(instance, cf, left, right);
        if sum != target {
            return Err(format!("relation verification failed for {key:?}"));
        }
    }
    cf.work.retained_relation_entries = relations.len() as u64;
    Ok(())
}

fn grid_evaluate(instance: &PublicInstance, arm: EvaluatorArm) -> Result<EvalOutput, String> {
    let mut cf = CounterField::new(instance.p);
    let lifts = prepare(instance, &mut cf)?;
    let mut relations = RelationMap::new();
    let errors = Vec::new();
    let pairs: Vec<(u64, u64)> = instance
        .base
        .iter()
        .enumerate()
        .flat_map(|(i, &x)| instance.base[i..].iter().map(move |&y| (x, y)))
        .collect();
    let mut left = BTreeMap::new();
    let mut right = BTreeMap::new();
    for &(x, y) in &pairs {
        let a = s3_coeffs_counted(&mut cf, instance, x, y);
        let features = if arm == EvaluatorArm::CpSplit {
            left_features_counted(&mut cf, &a)
        } else {
            [0; 15]
        };
        cf.work.key_inserts += 1;
        left.insert((x, y), (a, features));
    }
    for &z in &instance.base {
        for &w in &instance.base {
            let d = s4_coeffs_counted(&mut cf, instance, z, w);
            let features = if arm == EvaluatorArm::CpSplit {
                right_features_counted(&mut cf, &d, &SPLIT_MATRIX)
            } else {
                [0; 15]
            };
            cf.work.key_inserts += 1;
            right.insert((z, w), (d, features));
        }
    }
    for &(x, y) in &pairs {
        cf.work.key_lookups += 1;
        let &(a, left_features) = &left[&(x, y)];
        for &z in &instance.base {
            for &w in &instance.base {
                cf.work.key_lookups += 1;
                let &(d, right_features) = &right[&(z, w)];
                cf.work.grid_cells += 1;
                let value = if arm == EvaluatorArm::CpSplit {
                    split_value_counted(&mut cf, &left_features, &right_features)
                } else {
                    resultant_quadratic_quartic(&mut cf, &a, &d)
                };
                if value != 0 {
                    continue;
                }
                let gcd = cf.poly_gcd(&a, &d);
                let has_finite = gcd.len() > 1;
                let mut rational = false;
                for u in 0..instance.p {
                    cf.work.root_field_scans += 1;
                    if cf.poly_eval(&a, u) == 0 && cf.poly_eval(&d, u) == 0 {
                        rational = true;
                        break;
                    }
                }
                if has_finite {
                    cf.work.finite_inner_cells += 1;
                    if !rational {
                        cf.work.nonrational_inner_cells += 1;
                    }
                } else {
                    cf.work.identity_inner_cells += 1;
                }
                extract_signs(
                    instance,
                    &mut cf,
                    &lifts,
                    [x, y, z.min(w), z.max(w)],
                    &mut relations,
                )?;
            }
        }
    }
    verify_output(instance, &mut cf, &relations)?;
    cf.work.retained_field_elements = match arm {
        EvaluatorArm::CpSplit => {
            (pairs.len() * 18 + instance.base.len() * instance.base.len() * 20) as u64
        }
        EvaluatorArm::DirectGrid => {
            (pairs.len() * 3 + instance.base.len() * instance.base.len() * 5) as u64
        }
        _ => unreachable!(),
    };
    cf.work.retained_point_records = (instance.base.len() * 2) as u64;
    Ok(EvalOutput {
        relations,
        work: cf.work,
        complete: errors.is_empty(),
        errors,
    })
}

fn secant_evaluate(instance: &PublicInstance) -> Result<EvalOutput, String> {
    let mut cf = CounterField::new(instance.p);
    let lifts = prepare(instance, &mut cf)?;
    let mut points = Vec::new();
    for pair in lifts.values() {
        points.extend_from_slice(pair);
    }
    let target = Point::Affine(instance.target.0, instance.target.1);
    let mut buckets: BTreeMap<Point, Vec<[Point; 2]>> = BTreeMap::new();
    for (i, &u) in points.iter().enumerate() {
        for &v in &points[i..] {
            let sum = point_add_counted(instance, &mut cf, u, v);
            cf.work.key_inserts += 1;
            buckets.entry(sum).or_default().push([u, v]);
        }
    }
    let mut relations = RelationMap::new();
    for (&sum, left_pairs) in &buckets {
        let negative = point_neg_counted(&mut cf, sum);
        let complement = point_add_counted(instance, &mut cf, target, negative);
        cf.work.key_lookups += 1;
        let Some(right_pairs) = buckets.get(&complement) else {
            continue;
        };
        for left in left_pairs {
            for right in right_pairs {
                cf.work.candidate_pair_visits += 1;
                let mut l = *left;
                let mut r = *right;
                if l[0].x_coord() > l[1].x_coord() {
                    l.swap(0, 1);
                }
                if r[0].x_coord() > r[1].x_coord() {
                    r.swap(0, 1);
                }
                let key = [
                    l[0].x_coord(),
                    l[1].x_coord(),
                    r[0].x_coord(),
                    r[1].x_coord(),
                ];
                insert_min(
                    &mut cf.work,
                    &mut relations,
                    key,
                    [l[0].into_y(), l[1].into_y(), r[0].into_y(), r[1].into_y()],
                );
            }
        }
    }
    verify_output(instance, &mut cf, &relations)?;
    cf.work.retained_point_records = points.len() as u64;
    cf.work.retained_pair_records = buckets.values().map(Vec::len).sum::<usize>() as u64;
    cf.work.retained_bucket_keys = buckets.len() as u64;
    Ok(EvalOutput {
        relations,
        work: cf.work,
        complete: true,
        errors: Vec::new(),
    })
}

trait XCoord {
    fn x_coord(self) -> u64;
}

impl XCoord for Point {
    fn x_coord(self) -> u64 {
        match self {
            Point::Affine(x, _) => x,
            Point::Infinity => 0,
        }
    }
}

fn poly_collect(cf: &mut CounterField, terms: &[(Vec<u32>, u64)], n_vars: usize) -> Poly {
    let mut map: BTreeMap<Vec<u32>, u64> = BTreeMap::new();
    for (exponents, coefficient) in terms {
        debug_assert_eq!(exponents.len(), n_vars);
        cf.work.key_inserts += 1;
        let entry = map.entry(exponents.clone()).or_insert(0);
        *entry = cf.add(*entry, *coefficient);
    }
    map.into_iter().filter(|(_, c)| *c != 0).collect()
}

fn poly_zero(n_vars: usize) -> Poly {
    let _ = n_vars;
    Vec::new()
}

fn poly_constant(cf: &mut CounterField, value: u64, n_vars: usize) -> Poly {
    if value == 0 {
        poly_zero(n_vars)
    } else {
        let _ = cf;
        vec![(vec![0; n_vars], value)]
    }
}

fn poly_variable(cf: &mut CounterField, variable: usize, n_vars: usize) -> Poly {
    let _ = cf;
    let mut exponents = vec![0; n_vars];
    exponents[variable] = 1;
    vec![(exponents, 1)]
}

fn poly_add(cf: &mut CounterField, a: &Poly, b: &Poly, n_vars: usize) -> Poly {
    let mut terms = a.clone();
    terms.extend_from_slice(b);
    poly_collect(cf, &terms, n_vars)
}

fn poly_neg(cf: &mut CounterField, a: &Poly, n_vars: usize) -> Poly {
    let terms: Vec<(Vec<u32>, u64)> = a.iter().map(|(e, c)| (e.clone(), cf.neg(*c))).collect();
    poly_collect(cf, &terms, n_vars)
}

fn poly_sub(cf: &mut CounterField, a: &Poly, b: &Poly, n_vars: usize) -> Poly {
    let neg = poly_neg(cf, b, n_vars);
    poly_add(cf, a, &neg, n_vars)
}

fn poly_scale(cf: &mut CounterField, a: &Poly, scalar: u64, n_vars: usize) -> Poly {
    let terms: Vec<(Vec<u32>, u64)> = a
        .iter()
        .map(|(e, c)| (e.clone(), cf.mul(*c, scalar)))
        .collect();
    poly_collect(cf, &terms, n_vars)
}

fn poly_mul(cf: &mut CounterField, a: &Poly, b: &Poly, n_vars: usize) -> Poly {
    let mut terms = Vec::with_capacity(a.len() * b.len());
    for (ea, ca) in a {
        for (eb, cb) in b {
            let exponents: Vec<u32> = ea.iter().zip(eb).map(|(&x, &y)| x + y).collect();
            terms.push((exponents, cf.mul(*ca, *cb)));
        }
    }
    poly_collect(cf, &terms, n_vars)
}

fn s3_coeffs_poly(
    cf: &mut CounterField,
    instance: &PublicInstance,
    u: &Poly,
    v: &Poly,
) -> [Poly; 3] {
    let du = poly_sub(cf, u, v, 3);
    let c2 = poly_mul(cf, &du, &du, 3);
    let s = poly_add(cf, u, v, 3);
    let prod = poly_mul(cf, u, v, 3);
    let a = poly_constant(cf, instance.a, 3);
    let b = poly_constant(cf, instance.b, 3);
    let prod_a = poly_add(cf, &prod, &a, 3);
    let sp = poly_mul(cf, &s, &prod_a, 3);
    let two_b = poly_scale(cf, &b, 2, 3);
    let inner = poly_add(cf, &sp, &two_b, 3);
    let twice_inner = poly_scale(cf, &inner, 2, 3);
    let c1 = poly_neg(cf, &twice_inner, 3);
    let pm = poly_sub(cf, &prod, &a, 3);
    let pm2 = poly_mul(cf, &pm, &pm, 3);
    let four_b = poly_scale(cf, &b, 4, 3);
    let four_bs = poly_mul(cf, &four_b, &s, 3);
    let c0 = poly_sub(cf, &pm2, &four_bs, 3);
    [c0, c1, c2]
}

fn expanded_s4_poly(cf: &mut CounterField, instance: &PublicInstance) -> Poly {
    let z = poly_variable(cf, 0, 3);
    let u = poly_variable(cf, 2, 3);
    let w = poly_variable(cf, 1, 3);
    let t = poly_constant(cf, instance.target.0, 3);
    let a = s3_coeffs_poly(cf, instance, &z, &u);
    let b = s3_coeffs_poly(cf, instance, &w, &t);
    let a2b0 = poly_mul(cf, &a[2], &b[0], 3);
    let a0b2 = poly_mul(cf, &a[0], &b[2], 3);
    let d20 = poly_sub(cf, &a2b0, &a0b2, 3);
    let a2b1 = poly_mul(cf, &a[2], &b[1], 3);
    let a1b2 = poly_mul(cf, &a[1], &b[2], 3);
    let d21 = poly_sub(cf, &a2b1, &a1b2, 3);
    let a1b0 = poly_mul(cf, &a[1], &b[0], 3);
    let a0b1 = poly_mul(cf, &a[0], &b[1], 3);
    let d10 = poly_sub(cf, &a1b0, &a0b1, 3);
    let d20_squared = poly_mul(cf, &d20, &d20, 3);
    let d21d10 = poly_mul(cf, &d21, &d10, 3);
    poly_sub(cf, &d20_squared, &d21d10, 3)
}

fn extract_u_coefficients(cf: &mut CounterField, poly: &Poly) -> [Poly; 5] {
    let mut out: [Poly; 5] = std::array::from_fn(|_| Vec::new());
    for (exponents, coefficient) in poly {
        let degree = exponents[2] as usize;
        let reduced = vec![exponents[0], exponents[1]];
        out[degree] = poly_add(cf, &out[degree], &vec![(reduced, *coefficient)], 2);
    }
    out
}

fn expanded_s5_poly(cf: &mut CounterField, s4_expanded: &Poly, left: &[u64; 15]) -> (Poly, usize) {
    let d = extract_u_coefficients(cf, s4_expanded);
    let d_terms = d.iter().map(|poly| poly.len()).sum::<usize>();
    let mut products = Vec::new();
    for i in 0..5 {
        for j in i..5 {
            products.push(poly_mul(cf, &d[i], &d[j], 2));
        }
    }
    let product_terms = products.iter().map(|poly| poly.len()).sum::<usize>();
    let mut construction_peak = 0;
    let mut out = Vec::new();
    for (i, row) in SPLIT_MATRIX.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            if c == 0 {
                continue;
            }
            let matrix_coefficient = cf.constant(c);
            let coefficient = cf.mul(left[i], matrix_coefficient);
            let scaled = poly_scale(cf, &products[j], coefficient, 2);
            construction_peak =
                construction_peak.max(d_terms + product_terms + out.len() + scaled.len());
            out = poly_add(cf, &out, &scaled, 2);
            construction_peak =
                construction_peak.max(d_terms + product_terms + out.len() + scaled.len());
        }
    }
    (out, construction_peak)
}

fn poly_eval_values(cf: &mut CounterField, poly: &Poly, values: &[u64]) -> u64 {
    let mut out = 0;
    for (exponents, coefficient) in poly {
        let mut term = *coefficient;
        for (&exponent, &value) in exponents.iter().zip(values) {
            if exponent != 0 {
                let power = cf.pow(value, exponent as u64);
                term = cf.mul(term, power);
            }
        }
        out = cf.add(out, term);
    }
    out
}

fn membership_poly(cf: &mut CounterField, instance: &PublicInstance, variable: usize) -> Poly {
    let mut out = poly_constant(cf, 1, 2);
    for &x in &instance.base {
        let mut exponents = vec![0; 2];
        exponents[variable] = 1;
        let linear = vec![(vec![0; 2], cf.neg(x)), (exponents, 1)];
        out = poly_mul(cf, &out, &linear, 2);
    }
    out
}

fn expanded_f4_evaluate(instance: &PublicInstance) -> Result<EvalOutput, String> {
    let mut cf = CounterField::new(instance.p);
    let lifts = prepare(instance, &mut cf)?;
    let mut s4_expanded = expanded_s4_poly(&mut cf, instance);
    s4_expanded.sort_by(|a, b| a.0.cmp(&b.0));
    let membership_z = membership_poly(&mut cf, instance, 0);
    let membership_w = membership_poly(&mut cf, instance, 1);
    let mut relations = RelationMap::new();
    let mut errors = Vec::new();
    let mut complete = true;
    for (i, &x) in instance.base.iter().enumerate() {
        for &y in &instance.base[i..] {
            let a = s3_coeffs_counted(&mut cf, instance, x, y);
            let left = left_features_counted(&mut cf, &a);
            let (expanded, construction_payload) = expanded_s5_poly(&mut cf, &s4_expanded, &left);
            let input = [expanded.clone(), membership_z.clone(), membership_w.clone()];
            let ((report, normalized_terms), counts) = with_field_op_counting(|| {
                let normalized: Vec<Poly> = input
                    .iter()
                    .map(|poly| normalise(poly, instance.p, Ordering::Grevlex))
                    .collect();
                let normalized_terms = normalized.iter().map(|poly| poly.len()).sum::<usize>();
                let report = solve(
                    &normalized,
                    2,
                    instance.p,
                    &F4Options::new(Ordering::Grevlex, 12).with_budget(Duration::from_secs(5)),
                );
                (report, normalized_terms)
            });
            cf.work.add_f4_counts(counts);
            cf.work.f4_runs += report.f4_runs as u64;
            cf.work.f4_matrix_rows += report.max_rows as u64;
            cf.work.f4_max_rows = cf.work.f4_max_rows.max(report.max_rows);
            cf.work.f4_max_cols = cf.work.f4_max_cols.max(report.max_cols);
            let returned_candidates = match &report.verdict {
                Verdict::Solutions(roots) => roots.len() * 2,
                _ => 0,
            };
            match report.verdict {
                Verdict::Inconsistent => {}
                Verdict::Solutions(roots) => {
                    for root in roots {
                        cf.work.f4_candidates += 1;
                        let z = root[0];
                        let w = root[1];
                        let expanded_value = poly_eval_values(&mut cf, &expanded, &[z, w]);
                        let membership_z_value = poly_eval_values(&mut cf, &membership_z, &[z, w]);
                        let membership_w_value = poly_eval_values(&mut cf, &membership_w, &[z, w]);
                        let d = s4_coeffs_counted(&mut cf, instance, z, w);
                        let direct_value = resultant_quadratic_quartic(&mut cf, &a, &d);
                        if expanded_value != direct_value {
                            complete = false;
                            errors.push(format!(
                                "expanded/direct polynomial mismatch at ({x},{y},{z},{w}): expanded={expanded_value}, direct={direct_value}"
                            ));
                            continue;
                        }
                        if expanded_value != 0 || membership_z_value != 0 || membership_w_value != 0
                        {
                            cf.work.f4_candidate_rejections += 1;
                            continue;
                        }
                        extract_signs(
                            instance,
                            &mut cf,
                            &lifts,
                            [x, y, z.min(w), z.max(w)],
                            &mut relations,
                        )?;
                    }
                }
                Verdict::Undetermined => {
                    complete = false;
                    errors.push(format!("expanded F4 undetermined at left pair ({x},{y})"));
                }
            }
            if report.timed_out {
                complete = false;
                errors.push(format!("expanded F4 timed out at left pair ({x},{y})"));
            }
            let matrix_elements = cf.work.f4_max_rows.saturating_mul(cf.work.f4_max_cols);
            let solver_payload = expanded.len()
                + input.iter().map(|poly| poly.len()).sum::<usize>()
                + normalized_terms
                + report.max_basis_terms
                + returned_candidates
                + matrix_elements;
            let persistent = s4_expanded.len() + membership_z.len() + membership_w.len() + 15;
            cf.work
                .f4_pair_payloads
                .push(persistent + construction_payload.max(solver_payload));
        }
    }
    verify_output(instance, &mut cf, &relations)?;
    cf.work.retained_field_elements =
        cf.work.f4_pair_payloads.iter().max().copied().unwrap_or(0) as u64;
    cf.work.retained_point_records = (2 * instance.base.len()) as u64;
    Ok(EvalOutput {
        relations,
        work: cf.work,
        complete,
        errors,
    })
}

pub fn evaluate(instance: &PublicInstance, arm: EvaluatorArm) -> Result<EvalOutput, String> {
    match arm {
        EvaluatorArm::CpSplit | EvaluatorArm::DirectGrid => grid_evaluate(instance, arm),
        EvaluatorArm::SecantJoin => secant_evaluate(instance),
        EvaluatorArm::ExpandedF4 => expanded_f4_evaluate(instance),
    }
}

pub fn independent_group_replay(
    instance: &PublicInstance,
    relations: &RelationMap,
) -> Result<(), String> {
    let mut lifts = BTreeMap::new();
    for &x in &instance.base {
        let value = rhs(instance, x);
        let mut ordinate = None;
        for y in 0..=((instance.p - 1) / 2) {
            if mulmod(y, y, instance.p) == value {
                ordinate = Some(y);
                break;
            }
        }
        let y = ordinate.ok_or_else(|| format!("replay cannot lift {x}"))?;
        lifts.insert(x, [Point::Affine(x, y), Point::Affine(x, instance.p - y)]);
    }
    let modulus = BigUint::from(instance.p);
    let curve_a = FieldElement::new(BigUint::from(instance.a), modulus.clone());
    let to_ecc = |point: Point| match point {
        Point::Infinity => EccPoint::Infinity,
        Point::Affine(x, y) => EccPoint::Affine {
            x: FieldElement::new(BigUint::from(x), modulus.clone()),
            y: FieldElement::new(BigUint::from(y), modulus.clone()),
        },
    };
    let target = to_ecc(Point::Affine(instance.target.0, instance.target.1));
    for (&key, &expected) in relations {
        let mut valid = Vec::new();
        for u in lifts[&key[0]] {
            for v in lifts[&key[1]] {
                for z in lifts[&key[2]] {
                    for w in lifts[&key[3]] {
                        let left = to_ecc(u).add_vartime(&to_ecc(v), &curve_a);
                        let right = to_ecc(z).add_vartime(&to_ecc(w), &curve_a);
                        let sum = left.add_vartime(&right, &curve_a);
                        if sum == target {
                            valid.push([u.into_y(), v.into_y(), z.into_y(), w.into_y()]);
                        }
                    }
                }
            }
        }
        valid.sort();
        if valid.first() != Some(&expected) {
            return Err(format!("replay rejects relation {key:?}"));
        }
    }
    Ok(())
}

pub fn split_certificate(instance: &PublicInstance, mutate: bool) -> Result<(), String> {
    let mut cf = CounterField::new(instance.p);
    prepare(instance, &mut cf)?;
    let mut matrix = SPLIT_MATRIX;
    if mutate {
        matrix[0][0] = 0;
    }
    let mut disagreements = 0;
    for (i, &x) in instance.base.iter().enumerate() {
        for &y in &instance.base[i..] {
            let a = s3_coeffs_counted(&mut cf, instance, x, y);
            let left = left_features_counted(&mut cf, &a);
            for &z in &instance.base {
                for &w in &instance.base {
                    let d = s4_coeffs_counted(&mut cf, instance, z, w);
                    let right = right_features_counted(&mut cf, &d, &matrix);
                    let split = split_value_counted(&mut cf, &left, &right);
                    let direct = resultant_quadratic_quartic(&mut cf, &a, &d);
                    if split != direct {
                        disagreements += 1;
                    }
                }
            }
        }
    }
    if mutate {
        if disagreements == 0 {
            Err("mutated split was not detected".into())
        } else {
            Ok(())
        }
    } else if disagreements == 0 {
        Ok(())
    } else {
        Err(format!(
            "split certificate has {disagreements} disagreements"
        ))
    }
}

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

#[derive(Clone, Debug)]
pub struct FixtureCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

fn supported_fixture_order(p: u64, order: u64) -> bool {
    order != p && order != p + 1 && order > 3 && is_prime(order)
}

pub fn select_fixture_curve(p: u64, seed: u64) -> FixtureCurve {
    assert!(is_prime(p) && p > 7);
    let mut rng = SplitMix64::new(seed);
    loop {
        let a = 1 + rng.next_range(p - 1);
        let b = 1 + rng.next_range(p - 1);
        let instance = PublicInstance {
            p,
            a,
            b,
            base: vec![0],
            target: (0, 0),
        };
        let a3 = mulmod(mulmod(a, a, p), a, p);
        let b2 = mulmod(b, b, p);
        if addmod(mulmod(4, a3, p), mulmod(27, b2, p), p) == 0 {
            continue;
        }
        let mut order = 1;
        for x in 0..p {
            let value = rhs(&instance, x);
            let solutions = (0..p).filter(|&y| mulmod(y, y, p) == value).count() as u64;
            order += solutions;
        }
        if supported_fixture_order(p, order) {
            return FixtureCurve { p, a, b, order };
        }
    }
}

pub fn two_lift_abscissae(curve: &FixtureCurve) -> Vec<(u64, u64)> {
    let instance = PublicInstance {
        p: curve.p,
        a: curve.a,
        b: curve.b,
        base: vec![0],
        target: (0, 0),
    };
    let mut out = Vec::new();
    for x in 0..curve.p {
        let value = rhs(&instance, x);
        for y in 1..=((curve.p - 1) / 2) {
            if mulmod(y, y, curve.p) == value {
                out.push((x, y));
                break;
            }
        }
    }
    out
}

pub fn instance_from_curve(curve: &FixtureCurve, base_size: usize) -> PublicInstance {
    let points = two_lift_abscissae(curve);
    assert!(points.len() > base_size);
    PublicInstance {
        p: curve.p,
        a: curve.a,
        b: curve.b,
        base: points.iter().take(base_size).map(|v| v.0).collect(),
        target: points[points.len() - 1],
    }
}

pub fn development_instances() -> Vec<(String, PublicInstance)> {
    let mut out = Vec::new();
    for (a, b) in [(0, 5), (100, 45), (2, 11)] {
        let curve = FixtureCurve {
            p: 103,
            a,
            b,
            order: 97,
        };
        for size in [3, 5, 8] {
            out.push((
                format!("dev-p103-a{a}-B{size}"),
                instance_from_curve(&curve, size),
            ));
        }
    }
    out
}

pub fn held_out_instances(replicate: u64) -> Vec<(String, PublicInstance)> {
    assert!(replicate == 1 || replicate == 2);
    let master = 20_260_020u64;
    let mut out = Vec::new();
    for p in [101u64, 107] {
        let seed = master
            ^ 0xA5A5_5A5A_F0F0_0F0F
            ^ p.wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ replicate.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let curve = select_fixture_curve(p, seed);
        for size in [3, 5, 8] {
            out.push((
                format!("heldout-r{replicate}-p{p}-B{size}"),
                instance_from_curve(&curve, size),
            ));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn control_instance() -> PublicInstance {
        PublicInstance {
            p: 103,
            a: 0,
            b: 5,
            base: vec![2, 3, 19],
            target: (102, 2),
        }
    }

    #[test]
    fn map_operations_are_charged_and_f4_memory_includes_live_polynomials() {
        let instance = control_instance();
        let direct = evaluate(&instance, EvaluatorArm::DirectGrid).unwrap();
        assert!(direct.work.key_inserts >= 18);
        assert_eq!(direct.work.key_lookups, 88);
        let f4 = evaluate(&instance, EvaluatorArm::ExpandedF4).unwrap();
        assert!(f4.complete);
        assert!(f4.work.key_inserts > 0);
        assert!(f4.work.f4_solver_key_inserts > 0);
        assert_eq!(f4.work.f4_pair_payloads.len(), 6);
        let max_position = f4
            .work
            .f4_pair_payloads
            .iter()
            .position(|payload| payload == f4.work.f4_pair_payloads.iter().max().unwrap())
            .unwrap();
        assert!(max_position < f4.work.f4_pair_payloads.len() - 1);
        assert_eq!(
            f4.work.retained_field_elements as usize,
            *f4.work.f4_pair_payloads.iter().max().unwrap()
        );
        assert_eq!(
            f4.work.charged_work(),
            f4.work.field_adds
                + f4.work.field_muls
                + f4.work.field_inversions
                + f4.work.key_inserts
                + f4.work.key_lookups
                + f4.work.candidate_pair_visits
        );
        assert!(f4.work.logical_retained_bytes() > 1_000);
    }

    #[test]
    fn construction_memory_includes_out_and_scaled_polynomials() {
        let instance = control_instance();
        let mut cf = CounterField::new(instance.p);
        let s4 = expanded_s4_poly(&mut cf, &instance);
        let a = s3_coeffs_counted(&mut cf, &instance, 2, 2);
        let left = left_features_counted(&mut cf, &a);
        let (expanded, construction) = expanded_s5_poly(&mut cf, &s4, &left);
        let d = extract_u_coefficients(&mut cf, &s4);
        let d_terms = d.iter().map(|poly| poly.len()).sum::<usize>();
        let mut products = Vec::new();
        for i in 0..5 {
            for j in i..5 {
                products.push(poly_mul(&mut cf, &d[i], &d[j], 2));
            }
        }
        let product_terms = products.iter().map(|poly| poly.len()).sum::<usize>();
        assert!(construction > d_terms + product_terms);
        assert!(construction >= d_terms + product_terms + expanded.len());
    }

    #[test]
    fn supersingular_order_is_rejected() {
        assert!(!supported_fixture_order(101, 102));
        assert!(supported_fixture_order(101, 97));
    }

    #[test]
    fn published_padded_resultant_vectors_match() {
        let instance = control_instance();
        let mut cf = CounterField::new(instance.p);
        let a = s3_coeffs_counted(&mut cf, &instance, 2, 3);
        let d = s4_coeffs_counted(&mut cf, &instance, 2, 2);
        assert_eq!(d, [3, 17, 66, 93, 41]);
        let left = left_features_counted(&mut cf, &a);
        let right = right_features_counted(&mut cf, &d, &SPLIT_MATRIX);
        assert_eq!(
            split_value_counted(&mut cf, &left, &right),
            48,
            "a={a:?} left={left:?} right={right:?}"
        );
        assert_eq!(resultant_quadratic_quartic(&mut cf, &a, &d), 48);
        let d_zero = s4_coeffs_counted(&mut cf, &instance, 19, 19);
        assert_eq!(d_zero, [26, 23, 36, 4, 68]);
        let right_zero = right_features_counted(&mut cf, &d_zero, &SPLIT_MATRIX);
        assert_eq!(split_value_counted(&mut cf, &left, &right_zero), 0);
        assert_eq!(resultant_quadratic_quartic(&mut cf, &a, &d_zero), 0);
    }

    #[test]
    fn resultant_quadratic_quartic_has_known_values() {
        let mut cf = CounterField::new(103);
        assert_eq!(
            resultant_quadratic_quartic(&mut cf, &[0, 1, 0], &[102, 0, 0, 0, 1]),
            102
        );
        assert_eq!(
            resultant_quadratic_quartic(&mut cf, &[1, 0, 1], &[1, 0, 0, 0, 1]),
            4
        );
    }

    #[test]
    fn exact_split_and_secant_match_on_f103_b3() {
        let instance = control_instance();
        split_certificate(&instance, false).unwrap();
        let direct = evaluate(&instance, EvaluatorArm::DirectGrid).unwrap();
        let cp = evaluate(&instance, EvaluatorArm::CpSplit).unwrap();
        let secant = evaluate(&instance, EvaluatorArm::SecantJoin).unwrap();
        assert_eq!(
            direct.relations.len(),
            4,
            "instance={instance:?} direct_work={:?} secant_relations={:?}",
            direct.work,
            secant.relations
        );
        assert_eq!(cp.relations, direct.relations);
        assert_eq!(secant.relations, direct.relations);
        assert_eq!(cp.work.grid_cells, direct.work.grid_cells);
        assert_eq!(secant.work.grid_cells, 0);
        independent_group_replay(&instance, &direct.relations).unwrap();
    }

    #[test]
    fn expanded_polynomial_matches_direct_grid() {
        let instance = control_instance();
        let mut cf = CounterField::new(instance.p);
        let s4 = expanded_s4_poly(&mut cf, &instance);
        for (i, &x) in instance.base.iter().enumerate() {
            for &y in &instance.base[i..] {
                let a = s3_coeffs_counted(&mut cf, &instance, x, y);
                let left = left_features_counted(&mut cf, &a);
                let (expanded, _) = expanded_s5_poly(&mut cf, &s4, &left);
                for &z in &instance.base {
                    for &w in &instance.base {
                        let got = poly_eval_values(&mut cf, &expanded, &[z, w]);
                        let d = s4_coeffs_counted(&mut cf, &instance, z, w);
                        let want = resultant_quadratic_quartic(&mut cf, &a, &d);
                        assert_eq!(got, want, "expanded mismatch at ({x},{y},{z},{w})");
                    }
                }
            }
        }
    }

    #[test]
    fn expanded_f4_matches_or_reports_censored_cells() {
        let instance = control_instance();
        let direct = evaluate(&instance, EvaluatorArm::DirectGrid).unwrap();
        let f4 = evaluate(&instance, EvaluatorArm::ExpandedF4).unwrap();
        if f4.complete {
            assert_eq!(f4.relations, direct.relations);
        } else {
            assert!(!f4.errors.is_empty());
        }
    }

    #[test]
    fn planted_relation_and_mutated_controls_are_decided() {
        let instance = control_instance();
        let direct = evaluate(&instance, EvaluatorArm::DirectGrid).unwrap();
        let (&key, &witness) = direct.relations.iter().next().unwrap();
        let points = [
            Point::Affine(key[0], witness[0]),
            Point::Affine(key[1], witness[1]),
            Point::Affine(key[2], witness[2]),
            Point::Affine(key[3], witness[3]),
        ];
        let target = point_add_uncharged(
            &instance,
            point_add_uncharged(&instance, points[0], points[1]),
            point_add_uncharged(&instance, points[2], points[3]),
        );
        let Point::Affine(tx, ty) = target else {
            panic!("planted target is infinity")
        };
        let planted = PublicInstance {
            target: (tx, ty),
            ..instance.clone()
        };
        for arm in EvaluatorArm::ALL {
            let output = evaluate(&planted, arm).unwrap();
            if arm == EvaluatorArm::ExpandedF4 && !output.complete {
                assert!(!output.errors.is_empty());
                continue;
            }
            assert!(output.relations.contains_key(&key), "{}", arm.name());
        }
        split_certificate(&planted, true).unwrap();
        let mut mutated = direct.relations.clone();
        mutated
            .entry(key)
            .and_modify(|w| w[0] = (w[0] + 1) % instance.p);
        assert!(independent_group_replay(&instance, &mutated).is_err());
        let off_curve = PublicInstance {
            target: (instance.target.0, (instance.target.1 + 1) % instance.p),
            ..instance.clone()
        };
        for arm in EvaluatorArm::ALL {
            assert!(evaluate(&off_curve, arm).is_err());
        }
        let wrong_field = PublicInstance { p: 104, ..instance };
        assert!(evaluate(&wrong_field, EvaluatorArm::CpSplit).is_err());
    }
}
