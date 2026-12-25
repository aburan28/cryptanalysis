use std::collections::{HashMap, HashSet};

use serde::{Deserialize, Serialize};

use super::dense_2lp_relations::cap_guard;
use super::quasilinear_relations::{
    build_disjoint_pool, CountedCurve, FactorBase, Work, WorkCapExceeded,
};
use super::residual_walk::Pt;

#[derive(Clone, Debug)]
pub struct StructuredPool {
    pub points: Vec<Pt>,
    pub t: Pt,
    pub h: Pt,
    pub m1: usize,
    pub m2: usize,
    pub retries: usize,
}

impl StructuredPool {
    pub fn from_generators(t: Pt, h: Pt, length: usize) -> Self {
        let m1 = length / 2;
        let m2 = length - m1;
        Self {
            points: Vec::new(),
            t,
            h,
            m1,
            m2,
            retries: 0,
        }
    }

    pub fn materialize(mut self, curve: &CountedCurve) -> Self {
        self.points = (1..=self.m1)
            .map(|a| curve.mul_point(&self.t, a as u64))
            .chain((1..=self.m2).map(|b| curve.mul_point(&self.h, b as u64)))
            .collect();
        self
    }

    pub fn natural(
        curve: &CountedCurve,
        base: &FactorBase,
        length: usize,
    ) -> Option<(Self, FactorBase)> {
        let candidates = build_disjoint_pool(curve, base, 10)?;
        let mut retries = 0;
        for (i, &t) in candidates.points.iter().enumerate() {
            for &h in candidates.points.iter().skip(i + 1) {
                retries += 1;
                curve.work.filter();
                if t == h || t == curve.neg(&h) {
                    continue;
                }
                let pool = Self::from_generators(t, h, length).materialize(curve);
                let mut xs = HashSet::new();
                let mut valid = true;
                for point in &pool.points {
                    curve.work.hash();
                    curve.work.probe();
                    if point.inf
                        || point.y == 0
                        || base.lookup_x(curve, point.x).is_some()
                        || !xs.insert(point.x)
                    {
                        valid = false;
                        break;
                    }
                }
                if !valid {
                    continue;
                }
                let mut pool = pool;
                pool.retries = retries;
                let factor_base = FactorBase::from_points(curve, pool.points.clone())?;
                return Some((pool, factor_base));
            }
        }
        None
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct StructuredWitness {
    pub u: usize,
    pub su: i64,
    pub v: usize,
    pub sv: i64,
}

impl StructuredWitness {
    pub fn point(&self, curve: &CountedCurve, pool: &StructuredPool) -> Pt {
        let left = curve.mul_signed(&pool.points[self.u], self.su);
        let right = curve.mul_signed(&pool.points[self.v], self.sv);
        curve.add_point(&left, &right)
    }
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct ReporterPreflight {
    pub s: usize,
    pub q0: usize,
    pub m: usize,
    pub g: usize,
    pub bx: i64,
    pub by: i64,
    pub x_bound: i64,
    pub y_bound: i64,
}

impl ReporterPreflight {
    pub fn new(length: usize) -> Self {
        let q0 = coefficient_count(length / 2, length - length / 2);
        let side = (q0 as f64).sqrt().sqrt().ceil().max(1.0) as i64;
        Self::with_dimensions(length, side, side)
    }

    pub fn with_dimensions(length: usize, bx: i64, by: i64) -> Self {
        let m1 = length / 2;
        let m2 = length - m1;
        let x_bound = (2 * m1).saturating_sub(1).max(1) as i64;
        let y_bound = (2 * m2).saturating_sub(1).max(1) as i64;
        let nx = floor_div(x_bound, bx) - floor_div(-x_bound, bx) + 1;
        let ny = floor_div(y_bound, by) - floor_div(-y_bound, by) + 1;
        Self {
            s: 2 * length.saturating_mul(length.saturating_sub(1)),
            q0: coefficient_count(m1, m2),
            m: (bx * by) as usize,
            g: (nx * ny) as usize,
            bx,
            by,
            x_bound,
            y_bound,
        }
    }
}

fn lane_coefficient_count(m: usize) -> usize {
    match m {
        0 | 1 => 0,
        2 => 4,
        _ => 4 * m - 2,
    }
}

fn coefficient_count(m1: usize, m2: usize) -> usize {
    4 * m1 * m2 + lane_coefficient_count(m1) + lane_coefficient_count(m2)
}

fn floor_div(value: i64, divisor: i64) -> i64 {
    value.div_euclid(divisor)
}

fn sign(value: i64) -> i64 {
    if value < 0 {
        -1
    } else {
        1
    }
}

pub fn witnesses_for_vector(
    pool: &StructuredPool,
    x: i64,
    y: i64,
    work: &Work,
) -> Vec<StructuredWitness> {
    let mut output = Vec::new();
    let ax = x.unsigned_abs() as usize;
    let ay = y.unsigned_abs() as usize;
    if ax > 0 && ay > 0 && ax <= pool.m1 && ay <= pool.m2 {
        work.graph();
        output.push(StructuredWitness {
            u: ax - 1,
            su: sign(x),
            v: pool.m1 + ay - 1,
            sv: sign(y),
        });
        return output;
    }
    if y == 0 && x != 0 {
        for a in 1..=pool.m1 {
            for b in a + 1..=pool.m1 {
                for su in [-1, 1] {
                    for sv in [-1, 1] {
                        work.filter();
                        if su * a as i64 + sv * b as i64 == x {
                            work.graph();
                            output.push(StructuredWitness {
                                u: a - 1,
                                su,
                                v: b - 1,
                                sv,
                            });
                        }
                    }
                }
            }
        }
    }
    if x == 0 && y != 0 {
        for a in 1..=pool.m2 {
            for b in a + 1..=pool.m2 {
                for su in [-1, 1] {
                    for sv in [-1, 1] {
                        work.filter();
                        if su * a as i64 + sv * b as i64 == y {
                            work.graph();
                            output.push(StructuredWitness {
                                u: pool.m1 + a - 1,
                                su,
                                v: pool.m1 + b - 1,
                                sv,
                            });
                        }
                    }
                }
            }
        }
    }
    output.sort_unstable();
    output
}

#[derive(Debug)]
pub struct ExplicitReporter {
    table: HashMap<Pt, Vec<StructuredWitness>>,
    pub preflight: ReporterPreflight,
}

impl ExplicitReporter {
    pub fn build(curve: &CountedCurve, pool: &StructuredPool) -> Self {
        Self::build_capped(curve, pool, u64::MAX).expect("uncapped explicit reporter")
    }

    pub fn build_capped(
        curve: &CountedCurve,
        pool: &StructuredPool,
        cap: u64,
    ) -> Result<Self, WorkCapExceeded> {
        let mut table: HashMap<Pt, Vec<StructuredWitness>> = HashMap::new();
        for u in 0..pool.points.len() {
            for v in u + 1..pool.points.len() {
                for su in [-1, 1] {
                    for sv in [-1, 1] {
                        cap_guard(&curve.work, cap)?;
                        let witness = StructuredWitness { u, su, v, sv };
                        let point = witness.point(curve, pool);
                        curve.work.hash();
                        curve.work.probe();
                        table.entry(point).or_default().push(witness);
                        curve.work.graph();
                    }
                }
            }
        }
        Ok(Self {
            table,
            preflight: ReporterPreflight::new(pool.points.len()),
        })
    }

    pub fn report(&self, curve: &CountedCurve, residual: &Pt) -> Vec<StructuredWitness> {
        curve.work.hash();
        curve.work.probe();
        let mut output = self.table.get(residual).cloned().unwrap_or_default();
        for _ in &output {
            curve.work.graph();
        }
        output.sort_unstable();
        output
    }
}

#[derive(Debug)]
pub struct BsgsReporter {
    baby: HashMap<Pt, Vec<(i64, i64)>>,
    giants: Vec<(i64, i64, Pt)>,
    pub preflight: ReporterPreflight,
}

impl BsgsReporter {
    pub fn build(curve: &CountedCurve, pool: &StructuredPool) -> Self {
        Self::build_capped(curve, pool, u64::MAX).expect("uncapped BSGS reporter")
    }

    pub fn with_dimensions(curve: &CountedCurve, pool: &StructuredPool, bx: i64, by: i64) -> Self {
        Self::build_with_dimensions(curve, pool, bx, by, u64::MAX).expect("uncapped BSGS reporter")
    }

    pub fn build_capped(
        curve: &CountedCurve,
        pool: &StructuredPool,
        cap: u64,
    ) -> Result<Self, WorkCapExceeded> {
        let preflight = ReporterPreflight::new(pool.points.len());
        Self::build_with_dimensions(curve, pool, preflight.bx, preflight.by, cap)
    }

    fn build_with_dimensions(
        curve: &CountedCurve,
        pool: &StructuredPool,
        bx: i64,
        by: i64,
        cap: u64,
    ) -> Result<Self, WorkCapExceeded> {
        let preflight = ReporterPreflight::with_dimensions(pool.points.len(), bx, by);
        let mut baby: HashMap<Pt, Vec<(i64, i64)>> = HashMap::new();
        for x in 0..bx {
            for y in 0..by {
                cap_guard(&curve.work, cap)?;
                let left = curve.mul_point(&pool.t, x as u64);
                let right = curve.mul_point(&pool.h, y as u64);
                let point = curve.add_point(&left, &right);
                curve.work.hash();
                curve.work.probe();
                baby.entry(point).or_default().push((x, y));
            }
        }
        let mut giants = Vec::with_capacity(preflight.g);
        for i in floor_div(-preflight.x_bound, bx)..=floor_div(preflight.x_bound, bx) {
            for j in floor_div(-preflight.y_bound, by)..=floor_div(preflight.y_bound, by) {
                cap_guard(&curve.work, cap)?;
                let x = i * bx;
                let y = j * by;
                let left = curve.mul_signed(&pool.t, x);
                let right = curve.mul_signed(&pool.h, y);
                let point = curve.add_point(&left, &right);
                giants.push((x, y, point));
            }
        }
        Ok(Self {
            baby,
            giants,
            preflight,
        })
    }

    pub fn report(
        &self,
        curve: &CountedCurve,
        pool: &StructuredPool,
        residual: &Pt,
    ) -> Vec<StructuredWitness> {
        let mut output = Vec::new();
        for &(origin_x, origin_y, ref giant) in &self.giants {
            let translated = curve.sub_point(residual, giant);
            curve.work.hash();
            curve.work.probe();
            let Some(babies) = self.baby.get(&translated) else {
                continue;
            };
            for &(baby_x, baby_y) in babies {
                work_filter(curve);
                let witnesses =
                    witnesses_for_vector(pool, origin_x + baby_x, origin_y + baby_y, &curve.work);
                for witness in witnesses {
                    curve.work.graph();
                    output.push(witness);
                }
            }
        }
        output.sort_unstable();
        output
    }
}

fn work_filter(curve: &CountedCurve) {
    curve.work.filter();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::quasilinear_relations::{generate_instance, PublicInstance};

    fn check_reporters(pool: StructuredPool, dimensions: &[(i64, i64)]) {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let pool = pool.materialize(&public.curve);
        let explicit = ExplicitReporter::build(&public.curve, &pool);
        let mut residuals = Vec::new();
        for u in 0..pool.points.len() {
            for v in u + 1..pool.points.len() {
                for su in [-1, 1] {
                    for sv in [-1, 1] {
                        residuals
                            .push(StructuredWitness { u, su, v, sv }.point(&public.curve, &pool));
                    }
                }
            }
        }
        residuals.extend([Pt::INFINITY, public.curve.g, public.q]);
        for &(bx, by) in dimensions {
            let bsgs = BsgsReporter::with_dimensions(&public.curve, &pool, bx, by);
            for residual in &residuals {
                let expected = explicit.report(&public.curve, residual);
                let actual = bsgs.report(&public.curve, &pool, residual);
                assert_eq!(actual, expected);
                for witness in &actual {
                    assert_eq!(witness.point(&public.curve, &pool), *residual);
                }
            }
        }
    }

    #[test]
    fn exhaustive_tiny_odd_even_axes_identity_and_nondividing_boxes() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        for length in 2..=8 {
            check_reporters(
                StructuredPool::from_generators(public.curve.g, public.q, length),
                &[(1, 1), (2, 3), (3, 2), (4, 3)],
            );
        }
    }

    #[test]
    fn equal_opposite_and_colliding_generators_retain_every_witness() {
        let raw = generate_instance(12, 11);
        let public = PublicInstance::from_raw(&raw);
        let negative = public.curve.neg(&public.curve.g);
        for h in [public.curve.g, negative, public.q] {
            check_reporters(
                StructuredPool::from_generators(public.curve.g, h, 6),
                &[(2, 3), (3, 2)],
            );
        }
    }

    #[test]
    fn q0_matches_coefficient_vector_census() {
        for length in 2..=12 {
            let m1 = length / 2;
            let mut vectors = HashSet::new();
            for u in 0..length {
                for v in u + 1..length {
                    for su in [-1, 1] {
                        for sv in [-1, 1] {
                            let (x, y) = match (u < m1, v < m1) {
                                (true, true) => (su * (u as i64 + 1) + sv * (v as i64 + 1), 0),
                                (false, false) => (
                                    0,
                                    su * (u as i64 - m1 as i64 + 1)
                                        + sv * (v as i64 - m1 as i64 + 1),
                                ),
                                _ => (
                                    su * (u as i64 + 1),
                                    sv * (v as i64 - m1 as i64 + 1),
                                ),
                            };
                            vectors.insert((x, y));
                        }
                    }
                }
            }
            assert_eq!(ReporterPreflight::new(length).q0, vectors.len());
        }
    }

    #[test]
    fn preflight_has_subquadratic_storage_without_setup_enumeration() {
        for length in [10, 20, 40, 80] {
            let preflight = ReporterPreflight::new(length);
            assert!(preflight.m <= preflight.s / 2);
            assert!(preflight.m < preflight.q0);
            assert!(preflight.g < preflight.q0);
            assert_eq!(preflight.s, 2 * length * (length - 1));
        }
    }
}
