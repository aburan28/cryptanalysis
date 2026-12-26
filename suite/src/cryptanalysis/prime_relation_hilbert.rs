//! Exact relation-set rank screen for coordinate-level prime-field structure.
//!
//! This is a diagnostic for possible non-generic decomposition structure. A
//! rank difference is not an algorithm; a candidate must still be extracted as
//! an explicit polynomial and charged in a separate end-to-end protocol.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize)]
pub struct HilbertInstance {
    pub modulus: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Debug, Deserialize)]
pub struct HilbertConfig {
    pub base_size: usize,
    pub seed: u64,
    pub instances: Vec<HilbertInstance>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct DegreeRank {
    pub degree: usize,
    pub columns: usize,
    pub box_rank: usize,
    pub control_rank: usize,
    pub full_rank_bound: usize,
    pub full_minus_box: i64,
    pub control_minus_box: i64,
    pub control_is_full: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct RankSignal {
    pub degree: usize,
    pub full_minus_box: i64,
    pub control_minus_box: i64,
    pub explicit_polynomial_required: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct HilbertCell {
    pub modulus: u64,
    pub a: u64,
    pub b: u64,
    pub construction: String,
    pub base_x: Vec<u64>,
    pub relation_rows: usize,
    pub control_rows: usize,
    pub degrees: Vec<DegreeRank>,
    pub positive_control_pass: bool,
    pub signals: Vec<RankSignal>,
}

#[derive(Clone, Debug, Serialize)]
pub struct HilbertReport {
    pub schema: String,
    pub base_size: usize,
    pub seed: u64,
    pub cells: Vec<HilbertCell>,
    pub all_positive_controls_pass: bool,
    pub signal_count: usize,
    pub scope: String,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
}

impl Curve {
    fn reduce(&self, x: i128) -> u64 {
        x.rem_euclid(self.p as i128) as u64
    }

    fn add(&self, left: Point, right: Point) -> Result<Point, String> {
        match (left, right) {
            (Point::Infinity, point) | (point, Point::Infinity) => Ok(point),
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 && (y1 + y2) % self.p == 0 {
                    return Ok(Point::Infinity);
                }
                let slope = if x1 == x2 && y1 == y2 {
                    if y1 == 0 {
                        return Ok(Point::Infinity);
                    }
                    let numerator = self.reduce(3 * x1 as i128 * x1 as i128 + self.a as i128);
                    self.reduce(numerator as i128 * mod_inv(2 * y1 % self.p, self.p)? as i128)
                } else {
                    let numerator = self.reduce(y2 as i128 - y1 as i128);
                    let denominator = self.reduce(x2 as i128 - x1 as i128);
                    self.reduce(numerator as i128 * mod_inv(denominator, self.p)? as i128)
                };
                let x3 = self.reduce(slope as i128 * slope as i128 - x1 as i128 - x2 as i128);
                let y3 = self.reduce(
                    slope as i128 * self.reduce(x1 as i128 - x3 as i128) as i128 - y1 as i128,
                );
                Ok(Point::Affine(x3, y3))
            }
        }
    }

    fn negate(&self, point: Point) -> Point {
        match point {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    fn lift(&self, x: u64) -> Option<Point> {
        let x = x % self.p;
        let rhs = ((x as u128 * x as u128 % self.p as u128 * x as u128
            + self.a as u128 * x as u128
            + self.b as u128)
            % self.p as u128) as u64;
        for y in 0..self.p {
            if (y as u128 * y as u128 % self.p as u128) as u64 == rhs {
                let y = if y > self.p / 2 { self.p - y } else { y };
                return Some(Point::Affine(x, y));
            }
        }
        None
    }
}

#[derive(Clone)]
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
}

fn mod_pow(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut out = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            out = (out as u128 * a as u128 % p as u128) as u64;
        }
        a = (a as u128 * a as u128 % p as u128) as u64;
        e >>= 1;
    }
    out
}

fn mod_inv(a: u64, p: u64) -> Result<u64, String> {
    if a.is_multiple_of(p) {
        return Err("zero field denominator".into());
    }
    Ok(mod_pow(a, p - 2, p))
}

fn construct_base(
    curve: Curve,
    n: usize,
    construction: &str,
    seed: u64,
) -> Result<Vec<Point>, String> {
    let mut rng = Rng(seed);
    let mut seen = BTreeSet::new();
    let mut points = Vec::new();
    for candidate in 0..curve.p.saturating_mul(3) {
        let x = match construction {
            "interval" => candidate % curve.p,
            "quadratic" => ((candidate as u128 * candidate as u128 + 1) % curve.p as u128) as u64,
            "random" => rng.next() % curve.p,
            other => return Err(format!("unknown base construction {other}")),
        };
        if seen.contains(&x) {
            continue;
        }
        if let Some(point) = curve.lift(x) {
            seen.insert(x);
            points.push(point);
            if points.len() == n {
                return Ok(points);
            }
        }
    }
    Err(format!(
        "could not construct {n} distinct base points with {construction}"
    ))
}

fn relation_rows(curve: Curve, base: &[Point]) -> Result<Vec<[u64; 3]>, String> {
    let mut rows = Vec::new();
    for &left in base {
        for &right in base {
            for (negate_left, negate_right) in
                [(false, false), (false, true), (true, false), (true, true)]
            {
                let left = if negate_left {
                    curve.negate(left)
                } else {
                    left
                };
                let right = if negate_right {
                    curve.negate(right)
                } else {
                    right
                };
                if let Point::Affine(_, _) = left {
                    if let Point::Affine(_, _) = right {
                        if let Point::Affine(t, _) = curve.add(left, right)? {
                            let (Point::Affine(x, _), Point::Affine(y, _)) = (left, right) else {
                                unreachable!()
                            };
                            rows.push([x, y, t]);
                        }
                    }
                }
            }
        }
    }
    Ok(rows)
}

fn control_rows(curve: Curve, count: usize, seed: u64) -> Result<Vec<[u64; 3]>, String> {
    let mut rng = Rng(seed);
    let mut rows = Vec::with_capacity(count);
    while rows.len() < count {
        let left = loop {
            if let Some(point) = curve.lift(rng.next() % curve.p) {
                break point;
            }
        };
        let right = loop {
            if let Some(point) = curve.lift(rng.next() % curve.p) {
                break point;
            }
        };
        let left = if rng.next() & 1 == 1 {
            curve.negate(left)
        } else {
            left
        };
        let right = if rng.next() & 1 == 1 {
            curve.negate(right)
        } else {
            right
        };
        if let Point::Affine(t, _) = curve.add(left, right)? {
            let (Point::Affine(x, _), Point::Affine(y, _)) = (left, right) else {
                unreachable!()
            };
            rows.push([x, y, t]);
        }
    }
    Ok(rows)
}

fn monomials(max_degree: usize) -> Vec<[usize; 3]> {
    let mut out = Vec::new();
    for degree in 0..=max_degree {
        for i in 0..=degree {
            for j in 0..=degree - i {
                out.push([i, j, degree - i - j]);
            }
        }
    }
    out
}

fn evaluate(rows: &[[u64; 3]], monomials: &[[usize; 3]], p: u64) -> Vec<Vec<u64>> {
    rows.iter()
        .map(|row| {
            monomials
                .iter()
                .map(|powers| {
                    (0..3).fold(1u64, |value, axis| {
                        (value as u128 * mod_pow(row[axis], powers[axis] as u64, p) as u128
                            % p as u128) as u64
                    })
                })
                .collect()
        })
        .collect()
}

fn rank(matrix: &[Vec<u64>], columns: usize, p: u64) -> Result<usize, String> {
    let mut a: Vec<Vec<u64>> = matrix.iter().map(|row| row[..columns].to_vec()).collect();
    let mut rank = 0usize;
    for column in 0..columns {
        let pivot = (rank..a.len()).find(|&row| a[row][column] != 0);
        let Some(pivot) = pivot else { continue };
        a.swap(rank, pivot);
        let inverse = mod_inv(a[rank][column], p)?;
        for value in &mut a[rank][column..] {
            *value = (*value as u128 * inverse as u128 % p as u128) as u64;
        }
        for row in rank + 1..a.len() {
            let factor = a[row][column];
            if factor == 0 {
                continue;
            }
            let pivot_row = a[rank].clone();
            for col in column..columns {
                let product = (factor as u128 * pivot_row[col] as u128 % p as u128) as u64;
                a[row][col] = (a[row][col] + p - product) % p;
            }
        }
        rank += 1;
        if rank == a.len() {
            break;
        }
    }
    Ok(rank)
}

fn run_cell(
    instance: &HilbertInstance,
    construction: &str,
    n: usize,
    seed: u64,
) -> Result<HilbertCell, String> {
    let curve = Curve {
        p: instance.modulus,
        a: instance.a,
        b: instance.b,
    };
    if curve.p < 5 {
        return Err("modulus must be at least 5".into());
    }
    let base = construct_base(curve, n, construction, seed)?;
    let base_x = base
        .iter()
        .map(|point| match point {
            Point::Affine(x, _) => *x,
            Point::Infinity => unreachable!(),
        })
        .collect::<Vec<_>>();
    let box_rows = relation_rows(curve, &base)?;
    let controls = control_rows(curve, box_rows.len(), seed ^ 0xA5A5_A5A5_A5A5_A5A5)?;
    let monomials = monomials(n);
    let box_eval = evaluate(&box_rows, &monomials, curve.p);
    let control_eval = evaluate(&controls, &monomials, curve.p);
    let mut degrees = Vec::new();
    let mut signals = Vec::new();
    for degree in 1..=n {
        let columns = (degree + 3) * (degree + 2) * (degree + 1) / 6;
        let box_rank = rank(&box_eval, columns, curve.p)?;
        let control_rank = rank(&control_eval, columns, curve.p)?;
        let full_rank_bound = box_rows.len().min(columns);
        let full_minus_box = full_rank_bound as i64 - box_rank as i64;
        let control_minus_box = control_rank as i64 - box_rank as i64;
        if degree < n && full_minus_box > 0 && control_minus_box > 0 {
            signals.push(RankSignal {
                degree,
                full_minus_box,
                control_minus_box,
                explicit_polynomial_required: true,
            });
        }
        degrees.push(DegreeRank {
            degree,
            columns,
            box_rank,
            control_rank,
            full_rank_bound,
            full_minus_box,
            control_minus_box,
            control_is_full: control_rank == controls.len().min(columns),
        });
    }
    let last = degrees.last().ok_or("missing degree-N rank")?;
    let positive_control_pass = last.full_minus_box >= 2 && last.control_minus_box >= 2;
    Ok(HilbertCell {
        modulus: instance.modulus,
        a: instance.a,
        b: instance.b,
        construction: construction.to_string(),
        base_x,
        relation_rows: box_rows.len(),
        control_rows: controls.len(),
        degrees,
        positive_control_pass,
        signals,
    })
}

pub fn run_hilbert_screen(config: &HilbertConfig) -> Result<HilbertReport, String> {
    if config.base_size < 3 || config.instances.is_empty() {
        return Err("base_size >= 3 and at least one instance are required".into());
    }
    let mut cells = Vec::new();
    for instance in &config.instances {
        for (index, construction) in ["interval", "quadratic", "random"].iter().enumerate() {
            cells.push(run_cell(
                instance,
                construction,
                config.base_size,
                config.seed ^ ((index as u64) << 32),
            )?);
        }
    }
    let all_positive_controls_pass = cells.iter().all(|cell| cell.positive_control_pass);
    let signal_count = cells.iter().map(|cell| cell.signals.len()).sum();
    Ok(HilbertReport {
        schema: "prime-relation-hilbert/v1".into(),
        base_size: config.base_size,
        seed: config.seed,
        cells,
        all_positive_controls_pass,
        signal_count,
        scope: "bounded exact relation-rank diagnostic; rank signals require explicit polynomials and a separate E2E cost test".into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rank_detects_a_column_dependency() {
        let matrix = vec![vec![1, 2, 3], vec![2, 4, 6], vec![3, 5, 7]];
        assert_eq!(rank(&matrix, 3, 67).unwrap(), 2);
    }

    #[test]
    fn small_screen_has_membership_positive_controls() {
        let config = HilbertConfig {
            base_size: 4,
            seed: 20261220,
            instances: vec![HilbertInstance {
                modulus: 67,
                a: 3,
                b: 5,
            }],
        };
        let report = run_hilbert_screen(&config).unwrap();
        assert_eq!(report.cells.len(), 3);
        assert!(report.all_positive_controls_pass, "{report:?}");
        assert!(report
            .cells
            .iter()
            .all(|cell| cell.relation_rows == cell.control_rows));
        let replay = run_hilbert_screen(&config).unwrap();
        assert_eq!(
            serde_json::to_vec(&report).unwrap(),
            serde_json::to_vec(&replay).unwrap()
        );
    }
}
