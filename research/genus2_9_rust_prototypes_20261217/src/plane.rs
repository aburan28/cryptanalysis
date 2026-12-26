//! Exact projective evaluations and line sections on bounded plane models.
//! A scan of rational singular points is not a geometric smoothness proof.

use std::collections::BTreeMap;

use crate::{field::Fp, polynomial::Poly};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Point(pub u64, pub u64, pub u64);

#[derive(Clone, Debug)]
pub struct PlaneCurve {
    pub field: Fp,
    pub degree: usize,
    pub terms: Vec<(usize, usize, usize, u64)>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NodeCheck {
    pub ordinary: bool,
    pub split: bool,
}

fn add_poly(a: &Poly, b: &Poly, f: Fp) -> Poly {
    let mut c = vec![0; a.coeffs.len().max(b.coeffs.len())];
    for (i, &v) in a.coeffs.iter().enumerate() {
        c[i] = f.add(c[i], v);
    }
    for (i, &v) in b.coeffs.iter().enumerate() {
        c[i] = f.add(c[i], v);
    }
    Poly::new(f, c)
}

fn scale_poly(a: &Poly, scale: u64, f: Fp) -> Poly {
    Poly::new(f, a.coeffs.iter().map(|&c| f.mul(c, scale)).collect())
}

fn pow_poly(a: &Poly, n: usize, f: Fp) -> Poly {
    let mut out = Poly::new(f, vec![1]);
    for _ in 0..n {
        out = out.mul(a, f);
    }
    out
}

impl PlaneCurve {
    pub fn new(
        field: Fp,
        degree: usize,
        terms: Vec<(usize, usize, usize, u64)>,
    ) -> Result<Self, &'static str> {
        if degree < 2 || degree > 6 || terms.is_empty() {
            return Err("plane fixture degree must be 2..6");
        }
        if terms.iter().any(|&(i, j, k, _)| i + j + k != degree) {
            return Err("nonhomogeneous plane form");
        }
        Ok(Self {
            field,
            degree,
            terms,
        })
    }

    pub fn fermat(field: Fp, degree: usize) -> Self {
        Self::new(
            field,
            degree,
            vec![(degree, 0, 0, 1), (0, degree, 0, 1), (0, 0, degree, 1)],
        )
        .unwrap()
    }

    pub fn evaluate(&self, Point(x, y, z): Point) -> u64 {
        let f = self.field;
        self.terms.iter().fold(0, |sum, &(i, j, k, c)| {
            f.add(
                sum,
                f.mul(c, f.mul(f.pow(x, i), f.mul(f.pow(y, j), f.pow(z, k)))),
            )
        })
    }

    pub fn gradient(&self, Point(x, y, z): Point) -> [u64; 3] {
        let f = self.field;
        let mut out = [0; 3];
        for &(i, j, k, c) in &self.terms {
            if i > 0 {
                out[0] = f.add(
                    out[0],
                    f.mul(
                        f.mul(c, i as u64),
                        f.mul(f.pow(x, i - 1), f.mul(f.pow(y, j), f.pow(z, k))),
                    ),
                );
            }
            if j > 0 {
                out[1] = f.add(
                    out[1],
                    f.mul(
                        f.mul(c, j as u64),
                        f.mul(f.pow(x, i), f.mul(f.pow(y, j - 1), f.pow(z, k))),
                    ),
                );
            }
            if k > 0 {
                out[2] = f.add(
                    out[2],
                    f.mul(
                        f.mul(c, k as u64),
                        f.mul(f.pow(x, i), f.mul(f.pow(y, j), f.pow(z, k - 1))),
                    ),
                );
            }
        }
        out
    }

    pub fn rational_singularities(&self) -> Vec<Point> {
        let p = self.field.order();
        let mut out = Vec::new();
        for x in 0..p {
            for y in 0..p {
                let pt = Point(x, y, 1);
                if self.evaluate(pt) == 0 && self.gradient(pt) == [0; 3] {
                    out.push(pt);
                }
            }
        }
        for y in 0..p {
            let pt = Point(1, y, 0);
            if self.evaluate(pt) == 0 && self.gradient(pt) == [0; 3] {
                out.push(pt);
            }
        }
        let pt = Point(0, 1, 0);
        if self.evaluate(pt) == 0 && self.gradient(pt) == [0; 3] {
            out.push(pt);
        }
        out
    }

    /// F(P + tQ), as a univariate polynomial in t.
    pub fn line_section(&self, p: Point, q: Point) -> Poly {
        let f = self.field;
        let xs = Poly::new(f, vec![p.0, q.0]);
        let ys = Poly::new(f, vec![p.1, q.1]);
        let zs = Poly::new(f, vec![p.2, q.2]);
        let mut sum = Poly::new(f, vec![]);
        for &(i, j, k, c) in &self.terms {
            let term = pow_poly(&xs, i, f)
                .mul(&pow_poly(&ys, j, f), f)
                .mul(&pow_poly(&zs, k, f), f);
            sum = add_poly(&sum, &scale_poly(&term, c, f), f);
        }
        sum
    }

    /// Same sections, with each line's coordinate powers reused across terms.
    pub fn line_sections_cached(&self, lines: &[(Point, Point)]) -> Vec<Poly> {
        let f = self.field;
        lines
            .iter()
            .map(|&(p, q)| {
                let coords = [(p.0, q.0), (p.1, q.1), (p.2, q.2)];
                let powers: Vec<Vec<Poly>> = coords
                    .iter()
                    .map(|&(a, b)| {
                        let base = Poly::new(f, vec![a, b]);
                        let mut out = vec![Poly::new(f, vec![1])];
                        for i in 1..=self.degree {
                            out.push(out[i - 1].mul(&base, f));
                        }
                        out
                    })
                    .collect();
                let mut sum = Poly::new(f, vec![]);
                for &(i, j, k, c) in &self.terms {
                    let term = powers[0][i].mul(&powers[1][j], f).mul(&powers[2][k], f);
                    sum = add_poly(&sum, &scale_poly(&term, c, f), f);
                }
                sum
            })
            .collect()
    }

    pub fn affine_node_check(&self, x: u64, y: u64) -> NodeCheck {
        let f = self.field;
        let p = Point(x, y, 1);
        if self.evaluate(p) != 0 || self.gradient(p) != [0; 3] {
            return NodeCheck {
                ordinary: false,
                split: false,
            };
        }
        let a = self
            .line_section(p, Point(1, 0, 0))
            .coeffs
            .get(2)
            .copied()
            .unwrap_or(0);
        let c = self
            .line_section(p, Point(0, 1, 0))
            .coeffs
            .get(2)
            .copied()
            .unwrap_or(0);
        let both = self
            .line_section(p, Point(1, 1, 0))
            .coeffs
            .get(2)
            .copied()
            .unwrap_or(0);
        let b = f.sub(f.sub(both, a), c);
        let discriminant = f.sub(f.mul(b, b), f.mul(4, f.mul(a, c)));
        NodeCheck {
            ordinary: discriminant != 0,
            split: discriminant != 0 && f.pow(discriminant, ((f.order() - 1) / 2) as usize) == 1,
        }
    }

    /// The section has a forced double zero at a node. Return the residual
    /// binary section after removing that exact local multiplicity.
    pub fn node_pencil(&self, node_x: u64) -> Result<Vec<Poly>, &'static str> {
        if !self.affine_node_check(node_x, 0).ordinary {
            return Err("pencil center is not an ordinary rational node");
        }
        let mut residuals = Vec::new();
        for slope in 0..self.field.order() {
            let section = self.line_section(Point(node_x, 0, 1), Point(1, slope, 0));
            if section.coeffs.first().copied().unwrap_or(0) != 0
                || section.coeffs.get(1).copied().unwrap_or(0) != 0
            {
                return Err("node multiplicity check failed");
            }
            residuals.push(Poly::new(
                self.field,
                section.coeffs.get(2..).unwrap_or(&[]).to_vec(),
            ));
        }
        let section = self.line_section(Point(node_x, 0, 1), Point(0, 1, 0));
        if section.coeffs.first().copied().unwrap_or(0) != 0
            || section.coeffs.get(1).copied().unwrap_or(0) != 0
        {
            return Err("vertical node multiplicity check failed");
        }
        residuals.push(Poly::new(
            self.field,
            section.coeffs.get(2..).unwrap_or(&[]).to_vec(),
        ));
        Ok(residuals)
    }
}

pub fn arithmetic_genus(degree: usize) -> usize {
    (degree - 1) * (degree - 2) / 2
}

/// Deterministically search public, bounded models with prescribed split
/// rational ordinary nodes at (0,0), (1,0), ... . The scan does not rule out
/// singularities over extension fields or certify irreducibility.
pub fn node_fixture(degree: usize, nodes: usize, field: Fp) -> Result<PlaneCurve, &'static str> {
    if !(degree == 5 || degree == 6)
        || nodes == 0
        || nodes > 3
        || 2 * nodes > degree
        || field.order() < 7
    {
        return Err("unsupported nodal fixture");
    }
    let mut p = Poly::new(field, vec![1]);
    for root in 0..nodes {
        p = p.mul(&Poly::new(field, vec![field.sub(0, root as u64), 1]), field);
    }
    let pp = p.mul(&p, field);
    for seed in 1..=4096u64 {
        let mut state = seed;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 32) % field.order()
        };
        let mut terms = BTreeMap::<(usize, usize, usize), u64>::new();
        let mut add = |x: usize, y: usize, v: u64| {
            let k = degree - x - y;
            let entry = terms.entry((x, y, k)).or_insert(0);
            *entry = field.add(*entry, v);
        };
        // P(x)^2 C(x,y)
        for cx in 0..=degree - 2 * nodes {
            for cy in 0..=degree - 2 * nodes - cx {
                let c = if cx == 0 && cy == 0 { 1 } else { next() };
                for (i, &a) in pp.coeffs.iter().enumerate() {
                    add(i + cx, cy, field.mul(a, c));
                }
            }
        }
        // y P(x) B(x,y)
        for bx in 0..=degree - nodes - 1 {
            for by in 0..=degree - nodes - 1 - bx {
                let c = next();
                for (i, &a) in p.coeffs.iter().enumerate() {
                    add(i + bx, 1 + by, field.mul(a, c));
                }
            }
        }
        // y^2 A(x,y), including a nonzero y^degree term.
        for ax in 0..=degree - 2 {
            for ay in 0..=degree - 2 - ax {
                let c = if ax == 0 && ay == degree - 2 {
                    1
                } else {
                    next()
                };
                add(ax, 2 + ay, c);
            }
        }
        let curve = PlaneCurve::new(
            field,
            degree,
            terms
                .into_iter()
                .filter_map(|((i, j, k), c)| (c != 0).then_some((i, j, k, c)))
                .collect(),
        )?;
        let singular = curve.rational_singularities();
        let expected: Vec<_> = (0..nodes).map(|x| Point(x as u64, 0, 1)).collect();
        if singular == expected
            && expected
                .iter()
                .all(|&Point(x, y, _)| curve.affine_node_check(x, y).split)
        {
            return Ok(curve);
        }
    }
    Err("fixture search exhausted")
}

/// A split quadric Q = X0 X3 - X1 X2 has a ruling with fibers
/// (u,v,a u,a v). Restrict the sample cubic sum(X_i^3) to a fiber.
pub fn split_quadric_ruling_cubic(field: Fp, a: u64) -> Poly {
    let coefficient = field.add(1, field.pow(a, 3));
    Poly::new(field, vec![coefficient, 0, 0, coefficient])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fermat_sections_and_cached_path_agree() {
        let f = Fp::new(7).unwrap();
        let curve = PlaneCurve::fermat(f, 4);
        assert!(curve.rational_singularities().is_empty());
        let lines = [
            (Point(0, 1, 1), Point(1, 0, 0)),
            (Point(1, 1, 1), Point(0, 1, 0)),
        ];
        let cached = curve.line_sections_cached(&lines);
        for (line, section) in lines.iter().zip(cached) {
            assert_eq!(curve.line_section(line.0, line.1), section);
        }
    }

    #[test]
    fn nodal_ladder_has_expected_rational_screen() {
        let f = Fp::new(7).unwrap();
        for (degree, nodes) in [(5, 1), (5, 2), (6, 1), (6, 2), (6, 3)] {
            let curve = node_fixture(degree, nodes, f).unwrap();
            assert_eq!(
                arithmetic_genus(degree) - nodes,
                if degree == 5 { 6 - nodes } else { 10 - nodes }
            );
            assert_eq!(curve.rational_singularities().len(), nodes);
            for x in 0..nodes {
                assert!(curve.affine_node_check(x as u64, 0).split);
                assert_eq!(curve.node_pencil(x as u64).unwrap().len(), 8);
            }
        }
    }
}
