//! Square-free Boolean polynomial (ANF) representation over F_2[v_0..v_{N-1}]/<v_i^2 + v_i>,
//! Weil descent of binary S_3 (m = 2 single & m = 3 chained), Galois Frobenius transport,
//! and invertible GL(l, F_2) linear change of basis.

use crate::gf2n::{Gf2n, Rng};

/// A Boolean polynomial represented as a sorted, deduplicated vector of monomial bitmasks (`u64`).
/// Supports up to 64 Boolean variables; bit `i` indicates variable `v_i`. Constant `1` is mask `0`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Anf(pub Vec<u64>);

impl Anf {
    pub fn zero() -> Self {
        Self(Vec::new())
    }

    pub fn one() -> Self {
        Self(vec![0u64])
    }

    pub fn var(v: usize) -> Self {
        assert!(v < 64);
        Self(vec![1u64 << v])
    }

    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    pub fn degree(&self) -> usize {
        self.0.iter().map(|m| m.count_ones() as usize).max().unwrap_or(0)
    }

    pub fn add(&self, other: &Self) -> Self {
        let a = &self.0;
        let b = &other.0;
        let mut out = Vec::with_capacity(a.len() + b.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < a.len() && j < b.len() {
            if a[i] < b[j] {
                out.push(a[i]);
                i += 1;
            } else if a[i] > b[j] {
                out.push(b[j]);
                j += 1;
            } else {
                i += 1;
                j += 1;
            }
        }
        out.extend_from_slice(&a[i..]);
        out.extend_from_slice(&b[j..]);
        Self(out)
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.0.is_empty() || other.0.is_empty() {
            return Self::zero();
        }
        let mut raw = Vec::with_capacity(self.0.len() * other.0.len());
        for &m1 in &self.0 {
            for &m2 in &other.0 {
                raw.push(m1 | m2);
            }
        }
        raw.sort_unstable();
        let mut out = Vec::with_capacity(raw.len());
        let mut i = 0usize;
        while i < raw.len() {
            let cur = raw[i];
            let mut cnt = 1usize;
            while i + cnt < raw.len() && raw[i + cnt] == cur {
                cnt += 1;
            }
            if cnt % 2 == 1 {
                out.push(cur);
            }
            i += cnt;
        }
        Self(out)
    }

    pub fn eval(&self, assign: u64) -> bool {
        let mut parity = false;
        for &m in &self.0 {
            if (m & assign) == m {
                parity = !parity;
            }
        }
        parity
    }
}

/// Element of GF(2^n) whose n coordinates are Boolean ANF polynomials.
#[derive(Clone, Debug)]
struct AnfVec {
    field: Gf2n,
    coords: Vec<Anf>,
}

impl AnfVec {
    fn from_const(field: Gf2n, val: u32) -> Self {
        let coords = (0..field.n)
            .map(|i| if (val >> i) & 1 == 1 { Anf::one() } else { Anf::zero() })
            .collect();
        Self { field, coords }
    }

    fn from_basis(field: Gf2n, var_offset: usize, basis: &[u32]) -> Self {
        let mut coords = vec![Anf::zero(); field.n];
        for (idx, &elem) in basis.iter().enumerate() {
            let v = Anf::var(var_offset + idx);
            for (bit, slot) in coords.iter_mut().enumerate() {
                if (elem >> bit) & 1 == 1 {
                    *slot = slot.add(&v);
                }
            }
        }
        Self { field, coords }
    }

    fn add(&self, other: &Self) -> Self {
        let coords = self
            .coords
            .iter()
            .zip(&other.coords)
            .map(|(a, b)| a.add(b))
            .collect();
        Self {
            field: self.field,
            coords,
        }
    }

    fn mul(&self, other: &Self) -> Self {
        let n = self.field.n;
        let mut prod = vec![Anf::zero(); 2 * n - 1];
        for i in 0..n {
            if self.coords[i].is_zero() {
                continue;
            }
            for j in 0..n {
                if other.coords[j].is_zero() {
                    continue;
                }
                let p = self.coords[i].mul(&other.coords[j]);
                prod[i + j] = prod[i + j].add(&p);
            }
        }
        let poly_mask = self.field.poly_mask;
        for k in (n..(2 * n - 1)).rev() {
            if prod[k].is_zero() {
                continue;
            }
            let high = prod[k].clone();
            let shift = k - n;
            for bit in 0..n {
                if (poly_mask >> bit) & 1 == 1 {
                    prod[shift + bit] = prod[shift + bit].add(&high);
                }
            }
        }
        prod.truncate(n);
        Self {
            field: self.field,
            coords: prod,
        }
    }

    fn sq(&self) -> Self {
        // In GF(2^n) over Boolean variables, (sum c_i t^i)^2 = sum c_i t^{2i}.
        let n = self.field.n;
        let mut prod = vec![Anf::zero(); 2 * n - 1];
        for i in 0..n {
            if !self.coords[i].is_zero() {
                prod[2 * i] = prod[2 * i].add(&self.coords[i]);
            }
        }
        let poly_mask = self.field.poly_mask;
        for k in (n..(2 * n - 1)).rev() {
            if prod[k].is_zero() {
                continue;
            }
            let high = prod[k].clone();
            let shift = k - n;
            for bit in 0..n {
                if (poly_mask >> bit) & 1 == 1 {
                    prod[shift + bit] = prod[shift + bit].add(&high);
                }
            }
        }
        prod.truncate(n);
        Self {
            field: self.field,
            coords: prod,
        }
    }
}

fn s3_vec(a: &AnfVec, c: &AnfVec, d: &AnfVec, b: &AnfVec) -> AnfVec {
    let ac = a.mul(c);
    let ad = a.mul(d);
    let cd = c.mul(d);
    let e2 = ac.add(&ad).add(&cd);
    let e2sq = e2.sq();
    let e3 = ac.mul(d);
    e2sq.add(&e3).add(b)
}

#[derive(Clone, Debug)]
pub struct BooleanSystem {
    pub nvars: usize,
    pub outer_vars: usize,
    pub m: usize,
    pub l: usize,
    pub v_basis: Vec<u32>,
    pub polys: Vec<Anf>,
    pub planted_assign: Option<u64>,
}

impl BooleanSystem {
    pub fn check_assignment(&self, assign: u64) -> bool {
        self.polys.iter().all(|p| !p.eval(assign))
    }

    /// Canonical F_2 row-reduced echelon form of the input generator polynomials
    /// (removes input-row ordering artifacts without changing the ideal or degree).
    pub fn canonical_input_rref(&mut self) {
        let mut all_monos: Vec<u64> = Vec::new();
        for p in &self.polys {
            all_monos.extend_from_slice(&p.0);
        }
        all_monos.sort_unstable();
        all_monos.dedup();
        // Sort descending by (degree, bitmask)
        all_monos.sort_unstable_by(|a, b| {
            b.count_ones()
                .cmp(&a.count_ones())
                .then_with(|| b.cmp(a))
        });
        let ncols = all_monos.len();
        if ncols == 0 {
            return;
        }
        let nwords = ncols.div_ceil(64);
        let mut pivots: Vec<Option<Vec<u64>>> = vec![None; ncols];
        for p in &self.polys {
            if p.is_zero() {
                continue;
            }
            let mut row = vec![0u64; nwords];
            for &m in &p.0 {
                let ci = all_monos
                    .binary_search_by(|probe| {
                        m.count_ones()
                            .cmp(&probe.count_ones())
                            .then_with(|| m.cmp(probe))
                    })
                    .expect("monomial present");
                row[ci / 64] |= 1u64 << (ci % 64);
            }
            for (ci, slot) in pivots.iter_mut().enumerate().take(ncols) {
                if ((row[ci / 64] >> (ci % 64)) & 1) == 0 {
                    continue;
                }
                if let Some(ref piv) = *slot {
                    for wi in (ci / 64)..nwords {
                        row[wi] ^= piv[wi];
                    }
                } else {
                    *slot = Some(row);
                    break;
                }
            }
        }
        // Back-substitute into canonical RREF
        for ci in (0..ncols).rev() {
            let Some(piv_ci) = pivots[ci].clone() else {
                continue;
            };
            for slot in pivots.iter_mut().take(ci) {
                if let Some(ref mut row) = *slot {
                    if ((row[ci / 64] >> (ci % 64)) & 1) == 1 {
                        for wi in (ci / 64)..nwords {
                            row[wi] ^= piv_ci[wi];
                        }
                    }
                }
            }
        }
        let mut reduced = Vec::new();
        for piv in pivots.into_iter().flatten() {
            let mut monos = Vec::new();
            for (ci, &m) in all_monos.iter().enumerate() {
                if ((piv[ci / 64] >> (ci % 64)) & 1) == 1 {
                    monos.push(m);
                }
            }
            monos.sort_unstable();
            if !monos.is_empty() {
                reduced.push(Anf(monos));
            }
        }
        self.polys = reduced;
    }

    pub fn decode_outer_xs(&self, assign: u64) -> Vec<u32> {
        let mut xs = Vec::with_capacity(self.m);
        for k in 0..self.m {
            let mut x = 0u32;
            for j in 0..self.l {
                if (assign >> (k * self.l + j)) & 1 == 1 {
                    x ^= self.v_basis[j];
                }
            }
            xs.push(x);
        }
        xs
    }
}

/// Build the m = 2 descended S_3(x_1, x_2, x_R; b) = 0 Boolean system (2l variables, n equations).
pub fn build_descended_m2_s3(
    field: Gf2n,
    b: u32,
    v_basis: &[u32],
    x_r: u32,
    planted_coords: Option<&[u32]>,
) -> BooleanSystem {
    let l = v_basis.len();
    let nvars = 2 * l;
    let x1 = AnfVec::from_basis(field, 0, v_basis);
    let x2 = AnfVec::from_basis(field, l, v_basis);
    let xr = AnfVec::from_const(field, x_r);
    let bv = AnfVec::from_const(field, b);
    let res = s3_vec(&x1, &x2, &xr, &bv);
    let planted_assign = planted_coords.map(|cs| {
        assert_eq!(cs.len(), 2);
        let mut a = 0u64;
        a |= (cs[0] as u64) & ((1u64 << l) - 1);
        a |= ((cs[1] as u64) & ((1u64 << l) - 1)) << l;
        a
    });
    BooleanSystem {
        nvars,
        outer_vars: 2 * l,
        m: 2,
        l,
        v_basis: v_basis.to_vec(),
        polys: res.coords,
        planted_assign,
    }
}

/// Build the m = 3 chained S_3(x_1, x_2, u; b) = 0, S_3(u, x_3, x_R; b) = 0 Boolean system
/// (3l + n variables, 2n equations).
pub fn build_chained_m3_s3(
    field: Gf2n,
    b: u32,
    v_basis: &[u32],
    u_basis: &[u32],
    x_r: u32,
    planted_coords: Option<(&[u32], u32)>,
) -> BooleanSystem {
    let l = v_basis.len();
    let n = field.n;
    assert_eq!(u_basis.len(), n);
    let nvars = 3 * l + n;
    let x1 = AnfVec::from_basis(field, 0, v_basis);
    let x2 = AnfVec::from_basis(field, l, v_basis);
    let x3 = AnfVec::from_basis(field, 2 * l, v_basis);
    let u = AnfVec::from_basis(field, 3 * l, u_basis);
    let xr = AnfVec::from_const(field, x_r);
    let bv = AnfVec::from_const(field, b);
    let mut polys = s3_vec(&x1, &x2, &u, &bv).coords;
    polys.extend(s3_vec(&u, &x3, &xr, &bv).coords);

    let planted_assign = planted_coords.map(|(cs, u_coords)| {
        assert_eq!(cs.len(), 3);
        let mask_l = (1u64 << l) - 1;
        let mut a = 0u64;
        a |= (cs[0] as u64) & mask_l;
        a |= ((cs[1] as u64) & mask_l) << l;
        a |= ((cs[2] as u64) & mask_l) << (2 * l);
        a |= (u_coords as u64) << (3 * l);
        a
    });

    BooleanSystem {
        nvars,
        outer_vars: 3 * l,
        m: 3,
        l,
        v_basis: v_basis.to_vec(),
        polys,
        planted_assign,
    }
}

/// Invertible GL(l, F_2) matrix represented by `l` row bitmasks and its exact inverse.
#[derive(Clone, Debug)]
pub struct GlMatrixF2 {
    pub l: usize,
    pub rows: Vec<u32>,
    pub inv_rows: Vec<u32>,
}

impl GlMatrixF2 {
    /// Sample a deterministic random invertible GL(l, F_2) matrix by composing elementary transvections.
    pub fn random(l: usize, rng: &mut Rng) -> Self {
        let mut rows: Vec<u32> = (0..l).map(|i| 1u32 << i).collect();
        let mut inv_rows: Vec<u32> = (0..l).map(|i| 1u32 << i).collect();
        let steps = 4 * l + 8;
        for _ in 0..steps {
            let i = rng.gen_range(l);
            let mut j = rng.gen_range(l - 1);
            if j >= i {
                j += 1;
            }
            // Left-multiply rows by E_{i,j}: row[i] ^= row[j]
            // Right-multiply inv_rows by E_{i,j}: for every row k with bit i set, flip bit j!
            rows[i] ^= rows[j];
            for r in &mut inv_rows {
                if ((*r >> i) & 1) == 1 {
                    *r ^= 1u32 << j;
                }
            }
        }
        // Self-check A * A^{-1} == I
        for (i, &row_i) in rows.iter().enumerate() {
            let mut prod_row = 0u32;
            for (k, &inv_k) in inv_rows.iter().enumerate() {
                if (row_i >> k) & 1 == 1 {
                    prod_row ^= inv_k;
                }
            }
            assert_eq!(prod_row, 1u32 << i, "GL(l, F_2) inverse check failed");
        }
        Self { l, rows, inv_rows }
    }

    /// Transform a basis `v_basis` of dimension `l` into a new basis of the EXACT SAME subspace V:
    /// `new_basis[i] = sum_j rows[i][j] * v_basis[j]`.
    pub fn transform_basis(&self, v_basis: &[u32]) -> Vec<u32> {
        assert_eq!(v_basis.len(), self.l);
        let mut out = vec![0u32; self.l];
        for (slot, &row_i) in out.iter_mut().zip(&self.rows) {
            let mut acc = 0u32;
            for (j, &bj) in v_basis.iter().enumerate() {
                if (row_i >> j) & 1 == 1 {
                    acc ^= bj;
                }
            }
            *slot = acc;
        }
        out
    }

    /// Given coordinate vector `c` in the original basis (representing `sum c_j v_j`),
    /// return coordinates `c'` in the transformed basis such that `sum c'_i new_v_i == sum c_j v_j`.
    /// Since `new_v = A * v`, `c'^T A = c^T => c' = (A^{-1})^T c`.
    pub fn transform_coords(&self, c: u32) -> u32 {
        let mut out = 0u32;
        for i in 0..self.l {
            // bit i of c' = parity(col i of inv_rows & c) = sum_k inv_rows[k][i] * c[k]
            let mut bit = 0u32;
            for k in 0..self.l {
                if ((c >> k) & 1 == 1) && ((self.inv_rows[k] >> i) & 1 == 1) {
                    bit ^= 1;
                }
            }
            out |= bit << i;
        }
        out
    }
}

/// Convert an element `x` in span(basis) to its coordinate bitmask (for standard basis `1, t, ..., t^{l-1}`
/// this is simply `x` itself!).
pub fn coords_in_std_basis(x: u32, l: usize) -> Option<u32> {
    if x < (1u32 << l) {
        Some(x)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bin_curve::BinCurve;

    #[test]
    fn galois_and_gl_preserve_planted_witness() {
        let f = Gf2n::for_degree(13);
        let e = BinCurve::new(f, 0, 6);
        let v_std: Vec<u32> = (0..4).map(|i| 1u32 << i).collect();
        let fb = e.fb_points(&v_std);
        let p1 = fb[1];
        let p2 = fb[3];
        let r = e.add(p1, p2);
        let (crate::bin_curve::BinPoint::Aff(x1, _), crate::bin_curve::BinPoint::Aff(x2, _), crate::bin_curve::BinPoint::Aff(xr, _)) = (p1, p2, r) else {
            panic!("expected affine points");
        };
        let sys_src = build_descended_m2_s3(f, e.b, &v_std, xr, Some(&[x1, x2]));
        assert!(sys_src.check_assignment(sys_src.planted_assign.unwrap()));

        // Galois conjugate: b^2, V^2, xR^2, SAME coordinates [x1, x2]!
        let v_sq = f.frob_basis(&v_std);
        let sys_gal = build_descended_m2_s3(f, f.sq(e.b), &v_sq, f.sq(xr), Some(&[x1, x2]));
        assert!(sys_gal.check_assignment(sys_gal.planted_assign.unwrap()));

        // GL(4, F_2) basis change on V:
        let mut rng = Rng::new(42);
        let gl = GlMatrixF2::random(4, &mut rng);
        let v_gl = gl.transform_basis(&v_std);
        let c1 = gl.transform_coords(x1);
        let c2 = gl.transform_coords(x2);
        let sys_gl = build_descended_m2_s3(f, e.b, &v_gl, xr, Some(&[c1, c2]));
        assert!(sys_gl.check_assignment(sys_gl.planted_assign.unwrap()));
        assert_eq!(sys_gl.decode_outer_xs(sys_gl.planted_assign.unwrap()), vec![x1, x2]);
    }
}
