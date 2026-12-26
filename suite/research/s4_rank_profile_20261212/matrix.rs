//! Exact rectangular products. Odd dimensions are peeled, never rounded up.
use super::{addmod, gb, mulmod};
use std::ops::{Index, IndexMut};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mat {
    pub m: usize,
    pub n: usize,
    data: Vec<u64>,
}
impl Index<(usize, usize)> for Mat {
    type Output = u64;
    fn index(&self, (i, j): (usize, usize)) -> &u64 {
        assert!(i < self.m && j < self.n);
        &self.data[i * self.n + j]
    }
}
impl IndexMut<(usize, usize)> for Mat {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut u64 {
        assert!(i < self.m && j < self.n);
        &mut self.data[i * self.n + j]
    }
}
impl Mat {
    pub fn zeros(m: usize, n: usize) -> Self {
        Self {
            m,
            n,
            data: vec![0; m * n],
        }
    }
    pub fn from_fn(m: usize, n: usize, mut f: impl FnMut(usize, usize) -> u64) -> Self {
        let mut out = Self::zeros(m, n);
        for i in 0..m {
            for j in 0..n {
                out[(i, j)] = f(i, j);
            }
        }
        out
    }
    pub fn part(&self, i: usize, j: usize, m: usize, n: usize) -> Self {
        Self::from_fn(m, n, |r, c| self[(i + r, j + c)])
    }
    fn paste(&mut self, i: usize, j: usize, b: &Self) {
        for r in 0..b.m {
            for c in 0..b.n {
                self[(i + r, j + c)] = b[(r, c)];
            }
        }
    }
    pub fn select(&self, rows: &[usize], cols: &[usize]) -> Self {
        Self::from_fn(rows.len(), cols.len(), |i, j| self[(rows[i], cols[j])])
    }
}

pub struct Field {
    pub p: u64,
    pub cutoff: usize,
    pub splits: u64,
}
impl Field {
    pub fn new(p: u64, cutoff: usize) -> Self {
        assert!(cutoff >= 1);
        Self {
            p,
            cutoff,
            splits: 0,
        }
    }
    // A field subtraction costs one addition. Negation of coefficient
    // vectors for final output also uses this convention.
    pub fn sub(&self, x: u64, y: u64) -> u64 {
        addmod(x, if y == 0 { 0 } else { self.p - y }, self.p)
    }
    fn plus(&self, a: &Mat, b: &Mat) -> Mat {
        Mat::from_fn(a.m, a.n, |i, j| addmod(a[(i, j)], b[(i, j)], self.p))
    }
    pub fn minus(&self, a: &Mat, b: &Mat) -> Mat {
        assert_eq!((a.m, a.n), (b.m, b.n));
        Mat::from_fn(a.m, a.n, |i, j| self.sub(a[(i, j)], b[(i, j)]))
    }
    fn accumulate(&self, a: &Mat, b: &Mat, c: &mut Mat, i: usize, k: usize, j: usize) {
        let (x, y) = (a[(i, k)], b[(k, j)]);
        if x != 0 && y != 0 {
            let t = mulmod(x, y, self.p);
            let v = &mut c[(i, j)];
            *v = if *v == 0 { t } else { addmod(*v, t, self.p) };
        }
    }
    pub fn product(&mut self, a: &Mat, b: &Mat) -> Mat {
        assert_eq!(a.n, b.m);
        let (m, k, n) = (a.m, a.n, b.n);
        let mut c = Mat::zeros(m, n);
        if m.min(k).min(n) <= self.cutoff {
            for i in 0..m {
                for l in 0..k {
                    if a[(i, l)] != 0 {
                        for j in 0..n {
                            self.accumulate(a, b, &mut c, i, l, j);
                        }
                    }
                }
            }
            return c;
        }
        self.splits += 1;
        let (h, q, w) = (m / 2, k / 2, n / 2);
        let [a0, a1, a2, a3] = [(0, 0), (0, q), (h, 0), (h, q)].map(|(i, j)| a.part(i, j, h, q));
        let [b0, b1, b2, b3] = [(0, 0), (0, w), (q, 0), (q, w)].map(|(i, j)| b.part(i, j, q, w));
        let p1 = self.product(&self.plus(&a0, &a3), &self.plus(&b0, &b3));
        let p2 = self.product(&self.plus(&a2, &a3), &b0);
        let p3 = self.product(&a0, &self.minus(&b1, &b3));
        let p4 = self.product(&a3, &self.minus(&b2, &b0));
        let p5 = self.product(&self.plus(&a0, &a1), &b3);
        let p6 = self.product(&self.minus(&a2, &a0), &self.plus(&b0, &b1));
        let p7 = self.product(&self.minus(&a1, &a3), &self.plus(&b2, &b3));
        c.paste(
            0,
            0,
            &self.plus(&self.minus(&self.plus(&p1, &p4), &p5), &p7),
        );
        c.paste(0, w, &self.plus(&p3, &p5));
        c.paste(h, 0, &self.plus(&p2, &p4));
        c.paste(
            h,
            w,
            &self.plus(&self.plus(&self.minus(&p1, &p2), &p3), &p6),
        );
        // The three fringes are disjoint: an extra inner term on the even
        // rectangle, a complete last row, and the last column above that row.
        if k % 2 == 1 {
            for i in 0..2 * h {
                for j in 0..2 * w {
                    self.accumulate(a, b, &mut c, i, k - 1, j);
                }
            }
        }
        if m % 2 == 1 {
            for l in 0..k {
                for j in 0..n {
                    self.accumulate(a, b, &mut c, m - 1, l, j);
                }
            }
        }
        if n % 2 == 1 {
            for i in 0..2 * h {
                for l in 0..k {
                    self.accumulate(a, b, &mut c, i, l, n - 1);
                }
            }
        }
        c
    }

    // Empty inverse slice denotes a unit lower triangular system.
    // Otherwise the matrix is upper triangular with stored inverse diagonal.
    fn solve(&mut self, a: &Mat, b: &Mat, inverse: &[u64]) -> Mat {
        let (n, r) = (a.n, b.n);
        assert!(n == a.m && n == b.m && (inverse.is_empty() || inverse.len() == n));
        if n == 0 || r == 0 {
            return Mat::zeros(n, r);
        }
        if n == 1 {
            return if inverse.is_empty() {
                b.clone()
            } else {
                Mat::from_fn(1, r, |_, j| mulmod(inverse[0], b[(0, j)], self.p))
            };
        }
        let h = n / 2;
        let t = n - h;
        let (aa, dd) = (a.part(0, 0, h, h), a.part(h, h, t, t));
        let (top, bot) = (b.part(0, 0, h, r), b.part(h, 0, t, r));
        let (x, y);
        if inverse.is_empty() {
            x = self.solve(&aa, &top, &[]);
            let z = self.product(&a.part(h, 0, t, h), &x);
            y = self.solve(&dd, &self.minus(&bot, &z), &[]);
        } else {
            y = self.solve(&dd, &bot, &inverse[h..]);
            let z = self.product(&a.part(0, h, h, t), &y);
            x = self.solve(&aa, &self.minus(&top, &z), &inverse[..h]);
        }
        let mut out = Mat::zeros(n, r);
        out.paste(0, 0, &x);
        out.paste(h, 0, &y);
        out
    }
}

/// A[rows, pivots] = lower * upper. Only the selected square part of
/// upper is kept. The first rank rows of lower are unit lower triangular.
pub struct Profile {
    pub rows: Vec<usize>,
    pub pivots: Vec<usize>,
    pub lower: Mat,
    pub upper: Mat,
    inv: Vec<u64>,
}
impl Profile {
    fn empty(m: usize) -> Self {
        Self {
            rows: (0..m).collect(),
            pivots: vec![],
            lower: Mat::zeros(m, 0),
            upper: Mat::zeros(0, 0),
            inv: vec![],
        }
    }

    pub fn factor(a: &Mat, f: &mut Field) -> Self {
        let (m, n) = (a.m, a.n);
        if m == 0 || n == 0 {
            return Self::empty(m);
        }
        if n == 1 {
            let Some(i) = (0..m).find(|&i| a[(i, 0)] != 0) else {
                return Self::empty(m);
            };
            let mut rows: Vec<_> = (0..m).collect();
            rows.swap(0, i);
            let d = a[(i, 0)];
            let inv = gb::invmod(d, f.p);
            let lower = Mat::from_fn(m, 1, |j, _| {
                if j == 0 {
                    1
                } else {
                    mulmod(a[(rows[j], 0)], inv, f.p)
                }
            });
            return Self {
                rows,
                pivots: vec![0],
                lower,
                upper: Mat::from_fn(1, 1, |_, _| d),
                inv: vec![inv],
            };
        }
        let k = n / 2;
        let left = Self::factor(&a.part(0, 0, m, k), f);
        let r = left.pivots.len();
        if r == m {
            return left;
        }
        let b = Mat::from_fn(m, n - k, |i, j| a[(left.rows[i], j + k)]);
        let x = f.solve(&left.lower.part(0, 0, r, r), &b.part(0, 0, r, n - k), &[]);
        let mut residual = b.part(r, 0, m - r, n - k);
        if r != 0 {
            let y = f.product(&left.lower.part(r, 0, m - r, r), &x);
            residual = f.minus(&residual, &y);
        }
        let right = Self::factor(&residual, f);
        let t = right.pivots.len();
        if t == 0 {
            return left;
        }
        let mut rows = left.rows[..r].to_vec();
        rows.extend(right.rows.iter().map(|&i| left.rows[r + i]));
        let mut pivots = left.pivots;
        pivots.extend(right.pivots.iter().map(|j| j + k));
        let lower = Mat::from_fn(m, r + t, |i, j| {
            if j < r {
                left.lower[(if i < r { i } else { r + right.rows[i - r] }, j)]
            } else if i < r {
                0
            } else {
                right.lower[(i - r, j - r)]
            }
        });
        let mut upper = Mat::zeros(r + t, r + t);
        upper.paste(0, 0, &left.upper);
        upper.paste(r, r, &right.upper);
        upper.paste(0, r, &Mat::from_fn(r, t, |i, j| x[(i, right.pivots[j])]));
        let mut inv = left.inv;
        inv.extend(right.inv);
        Self {
            rows,
            pivots,
            lower,
            upper,
            inv,
        }
    }

    // The argument must consist of columns in the span, as is the
    // case for every column of the original matrix.
    pub fn coefficients(&self, b: &Mat, f: &mut Field) -> Mat {
        assert_eq!(b.m, self.rows.len());
        let r = self.pivots.len();
        let top = Mat::from_fn(r, b.n, |i, j| b[(self.rows[i], j)]);
        let y = f.solve(&self.lower.part(0, 0, r, r), &top, &[]);
        f.solve(&self.upper, &y, &self.inv)
    }
}
