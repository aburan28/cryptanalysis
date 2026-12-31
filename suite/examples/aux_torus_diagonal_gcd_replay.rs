//! Repository-native replay of the N=8 diagonal gcd mechanism.
//!
//! This is a toy-modulus experiment.  It reconstructs determinant and top
//! cofactor polynomials, factors their gcd over split Chebyshev moduli, and
//! checks the root-line replacement factors described in
//! `research/aux_torus_xl_macaulay_20261210/DIAGONAL_GCD_MECHANISM.md`.
//!
//! ```bash
//! cargo run --release --example aux_torus_diagonal_gcd_replay
//! ```

type Field = u64;

#[derive(Clone, Copy)]
struct Fp {
    p: Field,
}

impl Fp {
    const fn new(p: Field) -> Self {
        Self { p }
    }

    fn norm(self, x: i128) -> Field {
        x.rem_euclid(i128::from(self.p)) as Field
    }

    const fn add(self, a: Field, b: Field) -> Field {
        (a + b) % self.p
    }

    const fn sub(self, a: Field, b: Field) -> Field {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    fn neg(self, a: Field) -> Field {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    fn mul(self, a: Field, b: Field) -> Field {
        ((u128::from(a) * u128::from(b)) % u128::from(self.p)) as Field
    }

    fn pow(self, mut a: Field, mut e: usize) -> Field {
        let mut out = 1;
        while e != 0 {
            if e & 1 != 0 {
                out = self.mul(out, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        out
    }

    fn inv(self, a: Field) -> Option<Field> {
        if a == 0 {
            None
        } else {
            Some(self.pow(a, (self.p - 2) as usize))
        }
    }
}

fn chebyshev_coefficients(n: usize) -> Vec<i128> {
    if n == 0 {
        return vec![1];
    }
    if n == 1 {
        return vec![0, 1];
    }
    let mut t0 = vec![1_i128];
    let mut t1 = vec![0_i128, 1_i128];
    for k in 2..=n {
        let mut next = vec![0_i128; k + 1];
        for i in 1..=k {
            next[i] += 2 * t1[i - 1];
        }
        for i in 0..k - 1 {
            next[i] -= t0[i];
        }
        t0 = t1;
        t1 = next;
    }
    t1
}

/// Return the monic polynomial `T_N(u)-1` over `F_p`.
fn monic_chebyshev_relation(fp: Fp, n: usize) -> Vec<Field> {
    let mut h: Vec<Field> = chebyshev_coefficients(n)
        .iter()
        .map(|&c| fp.norm(c))
        .collect();
    h[0] = fp.sub(h[0], 1);
    let lc = fp
        .inv(h[n])
        .expect("odd characteristic gives a unit leading coefficient");
    for c in &mut h {
        *c = fp.mul(*c, lc);
    }
    h
}

fn index(n: usize, i: usize, j: usize) -> usize {
    i * n + j
}

fn monomial(n: usize, i: usize, j: usize) -> Vec<Field> {
    let mut out = vec![0; n * n];
    out[index(n, i, j)] = 1;
    out
}

fn add_assign(fp: Fp, a: &mut [Field], b: &[Field]) {
    for (x, &y) in a.iter_mut().zip(b) {
        *x = fp.add(*x, y);
    }
}

fn scaled(fp: Fp, a: &[Field], c: Field) -> Vec<Field> {
    a.iter().map(|&x| fp.mul(x, c)).collect()
}

/// Multiply in `F_p[u1,u2]/(h(u1),h(u2))`, where `h` is monic.
fn multiply_quotient(fp: Fp, h: &[Field], a: &[Field], b: &[Field]) -> Vec<Field> {
    let n = h.len() - 1;
    let wide_n = 2 * n - 1;
    let mut wide = vec![0; wide_n * wide_n];

    for i1 in 0..n {
        for j1 in 0..n {
            let av = a[index(n, i1, j1)];
            if av == 0 {
                continue;
            }
            for i2 in 0..n {
                for j2 in 0..n {
                    let bv = b[index(n, i2, j2)];
                    if bv != 0 {
                        let at = (i1 + i2) * wide_n + (j1 + j2);
                        wide[at] = fp.add(wide[at], fp.mul(av, bv));
                    }
                }
            }
        }
    }

    // Reduce the first coordinate from high degree to low degree.
    for i in (n..wide_n).rev() {
        let shift = i - n;
        for j in 0..wide_n {
            let c = wide[i * wide_n + j];
            if c == 0 {
                continue;
            }
            for k in 0..=n {
                let to = (shift + k) * wide_n + j;
                wide[to] = fp.sub(wide[to], fp.mul(c, h[k]));
            }
        }
    }

    // Reduce the second coordinate.
    for j in (n..wide_n).rev() {
        let shift = j - n;
        for i in 0..n {
            let c = wide[i * wide_n + j];
            if c == 0 {
                continue;
            }
            for k in 0..=n {
                let to = i * wide_n + shift + k;
                wide[to] = fp.sub(wide[to], fp.mul(c, h[k]));
            }
        }
    }

    let mut out = vec![0; n * n];
    for i in 0..n {
        for j in 0..n {
            out[index(n, i, j)] = wide[i * wide_n + j];
        }
    }
    out
}

fn semaev_parts(fp: Fp, h: &[Field], a: Field, b: Field) -> (Vec<Field>, Vec<Field>, Vec<Field>) {
    let n = h.len() - 1;
    let one = monomial(n, 0, 0);
    let u1 = monomial(n, 1, 0);
    let u2 = monomial(n, 0, 1);
    let u1u2 = multiply_quotient(fp, h, &u1, &u2);
    let u1_sq = multiply_quotient(fp, h, &u1, &u1);
    let u2_sq = multiply_quotient(fp, h, &u2, &u2);

    let mut d = u1_sq;
    add_assign(fp, &mut d, &scaled(fp, &u1u2, fp.neg(2 % fp.p)));
    add_assign(fp, &mut d, &u2_sq);

    let mut sum = u1.clone();
    add_assign(fp, &mut sum, &u2);
    let mut product_plus_a = u1u2.clone();
    add_assign(fp, &mut product_plus_a, &scaled(fp, &one, a));
    let mut e = multiply_quotient(fp, h, &sum, &product_plus_a);
    add_assign(fp, &mut e, &scaled(fp, &one, fp.mul(2, b)));

    let mut product_minus_a = u1u2;
    add_assign(fp, &mut product_minus_a, &scaled(fp, &one, fp.neg(a)));
    let mut f = multiply_quotient(fp, h, &product_minus_a, &product_minus_a);
    add_assign(fp, &mut f, &scaled(fp, &sum, fp.neg(fp.mul(4, b))));

    (f, scaled(fp, &e, fp.neg(2 % fp.p)), d)
}

fn multiplication_matrix(fp: Fp, h: &[Field], element: &[Field]) -> Vec<Field> {
    let n = h.len() - 1;
    let dim = n * n;
    let mut matrix = vec![0; dim * dim];
    for col in 0..dim {
        let mut basis = vec![0; dim];
        basis[col] = 1;
        let image = multiply_quotient(fp, h, element, &basis);
        for (row, value) in image.into_iter().enumerate() {
            matrix[row * dim + col] = value;
        }
    }
    matrix
}

fn semaev_matrix_at(fp: Fp, m0: &[Field], m1: &[Field], m2: &[Field], x: Field) -> Vec<Field> {
    let x2 = fp.mul(x, x);
    let mut out = vec![0; m0.len()];
    for i in 0..m0.len() {
        out[i] = fp.add(m0[i], fp.add(fp.mul(x, m1[i]), fp.mul(x2, m2[i])));
    }
    out
}

struct SemaevReplay {
    fp: Fp,
    h: Vec<Field>,
    m0: Vec<Field>,
    m1: Vec<Field>,
    m2: Vec<Field>,
}

impl SemaevReplay {
    fn new(fp: Fp, n: usize, a: Field, b: Field) -> Self {
        let h = monic_chebyshev_relation(fp, n);
        let (f, minus_two_e, d) = semaev_parts(fp, &h, a, b);
        let m0 = multiplication_matrix(fp, &h, &f);
        let m1 = multiplication_matrix(fp, &h, &minus_two_e);
        let m2 = multiplication_matrix(fp, &h, &d);
        Self { fp, h, m0, m1, m2 }
    }
}

#[derive(Debug)]
struct DegreeProfile {
    determinant: Vec<Field>,
    cofactor: Vec<Field>,
    gcd: Vec<Field>,
}

fn trim_poly(poly: &mut Vec<Field>) {
    while poly.len() > 1 && poly.last() == Some(&0) {
        poly.pop();
    }
}

fn degree(poly: &[Field]) -> usize {
    poly.len() - 1
}

fn interpolate_polynomial(fp: Fp, samples: &[(Field, Field)]) -> Vec<Field> {
    let xs: Vec<Field> = samples.iter().map(|&(x, _)| x).collect();
    let mut coefficients: Vec<Field> = samples.iter().map(|&(_, y)| y).collect();
    for k in 1..samples.len() {
        for j in (k..samples.len()).rev() {
            coefficients[j] = fp.mul(
                fp.sub(coefficients[j], coefficients[j - 1]),
                fp.inv(fp.sub(xs[j], xs[j - k]))
                    .expect("distinct interpolation nodes"),
            );
        }
    }

    let mut polynomial = vec![0];
    let mut basis = vec![1];
    for (k, &coefficient) in coefficients.iter().enumerate() {
        if polynomial.len() < basis.len() {
            polynomial.resize(basis.len(), 0);
        }
        for (i, &value) in basis.iter().enumerate() {
            polynomial[i] = fp.add(polynomial[i], fp.mul(coefficient, value));
        }
        let mut next_basis = vec![0; basis.len() + 1];
        for (i, &value) in basis.iter().enumerate() {
            next_basis[i] = fp.sub(next_basis[i], fp.mul(xs[k], value));
            next_basis[i + 1] = fp.add(next_basis[i + 1], value);
        }
        basis = next_basis;
    }
    trim_poly(&mut polynomial);
    polynomial
}

fn determinant_and_solution(
    fp: Fp,
    matrix: &[Field],
    rhs: &[Field],
) -> Option<(Field, Vec<Field>)> {
    let dim = rhs.len();
    let mut a = matrix.to_vec();
    let mut b = rhs.to_vec();
    let mut determinant = 1;

    for col in 0..dim {
        let pivot = (col..dim).find(|&row| a[row * dim + col] != 0)?;
        if pivot != col {
            for k in col..dim {
                a.swap(col * dim + k, pivot * dim + k);
            }
            b.swap(col, pivot);
            determinant = fp.neg(determinant);
        }
        let pivot_value = a[col * dim + col];
        determinant = fp.mul(determinant, pivot_value);
        let inverse_pivot = fp.inv(pivot_value)?;
        for row in (col + 1)..dim {
            let factor = fp.mul(a[row * dim + col], inverse_pivot);
            if factor == 0 {
                continue;
            }
            for k in col..dim {
                let delta = fp.mul(factor, a[col * dim + k]);
                a[row * dim + k] = fp.sub(a[row * dim + k], delta);
            }
            b[row] = fp.sub(b[row], fp.mul(factor, b[col]));
        }
    }

    let mut solution = vec![0; dim];
    for row in (0..dim).rev() {
        let mut value = b[row];
        for col in (row + 1)..dim {
            value = fp.sub(value, fp.mul(a[row * dim + col], solution[col]));
        }
        solution[row] = fp.mul(
            value,
            fp.inv(a[row * dim + row])
                .expect("triangular solve has unit pivots"),
        );
    }
    Some((determinant, solution))
}

fn polynomial_multiply(fp: Fp, a: &[Field], b: &[Field]) -> Vec<Field> {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            out[i + j] = fp.add(out[i + j], fp.mul(av, bv));
        }
    }
    trim_poly(&mut out);
    out
}

fn polynomial_divmod(
    fp: Fp,
    numerator: &[Field],
    denominator: &[Field],
) -> (Vec<Field>, Vec<Field>) {
    assert_ne!(denominator, &[0], "polynomial division by zero");
    let mut remainder = numerator.to_vec();
    let mut quotient = vec![0; numerator.len().max(1)];
    let inverse_leading = fp
        .inv(*denominator.last().expect("nonzero denominator"))
        .expect("monic or unit leading coefficient");
    while remainder.len() >= denominator.len() && remainder != [0] {
        let shift = remainder.len() - denominator.len();
        let coefficient = fp.mul(
            *remainder.last().expect("nonzero remainder"),
            inverse_leading,
        );
        quotient[shift] = coefficient;
        for i in 0..denominator.len() {
            remainder[shift + i] =
                fp.sub(remainder[shift + i], fp.mul(coefficient, denominator[i]));
        }
        trim_poly(&mut remainder);
    }
    trim_poly(&mut quotient);
    (quotient, remainder)
}

fn polynomial_gcd(fp: Fp, a: &[Field], b: &[Field]) -> Vec<Field> {
    let mut a = a.to_vec();
    let mut b = b.to_vec();
    while b != [0] {
        let (_, remainder) = polynomial_divmod(fp, &a, &b);
        a = b;
        b = remainder;
    }
    let inverse_leading = fp
        .inv(*a.last().expect("nonzero gcd"))
        .expect("unit gcd leading");
    for coefficient in &mut a {
        *coefficient = fp.mul(*coefficient, inverse_leading);
    }
    a
}

fn polynomial_pow(fp: Fp, base: &[Field], exponent: usize) -> Vec<Field> {
    let mut out = vec![1];
    for _ in 0..exponent {
        out = polynomial_multiply(fp, &out, base);
    }
    out
}

fn determinant_cofactor_profile(replay: &SemaevReplay, max_degree: usize) -> DegreeProfile {
    let n = replay.h.len() - 1;
    let dim = n * n;
    let top = index(n, n - 1, n - 1);
    let mut determinant_samples = Vec::with_capacity(max_degree + 1);
    let mut cofactor_samples = Vec::with_capacity(max_degree + 1);
    for x in 1..replay.fp.p {
        let matrix = semaev_matrix_at(replay.fp, &replay.m0, &replay.m1, &replay.m2, x);
        let mut rhs = vec![0; dim];
        rhs[0] = 1;
        let Some((determinant, solution)) = determinant_and_solution(replay.fp, &matrix, &rhs)
        else {
            continue;
        };
        determinant_samples.push((x, determinant));
        cofactor_samples.push((x, replay.fp.mul(determinant, solution[top])));
        if determinant_samples.len() == max_degree + 1 {
            break;
        }
    }
    assert_eq!(determinant_samples.len(), max_degree + 1);
    let determinant = interpolate_polynomial(replay.fp, &determinant_samples);
    let cofactor = interpolate_polynomial(replay.fp, &cofactor_samples);
    let gcd = polynomial_gcd(replay.fp, &determinant, &cofactor);
    DegreeProfile {
        determinant,
        cofactor,
        gcd,
    }
}

fn s3_at_roots(fp: Fp, a: Field, b: Field, r: Field, s: Field) -> Vec<Field> {
    let d = fp.mul(fp.sub(r, s), fp.sub(r, s));
    let e = fp.add(fp.mul(fp.add(r, s), fp.add(fp.mul(r, s), a)), fp.mul(2, b));
    let f = fp.sub(
        fp.mul(fp.sub(fp.mul(r, s), a), fp.sub(fp.mul(r, s), a)),
        fp.mul(4, fp.mul(b, fp.add(r, s))),
    );
    let mut out = vec![f, fp.neg(fp.mul(2, e)), d];
    trim_poly(&mut out);
    out
}

/// Generic gcd factor template found by the split-modulus replay: diagonal
/// factors occur only for double roots, while an unordered off-diagonal pair
/// contributes exponent `m_r*m_s`, plus one when both roots are double.
fn generic_gcd_template(
    fp: Fp,
    a: Field,
    b: Field,
    roots: &[Field],
    multiplicities: &[usize],
    skip_diagonal: Option<Field>,
) -> Vec<Field> {
    let mut out = vec![1];
    for (i, &r) in roots.iter().enumerate() {
        for (j, &s) in roots.iter().enumerate().skip(i) {
            if i == j {
                if multiplicities[i] <= 1 || skip_diagonal == Some(r) {
                    continue;
                }
                let factor = s3_at_roots(fp, a, b, r, s);
                if degree(&factor) == 0 {
                    continue;
                }
                out = polynomial_multiply(fp, &out, &factor);
            } else {
                let factor = s3_at_roots(fp, a, b, r, s);
                if degree(&factor) == 0 {
                    continue;
                }
                let exponent = multiplicities[i] * multiplicities[j]
                    + usize::from(multiplicities[i] == 2 && multiplicities[j] == 2);
                out = polynomial_multiply(fp, &out, &polynomial_pow(fp, &factor, exponent));
            }
        }
    }
    out
}

fn replacement_endpoint(fp: Fp, u: Field, a: Field, b: Field) -> Vec<Field> {
    let linear = vec![fp.sub(u, b), 1];
    let quadratic = vec![
        fp.add(fp.add(fp.mul(2, fp.mul(a, a)), fp.mul(8, a)), 7),
        fp.mul(u, fp.add(fp.mul(4, a), 10)),
        1,
    ];
    polynomial_multiply(fp, &linear, &quadratic)
}

fn replacement_interior(fp: Fp, other_root: Field, a: Field, b: Field) -> Vec<Field> {
    polynomial_multiply(
        fp,
        &vec![fp.neg(b), 1],
        &vec![fp.neg(fp.add(a, 1)), other_root],
    )
}

fn replacement_zero(fp: Fp, a: Field, exceptional: bool) -> Vec<Field> {
    let base = vec![fp.neg(fp.mul(2, fp.mul(a, a))), 0, 1];
    if exceptional {
        polynomial_multiply(fp, &base, &vec![0, 0, 1])
    } else {
        base
    }
}

// On a root line L_u, every off-diagonal F_uv is the square c*(x-rho)^2 with
// rho = E/(u-v)^2; this returns the monic split factor ell_uv = x-rho.
fn ell_factor(fp: Fp, a: Field, b: Field, u: Field, v: Field) -> Vec<Field> {
    let d = fp.sub(u, v);
    let d2inv = fp.inv(fp.mul(d, d)).expect("distinct roots");
    let e = fp.add(fp.mul(fp.add(u, v), fp.add(fp.mul(u, v), a)), fp.mul(2, b));
    let rho = fp.mul(e, d2inv);
    vec![fp.neg(rho), 1]
}

// General even-N replacement: prod_{v in D_N, v != u} ell_uv.
fn replacement_general(fp: Fp, a: Field, b: Field, u: Field, double_roots: &[Field]) -> Vec<Field> {
    let mut out = vec![1];
    for &v in double_roots {
        if v != u {
            out = polynomial_multiply(fp, &out, &ell_factor(fp, a, b, u, v));
        }
    }
    out
}

fn polynomial_derivative(fp: Fp, poly: &[Field]) -> Vec<Field> {
    let mut out = Vec::with_capacity(poly.len().saturating_sub(1).max(1));
    for (i, &c) in poly.iter().enumerate().skip(1) {
        out.push(fp.mul(i as Field, c));
    }
    if out.is_empty() {
        out.push(0);
    }
    trim_poly(&mut out);
    out
}

// --- F_{p^2} group-law verification of the secondary-collision relations ---
// Elements are re + im*sqrt(DELTA2) with DELTA2=3 a non-residue mod 991.
const DELTA2: u64 = 3;

#[derive(Clone, Copy, PartialEq, Debug)]
struct F2 {
    re: u64,
    im: u64,
}

fn f2_add(fp: Fp, x: F2, y: F2) -> F2 {
    F2 {
        re: fp.add(x.re, y.re),
        im: fp.add(x.im, y.im),
    }
}
fn f2_sub(fp: Fp, x: F2, y: F2) -> F2 {
    F2 {
        re: fp.sub(x.re, y.re),
        im: fp.sub(x.im, y.im),
    }
}
fn f2_mul(fp: Fp, x: F2, y: F2) -> F2 {
    F2 {
        re: fp.add(fp.mul(x.re, y.re), fp.mul(DELTA2, fp.mul(x.im, y.im))),
        im: fp.add(fp.mul(x.re, y.im), fp.mul(x.im, y.re)),
    }
}
fn f2_inv(fp: Fp, x: F2) -> F2 {
    let norm = fp.sub(fp.mul(x.re, x.re), fp.mul(DELTA2, fp.mul(x.im, x.im)));
    let ni = fp.inv(norm).expect("nonzero F2 element");
    F2 {
        re: fp.mul(x.re, ni),
        im: fp.sub(0, fp.mul(x.im, ni)),
    }
}
fn f2_neg(fp: Fp, x: F2) -> F2 {
    F2 {
        re: fp.sub(0, x.re),
        im: fp.sub(0, x.im),
    }
}

fn f2_pow(fp: Fp, x: F2, mut e: u64) -> F2 {
    let mut out = F2 { re: 1, im: 0 };
    let mut base = x;
    while e != 0 {
        if e & 1 != 0 {
            out = f2_mul(fp, out, base);
        }
        base = f2_mul(fp, base, base);
        e >>= 1;
    }
    out
}

// Tonelli-Shanks in F_{p^2}: every element of F_p is a square in F_{p^2}, so
// the torus-root points lift to E over F_{p^2} with either the real or the
// twist component as the quadratic character of Q(r) dictates.
fn f2_sqrt(fp: Fp, x: F2) -> Option<F2> {
    let zero = F2 { re: 0, im: 0 };
    let one = F2 { re: 1, im: 0 };
    let neg_one = F2 {
        re: fp.p - 1,
        im: 0,
    };
    if x == zero {
        return Some(zero);
    }
    let p2m1: u64 = fp.p * fp.p - 1;
    if f2_pow(fp, x, p2m1 / 2) != one {
        return None;
    }
    let mut q = p2m1;
    let mut s = 0_u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = zero;
    for k in 0..fp.p {
        let cand = F2 { re: k, im: 1 };
        if f2_pow(fp, cand, p2m1 / 2) == neg_one {
            z = cand;
            break;
        }
    }
    assert_ne!(z, zero, "F_p^2 has nonsquares with nonzero imaginary part");
    let mut c = f2_pow(fp, z, q);
    let mut t = f2_pow(fp, x, q);
    let mut r = f2_pow(fp, x, (q + 1) / 2);
    let mut m = s;
    loop {
        if t == one {
            return Some(r);
        }
        let mut i = 1_u32;
        let mut t2 = f2_mul(fp, t, t);
        while t2 != one {
            t2 = f2_mul(fp, t2, t2);
            i += 1;
            assert!(i < m, "Tonelli-Shanks order bound");
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = f2_mul(fp, b, b);
        }
        let b2 = f2_mul(fp, b, b);
        r = f2_mul(fp, r, b);
        t = f2_mul(fp, t, b2);
        c = b2;
        m = i;
    }
}

fn lift_root_point(fp: Fp, a: Field, b: Field, r: Field) -> EcPoint {
    let q = curve_cubic_at(fp, a, b, r);
    let y = f2_sqrt(fp, F2 { re: q, im: 0 }).expect("F_p elements are squares in F_p^2");
    EcPoint {
        x: F2 { re: r, im: 0 },
        y,
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
struct EcPoint {
    x: F2,
    y: F2,
}

fn ec_add(fp: Fp, a: u64, p1: Option<EcPoint>, p2: Option<EcPoint>) -> Option<EcPoint> {
    let (p1, p2) = (p1?, p2?);
    if p1.x == p2.x && f2_add(fp, p1.y, p2.y) == (F2 { re: 0, im: 0 }) {
        return None;
    }
    let lambda = if p1 == p2 {
        let three_x2 = f2_mul(fp, F2 { re: 3, im: 0 }, f2_mul(fp, p1.x, p1.x));
        f2_mul(
            fp,
            f2_add(fp, three_x2, F2 { re: a, im: 0 }),
            f2_inv(fp, f2_mul(fp, F2 { re: 2, im: 0 }, p1.y)),
        )
    } else {
        f2_mul(
            fp,
            f2_sub(fp, p2.y, p1.y),
            f2_inv(fp, f2_sub(fp, p2.x, p1.x)),
        )
    };
    let x3 = f2_sub(fp, f2_sub(fp, f2_mul(fp, lambda, lambda), p1.x), p2.x);
    let y3 = f2_sub(fp, f2_mul(fp, lambda, f2_sub(fp, p1.x, x3)), p1.y);
    Some(EcPoint { x: x3, y: y3 })
}

fn ec_neg(fp: Fp, p1: Option<EcPoint>) -> Option<EcPoint> {
    p1.map(|q| EcPoint {
        x: q.x,
        y: f2_neg(fp, q.y),
    })
}

fn ec_double(fp: Fp, a: u64, p1: Option<EcPoint>) -> Option<EcPoint> {
    ec_add(fp, a, p1, p1)
}

fn ec_q(fp: Fp, a: u64, b: u64, x: F2) -> F2 {
    let x2 = f2_mul(fp, x, x);
    let x3 = f2_mul(fp, x2, x);
    f2_add(
        fp,
        f2_add(fp, x3, f2_mul(fp, F2 { re: a, im: 0 }, x)),
        F2 { re: b, im: 0 },
    )
}

fn assert_relation(
    fp: Fp,
    a: u64,
    b: u64,
    // (u, y_re, y_im, weight, sign) with y = (y_re + y_im*sqrt(DELTA2));
    // sum sign_i*w_i*P_i = O.  Points with Q(u) a quadratic residue have
    // y_im = 0; points on the torus twist have y_re = 0.
    terms: &[(u64, u64, u64, i64, i64)],
    label: &str,
) {
    let mut acc: Option<EcPoint> = None;
    for &(u, y_re, y_im, w, s) in terms {
        let pt = EcPoint {
            x: F2 { re: u, im: 0 },
            y: F2 { re: y_re, im: y_im },
        };
        assert_eq!(
            f2_mul(fp, pt.y, pt.y),
            ec_q(fp, a, b, pt.x),
            "{label}: y^2 = Q(x) at u={u}"
        );
        let mut term = Some(pt);
        if w == 2 {
            term = ec_double(fp, a, term);
        } else {
            for _ in 1..w {
                term = ec_add(fp, a, term, Some(pt));
            }
        }
        if s == -1 {
            term = ec_neg(fp, term);
        }
        acc = ec_add(fp, a, acc, term);
    }
    assert!(acc.is_none(), "{label}: weighted relation holds");
    println!("{label}: relation verified over F_991^2");
}

// Census-case profile assertion: degrees plus the full extra gcd content
// over the structural template (generic factors and one replacement per
// 2-torsion root line), expressed as (root, multiplicity) linear factors.
#[allow(clippy::too_many_arguments)]
fn assert_census_profile(
    label: &str,
    fp: Fp,
    a: Field,
    b: Field,
    roots: &[Field],
    multiplicities: &[usize],
    double_roots: &[Field],
    expected_degrees: (usize, usize, usize),
    expected_extra: &[(Field, usize)],
) {
    let replay = SemaevReplay::new(fp, 16, a, b);
    let profile = determinant_cofactor_profile(&replay, 560);
    let (det_deg, cof_deg, gcd_deg) = expected_degrees;
    assert_eq!(degree(&profile.determinant), det_deg, "{label}: det degree");
    assert_eq!(
        degree(&profile.cofactor),
        cof_deg,
        "{label}: cofactor degree"
    );
    assert_eq!(degree(&profile.gcd), gcd_deg, "{label}: gcd degree");
    // Structural template: generic factors, plus a replacement for every
    // root line L_u with Q(u) = 0 (2-torsion point P_u).
    let mut template = generic_gcd_template(fp, a, b, roots, multiplicities, None);
    for &w in roots {
        let qw = fp.add(fp.mul(w, fp.add(fp.mul(w, w), a)), b);
        if qw == 0 {
            template = polynomial_multiply(
                fp,
                &template,
                &replacement_general(fp, a, b, w, double_roots),
            );
        }
    }
    let mut template = monic_scale(fp, &template);
    trim_poly(&mut template);
    let (mut extra, remainder) = polynomial_divmod(fp, &profile.gcd, &template);
    assert!(
        remainder.iter().all(|&c| c == 0),
        "{label}: structural template divides gcd"
    );
    trim_poly(&mut extra);
    let extra = monic_scale(fp, &extra);
    let mut expected = vec![1];
    for &(root, mult) in expected_extra {
        expected = polynomial_multiply(
            fp,
            &expected,
            &polynomial_pow(fp, &vec![fp.neg(root), 1], mult),
        );
    }
    assert_eq!(extra, expected, "{label}: extra collision factor");
    println!("{label}: det={det_deg} cofactor={cof_deg} gcd={gcd_deg} extra={expected_extra:?}");
}

fn nullity_of(fp: Fp, matrix: &[Field], dim: usize) -> usize {
    let mut a = matrix.to_vec();
    let mut rank = 0_usize;
    for col in 0..dim {
        let Some(pivot) = (rank..dim).find(|&row| a[row * dim + col] != 0) else {
            continue;
        };
        if pivot != rank {
            for k in col..dim {
                a.swap(rank * dim + k, pivot * dim + k);
            }
        }
        let inv = fp.inv(a[rank * dim + col]).expect("unit pivot");
        for row in 0..dim {
            if row == rank {
                continue;
            }
            let factor = fp.mul(a[row * dim + col], inv);
            if factor == 0 {
                continue;
            }
            for k in col..dim {
                let delta = fp.mul(factor, a[rank * dim + k]);
                a[row * dim + k] = fp.sub(a[row * dim + k], delta);
            }
        }
        rank += 1;
    }
    dim - rank
}

// Determinant-side block product: diagonal F_rr^(m_r^2) and off-diagonal
// F_rs^(2*m_r*m_s), skipping only factors degenerate on a root line.
fn det_block_template(fp: Fp, a: Field, b: Field, roots: &[Field], mults: &[usize]) -> Vec<Field> {
    let mut out = vec![1];
    for (i, &r) in roots.iter().enumerate() {
        for (j, &s) in roots.iter().enumerate().skip(i) {
            let factor = s3_at_roots(fp, a, b, r, s);
            if degree(&factor) == 0 {
                continue;
            }
            let e = if i == j {
                mults[i] * mults[i]
            } else {
                2 * mults[i] * mults[j]
            };
            out = polynomial_multiply(fp, &out, &polynomial_pow(fp, &factor, e));
        }
    }
    out
}

fn poly_valuation(fp: Fp, poly: &[Field], xi: Field) -> usize {
    let lin = vec![fp.neg(xi), 1];
    let mut rest = poly.to_vec();
    let mut m = 0_usize;
    loop {
        let (q, r) = polynomial_divmod(fp, &rest, &lin);
        if r.iter().all(|&c| c == 0) {
            m += 1;
            rest = q;
        } else {
            return m;
        }
    }
}

// Factor categories at a collision root, used by the pole-order law.  The
// dimensions (m_r, m_s) are the torus-root multiplicities; Diag uses m_r.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FactorCat {
    // diagonal line F_rr
    Diag,
    // off-diagonal quadratic with a simple root at xi
    PairSimple,
    // off-diagonal quadratic that is a square (2-torsion vertex); `ell`
    // records whether the structural replacement split factor is present
    PairDouble { ell: bool },
    // simple-root quadratic whose root is the 2-torsion x-coordinate x(T)
    PairAt2Torsion,
    // structural replacement split factor
    Ell,
}

fn pole_order(cat: &FactorCat, m_r: usize, m_s: usize) -> usize {
    match cat {
        FactorCat::Diag => 2 * m_r - 1,
        FactorCat::PairSimple => m_r + m_s - 1,
        FactorCat::PairDouble { ell } => 2 * (m_r + m_s - 1) - usize::from(*ell),
        FactorCat::PairAt2Torsion => m_r + m_s - 2,
        FactorCat::Ell => 0,
    }
}

// Generic pole order: the contribution the structural template charges for
// the factor.  Only the 2-torsion x-coordinate differs (template charges
// m_r+m_s-1, actual pole drops to m_r+m_s-2), which is the singleton gain.
fn generic_pole_order(cat: &FactorCat, m_r: usize, m_s: usize) -> usize {
    match cat {
        FactorCat::PairAt2Torsion => m_r + m_s - 1,
        other => pole_order(other, m_r, m_s),
    }
}

fn factor_nullity(cat: &FactorCat, m_r: usize, m_s: usize) -> usize {
    match cat {
        FactorCat::Diag => m_r,
        FactorCat::PairSimple => {
            if m_r == 2 && m_s == 2 {
                4
            } else {
                2
            }
        }
        FactorCat::PairDouble { .. } => 2,
        FactorCat::PairAt2Torsion => 6,
        FactorCat::Ell => 2,
    }
}

fn factor_det_val(cat: &FactorCat, m_r: usize, m_s: usize) -> usize {
    match cat {
        FactorCat::Diag => m_r * m_r,
        FactorCat::PairSimple => 2 * m_r * m_s,
        FactorCat::PairDouble { .. } => 4 * m_r * m_s,
        FactorCat::PairAt2Torsion => 2 * m_r * m_s,
        FactorCat::Ell => 0,
    }
}

// Collision-law assertion: at each extra root, the determinant valuation is
// the plain block sum (det blindness), the cofactor valuation is the
// determinant valuation minus the largest pole order, the gcd gain over the
// template is the pole-order sum minus the largest pole order, and the
// multiplication-matrix nullity is additive over factors.
#[allow(clippy::too_many_arguments)]
fn assert_collision_law(
    label: &str,
    fp: Fp,
    a: Field,
    b: Field,
    roots: &[Field],
    multiplicities: &[usize],
    double_roots: &[Field],
    collision_roots: &[(Field, &[(FactorCat, usize, usize)])],
) {
    let replay = SemaevReplay::new(fp, 16, a, b);
    let profile = determinant_cofactor_profile(&replay, 560);
    // Determinant blindness: det is a unit times the plain block product.
    let det_t = det_block_template(fp, a, b, roots, multiplicities);
    let (quotient, remainder) = polynomial_divmod(fp, &profile.determinant, &det_t);
    assert!(
        remainder.iter().all(|&c| c == 0),
        "{label}: block template divides det"
    );
    let mut quotient = quotient;
    trim_poly(&mut quotient);
    assert_eq!(
        quotient.len(),
        1,
        "{label}: det is a unit times block product"
    );
    // Structural template for the gcd-side valuations.
    let mut template = generic_gcd_template(fp, a, b, roots, multiplicities, None);
    for &w in roots {
        let qw = fp.add(fp.mul(w, fp.add(fp.mul(w, w), a)), b);
        if qw == 0 {
            template = polynomial_multiply(
                fp,
                &template,
                &replacement_general(fp, a, b, w, double_roots),
            );
        }
    }
    let mut template = monic_scale(fp, &template);
    trim_poly(&mut template);
    let dim = 16 * 16;
    for &(xi, factors) in collision_roots {
        let v_det = poly_valuation(fp, &profile.determinant, xi);
        let v_cof = poly_valuation(fp, &profile.cofactor, xi);
        let v_gcd = poly_valuation(fp, &profile.gcd, xi);
        let v_tmp = poly_valuation(fp, &template, xi);
        let pred_det: usize = factors
            .iter()
            .map(|(cat, mr, ms)| factor_det_val(cat, *mr, *ms))
            .sum();
        let pole_sum: usize = factors
            .iter()
            .map(|(cat, mr, ms)| generic_pole_order(cat, *mr, *ms))
            .sum();
        let pole_max: usize = factors
            .iter()
            .map(|(cat, mr, ms)| pole_order(cat, *mr, *ms))
            .max()
            .expect("at least one factor");
        let pred_nullity: usize = factors
            .iter()
            .map(|(cat, mr, ms)| factor_nullity(cat, *mr, *ms))
            .sum();
        assert_eq!(v_det, pred_det, "{label} root {xi}: det valuation");
        assert_eq!(v_cof, v_det - pole_max, "{label} root {xi}: cofactor law");
        assert_eq!(
            v_gcd - v_tmp,
            pole_sum - pole_max,
            "{label} root {xi}: gain law"
        );
        let matrix = semaev_matrix_at(fp, &replay.m0, &replay.m1, &replay.m2, xi);
        let nullity = nullity_of(fp, &matrix, dim);
        assert_eq!(nullity, pred_nullity, "{label} root {xi}: nullity");
        println!(
            "{label} root={xi}: v_det={v_det} v_cof={v_cof} gain={} nullity={nullity}",
            v_gcd - v_tmp
        );
    }
}

// --- Schema v8: collision locus census on the endpoint line ---
//
// The four collision-condition families are explicit low-degree polynomials
// in the curve parameter `a` on the endpoint line `b = -(a+1)`:
//   torsion shift {r,s}:     B(r) Q(s) - B(s) Q(r)                degree <= 3
//   rectangle partition:     (U-U')^2 + 4 (T-T') (T U' - T' U)    degree <= 4
//   triangle/tripling at r:  B(r)^2 - 8 T B(r) Q(r) + 16 U Q(r)^2 degree <= 4
// where `F_rs = x^2 - 2 T x + U` is the monic Semaev factor, `B(r)` the
// doubling numerator `x(2 P_r) = B(r) / (4 Q(r))`, and `Q` the curve cubic;
// on the line all of `T, U, B, Q` are affine or quadratic in `a`.  The
// replay builds every locus symbolically (738 conditions), checks the exact
// degree census and properness, evaluates the locus roots at `a = 1..40`,
// and asserts that the predicted collision events with their pole-law gains
// reproduce the measured determinant/cofactor/gcd at every curve: 23
// carriers with total gains 4..18 and 17 silent curves.  Simple diagonals
// (multiplicity one) are determinant factors only: the gcd template carries
// no diagonal factor for them, but the pole-law gain still counts their
// generic pole in the sum, so a line-quadratic event at a simple vertex
// gains one gcd degree (verified at a=33 root 347 and a=37 root 414).

fn poly_eval(fp: Fp, poly: &[Field], x: Field) -> Field {
    let mut out = 0;
    for &c in poly.iter().rev() {
        out = fp.add(fp.mul(out, x), c);
    }
    out
}

fn polynomial_add(fp: Fp, a: &[Field], b: &[Field]) -> Vec<Field> {
    let n = a.len().max(b.len());
    let mut out = vec![0; n];
    for (i, c) in out.iter_mut().enumerate() {
        let x = if i < a.len() { a[i] } else { 0 };
        let y = if i < b.len() { b[i] } else { 0 };
        *c = fp.add(x, y);
    }
    trim_poly(&mut out);
    out
}

fn polynomial_sub(fp: Fp, a: &[Field], b: &[Field]) -> Vec<Field> {
    let n = a.len().max(b.len());
    let mut out = vec![0; n];
    for (i, c) in out.iter_mut().enumerate() {
        let x = if i < a.len() { a[i] } else { 0 };
        let y = if i < b.len() { b[i] } else { 0 };
        *c = fp.sub(x, y);
    }
    trim_poly(&mut out);
    out
}

fn linear_root(fp: Fp, poly: &[Field]) -> Option<Field> {
    let mut poly = poly.to_vec();
    trim_poly(&mut poly);
    if poly.len() == 2 && poly[1] != 0 {
        let inv = fp.inv(poly[1]).expect("unit linear coefficient");
        Some(fp.neg(fp.mul(poly[0], inv)))
    } else {
        None
    }
}

// Symbolic-in-`a` pieces on the endpoint line `b = -(a+1)`.
fn line_t_poly(fp: Fp, r: Field, s: Field) -> Vec<Field> {
    let d = fp
        .inv(fp.mul(fp.sub(r, s), fp.sub(r, s)))
        .expect("distinct roots");
    let c0 = fp.sub(fp.mul(fp.add(r, s), fp.mul(r, s)), 2);
    let c1 = fp.sub(fp.add(r, s), 2);
    let mut out = vec![fp.mul(d, c0), fp.mul(d, c1)];
    trim_poly(&mut out);
    out
}

fn line_u_poly(fp: Fp, r: Field, s: Field) -> Vec<Field> {
    let d = fp
        .inv(fp.mul(fp.sub(r, s), fp.sub(r, s)))
        .expect("distinct roots");
    let c0 = fp.add(fp.mul(fp.mul(r, r), fp.mul(s, s)), fp.mul(4, fp.add(r, s)));
    let c1 = fp.sub(fp.mul(4, fp.add(r, s)), fp.mul(2, fp.mul(r, s)));
    let mut out = vec![fp.mul(d, c0), fp.mul(d, c1), d];
    trim_poly(&mut out);
    out
}

fn line_dbl_poly(fp: Fp, r: Field) -> Vec<Field> {
    let r2 = fp.mul(r, r);
    let c0 = fp.add(fp.mul(r2, r2), fp.mul(8, r));
    let c1 = fp.sub(fp.mul(8, r), fp.mul(2, r2));
    vec![c0, c1, 1]
}

fn line_curve_poly(fp: Fp, r: Field) -> Vec<Field> {
    vec![fp.sub(fp.mul(fp.mul(r, r), r), 1), fp.sub(r, 1)]
}

fn torsion_locus(fp: Fp, r: Field, s: Field) -> Vec<Field> {
    let left = polynomial_multiply(fp, &line_dbl_poly(fp, r), &line_curve_poly(fp, s));
    let right = polynomial_multiply(fp, &line_dbl_poly(fp, s), &line_curve_poly(fp, r));
    polynomial_sub(fp, &left, &right)
}

fn rectangle_locus(fp: Fp, r: Field, s: Field, r2: Field, s2: Field) -> Vec<Field> {
    let t1 = line_t_poly(fp, r, s);
    let u1 = line_u_poly(fp, r, s);
    let t2 = line_t_poly(fp, r2, s2);
    let u2 = line_u_poly(fp, r2, s2);
    let du = polynomial_sub(fp, &u1, &u2);
    let dt = polynomial_sub(fp, &t1, &t2);
    let cross = polynomial_sub(
        fp,
        &polynomial_multiply(fp, &t1, &u2),
        &polynomial_multiply(fp, &t2, &u1),
    );
    let du2 = polynomial_multiply(fp, &du, &du);
    polynomial_add(
        fp,
        &du2,
        &scaled(fp, &polynomial_multiply(fp, &dt, &cross), 4),
    )
}

fn vertex_locus(fp: Fp, r: Field, s: Field, t: Field) -> Vec<Field> {
    let bpoly = line_dbl_poly(fp, r);
    let qpoly = line_curve_poly(fp, r);
    let tpoly = line_t_poly(fp, s, t);
    let upoly = line_u_poly(fp, s, t);
    let b2 = polynomial_multiply(fp, &bpoly, &bpoly);
    let q2 = polynomial_multiply(fp, &qpoly, &qpoly);
    let tbq = polynomial_multiply(fp, &tpoly, &polynomial_multiply(fp, &bpoly, &qpoly));
    let uq2 = polynomial_multiply(fp, &upoly, &q2);
    polynomial_add(
        fp,
        &polynomial_sub(fp, &b2, &scaled(fp, &tbq, 8)),
        &scaled(fp, &uq2, 16),
    )
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum LocusKind {
    Torsion,
    Rectangle,
    Triangle,
    Tripling,
}

struct CollisionLocus {
    kind: LocusKind,
    key: [Field; 4],
    poly: Vec<Field>,
}

fn build_locus_census(fp: Fp, roots: &[Field]) -> Vec<CollisionLocus> {
    let mut pair_list: Vec<(Field, Field)> = Vec::new();
    for (i, &r) in roots.iter().enumerate() {
        for &s in roots.iter().skip(i + 1) {
            pair_list.push((r, s));
        }
    }
    let mut out = Vec::new();
    for &(r, s) in &pair_list {
        out.push(CollisionLocus {
            kind: LocusKind::Torsion,
            key: [r, s, 0, 0],
            poly: torsion_locus(fp, r, s),
        });
    }
    for (i, &(r, s)) in pair_list.iter().enumerate() {
        for &(r2, s2) in pair_list.iter().skip(i + 1) {
            if r == r2 || r == s2 || s == r2 || s == s2 {
                continue;
            }
            out.push(CollisionLocus {
                kind: LocusKind::Rectangle,
                key: [r, s, r2, s2],
                poly: rectangle_locus(fp, r, s, r2, s2),
            });
        }
    }
    for &r in roots {
        for &(s, t) in &pair_list {
            if r == s || r == t {
                continue;
            }
            out.push(CollisionLocus {
                kind: LocusKind::Triangle,
                key: [r, s, t, 0],
                poly: vertex_locus(fp, r, s, t),
            });
        }
        for &t in roots {
            if t == r {
                continue;
            }
            let (s1, s2) = if r < t { (r, t) } else { (t, r) };
            out.push(CollisionLocus {
                kind: LocusKind::Tripling,
                key: [r, s1, s2, 0],
                poly: vertex_locus(fp, r, s1, s2),
            });
        }
    }
    out
}

fn mult_of(r: Field, roots: &[Field], mults: &[usize]) -> usize {
    let i = roots.iter().position(|&x| x == r).expect("root");
    mults[i]
}

fn curve_cubic_at(fp: Fp, a: Field, b: Field, r: Field) -> Field {
    let r3 = fp.mul(fp.mul(r, r), r);
    fp.add(fp.add(r3, fp.mul(a, r)), b)
}

fn doubling_numerator(fp: Fp, a: Field, b: Field, r: Field) -> Field {
    let d = fp.sub(fp.mul(r, r), a);
    fp.sub(fp.mul(d, d), fp.mul(8, fp.mul(b, r)))
}

fn x2_coord(fp: Fp, a: Field, b: Field, r: Field) -> Field {
    let q = curve_cubic_at(fp, a, b, r);
    let inv = fp.inv(fp.mul(4, q)).expect("off root line");
    fp.mul(doubling_numerator(fp, a, b, r), inv)
}

// Factor categories of a quadratic F_rs at a curve with root-line set
// `zset`: a plain simple-root quadratic, or a square pair at a 2-torsion
// vertex (with the structural split factor when the other endpoint is a
// double root).  The two trailing fields identify the underlying pair so
// that distinct factors with equal multiplicities are not merged.
type EventFactor = (FactorCat, usize, usize, Field, Field);

fn quad_event_factors(
    zset: &[Field],
    r: Field,
    s: Field,
    roots: &[Field],
    mults: &[usize],
) -> Vec<EventFactor> {
    let m_r = mult_of(r, roots, mults);
    let m_s = mult_of(s, roots, mults);
    let z = if zset.contains(&r) {
        Some(r)
    } else if zset.contains(&s) {
        Some(s)
    } else {
        None
    };
    match z {
        None => vec![(FactorCat::PairSimple, m_r, m_s, r, s)],
        Some(z) => {
            let w = if z == r { s } else { r };
            let ell = mult_of(w, roots, mults) == 2 && w != z;
            let mut out = vec![(FactorCat::PairDouble { ell }, m_r, m_s, r, s)];
            if ell {
                out.push((FactorCat::Ell, 0, 0, z, w));
            }
            out
        }
    }
}

fn diag_event_factor(r: Field, roots: &[Field], mults: &[usize]) -> EventFactor {
    (FactorCat::Diag, mult_of(r, roots, mults), 0, r, 0)
}

fn push_event(groups: &mut Vec<(Field, Vec<EventFactor>)>, xi: Field, factors: &[EventFactor]) {
    let idx = match groups.iter().position(|(x, _)| *x == xi) {
        Some(i) => i,
        None => {
            groups.push((xi, Vec::new()));
            groups.len() - 1
        }
    };
    for &f in factors {
        if !groups[idx].1.contains(&f) {
            groups[idx].1.push(f);
        }
    }
}

// gcd gain of a collision table: the generic pole order summed over all
// incident determinant factors minus the largest actual pole order.  Simple
// diagonals (multiplicity one) are ordinary determinant factors here: they
// contribute their generic pole one to the sum, while the structural gcd
// template carries no diagonal factor for them, so the template valuation
// does not see them.  A single-factor table (the 2-torsion singleton)
// contributes its generic-to-actual pole drop.
fn gcd_gain(table: &[(FactorCat, usize, usize)]) -> usize {
    let pole_sum: usize = table
        .iter()
        .map(|&(cat, m_r, m_s)| generic_pole_order(&cat, m_r, m_s))
        .sum();
    let pole_max: usize = table
        .iter()
        .map(|&(cat, m_r, m_s)| pole_order(&cat, m_r, m_s))
        .max()
        .expect("nonempty table");
    pole_sum - pole_max
}

// Predict the collision events at curve (a, b) on the endpoint line from the
// locus roots.  Returns the gcd-level events (positive pole-law gain) and
// the determinant-level zero-gain events (simple vertices), each with the
// full factor table per root.
#[allow(clippy::type_complexity)]
fn predicted_collision_events(
    fp: Fp,
    a: Field,
    b: Field,
    roots: &[Field],
    mults: &[usize],
    loci: &[CollisionLocus],
) -> (
    Vec<(Field, Vec<(FactorCat, usize, usize)>)>,
    Vec<(Field, Vec<(FactorCat, usize, usize)>)>,
) {
    let zset: Vec<Field> = roots
        .iter()
        .copied()
        .filter(|&r| curve_cubic_at(fp, a, b, r) == 0)
        .collect();
    let curve_q = vec![b, a, 0, 1];
    let mut groups: Vec<(Field, Vec<EventFactor>)> = Vec::new();
    for locus in loci {
        if poly_eval(fp, &locus.poly, a) != 0 {
            continue;
        }
        match locus.kind {
            LocusKind::Torsion => {
                let [r, s, _, _] = locus.key;
                if zset.contains(&r) || zset.contains(&s) {
                    continue;
                }
                let xi = x2_coord(fp, a, b, r);
                push_event(
                    &mut groups,
                    xi,
                    &[
                        diag_event_factor(r, roots, mults),
                        diag_event_factor(s, roots, mults),
                    ],
                );
                let shared = polynomial_gcd(fp, &s3_at_roots(fp, a, b, r, s), &curve_q);
                if let Some(xi2) = linear_root(fp, &shared) {
                    push_event(
                        &mut groups,
                        xi2,
                        &[(
                            FactorCat::PairAt2Torsion,
                            mult_of(r, roots, mults),
                            mult_of(s, roots, mults),
                            r,
                            s,
                        )],
                    );
                }
            }
            LocusKind::Triangle => {
                let [r, s, t, _] = locus.key;
                if zset.contains(&r) {
                    continue;
                }
                let xi = x2_coord(fp, a, b, r);
                let mut factors = vec![diag_event_factor(r, roots, mults)];
                factors.extend(quad_event_factors(&zset, s, t, roots, mults));
                push_event(&mut groups, xi, &factors);
                let shared = polynomial_gcd(
                    fp,
                    &s3_at_roots(fp, a, b, r, s),
                    &s3_at_roots(fp, a, b, r, t),
                );
                let xi2 = linear_root(fp, &shared).expect("adjacent shared root");
                let mut factors = quad_event_factors(&zset, r, s, roots, mults);
                factors.extend(quad_event_factors(&zset, r, t, roots, mults));
                push_event(&mut groups, xi2, &factors);
            }
            LocusKind::Tripling => {
                let [r, s, t, _] = locus.key;
                if zset.contains(&r) {
                    continue;
                }
                let xi = x2_coord(fp, a, b, r);
                let mut factors = vec![diag_event_factor(r, roots, mults)];
                factors.extend(quad_event_factors(&zset, s, t, roots, mults));
                push_event(&mut groups, xi, &factors);
            }
            LocusKind::Rectangle => {
                let [r, s, r2, s2] = locus.key;
                let shared = polynomial_gcd(
                    fp,
                    &s3_at_roots(fp, a, b, r, s),
                    &s3_at_roots(fp, a, b, r2, s2),
                );
                let xi = linear_root(fp, &shared).expect("rectangle shared root");
                let mut factors = quad_event_factors(&zset, r, s, roots, mults);
                factors.extend(quad_event_factors(&zset, r2, s2, roots, mults));
                push_event(&mut groups, xi, &factors);
            }
        }
    }
    let mut events = Vec::new();
    let mut zeros = Vec::new();
    for (xi, table) in groups {
        let triples: Vec<(FactorCat, usize, usize)> = table
            .iter()
            .map(|&(cat, m_r, m_s, _, _)| (cat, m_r, m_s))
            .collect();
        if gcd_gain(&triples) > 0 {
            events.push((xi, triples));
        } else {
            zeros.push((xi, triples));
        }
    }
    events.sort_by_key(|(xi, _)| *xi);
    zeros.sort_by_key(|(xi, _)| *xi);
    (events, zeros)
}

// Independent measured event scan: roots shared by at least two structural
// gcd factors (diagonal lines, off-diagonal quadratics, replacement split
// factors; a square factor paired with its own split factor excluded), plus
// 2-torsion singleton roots of non-square quadratics.
fn measured_event_roots(
    fp: Fp,
    a: Field,
    b: Field,
    roots: &[Field],
    mults: &[usize],
) -> Vec<Field> {
    let zset: Vec<Field> = roots
        .iter()
        .copied()
        .filter(|&r| curve_cubic_at(fp, a, b, r) == 0)
        .collect();
    let mut factors: Vec<((u8, Field, Field), Vec<Field>)> = Vec::new();
    for &r in roots {
        if !zset.contains(&r) {
            factors.push(((0, r, 0), vec![fp.neg(x2_coord(fp, a, b, r)), 1]));
        }
    }
    for (i, &r) in roots.iter().enumerate() {
        for &s in roots.iter().skip(i + 1) {
            if zset.contains(&r) || zset.contains(&s) {
                let z = if zset.contains(&r) { r } else { s };
                let w = if z == r { s } else { r };
                if mult_of(w, roots, mults) == 2 && w != z {
                    factors.push(((1, z, w), ell_factor(fp, a, b, z, w)));
                }
                factors.push(((2, z, w), s3_at_roots(fp, a, b, r, s)));
            } else {
                factors.push(((3, r, s), s3_at_roots(fp, a, b, r, s)));
            }
        }
    }
    let mut event_roots: Vec<Field> = Vec::new();
    for (i, (tag1, f1)) in factors.iter().enumerate() {
        for (tag2, f2) in factors.iter().skip(i + 1) {
            if tag1.0 == 1 && tag2.0 == 2 && tag1.1 == tag2.1 && tag1.2 == tag2.2 {
                continue;
            }
            if let Some(xi) = linear_root(fp, &polynomial_gcd(fp, f1, f2)) {
                if !event_roots.contains(&xi) {
                    event_roots.push(xi);
                }
            }
        }
    }
    let curve_q = vec![b, a, 0, 1];
    for (i, &r) in roots.iter().enumerate() {
        for &s in roots.iter().skip(i + 1) {
            if zset.contains(&r) || zset.contains(&s) {
                continue;
            }
            let shared = polynomial_gcd(fp, &s3_at_roots(fp, a, b, r, s), &curve_q);
            if let Some(xi) = linear_root(fp, &shared) {
                if !event_roots.contains(&xi) {
                    event_roots.push(xi);
                }
            }
        }
    }
    event_roots.sort_unstable();
    event_roots
}

// --- Schema v9: O(N^2) group-law collision certificate ---
//
// Every collision event is a duplicate value in the explicit set
//   V = { x(P_r + P_s), x(P_r - P_s) : r < s }  union  { x(2 P_r) : r not
//   2-torsion }  union  { x in F_p : Q(x) = 0 }
// of size K^2 + |Q(F_p)| (K = N/2+1 = |roots|).  Computing V costs K^2
// point operations over F_{p^2} plus duplicate detection, replacing the
// O(N^4) pairwise-resultant (S4) scan.  Duplicates classify by tag:
//   diag + diag                 torsion shift LL (2P_r = +-2P_s)
//   diag_r + pair(s,t), r in    tripling (3P_r = -+P_t)
//   diag_r + pair(s,t), r not   triangle (2P_r = -+P_s +- P_t)
//   pair + pair, disjoint       rectangle (S4 relation)
//   pair + pair, adjacent       triangle
//   plain pair + Q-root         torsion singleton (P_r + P_s = +-T)
// The zero-gain duplicates are exactly the square-pair degeneracy
// (x(P_r+P_s) = x(P_r-P_s) iff a pair member is 2-torsion); when Q has
// three F_p-roots, the structural coincidence x(P_z+P_w) = x(T) for z,w
// both 2-torsion (a square pair at the third torsion root); and the
// diag+Q-root coincidence x(2P_r) = x(T), a 4-torsion point with
// 2P_r = +-T.  The last class is zero-gain because the Q-root value is
// not a determinant factor, so the cluster carries a single det-only
// factor (generic pole = actual pole); one occurs in the census
// (a=1: x(2P_990) = 1, i.e. 4P_990 = O).  The scan returns per-root
// (root, pole-law gain, duplicate-pair count) events matching the
// locus-model events, the structural zero-gain roots, and the 4-torsion
// zero-gain roots.  Roots are returned as F_{p^2} elements: every event
// observed on the endpoint line is F_p-rational, but the caller decides
// how to handle a non-rational group (Galois symmetry forces those into
// conjugate pairs).
//
// Schema v11 additionally returns the web relation lattice: each event
// root groups tags whose points share one x-coordinate (differing at
// most by a sign), and resolving the signs against the lifted points
// gives integer relations among the torus-root points.  The rank of
// that relation matrix counts the independent summation relations
// behind the web; a collision web of rank rho is the object the
// equidistribution heuristic H2 prices (Poisson mean Theta(N^4/p)),
// while the duplicate pairs and the gcd loss amplify deterministically
// from it (measured: D ~ 2.15 rho, loss ~ 5.00 rho over the full line).
#[derive(Clone)]
struct WebEvent {
    root: F2,
    gain: usize,
    // C(tags, 2): duplicate pairs among the deduplicated tags at this
    // root; the pole-law bound gain <= 6*(k-1) sums to loss <= 6*D.
    dup_pairs: usize,
    // Tags kept after the square-pair dedup: kind 0 = diag x(2P_r),
    // 1 = x(P_r+P_s), 2 = x(P_r-P_s), 3 = Q-root.
    tags: Vec<(u8, Field, Field)>,
}

// Fraction-free (Bareiss) rank of an integer relation matrix.  The
// matrices here are tiny (<= 32 rows, entries in {-4..4}), so the i64
// intermediate growth is bounded and the exact division holds.
fn relation_rank(rows: &[Vec<i64>]) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let cols = rows[0].len();
    let mut m: Vec<Vec<i64>> = rows.to_vec();
    let mut rank = 0_usize;
    let mut prev = 1_i64;
    for col in 0..cols {
        if rank >= m.len() {
            break;
        }
        let Some(piv) = (rank..m.len()).find(|&i| m[i][col] != 0) else {
            continue;
        };
        m.swap(rank, piv);
        let pivot_val = m[rank][col];
        for i in (rank + 1)..m.len() {
            let mi_col = m[i][col];
            for j in (col + 1)..cols {
                m[i][j] = (m[i][j] * pivot_val - mi_col * m[rank][j]) / prev;
            }
            m[i][col] = 0;
        }
        prev = pivot_val;
        rank += 1;
    }
    rank
}

#[allow(clippy::type_complexity)]
fn group_law_event_scan(
    fp: Fp,
    a: Field,
    b: Field,
    roots: &[Field],
    mults: &[usize],
) -> (Vec<WebEvent>, Vec<F2>, Vec<F2>, Vec<Vec<i64>>) {
    let zset: Vec<Field> = roots
        .iter()
        .copied()
        .filter(|&r| curve_cubic_at(fp, a, b, r) == 0)
        .collect();
    let mut torsion_roots = Vec::new();
    for x in 0..fp.p {
        if curve_cubic_at(fp, a, b, x) == 0 {
            torsion_roots.push(x);
        }
    }
    let pts: Vec<EcPoint> = roots
        .iter()
        .map(|&r| lift_root_point(fp, a, b, r))
        .collect();
    // Tags: kind 0 = diag x(2P_r), 1 = x(P_r+P_s), 2 = x(P_r-P_s), 3 = Q-root.
    // Each value carries its point (None for the constant Q-root values) so
    // that duplicate groups can be resolved into integer relations (v11).
    let mut vals: Vec<(F2, u8, Field, Field, Option<EcPoint>)> = Vec::new();
    for (i, &r) in roots.iter().enumerate() {
        if !zset.contains(&r) {
            let d = ec_double(fp, a, Some(pts[i])).expect("2P_r is not O off zset");
            vals.push((d.x, 0, r, 0, Some(d)));
        }
    }
    for i in 0..roots.len() {
        for j in i + 1..roots.len() {
            let r = roots[i];
            let s = roots[j];
            let sum = ec_add(fp, a, Some(pts[i]), Some(pts[j])).expect("sum is not O");
            vals.push((sum.x, 1, r, s, Some(sum)));
            let diff =
                ec_add(fp, a, Some(pts[i]), ec_neg(fp, Some(pts[j]))).expect("diff is not O");
            vals.push((diff.x, 2, r, s, Some(diff)));
        }
    }
    for &t in &torsion_roots {
        vals.push((F2 { re: t, im: 0 }, 3, t, 0, None));
    }
    let n = vals.len();
    let mut used = vec![false; n];
    let mut events: Vec<WebEvent> = Vec::new();
    let mut event_rows: Vec<Vec<Vec<i64>>> = Vec::new();
    let root_idx = |r: Field| roots.iter().position(|&x| x == r).expect("root");
    // Formal coefficient vector of a tag over the torus-root points:
    // diag r -> 2 e_r, sum (r,s) -> e_r + e_s, dif (r,s) -> e_r - e_s.
    let tag_vec = |kind: u8, r: Field, s: Field| -> Vec<i64> {
        let mut v = vec![0_i64; roots.len()];
        match kind {
            0 => v[root_idx(r)] += 2,
            1 => {
                v[root_idx(r)] += 1;
                v[root_idx(s)] += 1;
            }
            2 => {
                v[root_idx(r)] += 1;
                v[root_idx(s)] -= 1;
            }
            _ => {}
        }
        v
    };
    let mut structural_zero: Vec<F2> = Vec::new();
    let mut four_torsion: Vec<F2> = Vec::new();
    for i in 0..n {
        if used[i] {
            continue;
        }
        let mut group = vec![i];
        for j in i + 1..n {
            if !used[j] && vals[j].0 == vals[i].0 {
                used[j] = true;
                group.push(j);
            }
        }
        if group.len() == 1 {
            continue;
        }
        // Dedup the square-pair degeneracy: a pair touching zset has
        // x(P_r+P_s) = x(P_r-P_s); keep one representative tag.
        let mut tags: Vec<(u8, Field, Field)> = Vec::new();
        for &k in &group {
            let (_, kind, r, s, _) = vals[k];
            if kind == 2 && tags.contains(&(1, r, s)) {
                continue;
            }
            tags.push((kind, r, s));
        }
        if tags.len() == 1 {
            continue;
        }
        let diags: Vec<Field> = tags.iter().filter(|t| t.0 == 0).map(|t| t.1).collect();
        let mut pairs: Vec<(Field, Field)> = Vec::new();
        for t in &tags {
            if t.0 == 1 || t.0 == 2 {
                let pr = (t.1, t.2);
                if !pairs.contains(&pr) {
                    pairs.push(pr);
                }
            }
        }
        let torsions: Vec<Field> = tags.iter().filter(|t| t.0 == 3).map(|t| t.1).collect();
        let xi = vals[i].0;
        // Structural zero-gain: a pair with both members 2-torsion meets
        // the third torsion root (square pair at x(T)); pole gain is zero.
        // The same value shape with at least one non-2-torsion endpoint is
        // a genuine torsion-singleton event (P_r + P_s = +-T) and falls
        // through to the PairAt2Torsion factor table below.
        if !torsions.is_empty() && pairs.len() == 1 && diags.is_empty() {
            let (r, s) = pairs[0];
            if zset.contains(&r) && zset.contains(&s) {
                structural_zero.push(xi);
                continue;
            }
        }
        // 4-torsion coincidence: x(2P_r) = x(T) for a single diagonal.  Zero
        // gain: the torsion value is not a determinant factor, so the table
        // is the single simple diagonal and its generic pole equals its
        // actual pole.  Two diagonals at one root would be a torsion shift
        // (an event), so the diagonal must be unique here.
        if !diags.is_empty() && !torsions.is_empty() && pairs.is_empty() {
            assert_eq!(diags.len(), 1, "diag-torsion cluster has one diagonal");
            let r = diags[0];
            let table = [(FactorCat::Diag, mult_of(r, roots, mults), 0)];
            assert_eq!(gcd_gain(&table), 0, "diag-torsion is zero gain");
            four_torsion.push(xi);
            continue;
        }
        // Factor table for the pole-law gain.
        let mut table: Vec<(FactorCat, usize, usize)> = Vec::new();
        for &r in &diags {
            table.push((FactorCat::Diag, mult_of(r, roots, mults), 0));
        }
        let has_torsion = !torsions.is_empty();
        for &(r, s) in &pairs {
            if has_torsion && !zset.contains(&r) && !zset.contains(&s) {
                table.push((
                    FactorCat::PairAt2Torsion,
                    mult_of(r, roots, mults),
                    mult_of(s, roots, mults),
                ));
            } else {
                for (cat, mr, ms, _, _) in quad_event_factors(&zset, r, s, roots, mults) {
                    table.push((cat, mr, ms));
                }
            }
        }
        let gain = gcd_gain(&table);
        // Schema v11: resolve the duplicate group into integer relations
        // among the torus-root points.  Constant Q-root tags (kind 3) sit
        // in E[2] outside the point basis and are skipped; every pair of
        // remaining tags differs at most by a sign on the shared point.
        // Rows are emitted in the sorted event order at the end.
        let mut rows: Vec<Vec<i64>> = Vec::new();
        let mut base: Option<(EcPoint, Vec<i64>)> = None;
        for &(kind, r, s) in &tags {
            if kind == 3 {
                continue;
            }
            let pt = group
                .iter()
                .map(|&k| vals[k])
                .find(|&(_, kd, rr, ss, _)| {
                    kd == kind && rr == r && (kind != 1 && kind != 2 || ss == s)
                })
                .and_then(|(_, _, _, _, p)| p)
                .expect("event tag has a point");
            let v = tag_vec(kind, r, s);
            match &base {
                None => base = Some((pt, v)),
                Some((bp, bv)) => {
                    let eps = if pt == *bp {
                        1_i64
                    } else {
                        assert_eq!(
                            Some(pt),
                            ec_neg(fp, Some(*bp)),
                            "duplicate tags share the point up to sign"
                        );
                        -1_i64
                    };
                    rows.push(v.iter().zip(bv.iter()).map(|(x, y)| x - eps * y).collect());
                }
            }
        }
        events.push(WebEvent {
            root: xi,
            gain,
            dup_pairs: tags.len() * (tags.len() - 1) / 2,
            tags,
        });
        event_rows.push(rows);
    }
    let mut order: Vec<usize> = (0..events.len()).collect();
    order.sort_by_key(|&i| (events[i].root.re, events[i].root.im));
    let mut sorted_events: Vec<WebEvent> = Vec::with_capacity(events.len());
    let mut relations: Vec<Vec<i64>> = Vec::new();
    for i in order {
        sorted_events.push(events[i].clone());
        relations.extend(event_rows[i].iter().cloned());
    }
    structural_zero.sort_by_key(|x| (x.re, x.im));
    four_torsion.sort_by_key(|x| (x.re, x.im));
    (sorted_events, structural_zero, four_torsion, relations)
}

// Combined v8 census-case assertion: one interpolation profile per curve
// checks the degrees, determinant blindness, the structural template
// division, the exact extra collision factor predicted by the locus model,
// and the pole law with nullity at every predicted event root.
#[allow(clippy::too_many_arguments)]
fn assert_locus_census_case(
    label: &str,
    fp: Fp,
    a: Field,
    b: Field,
    roots: &[Field],
    multiplicities: &[usize],
    double_roots: &[Field],
    events: &[(Field, Vec<(FactorCat, usize, usize)>)],
    zero_events: &[(Field, Vec<(FactorCat, usize, usize)>)],
    expected_degrees: (usize, usize, usize),
) {
    let replay = SemaevReplay::new(fp, 16, a, b);
    let profile = determinant_cofactor_profile(&replay, 560);
    let (det_deg, cof_deg, gcd_deg) = expected_degrees;
    assert_eq!(degree(&profile.determinant), det_deg, "{label}: det degree");
    assert_eq!(
        degree(&profile.cofactor),
        cof_deg,
        "{label}: cofactor degree"
    );
    assert_eq!(degree(&profile.gcd), gcd_deg, "{label}: gcd degree");
    let det_t = det_block_template(fp, a, b, roots, multiplicities);
    let (quotient, remainder) = polynomial_divmod(fp, &profile.determinant, &det_t);
    assert!(
        remainder.iter().all(|&c| c == 0),
        "{label}: block template divides det"
    );
    let mut quotient = quotient;
    trim_poly(&mut quotient);
    assert_eq!(
        quotient.len(),
        1,
        "{label}: det is a unit times block product"
    );
    let mut template = generic_gcd_template(fp, a, b, roots, multiplicities, None);
    for &w in roots {
        if curve_cubic_at(fp, a, b, w) == 0 {
            template = polynomial_multiply(
                fp,
                &template,
                &replacement_general(fp, a, b, w, double_roots),
            );
        }
    }
    let mut template = monic_scale(fp, &template);
    trim_poly(&mut template);
    let (mut extra, remainder) = polynomial_divmod(fp, &profile.gcd, &template);
    assert!(
        remainder.iter().all(|&c| c == 0),
        "{label}: structural template divides gcd"
    );
    trim_poly(&mut extra);
    let extra = monic_scale(fp, &extra);
    let mut expected = vec![1];
    for (xi, factors) in events {
        let gain = gcd_gain(factors);
        if gain > 0 {
            expected = polynomial_multiply(
                fp,
                &expected,
                &polynomial_pow(fp, &vec![fp.neg(*xi), 1], gain),
            );
        }
    }
    assert_eq!(extra, expected, "{label}: extra collision factor");
    let dim = 16 * 16;
    for (xi, factors) in events.iter().chain(zero_events.iter()) {
        let xi = *xi;
        let v_det = poly_valuation(fp, &profile.determinant, xi);
        let v_cof = poly_valuation(fp, &profile.cofactor, xi);
        let v_gcd = poly_valuation(fp, &profile.gcd, xi);
        let v_tmp = poly_valuation(fp, &template, xi);
        let pred_det: usize = factors
            .iter()
            .map(|&(cat, m_r, m_s)| factor_det_val(&cat, m_r, m_s))
            .sum();
        let pole_max: usize = factors
            .iter()
            .map(|&(cat, m_r, m_s)| pole_order(&cat, m_r, m_s))
            .max()
            .expect("at least one factor");
        let pred_nullity: usize = factors
            .iter()
            .map(|&(cat, m_r, m_s)| factor_nullity(&cat, m_r, m_s))
            .sum();
        assert_eq!(v_det, pred_det, "{label} root {xi}: det valuation");
        assert_eq!(v_cof, v_det - pole_max, "{label} root {xi}: cofactor law");
        assert_eq!(
            v_gcd - v_tmp,
            gcd_gain(factors),
            "{label} root {xi}: gain law"
        );
        let matrix = semaev_matrix_at(fp, &replay.m0, &replay.m1, &replay.m2, xi);
        let nullity = nullity_of(fp, &matrix, dim);
        assert_eq!(nullity, pred_nullity, "{label} root {xi}: nullity");
    }
    println!(
        "{label}: det={det_deg} cofactor={cof_deg} gcd={gcd_deg} events={} det_only={}",
        events.len(),
        zero_events.len()
    );
}

fn assert_profile_n(
    label: &str,
    fp: Fp,
    n: usize,
    max_degree: usize,
    a: Field,
    b: Field,
    expected_degrees: (usize, usize, usize, usize, usize),
    expected_gcd: Vec<Field>,
) {
    let replay = SemaevReplay::new(fp, n, a, b);
    let profile = determinant_cofactor_profile(&replay, max_degree);
    let (det_deg, cof_deg, gcd_deg, num_deg, den_deg) = expected_degrees;
    assert_eq!(
        degree(&profile.determinant),
        det_deg,
        "{label}: determinant degree"
    );
    assert_eq!(
        degree(&profile.cofactor),
        cof_deg,
        "{label}: cofactor degree"
    );
    assert_eq!(degree(&profile.gcd), gcd_deg, "{label}: gcd degree");
    assert_eq!(
        degree(&profile.cofactor) - gcd_deg,
        num_deg,
        "{label}: numerator degree"
    );
    assert_eq!(
        degree(&profile.determinant) - gcd_deg,
        den_deg,
        "{label}: denominator degree"
    );
    assert_eq!(profile.gcd, expected_gcd, "{label}: gcd template");
    println!("{label}: det={det_deg} cofactor={cof_deg} gcd={gcd_deg} reduced={num_deg}/{den_deg}");
}

fn assert_profile(
    label: &str,
    fp: Fp,
    a: Field,
    b: Field,
    expected_degrees: (usize, usize, usize, usize, usize),
    expected_gcd: Vec<Field>,
) {
    assert_profile_n(label, fp, 8, 130, a, b, expected_degrees, expected_gcd);
}

fn monic_scale(fp: Fp, polynomial: &[Field]) -> Vec<Field> {
    let inverse = fp
        .inv(*polynomial.last().expect("nonzero polynomial"))
        .expect("unit leading");
    polynomial.iter().map(|&c| fp.mul(c, inverse)).collect()
}

fn main() {
    println!("=== diagonal gcd replay (toy split moduli only) ===");
    println!("schema=aux-torus-diagonal-gcd-replay/v11");
    println!("standing=repository-native independent replay; no PCC claim");

    let fp191 = Fp::new(191);
    let roots191 = [0, 1, 67, 124, 190];
    let mult191 = [2_usize, 1, 2, 2, 1];

    // N=4 controls for the general even-N replacement-degree rule.  The
    // double-root set is {0}, so an endpoint line gains exactly one linear
    // replacement factor.
    let roots4 = [0, 1, 190];
    let mult4 = [2_usize, 1, 1];
    let expected4 = monic_scale(
        fp191,
        &generic_gcd_template(fp191, 1, 3, &roots4, &mult4, None),
    );
    assert_profile_n(
        "p191 N4 generic a=1 b=3",
        fp191,
        4,
        35,
        1,
        3,
        (26, 26, 11, 15, 15),
        expected4,
    );
    let b4 = fp191.neg(2); // b=-(a+1) for a=1
    let mut expected4_endpoint = generic_gcd_template(fp191, 1, b4, &roots4, &mult4, Some(1));
    expected4_endpoint =
        polynomial_multiply(fp191, &expected4_endpoint, &vec![fp191.sub(1, b4), 1]);
    assert_profile_n(
        "p191 N4 endpoint u=1 a=1",
        fp191,
        4,
        35,
        1,
        b4,
        (25, 25, 12, 13, 13),
        monic_scale(fp191, &expected4_endpoint),
    );

    for (a, b) in [(1, 3), (5, 7)] {
        let expected = monic_scale(
            fp191,
            &generic_gcd_template(fp191, a, b, &roots191, &mult191, None),
        );
        assert_profile(
            &format!("p191 generic a={a} b={b}"),
            fp191,
            a,
            b,
            (114, 114, 59, 55, 55),
            expected,
        );
    }

    for u in [1, 190] {
        for a in [1, 3, 4, 5] {
            let b = fp191.neg(fp191.mul(u, fp191.add(fp191.mul(u, u), a)));
            let mut expected = generic_gcd_template(fp191, a, b, &roots191, &mult191, Some(u));
            expected = polynomial_multiply(fp191, &expected, &replacement_endpoint(fp191, u, a, b));
            assert_profile(
                &format!("p191 endpoint u={u} a={a}"),
                fp191,
                a,
                b,
                (113, 113, 62, 51, 51),
                monic_scale(fp191, &expected),
            );
        }
    }

    for (u, other) in [(67, 124), (124, 67)] {
        for a in 1..=5 {
            let b = fp191.neg(fp191.mul(u, fp191.add(fp191.mul(u, u), a)));
            let mut expected = generic_gcd_template(fp191, a, b, &roots191, &mult191, Some(u));
            expected =
                polynomial_multiply(fp191, &expected, &replacement_interior(fp191, other, a, b));
            assert_profile(
                &format!("p191 interior u={u} a={a}"),
                fp191,
                a,
                b,
                (110, 112, 60, 52, 50),
                monic_scale(fp191, &expected),
            );
        }
    }

    for a in 1..=10 {
        let b = 0;
        let mut expected = generic_gcd_template(fp191, a, b, &roots191, &mult191, Some(0));
        expected = polynomial_multiply(fp191, &expected, &replacement_zero(fp191, a, a == 1));
        let gcd_degree = if a == 1 { 62 } else { 60 };
        let numerator_degree = if a == 1 { 50 } else { 52 };
        let denominator_degree = if a == 1 { 48 } else { 50 };
        assert_profile(
            &format!("p191 zero-root b=0 a={a}"),
            fp191,
            a,
            b,
            (110, 112, gcd_degree, numerator_degree, denominator_degree),
            monic_scale(fp191, &expected),
        );
    }

    let fp239 = Fp::new(239);
    let roots239 = [0, 1, 70, 169, 238];
    let mult239 = [2_usize, 1, 2, 2, 1];
    for (u, other, stable_a) in [(70, 169, [2_u64, 3, 6, 7]), (169, 70, [2, 3, 6, 7])] {
        for a in stable_a {
            let b = fp239.neg(fp239.mul(u, fp239.add(fp239.mul(u, u), a)));
            let mut expected = generic_gcd_template(fp239, a, b, &roots239, &mult239, Some(u));
            expected =
                polynomial_multiply(fp239, &expected, &replacement_interior(fp239, other, a, b));
            assert_profile(
                &format!("p239 interior u={u} a={a}"),
                fp239,
                a,
                b,
                (110, 112, 60, 52, 50),
                monic_scale(fp239, &expected),
            );
        }
    }
    for u in [1, 238] {
        for a in 1..=3 {
            let b = fp239.neg(fp239.mul(u, fp239.add(fp239.mul(u, u), a)));
            let mut expected = generic_gcd_template(fp239, a, b, &roots239, &mult239, Some(u));
            expected = polynomial_multiply(fp239, &expected, &replacement_endpoint(fp239, u, a, b));
            assert_profile(
                &format!("p239 endpoint u={u} a={a}"),
                fp239,
                a,
                b,
                (113, 113, 62, 51, 51),
                monic_scale(fp239, &expected),
            );
        }
    }

    // N=16 over p=991 (16 | p+1).  The determinant has degree 482, so the
    // replay needs p-1 > 482 sample points; p=191,239,431,479 cannot host it.
    let fp991 = Fp::new(991);
    let roots16 = [0_u64, 1, 58, 210, 357, 634, 781, 933, 990];
    let mult16 = [2_usize, 1, 2, 2, 2, 2, 2, 2, 1];
    let double16 = [0_u64, 58, 210, 357, 634, 781, 933];

    for (a, b) in [(1, 3), (5, 7)] {
        let expected = monic_scale(
            fp991,
            &generic_gcd_template(fp991, a, b, &roots16, &mult16, None),
        );
        assert_profile_n(
            &format!("p991 N16 generic a={a} b={b}"),
            fp991,
            16,
            560,
            a,
            b,
            (482, 482, 275, 207, 207),
            expected,
        );
    }

    // Generic single-line endpoint case: the degree rule N/2-1=7 holds.
    for u in [1_u64, 990] {
        let a = 3;
        let b = fp991.neg(fp991.mul(u, fp991.add(fp991.mul(u, u), a)));
        let mut expected = generic_gcd_template(fp991, a, b, &roots16, &mult16, Some(u));
        expected = polynomial_multiply(
            fp991,
            &expected,
            &replacement_general(fp991, a, b, u, &double16),
        );
        assert_profile_n(
            &format!("p991 N16 endpoint u={u} a={a}"),
            fp991,
            16,
            560,
            a,
            b,
            (481, 481, 282, 199, 199),
            monic_scale(fp991, &expected),
        );
    }

    // Interior double root: det drops m_u^2=4, cofactor drops 2, gcd gains
    // the degree-(N/2-2)=6 replacement.
    for a in [1_u64, 3] {
        let u = 58;
        let b = fp991.neg(fp991.mul(u, fp991.add(fp991.mul(u, u), a)));
        let mut expected = generic_gcd_template(fp991, a, b, &roots16, &mult16, Some(u));
        expected = polynomial_multiply(
            fp991,
            &expected,
            &replacement_general(fp991, a, b, u, &double16),
        );
        assert_profile_n(
            &format!("p991 N16 interior u={u} a={a}"),
            fp991,
            16,
            560,
            a,
            b,
            (478, 480, 280, 200, 198),
            monic_scale(fp991, &expected),
        );
    }

    // Zero double root b=0, nonspecial a.
    for a in [2_u64, 5] {
        let b = 0;
        let mut expected = generic_gcd_template(fp991, a, b, &roots16, &mult16, Some(0));
        expected = polynomial_multiply(
            fp991,
            &expected,
            &replacement_general(fp991, a, b, 0, &double16),
        );
        assert_profile_n(
            &format!("p991 N16 zero-root b=0 a={a}"),
            fp991,
            16,
            560,
            a,
            b,
            (478, 480, 280, 200, 198),
            monic_scale(fp991, &expected),
        );
    }

    // Secondary-collision layer at the N=16 endpoint u=1, a=1: the gcd gains
    // six extra degrees.  The extra factor is the square of a cubic whose
    // roots are shared between F_{-1,v} and the complementary pair
    // F_{v',v''} with {v,v',v''}={0,58,634}; i.e. the off-diagonal F_rs
    // family fails pairwise coprimality.  Verify the square structure.
    {
        let a = 1_u64;
        let u = 1_u64;
        let b = fp991.neg(fp991.mul(u, fp991.add(fp991.mul(u, u), a)));
        let replay = SemaevReplay::new(fp991, 16, a, b);
        let profile = determinant_cofactor_profile(&replay, 560);
        assert_eq!(degree(&profile.determinant), 481, "N16 a=1 det degree");
        assert_eq!(degree(&profile.cofactor), 481, "N16 a=1 cofactor degree");
        assert_eq!(degree(&profile.gcd), 288, "N16 a=1 gcd degree");
        let mut expected = generic_gcd_template(fp991, a, b, &roots16, &mult16, Some(u));
        expected = polynomial_multiply(
            fp991,
            &expected,
            &replacement_general(fp991, a, b, u, &double16),
        );
        let mut expected = monic_scale(fp991, &expected);
        trim_poly(&mut expected);
        let (extra, remainder) = polynomial_divmod(fp991, &profile.gcd, &expected);
        assert!(
            remainder.iter().all(|&c| c == 0),
            "extra divides actual gcd"
        );
        assert_eq!(degree(&extra), 6, "N16 a=1 extra degree");
        // extra is a perfect square: gcd(extra, extra') is its cubic root.
        let derivative = polynomial_derivative(fp991, &extra);
        let square_root = polynomial_gcd(fp991, &extra, &derivative);
        assert_eq!(degree(&square_root), 3, "N16 a=1 extra square-root degree");
        let reconstructed = polynomial_multiply(fp991, &square_root, &square_root);
        assert_eq!(extra, reconstructed, "N16 a=1 extra is a square");
        println!("p991 N16 endpoint u=1 a=1: secondary collision extra=cubic^2 gcd=288");
    }

    // Secondary-collision relations behind the N=16 endpoint anomalies,
    // verified over F_991^2 with delta=3.
    let fp991g = Fp::new(991);
    assert_relation(
        fp991g,
        1,
        989, // b=-2
        &[
            (0, 0, 923, 1, 1),
            (58, 0, 399, 1, 1),
            (634, 0, 918, 1, 1),
            (990, 0, 179, 1, -1),
        ],
        "a=1 rectangle P0+P58+P634-P(-1)=O",
    );
    assert_relation(
        fp991g,
        2,
        988, // b=-3
        &[
            (58, 0, 923, 1, 1),
            (781, 0, 555, 2, -1),
            (933, 0, 179, 1, 1),
        ],
        "a=2 triangle P58-2P781+P933=O",
    );
    assert_relation(
        fp991g,
        4,
        986, // b=-5
        &[(0, 0, 803, 1, 1), (357, 0, 152, 2, -1), (634, 0, 4, 1, 1)],
        "a=4 triangle P0-2P357+P634=O",
    );
    assert_relation(
        fp991g,
        4,
        986, // b=-5
        &[
            (210, 0, 77, 1, 1),
            (357, 0, 152, 1, 1),
            (933, 0, 322, 2, -1),
        ],
        "a=4 triangle P210+P357-2P933=O",
    );
    // Census-case relations (see the census block below).  Each case is
    // generated by one or two independent low-weight summation relations;
    // the y-coordinates are real for quadratic-residue Q(u) and pure
    // imaginary (torus twist) for non-residue Q(u).
    assert_relation(
        fp991g,
        9,
        981, // b=-10
        &[(58, 0, 582, 3, 1), (210, 0, 1, 1, 1)],
        "a=9 tripling 3P58+P210=O",
    );
    assert_relation(
        fp991g,
        9,
        981, // b=-10
        &[(0, 0, 320, 1, 1), (210, 0, 1, 1, 1), (891, 0, 0, 1, 1)],
        "a=9 torsion P0+P210+T891=O (T in E[2])",
    );
    assert_relation(
        fp991g,
        11,
        979, // b=-12
        &[(0, 454, 0, 3, 1), (781, 817, 0, 1, 1)],
        "a=11 tripling 3P0+P781=O",
    );
    assert_relation(
        fp991g,
        11,
        979, // b=-12
        &[(58, 124, 0, 1, 1), (210, 809, 0, 1, 1), (288, 0, 0, 1, 1)],
        "a=11 torsion P58+P210+T288=O (T in E[2])",
    );
    assert_relation(
        fp991g,
        13,
        977, // b=-14
        &[
            (0, 278, 0, 1, 1),
            (781, 105, 0, 1, 1),
            (933, 505, 0, 1, 1),
            (990, 813, 0, 1, -1),
        ],
        "a=13 rectangle P0+P781+P933-P(-1)=O",
    );
    assert_relation(
        fp991g,
        13,
        977, // b=-14
        &[(634, 263, 0, 2, 1), (0, 278, 0, 1, 1), (58, 25, 0, 1, -1)],
        "a=13 triangle 2P634+P0-P58=O",
    );
    assert_relation(
        fp991g,
        13,
        977, // b=-14
        &[
            (781, 105, 0, 2, 1),
            (634, 263, 0, 1, -1),
            (933, 505, 0, 1, -1),
        ],
        "a=13 triangle 2P781-P634-P933=O",
    );
    assert_relation(
        fp991g,
        18,
        972, // b=-19
        &[
            (0, 0, 18, 1, 1),
            (1, 0, 0, 1, 1),
            (634, 0, 227, 1, 1),
            (990, 0, 623, 1, 1),
        ],
        "a=18 rectangle P0+P1+P634+P(-1)=O (P1 2-torsion)",
    );
    assert_relation(
        fp991g,
        18,
        972, // b=-19
        &[(58, 0, 310, 1, 1), (210, 0, 476, 1, 1), (1, 0, 0, 1, 1)],
        "a=18 torsion P58+P210+P1=O (P1 in E[2])",
    );
    assert_relation(
        fp991g,
        23,
        967, // b=-24
        &[
            (58, 273, 0, 1, 1),
            (210, 773, 0, 1, -1),
            (933, 534, 0, 1, 1),
            (990, 908, 0, 1, -1),
        ],
        "a=23 rectangle P58-P210+P933-P(-1)=O",
    );
    assert_relation(
        fp991g,
        28,
        962, // b=-29
        &[(0, 0, 208, 3, 1), (58, 0, 935, 1, -1)],
        "a=28 tripling 3P0-P58=O",
    );
    assert_relation(
        fp991g,
        28,
        962, // b=-29
        &[(0, 0, 208, 2, 1), (634, 0, 676, 1, -1), (990, 0, 152, 1, 1)],
        "a=28 triangle 2P0-P634+P(-1)=O",
    );
    assert_relation(
        fp991g,
        28,
        962, // b=-29
        &[
            (0, 0, 208, 1, 1),
            (58, 0, 935, 1, -1),
            (634, 0, 676, 1, 1),
            (990, 0, 152, 1, -1),
        ],
        "a=28 rectangle P0-P58+P634-P(-1)=O (tripling minus triangle)",
    );
    assert_relation(
        fp991g,
        32,
        958, // b=-33
        &[
            (210, 0, 770, 1, 1),
            (357, 0, 0, 1, 1),
            (634, 0, 797, 1, -1),
            (990, 0, 797, 1, -1),
        ],
        "a=32 rectangle P210+P357-P634-P(-1)=O (P357 2-torsion)",
    );
    assert_relation(
        fp991g,
        40,
        950, // b=-41
        &[
            (0, 522, 0, 1, 1),
            (210, 899, 0, 1, 1),
            (634, 45, 0, 1, 1),
            (990, 229, 0, 1, 1),
        ],
        "a=40 rectangle P0+P210+P634+P(-1)=O",
    );

    // Endpoint-line collision census at N=16 over p=991: full extra-factor
    // content of the gcd over the structural template (generic factors plus
    // one replacement per 2-torsion root).  Baselines: 282 with the single
    // endpoint line u=1; 287 at a=32 where u=357 is a second 2-torsion
    // root (interior replacement).  Gains decompose by relation type:
    //   rectangle (S4):        three partition roots, +2 each     -> +6
    //   triangle:              LQ root + adjacent-QQ root, +3 each -> +6
    //   torsion shift:         LL root +3, 2-torsion x-root +1    -> +4
    //   tripling 3P_r=+-P_s:   one adjacent-LQ root               -> +3
    //   a=28: tripling + triangle web (the rectangle is the dependent
    //         combo R1-R2); root gains (5,2,2,2)                 -> +11
    //   a=32: rectangle with interior 2-torsion vertex; partition
    //         gains (3,2,2)                                      -> +7 extra
    let census_cases: [(u64, (usize, usize, usize), &[(u64, usize)]); 8] = [
        (9, (481, 481, 289), &[(302, 3), (766, 3), (891, 1)]),
        (11, (481, 481, 289), &[(142, 3), (277, 3), (288, 1)]),
        (
            13,
            (481, 481, 300),
            &[
                (91, 2),
                (158, 3),
                (345, 3),
                (448, 3),
                (499, 2),
                (547, 3),
                (608, 2),
            ],
        ),
        (
            18,
            (481, 481, 292),
            &[(1, 1), (48, 2), (486, 2), (971, 2), (984, 3)],
        ),
        (23, (481, 481, 288), &[(67, 2), (849, 2), (857, 2)]),
        (
            28,
            (481, 481, 293),
            &[(329, 2), (456, 2), (490, 2), (540, 5)],
        ),
        (32, (477, 479, 294), &[(28, 3), (358, 2), (911, 2)]),
        (40, (481, 481, 288), &[(622, 2), (624, 2), (635, 2)]),
    ];
    for (a, degrees, extra_roots) in census_cases {
        let u = 1_u64;
        let b = fp991.neg(fp991.mul(u, fp991.add(fp991.mul(u, u), a)));
        assert_census_profile(
            &format!("p991 N16 endpoint census a={a}"),
            fp991,
            a,
            b,
            &roots16,
            &mult16,
            &double16,
            degrees,
            extra_roots,
        );
    }

    // Collision pole-order law at every census extra root: det is blind to
    // secondary collisions (det is a unit times the plain block product),
    // the cofactor valuation is the det valuation minus the largest pole
    // order, and the gcd gain over the structural template is the pole-order
    // sum minus the largest pole order.  Pole orders: diagonal 2*m-1;
    // simple pair m_r+m_s-1; square pair 2*(m_r+m_s-1) minus 1 when the
    // structural split factor is present; simple pair at the 2-torsion
    // x-coordinate m_r+m_s-2; replacement split factor 0.
    use FactorCat::{Diag, Ell, PairDouble, PairSimple};
    let collision_cases: [(u64, &[(u64, &[(FactorCat, usize, usize)])]); 8] = [
        (
            9,
            &[
                (302, &[(Diag, 2, 0), (PairSimple, 2, 2)]),
                (766, &[(Diag, 2, 0), (Diag, 2, 0)]),
                (891, &[(FactorCat::PairAt2Torsion, 2, 2)]),
            ],
        ),
        (
            11,
            &[
                (142, &[(Diag, 2, 0), (PairSimple, 2, 2)]),
                (277, &[(Diag, 2, 0), (Diag, 2, 0)]),
                (288, &[(FactorCat::PairAt2Torsion, 2, 2)]),
            ],
        ),
        (
            13,
            &[
                (91, &[(PairSimple, 2, 1), (PairSimple, 2, 2)]),
                (158, &[(PairSimple, 2, 2), (PairSimple, 2, 2)]),
                (345, &[(Diag, 2, 0), (PairSimple, 2, 2)]),
                (448, &[(Diag, 2, 0), (PairSimple, 2, 2)]),
                (499, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
                (547, &[(PairSimple, 2, 2), (PairSimple, 2, 2)]),
                (608, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
            ],
        ),
        (
            18,
            &[
                (1, &[(FactorCat::PairAt2Torsion, 2, 2)]),
                (
                    48,
                    &[
                        (PairSimple, 2, 1),
                        (PairDouble { ell: true }, 2, 1),
                        (Ell, 0, 0),
                    ],
                ),
                (
                    486,
                    &[(PairSimple, 2, 2), (PairDouble { ell: false }, 1, 1)],
                ),
                (
                    971,
                    &[
                        (PairDouble { ell: true }, 2, 1),
                        (PairSimple, 2, 1),
                        (Ell, 0, 0),
                    ],
                ),
                (984, &[(Diag, 2, 0), (Diag, 2, 0)]),
            ],
        ),
        (
            23,
            &[
                (67, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
                (849, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
                (857, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
            ],
        ),
        (
            28,
            &[
                (329, &[(PairSimple, 2, 1), (PairSimple, 2, 2)]),
                (456, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
                (490, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
                (540, &[(Diag, 2, 0), (PairSimple, 2, 2), (PairSimple, 2, 1)]),
            ],
        ),
        (
            32,
            &[
                (28, &[(PairSimple, 2, 2), (PairDouble { ell: false }, 2, 1)]),
                (
                    358,
                    &[
                        (PairDouble { ell: true }, 2, 2),
                        (PairSimple, 2, 1),
                        (Ell, 0, 0),
                    ],
                ),
                (
                    911,
                    &[
                        (PairSimple, 2, 1),
                        (PairDouble { ell: true }, 2, 2),
                        (Ell, 0, 0),
                    ],
                ),
            ],
        ),
        (
            40,
            &[
                (622, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
                (624, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
                (635, &[(PairSimple, 2, 2), (PairSimple, 2, 1)]),
            ],
        ),
    ];
    // Generic det-blindness control: no root lines, det degree 482.
    {
        let a = 1_u64;
        let b = 3_u64;
        let replay = SemaevReplay::new(fp991, 16, a, b);
        let profile = determinant_cofactor_profile(&replay, 560);
        let det_t = det_block_template(fp991, a, b, &roots16, &mult16);
        let (quotient, remainder) = polynomial_divmod(fp991, &profile.determinant, &det_t);
        assert!(
            remainder.iter().all(|&c| c == 0),
            "generic det block product"
        );
        let mut quotient = quotient;
        trim_poly(&mut quotient);
        assert_eq!(
            quotient.len(),
            1,
            "generic det is a unit times block product"
        );
        println!("p991 N16 generic a=1 b=3: det is a unit times the block product");
    }
    for (a, collision_roots) in collision_cases {
        let u = 1_u64;
        let b = fp991.neg(fp991.mul(u, fp991.add(fp991.mul(u, u), a)));
        assert_collision_law(
            &format!("p991 N16 collision law a={a}"),
            fp991,
            a,
            b,
            &roots16,
            &mult16,
            &double16,
            collision_roots,
        );
    }

    // ---- Collision locus census (schema v8) ----
    // Build the 738 collision-condition loci as symbolic polynomials in `a`
    // on the endpoint line b = -(a+1), assert the exact degree census and
    // properness, then reproduce the full measured census at a = 1..40 from
    // the locus roots: predicted events with pole-law gains must match the
    // measured gcd at every curve, and the independent event scan must find
    // exactly the predicted event roots.
    let locus_census = build_locus_census(fp991, &roots16);
    {
        let mut counts = [0_usize; 4];
        let mut triangle_deg3 = 0_usize;
        for locus in &locus_census {
            let d = degree(&locus.poly);
            match locus.kind {
                LocusKind::Torsion => {
                    assert_eq!(d, 3, "torsion locus degree");
                    counts[0] += 1;
                }
                LocusKind::Rectangle => {
                    assert_eq!(d, 4, "rectangle locus degree");
                    counts[1] += 1;
                }
                LocusKind::Triangle => {
                    assert!(d == 3 || d == 4, "triangle locus degree");
                    counts[2] += 1;
                    if d == 3 {
                        triangle_deg3 += 1;
                    }
                }
                LocusKind::Tripling => {
                    assert_eq!(d, 4, "tripling locus degree");
                    counts[3] += 1;
                }
            }
        }
        assert_eq!(counts[0], 36, "torsion locus count");
        assert_eq!(counts[1], 378, "rectangle locus count");
        assert_eq!(counts[2], 252, "triangle locus count");
        assert_eq!(triangle_deg3, 2, "degree-3 triangle loci");
        assert_eq!(counts[3], 72, "tripling locus count");
        println!(
            "p991 N16 locus census: 738 loci proper; degrees torsion 3, rectangle 4, triangle 4 (two at 3), tripling 4"
        );
    }
    // Expected total gains per carrier from the locus model; the measured
    // gcd degrees below independently confirm every entry.
    let expected_gains: [(u64, usize); 23] = [
        (1, 6),
        (2, 6),
        (4, 12),
        (7, 6),
        (8, 12),
        (9, 7),
        (11, 7),
        (13, 18),
        (15, 4),
        (16, 6),
        (18, 10),
        (21, 6),
        (23, 6),
        (25, 6),
        (27, 6),
        (28, 11),
        (30, 6),
        (32, 7),
        (33, 8),
        (34, 10),
        (37, 10),
        (39, 6),
        (40, 6),
    ];
    for a in 1..=40_u64 {
        let b = fp991.neg(fp991.add(a, 1));
        let (events, zero_events) =
            predicted_collision_events(fp991, a, b, &roots16, &mult16, &locus_census);
        let total: usize = events.iter().map(|(_, table)| gcd_gain(table)).sum();
        let expected_total = expected_gains
            .iter()
            .find(|(x, _)| *x == a)
            .map(|(_, gain)| *gain)
            .unwrap_or(0);
        assert_eq!(total, expected_total, "locus census a={a}: total gain");
        assert!(
            zero_events.is_empty(),
            "locus census a={a}: no zero-gain events"
        );
        let (det_deg, cof_deg, baseline) = if a == 32 {
            (477, 479, 287)
        } else {
            (481, 481, 282)
        };
        assert_locus_census_case(
            &format!("p991 N16 locus census a={a}"),
            fp991,
            a,
            b,
            &roots16,
            &mult16,
            &double16,
            &events,
            &zero_events,
            (det_deg, cof_deg, baseline + total),
        );
        let measured = measured_event_roots(fp991, a, b, &roots16, &mult16);
        let predicted: Vec<Field> = events.iter().map(|(xi, _)| *xi).collect();
        assert_eq!(measured, predicted, "locus census a={a}: event roots");
        // Schema v9: the O(N^2) group-law certificate scan reproduces the
        // same events with the same per-root pole-law gains. Zero-gain
        // duplicates are structural (square pair at the third torsion root)
        // or 4-torsion (single diagonal meeting a Q-root; the Q-root is not
        // a determinant factor, so a single det-only factor gives gain 0).
        let (scan_events, structural_zero, four_torsion, _) =
            group_law_event_scan(fp991, a, b, &roots16, &mult16);
        let rational = |v: &[WebEvent]| -> Vec<(Field, usize)> {
            v.iter()
                .map(|e| {
                    assert_eq!(e.root.im, 0, "locus census a={a}: event roots are rational");
                    (e.root.re, e.gain)
                })
                .collect()
        };
        let zero_re = |v: &[F2]| -> Vec<Field> {
            v.iter()
                .map(|x| {
                    assert_eq!(x.im, 0, "locus census a={a}: zero-gain roots rational");
                    x.re
                })
                .collect()
        };
        let expected_events: Vec<(Field, usize)> = events
            .iter()
            .map(|(xi, table)| (*xi, gcd_gain(table)))
            .collect();
        assert_eq!(
            rational(&scan_events),
            expected_events,
            "locus census a={a}: group-law certificate scan"
        );
        let structural_zero = zero_re(&structural_zero);
        let four_torsion = zero_re(&four_torsion);
        if !structural_zero.is_empty() {
            println!("p991 N16 locus scan a={a}: structural zero-gain roots {structural_zero:?}");
        }
        if !four_torsion.is_empty() {
            println!("p991 N16 locus scan a={a}: 4-torsion zero-gain roots {four_torsion:?}");
        }
    }
    println!(
        "p991 N16 locus census: 23 carriers and 17 silent curves reproduced; no zero-gain events"
    );
    println!(
        "p991 N16 certificate scan: O(K^2) point operations (K=9, |V|=81+|Q(F_p)|) reproduce the census at a=1..40"
    );

    // ---- Loss-distribution census (schema v10) ----
    // Certificate role reduction: downstream stages consume the reduced
    // fraction q_top = C/D, and gcd reduction never changes the function;
    // collision events only shrink the reduced representation.  The
    // certificate's sole job is therefore to bound the loss
    //   L(curve) = baseline_gcd_degree - actual_gcd_degree
    // away from total collapse (the top-socle vanishing locus, controlled
    // independently by the nonvanishing theorem and target shifts).  By
    // the pole-order law with root multiplicities m <= 2, every event root
    // carries gain O(1) whenever O(1) factors meet there; under the
    // equidistribution heuristic H2 for the values x(P_r +- P_s) the
    // duplicate pairs are Poisson with mean Theta(N^4/p) = Theta(N) at
    // scale p = Theta(N^3), so Markov gives L <= N^{1+eps} w.h.p.  The
    // exact O(N^2) scan is thus demoted to a diagnostic; the critical
    // path uses an O(N) structural baseline plus an O(1) post-hoc degree
    // readout with retry on excess loss.  This census measures the actual
    // loss distribution over the FULL endpoint line a = 1..p-1 to
    // validate the equidistribution input and the tail.
    let mut curves = 0_usize;
    let mut singular = 0_usize;
    let mut carriers = 0_usize;
    let mut total_loss = 0_usize;
    let mut total_roots = 0_usize;
    let mut max_loss = 0_usize;
    let mut max_loss_at: Vec<u64> = Vec::new();
    let mut max_loss_events: Vec<WebEvent> = Vec::new();
    let mut structural_total = 0_usize;
    let mut four_torsion_total = 0_usize;
    let mut nonrational = 0_usize;
    let mut loss_hist = [0_usize; 64];
    let mut root_hist = [0_usize; 16];
    let mut dup_hist = [0_usize; 32];
    let mut rank_hist = [0_usize; 10];
    let mut total_dup = 0_usize;
    let mut sum_rho_d = 0_i64;
    let mut sum_rho2 = 0_i64;
    let mut sum_d_loss = 0_i64;
    let mut sum_d2 = 0_i64;
    let mut sum_rho_loss = 0_i64;
    let mut max_dup = 0_usize;
    let mut max_dup_at = 0_u64;
    // Worst loss-per-duplicate-pair ratio, kept as an exact fraction.
    let mut max_ld_num = 0_usize;
    let mut max_ld_den = 1_usize;
    let mut locus_hits_total = 0_usize;
    let mut locus_zero_curves = 0_usize;
    for a in 1..fp991.p {
        let b = fp991.neg(fp991.add(a, 1));
        let a3 = fp991.mul(fp991.mul(a, a), a);
        let b2 = fp991.mul(b, b);
        if fp991.add(fp991.mul(4, a3), fp991.mul(27, b2)) == 0 {
            singular += 1;
            continue;
        }
        curves += 1;
        let (events, structural_zero, four_torsion, relations) =
            group_law_event_scan(fp991, a, b, &roots16, &mult16);
        structural_total += structural_zero.len();
        four_torsion_total += four_torsion.len();
        let mut loss = 0_usize;
        for e in &events {
            if e.root.im != 0 {
                nonrational += 1;
            }
            loss += e.gain;
        }
        // Schema v11: duplicate-pair count D and relation-lattice rank.
        // The pole-law bound gain <= 6(k-1) per root sums to loss <= 6D;
        // the rank counts the independent summation relations that H2
        // prices, and the web geometry amplifies deterministically
        // (measured below: D ~ 2.15 rho, loss ~ 5.00 rho).
        let dup: usize = events.iter().map(|e| e.dup_pairs).sum();
        let rank = relation_rank(&relations);
        total_dup += dup;
        dup_hist[dup.min(31)] += 1;
        rank_hist[rank.min(9)] += 1;
        sum_rho_d += rank as i64 * dup as i64;
        sum_rho2 += rank as i64 * rank as i64;
        sum_d_loss += dup as i64 * loss as i64;
        sum_d2 += dup as i64 * dup as i64;
        sum_rho_loss += rank as i64 * loss as i64;
        if dup > max_dup {
            max_dup = dup;
            max_dup_at = a;
        }
        if dup > 0 && loss * max_ld_den > max_ld_num * dup {
            max_ld_num = loss;
            max_ld_den = dup;
        }
        total_roots += events.len();
        total_loss += loss;
        if loss > 0 {
            carriers += 1;
        }
        if loss > max_loss {
            max_loss = loss;
            max_loss_at = vec![a];
            max_loss_events = events.clone();
        } else if loss == max_loss {
            max_loss_at.push(a);
        }
        loss_hist[loss.min(63)] += 1;
        root_hist[events.len().min(15)] += 1;
        // Consistency with the verified a=1..40 table.
        let expected = expected_gains
            .iter()
            .find(|(x, _)| *x == a)
            .map(|(_, g)| *g)
            .unwrap_or(0);
        if a <= 40 {
            assert_eq!(loss, expected, "loss census a={a}: matches v9 table");
        }
        // Locus-model cross-check: count the symbolic loci vanishing at
        // this curve, to compare with the measured event-root count.
        let hits = locus_census
            .iter()
            .filter(|l| poly_eval(fp991, &l.poly, a) == 0)
            .count();
        locus_hits_total += hits;
        if hits == 0 {
            locus_zero_curves += 1;
        }
    }
    let mean_roots = total_roots as f64 / curves as f64;
    let mean_loss = total_loss as f64 / curves as f64;
    println!(
        "p991 N16 loss census: {curves} nonsingular curves on the endpoint line ({singular} singular skipped)"
    );
    println!(
        "p991 N16 loss census: {carriers} carriers ({:.1}%), {total_roots} event roots, mean roots {mean_roots:.3}, mean loss {mean_loss:.2}",
        100.0 * carriers as f64 / curves as f64
    );
    let hist: Vec<String> = loss_hist
        .iter()
        .enumerate()
        .filter(|(_, c)| **c > 0)
        .map(|(l, c)| format!("{l}:{c}"))
        .collect();
    println!(
        "p991 N16 loss census: loss histogram (loss:curves) {}",
        hist.join(" ")
    );
    let rhist: Vec<String> = root_hist
        .iter()
        .enumerate()
        .filter(|(_, c)| **c > 0)
        .map(|(l, c)| format!("{l}:{c}"))
        .collect();
    println!(
        "p991 N16 loss census: event-root histogram (roots:curves) {}",
        rhist.join(" ")
    );
    println!(
        "p991 N16 loss census: max loss {max_loss} at a={max_loss_at:?}; structural zero-gain {structural_total}, 4-torsion zero-gain {four_torsion_total}, nonrational {nonrational}"
    );
    let max_ev: Vec<String> = max_loss_events
        .iter()
        .map(|e| format!("({},{})", e.root.re, e.gain))
        .collect();
    println!(
        "p991 N16 loss census: max-loss event profile (root,gain) {}",
        max_ev.join(" ")
    );
    let p0 = root_hist[0] as f64 / curves as f64;
    println!(
        "p991 N16 loss census: P(0 event roots) {p0:.3} vs Poisson exp(-{mean_roots:.3}) = {:.3}",
        (-mean_roots).exp()
    );
    let mean_hits = locus_hits_total as f64 / curves as f64;
    println!(
        "p991 N16 loss census: locus model mean hits {mean_hits:.3} (degree sum/p = {:.3}), P(0 locus hits) {:.3}",
        2916.0 / 991.0,
        locus_zero_curves as f64 / curves as f64
    );
    println!(
        "p991 N16 loss census: mean loss fraction of the 282-degree line template {:.2}%, max {:.2}%",
        100.0 * mean_loss / 282.0,
        100.0 * max_loss as f64 / 282.0
    );
    for tau in [0_usize, 6, 12, 18, 24, 30] {
        let ok: usize = loss_hist[..=tau].iter().sum();
        let q = 1.0 - ok as f64 / curves as f64;
        println!(
            "p991 N16 loss census: retry tau={tau}: P(loss>tau)={q:.4}, expected trials {:.4}",
            1.0 / (1.0 - q)
        );
    }

    // Schema v11 aggregate asserts: exact duplicate-pair and rank
    // statistics of the full-line web census (cross-checked against an
    // independent Python re-implementation of the scan).
    assert_eq!(total_dup, 1931, "web census: total duplicate pairs");
    assert_eq!(
        dup_hist,
        [
            438, 43, 207, 114, 65, 47, 22, 14, 15, 5, 6, 3, 2, 1, 1, 0, 2, 1, 1, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 1
        ],
        "web census: duplicate-pair histogram"
    );
    assert_eq!(
        rank_hist,
        [438, 294, 166, 70, 14, 3, 2, 1, 0, 0],
        "web census: relation-rank histogram"
    );
    assert_eq!(sum_rho_d, 4315, "web census: sum rho*D");
    assert_eq!(sum_rho2, 2008, "web census: sum rho^2");
    assert_eq!(sum_d_loss, 23905, "web census: sum D*loss");
    assert_eq!(sum_d2, 10657, "web census: sum D^2");
    assert_eq!(sum_rho_loss, 10031, "web census: sum rho*loss");
    assert_eq!(max_dup, 31, "web census: max duplicate pairs");
    assert_eq!(max_dup_at, 243, "web census: max duplicate pairs at a=243");
    let mean_dup = total_dup as f64 / curves as f64;
    let mean_rank = rank_hist
        .iter()
        .enumerate()
        .map(|(r, c)| r * c)
        .sum::<usize>() as f64
        / curves as f64;
    println!(
        "p991 N16 web census: D (duplicate pairs) mean {mean_dup:.2}, max {max_dup} at a={max_dup_at}; relation rank mean {mean_rank:.3}, max 7"
    );
    println!(
        "p991 N16 web census: regressions D ~ {:.2} rho, loss ~ {:.2} D, loss ~ {:.2} rho",
        sum_rho_d as f64 / sum_rho2 as f64,
        sum_d_loss as f64 / sum_d2 as f64,
        sum_rho_loss as f64 / sum_rho2 as f64
    );
    assert_eq!(
        max_ld_num,
        3 * max_ld_den,
        "web census: worst loss/D ratio is exactly 3"
    );
    println!(
        "p991 N16 web census: loss <= 6D holds everywhere (worst loss/D = 3); at the max-loss web a=243 the bound 6*D has {:.2}x slack",
        6.0 * max_dup as f64 / 58.0
    );

    // ---- Web classification (schema v11): the a=243 max-loss web ----
    // The worst curve of the full-line census (loss 58, 20 event roots)
    // is a rank-6 relation lattice: every one of its 24 event relations
    // is an integer combination of six low-weight generators (five
    // rectangles and one triangle), verified in the group below.  The
    // gain-10 root x=148 has five incident pairs, and its four tag
    // relations are precisely the independent generators G0,G1,G2,G3:
    // the per-root factor count k-1 equals the relation rank that root
    // contributes, so clumping never breaks the first-moment bound
    // loss <= 6D with E[D] = Theta(N^4/p) = Theta(N) under H2.
    let a243 = 243_u64;
    let b243 = fp991.neg(fp991.add(a243, 1));
    let (web_events, _, _, web_relations) =
        group_law_event_scan(fp991, a243, b243, &roots16, &mult16);
    let web_profile: Vec<(u64, usize, usize)> = web_events
        .iter()
        .map(|e| (e.root.re, e.gain, e.dup_pairs))
        .collect();
    let expected_profile: [(u64, usize, usize); 20] = [
        (83, 2, 1),
        (141, 2, 1),
        (148, 10, 10),
        (160, 2, 1),
        (244, 2, 1),
        (259, 3, 1),
        (410, 3, 1),
        (415, 2, 1),
        (437, 2, 1),
        (508, 3, 1),
        (564, 3, 1),
        (598, 2, 1),
        (631, 2, 1),
        (675, 3, 1),
        (746, 3, 1),
        (830, 1, 1),
        (869, 5, 3),
        (892, 3, 1),
        (897, 2, 1),
        (959, 3, 1),
    ];
    assert_eq!(web_profile, expected_profile, "a=243 web event profile");
    // Full tag structure of the web: the incident pairs/diagonals at
    // every event root (kind 0 = diag 2P_r, 1 = P_r+P_s, 2 = P_r-P_s).
    let expected_tags: [[(u8, u64, u64); 5]; 20] = [
        [(1, 0, 990), (1, 58, 210), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(2, 0, 933), (2, 58, 990), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [
            (1, 0, 58),
            (1, 1, 933),
            (1, 210, 990),
            (1, 357, 634),
            (1, 933, 990),
        ],
        [(1, 0, 210), (1, 58, 990), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(1, 1, 210), (2, 933, 990), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(0, 781, 0), (2, 58, 634), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(1, 1, 634), (2, 357, 933), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(1, 357, 933), (1, 634, 990), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(2, 0, 990), (2, 58, 933), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(2, 58, 781), (1, 634, 781), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(1, 1, 357), (2, 634, 933), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(2, 210, 357), (2, 634, 990), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(1, 357, 990), (1, 634, 933), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(1, 0, 357), (1, 58, 634), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(1, 0, 1), (1, 58, 933), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(0, 990, 0), (1, 210, 933), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(0, 933, 0), (1, 1, 990), (2, 210, 933), (9, 9, 9), (9, 9, 9)],
        [(1, 0, 933), (1, 1, 58), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(2, 210, 634), (2, 357, 990), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
        [(1, 0, 634), (1, 58, 357), (9, 9, 9), (9, 9, 9), (9, 9, 9)],
    ];
    for (i, e) in web_events.iter().enumerate() {
        let want = &expected_tags[i];
        let k = e.tags.len();
        assert!(k <= 5, "a=243 root {}: at most 5 tags", e.root.re);
        for j in 0..k {
            assert_eq!(
                e.tags[j],
                (want[j].0, want[j].1, want[j].2),
                "a=243 root {}: tag {j}",
                e.root.re
            );
        }
    }
    assert_eq!(web_relations.len(), 24, "a=243: 24 event relations");
    assert_eq!(relation_rank(&web_relations), 6, "a=243 web rank");
    // Six generators: five rectangles and one triangle among the
    // torus-root points (P_1 is 2-torsion at a=243).
    let generators: [[i64; 9]; 6] = [
        // G0: P_0 + P_58 + P_210 + P_990 = O        (rectangle, root 83)
        [1, 0, 1, 1, 0, 0, 0, 0, 1],
        // G1: P_0 + P_58 = P_933 + P_990            (rectangle, roots 141/148)
        [1, 0, 1, 0, 0, 0, 0, -1, -1],
        // G2: P_0 + P_1 + P_58 + P_933 = O          (rectangle through P_1 in E[2], root 148)
        [1, 1, 1, 0, 0, 0, 0, 1, 0],
        // G3: P_0 + P_58 + P_357 + P_634 = O        (rectangle, root 148)
        [1, 0, 1, 0, 1, 1, 0, 0, 0],
        // G4: P_933 = P_1 + P_210 + P_990           (rectangle, root 244)
        [0, -1, 0, -1, 0, 0, 0, 1, -1],
        // G5: 2 P_781 = P_58 - P_634                (triangle, root 259)
        [0, 0, 1, 0, 0, -1, -2, 0, 0],
    ];
    let pts243: Vec<EcPoint> = roots16
        .iter()
        .map(|&r| lift_root_point(fp991, a243, b243, r))
        .collect();
    let eval_relation = |v: &[i64; 9]| -> bool {
        let mut acc: Option<EcPoint> = None;
        for (i, &c) in v.iter().enumerate() {
            if c == 0 {
                continue;
            }
            let p = if c > 0 {
                Some(pts243[i])
            } else {
                ec_neg(fp991, Some(pts243[i]))
            };
            let mut term: Option<EcPoint> = None;
            for _ in 0..c.unsigned_abs() {
                term = ec_add(fp991, a243, term, p);
            }
            acc = ec_add(fp991, a243, acc, term);
        }
        acc.is_none()
    };
    for (j, g) in generators.iter().enumerate() {
        assert!(eval_relation(g), "a=243 generator G{j} holds in the group");
    }
    let gen_rows: Vec<Vec<i64>> = generators.iter().map(|g| g.to_vec()).collect();
    assert_eq!(relation_rank(&gen_rows), 6, "a=243 generators independent");
    // Integer dependency certificates: every event relation is a
    // Z-combination of the six generators, and the certificate rows at
    // positions {0,1,2,4,7,8} are the unit vectors, so the relation
    // lattice is exactly the saturated Z-span of G0..G5.
    let certificates: [[i64; 6]; 24] = [
        [1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [1, 0, 0, 0, 0, 0],
        [0, 0, 0, 1, 0, 0],
        [0, -1, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1],
        [-1, 0, 0, 1, -1, 0],
        [0, -1, 0, 1, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, -1],
        [-1, 0, 0, 1, -1, 0],
        [-1, 0, 0, 1, 0, 0],
        [0, -1, 0, 1, 0, 0],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [1, -1, 0, 0, 0, 0],
        [0, -1, 1, 0, 0, 0],
        [0, 1, -1, 0, -1, 0],
        [0, 0, 1, 0, 0, 0],
        [-1, 0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0, 0],
    ];
    for (i, row) in web_relations.iter().enumerate() {
        let mut expect = vec![0_i64; 9];
        for (j, &c) in certificates[i].iter().enumerate() {
            for (k, e) in expect.iter_mut().enumerate() {
                *e += c * generators[j][k];
            }
        }
        assert_eq!(
            *row, expect,
            "a=243 relation {i} lies in the Z-span of the generators"
        );
    }
    let mut unit = [[0_i64; 6]; 6];
    for (j, u) in unit.iter_mut().enumerate() {
        u[j] = 1;
    }
    for (j, &i) in [0_usize, 1, 2, 4, 7, 8].iter().enumerate() {
        assert_eq!(
            certificates[i], unit[j],
            "a=243 certificate row {i} is the unit vector e_{j}"
        );
    }
    println!(
        "p991 N16 web a=243: loss 58, D=31, 24 relations of rank 6 generated by 5 rectangles + 1 triangle (verified in the group)"
    );
    println!(
        "p991 N16 web a=243: gain-10 root x=148 carries generators G0..G3; clumping is rank amplification, loss/D = 1.87 << 6"
    );

    println!("replay_status=pass");
    println!("scope=toy split moduli p=191,239,991; small-modulus extra cancellations excluded");
}
