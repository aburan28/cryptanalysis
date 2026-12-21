//! Repository-native replay of the auxiliary-torus quotient-inverse checks.
//!
//! The experiment deliberately uses only toy prime moduli.  It recomputes the
//! top-coefficient identities and the rational-degree tables cited by
//! `research/aux_torus_xl_macaulay_20261210/*.md`, without importing the
//! Python session state that first produced them.
//!
//! ```bash
//! cargo run --release --example aux_torus_quotient_inverse_replay
//! ```

use std::collections::BTreeSet;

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

fn eval_poly(fp: Fp, coeffs: &[Field], x: Field) -> Field {
    let mut out = 0;
    for &c in coeffs.iter().rev() {
        out = fp.add(fp.mul(out, x), c);
    }
    out
}

fn chebyshev_roots(fp: Fp, n: usize) -> Vec<Field> {
    let t: Vec<Field> = chebyshev_coefficients(n)
        .iter()
        .map(|&c| fp.norm(c))
        .collect();
    (0..fp.p).filter(|&u| eval_poly(fp, &t, u) == 1).collect()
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

fn solve_linear(fp: Fp, matrix: &[Field], rhs: &[Field]) -> Option<Vec<Field>> {
    let dim = rhs.len();
    let mut a = matrix.to_vec();
    let mut b = rhs.to_vec();

    for col in 0..dim {
        let pivot = (col..dim).find(|&row| a[row * dim + col] != 0)?;
        if pivot != col {
            for k in 0..dim {
                a.swap(col * dim + k, pivot * dim + k);
            }
            b.swap(col, pivot);
        }

        let inv_pivot = fp.inv(a[col * dim + col])?;
        for k in col..dim {
            a[col * dim + k] = fp.mul(a[col * dim + k], inv_pivot);
        }
        b[col] = fp.mul(b[col], inv_pivot);

        for row in 0..dim {
            if row == col {
                continue;
            }
            let factor = a[row * dim + col];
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
    Some(b)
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

    fn top_inverse_at(&self, x: Field) -> Option<Field> {
        let n = self.h.len() - 1;
        let dim = n * n;
        let matrix = semaev_matrix_at(self.fp, &self.m0, &self.m1, &self.m2, x);
        let mut rhs = vec![0; dim];
        rhs[0] = 1;
        let solution = solve_linear(self.fp, &matrix, &rhs)?;
        Some(solution[index(n, n - 1, n - 1)])
    }

    fn samples(&self, max_degree: usize, held_out: usize) -> Vec<(Field, Field)> {
        let wanted = 2 * max_degree + 1 + held_out;
        let mut out = Vec::with_capacity(wanted);
        for x in 1..self.fp.p {
            if let Some(y) = self.top_inverse_at(x) {
                out.push((x, y));
                if out.len() == wanted {
                    return out;
                }
            }
        }
        panic!("not enough unit sample points for rational reconstruction");
    }
}

#[derive(Debug)]
struct RationalReplay {
    numerator: Vec<Field>,
    denominator: Vec<Field>,
}

impl RationalReplay {
    fn numerator_degree(&self) -> usize {
        self.numerator.len() - 1
    }

    fn denominator_degree(&self) -> usize {
        self.denominator.len() - 1
    }

    fn x_degree(&self) -> usize {
        self.numerator_degree().max(self.denominator_degree())
    }

    fn leading_ratio(&self, fp: Fp) -> Field {
        assert_eq!(self.numerator_degree(), self.denominator_degree());
        fp.mul(
            self.numerator[self.numerator_degree()],
            fp.inv(self.denominator[self.denominator_degree()])
                .expect("normalized denominator"),
        )
    }
}

fn solve_rational_system(
    fp: Fp,
    samples: &[(Field, Field)],
    numerator_degree: usize,
    denominator_degree: usize,
) -> Option<RationalReplay> {
    let equations = numerator_degree + denominator_degree + 1;
    let mut matrix = vec![0; equations * equations];
    let mut rhs = vec![0; equations];

    for (row, &(x, y)) in samples.iter().take(equations).enumerate() {
        let mut numerator_powers = vec![1; numerator_degree + 1];
        for j in 1..=numerator_degree {
            numerator_powers[j] = fp.mul(numerator_powers[j - 1], x);
        }
        let mut denominator_powers = vec![1; denominator_degree + 1];
        for j in 1..=denominator_degree {
            denominator_powers[j] = fp.mul(denominator_powers[j - 1], x);
        }
        for (j, &xj) in numerator_powers.iter().enumerate() {
            matrix[row * equations + j] = xj;
        }
        for j in 0..denominator_degree {
            matrix[row * equations + numerator_degree + 1 + j] =
                fp.neg(fp.mul(y, denominator_powers[j]));
        }
        rhs[row] = fp.mul(y, denominator_powers[denominator_degree]);
    }

    let solution = solve_linear(fp, &matrix, &rhs)?;
    let mut numerator = vec![0; numerator_degree + 1];
    numerator.copy_from_slice(&solution[..=numerator_degree]);
    let mut denominator = vec![0; denominator_degree + 1];
    denominator[..denominator_degree].copy_from_slice(&solution[numerator_degree + 1..]);
    denominator[denominator_degree] = 1;
    Some(RationalReplay {
        numerator,
        denominator,
    })
}

fn reconstruct_minimal(
    fp: Fp,
    samples: &[(Field, Field)],
    max_degree: usize,
) -> Option<RationalReplay> {
    // Minimize the total degree and reject candidates on held-out samples.
    // This avoids both padding a reduced fraction and hiding a leading
    // numerator/denominator cancellation in an equal-degree ansatz.
    for total_degree in 0..=2 * max_degree {
        let mut candidates = Vec::new();
        for numerator_degree in 0..=total_degree.min(max_degree) {
            let denominator_degree = total_degree - numerator_degree;
            if denominator_degree > max_degree {
                continue;
            }
            let equations = total_degree + 1;
            if samples.len() < equations + 8 {
                continue;
            }
            let Some(candidate) =
                solve_rational_system(fp, samples, numerator_degree, denominator_degree)
            else {
                continue;
            };
            let valid = samples.iter().all(|&(x, y)| {
                let denominator = eval_poly(fp, &candidate.denominator, x);
                denominator != 0 && eval_poly(fp, &candidate.numerator, x) == fp.mul(y, denominator)
            });
            if valid {
                candidates.push(candidate);
            }
        }
        if !candidates.is_empty() {
            candidates.sort_by_key(RationalReplay::x_degree);
            return candidates.into_iter().next();
        }
    }
    None
}

fn check_lambda_powers(fp: Fp, n: usize) -> Vec<Field> {
    let h = monic_chebyshev_relation(fp, n);
    let u1 = monomial(n, 1, 0);
    let u2 = monomial(n, 0, 1);
    let mut l = multiply_quotient(fp, &h, &u1, &u2);
    let x_r = 123_457 % fp.p;
    let mut linear = u1;
    add_assign(fp, &mut linear, &u2);
    add_assign(fp, &mut l, &scaled(fp, &linear, x_r));
    l = scaled(fp, &l, fp.neg(2 % fp.p));

    let top = index(n, n - 1, n - 1);
    let mut power = monomial(n, 0, 0);
    let mut tops = Vec::with_capacity(n);
    tops.push(power[top]);
    for _ in 1..n {
        power = multiply_quotient(fp, &h, &power, &l);
        tops.push(power[top]);
    }
    let expected = fp.pow(fp.neg(2 % fp.p), n - 1);
    assert!(tops[..n - 1].iter().all(|&v| v == 0));
    assert_eq!(tops[n - 1], expected);
    tops
}

fn print_degree_table(label: &str, fp: Fp, n: usize, cases: &[(Field, Field, usize)]) {
    println!("== {label}: N={n}, p={} ==", fp.p);
    for &(a, b, expected) in cases {
        let replay = SemaevReplay::new(fp, n, a % fp.p, b % fp.p);
        let samples = replay.samples(expected.max(55), 16);
        let rational = reconstruct_minimal(fp, &samples, 55).expect("rational reconstruction");
        let discriminant = fp.add(
            fp.mul(4, fp.pow(a % fp.p, 3)),
            fp.mul(27, fp.mul(b % fp.p, b % fp.p)),
        );
        println!(
            "a={a:>6} b={b:>6} x_degree={:>2} expected={expected:>2} num_degree={:>2} den_degree={:>2} discr_nonzero={}",
            rational.x_degree(),
            rational.numerator_degree(),
            rational.denominator_degree(),
            discriminant != 0
        );
        assert_eq!(rational.x_degree(), expected);
    }
    println!();
}

fn main() {
    let fp = Fp::new(1_000_003);
    println!("=== auxiliary-torus quotient inverse replay (toy parameters only) ===");
    println!("schema=aux-torus-quotient-inverse-replay/v1");
    println!("standing=repository-native independent replay; no PCC claim");
    println!();

    println!("== top-socle lambda powers over F_1000003 ==");
    for n in [2_usize, 4, 8, 16] {
        let tops = check_lambda_powers(fp, n);
        println!(
            "N={n:>2}: Lambda(L^k)=0 for k<N-1; Lambda(L^(N-1))={}",
            tops[n - 1]
        );
    }
    println!();

    println!("== N=4 rational reconstruction and leading ratio ==");
    for (a, b) in [(6_377, 5_661), (123, 456), (5, 7), (0, 100)] {
        let replay = SemaevReplay::new(fp, 4, a, b);
        let samples = replay.samples(15, 16);
        let rational = reconstruct_minimal(fp, &samples, 15).expect("N=4 reconstruction");
        let expected_ratio = fp
            .inv(fp.mul(8, fp.mul(b, b)))
            .expect("selected N=4 controls have b != 0");
        let actual_ratio = rational.leading_ratio(fp);
        println!(
            "a={a:>6} b={b:>6} degree={:>2}/{:<2} lc_ratio={actual_ratio:>8} expected={expected_ratio:>8}",
            rational.numerator_degree(),
            rational.denominator_degree()
        );
        assert_eq!(rational.numerator_degree(), 15);
        assert_eq!(rational.denominator_degree(), 15);
        assert_eq!(actual_ratio, expected_ratio);
    }
    println!();

    print_degree_table(
        "N=8 generic controls over the original modulus",
        fp,
        8,
        &[
            (123, 456, 55),
            (5, 7, 55),
            (1_000, 2_000, 55),
            (0, 100, 55),
            (12_345, 6_789, 55),
        ],
    );

    let mut endpoint_cases = Vec::new();
    for a in [0_u64, 1, 2, 3, 10, 100] {
        endpoint_cases.push((a, a + 1, 51));
        endpoint_cases.push((a, fp.p - a - 1, 51));
    }
    print_degree_table("N=8 endpoint root lines", fp, 8, &endpoint_cases);

    print_degree_table(
        "N=8 b=0 root line",
        fp,
        8,
        &[
            (1, 0, 50),
            (2, 0, 52),
            (5, 0, 52),
            (10, 0, 52),
            (100, 0, 52),
        ],
    );

    let fp191 = Fp::new(191);
    let roots191 = chebyshev_roots(fp191, 8);
    assert_eq!(roots191, vec![0, 1, 67, 124, 190]);
    println!("p=191 diagonal roots: {roots191:?}");
    print_degree_table(
        "N=8 split-modulus off-line controls",
        fp191,
        8,
        &[
            (1, 3, 55),
            (5, 7, 55),
            (10, 20, 55),
            (50, 60, 55),
            (80, 90, 55),
            (2, 5, 54),
            (120, 130, 54),
        ],
    );

    let root_line_cases: Vec<(Field, Field, usize)> = [67_u64, 124]
        .into_iter()
        .flat_map(|u| {
            (1..=5).map(move |a| {
                let b = fp191.neg(fp191.mul(u, fp191.add(fp191.mul(u, u), a)));
                (a, b, 52)
            })
        })
        .collect();
    print_degree_table(
        "N=8 split-modulus interior root lines",
        fp191,
        8,
        &root_line_cases,
    );

    let fp239 = Fp::new(239);
    let roots239 = chebyshev_roots(fp239, 8);
    assert_eq!(roots239, vec![0, 1, 70, 169, 238]);
    println!("p=239 diagonal roots: {roots239:?}");
    print_degree_table(
        "N=8 second split-modulus controls",
        fp239,
        8,
        &[(2, 5, 55), (120, 130, 52), (10, 20, 51)],
    );

    let mut all_roots = BTreeSet::new();
    all_roots.extend(roots191);
    all_roots.extend(roots239);
    println!("replay_status=pass");
    println!("union_of_checked_small_modulus_roots={all_roots:?}");
    println!("scope=public toy moduli only; no deployed-curve exception is claimed");
}
