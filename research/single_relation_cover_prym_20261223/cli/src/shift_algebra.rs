//! Constant-degree algebraic search for Prym shifts with a specified j-invariant.

use crate::Rng;
use crate::cover::{curve_rhs, j_invariant, prym_short_coefficients};
use crate::ec::{Affine, Curve, Work, add, inv, mul, pow, sub};

type Poly = Vec<u64>; // Coefficients in ascending degree.

#[derive(Default)]
struct Counts {
    poly_muls: u64,
    poly_divisions: u64,
    gcd_steps: u64,
    exponent_squares: u64,
    split_trials: u64,
}

fn trim(mut poly: Poly) -> Poly {
    while poly.last() == Some(&0) {
        poly.pop();
    }
    poly
}

fn plus(left: &[u64], right: &[u64], p: u64, work: &mut Work) -> Poly {
    let mut result = vec![0; left.len().max(right.len())];
    for (i, value) in result.iter_mut().enumerate() {
        *value = add(
            *left.get(i).unwrap_or(&0),
            *right.get(i).unwrap_or(&0),
            p,
            work,
        );
    }
    trim(result)
}

fn minus(left: &[u64], right: &[u64], p: u64, work: &mut Work) -> Poly {
    let mut result = vec![0; left.len().max(right.len())];
    for (i, value) in result.iter_mut().enumerate() {
        *value = sub(
            *left.get(i).unwrap_or(&0),
            *right.get(i).unwrap_or(&0),
            p,
            work,
        );
    }
    trim(result)
}

fn scale(poly: &[u64], factor: u64, p: u64, work: &mut Work) -> Poly {
    trim(
        poly.iter()
            .map(|&value| mul(value, factor, p, work))
            .collect(),
    )
}

fn times(left: &[u64], right: &[u64], p: u64, work: &mut Work, counts: &mut Counts) -> Poly {
    counts.poly_muls += 1;
    if left.is_empty() || right.is_empty() {
        return vec![];
    }
    let mut result = vec![0; left.len() + right.len() - 1];
    for (i, &a) in left.iter().enumerate() {
        for (j, &b) in right.iter().enumerate() {
            result[i + j] = add(result[i + j], mul(a, b, p, work), p, work);
        }
    }
    trim(result)
}

fn divide(
    numerator: &[u64],
    denominator: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut Counts,
) -> (Poly, Poly) {
    assert!(!denominator.is_empty());
    counts.poly_divisions += 1;
    let mut remainder = numerator.to_vec();
    let mut quotient = vec![0; numerator.len().saturating_sub(denominator.len()) + 1];
    let inverse_lead = inv(*denominator.last().unwrap(), p, work);
    while remainder.len() >= denominator.len() {
        let offset = remainder.len() - denominator.len();
        let coefficient = mul(*remainder.last().unwrap(), inverse_lead, p, work);
        quotient[offset] = coefficient;
        for (i, &value) in denominator.iter().enumerate() {
            remainder[offset + i] = sub(
                remainder[offset + i],
                mul(coefficient, value, p, work),
                p,
                work,
            );
        }
        remainder = trim(remainder);
    }
    (trim(quotient), remainder)
}

fn gcd(mut left: Poly, mut right: Poly, p: u64, work: &mut Work, counts: &mut Counts) -> Poly {
    while !right.is_empty() {
        counts.gcd_steps += 1;
        let (_, remainder) = divide(&left, &right, p, work, counts);
        left = right;
        right = remainder;
    }
    if left.is_empty() {
        return left;
    }
    let inverse_lead = inv(*left.last().unwrap(), p, work);
    scale(&left, inverse_lead, p, work)
}

pub(crate) fn squarefree_coprime(
    polynomials: &[Vec<u64>],
    p: u64,
    work: &mut Work,
) -> (bool, u64, u64) {
    let mut counts = Counts::default();
    let mut checks = 0_u64;
    for poly in polynomials {
        assert!(poly.len() > 1 && *poly.last().unwrap() != 0);
        let derivative: Vec<u64> = (1..poly.len())
            .map(|i| mul(i as u64 % p, poly[i], p, work))
            .collect();
        checks += 1;
        if gcd(poly.clone(), trim(derivative), p, work, &mut counts).len() != 1 {
            return (false, checks, counts.poly_divisions);
        }
    }
    for i in 0..polynomials.len() {
        for j in i + 1..polynomials.len() {
            checks += 1;
            if gcd(
                polynomials[i].clone(),
                polynomials[j].clone(),
                p,
                work,
                &mut counts,
            )
            .len()
                != 1
            {
                return (false, checks, counts.poly_divisions);
            }
        }
    }
    (true, checks, counts.poly_divisions)
}

fn power_mod(
    base: &[u64],
    exponent: u64,
    modulus: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut Counts,
) -> Poly {
    power_mod_wide(base, exponent as u128, modulus, p, work, counts)
}

fn power_mod_wide(
    base: &[u64],
    mut exponent: u128,
    modulus: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut Counts,
) -> Poly {
    let mut result = vec![1];
    let mut base = divide(base, modulus, p, work, counts).1;
    while exponent > 0 {
        if exponent & 1 != 0 {
            let product = times(&result, &base, p, work, counts);
            result = divide(&product, modulus, p, work, counts).1;
        }
        exponent >>= 1;
        if exponent > 0 {
            counts.exponent_squares += 1;
            let square = times(&base, &base, p, work, counts);
            base = divide(&square, modulus, p, work, counts).1;
        }
    }
    result
}

fn split_linear(
    polynomial: Poly,
    p: u64,
    rng: &mut Rng,
    work: &mut Work,
    counts: &mut Counts,
    roots: &mut Vec<u64>,
) -> bool {
    if polynomial.len() == 1 {
        return true;
    }
    if polynomial.len() == 2 {
        roots.push(mul(
            sub(0, polynomial[0], p, work),
            inv(polynomial[1], p, work),
            p,
            work,
        ));
        return true;
    }
    for _ in 0..128 {
        counts.split_trials += 1;
        let a = rng.below(p);
        let linear = vec![a, 1];
        let direct = gcd(polynomial.clone(), linear.clone(), p, work, counts);
        if direct.len() > 1 && direct.len() < polynomial.len() {
            let (other, remainder) = divide(&polynomial, &direct, p, work, counts);
            assert!(remainder.is_empty());
            return split_linear(direct, p, rng, work, counts, roots)
                && split_linear(other, p, rng, work, counts, roots);
        }
        let power = power_mod(&linear, (p - 1) / 2, &polynomial, p, work, counts);
        let minus_one = minus(&power, &[1], p, work);
        let factor = gcd(polynomial.clone(), minus_one, p, work, counts);
        if factor.len() > 1 && factor.len() < polynomial.len() {
            let (other, remainder) = divide(&polynomial, &factor, p, work, counts);
            assert!(remainder.is_empty());
            return split_linear(factor, p, rng, work, counts, roots)
                && split_linear(other, p, rng, work, counts, roots);
        }
    }
    false
}

fn evaluate(poly: &[u64], x: u64, p: u64, work: &mut Work) -> u64 {
    poly.iter().rev().fold(0, |value, &coefficient| {
        add(mul(value, x, p, work), coefficient, p, work)
    })
}

// Arithmetic in F_p[r]/(r^2 - s1*r + s2), used for a degree-five kernel.
fn quadratic_mul(
    left: [u64; 2],
    right: [u64; 2],
    s1: u64,
    s2: u64,
    p: u64,
    work: &mut Work,
) -> [u64; 2] {
    let cross = mul(left[1], right[1], p, work);
    [
        sub(
            mul(left[0], right[0], p, work),
            mul(s2, cross, p, work),
            p,
            work,
        ),
        add(
            add(
                mul(left[0], right[1], p, work),
                mul(left[1], right[0], p, work),
                p,
                work,
            ),
            mul(s1, cross, p, work),
            p,
            work,
        ),
    ]
}

fn quadratic_trace(value: [u64; 2], s1: u64, p: u64, work: &mut Work) -> u64 {
    add(
        mul(2, value[0], p, work),
        mul(s1, value[1], p, work),
        p,
        work,
    )
}

fn field_roots(
    polynomial: &[u64],
    p: u64,
    rng: &mut Rng,
    work: &mut Work,
    counts: &mut Counts,
) -> Option<(Vec<u64>, usize)> {
    let x_to_p = power_mod(&[0, 1], p, polynomial, p, work, counts);
    let linear_part = gcd(
        polynomial.to_vec(),
        minus(&x_to_p, &[0, 1], p, work),
        p,
        work,
        counts,
    );
    let degree = linear_part.len().saturating_sub(1);
    let mut roots = Vec::new();
    if !split_linear(linear_part, p, rng, work, counts, &mut roots) {
        return None;
    }
    roots.sort_unstable();
    roots.dedup();
    Some((roots, degree))
}

fn split_two_equal_factors(
    polynomial: &[u64],
    degree: usize,
    p: u64,
    rng: &mut Rng,
    work: &mut Work,
    counts: &mut Counts,
) -> Option<[Poly; 2]> {
    if polynomial.len() != 2 * degree + 1 {
        return None;
    }
    let exponent = ((p as u128).checked_pow(degree as u32)? - 1) / 2;
    for _ in 0..128 {
        counts.split_trials += 1;
        let linear = vec![rng.below(p), 1];
        let power = power_mod_wide(&linear, exponent, polynomial, p, work, counts);
        let factor = gcd(
            polynomial.to_vec(),
            minus(&power, &[1], p, work),
            p,
            work,
            counts,
        );
        if factor.len() == degree + 1 {
            let (other, remainder) = divide(polynomial, &factor, p, work, counts);
            assert!(remainder.is_empty());
            assert_eq!(other.len(), degree + 1);
            return Some([factor, other]);
        }
    }
    None
}

fn compose_mod(
    poly: &[u64],
    argument: &[u64],
    modulus: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut Counts,
) -> Poly {
    let mut result = vec![];
    for &coefficient in poly.iter().rev() {
        let product = times(&result, argument, p, work, counts);
        let reduced = divide(&product, modulus, p, work, counts).1;
        result = plus(&reduced, &[coefficient], p, work);
    }
    result
}

fn extension_mul(
    left: &[u64],
    right: &[u64],
    modulus: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut Counts,
) -> Poly {
    divide(
        &times(left, right, p, work, counts),
        modulus,
        p,
        work,
        counts,
    )
    .1
}

fn kernel_power_sums(kernel: &[u64], p: u64, work: &mut Work) -> Poly {
    let degree = kernel.len() - 1;
    let mut sums = vec![0; degree];
    sums[0] = degree as u64;
    for k in 1..degree {
        let mut value = mul(k as u64, kernel[degree - k], p, work);
        for j in 1..k {
            value = add(
                value,
                mul(kernel[degree - j], sums[k - j], p, work),
                p,
                work,
            );
        }
        sums[k] = sub(0, value, p, work);
    }
    sums
}

fn kernel_trace(value: &[u64], sums: &[u64], p: u64, work: &mut Work) -> u64 {
    value.iter().zip(sums).fold(0, |acc, (&coefficient, &sum)| {
        add(acc, mul(coefficient, sum, p, work), p, work)
    })
}

// X-coordinate numerator of a normalized odd-degree Velu isogeny, over h(X)^2.
fn odd_x_numerator(
    kernel: &[u64],
    curve: &Curve,
    work: &mut Work,
    counts: &mut Counts,
) -> (Poly, Poly) {
    let p = curve.p;
    let degree = kernel.len() - 1;
    let sums = kernel_power_sums(kernel, p, work);
    let t = vec![curve.a, 0, 3];
    let f_r = compose_mod(&[curve.b, curve.a, 0, 1], &[0, 1], kernel, p, work, counts);
    let t_r = extension_mul(&t, &[0, 1], kernel, p, work, counts);
    let linear = [
        minus(&scale(&f_r, 4, p, work), &scale(&t_r, 2, p, work), p, work),
        scale(&t, 2, p, work),
    ];
    let mut h_i = vec![vec![]; degree];
    h_i[degree - 1] = vec![1];
    for k in (0..degree - 1).rev() {
        h_i[k] = plus(
            &[kernel[k + 1]],
            &extension_mul(&[0, 1], &h_i[k + 1], kernel, p, work, counts),
            p,
            work,
        );
    }
    let mut h_i_squared = vec![vec![]; 2 * degree - 1];
    for (i, left) in h_i.iter().enumerate() {
        for (j, right) in h_i.iter().enumerate() {
            let product = extension_mul(left, right, kernel, p, work, counts);
            h_i_squared[i + j] = plus(&h_i_squared[i + j], &product, p, work);
        }
    }
    let mut correction = vec![vec![]; 2 * degree];
    for (i, left) in linear.iter().enumerate() {
        for (j, right) in h_i_squared.iter().enumerate() {
            let product = extension_mul(left, right, kernel, p, work, counts);
            correction[i + j] = plus(&correction[i + j], &product, p, work);
        }
    }
    let h_squared = times(kernel, kernel, p, work, counts);
    let mut x_h_squared = vec![0];
    x_h_squared.extend(&h_squared);
    let correction_poly: Poly = correction
        .iter()
        .map(|entry| kernel_trace(entry, &sums, p, work))
        .collect();
    (plus(&x_h_squared, &correction_poly, p, work), h_squared)
}

fn verify_odd_x_map(
    numerator: &[u64],
    denominator: &[u64],
    source: &Curve,
    target_a: u64,
    target_b: u64,
    work: &mut Work,
) -> u64 {
    let p = source.p;
    let derivative_n: Poly = (1..numerator.len())
        .map(|i| mul(i as u64, numerator[i], p, work))
        .collect();
    let derivative_d: Poly = (1..denominator.len())
        .map(|i| mul(i as u64, denominator[i], p, work))
        .collect();
    let target = Curve {
        p,
        a: target_a,
        b: target_b,
        q: source.q,
        g: None,
    };
    let mut source_point = source.g;
    let mut image_generator = None;
    let mut expected_image = None;
    for _ in 0..8 {
        let point = source_point.unwrap();
        let d = evaluate(denominator, point.x, p, work);
        let inverse_d = inv(d, p, work);
        let n = evaluate(numerator, point.x, p, work);
        let image_x = mul(n, inverse_d, p, work);
        let derivative = mul(
            sub(
                mul(evaluate(&derivative_n, point.x, p, work), d, p, work),
                mul(n, evaluate(&derivative_d, point.x, p, work), p, work),
                p,
                work,
            ),
            mul(inverse_d, inverse_d, p, work),
            p,
            work,
        );
        let image = Some(Affine {
            x: image_x,
            y: mul(point.y, derivative, p, work),
        });
        assert!(target.on_curve(image, work));
        if image_generator.is_none() {
            image_generator = image;
            expected_image = image;
        } else {
            expected_image = target.plus(expected_image, image_generator, work);
            assert_eq!(image, expected_image);
        }
        source_point = source.plus(source_point, source.g, work);
    }
    assert_eq!(target.scalar(source.q, image_generator, work), None);
    8
}

pub fn run(field_p: u64, target_j: u64, model: Option<(u64, u64)>) -> bool {
    run_with_matches(field_p, target_j, model).is_some()
}

fn run_with_matches(
    field_p: u64,
    target_j: u64,
    model: Option<(u64, u64)>,
) -> Option<(Vec<(u64, u64)>, Work)> {
    if crate::ec::fixture(field_p).is_none() || target_j >= field_p {
        eprintln!("shift-algebra needs a supported prime field and target j in 0..p");
        return None;
    }
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(field_p, &mut fixture_work);
    let p = curve.p;
    let mut work = Work::default();
    let mut counts = Counts::default();
    if let Some((model_a, model_b)) = model {
        if model_a >= p || model_b >= p {
            eprintln!("target model coefficients must lie in 0..p");
            return None;
        }
        let discriminant = add(
            mul(
                4,
                mul(model_a, mul(model_a, model_a, p, &mut work), p, &mut work),
                p,
                &mut work,
            ),
            mul(27, mul(model_b, model_b, p, &mut work), p, &mut work),
            p,
            &mut work,
        );
        if discriminant == 0 || j_invariant(model_a, model_b, p, &mut work) != target_j {
            eprintln!("target model must be nonsingular and have the requested j-invariant");
            return None;
        }
        if model_a == 0 {
            eprintln!("this constant-degree scale audit needs nonzero model a");
            return None;
        }
    }
    let inverse_three = inv(3, p, &mut work);
    let inverse_twenty_seven = inv(27, p, &mut work);
    let a_squared = mul(curve.a, curve.a, p, &mut work);
    let a_cubed = mul(a_squared, curve.a, p, &mut work);
    // The degree-four and degree-six terms cancel in the short model.
    let short_a = vec![
        sub(0, mul(a_squared, inverse_three, p, &mut work), p, &mut work),
        mul(3, curve.b, p, &mut work),
        curve.a,
    ];
    let short_b = vec![
        add(
            mul(curve.b, curve.b, p, &mut work),
            mul(
                mul(2, a_cubed, p, &mut work),
                inverse_twenty_seven,
                p,
                &mut work,
            ),
            p,
            &mut work,
        ),
        mul(curve.a, curve.b, p, &mut work),
        mul(mul(2, a_squared, p, &mut work), inverse_three, p, &mut work),
        sub(0, curve.b, p, &mut work),
    ];
    let a_cube = times(
        &short_a,
        &times(&short_a, &short_a, p, &mut work, &mut counts),
        p,
        &mut work,
        &mut counts,
    );
    let b_square = times(&short_b, &short_b, p, &mut work, &mut counts);
    let four_a_cube = scale(&a_cube, 4, p, &mut work);
    let denominator = plus(
        &four_a_cube,
        &scale(&b_square, 27, p, &mut work),
        p,
        &mut work,
    );
    let equation = minus(
        &scale(&four_a_cube, 1728 % p, p, &mut work),
        &scale(&denominator, target_j, p, &mut work),
        p,
        &mut work,
    );
    if equation.len() < 2 {
        eprintln!("target j equation is constant");
        return None;
    }
    let mut rng = Rng::new(20261223);
    let Some((roots, linear_degree)) = field_roots(&equation, p, &mut rng, &mut work, &mut counts)
    else {
        eprintln!("linear-factor splitting exhausted its trial cap");
        return None;
    };
    let mut valid = Vec::new();
    let mut matching_models = Vec::new();
    for &shift in &roots {
        assert_eq!(evaluate(&equation, shift, p, &mut work), 0);
        let f_shift = curve_rhs(shift, &curve, &mut work);
        if f_shift == 0 {
            continue;
        }
        let (a, b) = prym_short_coefficients(
            shift,
            f_shift,
            &curve,
            inverse_three,
            inverse_twenty_seven,
            &mut work,
        );
        assert_eq!(evaluate(&short_a, shift, p, &mut work), a);
        assert_eq!(evaluate(&short_b, shift, p, &mut work), b);
        if j_invariant(a, b, p, &mut work) == target_j {
            valid.push(shift);
            if let Some((model_a, model_b)) = model {
                let scale_equation = vec![sub(0, a, p, &mut work), 0, 0, 0, model_a];
                let Some((scales, _)) =
                    field_roots(&scale_equation, p, &mut rng, &mut work, &mut counts)
                else {
                    eprintln!("scale splitting exhausted its trial cap");
                    return None;
                };
                for scale in scales {
                    let square = mul(scale, scale, p, &mut work);
                    let sixth = mul(mul(square, square, p, &mut work), square, p, &mut work);
                    if mul(model_b, sixth, p, &mut work) == b {
                        matching_models.push((shift, scale));
                        break;
                    }
                }
            }
        }
    }
    println!(
        "shift_algebra p={p} q={} target_j={target_j} target_model={model:?} equation_degree={} equation_coefficients={equation:?} linear_factor_degree={linear_degree} candidate_shifts={roots:?} verified_j_shifts={valid:?} model_isomorphism_shifts_and_scales={matching_models:?} poly_muls={} poly_divisions={} gcd_steps={} exponent_squares={} split_trials={} rng_draws={} rng_rejections={} fixture_work={fixture_work} algebra_work={work} scope=constant_degree_j_and_optional_model_search_model_order_unchecked",
        curve.q,
        equation.len() - 1,
        counts.poly_muls,
        counts.poly_divisions,
        counts.gcd_steps,
        counts.exponent_squares,
        counts.split_trials,
        rng.draws,
        rng.rejections
    );
    let mut total = fixture_work;
    total += work;
    Some((matching_models, total))
}

pub fn neighbor_family(field_p: u64) -> bool {
    discover_neighbor_family(field_p).is_some()
}

/// Coefficients already derived and checked by the degree-5, -7 and -11
/// fixture commands. This registry is for downstream diagnostics only.
pub(crate) fn extra_fixture_filters(field_p: u64) -> Option<Vec<(u64, Vec<u64>, u64)>> {
    if field_p != 10009 {
        return None;
    }
    Some(vec![
        (1350, vec![8612, 2869, 6363, 2305, 8501, 7008], 4014),
        (
            3114,
            vec![9410, 3459, 1769, 1180, 8335, 3759, 9300, 4804],
            6305,
        ),
        (
            5200,
            vec![498, 8500, 8782, 3252, 3491, 3030, 2869, 7974],
            1795,
        ),
        (
            7175,
            vec![7861, 1458, 6176, 3643, 7723, 1880, 2128, 8464],
            4343,
        ),
        (
            357,
            vec![
                1338, 5999, 6000, 3217, 3422, 4549, 2962, 8719, 1544, 141, 1397, 5780,
            ],
            8753,
        ),
        (
            3702,
            vec![
                9005, 9907, 6301, 9729, 4537, 6281, 2410, 1789, 9262, 4690, 4851, 4896,
            ],
            7514,
        ),
        (
            9380,
            vec![
                2994, 3277, 1192, 5585, 5615, 5903, 8985, 8817, 5088, 5508, 7549, 7712,
            ],
            4966,
        ),
    ])
}

// Return f, psi_3, the polynomial in psi_4/(4y), and psi_5.
fn small_division_polynomials(
    curve: &Curve,
    work: &mut Work,
    counts: &mut Counts,
) -> (Poly, Poly, Poly, Poly) {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let f = vec![b, a, 0, 1];
    let psi3 = vec![
        sub(0, mul(a, a, p, work), p, work),
        mul(12, b, p, work),
        mul(6, a, p, work),
        0,
        3,
    ];
    let f6 = vec![
        sub(
            0,
            add(
                mul(8, mul(b, b, p, work), p, work),
                mul(a, mul(a, a, p, work), p, work),
                p,
                work,
            ),
            p,
            work,
        ),
        sub(0, mul(4, mul(a, b, p, work), p, work), p, work),
        sub(0, mul(5, mul(a, a, p, work), p, work), p, work),
        mul(20, b, p, work),
        mul(5, a, p, work),
        0,
        1,
    ];
    let f2 = times(&f, &f, p, work, counts);
    let psi3_2 = times(&psi3, &psi3, p, work, counts);
    let psi3_3 = times(&psi3_2, &psi3, p, work, counts);
    let psi5 = minus(
        &scale(&times(&f2, &f6, p, work, counts), 32, p, work),
        &psi3_3,
        p,
        work,
    );
    (f, psi3, f6, psi5)
}

fn division_seven(
    f: &[u64],
    psi3: &[u64],
    f6: &[u64],
    psi5: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut Counts,
) -> Poly {
    let psi3_squared = times(psi3, psi3, p, work, counts);
    let psi3_cubed = times(&psi3_squared, psi3, p, work, counts);
    let f6_squared = times(f6, f6, p, work, counts);
    let f6_cubed = times(&f6_squared, f6, p, work, counts);
    let f_squared = times(f, f, p, work, counts);
    // psi_7 = psi_5*psi_3^3 - psi_2*psi_4^3
    //       = psi_5*psi_3^3 - 128*f^2*F_6^3.
    let psi7 = minus(
        &times(psi5, &psi3_cubed, p, work, counts),
        &scale(&times(&f_squared, &f6_cubed, p, work, counts), 128, p, work),
        p,
        work,
    );
    assert_eq!(psi7.len(), 25);
    assert_eq!(psi7[24], 7 % p);
    psi7
}

fn division_eleven(
    f: &[u64],
    psi3: &[u64],
    f6: &[u64],
    psi5: &[u64],
    psi7: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut Counts,
) -> Poly {
    // psi_6 = 2y G_6, G_6 = psi_3(psi_5 - 4F_6^2).
    let f6_squared = times(f6, f6, p, work, counts);
    let g6 = times(
        psi3,
        &minus(psi5, &scale(&f6_squared, 4, p, work), p, work),
        p,
        work,
        counts,
    );
    let g6_squared = times(&g6, &g6, p, work, counts);
    let g6_cubed = times(&g6_squared, &g6, p, work, counts);
    let psi5_squared = times(psi5, psi5, p, work, counts);
    let psi5_cubed = times(&psi5_squared, psi5, p, work, counts);
    let f_squared = times(f, f, p, work, counts);
    // psi_11 = psi_7*psi_5^3 - psi_4*psi_6^3
    //        = psi_7*psi_5^3 - 32*f^2*F_6*G_6^3.
    let rhs = times(
        &times(&f_squared, f6, p, work, counts),
        &g6_cubed,
        p,
        work,
        counts,
    );
    let psi11 = minus(
        &times(psi7, &psi5_cubed, p, work, counts),
        &scale(&rhs, 32, p, work),
        p,
        work,
    );
    assert_eq!(psi11.len(), 61);
    assert_eq!(psi11[60], 11 % p);
    psi11
}

/// Probe the rational 5-isogeny route without scanning field elements.
/// The degree-two part of psi_5 contains the x-coordinates of Frobenius-stable
/// cyclic kernels when Frobenius permutes their two nonzero x-coordinate pairs.
pub fn neighbor5_probe(field_p: u64) -> bool {
    if crate::ec::fixture(field_p).is_none() {
        eprintln!("shift-algebra-neighbor5 needs a supported prime field");
        return false;
    }
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(field_p, &mut fixture_work);
    let p = curve.p;
    let mut work = Work::default();
    let mut counts = Counts::default();
    let a = curve.a;
    let b = curve.b;
    let (f, _psi3, _f6, psi5) = small_division_polynomials(&curve, &mut work, &mut counts);
    let xp = power_mod(&[0, 1], p, &psi5, p, &mut work, &mut counts);
    let xp2 = power_mod(&xp, p, &psi5, p, &mut work, &mut counts);
    let rational_part = gcd(
        psi5.clone(),
        minus(&xp, &[0, 1], p, &mut work),
        p,
        &mut work,
        &mut counts,
    );
    let quadratic_part = gcd(
        psi5.clone(),
        minus(&xp2, &[0, 1], p, &mut work),
        p,
        &mut work,
        &mut counts,
    );
    let mut target = None;
    if rational_part.len() == 1 && quadratic_part.len() == 3 {
        let s1 = sub(0, quadratic_part[1], p, &mut work);
        let s2 = quadratic_part[0];
        let tangent = vec![a, 0, 3];
        let tangent_squared = times(&tangent, &tangent, p, &mut work, &mut counts);
        let eight_x_f = scale(
            &times(&[0, 1], &f, p, &mut work, &mut counts),
            8,
            p,
            &mut work,
        );
        let numerator = minus(&tangent_squared, &eight_x_f, p, &mut work);
        let four_f = scale(&f, 4, p, &mut work);
        let inverse = power_mod(
            &four_f,
            p * p - 2,
            &quadratic_part,
            p,
            &mut work,
            &mut counts,
        );
        let doubled = divide(
            &times(&numerator, &inverse, p, &mut work, &mut counts),
            &quadratic_part,
            p,
            &mut work,
            &mut counts,
        )
        .1;
        let expected = vec![s1, sub(0, 1, p, &mut work)];
        let kernel_verified = doubled == expected;
        let squares = sub(
            mul(s1, s1, p, &mut work),
            mul(2, s2, p, &mut work),
            p,
            &mut work,
        );
        let cubes = sub(
            mul(mul(s1, s1, p, &mut work), s1, p, &mut work),
            mul(3, mul(s1, s2, p, &mut work), p, &mut work),
            p,
            &mut work,
        );
        let sum_tangent = add(
            mul(3, squares, p, &mut work),
            mul(2, a, p, &mut work),
            p,
            &mut work,
        );
        let sum_velu = add(
            add(
                mul(5, cubes, p, &mut work),
                mul(3, mul(a, s1, p, &mut work), p, &mut work),
                p,
                &mut work,
            ),
            mul(4, b, p, &mut work),
            p,
            &mut work,
        );
        let target_a = sub(a, mul(10, sum_tangent, p, &mut work), p, &mut work);
        let target_b = sub(b, mul(14, sum_velu, p, &mut work), p, &mut work);
        let target_j = j_invariant(target_a, target_b, p, &mut work);
        target = Some((kernel_verified, target_a, target_b, target_j));
    }
    println!(
        "shift_algebra_neighbor5_probe p={p} q={} trace={} psi5={psi5:?} rational_part={rational_part:?} degree_le2_part={quadratic_part:?} target={target:?} poly_muls={} poly_divisions={} gcd_steps={} work={work} fixture_work={fixture_work}",
        curve.q,
        (p as i64 + 1 - curve.q as i64),
        counts.poly_muls,
        counts.poly_divisions,
        counts.gcd_steps
    );
    if let Some((true, target_a, target_b, target_j)) = target {
        let Some((matches, match_work)) =
            run_with_matches(field_p, target_j, Some((target_a, target_b)))
        else {
            return false;
        };
        println!(
            "shift_algebra_neighbor5_family p={p} target_a={target_a} target_b={target_b} target_j={target_j} model_isomorphism_shifts_and_scales={matches:?} search_work={match_work} scope=degree_five_kernel_and_prym_matches"
        );
        let s1 = sub(0, quadratic_part[1], p, &mut work);
        let s2 = quadratic_part[0];
        let t = [
            sub(a, mul(3, s2, p, &mut work), p, &mut work),
            mul(3, s1, p, &mut work),
        ];
        let f_r = [
            sub(b, mul(s1, s2, p, &mut work), p, &mut work),
            add(
                sub(mul(s1, s1, p, &mut work), s2, p, &mut work),
                a,
                p,
                &mut work,
            ),
        ];
        let tr = quadratic_mul(t, [0, 1], s1, s2, p, &mut work);
        let linear_constant = [
            sub(mul(2, f_r[0], p, &mut work), tr[0], p, &mut work),
            sub(mul(2, f_r[1], p, &mut work), tr[1], p, &mut work),
        ];
        let other = [sub(0, s1, p, &mut work), 1];
        let other_squared = quadratic_mul(other, other, s1, s2, p, &mut work);
        let other_twice = [mul(2, other[0], p, &mut work), 2];
        let first = [linear_constant, t];
        let second = [other_squared, other_twice, [1, 0]];
        let mut correction = [[0; 2]; 4];
        for (i, &left) in first.iter().enumerate() {
            for (j, &right) in second.iter().enumerate() {
                let product = quadratic_mul(left, right, s1, s2, p, &mut work);
                correction[i + j][0] = add(correction[i + j][0], product[0], p, &mut work);
                correction[i + j][1] = add(correction[i + j][1], product[1], p, &mut work);
            }
        }
        let h_squared = times(&quadratic_part, &quadratic_part, p, &mut work, &mut counts);
        let mut x_h_squared = vec![0];
        x_h_squared.extend(&h_squared);
        let correction_poly: Poly = correction
            .iter()
            .map(|&entry| mul(2, quadratic_trace(entry, s1, p, &mut work), p, &mut work))
            .collect();
        let x_numerator = plus(&x_h_squared, &correction_poly, p, &mut work);
        let target_curve = Curve {
            p,
            a: target_a,
            b: target_b,
            q: curve.q,
            g: None,
        };
        let derivative_n: Poly = (1..x_numerator.len())
            .map(|i| mul(i as u64, x_numerator[i], p, &mut work))
            .collect();
        let derivative_h2: Poly = (1..h_squared.len())
            .map(|i| mul(i as u64, h_squared[i], p, &mut work))
            .collect();
        let mut point = curve.g;
        let mut map_checks = 0;
        let mut image_generator = None;
        let mut expected_image = None;
        for _ in 0..8 {
            let source = point.unwrap();
            let denominator = evaluate(&h_squared, source.x, p, &mut work);
            let inverse_denominator = inv(denominator, p, &mut work);
            let numerator = evaluate(&x_numerator, source.x, p, &mut work);
            let image_x = mul(numerator, inverse_denominator, p, &mut work);
            let derivative = mul(
                sub(
                    mul(
                        evaluate(&derivative_n, source.x, p, &mut work),
                        denominator,
                        p,
                        &mut work,
                    ),
                    mul(
                        numerator,
                        evaluate(&derivative_h2, source.x, p, &mut work),
                        p,
                        &mut work,
                    ),
                    p,
                    &mut work,
                ),
                mul(inverse_denominator, inverse_denominator, p, &mut work),
                p,
                &mut work,
            );
            let image = Some(Affine {
                x: image_x,
                y: mul(source.y, derivative, p, &mut work),
            });
            assert!(target_curve.on_curve(image, &mut work));
            if image_generator.is_none() {
                image_generator = image;
                expected_image = image;
            } else {
                expected_image = target_curve.plus(expected_image, image_generator, &mut work);
                assert_eq!(image, expected_image);
            }
            map_checks += 1;
            point = curve.plus(point, curve.g, &mut work);
        }
        assert_eq!(
            target_curve.scalar(curve.q, image_generator, &mut work),
            None
        );
        for (shift, model_scale) in matches {
            let scale_squared = mul(model_scale, model_scale, p, &mut work);
            let f_shift = curve_rhs(shift, &curve, &mut work);
            let quadratic_coefficient = add(
                mul(3, mul(shift, shift, p, &mut work), p, &mut work),
                a,
                p,
                &mut work,
            );
            let prym_shift = mul(quadratic_coefficient, inv(3, p, &mut work), p, &mut work);
            // u = scale^2 * x_image - prym_shift; h(x)^2 is always a square.
            let filter = minus(
                &scale(&x_numerator, scale_squared, p, &mut work),
                &scale(&h_squared, prym_shift, p, &mut work),
                p,
                &mut work,
            );
            assert_eq!(filter.len(), 6);
            if p == 10009 {
                let reference = &extra_fixture_filters(p).unwrap()[0];
                assert_eq!(
                    (shift, &filter, f_shift),
                    (reference.0, &reference.1, reference.2)
                );
            }
            let mut source_point = curve.g;
            let mut pullback_checks = 0;
            for _ in 0..8 {
                let x = source_point.unwrap().x;
                let denominator = evaluate(&h_squared, x, p, &mut work);
                let filter_value = evaluate(&filter, x, p, &mut work);
                let image_x = mul(
                    evaluate(&x_numerator, x, p, &mut work),
                    inv(denominator, p, &mut work),
                    p,
                    &mut work,
                );
                let u = sub(
                    mul(scale_squared, image_x, p, &mut work),
                    prym_shift,
                    p,
                    &mut work,
                );
                assert_eq!(mul(u, denominator, p, &mut work), filter_value);
                if u != 0 {
                    let left = pow(
                        mul(f_shift, filter_value, p, &mut work),
                        (p - 1) / 2,
                        p,
                        &mut work,
                    );
                    let right = pow(
                        mul(f_shift, inv(u, p, &mut work), p, &mut work),
                        (p - 1) / 2,
                        p,
                        &mut work,
                    );
                    assert_eq!(left, right);
                }
                pullback_checks += 1;
                source_point = curve.plus(source_point, curve.g, &mut work);
            }
            println!(
                "shift_algebra_neighbor5_filter p={p} shift={shift} scale={model_scale} twist={f_shift} denominator={h_squared:?} x_map_numerator={x_numerator:?} filter_coefficients_ascending={filter:?} map_checks={map_checks} pullback_checks={pullback_checks} cumulative_algebra_work={work} scope=verified_degree_five_velu_pullback_character_filter"
            );
            if p == 10009 {
                let Some((mut existing, existing_work)) =
                    crate::isogeny::fast_polynomial_filters(field_p)
                else {
                    return false;
                };
                let mut diagnostic_work = Work::default();
                let mut polys: Vec<Poly> = existing.iter().map(|(poly, _)| poly.clone()).collect();
                polys.push(filter.clone());
                let (independent, gcd_checks, divisions) =
                    squarefree_coprime(&polys, p, &mut diagnostic_work);
                assert!(independent);
                existing.push((filter.clone(), f_shift));
                let mut point = curve.g;
                let mut selected_four = 0_u64;
                let mut selected_five = 0_u64;
                let mut character_tests = 0_u64;
                for _ in 1..curve.q {
                    let x = point.unwrap().x;
                    let mut passes = true;
                    for (poly, twist) in existing.iter().skip(1).take(4) {
                        character_tests += 1;
                        let value = mul(
                            *twist,
                            evaluate(poly, x, p, &mut diagnostic_work),
                            p,
                            &mut diagnostic_work,
                        );
                        if value == 0 || pow(value, (p - 1) / 2, p, &mut diagnostic_work) != 1 {
                            passes = false;
                            break;
                        }
                    }
                    if passes {
                        selected_four += 1;
                        character_tests += 1;
                        let value = mul(
                            f_shift,
                            evaluate(&filter, x, p, &mut diagnostic_work),
                            p,
                            &mut diagnostic_work,
                        );
                        if value != 0 && pow(value, (p - 1) / 2, p, &mut diagnostic_work) == 1 {
                            selected_five += 1;
                        }
                    }
                    point = curve.plus(point, curve.g, &mut diagnostic_work);
                }
                assert_eq!(point, None);
                let mut full_command_work = fixture_work;
                full_command_work += work;
                full_command_work += match_work;
                full_command_work += existing_work;
                full_command_work += diagnostic_work;
                println!(
                    "shift_algebra_neighbor5_independence p={p} degrees=[3,3,3,1,1,5] independent={independent} gcd_checks={gcd_checks} polynomial_divisions={divisions} selected_four={selected_four} selected_five={selected_five} affine_points={} character_tests={character_tests} existing_setup_work={existing_work} diagnostic_work={diagnostic_work} full_command_work={full_command_work} scope=charged_toy_field_census_not_operational_setup",
                    curve.q - 1
                );
            }
        }
    }
    true
}

/// Probe degree-seven isogeny kernels through the x-division polynomial.
pub fn neighbor7_probe(field_p: u64) -> bool {
    if crate::ec::fixture(field_p).is_none() {
        eprintln!("shift-algebra-neighbor7 needs a supported prime field");
        return false;
    }
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(field_p, &mut fixture_work);
    let p = curve.p;
    let mut work = Work::default();
    let mut counts = Counts::default();
    let (f, psi3, f6, psi5) = small_division_polynomials(&curve, &mut work, &mut counts);
    let psi7 = division_seven(&f, &psi3, &f6, &psi5, p, &mut work, &mut counts);
    let xp = power_mod(&[0, 1], p, &psi7, p, &mut work, &mut counts);
    let xp2 = power_mod(&xp, p, &psi7, p, &mut work, &mut counts);
    let xp3 = power_mod(&xp2, p, &psi7, p, &mut work, &mut counts);
    let linear_part = gcd(
        psi7.clone(),
        minus(&xp, &[0, 1], p, &mut work),
        p,
        &mut work,
        &mut counts,
    );
    let degree_le2_part = gcd(
        psi7.clone(),
        minus(&xp2, &[0, 1], p, &mut work),
        p,
        &mut work,
        &mut counts,
    );
    let degree_le3_part = gcd(
        psi7.clone(),
        minus(&xp3, &[0, 1], p, &mut work),
        p,
        &mut work,
        &mut counts,
    );
    println!(
        "shift_algebra_neighbor7_probe p={p} q={} trace={} psi7_degree={} linear_part={linear_part:?} degree_le2_part={degree_le2_part:?} degree_le3_part={degree_le3_part:?} poly_muls={} poly_divisions={} gcd_steps={} exponent_squares={} fixture_work={fixture_work} probe_work={work} scope=division_polynomial_probe_no_field_scan",
        curve.q,
        p as i64 + 1 - curve.q as i64,
        psi7.len() - 1,
        counts.poly_muls,
        counts.poly_divisions,
        counts.gcd_steps,
        counts.exponent_squares
    );
    let mut new_filters: Vec<(u64, Poly, u64)> = Vec::new();
    let mut search_total = Work::default();
    if linear_part.len() == 1 && degree_le2_part.len() == 1 && degree_le3_part.len() == 7 {
        let mut rng = Rng::new(20261225);
        let Some(kernels) =
            split_two_equal_factors(&degree_le3_part, 3, p, &mut rng, &mut work, &mut counts)
        else {
            eprintln!("degree-seven cubic-factor splitting exhausted its trial cap");
            return false;
        };
        for kernel in kernels {
            assert!(
                divide(&psi7, &kernel, p, &mut work, &mut counts)
                    .1
                    .is_empty()
            );
            let tangent = vec![curve.a, 0, 3];
            let numerator = minus(
                &times(&tangent, &tangent, p, &mut work, &mut counts),
                &scale(
                    &times(&[0, 1], &f, p, &mut work, &mut counts),
                    8,
                    p,
                    &mut work,
                ),
                p,
                &mut work,
            );
            let inverse = power_mod(
                &scale(&f, 4, p, &mut work),
                p.pow(3) - 2,
                &kernel,
                p,
                &mut work,
                &mut counts,
            );
            let doubled = divide(
                &times(&numerator, &inverse, p, &mut work, &mut counts),
                &kernel,
                p,
                &mut work,
                &mut counts,
            )
            .1;
            let kernel_verified = doubled != vec![0, 1]
                && compose_mod(&kernel, &doubled, &kernel, p, &mut work, &mut counts).is_empty();
            let e1 = sub(0, kernel[2], p, &mut work);
            let e2 = kernel[1];
            let e3 = sub(0, kernel[0], p, &mut work);
            let sum_squares = sub(
                mul(e1, e1, p, &mut work),
                mul(2, e2, p, &mut work),
                p,
                &mut work,
            );
            let sum_cubes = add(
                sub(
                    mul(e1, sum_squares, p, &mut work),
                    mul(e1, e2, p, &mut work),
                    p,
                    &mut work,
                ),
                mul(3, e3, p, &mut work),
                p,
                &mut work,
            );
            let sum_tangent = add(
                mul(3, sum_squares, p, &mut work),
                mul(3, curve.a, p, &mut work),
                p,
                &mut work,
            );
            let sum_velu = add(
                add(
                    mul(5, sum_cubes, p, &mut work),
                    mul(3, mul(curve.a, e1, p, &mut work), p, &mut work),
                    p,
                    &mut work,
                ),
                mul(6, curve.b, p, &mut work),
                p,
                &mut work,
            );
            let target_a = sub(curve.a, mul(10, sum_tangent, p, &mut work), p, &mut work);
            let target_b = sub(curve.b, mul(14, sum_velu, p, &mut work), p, &mut work);
            let target_j = j_invariant(target_a, target_b, p, &mut work);
            println!(
                "shift_algebra_neighbor7_kernel p={p} kernel={kernel:?} doubled={doubled:?} kernel_verified={kernel_verified} target_a={target_a} target_b={target_b} target_j={target_j} split_trials={} rng_draws={} poly_muls={} poly_divisions={} algebra_work={work}",
                counts.split_trials, rng.draws, counts.poly_muls, counts.poly_divisions
            );
            if kernel_verified {
                let (x_numerator, h_squared) =
                    odd_x_numerator(&kernel, &curve, &mut work, &mut counts);
                assert_eq!(x_numerator.len(), 8);
                let derivative_n: Poly = (1..x_numerator.len())
                    .map(|i| mul(i as u64, x_numerator[i], p, &mut work))
                    .collect();
                let derivative_d: Poly = (1..h_squared.len())
                    .map(|i| mul(i as u64, h_squared[i], p, &mut work))
                    .collect();
                let target_curve = Curve {
                    p,
                    a: target_a,
                    b: target_b,
                    q: curve.q,
                    g: None,
                };
                let mut source_point = curve.g;
                let mut image_generator = None;
                let mut expected_image = None;
                let mut map_checks = 0;
                for _ in 0..8 {
                    let source = source_point.unwrap();
                    let denominator = evaluate(&h_squared, source.x, p, &mut work);
                    let inverse_d = inv(denominator, p, &mut work);
                    let numerator = evaluate(&x_numerator, source.x, p, &mut work);
                    let image_x = mul(numerator, inverse_d, p, &mut work);
                    let derivative = mul(
                        sub(
                            mul(
                                evaluate(&derivative_n, source.x, p, &mut work),
                                denominator,
                                p,
                                &mut work,
                            ),
                            mul(
                                numerator,
                                evaluate(&derivative_d, source.x, p, &mut work),
                                p,
                                &mut work,
                            ),
                            p,
                            &mut work,
                        ),
                        mul(inverse_d, inverse_d, p, &mut work),
                        p,
                        &mut work,
                    );
                    let image = Some(Affine {
                        x: image_x,
                        y: mul(source.y, derivative, p, &mut work),
                    });
                    assert!(target_curve.on_curve(image, &mut work));
                    if image_generator.is_none() {
                        image_generator = image;
                        expected_image = image;
                    } else {
                        expected_image =
                            target_curve.plus(expected_image, image_generator, &mut work);
                        assert_eq!(image, expected_image);
                    }
                    map_checks += 1;
                    source_point = curve.plus(source_point, curve.g, &mut work);
                }
                assert_eq!(
                    target_curve.scalar(curve.q, image_generator, &mut work),
                    None
                );
                let Some((matches, search_work)) =
                    run_with_matches(field_p, target_j, Some((target_a, target_b)))
                else {
                    return false;
                };
                search_total += search_work;
                println!(
                    "shift_algebra_neighbor7_prym p={p} kernel={kernel:?} target_j={target_j} matching_shifts_and_scales={matches:?} prym_search_work={search_work} scope=verified_degree_seven_kernel_target_search"
                );
                for (shift, model_scale) in matches {
                    let scale_squared = mul(model_scale, model_scale, p, &mut work);
                    let twist = curve_rhs(shift, &curve, &mut work);
                    let quadratic_coefficient = add(
                        mul(3, mul(shift, shift, p, &mut work), p, &mut work),
                        curve.a,
                        p,
                        &mut work,
                    );
                    let prym_shift = mul(quadratic_coefficient, inv(3, p, &mut work), p, &mut work);
                    let filter = minus(
                        &scale(&x_numerator, scale_squared, p, &mut work),
                        &scale(&h_squared, prym_shift, p, &mut work),
                        p,
                        &mut work,
                    );
                    assert_eq!(filter.len(), 8);
                    for k in 1..=8 {
                        let source = curve.scalar(k, curve.g, &mut work).unwrap();
                        let denominator = evaluate(&h_squared, source.x, p, &mut work);
                        let image_x = mul(
                            evaluate(&x_numerator, source.x, p, &mut work),
                            inv(denominator, p, &mut work),
                            p,
                            &mut work,
                        );
                        let u = sub(
                            mul(scale_squared, image_x, p, &mut work),
                            prym_shift,
                            p,
                            &mut work,
                        );
                        let filter_value = evaluate(&filter, source.x, p, &mut work);
                        assert_eq!(mul(u, denominator, p, &mut work), filter_value);
                        if u != 0 {
                            assert_eq!(
                                pow(
                                    mul(twist, filter_value, p, &mut work),
                                    (p - 1) / 2,
                                    p,
                                    &mut work
                                ),
                                pow(
                                    mul(twist, inv(u, p, &mut work), p, &mut work),
                                    (p - 1) / 2,
                                    p,
                                    &mut work
                                )
                            );
                        }
                    }
                    println!(
                        "shift_algebra_neighbor7_filter p={p} kernel={kernel:?} shift={shift} scale={model_scale} twist={twist} denominator={h_squared:?} x_map_numerator={x_numerator:?} filter_coefficients_ascending={filter:?} map_checks={map_checks} pullback_checks=8 cumulative_algebra_work={work} scope=verified_degree_seven_velu_pullback_character_filter"
                    );
                    new_filters.push((shift, filter, twist));
                }
            }
        }
    }
    if p == 10009 && new_filters.len() == 3 {
        let reference = extra_fixture_filters(p).unwrap();
        for ((shift, poly, twist), expected) in new_filters.iter().zip(&reference[1..4]) {
            assert_eq!(
                (*shift, poly, *twist),
                (expected.0, &expected.1, expected.2)
            );
        }
        let Some((mut existing, existing_work)) = crate::isogeny::fast_polynomial_filters(field_p)
        else {
            return false;
        };
        // The quintic fixture filter was independently derived by neighbor5_probe.
        existing.push((vec![8612, 2869, 6363, 2305, 8501, 7008], 4014));
        let mut diagnostic_work = Work::default();
        let mut polynomials: Vec<Poly> = existing.iter().map(|(poly, _)| poly.clone()).collect();
        polynomials.extend(new_filters.iter().map(|(_, poly, _)| poly.clone()));
        let (independent, gcd_checks, divisions) =
            squarefree_coprime(&polynomials, p, &mut diagnostic_work);
        assert!(independent);
        let mut point = curve.g;
        let mut selected_four = 0_u64;
        let mut selected_five = 0_u64;
        let mut selected_eight = 0_u64;
        let mut character_tests = 0_u64;
        for _ in 1..curve.q {
            let x = point.unwrap().x;
            let mut passes = true;
            for (poly, twist) in existing.iter().skip(1).take(4) {
                character_tests += 1;
                let value = mul(
                    *twist,
                    evaluate(poly, x, p, &mut diagnostic_work),
                    p,
                    &mut diagnostic_work,
                );
                if value == 0 || pow(value, (p - 1) / 2, p, &mut diagnostic_work) != 1 {
                    passes = false;
                    break;
                }
            }
            if passes {
                selected_four += 1;
                let (poly, twist) = &existing[5];
                character_tests += 1;
                let value = mul(
                    *twist,
                    evaluate(poly, x, p, &mut diagnostic_work),
                    p,
                    &mut diagnostic_work,
                );
                if value != 0 && pow(value, (p - 1) / 2, p, &mut diagnostic_work) == 1 {
                    selected_five += 1;
                    let mut seven_passes = true;
                    for (_, poly, twist) in &new_filters {
                        character_tests += 1;
                        let value = mul(
                            *twist,
                            evaluate(poly, x, p, &mut diagnostic_work),
                            p,
                            &mut diagnostic_work,
                        );
                        if value == 0 || pow(value, (p - 1) / 2, p, &mut diagnostic_work) != 1 {
                            seven_passes = false;
                            break;
                        }
                    }
                    selected_eight += u64::from(seven_passes);
                }
            }
            point = curve.plus(point, curve.g, &mut diagnostic_work);
        }
        assert_eq!(point, None);
        let mut full_command_work = fixture_work;
        full_command_work += work;
        full_command_work += search_total;
        full_command_work += existing_work;
        full_command_work += diagnostic_work;
        let pair_candidates = 22_f64.powi(2);
        let expected_matches_four =
            pair_candidates.powi(2) * selected_four as f64 / (curve.q as f64).powi(2);
        let expected_matches_eight =
            pair_candidates.powi(2) * selected_eight as f64 / (curve.q as f64).powi(2);
        println!(
            "shift_algebra_neighbor7_independence p={p} degrees=[3,3,3,1,1,5,7,7,7] independent={independent} gcd_checks={gcd_checks} polynomial_divisions={divisions} selected_four={selected_four} selected_five={selected_five} selected_eight={selected_eight} affine_points={} character_tests={character_tests} expected_cross_matches_n22_four={expected_matches_four:.6} expected_cross_matches_n22_eight={expected_matches_eight:.6} existing_setup_work={existing_work} diagnostic_work={diagnostic_work} full_command_work={full_command_work} scope=charged_toy_field_census_not_operational_setup",
            curve.q - 1
        );
    }
    true
}

/// Test the next small isogeny prime without enumerating F_p points.
pub fn neighbor11_probe(field_p: u64) -> bool {
    if crate::ec::fixture(field_p).is_none() {
        eprintln!("shift-algebra-neighbor11 needs a supported prime field");
        return false;
    }
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(field_p, &mut fixture_work);
    let p = curve.p;
    let mut work = Work::default();
    let mut counts = Counts::default();
    let (f, psi3, f6, psi5) = small_division_polynomials(&curve, &mut work, &mut counts);
    let psi7 = division_seven(&f, &psi3, &f6, &psi5, p, &mut work, &mut counts);
    let psi11 = division_eleven(&f, &psi3, &f6, &psi5, &psi7, p, &mut work, &mut counts);
    let mut frobenius = vec![0, 1];
    let mut linear_part = vec![];
    for step in 1..=5 {
        frobenius = power_mod(&frobenius, p, &psi11, p, &mut work, &mut counts);
        if step == 1 {
            linear_part = gcd(
                psi11.clone(),
                minus(&frobenius, &[0, 1], p, &mut work),
                p,
                &mut work,
                &mut counts,
            );
        }
    }
    let degree_le5_part = gcd(
        psi11.clone(),
        minus(&frobenius, &[0, 1], p, &mut work),
        p,
        &mut work,
        &mut counts,
    );
    println!(
        "shift_algebra_neighbor11_probe p={p} q={} trace={} psi11_degree={} linear_part={linear_part:?} degree_le5_part={degree_le5_part:?} poly_muls={} poly_divisions={} gcd_steps={} exponent_squares={} fixture_work={fixture_work} probe_work={work} scope=division_polynomial_probe_no_field_scan",
        curve.q,
        p as i64 + 1 - curve.q as i64,
        psi11.len() - 1,
        counts.poly_muls,
        counts.poly_divisions,
        counts.gcd_steps,
        counts.exponent_squares
    );
    let mut new_filters: Vec<(u64, Poly, u64)> = Vec::new();
    let mut search_total = Work::default();
    if linear_part.len() == 1 && degree_le5_part.len() == 11 {
        let mut rng = Rng::new(20261226);
        let Some(kernels) =
            split_two_equal_factors(&degree_le5_part, 5, p, &mut rng, &mut work, &mut counts)
        else {
            eprintln!("degree-eleven quintic-factor splitting exhausted its trial cap");
            return false;
        };
        for kernel in kernels {
            assert!(
                divide(&psi11, &kernel, p, &mut work, &mut counts)
                    .1
                    .is_empty()
            );
            let tangent = vec![curve.a, 0, 3];
            let numerator = minus(
                &times(&tangent, &tangent, p, &mut work, &mut counts),
                &scale(
                    &times(&[0, 1], &f, p, &mut work, &mut counts),
                    8,
                    p,
                    &mut work,
                ),
                p,
                &mut work,
            );
            let exponent = (p as u128).pow(5) - 2;
            let inverse = power_mod_wide(
                &scale(&f, 4, p, &mut work),
                exponent,
                &kernel,
                p,
                &mut work,
                &mut counts,
            );
            let doubled = divide(
                &times(&numerator, &inverse, p, &mut work, &mut counts),
                &kernel,
                p,
                &mut work,
                &mut counts,
            )
            .1;
            let kernel_verified = doubled != vec![0, 1]
                && compose_mod(&kernel, &doubled, &kernel, p, &mut work, &mut counts).is_empty();
            let e1 = sub(0, kernel[4], p, &mut work);
            let e2 = kernel[3];
            let e3 = sub(0, kernel[2], p, &mut work);
            let sum_squares = sub(
                mul(e1, e1, p, &mut work),
                mul(2, e2, p, &mut work),
                p,
                &mut work,
            );
            let sum_cubes = add(
                sub(
                    mul(e1, sum_squares, p, &mut work),
                    mul(e1, e2, p, &mut work),
                    p,
                    &mut work,
                ),
                mul(3, e3, p, &mut work),
                p,
                &mut work,
            );
            let sum_tangent = add(
                mul(3, sum_squares, p, &mut work),
                mul(5, curve.a, p, &mut work),
                p,
                &mut work,
            );
            let sum_velu = add(
                add(
                    mul(5, sum_cubes, p, &mut work),
                    mul(3, mul(curve.a, e1, p, &mut work), p, &mut work),
                    p,
                    &mut work,
                ),
                mul(10, curve.b, p, &mut work),
                p,
                &mut work,
            );
            let target_a = sub(curve.a, mul(10, sum_tangent, p, &mut work), p, &mut work);
            let target_b = sub(curve.b, mul(14, sum_velu, p, &mut work), p, &mut work);
            let target_j = j_invariant(target_a, target_b, p, &mut work);
            println!(
                "shift_algebra_neighbor11_kernel p={p} kernel={kernel:?} doubled={doubled:?} kernel_verified={kernel_verified} target_a={target_a} target_b={target_b} target_j={target_j} split_trials={} rng_draws={} algebra_work={work}",
                counts.split_trials, rng.draws
            );
            if kernel_verified {
                let (x_numerator, h_squared) =
                    odd_x_numerator(&kernel, &curve, &mut work, &mut counts);
                assert_eq!(x_numerator.len(), 12);
                let map_checks = verify_odd_x_map(
                    &x_numerator,
                    &h_squared,
                    &curve,
                    target_a,
                    target_b,
                    &mut work,
                );
                let Some((matches, search_work)) =
                    run_with_matches(field_p, target_j, Some((target_a, target_b)))
                else {
                    return false;
                };
                search_total += search_work;
                println!(
                    "shift_algebra_neighbor11_prym p={p} kernel={kernel:?} target_j={target_j} matching_shifts_and_scales={matches:?} prym_search_work={search_work} scope=verified_degree_eleven_kernel_target_search"
                );
                for (shift, model_scale) in matches {
                    let scale_squared = mul(model_scale, model_scale, p, &mut work);
                    let twist = curve_rhs(shift, &curve, &mut work);
                    let a2 = add(
                        mul(3, mul(shift, shift, p, &mut work), p, &mut work),
                        curve.a,
                        p,
                        &mut work,
                    );
                    let prym_shift = mul(a2, inv(3, p, &mut work), p, &mut work);
                    let filter = minus(
                        &scale(&x_numerator, scale_squared, p, &mut work),
                        &scale(&h_squared, prym_shift, p, &mut work),
                        p,
                        &mut work,
                    );
                    assert_eq!(filter.len(), 12);
                    for k in 1..=8 {
                        let source = curve.scalar(k, curve.g, &mut work).unwrap();
                        let denominator = evaluate(&h_squared, source.x, p, &mut work);
                        let image_x = mul(
                            evaluate(&x_numerator, source.x, p, &mut work),
                            inv(denominator, p, &mut work),
                            p,
                            &mut work,
                        );
                        let u = sub(
                            mul(scale_squared, image_x, p, &mut work),
                            prym_shift,
                            p,
                            &mut work,
                        );
                        let filter_value = evaluate(&filter, source.x, p, &mut work);
                        assert_eq!(mul(u, denominator, p, &mut work), filter_value);
                        if u != 0 {
                            assert_eq!(
                                pow(
                                    mul(twist, filter_value, p, &mut work),
                                    (p - 1) / 2,
                                    p,
                                    &mut work
                                ),
                                pow(
                                    mul(twist, inv(u, p, &mut work), p, &mut work),
                                    (p - 1) / 2,
                                    p,
                                    &mut work
                                )
                            );
                        }
                    }
                    println!(
                        "shift_algebra_neighbor11_filter p={p} kernel={kernel:?} shift={shift} scale={model_scale} twist={twist} denominator={h_squared:?} x_map_numerator={x_numerator:?} filter_coefficients_ascending={filter:?} map_checks={map_checks} pullback_checks=8 cumulative_algebra_work={work} scope=verified_degree_eleven_velu_pullback_character_filter"
                    );
                    new_filters.push((shift, filter, twist));
                }
            }
        }
    }
    if p == 10009 && new_filters.len() == 3 {
        let reference = extra_fixture_filters(p).unwrap();
        for ((shift, poly, twist), expected) in new_filters.iter().zip(&reference[4..7]) {
            assert_eq!(
                (*shift, poly, *twist),
                (expected.0, &expected.1, expected.2)
            );
        }
        let Some((mut existing, existing_work)) = crate::isogeny::fast_polynomial_filters(field_p)
        else {
            return false;
        };
        // Previously audited fixture filters from the degree-five and -seven commands.
        existing.push((vec![8612, 2869, 6363, 2305, 8501, 7008], 4014));
        existing.push((vec![9410, 3459, 1769, 1180, 8335, 3759, 9300, 4804], 6305));
        existing.push((vec![498, 8500, 8782, 3252, 3491, 3030, 2869, 7974], 1795));
        existing.push((vec![7861, 1458, 6176, 3643, 7723, 1880, 2128, 8464], 4343));
        let mut diagnostic_work = Work::default();
        let mut polynomials: Vec<Poly> = existing.iter().map(|(poly, _)| poly.clone()).collect();
        polynomials.extend(new_filters.iter().map(|(_, poly, _)| poly.clone()));
        let (independent, gcd_checks, divisions) =
            squarefree_coprime(&polynomials, p, &mut diagnostic_work);
        assert!(independent);
        let mut point = curve.g;
        let mut selected_eight = 0_u64;
        let mut selected_eleven = 0_u64;
        let mut character_tests = 0_u64;
        for _ in 1..curve.q {
            let x = point.unwrap().x;
            let mut passes = true;
            for (poly, twist) in existing.iter().skip(1) {
                character_tests += 1;
                let value = mul(
                    *twist,
                    evaluate(poly, x, p, &mut diagnostic_work),
                    p,
                    &mut diagnostic_work,
                );
                if value == 0 || pow(value, (p - 1) / 2, p, &mut diagnostic_work) != 1 {
                    passes = false;
                    break;
                }
            }
            if passes {
                selected_eight += 1;
                let mut new_passes = true;
                for (_, poly, twist) in &new_filters {
                    character_tests += 1;
                    let value = mul(
                        *twist,
                        evaluate(poly, x, p, &mut diagnostic_work),
                        p,
                        &mut diagnostic_work,
                    );
                    if value == 0 || pow(value, (p - 1) / 2, p, &mut diagnostic_work) != 1 {
                        new_passes = false;
                        break;
                    }
                }
                selected_eleven += u64::from(new_passes);
            }
            point = curve.plus(point, curve.g, &mut diagnostic_work);
        }
        assert_eq!(point, None);
        let mut full_command_work = fixture_work;
        full_command_work += work;
        full_command_work += search_total;
        full_command_work += existing_work;
        full_command_work += diagnostic_work;
        println!(
            "shift_algebra_neighbor11_independence p={p} degrees=[3,3,3,1,1,5,7,7,7,11,11,11] independent={independent} gcd_checks={gcd_checks} polynomial_divisions={divisions} selected_eight={selected_eight} selected_eleven={selected_eleven} affine_points={} character_tests={character_tests} existing_setup_work={existing_work} diagnostic_work={diagnostic_work} full_command_work={full_command_work} scope=charged_toy_field_census_not_operational_setup",
            curve.q - 1
        );
    }
    true
}

pub struct DiscoveredFamily {
    pub shifts: [u64; 4],
    pub cubic_maps: [(u64, u64, u64); 2],
    pub linear_maps: [(u64, u64); 2],
    pub work: Work,
}

pub fn discover_neighbor_family(field_p: u64) -> Option<DiscoveredFamily> {
    if crate::ec::fixture(field_p).is_none() {
        eprintln!("shift-algebra-neighbor3 needs a supported prime field");
        return None;
    }
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(field_p, &mut fixture_work);
    let p = curve.p;
    let mut work = Work::default();
    let mut counts = Counts::default();
    // The short-Weierstrass 3-division polynomial.
    let division = vec![
        sub(0, mul(curve.a, curve.a, p, &mut work), p, &mut work),
        mul(12, curve.b, p, &mut work),
        mul(6, curve.a, p, &mut work),
        0,
        3,
    ];
    let mut rng = Rng::new(20261224);
    let Some((roots, _)) = field_roots(&division, p, &mut rng, &mut work, &mut counts) else {
        eprintln!("division-polynomial splitting exhausted its trial cap");
        return None;
    };
    if roots.is_empty() {
        eprintln!("source curve has no rational degree-three kernel x-coordinate");
        return None;
    }
    let source_j = j_invariant(curve.a, curve.b, p, &mut work);
    let mut neighbors = Vec::new();
    for root in roots {
        assert_eq!(evaluate(&division, root, p, &mut work), 0);
        let square = mul(root, root, p, &mut work);
        let tangent = add(mul(3, square, p, &mut work), curve.a, p, &mut work);
        let cube = mul(square, root, p, &mut work);
        let velu_sum = add(
            add(
                mul(5, cube, p, &mut work),
                mul(mul(3, curve.a, p, &mut work), root, p, &mut work),
                p,
                &mut work,
            ),
            mul(2, curve.b, p, &mut work),
            p,
            &mut work,
        );
        let target_a = sub(curve.a, mul(10, tangent, p, &mut work), p, &mut work);
        let target_b = sub(curve.b, mul(14, velu_sum, p, &mut work), p, &mut work);
        let target_j = j_invariant(target_a, target_b, p, &mut work);
        neighbors.push((root, target_a, target_b, target_j));
    }
    println!(
        "shift_algebra_neighbor3 p={p} q={} generator={:?} source_j={source_j} division_coefficients={division:?} neighbors={neighbors:?} poly_muls={} poly_divisions={} gcd_steps={} exponent_squares={} split_trials={} rng_draws={} fixture_work={fixture_work} algebra_work={work} scope=constant_degree_neighbor_search",
        curve.q,
        curve.g,
        counts.poly_muls,
        counts.poly_divisions,
        counts.gcd_steps,
        counts.exponent_squares,
        counts.split_trials,
        rng.draws
    );
    let mut discovery_work = fixture_work;
    discovery_work += work;
    let mut degree_three = Vec::new();
    for (kernel_x, target_a, target_b, target_j) in neighbors {
        let (matches, part_work) = run_with_matches(field_p, target_j, Some((target_a, target_b)))?;
        discovery_work += part_work;
        degree_three.extend(
            matches
                .into_iter()
                .map(|(shift, scale)| (shift, scale, kernel_x)),
        );
    }
    let (isomorphic, part_work) = run_with_matches(field_p, source_j, Some((curve.a, curve.b)))?;
    discovery_work += part_work;
    let mut isomorphic = isomorphic;
    degree_three.sort_unstable();
    degree_three.dedup();
    isomorphic.sort_unstable();
    isomorphic.dedup();
    if degree_three.len() < 2 || isomorphic.len() < 2 {
        eprintln!("algebraic search found fewer than two degree-three and two isomorphic shifts");
        return None;
    }
    let cubic_maps = [degree_three[0], degree_three[1]];
    let linear_maps = [isomorphic[0], isomorphic[1]];
    let shifts = [
        cubic_maps[0].0,
        cubic_maps[1].0,
        linear_maps[0].0,
        linear_maps[1].0,
    ];
    println!(
        "shift_algebra_family p={p} shifts={shifts:?} degree_three_candidates={degree_three:?} isomorphic_candidates={isomorphic:?} discovery_work={discovery_work} includes_fixture_certifications=true"
    );
    Some(DiscoveredFamily {
        shifts,
        cubic_maps,
        linear_maps,
        work: discovery_work,
    })
}
