//! Exact F_p arithmetic, deterministic SplitMix64 PRNG, S_3 evaluator,
//! factor-base construction, curve/target selection, and exhaustive oracle.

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
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    (a + b) % p
}

pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    (a + p - (b % p)) % p
}

pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn bit_width(p: u64) -> usize {
    let mut w = 0usize;
    let mut v = p - 1;
    while v > 0 {
        w += 1;
        v >>= 1;
    }
    w.max(1)
}

/// Evaluates the 3rd Semaev summation polynomial S_3(x1, x2, xr) mod p for y^2 = x^3 + a*x + b.
pub fn eval_s3(x1: u64, x2: u64, xr: u64, a: u64, b: u64, p: u64) -> u64 {
    let sum = add_mod(x1, x2, p);
    let diff = sub_mod(x1, x2, p);
    let prod = mul_mod(x1, x2, p);

    // Term 1: (x1 - x2)^2 * xr^2
    let diff2 = mul_mod(diff, diff, p);
    let xr2 = mul_mod(xr, xr, p);
    let t1 = mul_mod(diff2, xr2, p);

    // Term 2: -2 * ((x1 + x2)*(x1*x2 + a) + 2*b) * xr
    let prod_plus_a = add_mod(prod, a, p);
    let inner = add_mod(mul_mod(sum, prod_plus_a, p), mul_mod(2, b, p), p);
    let t2 = mul_mod(mul_mod(2, inner, p), xr, p);

    // Term 3: (x1*x2 - a)^2
    let prod_minus_a = sub_mod(prod, a, p);
    let t3 = mul_mod(prod_minus_a, prod_minus_a, p);

    // Term 4: -4 * b * (x1 + x2)
    let t4 = mul_mod(mul_mod(4, b, p), sum, p);

    let pos = add_mod(t1, t3, p);
    let neg = add_mod(t2, t4, p);
    sub_mod(pos, neg, p)
}

/// Returns the sorted multiplicative subgroup V_kum = { x in F_p : x^size == 1 (mod p) }.
pub fn kummer_subgroup(p: u64, size: usize) -> Vec<u64> {
    assert!(
        (p - 1).is_multiple_of(size as u64),
        "size must divide p - 1"
    );
    let mut v: Vec<u64> = (1..p)
        .filter(|&x| pow_mod(x, size as u64, p) == 1)
        .collect();
    assert_eq!(v.len(), size);
    v.sort_unstable();
    v
}

/// Samples a deterministic random subset V_rand of F_p of exact cardinality `size`.
pub fn random_factor_base(p: u64, size: usize, seed: u64) -> Vec<u64> {
    let mut rng = SplitMix64::new(seed);
    let mut pool: Vec<u64> = (0..p).collect();
    for i in 0..size {
        let j = i + (rng.next_range((p as usize - i) as u64) as usize);
        pool.swap(i, j);
    }
    let mut v = pool[..size].to_vec();
    v.sort_unstable();
    v
}

/// Computes coefficients c[0..=deg] of monic P_V(x) = prod_{v in V} (x - v) = sum c[k] x^k mod p.
pub fn vanishing_poly_coeffs(v: &[u64], p: u64) -> Vec<u64> {
    let mut coeffs = vec![1u64];
    for &root in v {
        let neg_root = sub_mod(0, root, p);
        let mut next = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            next[i] = add_mod(next[i], mul_mod(c, neg_root, p), p);
            next[i + 1] = add_mod(next[i + 1], c, p);
        }
        coeffs = next;
    }
    assert_eq!(*coeffs.last().unwrap(), 1);
    coeffs
}

/// Evaluates polynomial sum c[k] x^k mod p via Horner's method.
pub fn eval_poly(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = add_mod(mul_mod(acc, x, p), c, p);
    }
    acc
}

/// Exact O(|V|^2) exhaustive ground-truth oracle for S_3(x1, x2, xr) = 0 with x1, x2 in V.
pub fn exhaustive_oracle(v: &[u64], xr: u64, a: u64, b: u64, p: u64) -> Option<(u64, u64)> {
    for &x1 in v {
        for &x2 in v {
            if eval_s3(x1, x2, xr, a, b, p) == 0 {
                return Some((x1, x2));
            }
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct CurveSpec {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Debug)]
pub struct TargetSpec {
    pub xr: u64,
    pub expected_sat: bool,
}

/// Deterministic curve selection per SEEDS.json rule.
pub fn select_curve(p: u64, root_seed: u64, sizes: &[usize]) -> CurveSpec {
    let mut rng = SplitMix64::new(root_seed ^ p.wrapping_mul(0x517C_C1B7_2722_0A95));
    for _ in 0..10_000 {
        let a = 1 + rng.next_range(p - 1);
        let b = 1 + rng.next_range(p - 1);
        let disc = add_mod(
            mul_mod(4, pow_mod(a, 3, p), p),
            mul_mod(27, mul_mod(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let mut ok = true;
        for &sz in sizes {
            let v_kum = kummer_subgroup(p, sz);
            let v_rand = random_factor_base(
                p,
                sz,
                root_seed ^ (p << 16) ^ (sz as u64) ^ 0xA5A5_5A5A,
            );
            for v in [&v_kum, &v_rand] {
                let mut sat_cnt = 0usize;
                let mut unsat_cnt = 0usize;
                for xr in 0..p {
                    if exhaustive_oracle(v, xr, a, b, p).is_some() {
                        sat_cnt += 1;
                    } else {
                        unsat_cnt += 1;
                    }
                    if sat_cnt >= 2 && unsat_cnt >= 2 {
                        break;
                    }
                }
                if sat_cnt < 2 || unsat_cnt < 2 {
                    ok = false;
                    break;
                }
            }
            if !ok {
                break;
            }
        }
        if ok {
            return CurveSpec { p, a, b };
        }
    }
    panic!("Failed to select admissible curve for p = {p}");
}

/// Selects `n_sat` SAT targets and `n_unsat` UNSAT targets deterministically.
pub fn select_targets(
    curve: &CurveSpec,
    v: &[u64],
    seed: u64,
    n_sat: usize,
    n_unsat: usize,
) -> Vec<TargetSpec> {
    let mut rng = SplitMix64::new(seed);
    let mut xs: Vec<u64> = (0..curve.p).collect();
    for i in 0..xs.len() {
        let j = i + (rng.next_range((xs.len() - i) as u64) as usize);
        xs.swap(i, j);
    }
    let mut sats = Vec::new();
    let mut unsats = Vec::new();
    for xr in xs {
        let is_sat = exhaustive_oracle(v, xr, curve.a, curve.b, curve.p).is_some();
        if is_sat && sats.len() < n_sat {
            sats.push(TargetSpec {
                xr,
                expected_sat: true,
            });
        } else if !is_sat && unsats.len() < n_unsat {
            unsats.push(TargetSpec {
                xr,
                expected_sat: false,
            });
        }
        if sats.len() == n_sat && unsats.len() == n_unsat {
            break;
        }
    }
    assert_eq!(sats.len(), n_sat);
    assert_eq!(unsats.len(), n_unsat);
    sats.extend(unsats);
    sats
}
