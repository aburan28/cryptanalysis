use crate::bigint::BigInt;

/// Exact BigInt Horner evaluation of univariate polynomial h(x) = sum_k coeffs[k] x^k.
pub fn eval_univariate_bigint(coeffs: &[BigInt], x: i64) -> BigInt {
    let xb = BigInt::from_i64(x);
    let mut acc = BigInt::zero();
    for c in coeffs.iter().rev() {
        acc = acc.mul(&xb).add(c);
    }
    acc
}

/// Exact BigInt evaluation of bivariate polynomial given monomial list (a_k, b_k).
pub fn eval_bivar_bigint(coeffs: &[BigInt], mons: &[(usize, usize)], u1: i64, u2: i64) -> BigInt {
    let b1 = BigInt::from_i64(u1);
    let b2 = BigInt::from_i64(u2);
    let mut max_a = 0usize;
    let mut max_b = 0usize;
    for &(a, b) in mons {
        max_a = max_a.max(a);
        max_b = max_b.max(b);
    }
    let mut p1 = vec![BigInt::one(); max_a + 1];
    for i in 1..=max_a {
        p1[i] = p1[i - 1].mul(&b1);
    }
    let mut p2 = vec![BigInt::one(); max_b + 1];
    for j in 1..=max_b {
        p2[j] = p2[j - 1].mul(&b2);
    }
    let mut acc = BigInt::zero();
    for (c, &(a, b)) in coeffs.iter().zip(mons.iter()) {
        if !c.is_zero() {
            acc = acc.add(&c.mul(&p1[a]).mul(&p2[b]));
        }
    }
    acc
}

#[derive(Clone, Copy, Debug)]
struct C64(f64, f64);

impl C64 {
    fn add(self, o: Self) -> Self {
        Self(self.0 + o.0, self.1 + o.1)
    }
    fn sub(self, o: Self) -> Self {
        Self(self.0 - o.0, self.1 - o.1)
    }
    fn mul(self, o: Self) -> Self {
        Self(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: Self) -> Self {
        let d = o.0 * o.0 + o.1 * o.1;
        if d < 1e-300 {
            Self(0.0, 0.0)
        } else {
            Self((self.0 * o.0 + self.1 * o.1) / d, (self.1 * o.0 - self.0 * o.1) / d)
        }
    }
    fn norm2(self) -> f64 {
        self.0 * self.0 + self.1 * self.1
    }
}

fn durand_kerner_real_roots(coeffs: &[f64]) -> Vec<f64> {
    let mut d = coeffs.len();
    while d > 0 && coeffs[d - 1].abs() < 1e-30 {
        d -= 1;
    }
    if d <= 1 {
        return Vec::new();
    }
    let deg = d - 1;
    let lead = coeffs[deg];
    let monic: Vec<f64> = (0..=deg).map(|i| coeffs[i] / lead).collect();
    if deg == 1 {
        return vec![-monic[0]];
    }
    if deg == 2 {
        let b = monic[1];
        let c = monic[0];
        let disc = b * b - 4.0 * c;
        if disc >= -1e-12 {
            let s = disc.max(0.0).sqrt();
            return vec![0.5 * (-b - s), 0.5 * (-b + s)];
        }
        return Vec::new();
    }

    // Cauchy radius for initial roots
    let mut r = 1.0f64;
    for &c in &monic[..deg] {
        r = r.max(1.0 + c.abs());
    }
    r = r.min(4.0);
    let mut roots: Vec<C64> = (0..deg)
        .map(|k| {
            let ang = 2.0 * std::f64::consts::PI * (k as f64) / (deg as f64) + 0.1234567;
            C64(r * ang.cos(), r * ang.sin())
        })
        .collect();

    for _iter in 0..220 {
        let mut max_step = 0.0f64;
        for i in 0..deg {
            let z = roots[i];
            let mut val = C64(monic[deg], 0.0);
            for k in (0..deg).rev() {
                val = val.mul(z).add(C64(monic[k], 0.0));
            }
            let mut denom = C64(1.0, 0.0);
            for (j, &rj) in roots.iter().enumerate().take(deg) {
                if i != j {
                    denom = denom.mul(z.sub(rj));
                }
            }
            let step = val.div(denom);
            roots[i] = z.sub(step);
            max_step = max_step.max(step.norm2());
        }
        if max_step < 1e-26 {
            break;
        }
    }

    let mut real_roots = Vec::new();
    for z in roots {
        if z.1.abs() < 0.05 && z.0.is_finite() {
            real_roots.push(z.0);
        }
    }
    real_roots
}

/// Zero-brute-force univariate integer root extraction using scaled Durand-Kerner + derivative polish
/// + exact BigInt Horner verification h(x) == 0.
pub fn find_int_roots_univariate(coeffs: &[BigInt], x_bound: i64) -> Vec<i64> {
    let mut deg = coeffs.len();
    while deg > 0 && coeffs[deg - 1].is_zero() {
        deg -= 1;
    }
    if deg <= 1 {
        return Vec::new();
    }
    let h = &coeffs[..deg];
    let mut found = Vec::new();
    if eval_univariate_bigint(h, 0).is_zero() {
        found.push(0);
    }

    // Build scaled polynomial H(u) = h(u * X) / 2^shift so u in [-1, 1] and coeffs are O(1)
    let x_scale = x_bound.max(1) as u64;
    let xb = BigInt::from_u64(x_scale);
    let mut scaled_big = Vec::with_capacity(deg);
    let mut xp = BigInt::one();
    let mut max_bits = 0usize;
    for c in h {
        let term = c.mul(&xp);
        max_bits = max_bits.max(term.bit_len());
        scaled_big.push(term);
        xp = xp.mul(&xb);
    }
    if max_bits == 0 {
        return found;
    }
    let shift = max_bits.saturating_sub(50);
    let mut h_f64: Vec<f64> = scaled_big.iter().map(|v| v.to_f64_shifted(shift)).collect();
    let max_abs = h_f64.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
    if max_abs > 0.0 {
        for v in &mut h_f64 {
            *v /= max_abs;
        }
    }

    let mut candidates = durand_kerner_real_roots(&h_f64);
    // Also check derivative roots in case of multiple roots
    if h_f64.len() >= 3 {
        let deriv: Vec<f64> = (1..h_f64.len()).map(|i| (i as f64) * h_f64[i]).collect();
        candidates.extend(durand_kerner_real_roots(&deriv));
    }

    for u in candidates {
        let approx = (u * (x_scale as f64)).round();
        if !approx.is_finite() || approx.abs() > (x_bound as f64) + 4.0 {
            continue;
        }
        let base = approx as i64;
        for delta in -2..=2 {
            let cand = base + delta;
            if cand.abs() <= x_bound && eval_univariate_bigint(h, cand).is_zero() {
                found.push(cand);
            }
        }
    }
    found.sort_unstable();
    found.dedup();
    found
}

// ============================================================================
// Exact modular Sylvester resultant + Cantor-Zassenhaus root finding mod Q_MOD
// ============================================================================

/// 61-bit Mersenne prime 2^61 - 1 (exact u128 arithmetic without overflow).
const Q_MOD: u64 = (1u64 << 61) - 1;

#[inline]
fn add_q(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= Q_MOD { s - Q_MOD } else { s }
}

#[inline]
fn sub_q(a: u64, b: u64) -> u64 {
    if a >= b { a - b } else { a + Q_MOD - b }
}

#[inline]
fn mul_q(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % (Q_MOD as u128)) as u64
}

fn pow_q(mut base: u64, mut exp: u64) -> u64 {
    let mut acc = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_q(acc, base);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_q(base, base);
        }
    }
    acc
}

fn inv_q(a: u64) -> u64 {
    pow_q(a, Q_MOD - 2)
}

fn trim_poly(p: &mut Vec<u64>) {
    while p.last() == Some(&0) {
        p.pop();
    }
}

fn poly_mul_q(a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            out[i + j] = add_q(out[i + j], mul_q(av, bv));
        }
    }
    trim_poly(&mut out);
    out
}

fn poly_rem_q(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut r = a.to_vec();
    trim_poly(&mut r);
    let mut d = b.to_vec();
    trim_poly(&mut d);
    if d.is_empty() {
        return Vec::new();
    }
    let db = d.len() - 1;
    let inv_lead = inv_q(d[db]);
    while r.len() >= d.len() {
        let shift = r.len() - d.len();
        let coeff = mul_q(*r.last().unwrap(), inv_lead);
        for i in 0..=db {
            let sub = mul_q(coeff, d[i]);
            r[shift + i] = sub_q(r[shift + i], sub);
        }
        trim_poly(&mut r);
    }
    r
}

fn poly_div_exact_q(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut r = a.to_vec();
    trim_poly(&mut r);
    let mut d = b.to_vec();
    trim_poly(&mut d);
    if r.len() < d.len() || d.is_empty() {
        return Vec::new();
    }
    let db = d.len() - 1;
    let inv_lead = inv_q(d[db]);
    let mut q = vec![0u64; r.len() - d.len() + 1];
    while r.len() >= d.len() {
        let shift = r.len() - d.len();
        let coeff = mul_q(*r.last().unwrap(), inv_lead);
        q[shift] = coeff;
        for i in 0..=db {
            let sub = mul_q(coeff, d[i]);
            r[shift + i] = sub_q(r[shift + i], sub);
        }
        trim_poly(&mut r);
    }
    trim_poly(&mut q);
    q
}

fn poly_gcd_q(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    trim_poly(&mut x);
    trim_poly(&mut y);
    while !y.is_empty() {
        let r = poly_rem_q(&x, &y);
        x = y;
        y = r;
    }
    if let Some(&lead) = x.last() {
        let inv = inv_q(lead);
        for c in &mut x {
            *c = mul_q(*c, inv);
        }
    }
    x
}

fn poly_pow_mod_q(base: &[u64], mut exp: u64, modulus: &[u64]) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = poly_rem_q(base, modulus);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = poly_rem_q(&poly_mul_q(&acc, &b), modulus);
        }
        exp >>= 1;
        if exp > 0 {
            b = poly_rem_q(&poly_mul_q(&b, &b), modulus);
        }
    }
    acc
}

fn cantor_zassenhaus_roots(f: &[u64]) -> Vec<u64> {
    let mut f = f.to_vec();
    trim_poly(&mut f);
    if f.len() <= 1 {
        return Vec::new();
    }
    // Extract linear factors: g = gcd(f, x^Q - x)
    let x_poly = vec![0u64, 1u64];
    let mut xp = poly_pow_mod_q(&x_poly, Q_MOD, &f);
    if xp.len() < 2 {
        xp.resize(2, 0);
    }
    xp[1] = sub_q(xp[1], 1);
    trim_poly(&mut xp);
    let g = poly_gcd_q(&f, &xp);

    let mut roots = Vec::new();
    let mut stack = vec![g];
    let mut rng_state: u64 = 0x9E37_79B9_7F4A_7C15;

    while let Some(cur) = stack.pop() {
        if cur.len() <= 1 {
            continue;
        }
        if cur.len() == 2 {
            // cur = c0 + c1 * x -> root = -c0 / c1
            let r = mul_q(sub_q(0, cur[0]), inv_q(cur[1]));
            roots.push(r);
            continue;
        }
        let mut split = false;
        for _ in 0..40 {
            rng_state = rng_state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let a = rng_state % Q_MOD;
            let base = vec![a, 1u64];
            let mut h = poly_pow_mod_q(&base, (Q_MOD - 1) / 2, &cur);
            if h.is_empty() {
                h.push(Q_MOD - 1);
            } else {
                h[0] = sub_q(h[0], 1);
            }
            trim_poly(&mut h);
            let d = poly_gcd_q(&cur, &h);
            if d.len() > 1 && d.len() < cur.len() {
                let q = poly_div_exact_q(&cur, &d);
                stack.push(d);
                stack.push(q);
                split = true;
                break;
            }
        }
        if !split {
            // Fallback unreachable for distinct-degree squarefree factor, avoid infinite loop
            continue;
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn det_mod_q(mut mat: Vec<Vec<u64>>) -> u64 {
    let n = mat.len();
    if n == 0 {
        return 1;
    }
    let mut det = 1u64;
    for col in 0..n {
        let mut piv = col;
        while piv < n && mat[piv][col] == 0 {
            piv += 1;
        }
        if piv == n {
            return 0;
        }
        if piv != col {
            mat.swap(piv, col);
            det = sub_q(0, det);
        }
        let pv = mat[col][col];
        det = mul_q(det, pv);
        let inv_pv = inv_q(pv);
        let piv_row = mat[col].clone();
        for row in mat.iter_mut().take(n).skip(col + 1) {
            if row[col] == 0 {
                continue;
            }
            let factor = mul_q(row[col], inv_pv);
            for (cell, &pv) in row.iter_mut().zip(piv_row.iter()).take(n).skip(col) {
                let sub = mul_q(factor, pv);
                *cell = sub_q(*cell, sub);
            }
        }
    }
    det
}

fn sylvester_det_at_u1(f_u2: &[u64], g_u2: &[u64]) -> u64 {
    let mut df = f_u2.len();
    while df > 0 && f_u2[df - 1] == 0 {
        df -= 1;
    }
    let mut dg = g_u2.len();
    while dg > 0 && g_u2[dg - 1] == 0 {
        dg -= 1;
    }
    if df == 0 || dg == 0 {
        return 0;
    }
    let m = df - 1;
    let n = dg - 1;
    if m == 0 && n == 0 {
        return 1;
    }
    let dim = m + n;
    let mut mat = vec![vec![0u64; dim]; dim];
    for row in 0..n {
        for j in 0..=m {
            mat[row][row + j] = f_u2[m - j];
        }
    }
    for row in 0..m {
        for j in 0..=n {
            mat[n + row][row + j] = g_u2[n - j];
        }
    }
    det_mod_q(mat)
}

fn lagrange_interpolate_q(xs: &[u64], ys: &[u64]) -> Vec<u64> {
    let n = xs.len();
    let mut res = vec![0u64; n];
    for i in 0..n {
        let mut basis = vec![1u64];
        let mut denom = 1u64;
        for j in 0..n {
            if i == j {
                continue;
            }
            basis = poly_mul_q(&basis, &[sub_q(0, xs[j]), 1u64]);
            denom = mul_q(denom, sub_q(xs[i], xs[j]));
        }
        let scale = mul_q(ys[i], inv_q(denom));
        for (k, &c) in basis.iter().enumerate() {
            res[k] = add_q(res[k], mul_q(c, scale));
        }
    }
    trim_poly(&mut res);
    res
}

/// Extract exact integer bivariate roots (u1, u2) with |u1| <= e1_bound, |u2| <= e2_bound
/// of two bivariate polynomials h1, h2 via exact modular Sylvester resultant Res_{u2}(h1, h2)
/// + Cantor-Zassenhaus root finding + exact BigInt back-substitution & verification!
pub fn find_bivar_roots_resultant(
    h1: &[BigInt],
    h2: &[BigInt],
    mons: &[(usize, usize)],
    e1_bound: i64,
    e2_bound: i64,
) -> Vec<(i64, i64)> {
    let max_b = mons.iter().map(|&(_, b)| b).max().unwrap_or(0);
    let max_total = mons.iter().map(|&(a, b)| a + b).max().unwrap_or(0);
    let deg_res = 2 * max_total * max_b + 1;
    let n_pts = deg_res.max(17);

    let h1_mod: Vec<u64> = h1.iter().map(|c| c.rem_mod_u64(Q_MOD)).collect();
    let h2_mod: Vec<u64> = h2.iter().map(|c| c.rem_mod_u64(Q_MOD)).collect();

    let mut xs = Vec::with_capacity(n_pts);
    let mut ys = Vec::with_capacity(n_pts);
    for t in 0..n_pts {
        let u1_val = (t as u64) + 1;
        let mut f_u2 = vec![0u64; max_b + 1];
        let mut g_u2 = vec![0u64; max_b + 1];
        for (idx, &(a, b)) in mons.iter().enumerate() {
            let p_a = pow_q(u1_val, a as u64);
            if h1_mod[idx] != 0 {
                f_u2[b] = add_q(f_u2[b], mul_q(h1_mod[idx], p_a));
            }
            if h2_mod[idx] != 0 {
                g_u2[b] = add_q(g_u2[b], mul_q(h2_mod[idx], p_a));
            }
        }
        xs.push(u1_val);
        ys.push(sylvester_det_at_u1(&f_u2, &g_u2));
    }

    let res_poly = lagrange_interpolate_q(&xs, &ys);
    if res_poly.len() <= 1 {
        return Vec::new();
    }

    let u1_mod_roots = cantor_zassenhaus_roots(&res_poly);
    let mut out = Vec::new();
    for r in u1_mod_roots {
        let u1_cand = if r <= (e1_bound as u64) {
            r as i64
        } else if Q_MOD - r <= (e1_bound as u64) {
            -((Q_MOD - r) as i64)
        } else {
            continue;
        };

        // Substitute u1_cand into h1 (and h2 if h1 becomes identically zero in u2)
        let u1_big = BigInt::from_i64(u1_cand);
        let mut poly_u2 = vec![BigInt::zero(); max_b + 1];
        for (idx, &(a, b)) in mons.iter().enumerate() {
            if !h1[idx].is_zero() {
                let term = h1[idx].mul(&u1_big.pow_u32(a as u32));
                poly_u2[b] = poly_u2[b].add(&term);
            }
        }
        let mut u2_cands = find_int_roots_univariate(&poly_u2, e2_bound);
        if u2_cands.is_empty() {
            let mut poly2_u2 = vec![BigInt::zero(); max_b + 1];
            for (idx, &(a, b)) in mons.iter().enumerate() {
                if !h2[idx].is_zero() {
                    let term = h2[idx].mul(&u1_big.pow_u32(a as u32));
                    poly2_u2[b] = poly2_u2[b].add(&term);
                }
            }
            u2_cands = find_int_roots_univariate(&poly2_u2, e2_bound);
        }

        for u2_cand in u2_cands {
            if eval_bivar_bigint(h1, mons, u1_cand, u2_cand).is_zero()
                && eval_bivar_bigint(h2, mons, u1_cand, u2_cand).is_zero()
            {
                out.push((u1_cand, u2_cand));
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}
