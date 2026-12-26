use crate::field_ec::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sqrt, fp_sub, Curve, OpCounts, Pt, Rng,
};

/// Univariate polynomial over F_p in ascending degree `[c_0, c_1, ..., c_d]`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn from_vec(mut coeffs: Vec<u64>) -> Self {
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn eval(&self, x: u64, p: u64, ops: &mut OpCounts) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, x, p, ops), c, p);
        }
        acc
    }

    pub fn add(&self, rhs: &PolyFp, p: u64) -> PolyFp {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = rhs.coeffs.get(i).copied().unwrap_or(0);
            out.push(fp_add(a, b, p));
        }
        PolyFp::from_vec(out)
    }

    pub fn sub(&self, rhs: &PolyFp, p: u64) -> PolyFp {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = rhs.coeffs.get(i).copied().unwrap_or(0);
            out.push(fp_sub(a, b, p));
        }
        PolyFp::from_vec(out)
    }

    pub fn mul(&self, rhs: &PolyFp, p: u64, ops: &mut OpCounts) -> PolyFp {
        if self.is_zero() || rhs.is_zero() {
            return PolyFp::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in rhs.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = fp_mul(a, b, p, ops);
                out[i + j] = fp_add(out[i + j], prod, p);
            }
        }
        PolyFp::from_vec(out)
    }

    /// Symmetric squaring of a polynomial: uses `d + 1` squarings and `d(d+1)/2` multiplications.
    pub fn sqr_sym(&self, p: u64, ops: &mut OpCounts) -> PolyFp {
        if self.is_zero() {
            return PolyFp::zero();
        }
        let n = self.coeffs.len();
        let mut out = vec![0u64; 2 * n - 1];
        for i in 0..n {
            let sq = fp_sqr(self.coeffs[i], p, ops);
            out[2 * i] = fp_add(out[2 * i], sq, p);
            for j in (i + 1)..n {
                let prod = fp_mul(self.coeffs[i], self.coeffs[j], p, ops);
                let two_prod = fp_add(prod, prod, p);
                out[i + j] = fp_add(out[i + j], two_prod, p);
            }
        }
        PolyFp::from_vec(out)
    }

    pub fn div_rem(&self, den: &PolyFp, p: u64, ops: &mut OpCounts) -> (PolyFp, PolyFp) {
        assert!(!den.is_zero(), "division by zero polynomial");
        let d_den = den.coeffs.len() - 1;
        if self.coeffs.len() < den.coeffs.len() {
            return (PolyFp::zero(), self.clone());
        }
        let lc_den = *den.coeffs.last().unwrap();
        let inv_lc = if lc_den == 1 {
            1
        } else {
            fp_inv(lc_den, p, ops).expect("lc invertible")
        };
        let mut rem = self.coeffs.clone();
        let q_len = rem.len() - d_den;
        let mut quot = vec![0u64; q_len];
        for i in (0..q_len).rev() {
            let c = rem[i + d_den];
            if c == 0 {
                continue;
            }
            let factor = if inv_lc == 1 {
                c
            } else {
                fp_mul(c, inv_lc, p, ops)
            };
            quot[i] = factor;
            rem[i + d_den] = 0;
            for j in 0..d_den {
                let dj = den.coeffs[j];
                if dj != 0 {
                    let sub_v = fp_mul(factor, dj, p, ops);
                    rem[i + j] = fp_sub(rem[i + j], sub_v, p);
                }
            }
        }
        (PolyFp::from_vec(quot), PolyFp::from_vec(rem))
    }

    pub fn rem_monic(&self, den_monic: &PolyFp, p: u64, ops: &mut OpCounts) -> PolyFp {
        let k = den_monic.coeffs.len() - 1;
        debug_assert_eq!(den_monic.coeffs[k], 1);
        if self.coeffs.len() <= k {
            return self.clone();
        }
        let mut rem = self.coeffs.clone();
        for idx in (k..rem.len()).rev() {
            let lead = rem[idx];
            rem[idx] = 0;
            if lead == 0 {
                continue;
            }
            let shift = idx - k;
            for j in 0..k {
                let prod = fp_mul(lead, den_monic.coeffs[j], p, ops);
                rem[shift + j] = fp_sub(rem[shift + j], prod, p);
            }
        }
        rem.truncate(k);
        PolyFp::from_vec(rem)
    }

    pub fn make_monic(&self, p: u64, ops: &mut OpCounts) -> PolyFp {
        if self.is_zero() {
            return PolyFp::zero();
        }
        let lc = *self.coeffs.last().unwrap();
        if lc == 1 {
            return self.clone();
        }
        let inv = fp_inv(lc, p, ops).expect("nonzero lc");
        let out = self
            .coeffs
            .iter()
            .map(|&c| if c == 0 { 0 } else { fp_mul(c, inv, p, ops) })
            .collect();
        PolyFp::from_vec(out)
    }

    pub fn gcd(&self, rhs: &PolyFp, p: u64, ops: &mut OpCounts) -> PolyFp {
        let mut a = self.clone();
        let mut b = rhs.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, p, ops);
            a = b;
            b = r;
        }
        a.make_monic(p, ops)
    }

    pub fn derivative(&self, p: u64) -> PolyFp {
        if self.coeffs.len() <= 1 {
            return PolyFp::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            let mult = (i as u64) % p;
            out.push(((c as u128 * mult as u128) % (p as u128)) as u64);
        }
        PolyFp::from_vec(out)
    }
}

/// Binary powering `(X + delta)^exp mod f(X)` over F_p.
pub fn poly_pow_linear_mod(
    delta: u64,
    mut exp: u64,
    f_monic: &PolyFp,
    p: u64,
    ops: &mut OpCounts,
) -> PolyFp {
    let mut acc = PolyFp::from_vec(vec![1]);
    let mut base = PolyFp::from_vec(vec![delta % p, 1]).rem_monic(f_monic, p, ops);
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = acc.mul(&base, p, ops).rem_monic(f_monic, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = base.sqr_sym(p, ops).rem_monic(f_monic, p, ops);
        }
    }
    acc
}

/// Cantor-Zassenhaus complete F_p-root finder: returns `Some(roots_with_multiplicity)` iff `u`
/// splits completely into linear factors over F_p (with total multiplicity = deg(u)), else `None`.
pub fn split_all_fp_roots(u_monic: &PolyFp, p: u64, rng: &mut Rng, ops: &mut OpCounts) -> Option<Vec<u64>> {
    let deg = u_monic.deg()?;
    if deg == 0 {
        return Some(Vec::new());
    }
    if deg == 1 {
        return Some(vec![fp_neg(u_monic.coeffs[0], p)]);
    }
    if deg == 2 {
        // Fast exact quadratic formula: X^2 + u1 X + u0 = 0 => (X + u1/2)^2 = (u1/2)^2 - u0
        let inv2 = p.div_ceil(2);
        let half_u1 = fp_mul(u_monic.coeffs[1], inv2, p, ops);
        let disc = fp_sub(fp_sqr(half_u1, p, ops), u_monic.coeffs[0], p);
        let s = fp_sqrt(disc, p, ops)?;
        let r1 = fp_sub(s, half_u1, p);
        let r2 = fp_neg(fp_add(s, half_u1, p), p);
        let mut out = vec![r1, r2];
        out.sort_unstable();
        return Some(out);
    }
    // General degree >= 3: strip repeated factors via squarefree decomposition / gcd(f, f')
    let deriv = u_monic.derivative(p);
    let g_rep = u_monic.gcd(&deriv, p, ops);
    if g_rep.deg().unwrap_or(0) > 0 {
        let (q_part, rem) = u_monic.div_rem(&g_rep, p, ops);
        debug_assert!(rem.is_zero());
        let mut r_left = split_all_fp_roots(&g_rep, p, rng, ops)?;
        let mut r_right = split_all_fp_roots(&q_part, p, rng, ops)?;
        r_left.append(&mut r_right);
        r_left.sort_unstable();
        return Some(r_left);
    }
    // Now u_monic is squarefree! Check X^p == X mod u_monic
    let xp = poly_pow_linear_mod(0, p, u_monic, p, ops);
    let x_poly = PolyFp::from_vec(vec![0, 1]);
    if xp != x_poly {
        return None;
    }
    // Equal-degree splitting into linear factors
    let mut stack = vec![u_monic.clone()];
    let mut roots = Vec::with_capacity(deg);
    let half_p = (p - 1) / 2;
    let mut safety = 0usize;
    while let Some(cur) = stack.pop() {
        let d = cur.deg().unwrap_or(0);
        if d == 0 {
            continue;
        }
        if d == 1 {
            roots.push(fp_neg(cur.coeffs[0], p));
            continue;
        }
        if d == 2 {
            let mut sub_roots = split_all_fp_roots(&cur, p, rng, ops)?;
            roots.append(&mut sub_roots);
            continue;
        }
        loop {
            safety += 1;
            assert!(safety < 10_000, "CZ equal-degree splitting bounded cap");
            let delta = rng.next_mod(p);
            let h = poly_pow_linear_mod(delta, half_p, &cur, p, ops);
            let h_minus_1 = h.sub(&PolyFp::from_vec(vec![1]), p);
            let g = cur.gcd(&h_minus_1, p, ops);
            let gd = g.deg().unwrap_or(0);
            if gd > 0 && gd < d {
                let (other, _) = cur.div_rem(&g, p, ops);
                stack.push(g);
                stack.push(other);
                break;
            }
        }
    }
    roots.sort_unstable();
    Some(roots)
}

/// Canonical monic Weierstrass L((k+1)O) section `(A_s(X), B_s(X), U_s(X))` matching `SharedCoeffL6O.lean`.
#[derive(Clone, Debug)]
pub struct SectionEval {
    pub k: usize,
    pub a_poly: PolyFp,
    pub b_poly: PolyFp,
    pub u_coeffs: Vec<u64>, // length k + 1, monic u_coeffs[k] == 1
}

impl SectionEval {
    pub fn build(curve: &Curve, r_pt: Pt, k: usize, s: &[u64], ops: &mut OpCounts) -> Self {
        assert!(!r_pt.inf);
        assert_eq!(s.len(), k - 1);
        let p = curve.p;
        let a = curve.a;
        let b = curve.b;
        let xr = r_pt.x;
        let yr = r_pt.y;
        let two = 2u64 % p;
        match k {
            2 => {
                let s1 = s[0];
                // A2 = -yR + s1*(X - xR) = (-yR - s1*xR) + s1*X
                let a0 = fp_neg(fp_add(yr, fp_mul(s1, xr, p, ops), p), p);
                let a_poly = PolyFp::from_vec(vec![a0, s1]);
                let b_poly = PolyFp::from_vec(vec![1]);
                let s1_2 = fp_sqr(s1, p, ops);
                let xr_2 = fp_sqr(xr, p, ops);
                let u1 = fp_sub(xr, s1_2, p);
                let u0 = fp_add(
                    fp_add(a, fp_mul(s1_2, xr, p, ops), p),
                    fp_add(fp_mul(two, fp_mul(s1, yr, p, ops), p, ops), xr_2, p),
                    p,
                );
                Self {
                    k: 2,
                    a_poly,
                    b_poly,
                    u_coeffs: vec![u0, u1, 1],
                }
            }
            3 => {
                let (s1, s2) = (s[0], s[1]);
                // A3 = (X^2 - xR^2) + s1*(X - xR) - s2*yR
                let xr2 = fp_sqr(xr, p, ops);
                let a0 = fp_neg(
                    fp_add(
                        fp_add(xr2, fp_mul(s1, xr, p, ops), p),
                        fp_mul(s2, yr, p, ops),
                        p,
                    ),
                    p,
                );
                let a_poly = PolyFp::from_vec(vec![a0, s1, 1]);
                let b_poly = PolyFp::from_vec(vec![s2]);
                let s1_2 = fp_sqr(s1, p, ops);
                let s2_2 = fp_sqr(s2, p, ops);
                let xr3 = fp_mul(xr2, xr, p, ops);
                let u2 = fp_add(fp_sub(fp_mul(two, s1, p, ops), s2_2, p), xr, p);
                let u1 = fp_sub(
                    s1_2,
                    fp_add(
                        fp_add(fp_mul(s2_2, xr, p, ops), fp_mul(two, fp_mul(s2, yr, p, ops), p, ops), p),
                        xr2,
                        p,
                    ),
                    p,
                );
                let pos = [
                    fp_mul(a, s2_2, p, ops),
                    fp_mul(s1_2, xr, p, ops),
                    fp_mul(two, fp_mul(s1, fp_mul(s2, yr, p, ops), p, ops), p, ops),
                    fp_mul(two, fp_mul(s1, xr2, p, ops), p, ops),
                    fp_mul(s2_2, xr2, p, ops),
                    fp_mul(two, fp_mul(s2, fp_mul(xr, yr, p, ops), p, ops), p, ops),
                    xr3,
                ];
                let mut sum_neg = 0u64;
                for v in pos {
                    sum_neg = fp_add(sum_neg, v, p);
                }
                let u0 = fp_neg(sum_neg, p);
                Self {
                    k: 3,
                    a_poly,
                    b_poly,
                    u_coeffs: vec![u0, u1, u2, 1],
                }
            }
            4 => {
                let (s1, s2, s3) = (s[0], s[1], s[2]);
                // A4 = s2*(X^2 - xR^2) + s1*(X - xR) - (xR + s3)*yR; B4 = X + s3
                let xr2 = fp_sqr(xr, p, ops);
                let a0 = fp_neg(
                    fp_add(
                        fp_add(fp_mul(s2, xr2, p, ops), fp_mul(s1, xr, p, ops), p),
                        fp_mul(fp_add(xr, s3, p), yr, p, ops),
                        p,
                    ),
                    p,
                );
                let a_poly = PolyFp::from_vec(vec![a0, s1, s2]);
                let b_poly = PolyFp::from_vec(vec![s3, 1]);
                // Exact norm division: (W * B4^2 - A4^2) / (X - xR)
                let w_poly = PolyFp::from_vec(vec![b, a, 0, 1]);
                let b2 = b_poly.sqr_sym(p, ops);
                let a2 = a_poly.sqr_sym(p, ops);
                let norm = w_poly.mul(&b2, p, ops).sub(&a2, p);
                let lin = PolyFp::from_vec(vec![fp_neg(xr, p), 1]);
                let (u_poly, rem) = norm.div_rem(&lin, p, ops);
                debug_assert!(rem.is_zero());
                let mut u_coeffs = u_poly.coeffs;
                u_coeffs.resize(5, 0);
                debug_assert_eq!(u_coeffs[4], 1);
                Self {
                    k: 4,
                    a_poly,
                    b_poly,
                    u_coeffs,
                }
            }
            5 => {
                let (s1, s2, s3, s4) = (s[0], s[1], s[2], s[3]);
                // A5 = (X^3 - xR^3) + s2*(X^2 - xR^2) + s1*(X - xR) - (s4*xR + s3)*yR; B5 = s4*X + s3
                let xr2 = fp_sqr(xr, p, ops);
                let xr3 = fp_mul(xr2, xr, p, ops);
                let a0 = fp_neg(
                    fp_add(
                        fp_add(xr3, fp_mul(s2, xr2, p, ops), p),
                        fp_add(
                            fp_mul(s1, xr, p, ops),
                            fp_mul(fp_add(fp_mul(s4, xr, p, ops), s3, p), yr, p, ops),
                            p,
                        ),
                        p,
                    ),
                    p,
                );
                let a_poly = PolyFp::from_vec(vec![a0, s1, s2, 1]);
                let b_poly = PolyFp::from_vec(vec![s3, s4]);
                let w_poly = PolyFp::from_vec(vec![b, a, 0, 1]);
                let b2 = b_poly.sqr_sym(p, ops);
                let a2 = a_poly.sqr_sym(p, ops);
                let norm = a2.sub(&w_poly.mul(&b2, p, ops), p);
                let lin = PolyFp::from_vec(vec![fp_neg(xr, p), 1]);
                let (u_poly, rem) = norm.div_rem(&lin, p, ops);
                debug_assert!(rem.is_zero());
                let mut u_coeffs = u_poly.coeffs;
                u_coeffs.resize(6, 0);
                debug_assert_eq!(u_coeffs[5], 1);
                Self {
                    k: 5,
                    a_poly,
                    b_poly,
                    u_coeffs,
                }
            }
            _ => panic!("unsupported arity k = {}", k),
        }
    }

    /// O(k) explicit coprimality / curve-rationality check: `B_s != 0` and `gcd(A_s, B_s) == 1`.
    pub fn is_coprime(&self, p: u64, ops: &mut OpCounts) -> bool {
        if self.b_poly.is_zero() {
            return false;
        }
        match self.b_poly.deg() {
            None => false,
            Some(0) => true,
            Some(1) => {
                // B(X) = b1*X + b0; unique root xi = -b0 * b1^{-1}; check A(xi) != 0 without inversion
                // via homogeneous evaluation: b1^d * A(-b0/b1) != 0!
                let b0 = self.b_poly.coeffs[0];
                let b1 = self.b_poly.coeffs[1];
                let neg_b0 = fp_neg(b0, p);
                let d = self.a_poly.coeffs.len() - 1;
                let mut num = 0u64;
                let mut pow_neg_b0 = 1u64;
                let mut b1_pows = vec![1u64; d + 1];
                for i in 1..=d {
                    b1_pows[i] = fp_mul(b1_pows[i - 1], b1, p, ops);
                }
                for (i, &c) in self.a_poly.coeffs.iter().enumerate() {
                    if i > 0 {
                        pow_neg_b0 = fp_mul(pow_neg_b0, neg_b0, p, ops);
                    }
                    let term = fp_mul(c, fp_mul(pow_neg_b0, b1_pows[d - i], p, ops), p, ops);
                    num = fp_add(num, term, p);
                }
                num != 0
            }
            _ => self.a_poly.gcd(&self.b_poly, p, ops).deg() == Some(0),
        }
    }

    /// Recover the exact curve points `Q_1, ..., Q_k` from the F_p roots `roots` of `U_s(X)`
    /// via `y_i = -A_s(x_i) / B_s(x_i)` and verify `R + sum Q_i == O`.
    pub fn recover_and_verify_abel(
        &self,
        curve: &Curve,
        r_pt: Pt,
        roots: &[u64],
        ops: &mut OpCounts,
    ) -> Result<Vec<Pt>, &'static str> {
        if roots.len() != self.k {
            return Err("root count mismatch");
        }
        let p = curve.p;
        let mut pts = Vec::with_capacity(self.k);
        let mut sum = r_pt;
        for &xi in roots {
            let aval = self.a_poly.eval(xi, p, ops);
            let bval = self.b_poly.eval(xi, p, ops);
            if bval == 0 {
                return Err("non-coprime root B(xi) == 0");
            }
            let inv_b = fp_inv(bval, p, ops).ok_or("B(xi) non-invertible")?;
            let yi = fp_neg(fp_mul(aval, inv_b, p, ops), p);
            let q = Pt::affine(xi, yi);
            if !curve.on_curve(q) {
                return Err("recovered point not on curve");
            }
            sum = curve.add(sum, q, ops);
            pts.push(q);
        }
        if !sum.inf {
            return Err("Abel-sum violation: R + sum Q_i != O");
        }
        Ok(pts)
    }
}

/// Precompute target polynomial `(X - c0)^k` over F_p in `k(k+1)/2` muls.
pub fn expand_target_binom(k: usize, c0: u64, p: u64, ops: &mut OpCounts) -> Vec<u64> {
    let neg_c0 = fp_neg(c0, p);
    let mut cur = vec![1u64];
    for step in 1..=k {
        let mut nxt = vec![0u64; step + 1];
        nxt[step] = 1;
        nxt[0] = fp_mul(cur[0], neg_c0, p, ops);
        for j in 1..step {
            nxt[j] = fp_add(cur[j - 1], fp_mul(cur[j], neg_c0, p, ops), p);
        }
        cur = nxt;
    }
    cur
}

/// Circuit 1: `per_root_pkm` — Cantor-Zassenhaus F_p root splitting + per-root `x_i^(2^t) == c0`
/// + coprimality guard `gcd(A_s, B_s) == 1`.
pub fn eval_per_root_pkm(
    sec: &SectionEval,
    t: u32,
    c0: u64,
    p: u64,
    rng: &mut Rng,
    ops: &mut OpCounts,
) -> Option<Vec<u64>> {
    if !sec.is_coprime(p, ops) {
        return None;
    }
    let u_poly = PolyFp::from_vec(sec.u_coeffs.clone());
    let roots = split_all_fp_roots(&u_poly, p, rng, ops)?;
    if roots.len() != sec.k {
        return None;
    }
    for &xi in &roots {
        let mut v = xi;
        for _ in 0..t {
            v = fp_sqr(v, p, ops);
        }
        if v != c0 {
            return None;
        }
    }
    Some(roots)
}

/// Circuit 2: `quotient_mod_u` — Shared quotient-ring remainder `(X^(2^t) - c0) rem U_s(X) == 0`
/// via `t` binary squarings in `F_p[X]/(U_s(X))` + coprimality guard `gcd(A_s, B_s) == 1`.
pub fn eval_quotient_mod_u(
    sec: &SectionEval,
    t: u32,
    c0: u64,
    p: u64,
    ops: &mut OpCounts,
) -> bool {
    if !sec.is_coprime(p, ops) {
        return false;
    }
    eval_quotient_mod_u_raw(&sec.u_coeffs, t, c0, p, ops)
}

pub fn eval_quotient_mod_u_raw(
    u_coeffs: &[u64],
    t: u32,
    c0: u64,
    p: u64,
    ops: &mut OpCounts,
) -> bool {
    let k = u_coeffs.len() - 1;
    let u_poly = PolyFp::from_vec(u_coeffs.to_vec());
    // Start with R_0(X) = X mod U(X)
    let mut rem = if k == 1 {
        PolyFp::from_vec(vec![fp_neg(u_coeffs[0], p)])
    } else {
        PolyFp::from_vec(vec![0, 1])
    };
    for _ in 0..t {
        rem = rem.sqr_sym(p, ops).rem_monic(&u_poly, p, ops);
    }
    let target = PolyFp::from_vec(vec![c0]);
    rem == target
}

/// Circuit 3a: `graeffe_tower` (full Cauchy convolution `(-1)^k U(X) U(-X)`).
/// Returns `(raw_graeffe_accept, guarded_accept)`.
pub fn eval_graeffe_cauchy(
    sec: &SectionEval,
    t: u32,
    c0: u64,
    p: u64,
    ops: &mut OpCounts,
) -> (bool, bool) {
    let k = sec.k;
    let mut cur = sec.u_coeffs.clone();
    let odd_k = (k & 1) == 1;
    for _ in 0..t {
        let mut nxt = vec![0u64; k + 1];
        for (m, nxt_m) in nxt.iter_mut().enumerate().take(k + 1) {
            // coeff of X^(2m) in (-1)^k U(X) U(-X) = (-1)^k sum_{i+j=2m} (-1)^j u_i u_j
            let i_min = (2 * m).saturating_sub(k);
            let i_max = (2 * m).min(k);
            let mut acc = 0u64;
            for i in i_min..=i_max {
                let j = 2 * m - i;
                let prod = fp_mul(cur[i], cur[j], p, ops);
                if (j & 1) == 1 {
                    acc = fp_sub(acc, prod, p);
                } else {
                    acc = fp_add(acc, prod, p);
                }
            }
            if odd_k {
                acc = fp_neg(acc, p);
            }
            *nxt_m = acc;
        }
        cur = nxt;
    }
    let target = expand_target_binom(k, c0, p, ops);
    let raw_ok = cur == target;
    if !raw_ok {
        return (false, false);
    }
    let coprime = sec.is_coprime(p, ops);
    (true, coprime)
}

/// Circuit 3b: `graeffe_sym` — parity-split symmetric Graeffe `(-1)^k (E(Y)^2 - Y O(Y)^2)`
/// costing `(k + 1) + floor(k^2 / 4)` muls/sqrs per step + coprimality guard.
pub fn eval_graeffe_sym(
    sec: &SectionEval,
    t: u32,
    c0: u64,
    p: u64,
    ops: &mut OpCounts,
) -> bool {
    let raw_ok = eval_graeffe_sym_raw(&sec.u_coeffs, t, c0, p, ops);
    if !raw_ok {
        return false;
    }
    sec.is_coprime(p, ops)
}

pub fn eval_graeffe_sym_raw(
    u_coeffs: &[u64],
    t: u32,
    c0: u64,
    p: u64,
    ops: &mut OpCounts,
) -> bool {
    let target = expand_target_binom(u_coeffs.len() - 1, c0, p, ops);
    eval_graeffe_sym_with_target(u_coeffs, t, &target, p, ops)
}

pub fn eval_graeffe_sym_with_target(
    u_coeffs: &[u64],
    t: u32,
    target: &[u64],
    p: u64,
    ops: &mut OpCounts,
) -> bool {
    let k = u_coeffs.len() - 1;
    if k == 2 {
        // Fast exact closed-form parity-split Graeffe for k=2:
        // U(X) = X^2 + u1 X + u0 => E(Y) = Y + u0, O(Y) = u1
        // U^{(1)}(Y) = (Y + u0)^2 - Y * u1^2 = Y^2 + (2*u0 - u1^2)*Y + u0^2 (2 sqrs per step!)
        let mut u0 = u_coeffs[0];
        let mut u1 = u_coeffs[1];
        for _ in 0..t {
            let u0_sq = fp_sqr(u0, p, ops);
            let u1_sq = fp_sqr(u1, p, ops);
            let two_u0 = fp_add(u0, u0, p);
            u1 = fp_sub(two_u0, u1_sq, p);
            u0 = u0_sq;
        }
        return u0 == target[0] && u1 == target[1];
    }
    let odd_k = (k & 1) == 1;
    let mut cur = u_coeffs.to_vec();
    for _ in 0..t {
        let mut e_vec = Vec::with_capacity(k / 2 + 1);
        let mut o_vec = Vec::with_capacity(k.div_ceil(2));
        for (idx, &c) in cur.iter().enumerate() {
            if (idx & 1) == 0 {
                e_vec.push(c);
            } else {
                o_vec.push(c);
            }
        }
        let e2 = PolyFp::from_vec(e_vec).sqr_sym(p, ops);
        let o2 = PolyFp::from_vec(o_vec).sqr_sym(p, ops);
        let mut nxt = vec![0u64; k + 1];
        for (idx, &v) in e2.coeffs.iter().enumerate() {
            if idx <= k {
                nxt[idx] = v;
            }
        }
        for (idx, &v) in o2.coeffs.iter().enumerate() {
            if idx < k {
                nxt[idx + 1] = fp_sub(nxt[idx + 1], v, p);
            }
        }
        if odd_k {
            for v in &mut nxt {
                *v = fp_neg(*v, p);
            }
        }
        cur = nxt;
    }
    cur == target
}

/// Solve an `n x n` dense linear system `M * s = rhs` over F_p (returns `None` if singular).
pub fn solve_linear_fp(mut mat: Vec<Vec<u64>>, mut rhs: Vec<u64>, p: u64, ops: &mut OpCounts) -> Option<Vec<u64>> {
    let n = rhs.len();
    for col in 0..n {
        let pivot_row = (col..n).find(|&r| mat[r][col] != 0)?;
        mat.swap(col, pivot_row);
        rhs.swap(col, pivot_row);
        let inv_piv = fp_inv(mat[col][col], p, ops)?;
        mat[col][col] = 1;
        for item in mat[col].iter_mut().take(n).skip(col + 1) {
            *item = fp_mul(*item, inv_piv, p, ops);
        }
        rhs[col] = fp_mul(rhs[col], inv_piv, p, ops);
        let piv_tail: Vec<u64> = mat[col][(col + 1)..n].to_vec();
        for r in 0..n {
            if r == col || mat[r][col] == 0 {
                continue;
            }
            let factor = mat[r][col];
            mat[r][col] = 0;
            for (offset, &piv_c) in piv_tail.iter().enumerate() {
                let c = col + 1 + offset;
                let sub_v = fp_mul(factor, piv_c, p, ops);
                mat[r][c] = fp_sub(mat[r][c], sub_v, p);
            }
            let sub_rhs = fp_mul(factor, rhs[col], p, ops);
            rhs[r] = fp_sub(rhs[r], sub_rhs, p);
        }
    }
    Some(rhs)
}

/// Plant the unique parameter vector `s = (s_1, ..., s_{k-1})` in `C_k(R)` for a valid
/// `(k+1)`-point curve relation `R + Q_1 + ... + Q_k = O` (supports both distinct and repeated points!).
pub fn plant_section_params(
    curve: &Curve,
    r_pt: Pt,
    q_pts: &[Pt],
    ops: &mut OpCounts,
) -> Option<Vec<u64>> {
    let k = q_pts.len();
    assert!((2..=5).contains(&k));
    let p = curve.p;
    // Group all k+1 points `(R, Q_1, ..., Q_k)` by affine point `(x, y)` to handle multiplicities cleanly!
    let mut all_pts = Vec::with_capacity(k + 1);
    all_pts.push(r_pt);
    for &q in q_pts {
        if q.inf {
            return None;
        }
        // Reject vertical pair P + (-P) == O inside the tuple (would lie in lower L((k-1)O) * (X - x_0))
        if all_pts.iter().any(|&prev: &Pt| prev.x == q.x && prev.y != q.y) {
            return None;
        }
        all_pts.push(q);
    }
    let mut groups: Vec<(Pt, usize)> = Vec::new();
    for pt in all_pts {
        if let Some(g) = groups.iter_mut().find(|g| g.0 == pt) {
            g.1 += 1;
        } else {
            groups.push((pt, 1));
        }
    }
    // Recall f_s(X, Y) = base(X, Y) + sum_{j=0}^{k-2} s_{j+1} * basis_j(X, Y) vanishes at R automatically;
    // collect the remaining k - 1 linear equations from the remaining contact conditions!
    let xr = r_pt.x;
    let yr = r_pt.y;
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(k - 1);
    let mut rhs_vec: Vec<u64> = Vec::with_capacity(k - 1);

    for &(pt, mult) in &groups {
        if pt.y == 0 && mult > 1 {
            return None;
        }
        // Hensel-Taylor series Y(x0 + T) = sum_{d=0}^{mult-1} y_ser[d] * T^d mod T^mult
        let x0 = pt.x;
        let y0 = pt.y;
        let mut w_ser = vec![0u64; mult];
        w_ser[0] = curve.eval_w(x0, ops);
        if mult >= 2 {
            let three_x0_2 = fp_mul(3 % p, fp_sqr(x0, p, ops), p, ops);
            w_ser[1] = fp_add(three_x0_2, curve.a, p);
        }
        if mult >= 3 {
            w_ser[2] = fp_mul(3 % p, x0, p, ops);
        }
        if mult >= 4 {
            w_ser[3] = 1;
        }
        let mut y_ser = vec![0u64; mult];
        y_ser[0] = y0;
        if mult >= 2 {
            let inv_2y0 = fp_inv(fp_add(y0, y0, p), p, ops)?;
            for m_ord in 1..mult {
                let mut conv = 0u64;
                for j in 1..m_ord {
                    conv = fp_add(conv, fp_mul(y_ser[j], y_ser[m_ord - j], p, ops), p);
                }
                y_ser[m_ord] = fp_mul(fp_sub(w_ser[m_ord], conv, p), inv_2y0, p, ops);
            }
        }
        let start_ord = if pt == r_pt { 1 } else { 0 };
        for ord in start_ord..mult {
            if rows.len() == k - 1 {
                break;
            }
            // Taylor coeff of T^ord at X = x0 + T for (X^d - xR^d) and Y*(X^e)
            let dx = fp_sub(x0, xr, p);
            let t_x_minus_xr = |o: usize| -> u64 {
                match o {
                    0 => dx,
                    1 => 1,
                    _ => 0,
                }
            };
            let t_x2_minus_xr2 = |o: usize, ops_l: &mut OpCounts| -> u64 {
                match o {
                    0 => fp_sub(fp_sqr(x0, p, ops_l), fp_sqr(xr, p, ops_l), p),
                    1 => fp_add(x0, x0, p),
                    2 => 1,
                    _ => 0,
                }
            };
            let t_x3_minus_xr3 = |o: usize, ops_l: &mut OpCounts| -> u64 {
                match o {
                    0 => fp_sub(
                        fp_mul(fp_sqr(x0, p, ops_l), x0, p, ops_l),
                        fp_mul(fp_sqr(xr, p, ops_l), xr, p, ops_l),
                        p,
                    ),
                    1 => fp_mul(3 % p, fp_sqr(x0, p, ops_l), p, ops_l),
                    2 => fp_mul(3 % p, x0, p, ops_l),
                    3 => 1,
                    _ => 0,
                }
            };
            let y_ord = y_ser[ord];
            let xy_ord = fp_add(
                fp_mul(x0, y_ser[ord], p, ops),
                if ord >= 1 { y_ser[ord - 1] } else { 0 },
                p,
            );
            let const_y = |v: u64| -> u64 { if ord == 0 { v } else { 0 } };

            match k {
                2 => {
                    // f = (Y - yR) + s1*(X - xR)
                    let base_c = fp_sub(y_ord, const_y(yr), p);
                    let c_s1 = t_x_minus_xr(ord);
                    rows.push(vec![c_s1]);
                    rhs_vec.push(fp_neg(base_c, p));
                }
                3 => {
                    // f = (X^2 - xR^2) + s1*(X - xR) + s2*(Y - yR)
                    let base_c = t_x2_minus_xr2(ord, ops);
                    let c_s1 = t_x_minus_xr(ord);
                    let c_s2 = fp_sub(y_ord, const_y(yr), p);
                    rows.push(vec![c_s1, c_s2]);
                    rhs_vec.push(fp_neg(base_c, p));
                }
                4 => {
                    // f = (X*Y - xR*yR) + s1*(X - xR) + s2*(X^2 - xR^2) + s3*(Y - yR)
                    let xryr = fp_mul(xr, yr, p, ops);
                    let base_c = fp_sub(xy_ord, const_y(xryr), p);
                    let c_s1 = t_x_minus_xr(ord);
                    let c_s2 = t_x2_minus_xr2(ord, ops);
                    let c_s3 = fp_sub(y_ord, const_y(yr), p);
                    rows.push(vec![c_s1, c_s2, c_s3]);
                    rhs_vec.push(fp_neg(base_c, p));
                }
                5 => {
                    // f = (X^3 - xR^3) + s1*(X - xR) + s2*(X^2 - xR^2) + s3*(Y - yR) + s4*(X*Y - xR*yR)
                    let xryr = fp_mul(xr, yr, p, ops);
                    let base_c = t_x3_minus_xr3(ord, ops);
                    let c_s1 = t_x_minus_xr(ord);
                    let c_s2 = t_x2_minus_xr2(ord, ops);
                    let c_s3 = fp_sub(y_ord, const_y(yr), p);
                    let c_s4 = fp_sub(xy_ord, const_y(xryr), p);
                    rows.push(vec![c_s1, c_s2, c_s3, c_s4]);
                    rhs_vec.push(fp_neg(base_c, p));
                }
                _ => unreachable!(),
            }
        }
    }
    if rows.len() != k - 1 {
        return None;
    }
    solve_linear_fp(rows, rhs_vec, p, ops)
}

/// Construct a parasitic non-coprime spoof section in `C_k(R)` (`k in {3, 4, 5}`) where
/// `(X - xi) | gcd(A_s, B_s)` for a twist element `xi in B \ x(B_E)` so unguarded Graeffe
/// accepts `U_s^{(t)}(X) == (X - c0)^k` while `gcd(A_s, B_s) != 1` exposes the twist spoof!
pub fn plant_noncoprime_twist_spoof(
    curve: &Curve,
    k: usize,
    twist_xi: u64,
    fb_pts: &[Pt],
    ops: &mut OpCounts,
) -> Option<(Pt, Vec<u64>)> {
    let p = curve.p;
    match k {
        3 => {
            // In k=3, B_s(X) = s2. Setting s2 = 0 gives A_s(X) = (X - xR)(X + xR + s1),
            // so U_s(X) = (X - xR)(X + xR + s1)^2! If R = P_0 in B_E (so xR in B) and s1 = -(xR + twist_xi),
            // then U_s(X) = (X - xR)(X - twist_xi)^2 has all 3 roots in B, yet twist_xi is on the twist!
            let r_pt = *fb_pts.first()?;
            let s1 = fp_neg(fp_add(r_pt.x, twist_xi, p), p);
            Some((r_pt, vec![s1, 0]))
        }
        4 => {
            // Multiply a valid k=2 (L(3O)) relation `R + Q1 + Q2 = O` (section `(Y - yR) + m*(X - xR)`)
            // by `(X - twist_xi)` -> `(X - twist_xi)*Y + (X - twist_xi)*(-yR + m*(X - xR))` in C_4(R)!
            if fb_pts.len() < 3 {
                return None;
            }
            let q1 = fb_pts[0];
            let q2 = fb_pts[1];
            let r_pt = curve.neg(curve.add(q1, q2, ops));
            if r_pt.inf || r_pt.x == q1.x || r_pt.x == q2.x {
                return None;
            }
            let s_k2 = plant_section_params(curve, r_pt, &[q1, q2], ops)?;
            let m = s_k2[0];
            // Expand (X - xi)*(-yR + m*(X - xR)) = m*(X^2 - xR^2) + (m*(xR - xi) - yR)*(X - xR) - (xR - xi)*yR
            // Matches A4 = s2*(X^2 - xR^2) + s1*(X - xR) - (xR + s3)*yR, B4 = X + s3 with s3 = -xi, s2 = m!
            let s3 = fp_neg(twist_xi, p);
            let s2 = m;
            let s1 = fp_neg(
                fp_add(
                    fp_mul(m, fp_add(r_pt.x, twist_xi, p), p, ops),
                    r_pt.y,
                    p,
                ),
                p,
            );
            Some((r_pt, vec![s1, s2, s3]))
        }
        5 => {
            // Multiply a valid k=3 (L(4O)) relation `R + Q1 + Q2 + Q3 = O` (`(X^2 - xR^2) + t1*(X - xR) + t2*(Y - yR)`)
            // by `(X - twist_xi)` -> lands in C_5(R)!
            if fb_pts.len() < 4 {
                return None;
            }
            let q1 = fb_pts[0];
            let q2 = fb_pts[1];
            let q3 = fb_pts[2];
            let sum12 = curve.add(q1, q2, ops);
            let r_pt = curve.neg(curve.add(sum12, q3, ops));
            if r_pt.inf {
                return None;
            }
            let s_k3 = plant_section_params(curve, r_pt, &[q1, q2, q3], ops)?;
            let (t1, t2) = (s_k3[0], s_k3[1]);
            // (X - xi)*((X^2 - xR^2) + t1*(X - xR) - t2*yR + t2*Y)
            // B5 = t2*X - t2*xi => s4 = t2, s3 = -t2*xi
            // A5(X) = X^3 + (t1 - xi)*X^2 + (-xR^2 - t1*xR - t2*yR - t1*xi)*X + xi*(xR^2 + t1*xR + t2*yR)
            // Compare with A5 = X^3 + s2*X^2 + s1*X + (-xR^3 - s2*xR^2 - s1*xR - (s4*xR + s3)*yR):
            // => s2 = t1 - xi, s1 = -xR^2 - t1*xR - t2*yR - t1*xi!
            let xr2 = fp_sqr(r_pt.x, p, ops);
            let s4 = t2;
            let s3 = fp_neg(fp_mul(t2, twist_xi, p, ops), p);
            let s2 = fp_sub(t1, twist_xi, p);
            let sum_pos = fp_add(
                fp_add(xr2, fp_mul(t1, r_pt.x, p, ops), p),
                fp_add(fp_mul(t2, r_pt.y, p, ops), fp_mul(t1, twist_xi, p, ops), p),
                p,
            );
            let s1 = fp_neg(sum_pos, p);
            Some((r_pt, vec![s1, s2, s3, s4]))
        }
        _ => None,
    }
}
