#![forbid(unsafe_code)]

//! PADIC-CANONICAL-CM-LIFT-20261222 — Zero-dependency Rust research harness.
//!
//! Tests two structured non-random characteristic-0 / p-adic lift mechanisms on
//! ordinary prime-order elliptic curves E(F_p):
//! 1. p-adic Serre-Tate canonical lift E^can / (Z / p^3 Z) via multivariate Newton
//!    iteration on the classical modular polynomial Phi_5(J_i, J_{i+1}) == 0 (mod p^3)
//!    around the split horizontal crater cycle, coupled with exact complete homogeneous
//!    projective arithmetic (Renes-Costello-Batina 2016), formal-group logarithm
//!    psi : E^can(Z / p^3 Z) -> Z / p^2 Z, planted coherent & anomalous Smart/Satoh
//!    positive controls, and four blind coordinate-only canonical lift rules.
//! 2. Small-|D| Hilbert-class-1 CM canonical Q-lifts E_D / Q for |D| in {7, 8, 11, 19, 43}
//!    with O(1) curve height independent of p, measuring exact E_D(Q) Mordell-Weil
//!    naive point-height growth, Q-box smoothness decay, and cold blind DLP ops30 & wall
//!    time against O(1)-memory W=16 Montgomery-batched cyclefree_pollard_rho at 16-22 bits.

use std::time::Instant;

// ============================================================================
// Deterministic SplitMix64 PRNG
// ============================================================================

#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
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

    pub fn range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

// ============================================================================
// Exact modular & number-theoretic helpers (i128 / u64, zero overflow)
// ============================================================================

pub fn mod_norm(x: i128, m: i128) -> i128 {
    let r = x % m;
    if r < 0 { r + m } else { r }
}

pub fn mod_mul(a: i128, b: i128, m: i128) -> i128 {
    mod_norm(mod_norm(a, m) * mod_norm(b, m), m)
}

pub fn mod_pow(mut base: i128, mut exp: u64, m: i128) -> i128 {
    if m == 1 {
        return 0;
    }
    base = mod_norm(base, m);
    let mut acc = 1i128;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (acc * base) % m;
        }
        base = (base * base) % m;
        exp >>= 1;
    }
    acc
}

pub fn ext_gcd(a: i128, b: i128) -> (i128, i128, i128) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i128, 0i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_s, s) = (s, old_s - q * s);
        (old_t, t) = (t, old_t - q * t);
    }
    if old_r < 0 {
        (-old_r, -old_s, -old_t)
    } else {
        (old_r, old_s, old_t)
    }
}

pub fn mod_inv_opt(a: i128, m: i128) -> Option<i128> {
    let (g, s, _) = ext_gcd(mod_norm(a, m), m);
    if g == 1 {
        Some(mod_norm(s, m))
    } else {
        None
    }
}

pub fn mod_inv(a: i128, m: i128) -> i128 {
    mod_inv_opt(a, m).expect("element must be invertible modulo m")
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    if n.is_multiple_of(3) {
        return n == 3;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            return x;
        }
        x = nx;
    }
}

/// Reduce an arbitrary-length signed decimal integer string modulo `m`.
pub fn parse_decimal_mod(dec: &str, m: i128) -> i128 {
    let bytes = dec.trim().as_bytes();
    assert!(!bytes.is_empty());
    let (neg, start) = if bytes[0] == b'-' {
        (true, 1)
    } else if bytes[0] == b'+' {
        (false, 1)
    } else {
        (false, 0)
    };
    let mut acc = 0i128;
    for &ch in &bytes[start..] {
        if ch == b'_' {
            continue;
        }
        assert!(ch.is_ascii_digit());
        acc = (acc * 10 + i128::from(ch - b'0')) % m;
    }
    if neg {
        mod_norm(-acc, m)
    } else {
        acc
    }
}

// ============================================================================
// Classical Modular Polynomials Phi_2, Phi_3, Phi_5
// ============================================================================

pub const PHI2_SYMM_TERMS: &[(usize, usize, &str)] = &[
    (0, 3, "1"),
    (2, 2, "-1"),
    (1, 2, "1488"),
    (0, 2, "-162000"),
    (1, 1, "40773375"),
    (0, 1, "8748000000"),
    (0, 0, "-157464000000000"),
];

pub const PHI3_SYMM_TERMS: &[(usize, usize, &str)] = &[
    (0, 4, "1"),
    (3, 3, "-1"),
    (2, 3, "2232"),
    (1, 3, "-1069956"),
    (0, 3, "36864000"),
    (2, 2, "2587918086"),
    (1, 2, "8900222976000"),
    (0, 2, "452984832000000"),
    (1, 1, "-770845966336000000"),
    (0, 1, "1855425871872000000000"),
];

pub const PHI5_SYMM_TERMS: &[(usize, usize, &str)] = &[
    (0, 6, "1"),
    (5, 5, "-1"),
    (4, 5, "3720"),
    (4, 4, "1665999364600"),
    (3, 5, "-4550940"),
    (3, 4, "107878928185336800"),
    (3, 3, "-441206965512914835246100"),
    (2, 5, "2028551200"),
    (2, 4, "383083609779811215375"),
    (2, 3, "26898488858380731577417728000"),
    (2, 2, "5110941777552418083110765199360000"),
    (1, 5, "-246683410950"),
    (1, 4, "128541798906828816384000"),
    (1, 3, "-192457934618928299655108231168000"),
    (1, 2, "36554736583949629295706472332656640000"),
    (1, 1, "-264073457076620596259715790247978782949376"),
    (0, 5, "1963211489280"),
    (0, 4, "1284733132841424456253440"),
    (0, 3, "280244777828439527804321565297868800"),
    (0, 2, "6692500042627997708487149415015068467200"),
    (0, 1, "53274330803424425450420160273356509151232000"),
    (0, 0, "141359947154721358697753474691071362751004672000"),
];

pub const PHI7_SYMM_TERMS: &[(usize, usize, &str)] = &[
    (0, 8, "1"),
    (7, 7, "-1"),
    (6, 7, "5208"),
    (6, 6, "312598931380281"),
    (5, 7, "-10246068"),
    (5, 6, "177089350028475373552"),
    (5, 5, "-18300817137706889881369818348"),
    (4, 7, "9437674400"),
    (4, 6, "4460942463213898353207432"),
    (4, 5, "14066810691825882583305340438456800"),
    (4, 4, "88037255060655710247136461896264828390470"),
    (3, 7, "-4079701128594"),
    (3, 6, "16125487429368412743622133040"),
    (3, 5, "-901645312135695263877115693740562092344"),
    (3, 4, "17972351380696034759035751584170427941396480000"),
    (3, 3, "-5397554444336630396660447092290576395211374592000000"),
    (2, 7, "720168419610864"),
    (2, 6, "10685207605419433304631062899228"),
    (2, 5, "11269804827778129625111322263056523132928000"),
    (2, 4, "308718989330868920558541707287296140145328128000000"),
    (2, 3, "72269669689202948469186346100000679630099972096000000000"),
    (2, 2, "-46666007311089950798495647194817495401448341504000000000000"),
    (1, 7, "-34993297342013192"),
    (1, 6, "1038063543615451121419229773824000"),
    (1, 5, "-40689839325168186578698294668599003971584000000"),
    (1, 4, "553293497305121712634517214392820316998991872000000000"),
    (1, 3, "-129686683986501811181602978946723823397619367936000000000000"),
    (1, 2, "-838538082798149465723818021032241603179964268544000000000000000"),
    (1, 1, "1221349308261453750252370983314569119494710493184000000000000000000"),
    (0, 7, "104545516658688000"),
    (0, 6, "3643255017844740441130401792000000"),
    (0, 5, "42320664241971721884753245384947305283584000000000"),
    (0, 4, "41375720005635744770247248526572116368162816000000000000"),
    (0, 3, "13483958224762213714698012883865296529472356352000000000000000"),
    (0, 2, "1464765079488386840337633731737402825128271675392000000000000000000"),
];

#[derive(Clone, Debug)]
pub struct DenseModPoly {
    pub deg: usize,
    pub coeffs: Vec<Vec<i128>>,
    pub modulus: i128,
}

impl DenseModPoly {
    pub fn from_symm(deg: usize, terms: &[(usize, usize, &str)], modulus: i128) -> Self {
        let mut coeffs = vec![vec![0i128; deg + 1]; deg + 1];
        for &(a, b, dec) in terms {
            let v = parse_decimal_mod(dec, modulus);
            coeffs[a][b] = mod_norm(coeffs[a][b] + v, modulus);
            if a != b {
                coeffs[b][a] = mod_norm(coeffs[b][a] + v, modulus);
            }
        }
        Self { deg, coeffs, modulus }
    }

    /// Evaluate (Phi(x, y), dPhi/dX(x, y), dPhi/dY(x, y)) mod `self.modulus`.
    pub fn eval_with_partials(&self, x: i128, y: i128) -> (i128, i128, i128) {
        let m = self.modulus;
        let x = mod_norm(x, m);
        let y = mod_norm(y, m);
        let mut xp = vec![1i128; self.deg + 1];
        let mut yp = vec![1i128; self.deg + 1];
        for i in 1..=self.deg {
            xp[i] = (xp[i - 1] * x) % m;
            yp[i] = (yp[i - 1] * y) % m;
        }
        let mut val = 0i128;
        let mut dx = 0i128;
        let mut dy = 0i128;
        for a in 0..=self.deg {
            for b in 0..=self.deg {
                let c = self.coeffs[a][b];
                if c == 0 {
                    continue;
                }
                let cx = (c * xp[a]) % m;
                val = (val + cx * yp[b]) % m;
                if a > 0 {
                    let cdx = ((c * (a as i128)) % m * xp[a - 1]) % m;
                    dx = (dx + cdx * yp[b]) % m;
                }
                if b > 0 {
                    let cdy = (cx * (b as i128)) % m;
                    dy = (dy + cdy * yp[b - 1]) % m;
                }
            }
        }
        (val, dx, dy)
    }

    /// Specialize X = x0 into univariate polynomial P(Y) of degree `self.deg`.
    pub fn specialize_x(&self, x0: i128) -> Vec<i128> {
        let m = self.modulus;
        let x0 = mod_norm(x0, m);
        let mut xp = vec![1i128; self.deg + 1];
        for i in 1..=self.deg {
            xp[i] = (xp[i - 1] * x0) % m;
        }
        let mut uni = vec![0i128; self.deg + 1];
        for (row, &x_pow) in self.coeffs.iter().zip(xp.iter()) {
            for (u, &c) in uni.iter_mut().zip(row.iter()) {
                if c != 0 {
                    *u = (*u + c * x_pow) % m;
                }
            }
        }
        uni
    }

    /// Find all roots y in [0, p) of Phi(x0, y) == 0 (mod p).
    pub fn roots_for_x_mod_p(&self, x0: i128) -> Vec<i128> {
        let p = self.modulus;
        let uni = self.specialize_x(x0);
        let mut roots = Vec::new();
        for y in 0..p {
            let mut acc = 0i128;
            for &c in uni.iter().rev() {
                acc = (acc * y + c) % p;
            }
            if acc == 0 {
                roots.push(y);
            }
        }
        roots
    }
}

/// Compute the unique canonical j-invariant lift `j^can in Z / p^3 Z` via multivariate
/// Newton iteration on the split horizontal `ell`-isogeny crater cycle `Phi_ell(J_i, J_{i+1}) == 0 (mod p^3)`.
pub fn canonical_j_lift_with_poly(
    j0: i128,
    p: i128,
    deg: usize,
    terms: &[(usize, usize, &str)],
) -> Option<(i128, usize)> {
    let phi_p = DenseModPoly::from_symm(deg, terms, p);
    let j0 = mod_norm(j0, p);
    let nbs0 = phi_p.roots_for_x_mod_p(j0);
    let cycle: Vec<i128> = if nbs0.len() == 1 && nbs0[0] == j0 {
        vec![j0]
    } else if nbs0.len() == 2 && nbs0[0] != nbs0[1] && nbs0[0] != j0 && nbs0[1] != j0 {
        let mut cyc = vec![j0, nbs0[0]];
        loop {
            let prev = cyc[cyc.len() - 2];
            let curr = cyc[cyc.len() - 1];
            if curr == j0 {
                cyc.pop();
                break;
            }
            let nbs = phi_p.roots_for_x_mod_p(curr);
            if nbs.len() != 2 || nbs[0] == nbs[1] {
                return None;
            }
            let nxt = if nbs[0] == prev {
                nbs[1]
            } else if nbs[1] == prev {
                nbs[0]
            } else {
                return None;
            };
            if cyc.len() > (p as usize) + 2 {
                return None;
            }
            cyc.push(nxt);
        }
        cyc
    } else {
        return None;
    };

    let r = cycle.len();
    let mut a_jac = Vec::with_capacity(r);
    let mut b_jac = Vec::with_capacity(r);
    let mut prod_ratio = 1i128;
    for i in 0..r {
        let (_, dx, dy) = phi_p.eval_with_partials(cycle[i], cycle[(i + 1) % r]);
        if dx == 0 || dy == 0 {
            return None;
        }
        a_jac.push(dx);
        b_jac.push(dy);
        let neg_a = mod_norm(-dx, p);
        prod_ratio = mod_mul(prod_ratio, mod_mul(neg_a, mod_inv(dy, p), p), p);
    }
    if prod_ratio == 1 {
        return None;
    }

    let p2 = p * p;
    let p3 = p2 * p;
    let phi_p3 = DenseModPoly::from_symm(deg, terms, p3);
    let mut j_vec = cycle;

    for &(step_mod, k_pow) in &[(p2, p), (p3, p2)] {
        let mut rhs = Vec::with_capacity(r);
        for i in 0..r {
            let (val_p3, _, _) = phi_p3.eval_with_partials(j_vec[i], j_vec[(i + 1) % r]);
            let val = mod_norm(val_p3, step_mod);
            if val % k_pow != 0 {
                return None;
            }
            rhs.push((val / k_pow) % p);
        }
        let mut alpha = 1i128;
        let mut beta = 0i128;
        let mut alphas = Vec::with_capacity(r);
        let mut betas = Vec::with_capacity(r);
        alphas.push(1);
        betas.push(0);
        for i in 0..r {
            let inv_b = mod_inv(b_jac[i], p);
            let n_alpha = mod_mul(mod_norm(-a_jac[i], p), mod_mul(alpha, inv_b, p), p);
            let num_beta = mod_norm(-a_jac[i] * beta - rhs[i], p);
            let n_beta = mod_mul(num_beta, inv_b, p);
            alpha = n_alpha;
            beta = n_beta;
            if i + 1 < r {
                alphas.push(alpha);
                betas.push(beta);
            }
        }
        let denom = mod_norm(1 - alpha, p);
        let d0 = mod_mul(beta, mod_inv_opt(denom, p)?, p);
        for i in 0..r {
            let di = mod_norm(alphas[i] * d0 + betas[i], p);
            j_vec[i] = mod_norm(j_vec[i] + k_pow * di, step_mod);
        }
    }

    for i in 0..r {
        let (val, _, _) = phi_p3.eval_with_partials(j_vec[i], j_vec[(i + 1) % r]);
        if val != 0 {
            return None;
        }
    }
    Some((j_vec[0], r))
}

pub fn canonical_j_lift_phi5(j0: i128, p: i128) -> Option<(i128, usize)> {
    canonical_j_lift_with_poly(j0, p, 6, PHI5_SYMM_TERMS)
}

pub fn canonical_j_lift_phi7(j0: i128, p: i128) -> Option<(i128, usize)> {
    canonical_j_lift_with_poly(j0, p, 8, PHI7_SYMM_TERMS)
}

/// Compute j-invariant of short Weierstrass curve y^2 = x^3 + A x + B modulo `m`.
pub fn weierstrass_j_mod(a: i128, b: i128, m: i128) -> Option<i128> {
    let a = mod_norm(a, m);
    let b = mod_norm(b, m);
    let a3_4 = mod_mul(4, mod_mul(a, mod_mul(a, a, m), m), m);
    let b2_27 = mod_mul(27, mod_mul(b, b, m), m);
    let denom = mod_norm(a3_4 + b2_27, m);
    let inv_den = mod_inv_opt(denom, m)?;
    Some(mod_mul(mod_mul(1728, a3_4, m), inv_den, m))
}

/// Lift short Weierstrass model `(a0, b0) mod p` (`a0, b0 != 0 mod p`) to `(A^can, B^can) mod p^3`
/// matching `j(A^can, B^can) == j_can (mod p^3)` by fixing `A^can = a0` and Newton-lifting `B^can`.
pub fn lift_weierstrass_to_j_can(a0: i128, b0: i128, j_can: i128, p: i128) -> Option<(i128, i128)> {
    let p2 = p * p;
    let p3 = p2 * p;
    let a = mod_norm(a0, p);
    let mut b = mod_norm(b0, p);
    let a3_4 = mod_mul(4, mod_mul(a, mod_mul(a, a, p3), p3), p3);
    // Equation: F(B) = j_can * (4 A^3 + 27 B^2) - 1728 * 4 A^3 == 0 (mod p^3)
    // F'(B) = 54 * j_can * B (invertible mod p since p >= 7, j_can != 0 mod p, b0 != 0 mod p)
    for &(step_mod, k_pow) in &[(p2, p), (p3, p2)] {
        let j_m = mod_norm(j_can, step_mod);
        let a3_m = mod_norm(a3_4, step_mod);
        let b2_27 = mod_mul(27, mod_mul(b, b, step_mod), step_mod);
        let f_val = mod_norm(
            mod_mul(j_m, mod_norm(a3_m + b2_27, step_mod), step_mod)
                - mod_mul(1728, a3_m, step_mod),
            step_mod,
        );
        if f_val % k_pow != 0 {
            return None;
        }
        let err = (f_val / k_pow) % p;
        let df = mod_mul(54, mod_mul(j_can % p, b % p, p), p);
        let inv_df = mod_inv_opt(df, p)?;
        let delta = mod_mul(mod_norm(-err, p), inv_df, p);
        b = mod_norm(b + k_pow * delta, step_mod);
    }
    assert_eq!(weierstrass_j_mod(a, b, p3), Some(mod_norm(j_can, p3)));
    Some((a, b))
}

// ============================================================================
// Complete Homogeneous Projective Law over Z / M Z (Renes-Costello-Batina 2016)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjPoint {
    pub x: i128,
    pub y: i128,
    pub z: i128,
}

impl ProjPoint {
    pub fn infinity() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }
}

/// Exception-free complete addition on Y^2 Z = X^3 + A X Z^2 + B Z^3 over Z / m Z.
pub fn rcb_add_mod(p1: ProjPoint, p2: ProjPoint, a: i128, b: i128, m: i128) -> ProjPoint {
    let (x1, y1, z1) = (p1.x, p1.y, p1.z);
    let (x2, y2, z2) = (p2.x, p2.y, p2.z);
    let b3 = mod_norm(3 * b, m);

    let x1x2 = mod_mul(x1, x2, m);
    let y1y2 = mod_mul(y1, y2, m);
    let z1z2 = mod_mul(z1, z2, m);
    let xy_sym = mod_norm(mod_mul(x1, y2, m) + mod_mul(x2, y1, m), m);
    let xz_sym = mod_norm(mod_mul(x1, z2, m) + mod_mul(x2, z1, m), m);
    let yz_sym = mod_norm(mod_mul(y1, z2, m) + mod_mul(y2, z1, m), m);

    let a_xz = mod_mul(a, xz_sym, m);
    let b3_zz = mod_mul(b3, z1z2, m);
    let u_minus = mod_norm(y1y2 - a_xz - b3_zz, m);
    let u_plus = mod_norm(y1y2 + a_xz + b3_zz, m);
    let a2_zz = mod_mul(mod_mul(a, a, m), z1z2, m);
    let v_term = mod_norm(mod_mul(a, x1x2, m) + mod_mul(b3, xz_sym, m) - a2_zz, m);
    let w_term = mod_norm(mod_mul(3, x1x2, m) + mod_mul(a, z1z2, m), m);

    let x3 = mod_norm(mod_mul(xy_sym, u_minus, m) - mod_mul(yz_sym, v_term, m), m);
    let y3 = mod_norm(mod_mul(w_term, v_term, m) + mod_mul(u_plus, u_minus, m), m);
    let z3 = mod_norm(mod_mul(yz_sym, u_plus, m) + mod_mul(xy_sym, w_term, m), m);
    ProjPoint { x: x3, y: y3, z: z3 }
}

pub fn rcb_mul_mod(mut k: u64, mut base: ProjPoint, a: i128, b: i128, m: i128) -> ProjPoint {
    let mut acc = ProjPoint::infinity();
    while k > 0 {
        if (k & 1) == 1 {
            acc = rcb_add_mod(acc, base, a, b, m);
        }
        base = rcb_add_mod(base, base, a, b, m);
        k >>= 1;
    }
    acc
}

/// Hensel-lift Y == y0 (mod p) (`y0 != 0 mod p`) to solve Y^2 == X^3 + A X + B (mod p^3).
pub fn hensel_lift_y_mod_p3(x: i128, y0: i128, a: i128, b: i128, p: i128) -> ProjPoint {
    let p3 = p * p * p;
    let x = mod_norm(x, p3);
    let rhs = mod_norm(mod_mul(x, mod_mul(x, x, p3), p3) + mod_mul(a, x, p3) + b, p3);
    let inv2 = (p3 + 1) / 2;
    let mut y = mod_norm(y0, p);
    for _ in 0..3 {
        let inv_y = mod_inv(y, p3);
        y = mod_mul(y + mod_mul(rhs, inv_y, p3), inv2, p3);
    }
    debug_assert_eq!(mod_mul(y, y, p3), rhs);
    ProjPoint { x, y, z: 1 }
}

/// Exact p-adic formal-group elliptic logarithm `psi(P_tilde) = (1/p) * log_F([n] P_tilde) in Z / p^2 Z`
/// where `log_F(X : Y : Z) = -X / Y (mod p^3)` is exact on `E_1(p Z / p^3 Z)` for `p >= 7`.
pub fn padic_psi_log(pt: ProjPoint, n: u64, a_can: i128, b_can: i128, p: i128) -> i128 {
    let p2 = p * p;
    let p3 = p2 * p;
    let n_pt = rcb_mul_mod(n, pt, a_can, b_can, p3);
    debug_assert_eq!(n_pt.x % p, 0);
    debug_assert_eq!(n_pt.z % p, 0);
    debug_assert_ne!(n_pt.y % p, 0);
    let inv_y = mod_inv(n_pt.y, p3);
    let z_unif = mod_mul(mod_norm(-n_pt.x, p3), inv_y, p3);
    debug_assert_eq!(z_unif % p, 0);
    (z_unif / p) % p2
}

// ============================================================================
// Four Blind Coordinate-Only Canonical Lift Rules into E^can(Z / p^3 Z)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BlindLiftRule {
    YHensel,
    XTeichmuller,
    Phi2Isogeny,
    MinPadicVal,
}

impl BlindLiftRule {
    pub const ALL: [BlindLiftRule; 4] = [
        BlindLiftRule::YHensel,
        BlindLiftRule::XTeichmuller,
        BlindLiftRule::Phi2Isogeny,
        BlindLiftRule::MinPadicVal,
    ];

    pub fn slug(self) -> &'static str {
        match self {
            BlindLiftRule::YHensel => "y_hensel",
            BlindLiftRule::XTeichmuller => "x_teichmuller",
            BlindLiftRule::Phi2Isogeny => "phi2_isogeny",
            BlindLiftRule::MinPadicVal => "min_padic_val",
        }
    }
}

/// Apply one of the 4 blind coordinate-only canonical lift rules to `(x0, y0) in E(F_p) \ {O}`.
pub fn apply_blind_lift(
    rule: BlindLiftRule,
    x0: i128,
    y0: i128,
    a_can: i128,
    b_can: i128,
    p: i128,
) -> ProjPoint {
    let p2 = p * p;
    let p3 = p2 * p;
    let x0 = mod_norm(x0, p);
    let y0 = mod_norm(y0, p);
    match rule {
        BlindLiftRule::YHensel => hensel_lift_y_mod_p3(x0, y0, a_can, b_can, p),
        BlindLiftRule::XTeichmuller => {
            let x_teich = if x0 == 0 {
                0
            } else {
                mod_pow(x0, (p * p) as u64, p3)
            };
            hensel_lift_y_mod_p3(x_teich, y0, a_can, b_can, p)
        }
        BlindLiftRule::Phi2Isogeny => {
            // Duplication / 2-isogeny section compatibility:
            // Adjust X = x0 + p * d1 (mod p^2) so x([2] P_tilde) == Teichmuller(x([2] P)) (mod p^2).
            let pt0 = hensel_lift_y_mod_p3(x0, y0, a_can, b_can, p);
            let dbl0 = rcb_add_mod(pt0, pt0, a_can, b_can, p2);
            if dbl0.z % p == 0 {
                return apply_blind_lift(BlindLiftRule::XTeichmuller, x0, y0, a_can, b_can, p);
            }
            let x_dbl_fp = mod_mul(dbl0.x % p, mod_inv(dbl0.z % p, p), p);
            let target_p2 = if x_dbl_fp == 0 {
                0
            } else {
                mod_pow(x_dbl_fp, p as u64, p2)
            };
            let cur_x_dbl_p2 = mod_mul(dbl0.x, mod_inv(dbl0.z, p2), p2);
            // Finite-difference exact derivative in Z / p^2 Z with respect to X -> X + p:
            let pt1 = hensel_lift_y_mod_p3(x0 + p, y0, a_can, b_can, p);
            let dbl1 = rcb_add_mod(pt1, pt1, a_can, b_can, p2);
            let nxt_x_dbl_p2 = mod_mul(dbl1.x, mod_inv(dbl1.z, p2), p2);
            let slope = ((mod_norm(nxt_x_dbl_p2 - cur_x_dbl_p2, p2)) / p) % p;
            if let Some(inv_slope) = mod_inv_opt(slope, p) {
                let residual = (mod_norm(target_p2 - cur_x_dbl_p2, p2) / p) % p;
                let d1 = mod_mul(residual, inv_slope, p);
                hensel_lift_y_mod_p3(x0 + p * d1, y0, a_can, b_can, p)
            } else {
                apply_blind_lift(BlindLiftRule::XTeichmuller, x0, y0, a_can, b_can, p)
            }
        }
        BlindLiftRule::MinPadicVal => {
            // Maximize v_p(Y(x0 + k*p) - y0), i.e. zero out the p^1-digit of Y mod p^2
            // (or minimize centered |Y_1| when 3 x0^2 + a0 == 0 mod p).
            let deriv = mod_norm(3 * x0 * x0 + (a_can % p), p);
            let pt0 = hensel_lift_y_mod_p3(x0, y0, a_can, b_can, p);
            let y1_0 = ((pt0.y % p2) - y0).rem_euclid(p2) / p;
            if let Some(inv_deriv) = mod_inv_opt(deriv, p) {
                // Y(x0 + k p) == Y(x0) + k p * (3 x0^2 + a0) / (2 y0) (mod p^2)
                let step = mod_mul(deriv, mod_inv(mod_norm(2 * y0, p), p), p);
                let _ = inv_deriv;
                let k = mod_mul(mod_norm(-y1_0, p), mod_inv(step, p), p);
                let pt = hensel_lift_y_mod_p3(x0 + k * p, y0, a_can, b_can, p);
                debug_assert_eq!(pt.y % p2, y0);
                pt
            } else {
                pt0
            }
        }
    }
}

// ============================================================================
// Counted F_p Arithmetic & Montgomery Batch Inversion (ops30 = mul + sqr + 30*inv)
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
}

impl OpCounter {
    pub fn ops30(self) -> u64 {
        self.mul + self.sqr + 30 * self.inv
    }

    pub fn add_assign(&mut self, other: Self) {
        self.mul += other.mul;
        self.sqr += other.sqr;
        self.inv += other.inv;
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.mul += 1;
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn fp_sqr(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.sqr += 1;
    ((u128::from(a) * u128::from(a)) % u128::from(p)) as u64
}

#[inline]
pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.inv += 1;
    mod_inv(i128::from(a), i128::from(p)) as u64
}

/// Montgomery batch inversion over F_p: inverts all non-zero entries in `vals` in place
/// (leaving 0 as 0) using 1 field inversion and `3 * (k - 1)` multiplications.
pub fn fp_batch_inv(vals: &mut [u64], p: u64, ops: &mut OpCounter) {
    let mut prefix = Vec::with_capacity(vals.len());
    let mut acc = 1u64;
    let mut nz_count = 0usize;
    for &v in vals.iter() {
        prefix.push(acc);
        if v != 0 {
            if nz_count > 0 {
                acc = fp_mul(acc, v, p, ops);
            } else {
                acc = v;
            }
            nz_count += 1;
        }
    }
    if nz_count == 0 {
        return;
    }
    let mut inv_acc = fp_inv(acc, p, ops);
    let mut seen_nz = 0usize;
    for i in (0..vals.len()).rev() {
        let v = vals[i];
        if v != 0 {
            seen_nz += 1;
            if seen_nz == nz_count {
                vals[i] = inv_acc;
            } else {
                vals[i] = fp_mul(inv_acc, prefix[i], p, ops);
                inv_acc = fp_mul(inv_acc, v, p, ops);
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AffineFp {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl AffineFp {
    pub const INF: Self = Self { x: 0, y: 0, inf: true };

    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

pub fn ec_neg_fp(pt: AffineFp, p: u64) -> AffineFp {
    if pt.inf {
        pt
    } else {
        AffineFp::new(pt.x, fp_neg(pt.y, p))
    }
}

pub fn ec_add_fp(p1: AffineFp, p2: AffineFp, a: u64, p: u64, ops: &mut OpCounter) -> AffineFp {
    if p1.inf {
        return p2;
    }
    if p2.inf {
        return p1;
    }
    let lam = if p1.x == p2.x {
        if fp_add(p1.y, p2.y, p) == 0 {
            return AffineFp::INF;
        }
        let x2 = fp_sqr(p1.x, p, ops);
        let num = fp_add(fp_add(x2, fp_add(x2, x2, p), p), a, p);
        let den = fp_inv(fp_add(p1.y, p1.y, p), p, ops);
        fp_mul(num, den, p, ops)
    } else {
        let num = fp_sub(p2.y, p1.y, p);
        let den = fp_inv(fp_sub(p2.x, p1.x, p), p, ops);
        fp_mul(num, den, p, ops)
    };
    let x3 = fp_sub(fp_sub(fp_sqr(lam, p, ops), p1.x, p), p2.x, p);
    let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p, ops), p1.y, p);
    AffineFp::new(x3, y3)
}

/// Montgomery-batched affine EC addition `out[i] = lhs[i] + rhs[i]` across a slice of pairs.
pub fn ec_batch_add_fp(
    lhs: &[AffineFp],
    rhs: &[AffineFp],
    out: &mut [AffineFp],
    a: u64,
    p: u64,
    ops: &mut OpCounter,
) {
    let w = lhs.len();
    assert_eq!(rhs.len(), w);
    assert_eq!(out.len(), w);
    let mut dens = vec![0u64; w];
    let mut nums = vec![0u64; w];
    let mut mode = vec![0u8; w]; // 0 = direct out, 1 = chord/tangent
    for i in 0..w {
        let p1 = lhs[i];
        let p2 = rhs[i];
        if p1.inf {
            out[i] = p2;
        } else if p2.inf {
            out[i] = p1;
        } else if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                out[i] = AffineFp::INF;
            } else {
                let x2 = fp_sqr(p1.x, p, ops);
                nums[i] = fp_add(fp_add(x2, fp_add(x2, x2, p), p), a, p);
                dens[i] = fp_add(p1.y, p1.y, p);
                mode[i] = 1;
            }
        } else {
            nums[i] = fp_sub(p2.y, p1.y, p);
            dens[i] = fp_sub(p2.x, p1.x, p);
            mode[i] = 1;
        }
    }
    fp_batch_inv(&mut dens, p, ops);
    for i in 0..w {
        if mode[i] == 1 {
            let p1 = lhs[i];
            let p2 = rhs[i];
            let lam = fp_mul(nums[i], dens[i], p, ops);
            let x3 = fp_sub(fp_sub(fp_sqr(lam, p, ops), p1.x, p), p2.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p, ops), p1.y, p);
            out[i] = AffineFp::new(x3, y3);
        }
    }
}

pub fn ec_mul_fp(mut k: u64, mut base: AffineFp, a: u64, p: u64, ops: &mut OpCounter) -> AffineFp {
    let mut acc = AffineFp::INF;
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_add_fp(acc, base, a, p, ops);
        }
        base = ec_add_fp(base, base, a, p, ops);
        k >>= 1;
    }
    acc
}

/// Tonelli-Shanks square root in F_p (`None` if non-residue), charging exact F_p operations.
pub fn tonelli_shanks_fp(n_val: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    if n_val == 0 {
        return Some(0);
    }
    let pow_fp = |mut b: u64, mut e: u64, ops: &mut OpCounter| -> u64 {
        let mut r = 1u64;
        while e > 0 {
            if (e & 1) == 1 {
                r = fp_mul(r, b, p, ops);
            }
            b = fp_sqr(b, p, ops);
            e >>= 1;
        }
        r
    };
    if pow_fp(n_val, (p - 1) / 2, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_fp(n_val, (p + 1) / 4, ops));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while pow_fp(z, (p - 1) / 2, ops) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_fp(z, q, ops);
    let mut t = pow_fp(n_val, q, ops);
    let mut r = pow_fp(n_val, q.div_ceil(2), ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_sqr(t, p, ops);
        while tt != 1 {
            tt = fp_sqr(tt, p, ops);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_sqr(b, p, ops);
        }
        m = i;
        c = fp_sqr(b, p, ops);
        t = fp_mul(t, c, p, ops);
        r = fp_mul(r, b, p, ops);
    }
    Some(r)
}

// ============================================================================
// Baseline: W=16 Montgomery-Batched Cycle-Free Distinguished-Point Pollard Rho
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct DpEntry {
    used: bool,
    x: u64,
    y: u64,
    alpha: u64,
    beta: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct DlpSolveStats {
    pub x_recovered: u64,
    pub verified: bool,
    pub ops30: u64,
    pub wall_ns: u64,
    pub steps_or_probes: u64,
    pub table_entries: usize,
}

/// Cold blind `W = 16` Montgomery-batched `32`-branch distinguished-point cycle-free Pollard rho.
pub fn solve_cyclefree_pollard_rho(
    a_curve: u64,
    p: u64,
    n: u64,
    g: AffineFp,
    q: AffineFp,
    seed: u64,
) -> DlpSolveStats {
    const W: usize = 16;
    const BRANCHES: usize = 32;
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = Rng64::new(seed);

    let dp_bits = ((64 - n.leading_zeros()) / 4).clamp(3, 8);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut step_pts = [AffineFp::INF; BRANCHES];
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    for r in 0..BRANCHES {
        let sa = rng.range(1, n);
        let sb = rng.range(1, n);
        let pa = ec_mul_fp(sa, g, a_curve, p, &mut ops);
        let pb = ec_mul_fp(sb, q, a_curve, p, &mut ops);
        let step = ec_add_fp(pa, pb, a_curve, p, &mut ops);
        if step.inf {
            step_pts[r] = g;
            step_a[r] = 1;
            step_b[r] = 0;
        } else {
            step_pts[r] = step;
            step_a[r] = sa;
            step_b[r] = sb;
        }
    }

    let mut walkers = [AffineFp::INF; W];
    let mut wa = [0u64; W];
    let mut wb = [0u64; W];
    let mut prev_x = [u64::MAX; W];
    let mut w_age = [0u64; W];
    let cycle_cap = (4u64 << dp_bits).max(64);

    for lane in 0..W {
        let ia = rng.range(1, n);
        let ib = rng.range(1, n);
        let pa = ec_mul_fp(ia, g, a_curve, p, &mut ops);
        let pb = ec_mul_fp(ib, q, a_curve, p, &mut ops);
        walkers[lane] = ec_add_fp(pa, pb, a_curve, p, &mut ops);
        wa[lane] = ia;
        wb[lane] = ib;
    }

    let table_cap = 4096usize;
    let mut dp_table = vec![
        DpEntry {
            used: false,
            x: 0,
            y: 0,
            alpha: 0,
            beta: 0,
        };
        table_cap
    ];
    let mut dp_stored = 0usize;
    let mut total_steps = 0u64;

    let mut rhs = [AffineFp::INF; W];
    let mut nxt = [AffineFp::INF; W];

    loop {
        for lane in 0..W {
            if walkers[lane].inf || w_age[lane] > cycle_cap {
                let ia = rng.range(1, n);
                let ib = rng.range(1, n);
                let pa = ec_mul_fp(ia, g, a_curve, p, &mut ops);
                let pb = ec_mul_fp(ib, q, a_curve, p, &mut ops);
                walkers[lane] = ec_add_fp(pa, pb, a_curve, p, &mut ops);
                wa[lane] = ia;
                wb[lane] = ib;
                prev_x[lane] = u64::MAX;
                w_age[lane] = 0;
            }
            let mut br = (walkers[lane].x.wrapping_mul(0x9E37_79B1) as usize) & (BRANCHES - 1);
            if step_pts[br].x == walkers[lane].x || step_pts[br].x == prev_x[lane] {
                br = (br + 1) & (BRANCHES - 1);
            }
            rhs[lane] = step_pts[br];
            wa[lane] = ((u128::from(wa[lane]) + u128::from(step_a[br])) % u128::from(n)) as u64;
            wb[lane] = ((u128::from(wb[lane]) + u128::from(step_b[br])) % u128::from(n)) as u64;
        }

        ec_batch_add_fp(&walkers, &rhs, &mut nxt, a_curve, p, &mut ops);
        total_steps += W as u64;

        for lane in 0..W {
            prev_x[lane] = walkers[lane].x;
            walkers[lane] = nxt[lane];
            w_age[lane] += 1;
            if walkers[lane].inf || (walkers[lane].x & dp_mask) != 0 {
                continue;
            }
            w_age[lane] = 0;
            let mut slot = (walkers[lane].x.wrapping_mul(0xBF58_476D_1CE4_E5B9) as usize)
                & (table_cap - 1);
            loop {
                let ent = dp_table[slot];
                if !ent.used {
                    if dp_stored * 2 < table_cap {
                        dp_table[slot] = DpEntry {
                            used: true,
                            x: walkers[lane].x,
                            y: walkers[lane].y,
                            alpha: wa[lane],
                            beta: wb[lane],
                        };
                        dp_stored += 1;
                    }
                    break;
                }
                if ent.x == walkers[lane].x {
                    let (a2, b2) = if ent.y == walkers[lane].y {
                        (ent.alpha, ent.beta)
                    } else {
                        (fp_neg(ent.alpha, n), fp_neg(ent.beta, n))
                    };
                    let db = fp_sub(wb[lane], b2, n);
                    if db != 0 {
                        let da = fp_sub(a2, wa[lane], n);
                        let inv_db = fp_inv(db, n, &mut ops);
                        let cand_x = fp_mul(da, inv_db, n, &mut ops);
                        let mut chk_ops = OpCounter::default();
                        let chk = ec_mul_fp(cand_x, g, a_curve, p, &mut chk_ops);
                        if chk == q {
                            return DlpSolveStats {
                                x_recovered: cand_x,
                                verified: true,
                                ops30: ops.ops30(),
                                wall_ns: t0.elapsed().as_nanos() as u64,
                                steps_or_probes: total_steps,
                                table_entries: dp_stored,
                            };
                        }
                    }
                    // Trivial collision: re-randomize lane
                    w_age[lane] = cycle_cap + 1;
                    break;
                }
                slot = (slot + 1) & (table_cap - 1);
            }
        }
    }
}

// ============================================================================
// Arbitrary-Precision Unsigned / Signed BigInt for Exact E_D(Q) Point Heights
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    limbs: Vec<u64>, // little-endian base 2^64
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self { limbs: vec![v] }
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn cmp_val(&self, other: &Self) -> std::cmp::Ordering {
        if self.limbs.len() != other.limbs.len() {
            return self.limbs.len().cmp(&other.limbs.len());
        }
        for (a, b) in self.limbs.iter().rev().zip(other.limbs.iter().rev()) {
            if a != b {
                return a.cmp(b);
            }
        }
        std::cmp::Ordering::Equal
    }

    pub fn add(&self, other: &Self) -> Self {
        let len = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(len + 1);
        let mut carry = 0u128;
        for i in 0..len {
            let a = u128::from(*self.limbs.get(i).unwrap_or(&0));
            let b = u128::from(*other.limbs.get(i).unwrap_or(&0));
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry > 0 {
            out.push(carry as u64);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert!(self.cmp_val(other) != std::cmp::Ordering::Less);
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i128;
        for i in 0..self.limbs.len() {
            let a = i128::from(self.limbs[i]);
            let b = i128::from(*other.limbs.get(i).unwrap_or(&0));
            let d = a - b - borrow;
            if d < 0 {
                out.push((d + (1i128 << 64)) as u64);
                borrow = 1;
            } else {
                out.push(d as u64);
                borrow = 0;
            }
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = u128::from(a) * u128::from(b) + u128::from(out[i + j]) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            out[i + other.limbs.len()] += carry as u64;
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn bit_len_f64(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let n = self.limbs.len();
        let top = self.limbs[n - 1] as f64;
        if n == 1 {
            top.log2()
        } else {
            let hi = top * 18446744073709551616.0 + (self.limbs[n - 2] as f64);
            hi.log2() + 64.0 * ((n - 2) as f64)
        }
    }

    pub fn ln_val(&self) -> f64 {
        self.bit_len_f64() * std::f64::consts::LN_2
    }

    fn is_even(&self) -> bool {
        self.is_zero() || (self.limbs[0] & 1) == 0
    }

    fn shr1(&mut self) {
        let mut carry = 0u64;
        for limb in self.limbs.iter_mut().rev() {
            let next_carry = *limb << 63;
            *limb = (*limb >> 1) | carry;
            carry = next_carry;
        }
        self.trim();
    }

    fn shl_bits(&self, k: u32) -> Self {
        if self.is_zero() || k == 0 {
            return self.clone();
        }
        let word_shift = (k / 64) as usize;
        let bit_shift = k % 64;
        let mut out = vec![0u64; word_shift];
        let mut carry = 0u64;
        for &limb in &self.limbs {
            if bit_shift == 0 {
                out.push(limb);
            } else {
                out.push((limb << bit_shift) | carry);
                carry = limb >> (64 - bit_shift);
            }
        }
        if carry > 0 {
            out.push(carry);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    /// Exact binary GCD (Stein's algorithm) for reducing exact rational coordinates.
    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        if a.is_zero() {
            return b;
        }
        if b.is_zero() {
            return a;
        }
        let mut shift = 0u32;
        while a.is_even() && b.is_even() {
            a.shr1();
            b.shr1();
            shift += 1;
        }
        while a.is_even() {
            a.shr1();
        }
        while !b.is_zero() {
            while b.is_even() {
                b.shr1();
            }
            if a.cmp_val(&b) == std::cmp::Ordering::Greater {
                std::mem::swap(&mut a, &mut b);
            }
            b = b.sub(&a);
        }
        a.shl_bits(shift)
    }

    pub fn div_exact_by(&self, d: &Self) -> Self {
        assert!(!d.is_zero());
        if self.is_zero() {
            return Self::zero();
        }
        // Bit-by-bit long division
        let mut rem = Self::zero();
        let total_bits = self.limbs.len() * 64;
        let mut q_limbs = vec![0u64; self.limbs.len()];
        for bit_idx in (0..total_bits).rev() {
            rem = rem.shl_bits(1);
            let word = bit_idx / 64;
            let bit = bit_idx % 64;
            if ((self.limbs[word] >> bit) & 1) == 1 {
                if rem.is_zero() {
                    rem = Self::from_u64(1);
                } else {
                    rem.limbs[0] |= 1;
                }
            }
            if rem.cmp_val(d) != std::cmp::Ordering::Less {
                rem = rem.sub(d);
                q_limbs[word] |= 1u64 << bit;
            }
        }
        let mut q = Self { limbs: q_limbs };
        q.trim();
        debug_assert!(rem.is_zero());
        q
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    pub neg: bool,
    pub mag: BigUint,
}

impl BigInt {
    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            Self {
                neg: false,
                mag: BigUint::zero(),
            }
        } else if v < 0 {
            Self {
                neg: true,
                mag: BigUint::from_u64(v.unsigned_abs()),
            }
        } else {
            Self {
                neg: false,
                mag: BigUint::from_u64(v as u64),
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.mag.is_zero() {
            return other.clone();
        }
        if other.mag.is_zero() {
            return self.clone();
        }
        if self.neg == other.neg {
            Self {
                neg: self.neg,
                mag: self.mag.add(&other.mag),
            }
        } else {
            match self.mag.cmp_val(&other.mag) {
                std::cmp::Ordering::Equal => Self::from_i64(0),
                std::cmp::Ordering::Greater => Self {
                    neg: self.neg,
                    mag: self.mag.sub(&other.mag),
                },
                std::cmp::Ordering::Less => Self {
                    neg: other.neg,
                    mag: other.mag.sub(&self.mag),
                },
            }
        }
    }

    pub fn neg_val(&self) -> Self {
        if self.mag.is_zero() {
            self.clone()
        } else {
            Self {
                neg: !self.neg,
                mag: self.mag.clone(),
            }
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg_val())
    }

    pub fn mul(&self, other: &Self) -> Self {
        let m = self.mag.mul(&other.mag);
        if m.is_zero() {
            Self::from_i64(0)
        } else {
            Self {
                neg: self.neg ^ other.neg,
                mag: m,
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct BigRat {
    pub num: BigInt,  // reduced
    pub den: BigUint, // > 0, coprime to |num|
}

impl BigRat {
    pub fn from_i64(v: i64) -> Self {
        Self {
            num: BigInt::from_i64(v),
            den: BigUint::from_u64(1),
        }
    }

    pub fn new(num: BigInt, den: BigUint) -> Self {
        assert!(!den.is_zero());
        if num.mag.is_zero() {
            return Self::from_i64(0);
        }
        let g = BigUint::gcd(num.mag.clone(), den.clone());
        Self {
            num: BigInt {
                neg: num.neg,
                mag: num.mag.div_exact_by(&g),
            },
            den: den.div_exact_by(&g),
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        let n1 = self.num.mul(&BigInt {
            neg: false,
            mag: other.den.clone(),
        });
        let n2 = other.num.mul(&BigInt {
            neg: false,
            mag: self.den.clone(),
        });
        Self::new(n1.add(&n2), self.den.mul(&other.den))
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n1 = self.num.mul(&BigInt {
            neg: false,
            mag: other.den.clone(),
        });
        let n2 = other.num.mul(&BigInt {
            neg: false,
            mag: self.den.clone(),
        });
        Self::new(n1.sub(&n2), self.den.mul(&other.den))
    }

    pub fn mul(&self, other: &Self) -> Self {
        Self::new(self.num.mul(&other.num), self.den.mul(&other.den))
    }

    pub fn div(&self, other: &Self) -> Self {
        assert!(!other.num.mag.is_zero());
        let mut num = self.num.mul(&BigInt {
            neg: false,
            mag: other.den.clone(),
        });
        if other.num.neg && !num.mag.is_zero() {
            num.neg = !num.neg;
        }
        Self::new(num, self.den.mul(&other.num.mag))
    }

    /// Naive logarithmic Weil height `h(num / den) = ln(max(|num|, den))`.
    pub fn naive_height_ln(&self) -> f64 {
        self.num.mag.ln_val().max(self.den.ln_val())
    }
}

/// Exact addition on `E_D(Q) : y^2 = x^3 + A x + B` over `Q`.
pub fn ec_add_q(
    p1: Option<&(BigRat, BigRat)>,
    p2: Option<&(BigRat, BigRat)>,
    a_coeff: i64,
) -> Option<(BigRat, BigRat)> {
    let Some((x1, y1)) = p1 else {
        return p2.cloned();
    };
    let Some((x2, y2)) = p2 else {
        return p1.cloned();
    };
    let lam = if x1.num == x2.num && x1.den == x2.den {
        let sum_y = y1.add(y2);
        if sum_y.num.mag.is_zero() {
            return None;
        }
        let num = BigRat::from_i64(3)
            .mul(&x1.mul(x1))
            .add(&BigRat::from_i64(a_coeff));
        let den = BigRat::from_i64(2).mul(y1);
        num.div(&den)
    } else {
        y2.sub(y1).div(&x2.sub(x1))
    };
    let x3 = lam.mul(&lam).sub(x1).sub(x2);
    let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
    Some((x3, y3))
}

// ============================================================================
// Part 2: Small-|D| CM Hilbert-Class Canonical Q-Lift Models & Cold Blind DLP
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct CmModelSpec {
    pub disc: u64,
    pub j_inv: i64,
    pub a_q: i64,
    pub b_q: i64,
    pub gen_q: (i64, i64), // certified infinite-order Z-point (x, y) on E_D(Q)
    pub min_cofactor: u64,
}

pub const CM_HILBERT_MODELS: [CmModelSpec; 5] = [
    CmModelSpec {
        disc: 7,
        j_inv: -3375,
        a_q: -35,
        b_q: 98,
        gen_q: (1, 8),
        min_cofactor: 4,
    },
    CmModelSpec {
        disc: 8,
        j_inv: 8000,
        a_q: -30,
        b_q: 56,
        gen_q: (-5, 9),
        min_cofactor: 2,
    },
    CmModelSpec {
        disc: 11,
        j_inv: -32768,
        a_q: -264,
        b_q: 1694,
        gen_q: (11, 11),
        min_cofactor: 1,
    },
    CmModelSpec {
        disc: 19,
        j_inv: -884736,
        a_q: -152,
        b_q: 722,
        gen_q: (7, 1),
        min_cofactor: 1,
    },
    CmModelSpec {
        disc: 43,
        j_inv: -884736000,
        a_q: -13760,
        b_q: 621264,
        gen_q: (41, 355),
        min_cofactor: 1,
    },
];

/// Enumerate all affine Q-rational points `(u / v^2, w / v^3)` (`w > 0`) on `E_D(Q)`
/// inside the height box `|u| <= u_bound`, `1 <= v <= v_bound`.
pub fn enumerate_cm_q_box(spec: CmModelSpec, u_bound: i64, v_bound: i64) -> Vec<(i64, i64, i64)> {
    let mut pts = Vec::new();
    for v in 1..=v_bound {
        let v2 = i128::from(v) * i128::from(v);
        let v4 = v2 * v2;
        let v6 = v4 * v2;
        for u in -u_bound..=u_bound {
            if ext_gcd(i128::from(u.abs()), i128::from(v)).0 != 1 {
                continue;
            }
            let u128_s = i128::from(u);
            let rhs = u128_s * u128_s * u128_s
                + i128::from(spec.a_q) * u128_s * v4
                + i128::from(spec.b_q) * v6;
            if rhs > 0 {
                let r = isqrt_u128(rhs as u128) as i128;
                if r * r == rhs {
                    pts.push((u, r as i64, v));
                }
            }
        }
    }
    pts
}

/// Find the deterministic minimal split prime `p in [2^{bits-1}, 2^bits)` satisfying
/// `4 p = t^2 + D v^2` such that `#E_D(F_p) = min_cofactor * n` with `n` prime.
pub fn find_cm_prime_cell(spec: CmModelSpec, bits: u32) -> (u64, u64, i64, AffineFp) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let d = spec.disc;
    let max_v = isqrt_u128(u128::from(4 * hi) / u128::from(d)) as u64;

    // Prioritize 3 | v first so D == 2 (mod 3) models hit p == 1 (mod 3) immediately.
    let mut v_order = Vec::with_capacity(max_v as usize);
    let mut v3 = 3u64;
    while v3 <= max_v {
        v_order.push(v3);
        v3 += 3;
    }
    for v in 1..=max_v {
        if !v.is_multiple_of(3) {
            v_order.push(v);
        }
    }

    for v in v_order {
        let dv2 = u128::from(d) * u128::from(v) * u128::from(v);
        let hi4 = u128::from(4 * hi);
        if dv2 >= hi4 {
            continue;
        }
        let lo4 = u128::from(4 * lo);
        let t_min = if lo4 > dv2 { isqrt_u128(lo4 - dv2) } else { 0 };
        let t_max = isqrt_u128(hi4 - dv2) + 1;
        for t_abs in t_min..=t_max {
            let val4 = t_abs * t_abs + dv2;
            if !val4.is_multiple_of(4) {
                continue;
            }
            let p = (val4 / 4) as u64;
            if p < lo || p >= hi || !is_prime_u64(p) {
                continue;
            }
            let a_fp = mod_norm(i128::from(spec.a_q), i128::from(p)) as u64;
            let b_fp = mod_norm(i128::from(spec.b_q), i128::from(p)) as u64;
            if weierstrass_j_mod(i128::from(a_fp), i128::from(b_fp), i128::from(p)).is_none() {
                continue;
            }
            let p0 = AffineFp::new(
                mod_norm(i128::from(spec.gen_q.0), i128::from(p)) as u64,
                mod_norm(i128::from(spec.gen_q.1), i128::from(p)) as u64,
            );
            let mut dummy_ops = OpCounter::default();
            let ord_pos = (i128::from(p) + 1 - (t_abs as i128)) as u64;
            let ord_neg = (i128::from(p) + 1 + (t_abs as i128)) as u64;
            let ok_pos = ec_mul_fp(ord_pos, p0, a_fp, p, &mut dummy_ops).inf;
            let ok_neg = ec_mul_fp(ord_neg, p0, a_fp, p, &mut dummy_ops).inf;
            if ok_pos == ok_neg {
                continue;
            }
            let (ord_e, trace_t) = if ok_pos {
                (ord_pos, t_abs as i64)
            } else {
                (ord_neg, -(t_abs as i64))
            };
            if ord_e.is_multiple_of(spec.min_cofactor) {
                let n = ord_e / spec.min_cofactor;
                if is_prime_u64(n) {
                    // Build prime-order subgroup generator G:
                    let mut g = ec_mul_fp(spec.min_cofactor, p0, a_fp, p, &mut dummy_ops);
                    let mut x_scan = 1u64;
                    while g.inf {
                        let rhs = fp_add(
                            fp_add(
                                fp_mul(x_scan, fp_sqr(x_scan, p, &mut dummy_ops), p, &mut dummy_ops),
                                fp_mul(a_fp, x_scan, p, &mut dummy_ops),
                                p,
                            ),
                            b_fp,
                            p,
                        );
                        if let Some(y_scan) = tonelli_shanks_fp(rhs, p, &mut dummy_ops) {
                            let cand = AffineFp::new(x_scan, y_scan);
                            g = ec_mul_fp(spec.min_cofactor, cand, a_fp, p, &mut dummy_ops);
                        }
                        x_scan += 1;
                    }
                    assert!(ec_mul_fp(n, g, a_fp, p, &mut dummy_ops).inf);
                    return (p, n, trace_t, g);
                }
            }
        }
    }
    panic!("failed to find CM prime cell for D={} bits={}", d, bits);
}

#[derive(Clone, Copy, Debug)]
struct PairEntry {
    used: bool,
    x: u64,
    y: u64,
    i: u16,
    j: u16,
    j_sign: i8, // +1 for F_i + F_j, -1 for F_i - F_j
}

/// Incremental Gaussian elimination over F_n for `(M + 1)` columns:
/// columns `0..M` correspond to factor-base logs `log_G(F_k)`, column `M` corresponds to `x = log_G(Q)`,
/// and the RHS column `M + 1` holds `a_rel (mod n)` in `sum c_k log(F_k) - b_rel * x == a_rel (mod n)`.
struct ModNEchelon {
    m_fb: usize,
    n: u64,
    pivots: Vec<Option<Vec<u64>>>, // length m_fb + 1, each row length m_fb + 2
}

impl ModNEchelon {
    fn new(m_fb: usize, n: u64) -> Self {
        Self {
            m_fb,
            n,
            pivots: vec![None; m_fb + 1],
        }
    }

    fn insert_and_try_extract(&mut self, mut row: Vec<u64>, ops: &mut OpCounter) -> Option<u64> {
        let ncols = self.m_fb + 2;
        let n = self.n;
        for col in 0..=self.m_fb {
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            if let Some(piv_row) = &self.pivots[col] {
                for (rc, &pc) in row.iter_mut().zip(piv_row.iter()).take(ncols).skip(col) {
                    if pc != 0 {
                        let prod = fp_mul(factor, pc, n, ops);
                        *rc = fp_sub(*rc, prod, n);
                    }
                }
            } else {
                let inv = fp_inv(factor, n, ops);
                for rc in row.iter_mut().take(ncols).skip(col) {
                    if *rc != 0 {
                        *rc = fp_mul(*rc, inv, n, ops);
                    }
                }
                self.pivots[col] = Some(row);
                break;
            }
        }
        self.pivots[self.m_fb].as_ref().map(|x_row| x_row[self.m_fb + 1])
    }
}

/// Cold blind CM `Q`-lift DLP solver on `E_D(F_p)[n]`:
/// 1. Seeds factor base `FB` (`M = max(8, round(n^{1/4}) + 2)`) with subgroup-projected `E_D(Q)`
///    rational sections from `{|u| <= 64, 1 <= v <= 4}` plus minimal-height integral `x`-lifts on `E_D`.
/// 2. Builds an open-addressed `2`-sum MITM table (`W = 16` Montgomery batching, zero miss-collision cache).
/// 3. Walks `[a_t]G + [b_t]Q` and tests batched `(2, 1)` shifts (`W = 16`) + mod-`n` echelon elimination
///    until `[x]G == Q` is verified.
pub fn solve_cm_qlift_dlp(
    spec: CmModelSpec,
    p: u64,
    n: u64,
    g: AffineFp,
    q: AffineFp,
    q_box_pts: &[(i64, i64, i64)],
    seed: u64,
) -> DlpSolveStats {
    const W: usize = 16;
    const WALK_BR: usize = 32;
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = Rng64::new(seed);

    let a_fp = mod_norm(i128::from(spec.a_q), i128::from(p)) as u64;
    let b_fp = mod_norm(i128::from(spec.b_q), i128::from(p)) as u64;

    let m_target = (((n as f64).powf(0.25).round() as usize) + 2).max(8);
    let mut fb: Vec<AffineFp> = Vec::with_capacity(m_target);

    // 1a. Seed FB from E_D(Q) rational sections (u / v^2, w / v^3) mod p:
    for &(u, w_num, v) in q_box_pts {
        if fb.len() >= m_target {
            break;
        }
        if p.is_multiple_of(v as u64) {
            continue;
        }
        let v_fp = v as u64;
        let v2 = fp_sqr(v_fp, p, &mut ops);
        let v3 = fp_mul(v2, v_fp, p, &mut ops);
        let inv_v3 = fp_inv(v3, p, &mut ops);
        let inv_v2 = fp_mul(inv_v3, v_fp, p, &mut ops);
        let u_fp = mod_norm(i128::from(u), i128::from(p)) as u64;
        let w_fp = mod_norm(i128::from(w_num), i128::from(p)) as u64;
        let pt = AffineFp::new(
            fp_mul(u_fp, inv_v2, p, &mut ops),
            fp_mul(w_fp, inv_v3, p, &mut ops),
        );
        let sub = if spec.min_cofactor == 1 {
            pt
        } else {
            ec_mul_fp(spec.min_cofactor, pt, a_fp, p, &mut ops)
        };
        if !sub.inf && !fb.iter().any(|e| e.x == sub.x) {
            fb.push(sub);
        }
    }

    // 1b. Complete FB to `m_target` using minimal-height integral x-lifts on E_D:
    let mut x_abs = 0i64;
    while fb.len() < m_target {
        for sgn in [1i64, -1i64] {
            if x_abs == 0 && sgn == -1 {
                continue;
            }
            if fb.len() >= m_target {
                break;
            }
            let x_fp = mod_norm(i128::from(sgn * x_abs), i128::from(p)) as u64;
            let x2 = fp_sqr(x_fp, p, &mut ops);
            let rhs = fp_add(
                fp_add(fp_mul(x2, x_fp, p, &mut ops), fp_mul(a_fp, x_fp, p, &mut ops), p),
                b_fp,
                p,
            );
            if let Some(y_fp) = tonelli_shanks_fp(rhs, p, &mut ops) {
                if y_fp == 0 {
                    continue;
                }
                let pt = AffineFp::new(x_fp, y_fp);
                let sub = if spec.min_cofactor == 1 {
                    pt
                } else {
                    ec_mul_fp(spec.min_cofactor, pt, a_fp, p, &mut ops)
                };
                if !sub.inf && !fb.iter().any(|e| e.x == sub.x) {
                    fb.push(sub);
                }
            }
        }
        x_abs += 1;
    }

    let m_fb = fb.len();

    // 2. Build open-addressed 2-sum MITM table `{F_i + F_j, F_i - F_j}` using W=16 Montgomery batching:
    let mut pair_jobs: Vec<(AffineFp, AffineFp, u16, u16, i8)> =
        Vec::with_capacity(m_fb * m_fb);
    for i in 0..m_fb {
        for j in i..m_fb {
            pair_jobs.push((fb[i], fb[j], i as u16, j as u16, 1));
            if i != j {
                pair_jobs.push((fb[i], ec_neg_fp(fb[j], p), i as u16, j as u16, -1));
            }
        }
    }
    let mut table_cap = (pair_jobs.len() * 4).next_power_of_two().max(64);
    if table_cap < pair_jobs.len() * 2 {
        table_cap *= 2;
    }
    let mask = table_cap - 1;
    let mut pair_table = vec![
        PairEntry {
            used: false,
            x: 0,
            y: 0,
            i: 0,
            j: 0,
            j_sign: 1,
        };
        table_cap
    ];
    let mut stored_pairs = 0usize;

    let mut batch_lhs = [AffineFp::INF; W];
    let mut batch_rhs = [AffineFp::INF; W];
    let mut batch_out = [AffineFp::INF; W];
    for chunk in pair_jobs.chunks(W) {
        let len = chunk.len();
        for idx in 0..len {
            batch_lhs[idx] = chunk[idx].0;
            batch_rhs[idx] = chunk[idx].1;
        }
        ec_batch_add_fp(
            &batch_lhs[..len],
            &batch_rhs[..len],
            &mut batch_out[..len],
            a_fp,
            p,
            &mut ops,
        );
        for idx in 0..len {
            let sum_pt = batch_out[idx];
            if sum_pt.inf {
                continue;
            }
            let (_, _, i_idx, j_idx, j_sgn) = chunk[idx];
            let mut slot = (sum_pt.x.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
            loop {
                if !pair_table[slot].used {
                    pair_table[slot] = PairEntry {
                        used: true,
                        x: sum_pt.x,
                        y: sum_pt.y,
                        i: i_idx,
                        j: j_idx,
                        j_sign: j_sgn,
                    };
                    stored_pairs += 1;
                    break;
                }
                if pair_table[slot].x == sum_pt.x {
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
    }

    // 3. Cold relation collection via random walk + W=16 batched (2, 1) MITM queries + mod-n echelon:
    let mut step_pts = [AffineFp::INF; WALK_BR];
    let mut step_a = [0u64; WALK_BR];
    let mut step_b = [0u64; WALK_BR];
    for r in 0..WALK_BR {
        let sa = rng.range(1, n);
        let sb = rng.range(1, n);
        let pa = ec_mul_fp(sa, g, a_fp, p, &mut ops);
        let pb = ec_mul_fp(sb, q, a_fp, p, &mut ops);
        let spt = ec_add_fp(pa, pb, a_fp, p, &mut ops);
        if spt.inf {
            step_pts[r] = g;
            step_a[r] = 1;
            step_b[r] = 0;
        } else {
            step_pts[r] = spt;
            step_a[r] = sa;
            step_b[r] = sb;
        }
    }

    let mut cur_a = rng.range(1, n);
    let mut cur_b = rng.range(1, n);
    let mut cur_pt = {
        let pa = ec_mul_fp(cur_a, g, a_fp, p, &mut ops);
        let pb = ec_mul_fp(cur_b, q, a_fp, p, &mut ops);
        ec_add_fp(pa, pb, a_fp, p, &mut ops)
    };

    let mut neg_fb = Vec::with_capacity(m_fb);
    for &fpt in &fb {
        neg_fb.push(ec_neg_fp(fpt, p));
    }

    let mut echelon = ModNEchelon::new(m_fb, n);
    let mut probes = 0u64;
    let mut fb_cursor = 0usize;

    loop {
        if cur_pt.inf {
            cur_a = rng.range(1, n);
            cur_b = rng.range(1, n);
            let pa = ec_mul_fp(cur_a, g, a_fp, p, &mut ops);
            let pb = ec_mul_fp(cur_b, q, a_fp, p, &mut ops);
            cur_pt = ec_add_fp(pa, pb, a_fp, p, &mut ops);
        }

        // Batch W=16 shifted probes: `cur_pt - F_{k}` for 16 distinct FB elements
        let w_now = W.min(m_fb);
        let mut k_indices = [0usize; W];
        for lane in 0..w_now {
            let k = (fb_cursor + lane) % m_fb;
            k_indices[lane] = k;
            batch_lhs[lane] = cur_pt;
            batch_rhs[lane] = neg_fb[k];
        }
        fb_cursor = (fb_cursor + w_now) % m_fb;

        ec_batch_add_fp(
            &batch_lhs[..w_now],
            &batch_rhs[..w_now],
            &mut batch_out[..w_now],
            a_fp,
            p,
            &mut ops,
        );
        probes += w_now as u64;

        for lane in 0..w_now {
            let shifted = batch_out[lane];
            if shifted.inf {
                continue;
            }
            let mut slot = (shifted.x.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
            while pair_table[slot].used {
                let ent = pair_table[slot];
                if ent.x == shifted.x {
                    // Relation: cur_pt - F_k == +- (F_i + j_sign * F_j)
                    let sgn_pair: i64 = if ent.y == shifted.y { 1 } else { -1 };
                    let mut row = vec![0u64; m_fb + 2];
                    let add_coeff = |row: &mut [u64], idx: usize, delta: i64| {
                        let d_mod = mod_norm(i128::from(delta), i128::from(n)) as u64;
                        row[idx] = fp_add(row[idx], d_mod, n);
                    };
                    add_coeff(&mut row, k_indices[lane], 1);
                    add_coeff(&mut row, ent.i as usize, sgn_pair);
                    add_coeff(&mut row, ent.j as usize, sgn_pair * i64::from(ent.j_sign));
                    // sum c_r log(F_r) - cur_b * x == cur_a (mod n)
                    row[m_fb] = fp_neg(cur_b, n);
                    row[m_fb + 1] = cur_a;

                    if let Some(cand_x) = echelon.insert_and_try_extract(row, &mut ops) {
                        let mut chk_ops = OpCounter::default();
                        let chk = ec_mul_fp(cand_x, g, a_fp, p, &mut chk_ops);
                        if chk == q {
                            return DlpSolveStats {
                                x_recovered: cand_x,
                                verified: true,
                                ops30: ops.ops30(),
                                wall_ns: t0.elapsed().as_nanos() as u64,
                                steps_or_probes: probes,
                                table_entries: stored_pairs,
                            };
                        }
                        echelon.pivots[m_fb] = None;
                    }
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }

        // Advance walk point by 1 PRNG-selected random-branch addition (cycle-free for relation search!)
        let br = (rng.next_u64() as usize) & (WALK_BR - 1);
        cur_pt = ec_add_fp(cur_pt, step_pts[br], a_fp, p, &mut ops);
        cur_a = ((u128::from(cur_a) + u128::from(step_a[br])) % u128::from(n)) as u64;
        cur_b = ((u128::from(cur_b) + u128::from(step_b[br])) % u128::from(n)) as u64;
    }
}

// ============================================================================
// Experiment Runner & JSON Output Serialization
// ============================================================================

#[derive(Clone, Debug)]
pub struct PadicRuleCellResult {
    pub p: u64,
    pub rule: &'static str,
    pub stream: &'static str,
    pub trials: usize,
    pub valid_trials: usize,
    pub collisions: usize,
    pub collision_rate: f64,
    pub expected_rate: f64,
    pub z_sigma: f64,
    pub delta_mi_bits: f64,
}

#[derive(Clone, Debug)]
pub struct PadicPooledRuleCell {
    pub p: u64,
    pub rule: &'static str,
    pub valid_trials: usize,
    pub collisions: usize,
    pub collision_rate: f64,
    pub expected_rate: f64,
    pub z_sigma_a: f64,
    pub z_sigma_ap: f64,
    pub pooled_sigma: f64,
    pub delta_mi_bits: f64,
    pub falsifier_f1_cell: bool,
}

#[derive(Clone, Debug)]
pub struct CmCellResult {
    pub disc: u64,
    pub j_inv: i64,
    pub bits: u32,
    pub p: u64,
    pub cofactor: u64,
    pub n: u64,
    pub trace_t: i64,
    pub curve_height_bits: f64,
    pub q_gen_h1_ln: f64,
    pub q_gen_h2_ln: f64,
    pub q_gen_h3_ln: f64,
    pub q_gen_h4_ln: f64,
    pub canonical_h_hat_ln: f64,
    pub req_sqrt_n_point_height_ln: f64,
    pub q_box_total_pts: usize,
    pub q_box_subgroup_pts: usize,
    pub q_box_smooth_prob: f64,
    pub solves_pooled: usize,
    pub cm_verified: usize,
    pub rho_verified: usize,
    pub cm_mean_ops30: f64,
    pub rho_mean_ops30: f64,
    pub ops30_ratio_vs_rho: f64,
    pub cm_mean_wall_ns: f64,
    pub rho_mean_wall_ns: f64,
    pub wall_ratio_vs_rho: f64,
    pub falsifier_f2_cell: bool,
}

#[derive(Clone, Debug)]
pub struct ExperimentResults {
    pub experiment_id: &'static str,
    pub total_wall_s: f64,
    pub controls_all_passed: bool,
    pub planted_total: usize,
    pub planted_passed: usize,
    pub eigenlift_kernel_zero_passed: usize,
    pub anomalous_total: usize,
    pub anomalous_passed: usize,
    pub anomalous_canonical_zero_passed: usize,
    pub torsor_bijection_p101_curves: usize,
    pub torsor_bijection_p101_passed: usize,
    pub padic_stream_cells: Vec<PadicRuleCellResult>,
    pub padic_pooled_cells: Vec<PadicPooledRuleCell>,
    pub max_pooled_sigma: f64,
    pub min_pooled_sigma: f64,
    pub max_abs_delta_mi_bits: f64,
    pub cm_cells: Vec<CmCellResult>,
    pub cm_all_verified: bool,
    pub cm_curve_height_slope: f64,
    pub cm_qbox_smooth_slope: f64,
    pub cm_ops30_slope: f64,
    pub rho_ops30_slope: f64,
    pub cm_min_ops30_ratio_20_22: f64,
    pub cm_min_wall_ratio_20_22: f64,
    pub falsifier_f1_fired: bool,
    pub falsifier_f2_fired: bool,
    pub falsifier_fired: bool,
    pub verdict: &'static str,
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 { 0.0 } else { num / den }
}

fn discrete_mi_bits(pairs: &[(usize, usize)], alphabet: usize) -> f64 {
    if pairs.is_empty() {
        return 0.0;
    }
    let n = pairs.len() as f64;
    let mut cx = vec![0u32; alphabet];
    let mut cy = vec![0u32; alphabet];
    let mut joint: Vec<(usize, usize)> = pairs.to_vec();
    joint.sort_unstable();
    for &(x, y) in &joint {
        cx[x] += 1;
        cy[y] += 1;
    }
    let mut mi = 0.0;
    let mut idx = 0usize;
    while idx < joint.len() {
        let cur = joint[idx];
        let mut end = idx + 1;
        while end < joint.len() && joint[end] == cur {
            end += 1;
        }
        let c_xy = (end - idx) as f64;
        let p_xy = c_xy / n;
        let p_x = f64::from(cx[cur.0]) / n;
        let p_y = f64::from(cy[cur.1]) / n;
        mi += p_xy * (p_xy / (p_x * p_y)).log2();
        idx = end;
    }
    mi
}

#[derive(Clone, Debug)]
struct OrdinaryPadicCurve {
    a0: u64,
    n: u64,
    a_can: i128,
    b_can: i128,
    points: Vec<(u64, u64)>, // non-identity affine points in E(F_p), length n - 1
}

fn select_ordinary_padic_curves(p: u64, want: usize, seed: u64) -> Vec<OrdinaryPadicCurve> {
    let mut rng = Rng64::new(seed ^ p.wrapping_mul(0x9E37_79B9));
    let p_i = i128::from(p);
    let mut out = Vec::with_capacity(want);
    let mut seen_j = Vec::new();

    while out.len() < want {
        let a0 = rng.range(1, p);
        let b0 = rng.range(1, p);
        let Some(j0) = weierstrass_j_mod(i128::from(a0), i128::from(b0), p_i) else {
            continue;
        };
        if j0 == 0 || j0 == (1728 % p_i) || seen_j.contains(&j0) {
            continue;
        }
        let mut pts = Vec::new();
        let mut ord = 1u64;
        for x in 0..p {
            let rhs = ((u128::from(x) * u128::from(x) % u128::from(p) * u128::from(x)
                + u128::from(a0) * u128::from(x)
                + u128::from(b0))
                % u128::from(p)) as u64;
            if rhs == 0 {
                ord += 1;
                pts.push((x, 0));
            } else if mod_pow(i128::from(rhs), (p - 1) / 2, p_i) == 1 {
                let mut dummy = OpCounter::default();
                let y = tonelli_shanks_fp(rhs, p, &mut dummy).unwrap();
                ord += 2;
                pts.push((x, y));
                pts.push((x, p - y));
            }
        }
        let ap = (p as i64) + 1 - (ord as i64);
        let ap_mod = ap.rem_euclid(p as i64);
        if ap_mod == 0 || ap_mod == 1 || ap_mod == (p as i64 - 1) || !is_prime_u64(ord) {
            continue;
        }
        let disc = ap * ap - 4 * (p as i64);
        let d5 = disc.rem_euclid(5);
        let d7 = disc.rem_euclid(7);
        let j_lift_opt = if d5 == 1 || d5 == 4 {
            canonical_j_lift_phi5(j0, p_i)
        } else if d7 == 1 || d7 == 2 || d7 == 4 {
            // At p == 4 (mod 5) (e.g. p = 509), prime order n != 0 (mod 5) implies t != 0 (mod 5)
            // so t^2 - 4p == t^2 - 1 in {0, 3} (mod 5) never splits at ell = 5; use split ell = 7!
            canonical_j_lift_phi7(j0, p_i)
        } else {
            None
        };
        let Some((j_can, _cyc_len)) = j_lift_opt else {
            continue;
        };
        let Some((a_can, b_can)) =
            lift_weierstrass_to_j_can(i128::from(a0), i128::from(b0), j_can, p_i)
        else {
            continue;
        };
        seen_j.push(j0);
        out.push(OrdinaryPadicCurve {
            a0,
            n: ord,
            a_can,
            b_can,
            points: pts,
        });
    }
    out
}

/// Find an anomalous prime-order curve `#E(F_p) = p` (`a_p = 1`) over `F_p`.
fn find_anomalous_curve(p: u64, seed: u64) -> (u64, u64, AffineFp) {
    let mut rng = Rng64::new(seed ^ p.wrapping_mul(0x517C_C1B7));
    let p_i = i128::from(p);
    loop {
        let a0 = rng.range(1, p);
        let b0 = rng.range(1, p);
        if weierstrass_j_mod(i128::from(a0), i128::from(b0), p_i).is_none() {
            continue;
        }
        let mut ord = 1u64;
        let mut first_pt = None;
        for x in 0..p {
            let rhs = ((u128::from(x) * u128::from(x) % u128::from(p) * u128::from(x)
                + u128::from(a0) * u128::from(x)
                + u128::from(b0))
                % u128::from(p)) as u64;
            if rhs == 0 {
                ord += 1;
            } else if mod_pow(i128::from(rhs), (p - 1) / 2, p_i) == 1 {
                ord += 2;
                if first_pt.is_none() {
                    let mut dummy = OpCounter::default();
                    let y = tonelli_shanks_fp(rhs, p, &mut dummy).unwrap();
                    first_pt = Some(AffineFp::new(x, y));
                }
            }
        }
        if ord == p {
            if let Some(g) = first_pt {
                return (a0, b0, g);
            }
        }
    }
}

pub fn run_full_experiment() -> ExperimentResults {
    let t_start = Instant::now();

    let padic_primes = [101u64, 257, 509, 1009];
    let curves_per_prime = 8usize;
    let blind_trials_per_curve = 128usize;
    let ctrl_trials_per_prime = 200usize;

    let mut planted_total = 0usize;
    let mut planted_passed = 0usize;
    let mut eigenlift_kernel_zero_passed = 0usize;
    let mut anomalous_total = 0usize;
    let mut anomalous_passed = 0usize;
    let mut anomalous_canonical_zero_passed = 0usize;
    let mut torsor_bijection_p101_curves = 0usize;
    let mut torsor_bijection_p101_passed = 0usize;

    let mut padic_stream_cells = Vec::new();
    let mut padic_pooled_cells = Vec::new();

    for &p in &padic_primes {
        let p_i = i128::from(p);
        let p2_i = p_i * p_i;
        let p3_i = p2_i * p_i;
        let curves = select_ordinary_padic_curves(p, curves_per_prime, 0x2026_1222_5041_4449);

        // Exhaustive p-torsion torsor bijection check at p = 101:
        if p == 101 {
            for cv in &curves {
                torsor_bijection_p101_curves += 1;
                let (gx, gy) = cv.points[0];
                let (qx, qy) = cv.points[cv.points.len() / 2];
                let mut g_lift = hensel_lift_y_mod_p3(
                    i128::from(gx),
                    i128::from(gy),
                    cv.a_can,
                    cv.b_can,
                    p_i,
                );
                let t_gen = ProjPoint {
                    x: mod_norm(-p_i, p3_i),
                    y: 1,
                    z: 0,
                };
                if padic_psi_log(g_lift, cv.n, cv.a_can, cv.b_can, p_i) % p_i == 0 {
                    g_lift = rcb_add_mod(g_lift, t_gen, cv.a_can, cv.b_can, p3_i);
                }
                let psi_g = padic_psi_log(g_lift, cv.n, cv.a_can, cv.b_can, p_i) % p_i;
                let inv_psi_g = mod_inv(psi_g, p_i);
                let q0_lift = hensel_lift_y_mod_p3(
                    i128::from(qx),
                    i128::from(qy),
                    cv.a_can,
                    cv.b_can,
                    p_i,
                );
                let mut seen = vec![false; p as usize];
                for k in 0..p {
                    let kt = rcb_mul_mod(k, t_gen, cv.a_can, cv.b_can, p3_i);
                    let qk = rcb_add_mod(q0_lift, kt, cv.a_can, cv.b_can, p3_i);
                    let ratio = mod_mul(
                        padic_psi_log(qk, cv.n, cv.a_can, cv.b_can, p_i) % p_i,
                        inv_psi_g,
                        p_i,
                    ) as usize;
                    seen[ratio] = true;
                }
                if seen.into_iter().all(|b| b) {
                    torsor_bijection_p101_passed += 1;
                }
            }
        }

        // Control 1a: Planted eigenlift oracle & canonical n-torsion kernel vanishing
        for &(stream_seed, _sname) in &[
            (0x5041_4449_435F_4354u64, "A"),
            (0x5041_4449_435F_4355u64, "A_prime"),
        ] {
            let mut rng = Rng64::new(stream_seed ^ p);
            for trial in 0..ctrl_trials_per_prime {
                planted_total += 1;
                let cv = &curves[trial % curves.len()];
                let (gx, gy) = cv.points[rng.range(0, cv.points.len() as u64) as usize];
                let x_sec = rng.range(1, cv.n);
                let mut dummy = OpCounter::default();
                let g_fp = AffineFp::new(gx, gy);
                let q_fp = ec_mul_fp(x_sec, g_fp, cv.a0, p, &mut dummy);

                let g0 = hensel_lift_y_mod_p3(
                    i128::from(gx),
                    i128::from(gy),
                    cv.a_can,
                    cv.b_can,
                    p_i,
                );
                let q0 = hensel_lift_y_mod_p3(
                    i128::from(q_fp.x),
                    i128::from(q_fp.y),
                    cv.a_can,
                    cv.b_can,
                    p_i,
                );

                // Canonical n-torsion projection P_can = [((p^2)^{-1} mod n) * p^2] P0:
                let p2_mod_n = ((p * p) % cv.n) as i128;
                let u_proj = mod_inv(p2_mod_n, i128::from(cv.n)) as u64;
                let proj_scalar = u_proj * p * p;
                let g_can = rcb_mul_mod(proj_scalar, g0, cv.a_can, cv.b_can, p3_i);
                let q_can = rcb_mul_mod(proj_scalar, q0, cv.a_can, cv.b_can, p3_i);
                let psi_g_can = padic_psi_log(g_can, cv.n, cv.a_can, cv.b_can, p_i);
                let psi_q_can = padic_psi_log(q_can, cv.n, cv.a_can, cv.b_can, p_i);
                let xg_can = rcb_mul_mod(x_sec, g_can, cv.a_can, cv.b_can, p3_i);
                let same_proj = mod_mul(xg_can.x, q_can.z, p3_i) == mod_mul(q_can.x, xg_can.z, p3_i)
                    && mod_mul(xg_can.y, q_can.z, p3_i) == mod_mul(q_can.y, xg_can.z, p3_i);
                if psi_g_can == 0 && psi_q_can == 0 && same_proj {
                    eigenlift_kernel_zero_passed += 1;
                }

                // Planted coherent cyclic lift G_star = G_can + T_1, Q_star = [x_sec] G_star:
                let t_gen = ProjPoint {
                    x: mod_norm(-p_i, p3_i),
                    y: 1,
                    z: 0,
                };
                let g_star = rcb_add_mod(g_can, t_gen, cv.a_can, cv.b_can, p3_i);
                let q_star = rcb_mul_mod(x_sec, g_star, cv.a_can, cv.b_can, p3_i);
                let psi_gs = padic_psi_log(g_star, cv.n, cv.a_can, cv.b_can, p_i);
                let psi_qs = padic_psi_log(q_star, cv.n, cv.a_can, cv.b_can, p_i);
                if let Some(inv_gs) = mod_inv_opt(psi_gs, p2_i) {
                    let rec = mod_mul(psi_qs, inv_gs, p2_i) as u64;
                    if rec == x_sec {
                        planted_passed += 1;
                    }
                }
            }
        }

        // Control 1b: Anomalous n = p Smart / Satoh-Araki positive control
        let (a_anom, b_anom, g_anom) = find_anomalous_curve(p, 0x414E_4F4D_5F53_4D54);
        // Find which b1 in 0..p is the canonical lift mod p^2 where [p]G_tilde == O (mod p^2),
        // and pick a non-canonical lift b_noncan for Smart's attack:
        let mut can_b_mod_p2 = None;
        let mut noncan_b_mod_p2 = None;
        for b1 in 0..p {
            let b_try = i128::from(b_anom) + i128::from(b1) * p_i;
            let g_try = hensel_lift_y_mod_p3(
                i128::from(g_anom.x),
                i128::from(g_anom.y),
                i128::from(a_anom),
                b_try,
                p_i,
            );
            let pg = rcb_mul_mod(p, g_try, i128::from(a_anom), b_try, p2_i);
            let z_p2 = mod_mul(mod_norm(-pg.x, p2_i), mod_inv(pg.y, p2_i), p2_i);
            if z_p2 == 0 {
                can_b_mod_p2 = Some(b_try);
            } else if noncan_b_mod_p2.is_none() {
                noncan_b_mod_p2 = Some(b_try);
            }
        }
        let b_can_anom = can_b_mod_p2.expect("unique canonical lift mod p^2 exists for anomalous curve");
        let b_smart = noncan_b_mod_p2.expect("non-canonical lift mod p^2 exists for Smart attack");

        for &stream_seed in &[0x414E_4F4D_0001u64, 0x414E_4F4D_0002u64] {
            let mut rng = Rng64::new(stream_seed ^ p);
            for _ in 0..ctrl_trials_per_prime {
                anomalous_total += 1;
                let x_sec = rng.range(1, p);
                let mut dummy = OpCounter::default();
                let q_anom = ec_mul_fp(x_sec, g_anom, a_anom, p, &mut dummy);

                // Verify canonical lift mod p^2 kills [p] Q_tilde identically:
                let q_can_lift = hensel_lift_y_mod_p3(
                    i128::from(q_anom.x),
                    i128::from(q_anom.y),
                    i128::from(a_anom),
                    b_can_anom,
                    p_i,
                );
                let pq_can = rcb_mul_mod(p, q_can_lift, i128::from(a_anom), b_can_anom, p2_i);
                let z_can = mod_mul(mod_norm(-pq_can.x, p2_i), mod_inv(pq_can.y, p2_i), p2_i);
                if z_can == 0 {
                    anomalous_canonical_zero_passed += 1;
                }

                // Arbitrary blind coordinate lifts on b_smart recover x_sec in O(log^3 p):
                let g_sm = hensel_lift_y_mod_p3(
                    i128::from(g_anom.x),
                    i128::from(g_anom.y),
                    i128::from(a_anom),
                    b_smart,
                    p_i,
                );
                let q_sm = hensel_lift_y_mod_p3(
                    i128::from(q_anom.x),
                    i128::from(q_anom.y),
                    i128::from(a_anom),
                    b_smart,
                    p_i,
                );
                let pg_sm = rcb_mul_mod(p, g_sm, i128::from(a_anom), b_smart, p2_i);
                let pq_sm = rcb_mul_mod(p, q_sm, i128::from(a_anom), b_smart, p2_i);
                let log_g = (mod_mul(mod_norm(-pg_sm.x, p2_i), mod_inv(pg_sm.y, p2_i), p2_i) / p_i) % p_i;
                let log_q = (mod_mul(mod_norm(-pq_sm.x, p2_i), mod_inv(pq_sm.y, p2_i), p2_i) / p_i) % p_i;
                let rec = mod_mul(log_q, mod_inv(log_g, p_i), p_i) as u64;
                if rec == x_sec {
                    anomalous_passed += 1;
                }
            }
        }

        // Blind coordinate-only canonical lift rules across Stream A and Stream A'
        // Precompute psi(L(P)) mod p for every non-identity point on each curve for each rule:
        for rule in BlindLiftRule::ALL {
            let mut psi_caches: Vec<Vec<i128>> = Vec::with_capacity(curves.len());
            for cv in &curves {
                let mut cache = Vec::with_capacity(cv.points.len());
                for &(px, py) in &cv.points {
                    let lifted = apply_blind_lift(
                        rule,
                        i128::from(px),
                        i128::from(py),
                        cv.a_can,
                        cv.b_can,
                        p_i,
                    );
                    let psi_mod_p = padic_psi_log(lifted, cv.n, cv.a_can, cv.b_can, p_i) % p_i;
                    cache.push(psi_mod_p);
                }
                psi_caches.push(cache);
            }

            let mut stream_stats = Vec::with_capacity(2);
            let mut pooled_pairs: Vec<(usize, usize)> = Vec::new();
            let mut pooled_valid = 0usize;
            let mut pooled_hits = 0usize;

            for &(s_seed, s_name) in &[
                (0x5041_4449_435F_5341u64, "A"),
                (0x5041_4449_435F_4150u64, "A_prime"),
            ] {
                let mut rng = Rng64::new(
                    s_seed ^ p.wrapping_mul(0x1000_0003) ^ (rule as u64).wrapping_mul(0x9E37),
                );
                let mut n_trials = 0usize;
                let mut n_valid = 0usize;
                let mut hits = 0usize;
                let mut pairs: Vec<(usize, usize)> = Vec::new();

                for (c_idx, cv) in curves.iter().enumerate() {
                    // Build lookup from (x, y) -> point index via cyclic multiples of generator!
                    // Even simpler: pick G = cv.points[g_idx], x_sec in 1..n, compute Q = [x_sec]G, binary search in sorted points!
                    let mut sorted_pts: Vec<((u64, u64), usize)> = cv
                        .points
                        .iter()
                        .copied()
                        .enumerate()
                        .map(|(i, pt)| (pt, i))
                        .collect();
                    sorted_pts.sort_unstable_by_key(|&(pt, _)| pt);

                    for _ in 0..blind_trials_per_curve {
                        n_trials += 1;
                        let g_idx = rng.range(0, cv.points.len() as u64) as usize;
                        // Sample non-trivial blind ECDLP secret x in [2, n - 2] (excluding Q == G and Q == -G)
                        let x_sec = rng.range(2, cv.n - 1);
                        let mut dummy = OpCounter::default();
                        let g_fp = AffineFp::new(cv.points[g_idx].0, cv.points[g_idx].1);
                        let q_fp = ec_mul_fp(x_sec, g_fp, cv.a0, p, &mut dummy);
                        let q_pos = sorted_pts
                            .binary_search_by_key(&(q_fp.x, q_fp.y), |&(pt, _)| pt)
                            .expect("Q must lie in E(F_p)");
                        let q_idx = sorted_pts[q_pos].1;

                        let psi_g = psi_caches[c_idx][g_idx];
                        if psi_g == 0 {
                            continue;
                        }
                        let psi_q = psi_caches[c_idx][q_idx];
                        let x_est = mod_mul(psi_q, mod_inv(psi_g, p_i), p_i) as u64;
                        let x_mod_p = x_sec % p;
                        n_valid += 1;
                        if x_est == x_mod_p {
                            hits += 1;
                        }
                        pairs.push((x_est as usize, x_mod_p as usize));
                        pooled_pairs.push((x_est as usize, x_mod_p as usize));
                    }
                }

                let inv_p = 1.0 / (p as f64);
                let rate = if n_valid > 0 {
                    (hits as f64) / (n_valid as f64)
                } else {
                    0.0
                };
                let denom = ((n_valid as f64) * inv_p * (1.0 - inv_p)).sqrt();
                let z = if denom > 0.0 {
                    ((hits as f64) - (n_valid as f64) * inv_p) / denom
                } else {
                    0.0
                };

                // Permutation-corrected mutual information excess
                let mi_obs = discrete_mi_bits(&pairs, p as usize);
                let mut shuf_rng = Rng64::new(0xBEEF_1234 ^ s_seed ^ p);
                let mut ys: Vec<usize> = pairs.iter().map(|&(_, y)| y).collect();
                for i in (1..ys.len()).rev() {
                    let j = shuf_rng.range(0, (i + 1) as u64) as usize;
                    ys.swap(i, j);
                }
                let shuf_pairs: Vec<(usize, usize)> = pairs
                    .iter()
                    .zip(ys.iter())
                    .map(|(&(x, _), &y)| (x, y))
                    .collect();
                let delta_mi = mi_obs - discrete_mi_bits(&shuf_pairs, p as usize);

                pooled_valid += n_valid;
                pooled_hits += hits;
                stream_stats.push(z);

                padic_stream_cells.push(PadicRuleCellResult {
                    p,
                    rule: rule.slug(),
                    stream: s_name,
                    trials: n_trials,
                    valid_trials: n_valid,
                    collisions: hits,
                    collision_rate: rate,
                    expected_rate: inv_p,
                    z_sigma: z,
                    delta_mi_bits: delta_mi,
                });
            }

            let inv_p = 1.0 / (p as f64);
            let p_rate = (pooled_hits as f64) / (pooled_valid as f64);
            let p_den = ((pooled_valid as f64) * inv_p * (1.0 - inv_p)).sqrt();
            let p_sigma = ((pooled_hits as f64) - (pooled_valid as f64) * inv_p) / p_den;

            let mi_obs = discrete_mi_bits(&pooled_pairs, p as usize);
            let mut shuf_rng = Rng64::new(0xCAFE_9999 ^ p ^ (rule as u64));
            let mut ys: Vec<usize> = pooled_pairs.iter().map(|&(_, y)| y).collect();
            for i in (1..ys.len()).rev() {
                let j = shuf_rng.range(0, (i + 1) as u64) as usize;
                ys.swap(i, j);
            }
            let shuf_pairs: Vec<(usize, usize)> = pooled_pairs
                .iter()
                .zip(ys.iter())
                .map(|(&(x, _), &y)| (x, y))
                .collect();
            let p_delta_mi = mi_obs - discrete_mi_bits(&shuf_pairs, p as usize);

            let f1_cell = p_sigma > 3.0 && stream_stats[0] > 1.5 && stream_stats[1] > 1.5;
            padic_pooled_cells.push(PadicPooledRuleCell {
                p,
                rule: rule.slug(),
                valid_trials: pooled_valid,
                collisions: pooled_hits,
                collision_rate: p_rate,
                expected_rate: inv_p,
                z_sigma_a: stream_stats[0],
                z_sigma_ap: stream_stats[1],
                pooled_sigma: p_sigma,
                delta_mi_bits: p_delta_mi,
                falsifier_f1_cell: f1_cell,
            });
        }
    }

    // Check cross-prime pooled sigma per rule as well
    let mut max_rule_all_primes_sigma = f64::NEG_INFINITY;
    for rule in BlindLiftRule::ALL {
        let mut diff_sum = 0.0;
        let mut var_sum = 0.0;
        for c in padic_pooled_cells.iter().filter(|c| c.rule == rule.slug()) {
            let inv_p = c.expected_rate;
            diff_sum += (c.collisions as f64) - (c.valid_trials as f64) * inv_p;
            var_sum += (c.valid_trials as f64) * inv_p * (1.0 - inv_p);
        }
        let z_all = diff_sum / var_sum.sqrt();
        if z_all > max_rule_all_primes_sigma {
            max_rule_all_primes_sigma = z_all;
        }
    }

    let max_pooled_sigma = padic_pooled_cells
        .iter()
        .map(|c| c.pooled_sigma)
        .fold(f64::NEG_INFINITY, f64::max);
    let min_pooled_sigma = padic_pooled_cells
        .iter()
        .map(|c| c.pooled_sigma)
        .fold(f64::INFINITY, f64::min);
    let max_abs_delta_mi_bits = padic_pooled_cells
        .iter()
        .map(|c| c.delta_mi_bits.abs())
        .fold(0.0f64, f64::max);

    let falsifier_f1_fired = padic_pooled_cells.iter().any(|c| c.falsifier_f1_cell)
        || max_rule_all_primes_sigma > 3.0;

    // ========================================================================
    // Part 2: Small-|D| CM Hilbert-Class Canonical Q-Lift across 16..22 bits
    // ========================================================================
    let bits_ladder = [16u32, 18, 20, 22];
    let solves_per_stream = 8usize;
    let mut cm_cells = Vec::new();

    for spec in CM_HILBERT_MODELS {
        // Compute exact E_D(Q) multiples [1]P_0, [2]P_0, [3]P_0, [4]P_0, [8]P_0 over Q:
        let p1_q = Some((BigRat::from_i64(spec.gen_q.0), BigRat::from_i64(spec.gen_q.1)));
        let p2_q = ec_add_q(p1_q.as_ref(), p1_q.as_ref(), spec.a_q);
        let p3_q = ec_add_q(p2_q.as_ref(), p1_q.as_ref(), spec.a_q);
        let p4_q = ec_add_q(p2_q.as_ref(), p2_q.as_ref(), spec.a_q);
        let p8_q = ec_add_q(p4_q.as_ref(), p4_q.as_ref(), spec.a_q);
        let h1 = p1_q.as_ref().unwrap().0.naive_height_ln();
        let h2 = p2_q.as_ref().unwrap().0.naive_height_ln();
        let h3 = p3_q.as_ref().unwrap().0.naive_height_ln();
        let h4 = p4_q.as_ref().unwrap().0.naive_height_ln();
        let h8 = p8_q.as_ref().unwrap().0.naive_height_ln();
        let h_hat = h8 / 64.0;

        let q_box = enumerate_cm_q_box(spec, 64, 4);
        let curve_h_bits = (spec.a_q.unsigned_abs().max(spec.b_q.unsigned_abs()) as f64).log2();

        for &bits in &bits_ladder {
            let (p, n, trace_t, g) = find_cm_prime_cell(spec, bits);
            let a_fp = mod_norm(i128::from(spec.a_q), i128::from(p)) as u64;

            // Count distinct non-identity subgroup points produced by the pure E_D(Q) box mod p:
            let mut sub_xs = Vec::new();
            let mut dummy_ops = OpCounter::default();
            for &(u, w_num, v) in &q_box {
                if p.is_multiple_of(v as u64) {
                    continue;
                }
                let v_fp = v as u64;
                let v2 = fp_sqr(v_fp, p, &mut dummy_ops);
                let v3 = fp_mul(v2, v_fp, p, &mut dummy_ops);
                let inv_v3 = fp_inv(v3, p, &mut dummy_ops);
                let inv_v2 = fp_mul(inv_v3, v_fp, p, &mut dummy_ops);
                let pt = AffineFp::new(
                    fp_mul(
                        mod_norm(i128::from(u), i128::from(p)) as u64,
                        inv_v2,
                        p,
                        &mut dummy_ops,
                    ),
                    fp_mul(
                        mod_norm(i128::from(w_num), i128::from(p)) as u64,
                        inv_v3,
                        p,
                        &mut dummy_ops,
                    ),
                );
                let sub = if spec.min_cofactor == 1 {
                    pt
                } else {
                    ec_mul_fp(spec.min_cofactor, pt, a_fp, p, &mut dummy_ops)
                };
                if !sub.inf && !sub_xs.contains(&sub.x) {
                    sub_xs.push(sub.x);
                }
            }
            let q_box_sub_pts = sub_xs.len();
            // Each distinct non-2-torsion x gives +-P (2 points) in the odd-prime-order subgroup
            let q_box_smooth_prob = ((2 * q_box_sub_pts) as f64) / (n as f64);
            // Required canonical height in rank-1 E_D(Q) span to cover sqrt(n) multiples: (sqrt(n)/2)^2 * h_hat = (n/4)*h_hat
            let req_sqrt_n_h = ((n as f64) / 4.0) * h_hat;

            let mut cm_ver = 0usize;
            let mut rho_ver = 0usize;
            let mut cm_ops_sum = 0u64;
            let mut rho_ops_sum = 0u64;
            let mut cm_wall_sum = 0u64;
            let mut rho_wall_sum = 0u64;
            let mut total_solves = 0usize;

            for &(s_seed, idx_tag) in &[
                (0x434D_4849_4C42_5F41u64, 1u64),
                (0x434D_4849_4C42_5F42u64, 2u64),
            ] {
                let mut t_rng = Rng64::new(
                    s_seed
                        ^ spec.disc.wrapping_mul(0x9E37_79B9)
                        ^ u64::from(bits).wrapping_mul(0x517C_C1B7),
                );
                for s_idx in 0..solves_per_stream {
                    total_solves += 1;
                    let x_true = t_rng.range(1, n);
                    let mut gen_ops = OpCounter::default();
                    let q_target = ec_mul_fp(x_true, g, a_fp, p, &mut gen_ops);

                    let solve_seed =
                        0x5248_4F5F_4359_4346 ^ (idx_tag << 32) ^ (s_idx as u64) ^ p;
                    let cm_res = solve_cm_qlift_dlp(spec, p, n, g, q_target, &q_box, solve_seed);
                    let rho_res =
                        solve_cyclefree_pollard_rho(a_fp, p, n, g, q_target, solve_seed ^ 0xA5A5);

                    if cm_res.verified && cm_res.x_recovered == x_true {
                        cm_ver += 1;
                    }
                    if rho_res.verified && rho_res.x_recovered == x_true {
                        rho_ver += 1;
                    }
                    cm_ops_sum += cm_res.ops30;
                    rho_ops_sum += rho_res.ops30;
                    cm_wall_sum += cm_res.wall_ns;
                    rho_wall_sum += rho_res.wall_ns;
                }
            }

            let cm_mean_ops30 = (cm_ops_sum as f64) / (total_solves as f64);
            let rho_mean_ops30 = (rho_ops_sum as f64) / (total_solves as f64);
            let cm_mean_wall_ns = (cm_wall_sum as f64) / (total_solves as f64);
            let rho_mean_wall_ns = (rho_wall_sum as f64) / (total_solves as f64);
            let ops_ratio = cm_mean_ops30 / rho_mean_ops30;
            let wall_ratio = cm_mean_wall_ns / rho_mean_wall_ns;
            let f2_cell = bits >= 20
                && cm_ver == total_solves
                && cm_mean_ops30 < rho_mean_ops30
                && cm_mean_wall_ns < rho_mean_wall_ns;

            cm_cells.push(CmCellResult {
                disc: spec.disc,
                j_inv: spec.j_inv,
                bits,
                p,
                cofactor: spec.min_cofactor,
                n,
                trace_t,
                curve_height_bits: curve_h_bits,
                q_gen_h1_ln: h1,
                q_gen_h2_ln: h2,
                q_gen_h3_ln: h3,
                q_gen_h4_ln: h4,
                canonical_h_hat_ln: h_hat,
                req_sqrt_n_point_height_ln: req_sqrt_n_h,
                q_box_total_pts: q_box.len(),
                q_box_subgroup_pts: q_box_sub_pts,
                q_box_smooth_prob,
                solves_pooled: total_solves,
                cm_verified: cm_ver,
                rho_verified: rho_ver,
                cm_mean_ops30,
                rho_mean_ops30,
                ops30_ratio_vs_rho: ops_ratio,
                cm_mean_wall_ns,
                rho_mean_wall_ns,
                wall_ratio_vs_rho: wall_ratio,
                falsifier_f2_cell: f2_cell,
            });
        }
    }

    let cm_all_verified = cm_cells
        .iter()
        .all(|c| c.cm_verified == c.solves_pooled && c.rho_verified == c.solves_pooled);

    // Within-discriminant OLS slopes vs log2(p) and ln(p) across 16..22 bits:
    let mut curve_h_slopes = Vec::new();
    let mut smooth_slopes = Vec::new();
    let mut cm_ops_slopes = Vec::new();
    let mut rho_ops_slopes = Vec::new();
    for spec in CM_HILBERT_MODELS {
        let d_cells: Vec<&CmCellResult> =
            cm_cells.iter().filter(|c| c.disc == spec.disc).collect();
        let d_log2_p: Vec<f64> = d_cells.iter().map(|c| (c.p as f64).log2()).collect();
        let d_ch: Vec<f64> = d_cells.iter().map(|c| c.curve_height_bits).collect();
        curve_h_slopes.push(ols_slope(&d_log2_p, &d_ch));

        if d_cells.iter().all(|c| c.q_box_smooth_prob > 0.0) {
            let d_ln_p: Vec<f64> = d_cells.iter().map(|c| (c.p as f64).ln()).collect();
            let d_ln_sm: Vec<f64> = d_cells.iter().map(|c| c.q_box_smooth_prob.ln()).collect();
            smooth_slopes.push(ols_slope(&d_ln_p, &d_ln_sm));
        }

        let d_ln_n: Vec<f64> = d_cells.iter().map(|c| (c.n as f64).ln()).collect();
        let d_cm_ops: Vec<f64> = d_cells.iter().map(|c| c.cm_mean_ops30.ln()).collect();
        let d_rho_ops: Vec<f64> = d_cells.iter().map(|c| c.rho_mean_ops30.ln()).collect();
        cm_ops_slopes.push(ols_slope(&d_ln_n, &d_cm_ops));
        rho_ops_slopes.push(ols_slope(&d_ln_n, &d_rho_ops));
    }
    let cm_curve_height_slope =
        curve_h_slopes.iter().sum::<f64>() / (curve_h_slopes.len() as f64);
    let cm_qbox_smooth_slope =
        smooth_slopes.iter().sum::<f64>() / (smooth_slopes.len() as f64);
    let cm_ops30_slope = cm_ops_slopes.iter().sum::<f64>() / (cm_ops_slopes.len() as f64);
    let rho_ops30_slope = rho_ops_slopes.iter().sum::<f64>() / (rho_ops_slopes.len() as f64);

    let cm_min_ops30_ratio_20_22 = cm_cells
        .iter()
        .filter(|c| c.bits >= 20)
        .map(|c| c.ops30_ratio_vs_rho)
        .fold(f64::INFINITY, f64::min);
    let cm_min_wall_ratio_20_22 = cm_cells
        .iter()
        .filter(|c| c.bits >= 20)
        .map(|c| c.wall_ratio_vs_rho)
        .fold(f64::INFINITY, f64::min);

    let falsifier_f2_fired = cm_cells.iter().any(|c| c.falsifier_f2_cell);
    let falsifier_fired = falsifier_f1_fired || falsifier_f2_fired;

    let controls_all_passed = planted_passed == planted_total
        && eigenlift_kernel_zero_passed == planted_total
        && anomalous_passed == anomalous_total
        && anomalous_canonical_zero_passed == anomalous_total
        && torsor_bijection_p101_passed == torsor_bijection_p101_curves;

    let verdict = if !controls_all_passed || !cm_all_verified {
        "INVALID_CONTROL_FAILURE"
    } else if falsifier_fired {
        "FALSIFIER_FIRED_OPEN_LEAD"
    } else {
        "OBSTRUCTION_CONFIRMED"
    };

    ExperimentResults {
        experiment_id: "PADIC-CANONICAL-CM-LIFT-20261222",
        total_wall_s: t_start.elapsed().as_secs_f64(),
        controls_all_passed,
        planted_total,
        planted_passed,
        eigenlift_kernel_zero_passed,
        anomalous_total,
        anomalous_passed,
        anomalous_canonical_zero_passed,
        torsor_bijection_p101_curves,
        torsor_bijection_p101_passed,
        padic_stream_cells,
        padic_pooled_cells,
        max_pooled_sigma,
        min_pooled_sigma,
        max_abs_delta_mi_bits,
        cm_cells,
        cm_all_verified,
        cm_curve_height_slope,
        cm_qbox_smooth_slope,
        cm_ops30_slope,
        rho_ops30_slope,
        cm_min_ops30_ratio_20_22,
        cm_min_wall_ratio_20_22,
        falsifier_f1_fired,
        falsifier_f2_fired,
        falsifier_fired,
        verdict,
    }
}

pub fn format_results_json(res: &ExperimentResults) -> String {
    let mut s = String::with_capacity(32_768);
    s.push_str("{\n");
    s.push_str(&format!("  \"experiment_id\": \"{}\",\n", res.experiment_id));
    s.push_str(&format!("  \"verdict\": \"{}\",\n", res.verdict));
    s.push_str(&format!("  \"falsifier_fired\": {},\n", res.falsifier_fired));
    s.push_str(&format!("  \"falsifier_f1_fired\": {},\n", res.falsifier_f1_fired));
    s.push_str(&format!("  \"falsifier_f2_fired\": {},\n", res.falsifier_f2_fired));
    s.push_str(&format!("  \"controls_all_passed\": {},\n", res.controls_all_passed));
    s.push_str(&format!("  \"total_wall_s\": {:.6},\n", res.total_wall_s));

    let planted_rate = (res.planted_passed as f64) / (res.planted_total as f64);
    let anom_rate = (res.anomalous_passed as f64) / (res.anomalous_total as f64);

    s.push_str("  \"padic_summary\": {\n");
    s.push_str(&format!("    \"planted_total\": {},\n", res.planted_total));
    s.push_str(&format!("    \"planted_passed\": {},\n", res.planted_passed));
    s.push_str(&format!("    \"planted_recovery_rate\": {:.6},\n", planted_rate));
    s.push_str(&format!(
        "    \"eigenlift_kernel_zero_passed\": {},\n",
        res.eigenlift_kernel_zero_passed
    ));
    s.push_str(&format!("    \"anomalous_total\": {},\n", res.anomalous_total));
    s.push_str(&format!("    \"anomalous_passed\": {},\n", res.anomalous_passed));
    s.push_str(&format!("    \"anomalous_recovery_rate\": {:.6},\n", anom_rate));
    s.push_str(&format!(
        "    \"anomalous_canonical_zero_passed\": {},\n",
        res.anomalous_canonical_zero_passed
    ));
    s.push_str(&format!(
        "    \"torsor_bijection_p101_curves\": {},\n",
        res.torsor_bijection_p101_curves
    ));
    s.push_str(&format!(
        "    \"torsor_bijection_p101_passed\": {},\n",
        res.torsor_bijection_p101_passed
    ));
    s.push_str(&format!("    \"max_pooled_sigma\": {:.6},\n", res.max_pooled_sigma));
    s.push_str(&format!("    \"min_pooled_sigma\": {:.6},\n", res.min_pooled_sigma));
    s.push_str(&format!(
        "    \"max_abs_delta_mi_bits\": {:.6}\n",
        res.max_abs_delta_mi_bits
    ));
    s.push_str("  },\n");

    s.push_str("  \"padic_pooled_cells\": [\n");
    for (idx, c) in res.padic_pooled_cells.iter().enumerate() {
        let comma = if idx + 1 < res.padic_pooled_cells.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"rule\": \"{}\", \"valid_trials\": {}, \"collisions\": {}, \"collision_rate\": {:.6}, \"expected_rate\": {:.6}, \"z_sigma_a\": {:.4}, \"z_sigma_ap\": {:.4}, \"pooled_sigma\": {:.4}, \"delta_mi_bits\": {:.6}, \"falsifier_f1_cell\": {}}}{}\n",
            c.p,
            c.rule,
            c.valid_trials,
            c.collisions,
            c.collision_rate,
            c.expected_rate,
            c.z_sigma_a,
            c.z_sigma_ap,
            c.pooled_sigma,
            c.delta_mi_bits,
            c.falsifier_f1_cell,
            comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"padic_stream_cells\": [\n");
    for (idx, c) in res.padic_stream_cells.iter().enumerate() {
        let comma = if idx + 1 < res.padic_stream_cells.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"rule\": \"{}\", \"stream\": \"{}\", \"trials\": {}, \"valid_trials\": {}, \"collisions\": {}, \"collision_rate\": {:.6}, \"expected_rate\": {:.6}, \"z_sigma\": {:.4}, \"delta_mi_bits\": {:.6}}}{}\n",
            c.p,
            c.rule,
            c.stream,
            c.trials,
            c.valid_trials,
            c.collisions,
            c.collision_rate,
            c.expected_rate,
            c.z_sigma,
            c.delta_mi_bits,
            comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"cm_summary\": {\n");
    s.push_str(&format!("    \"all_verified\": {},\n", res.cm_all_verified));
    s.push_str(&format!(
        "    \"curve_height_slope\": {:.6},\n",
        res.cm_curve_height_slope
    ));
    s.push_str(&format!(
        "    \"qbox_smooth_slope\": {:.6},\n",
        res.cm_qbox_smooth_slope
    ));
    s.push_str(&format!("    \"cm_ops30_slope\": {:.6},\n", res.cm_ops30_slope));
    s.push_str(&format!("    \"rho_ops30_slope\": {:.6},\n", res.rho_ops30_slope));
    s.push_str(&format!(
        "    \"min_ops30_ratio_20_22\": {:.6},\n",
        res.cm_min_ops30_ratio_20_22
    ));
    s.push_str(&format!(
        "    \"min_wall_ratio_20_22\": {:.6}\n",
        res.cm_min_wall_ratio_20_22
    ));
    s.push_str("  },\n");

    s.push_str("  \"cm_cells\": [\n");
    for (idx, c) in res.cm_cells.iter().enumerate() {
        let comma = if idx + 1 < res.cm_cells.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"disc\": {}, \"j_inv\": {}, \"bits\": {}, \"p\": {}, \"cofactor\": {}, \"n\": {}, \"trace_t\": {}, \"curve_height_bits\": {:.4}, \"q_gen_h1_ln\": {:.4}, \"q_gen_h2_ln\": {:.4}, \"q_gen_h3_ln\": {:.4}, \"q_gen_h4_ln\": {:.4}, \"canonical_h_hat_ln\": {:.4}, \"req_sqrt_n_point_height_ln\": {:.2}, \"q_box_total_pts\": {}, \"q_box_subgroup_pts\": {}, \"q_box_smooth_prob\": {:.8}, \"solves_pooled\": {}, \"cm_verified\": {}, \"rho_verified\": {}, \"cm_mean_ops30\": {:.2}, \"rho_mean_ops30\": {:.2}, \"ops30_ratio_vs_rho\": {:.4}, \"cm_mean_wall_ns\": {:.1}, \"rho_mean_wall_ns\": {:.1}, \"wall_ratio_vs_rho\": {:.4}, \"falsifier_f2_cell\": {}}}{}\n",
            c.disc,
            c.j_inv,
            c.bits,
            c.p,
            c.cofactor,
            c.n,
            c.trace_t,
            c.curve_height_bits,
            c.q_gen_h1_ln,
            c.q_gen_h2_ln,
            c.q_gen_h3_ln,
            c.q_gen_h4_ln,
            c.canonical_h_hat_ln,
            c.req_sqrt_n_point_height_ln,
            c.q_box_total_pts,
            c.q_box_subgroup_pts,
            c.q_box_smooth_prob,
            c.solves_pooled,
            c.cm_verified,
            c.rho_verified,
            c.cm_mean_ops30,
            c.rho_mean_ops30,
            c.ops30_ratio_vs_rho,
            c.cm_mean_wall_ns,
            c.rho_mean_wall_ns,
            c.wall_ratio_vs_rho,
            c.falsifier_f2_cell,
            comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_modular_polynomials_annihilate_cm_j_invariants() {
        let m = 1_000_000_007i128 * 1_000_000_009i128;
        let phi2 = DenseModPoly::from_symm(3, PHI2_SYMM_TERMS, m);
        let phi3 = DenseModPoly::from_symm(4, PHI3_SYMM_TERMS, m);
        let phi5 = DenseModPoly::from_symm(6, PHI5_SYMM_TERMS, m);

        // D=7 (j=-3375) has 2 split in Q(sqrt(-7)) -> Phi_2(-3375, -3375) == 0
        assert_eq!(phi2.eval_with_partials(-3375, -3375).0, 0);
        // D=8 (j=8000) has 3 split in Q(sqrt(-8)) -> Phi_3(8000, 8000) == 0
        assert_eq!(phi3.eval_with_partials(8000, 8000).0, 0);
        // D=11 (j=-32768) and D=19 (j=-884736) have 5 split -> Phi_5(j, j) == 0; D=19 also has 7 split -> Phi_7(j, j) == 0
        let phi7 = DenseModPoly::from_symm(8, PHI7_SYMM_TERMS, m);
        assert_eq!(phi5.eval_with_partials(-32768, -32768).0, 0);
        assert_eq!(phi5.eval_with_partials(-884736, -884736).0, 0);
        assert_eq!(phi7.eval_with_partials(-884736, -884736).0, 0);
        // Verify p = 509 (p == 4 mod 5) curve selection succeeds via Phi_7
        let c509 = select_ordinary_padic_curves(509, 2, 0x2026_1222_5041_4449);
        assert_eq!(c509.len(), 2);
    }

    #[test]
    fn test_phi5_canonical_lift_reproduces_exact_cm_j_mod_p3() {
        // CM discriminant D = -31 has class number h(-31) = 3 and 5 splits in Q(sqrt(-31)).
        // Exact Hilbert class polynomial:
        // H_{-31}(X) = X^3 + 39491307 X^2 - 58682638134 X + 1566028350940383.
        // At p = 131 (4 * 131 = 20^2 + 31 * 2^2), H_{-31} splits completely in Z_131,
        // and canonical_j_lift_phi5 lifts each mod-p root to an exact root of H_{-31}(X) == 0 (mod 131^3).
        let p = 131i128;
        let p3 = p * p * p;
        let eval_h31 = |x: i128, m: i128| -> i128 {
            let x = mod_norm(x, m);
            let x2 = mod_mul(x, x, m);
            let x3 = mod_mul(x2, x, m);
            let c2 = mod_norm(39_491_307, m);
            let c1 = mod_norm(-58_682_638_134, m);
            let c0 = mod_norm(1_566_028_350_940_383, m);
            mod_norm(x3 + mod_mul(c2, x2, m) + mod_mul(c1, x, m) + c0, m)
        };
        let mut roots_p = Vec::new();
        for x in 0..p {
            if eval_h31(x, p) == 0 {
                roots_p.push(x);
            }
        }
        assert_eq!(roots_p.len(), 3);
        for j0 in roots_p {
            let (j_can, cyc) =
                canonical_j_lift_phi5(j0, p).expect("Phi_5 crater cycle of length 3 must lift");
            assert_eq!(cyc, 3);
            assert_eq!(eval_h31(j_can, p3), 0);
        }
    }

    #[test]
    fn test_rcb_projective_formal_group_homomorphism_and_torsor() {
        let p = 101u64;
        let p_i = i128::from(p);
        let p2_i = p_i * p_i;
        let p3_i = p2_i * p_i;
        let curves = select_ordinary_padic_curves(p, 1, 0x1234_5678);
        let cv = &curves[0];
        let (gx, gy) = cv.points[0];
        let g_lift = hensel_lift_y_mod_p3(i128::from(gx), i128::from(gy), cv.a_can, cv.b_can, p_i);
        let q_lift = rcb_mul_mod(41, g_lift, cv.a_can, cv.b_can, p3_i);

        let psi_g = padic_psi_log(g_lift, cv.n, cv.a_can, cv.b_can, p_i);
        let psi_q = padic_psi_log(q_lift, cv.n, cv.a_can, cv.b_can, p_i);
        assert_eq!(psi_q, mod_mul(41, psi_g, p2_i));

        let t_gen = ProjPoint {
            x: mod_norm(-p_i, p3_i),
            y: 1,
            z: 0,
        };
        assert_eq!(
            padic_psi_log(t_gen, cv.n, cv.a_can, cv.b_can, p_i),
            (cv.n as i128) % p2_i
        );
    }

    #[test]
    fn test_cm_q_height_growth_and_blind_solvers_16bit() {
        for spec in CM_HILBERT_MODELS {
            // Exact j-invariant check over i128
            let a = i128::from(spec.a_q);
            let b = i128::from(spec.b_q);
            let disc = 4 * a * a * a + 27 * b * b;
            assert_ne!(disc, 0);
            assert_eq!(1728 * 4 * a * a * a, i128::from(spec.j_inv) * disc);

            // Quadratic canonical height check on [1]P0, [2]P0, [4]P0, [8]P0
            let p1 = Some((BigRat::from_i64(spec.gen_q.0), BigRat::from_i64(spec.gen_q.1)));
            let p2 = ec_add_q(p1.as_ref(), p1.as_ref(), spec.a_q);
            let p4 = ec_add_q(p2.as_ref(), p2.as_ref(), spec.a_q);
            let p8 = ec_add_q(p4.as_ref(), p4.as_ref(), spec.a_q);
            let h1 = p1.as_ref().unwrap().0.naive_height_ln();
            let h4 = p4.as_ref().unwrap().0.naive_height_ln();
            let h8 = p8.as_ref().unwrap().0.naive_height_ln();
            assert!(h8 > 3.0 * h4 && h4 > h1 + 1.0);

            // Cold blind DLP verification at 16 bits against cyclefree_pollard_rho
            let q_box = enumerate_cm_q_box(spec, 64, 4);
            let (p, n, _t, g) = find_cm_prime_cell(spec, 16);
            let a_fp = mod_norm(i128::from(spec.a_q), i128::from(p)) as u64;
            let mut ops = OpCounter::default();
            let x_true = n / 3 + 7;
            let q = ec_mul_fp(x_true, g, a_fp, p, &mut ops);

            let r_cm = solve_cm_qlift_dlp(spec, p, n, g, q, &q_box, 0x7777);
            let r_rho = solve_cyclefree_pollard_rho(a_fp, p, n, g, q, 0x8888);
            assert!(r_cm.verified && r_cm.x_recovered == x_true);
            assert!(r_rho.verified && r_rho.x_recovered == x_true);
        }
    }
}
