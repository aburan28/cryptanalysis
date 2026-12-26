//! Panel 1 (Positive Control A):
//! Live Dinur-Shamir Cube Attack & Knudsen-Wagner Higher-Order Differential
//! key recovery over F_p polynomials (48 instances across 16 primes 12..20b,
//! degrees d in {2,3,4,5}) and F_2 Boolean maps (24 instances, degrees 3 & 4).

use crate::prng::{add_mod, gen_prime_bits, inv_mod, mul_mod, ols_slope_r2, sub_mod, SplitMix64};

/// Evaluate P(k) = sum_{j=0}^d coeffs[j] * k^j mod p using Horner's rule.
pub fn eval_poly_mod(coeffs: &[u64], k: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = add_mod(mul_mod(acc, k, p), c, p);
    }
    acc
}

/// Exact F_p r-th higher-order difference / cube sum:
/// Delta^r_{h_1,...,h_r} f(k) = sum_{v in {0,1}^r} (-1)^{r - |v|} f(k + sum v_i h_i) mod p.
/// Returns (cube_sum, evaluation_count).
pub fn fp_cube_sum<F>(mut eval: F, k: u64, shifts: &[u64], p: u64) -> (u64, u64)
where
    F: FnMut(u64) -> u64,
{
    let r = shifts.len();
    let total = 1usize << r;
    let mut acc = 0u64;
    for mask in 0..total {
        let mut x = k % p;
        let mut weight = 0usize;
        for (i, &h) in shifts.iter().enumerate() {
            if (mask >> i) & 1 == 1 {
                x = add_mod(x, h, p);
                weight += 1;
            }
        }
        let val = eval(x);
        if (r - weight).is_multiple_of(2) {
            acc = add_mod(acc, val, p);
        } else {
            acc = sub_mod(acc, val, p);
        }
    }
    (acc, total as u64)
}

#[derive(Clone, Debug)]
pub struct FpPolyRow {
    pub prime_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub deg: usize,
    pub zero_sum_passed: bool,
    pub zero_sum_checks: usize,
    pub superpoly_c1_matches_theory: bool,
    pub key_recovered: bool,
    pub online_evals: u64,
    pub total_evals: u64,
}

#[derive(Clone, Debug)]
pub struct F2CubeRow {
    pub instance_idx: usize,
    pub key_bits: usize,
    pub deg: usize,
    pub linearity_checks_passed: bool,
    pub zero_sum_passed: bool,
    pub key_recovered: bool,
    pub online_evals: u64,
    pub total_evals: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub fp_rows: Vec<FpPolyRow>,
    pub fp_total: usize,
    pub fp_zero_sum_verified: usize,
    pub fp_zero_sum_checks_total: usize,
    pub fp_zero_sum_exceptions: usize,
    pub fp_key_recovered: usize,
    pub fp_ols_by_deg: Vec<(usize, f64)>,
    pub fp_ols_within_deg_mean: f64,
    pub fp_ols_pooled: f64,
    pub f2_rows: Vec<F2CubeRow>,
    pub f2_total: usize,
    pub f2_key_recovered: usize,
    pub f2_zero_sum_verified: usize,
}

fn factorial_mod(d: usize, p: u64) -> u64 {
    let mut acc = 1u64;
    for i in 2..=(d as u64) {
        acc = mul_mod(acc, i, p);
    }
    acc
}

/// Generate a random invertible n x n binary matrix M (n <= 16) stored as row bitmasks.
fn gen_invertible_f2_matrix(rng: &mut SplitMix64, n: usize) -> Vec<u32> {
    let mut l = vec![0u32; n];
    let mut u = vec![0u32; n];
    for i in 0..n {
        l[i] = 1u32 << i;
        for j in 0..i {
            if rng.next_u64() & 1 == 1 {
                l[i] |= 1u32 << j;
            }
        }
        u[i] = 1u32 << i;
        for j in (i + 1)..n {
            if rng.next_u64() & 1 == 1 {
                u[i] |= 1u32 << j;
            }
        }
    }
    // Multiply M = L * U over F_2
    let mut m = vec![0u32; n];
    for i in 0..n {
        let mut row = 0u32;
        for (k, &uk) in u.iter().enumerate().take(n) {
            if (l[i] >> k) & 1 == 1 {
                row ^= uk;
            }
        }
        m[i] = row;
    }
    // Random Fisher-Yates row permutation
    for i in (1..n).rev() {
        let j = rng.gen_range((i + 1) as u64) as usize;
        m.swap(i, j);
    }
    m
}

/// Solve M * x = rhs over F_2 by Gaussian elimination (n <= 16).
pub fn solve_f2_linear(mat: &[u32], rhs: u32, n: usize) -> Option<u32> {
    let mut rows: Vec<(u32, u8)> = mat
        .iter()
        .enumerate()
        .map(|(i, &r)| (r, ((rhs >> i) & 1) as u8))
        .collect();
    let mut pivot_cols = Vec::with_capacity(n);
    for (pivot_row, col) in (0..n).enumerate() {
        let mut found = None;
        for (r, &(bits, _)) in rows.iter().enumerate().skip(pivot_row) {
            if (bits >> col) & 1 == 1 {
                found = Some(r);
                break;
            }
        }
        let r = found?;
        rows.swap(pivot_row, r);
        let piv = rows[pivot_row];
        for (i, row) in rows.iter_mut().enumerate() {
            if i != pivot_row && ((row.0 >> col) & 1 == 1) {
                row.0 ^= piv.0;
                row.1 ^= piv.1;
            }
        }
        pivot_cols.push(col);
    }
    let mut x = 0u32;
    for (r, &col) in pivot_cols.iter().enumerate() {
        if rows[r].1 == 1 {
            x |= 1u32 << col;
        }
    }
    Some(x)
}

/// Enumerate all subsets of {0..m-1} of exact size r as u16 bitmasks.
fn combinations_masks(m: usize, r: usize) -> Vec<u16> {
    let mut out = Vec::new();
    for mask in 0u16..(1u16 << m) {
        if mask.count_ones() as usize == r {
            out.push(mask);
        }
    }
    out
}

/// Black-box F_2 Boolean polynomial of exact degree d in (v, k):
/// g(v, k) = XOR_{j=0}^{n-1} (prod_{i in I_j} v_i) * (c_j ^ <M_j, k>)
///           ^ noise_lower_v(v, k) ^ noise_noncube_maxterm(v, k)
struct BooleanCubePoly {
    cubes: Vec<u16>,
    superpoly_rows: Vec<u32>,
    superpoly_consts: Vec<u8>,
    noise_terms: Vec<(u16, u32)>, // (v_mask, k_mask): monomial v^{v_mask} * k^{k_mask}
}

impl BooleanCubePoly {
    fn eval(&self, v: u16, k: u32) -> u8 {
        let mut acc = 0u8;
        for ((&cm, &mrow), &c0) in self
            .cubes
            .iter()
            .zip(self.superpoly_rows.iter())
            .zip(self.superpoly_consts.iter())
        {
            if (v & cm) == cm {
                let lin = ((mrow & k).count_ones() as u8 & 1) ^ c0;
                acc ^= lin;
            }
        }
        for &(vm, km) in &self.noise_terms {
            if (v & vm) == vm && (k & km) == km {
                acc ^= 1;
            }
        }
        acc
    }

    /// Evaluate Boolean XOR cube sum over all assignments to bits in `cube_mask`
    /// (with all other IV bits set to 0).
    fn cube_sum(&self, cube_mask: u16, k: u32) -> (u8, u64) {
        let bits: Vec<usize> = (0..16).filter(|&b| (cube_mask >> b) & 1 == 1).collect();
        let count = 1usize << bits.len();
        let mut acc = 0u8;
        for idx in 0..count {
            let mut v = 0u16;
            for (pos, &bit) in bits.iter().enumerate() {
                if (idx >> pos) & 1 == 1 {
                    v |= 1u16 << bit;
                }
            }
            acc ^= self.eval(v, k);
        }
        (acc, count as u64)
    }
}

pub fn run_panel1(seed_fp: u64, seed_f2: u64) -> Panel1Result {
    let mut rng_fp = SplitMix64::new(seed_fp);
    let prime_bits: [u32; 16] = [12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 20];
    // Symmetric balanced assignment of 3 degrees per prime (12 each of d=2,3,4,5)
    // ordered symmetrically across low/high bit-sizes so mean degree is flat in log2(p).
    let deg_triples: [[usize; 3]; 16] = [
        [2, 3, 5],
        [2, 4, 5],
        [2, 3, 4],
        [3, 4, 5],
        [2, 3, 5],
        [2, 4, 5],
        [2, 3, 4],
        [3, 4, 5],
        [3, 4, 5],
        [2, 3, 4],
        [2, 4, 5],
        [2, 3, 5],
        [3, 4, 5],
        [2, 3, 4],
        [2, 4, 5],
        [2, 3, 5],
    ];

    let mut used_primes = Vec::new();
    let mut fp_rows = Vec::with_capacity(48);
    let mut fp_zero_sum_verified = 0usize;
    let mut fp_zero_sum_checks_total = 0usize;
    let mut fp_zero_sum_exceptions = 0usize;
    let mut fp_key_recovered = 0usize;

    for (prime_idx, (&bits, &triples)) in prime_bits.iter().zip(deg_triples.iter()).enumerate() {
        let p = gen_prime_bits(&mut rng_fp, bits, &used_primes);
        used_primes.push(p);

        for &deg in &triples {
            let mut coeffs = Vec::with_capacity(deg + 1);
            for j in 0..=deg {
                if j == deg {
                    coeffs.push(rng_fp.gen_range_inclusive(1, p - 1));
                } else {
                    coeffs.push(rng_fp.gen_range(p));
                }
            }
            let secret_k = rng_fp.gen_range_inclusive(1, p - 1);

            // 1. Knudsen-Wagner (d+1)-th difference zero-sum verification (4 shift tuples)
            let mut zero_ok = true;
            for _ in 0..4 {
                let shifts: Vec<u64> = (0..=deg)
                    .map(|_| rng_fp.gen_range_inclusive(1, p - 1))
                    .collect();
                let probe_k = rng_fp.gen_range(p);
                let (s, _) = fp_cube_sum(|x| eval_poly_mod(&coeffs, x, p), probe_k, &shifts, p);
                fp_zero_sum_checks_total += 1;
                if s != 0 {
                    zero_ok = false;
                    fp_zero_sum_exceptions += 1;
                }
            }
            if zero_ok {
                fp_zero_sum_verified += 1;
            }

            // 2. Dinur-Shamir (d-1)-th superpoly linear key recovery in O(2^d)
            let shifts_dm1: Vec<u64> = (0..(deg - 1))
                .map(|_| rng_fp.gen_range_inclusive(1, p - 1))
                .collect();
            let (c0, ev0) = fp_cube_sum(|x| eval_poly_mod(&coeffs, x, p), 0, &shifts_dm1, p);
            let (s1, ev1) = fp_cube_sum(|x| eval_poly_mod(&coeffs, x, p), 1, &shifts_dm1, p);
            let c1 = sub_mod(s1, c0, p);

            // Cross-check exact closed form c1 == d! * a_d * prod(h_i) mod p
            let mut prod_h = 1u64;
            for &h in &shifts_dm1 {
                prod_h = mul_mod(prod_h, h, p);
            }
            let c1_theory = mul_mod(mul_mod(factorial_mod(deg, p), coeffs[deg], p), prod_h, p);
            let c1_matches = c1 == c1_theory;

            let (s_secret, ev_on) =
                fp_cube_sum(|x| eval_poly_mod(&coeffs, x, p), secret_k, &shifts_dm1, p);
            let k_rec = mul_mod(sub_mod(s_secret, c0, p), inv_mod(c1, p).unwrap(), p);
            let rec_ok = k_rec == secret_k;
            if rec_ok {
                fp_key_recovered += 1;
            }

            fp_rows.push(FpPolyRow {
                prime_idx,
                bits,
                p,
                deg,
                zero_sum_passed: zero_ok,
                zero_sum_checks: 4,
                superpoly_c1_matches_theory: c1_matches,
                key_recovered: rec_ok,
                online_evals: ev_on,
                total_evals: ev0 + ev1 + ev_on,
            });
        }
    }

    let mut fp_ols_by_deg = Vec::new();
    for deg in [2usize, 3, 4, 5] {
        let xs: Vec<f64> = fp_rows
            .iter()
            .filter(|r| r.deg == deg)
            .map(|r| (r.p as f64).log2())
            .collect();
        let ys: Vec<f64> = fp_rows
            .iter()
            .filter(|r| r.deg == deg)
            .map(|r| (r.total_evals as f64).log2())
            .collect();
        let (slope, _, _) = ols_slope_r2(&xs, &ys);
        fp_ols_by_deg.push((deg, slope));
    }
    let fp_ols_within_deg_mean =
        fp_ols_by_deg.iter().map(|&(_, s)| s).sum::<f64>() / (fp_ols_by_deg.len() as f64);
    let all_xs: Vec<f64> = fp_rows.iter().map(|r| (r.p as f64).log2()).collect();
    let all_ys: Vec<f64> = fp_rows
        .iter()
        .map(|r| (r.total_evals as f64).log2())
        .collect();
    let (fp_ols_pooled, _, _) = ols_slope_r2(&all_xs, &all_ys);

    // -------------------------------------------------------------------------
    // F_2 Boolean Degree-3 & Degree-4 Cube-Sum Superpoly Key Recovery (24 total)
    // -------------------------------------------------------------------------
    let mut rng_f2 = SplitMix64::new(seed_f2);
    let key_bits = 16usize;
    let iv_bits = 8usize;
    let mut f2_rows = Vec::with_capacity(24);
    let mut f2_key_recovered = 0usize;
    let mut f2_zero_sum_verified = 0usize;

    for idx in 0..24usize {
        let deg = if idx < 12 { 3usize } else { 4usize };
        let cube_dim = deg - 1;
        let all_combs = combinations_masks(iv_bits, cube_dim);
        // Shuffle and pick 16 distinct cubes for the 16 key bits
        let mut shuffled = all_combs.clone();
        for i in (1..shuffled.len()).rev() {
            let j = rng_f2.gen_range((i + 1) as u64) as usize;
            shuffled.swap(i, j);
        }
        let cubes: Vec<u16> = shuffled[..key_bits].to_vec();
        let mat = gen_invertible_f2_matrix(&mut rng_f2, key_bits);
        let consts: Vec<u8> = (0..key_bits).map(|_| (rng_f2.next_u64() & 1) as u8).collect();

        // Add dense lower-v-degree nonlinear noise (vanishes on cubes of size deg-1)
        // plus non-cube maxterms (vanish when non-cube IV bits are 0).
        let mut noise_terms = Vec::new();
        for _ in 0..40 {
            let v_deg = rng_f2.gen_range(cube_dim as u64) as usize; // strictly < cube_dim
            let mut vm = 0u16;
            for _ in 0..v_deg {
                vm |= 1u16 << rng_f2.gen_range(iv_bits as u64);
            }
            let k_deg = rng_f2.gen_range_inclusive(1, (deg - v_deg).min(3) as u64) as usize;
            let mut km = 0u32;
            for _ in 0..k_deg {
                km |= 1u32 << rng_f2.gen_range(key_bits as u64);
            }
            noise_terms.push((vm, km));
        }
        for &extra_cm in &shuffled[key_bits..(key_bits + 8).min(shuffled.len())] {
            let km = 1u32 << rng_f2.gen_range(key_bits as u64);
            noise_terms.push((extra_cm, km));
        }

        let poly = BooleanCubePoly {
            cubes: cubes.clone(),
            superpoly_rows: mat,
            superpoly_consts: consts,
            noise_terms,
        };
        let secret_k = (rng_f2.next_u64() as u32) & ((1u32 << key_bits) - 1);

        // Offline black-box superpoly reconstruction + BLR linearity check
        let mut rec_mat = vec![0u32; key_bits];
        let mut rec_consts = 0u32;
        let mut lin_ok = true;
        let mut total_evals = 0u64;
        for (j, &cm) in cubes.iter().enumerate() {
            let (p0, e0) = poly.cube_sum(cm, 0);
            total_evals += e0;
            if p0 == 1 {
                rec_consts |= 1u32 << j;
            }
            let mut row = 0u32;
            for b in 0..key_bits {
                let (pb, eb) = poly.cube_sum(cm, 1u32 << b);
                total_evals += eb;
                if (pb ^ p0) == 1 {
                    row |= 1u32 << b;
                }
            }
            // BLR linearity spot checks
            for _ in 0..3 {
                let ka = (rng_f2.next_u64() as u32) & ((1u32 << key_bits) - 1);
                let kb = (rng_f2.next_u64() as u32) & ((1u32 << key_bits) - 1);
                let (pa, ea) = poly.cube_sum(cm, ka);
                let (pb, eb) = poly.cube_sum(cm, kb);
                let (pab, eab) = poly.cube_sum(cm, ka ^ kb);
                total_evals += ea + eb + eab;
                if (p0 ^ pa ^ pb ^ pab) != 0 {
                    lin_ok = false;
                }
            }
            rec_mat[j] = row;
        }

        // Online Dinur-Shamir key recovery
        let mut online_evals = 0u64;
        let mut online_bits = 0u32;
        for (j, &cm) in cubes.iter().enumerate() {
            let (sj, ev) = poly.cube_sum(cm, secret_k);
            online_evals += ev;
            total_evals += ev;
            if sj == 1 {
                online_bits |= 1u32 << j;
            }
        }
        let k_rec = solve_f2_linear(&rec_mat, online_bits ^ rec_consts, key_bits);
        let rec_ok = k_rec == Some(secret_k);
        if rec_ok {
            f2_key_recovered += 1;
        }

        // Knudsen-Wagner zero-sum over a cube of dimension deg (exceeds max v-degree deg-1)
        let big_cube: u16 = (1u16 << deg) - 1;
        let (zs, _) = poly.cube_sum(big_cube, secret_k);
        let zs_ok = zs == 0;
        if zs_ok {
            f2_zero_sum_verified += 1;
        }

        f2_rows.push(F2CubeRow {
            instance_idx: idx,
            key_bits,
            deg,
            linearity_checks_passed: lin_ok,
            zero_sum_passed: zs_ok,
            key_recovered: rec_ok,
            online_evals,
            total_evals,
        });
    }

    Panel1Result {
        fp_total: fp_rows.len(),
        fp_rows,
        fp_zero_sum_verified,
        fp_zero_sum_checks_total,
        fp_zero_sum_exceptions,
        fp_key_recovered,
        fp_ols_by_deg,
        fp_ols_within_deg_mean,
        fp_ols_pooled,
        f2_total: f2_rows.len(),
        f2_rows,
        f2_key_recovered,
        f2_zero_sum_verified,
    }
}
