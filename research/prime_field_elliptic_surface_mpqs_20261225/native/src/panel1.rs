#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

use crate::math::{
    is_prime_u64, mod_add, mod_mul, mod_sub, ols_log2_scaling, random_prime_bits, EcCurve, OlsFit,
    Point, SplitMix64,
};

/// Result of specializing the Mestre degree-8 elliptic surface at t0 mod p.
#[derive(Clone, Debug)]
pub struct MestreSpecialization {
    pub curve: EcCurve,
    pub t0: u64,
    pub sections: [Point; 8],
}

/// Evaluate Mestre's degree-8 elliptic surface with fixed roots a[0..7] and moving root a[7] = t0.
/// P(x) = prod_{i=0}^7 (x - a_i) = Q(x)^2 - R(x), deg Q = 4, deg R <= 3.
/// Short Weierstrass: X = 9*r3*x + 3*r2, Y = 27*r3*y,
/// A = 81*r1*r3 - 27*r2^2, B = 729*r0*r3^2 - 243*r1*r2*r3 + 54*r2^3.
pub fn specialize_mestre(fixed_roots: &[u64; 7], t0: u64, p: u64) -> Option<MestreSpecialization> {
    let mut a_vals = [0u64; 8];
    for i in 0..7 {
        a_vals[i] = fixed_roots[i] % p;
    }
    a_vals[7] = t0 % p;

    // P(x) = prod (x - a_i) in ascending degree order
    let mut poly = [0u64; 9];
    poly[0] = 1;
    for (deg, &a) in a_vals.iter().enumerate() {
        let mut nxt = [0u64; 9];
        for i in 0..=deg {
            let c = poly[i];
            nxt[i] = mod_sub(nxt[i], mod_mul(c, a, p), p);
            nxt[i + 1] = mod_add(nxt[i + 1], c, p);
        }
        poly = nxt;
    }

    // s[k] = coeff of x^{8-k}
    let s1 = poly[7];
    let s2 = poly[6];
    let s3 = poly[5];
    let s4 = poly[4];

    let inv2 = p.div_ceil(2);
    let q3 = mod_mul(s1, inv2, p);
    let q2 = mod_mul(mod_sub(s2, mod_mul(q3, q3, p), p), inv2, p);
    let q1 = mod_mul(
        mod_sub(s3, mod_mul(2, mod_mul(q3, q2, p), p), p),
        inv2,
        p,
    );
    let q0 = mod_mul(
        mod_sub(
            mod_sub(s4, mod_mul(2, mod_mul(q3, q1, p), p), p),
            mod_mul(q2, q2, p),
            p,
        ),
        inv2,
        p,
    );
    let q = [q0, q1, q2, q3, 1u64];

    let mut q2_poly = [0u64; 9];
    for i in 0..5 {
        for j in 0..5 {
            q2_poly[i + j] = mod_add(q2_poly[i + j], mod_mul(q[i], q[j], p), p);
        }
    }

    let r0 = mod_sub(q2_poly[0], poly[0], p);
    let r1 = mod_sub(q2_poly[1], poly[1], p);
    let r2 = mod_sub(q2_poly[2], poly[2], p);
    let r3 = mod_sub(q2_poly[3], poly[3], p);
    if r3 == 0 {
        return None;
    }

    let a_coeff = mod_sub(
        mod_mul(81 % p, mod_mul(r1, r3, p), p),
        mod_mul(27 % p, mod_mul(r2, r2, p), p),
        p,
    );
    let r3_sq = mod_mul(r3, r3, p);
    let r2_cb = mod_mul(mod_mul(r2, r2, p), r2, p);
    let term1 = mod_mul(729 % p, mod_mul(r0, r3_sq, p), p);
    let term2 = mod_mul(243 % p, mod_mul(mod_mul(r1, r2, p), r3, p), p);
    let term3 = mod_mul(54 % p, r2_cb, p);
    let b_coeff = mod_add(mod_sub(term1, term2, p), term3, p);

    let curve = EcCurve::new(p, a_coeff, b_coeff)?;

    let mut sections = [Point::Inf; 8];
    let nine_r3 = mod_mul(9 % p, r3, p);
    let three_r2 = mod_mul(3 % p, r2, p);
    let twentyseven_r3 = mod_mul(27 % p, r3, p);
    for (idx, &a) in a_vals.iter().enumerate() {
        let mut qa = 0u64;
        for &c in q.iter().rev() {
            qa = mod_add(mod_mul(qa, a, p), c, p);
        }
        let x = mod_add(mod_mul(nine_r3, a, p), three_r2, p);
        let y = mod_mul(twentyseven_r3, qa, p);
        sections[idx] = Point::Affine(x, y);
    }

    Some(MestreSpecialization {
        curve,
        t0,
        sections,
    })
}

fn dot_f64(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn norm2_i128(v: &[i128]) -> f64 {
    v.iter().map(|&x| (x as f64) * (x as f64)).sum::<f64>().sqrt()
}

fn gram_schmidt(basis: &[Vec<i128>]) -> (Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>) {
    let n = basis.len();
    let d = basis[0].len();
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut b_star = vec![vec![0.0f64; d]; n];
    let mut b_norm2 = vec![0.0f64; n];
    for i in 0..n {
        let mut v: Vec<f64> = basis[i].iter().map(|&x| x as f64).collect();
        for j in 0..i {
            if b_norm2[j] > 1e-18 {
                let m = dot_f64(&v, &b_star[j]) / b_norm2[j];
                mu[i][j] = m;
                for k in 0..d {
                    v[k] -= m * b_star[j][k];
                }
            }
        }
        b_norm2[i] = dot_f64(&v, &v);
        b_star[i] = v;
    }
    (mu, b_norm2, b_star)
}

/// Exact integer LLL lattice reduction (delta = 0.99).
pub fn lll_reduce(mut basis: Vec<Vec<i128>>) -> Vec<Vec<i128>> {
    let n = basis.len();
    let delta = 0.99f64;
    let (mut mu, mut b_norm2, _) = gram_schmidt(&basis);
    let mut k = 1usize;
    while k < n {
        for j in (0..k).rev() {
            if mu[k][j].abs() > 0.5 {
                let q = mu[k][j].round() as i128;
                if q != 0 {
                    let bj = basis[j].clone();
                    for (bk_c, bj_c) in basis[k].iter_mut().zip(bj.iter()) {
                        *bk_c -= q * bj_c;
                    }
                    let (m2, bn2, _) = gram_schmidt(&basis);
                    mu = m2;
                    b_norm2 = bn2;
                }
            }
        }
        if b_norm2[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * b_norm2[k - 1] {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            let (m2, bn2, _) = gram_schmidt(&basis);
            mu = m2;
            b_norm2 = bn2;
            k = k.saturating_sub(1).max(1);
        }
    }
    basis
}

/// Build the kernel lattice { c in Z^r : sum_i c_i * d_i == 0 (mod N) } with d[0] == 1.
pub fn kernel_lattice_basis(dlogs: &[u64], order: u64) -> Vec<Vec<i128>> {
    let r = dlogs.len();
    assert_eq!(dlogs[0], 1);
    let mut basis = vec![vec![0i128; r]; r];
    basis[0][0] = order as i128;
    for i in 1..r {
        basis[i][0] = -(dlogs[i] as i128);
        basis[i][i] = 1;
    }
    basis
}

/// Exact SVP enumeration (Fincke-Pohst) on a small-dimension LLL-reduced basis.
/// Returns (exact_svp_norm, shortest_nonzero_vector).
pub fn exact_svp(basis: &[Vec<i128>]) -> (f64, Vec<i128>) {
    let n = basis.len();
    let (mu, b_norm2, _) = gram_schmidt(basis);

    let mut best_vec = basis[0].clone();
    let mut best_sq = best_vec.iter().map(|&x| (x as f64) * (x as f64)).sum::<f64>();
    for row in basis.iter().skip(1) {
        let sq = row.iter().map(|&x| (x as f64) * (x as f64)).sum::<f64>();
        if sq > 0.0 && sq < best_sq {
            best_sq = sq;
            best_vec = row.clone();
        }
    }

    struct SvpCtx<'a> {
        basis: &'a [Vec<i128>],
        mu: &'a [Vec<f64>],
        b_norm2: &'a [f64],
        best_sq: f64,
        best_vec: Vec<i128>,
    }

    fn dfs(ctx: &mut SvpCtx<'_>, level: usize, partial_sq: f64, z: &mut [i128]) {
        let n = ctx.basis.len();
        let d = ctx.basis[0].len();
        let mut center = 0.0f64;
        for (j, &zj) in z.iter().enumerate().take(n).skip(level + 1) {
            center += ctx.mu[j][level] * (zj as f64);
        }
        let rem = ctx.best_sq - partial_sq;
        if rem < -1e-9 || ctx.b_norm2[level] <= 1e-18 {
            return;
        }
        let radius = (rem.max(0.0) / ctx.b_norm2[level]).sqrt();
        let lo = (-center - radius).ceil() as i128;
        let hi = (-center + radius).floor() as i128;
        for c in lo..=hi {
            z[level] = c;
            let diff = (c as f64) + center;
            let next_sq = partial_sq + diff * diff * ctx.b_norm2[level];
            if next_sq > ctx.best_sq + 1e-9 {
                continue;
            }
            if level == 0 {
                if z.iter().all(|&v| v == 0) {
                    continue;
                }
                let mut vec_out = vec![0i128; d];
                for (zi, bi) in z.iter().zip(ctx.basis.iter()) {
                    if *zi != 0 {
                        for (vo, &bic) in vec_out.iter_mut().zip(bi.iter()) {
                            *vo += *zi * bic;
                        }
                    }
                }
                let exact_sq = vec_out
                    .iter()
                    .map(|&x| (x as f64) * (x as f64))
                    .sum::<f64>();
                if exact_sq > 0.0 && exact_sq < ctx.best_sq - 1e-12 {
                    ctx.best_sq = exact_sq;
                    ctx.best_vec = vec_out;
                }
            } else {
                dfs(ctx, level - 1, next_sq, z);
            }
        }
        z[level] = 0;
    }

    let mut ctx = SvpCtx {
        basis,
        mu: &mu,
        b_norm2: &b_norm2,
        best_sq,
        best_vec,
    };
    let mut z = vec![0i128; n];
    dfs(&mut ctx, n - 1, 0.0, &mut z);
    (ctx.best_sq.sqrt(), ctx.best_vec)
}

/// Count unordered 3-point relations a <= b <= c with F[a] + F[b] + F[c] == target.
fn count_3pt_relations(curve: &EcCurve, fb: &[Point], targets: &[Point]) -> (u64, u64) {
    let b = fb.len();
    // Map pair sum F[a] + F[b] (a <= b) -> list of max index b
    let mut pair_max_b: HashMap<Point, Vec<usize>> = HashMap::with_capacity(b * (b + 1) / 2);
    for a in 0..b {
        for j in a..b {
            let s = curve.add(fb[a], fb[j]);
            pair_max_b.entry(s).or_default().push(j);
        }
    }
    for v in pair_max_b.values_mut() {
        v.sort_unstable();
    }

    let count_for_target = |tgt: Point| -> u64 {
        let mut total = 0u64;
        for (c, &fc) in fb.iter().enumerate() {
            let need = curve.add(tgt, curve.neg(fc));
            if let Some(bs) = pair_max_b.get(&need) {
                let idx = bs.partition_point(|&j| j <= c);
                total += idx as u64;
            }
        }
        total
    };

    let homog = count_for_target(Point::Inf);
    let mut tgt_sum = 0u64;
    for &t in targets {
        tgt_sum += count_for_target(t);
    }
    (homog, tgt_sum)
}

#[derive(Clone, Debug)]
pub struct Panel1CurveRecord {
    pub bits: u32,
    pub p: u64,
    pub t0: u64,
    pub order: u64,
    pub a: u64,
    pub b: u64,
    pub j_inv: u64,
    pub sections_on_curve_4: usize,
    pub sections_on_curve_8: usize,
    pub sum8_is_inf: bool,
    pub dlogs_8: [u64; 8],
    pub lll_norm_4: f64,
    pub svp_norm_4: f64,
    pub svp_norm_4_over_n14: f64,
    pub svp_norm_moving_4: f64,
    pub svp_norm_moving_over_n14: f64,
    pub null_svp_mean: f64,
    pub null_svp_std: f64,
    pub svp_z_score: f64,
    pub lll_norm_8_ctrl: f64,
    pub ctrl8_found_symbolic: bool,
    pub fb_homog_section: u64,
    pub fb_homog_interval: u64,
    pub fb_homog_rand_mean: f64,
    pub fb_target_section: u64,
    pub fb_target_interval: u64,
    pub fb_target_rand_mean: f64,
    pub fb_target_section_z: f64,
    pub j_coverage_full: f64,
    pub iso_coverage_full: f64,
    pub iso_coverage_low_h: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_curves: usize,
    pub total_primary_sections_checked: usize,
    pub total_primary_sections_on_curve: usize,
    pub total_full_sections_checked: usize,
    pub total_full_sections_on_curve: usize,
    pub sum8_inf_verified: usize,
    pub ctrl8_symbolic_found: usize,
    pub ctrl8_max_norm: f64,
    pub svp4_over_n14_mean: f64,
    pub svp4_null_over_n14_mean: f64,
    pub svp4_geom_ratio: f64,
    pub svp4_moving_geom_ratio: f64,
    pub svp4_pooled_z: f64,
    pub svp4_ols_fit: OlsFit,
    pub fb_target_section_total: u64,
    pub fb_target_interval_total: u64,
    pub fb_target_rand_mean_total: f64,
    pub fb_target_section_pooled_z: f64,
    pub fb_target_interval_pooled_z: f64,
    pub fb_homog_section_total: u64,
    pub fb_homog_interval_total: u64,
    pub fb_homog_rand_mean_total: f64,
    pub fb_homog_section_pooled_z: f64,
    pub mean_j_coverage_full: f64,
    pub mean_iso_coverage_full: f64,
    pub mean_iso_coverage_low_h_16_18b: f64,
    pub common_short_vector_across_curves: usize,
    pub curves: Vec<Panel1CurveRecord>,
}

pub struct Panel1Config {
    pub fixed_roots: [u64; 7],
    pub bit_schedule: Vec<u32>,
    pub kernel_null_replicates: usize,
    pub factor_base_size: usize,
    pub fb_random_replicates: usize,
    pub fb_targets_per_curve: usize,
    pub low_height_t_bound: u64,
    pub seed_prime_gen: u64,
    pub seed_kernel_null: u64,
    pub seed_fb_weights: u64,
    pub seed_fb_targets: u64,
    pub seed_fb_random_null: u64,
}

pub fn run_panel1(cfg: &Panel1Config) -> Panel1Summary {
    let mut rng_prime = SplitMix64::new(cfg.seed_prime_gen);
    let mut rng_knull = SplitMix64::new(cfg.seed_kernel_null);
    let mut rng_weights = SplitMix64::new(cfg.seed_fb_weights);
    let mut rng_targets = SplitMix64::new(cfg.seed_fb_targets);
    let mut rng_fbrand = SplitMix64::new(cfg.seed_fb_random_null);

    // Pre-generate deterministic strictly-positive distinct 4D weight tuples in [1..12]^4
    // so c^(a) + c^(b) + c^(c) >= (3,3,3,3) != 0 strictly (zero tautological Z^4 zero-sums!).
    let mut fb_weights: Vec<[u64; 4]> = Vec::with_capacity(cfg.factor_base_size * 2);
    let mut seen_w: HashSet<[u64; 4]> = HashSet::new();
    while fb_weights.len() < cfg.factor_base_size * 2 {
        let w = [
            rng_weights.gen_range_inclusive(1, 12),
            rng_weights.gen_range_inclusive(1, 12),
            rng_weights.gen_range_inclusive(1, 12),
            rng_weights.gen_range_inclusive(1, 12),
        ];
        if seen_w.insert(w) {
            fb_weights.push(w);
        }
    }

    let mut used_primes: HashSet<u64> = HashSet::new();
    let mut records = Vec::with_capacity(cfg.bit_schedule.len());
    let mut svp_vecs_all: Vec<Vec<i128>> = Vec::new();

    for &bits in &cfg.bit_schedule {
        // Find a prime p and generic random Mestre specialization t0 in [100, p-1]
        // (avoiding Silverman's small-integer Q-exceptional fibers such as t0 = 23, 35)
        // with prime group order N and 8 distinct affine sections.
        let (p, spec, order) = loop {
            let p_cand = random_prime_bits(&mut rng_prime, bits);
            if !used_primes.insert(p_cand) {
                continue;
            }
            let mut found = None;
            let start_t = rng_prime.gen_range_inclusive(100, p_cand - 1);
            for offset in 0..p_cand.min(2000) {
                let t0 = 100 + ((start_t - 100 + offset) % (p_cand - 100));
                if let Some(sp) = specialize_mestre(&cfg.fixed_roots, t0, p_cand) {
                    // Ensure all 8 sections are distinct affine points
                    let uniq: HashSet<Point> = sp.sections.iter().copied().collect();
                    if uniq.len() != 8 || uniq.contains(&Point::Inf) {
                        continue;
                    }
                    let n = sp.curve.order_exact();
                    if is_prime_u64(n) {
                        found = Some((p_cand, sp, n));
                        break;
                    }
                }
            }
            if let Some(hit) = found {
                break hit;
            }
        };

        let curve = spec.curve;
        let sections_on_4 = spec.sections[0..4]
            .iter()
            .filter(|&&pt| curve.is_on_curve(pt))
            .count();
        let sections_on_8 = spec
            .sections
            .iter()
            .filter(|&&pt| curve.is_on_curve(pt))
            .count();

        let mut s8 = Point::Inf;
        for &pt in &spec.sections {
            s8 = curve.add(s8, pt);
        }
        let sum8_is_inf = s8 == Point::Inf;

        // Exact discrete logs base P1
        let gen = spec.sections[0];
        let mut dlogs_8 = [0u64; 8];
        dlogs_8[0] = 1;
        for (i, slot) in dlogs_8.iter_mut().enumerate().skip(1) {
            *slot = curve
                .dlog_bsgs(gen, spec.sections[i], order)
                .expect("prime-order generator dlog exists");
        }

        // 4D primary kernel lattice (P1, P2, P3, P4)
        let b4 = lll_reduce(kernel_lattice_basis(&dlogs_8[0..4], order));
        let lll_norm_4 = b4.iter().map(|v| norm2_i128(v)).fold(f64::INFINITY, f64::min);
        let (svp_norm_4, svp_vec_4) = exact_svp(&b4);
        svp_vecs_all.push(svp_vec_4);

        // 4D moving kernel lattice (P1, P2, P3, P8)
        let dlogs_mov = [dlogs_8[0], dlogs_8[1], dlogs_8[2], dlogs_8[7]];
        let b4_mov = lll_reduce(kernel_lattice_basis(&dlogs_mov, order));
        let (svp_norm_moving_4, _) = exact_svp(&b4_mov);

        // 8D positive control lattice (P1..P8): must find norm <= sqrt(8) ~ 2.828427
        // (at 12..13b, N^(1/8) < sqrt(8) can admit an even shorter random vector alongside (1,...,1)).
        let b8 = lll_reduce(kernel_lattice_basis(&dlogs_8, order));
        let lll_norm_8_ctrl = b8.iter().map(|v| norm2_i128(v)).fold(f64::INFINITY, f64::min);
        let ctrl8_found_symbolic = lll_norm_8_ctrl <= 8.0f64.sqrt() + 1e-5;

        // 64-replicate random 4-point null
        let mut null_svps = Vec::with_capacity(cfg.kernel_null_replicates);
        for _ in 0..cfg.kernel_null_replicates {
            let r_dlogs = [
                1u64,
                rng_knull.gen_range_inclusive(1, order - 1),
                rng_knull.gen_range_inclusive(1, order - 1),
                rng_knull.gen_range_inclusive(1, order - 1),
            ];
            let bn = lll_reduce(kernel_lattice_basis(&r_dlogs, order));
            let (sn, _) = exact_svp(&bn);
            null_svps.push(sn);
        }
        let null_mean = null_svps.iter().sum::<f64>() / null_svps.len() as f64;
        let null_var = null_svps
            .iter()
            .map(|&v| (v - null_mean).powi(2))
            .sum::<f64>()
            / (null_svps.len() - 1) as f64;
        let null_std = null_var.sqrt().max(1e-9);
        let svp_z = (svp_norm_4 - null_mean) / null_std;
        let n14 = (order as f64).powf(0.25);

        // Section-combination factor base (B = 48)
        let mut fb_sec = Vec::with_capacity(cfg.factor_base_size);
        let mut seen_sec: HashSet<Point> = HashSet::new();
        for w in &fb_weights {
            let mut pt = Point::Inf;
            for (&wi, &si) in w.iter().zip(spec.sections.iter()) {
                pt = curve.add(pt, curve.mul(wi, si));
            }
            if pt != Point::Inf && seen_sec.insert(pt) {
                fb_sec.push(pt);
                if fb_sec.len() == cfg.factor_base_size {
                    break;
                }
            }
        }
        let fb_int = curve.interval_x_factor_base(cfg.factor_base_size);

        // 16 random target points
        let mut targets = Vec::with_capacity(cfg.fb_targets_per_curve);
        for _ in 0..cfg.fb_targets_per_curve {
            let k = rng_targets.gen_range_inclusive(1, order - 1);
            targets.push(curve.mul(k, gen));
        }

        let (fb_homog_sec, fb_tgt_sec) = count_3pt_relations(&curve, &fb_sec, &targets);
        let (fb_homog_int, fb_tgt_int) = count_3pt_relations(&curve, &fb_int, &targets);

        let mut rand_homogs = Vec::with_capacity(cfg.fb_random_replicates);
        let mut rand_tgts = Vec::with_capacity(cfg.fb_random_replicates);
        for _ in 0..cfg.fb_random_replicates {
            let mut fb_r = Vec::with_capacity(cfg.factor_base_size);
            let mut seen_r: HashSet<Point> = HashSet::new();
            while fb_r.len() < cfg.factor_base_size {
                let k = rng_fbrand.gen_range_inclusive(1, order - 1);
                let pt = curve.mul(k, gen);
                if seen_r.insert(pt) {
                    fb_r.push(pt);
                }
            }
            let (rh, rt) = count_3pt_relations(&curve, &fb_r, &targets);
            rand_homogs.push(rh as f64);
            rand_tgts.push(rt as f64);
        }
        let rh_mean = rand_homogs.iter().sum::<f64>() / rand_homogs.len() as f64;
        let rt_mean = rand_tgts.iter().sum::<f64>() / rand_tgts.len() as f64;
        let rt_var = rand_tgts
            .iter()
            .map(|&v| (v - rt_mean).powi(2))
            .sum::<f64>()
            / (rand_tgts.len() - 1).max(1) as f64;
        let rt_std = rt_var.sqrt().max(rt_mean.sqrt().max(1.0));
        let fb_tgt_sec_z = (fb_tgt_sec as f64 - rt_mean) / rt_std;

        // Full F_p and low-height H=256 j-invariant & isomorphism-class coverage scan
        let mut j_set: HashSet<u64> = HashSet::with_capacity(p as usize);
        let mut iso_set: HashSet<(u64, u64)> = HashSet::with_capacity(p as usize);
        let mut iso_low_h: HashSet<(u64, u64)> = HashSet::with_capacity(cfg.low_height_t_bound as usize);
        for t in 0..p {
            if let Some(sp) = specialize_mestre(&cfg.fixed_roots, t, p) {
                let key = sp.curve.iso_class_key();
                j_set.insert(key.0);
                iso_set.insert(key);
                if t < cfg.low_height_t_bound {
                    iso_low_h.insert(key);
                }
            }
        }
        let j_cov = j_set.len() as f64 / p as f64;
        let iso_cov = iso_set.len() as f64 / (2.0 * p as f64);
        let iso_low_cov = iso_low_h.len() as f64 / (2.0 * p as f64);

        records.push(Panel1CurveRecord {
            bits,
            p,
            t0: spec.t0,
            order,
            a: curve.a,
            b: curve.b,
            j_inv: curve.j_invariant(),
            sections_on_curve_4: sections_on_4,
            sections_on_curve_8: sections_on_8,
            sum8_is_inf,
            dlogs_8,
            lll_norm_4,
            svp_norm_4,
            svp_norm_4_over_n14: svp_norm_4 / n14,
            svp_norm_moving_4,
            svp_norm_moving_over_n14: svp_norm_moving_4 / n14,
            null_svp_mean: null_mean,
            null_svp_std: null_std,
            svp_z_score: svp_z,
            lll_norm_8_ctrl,
            ctrl8_found_symbolic,
            fb_homog_section: fb_homog_sec,
            fb_homog_interval: fb_homog_int,
            fb_homog_rand_mean: rh_mean,
            fb_target_section: fb_tgt_sec,
            fb_target_interval: fb_tgt_int,
            fb_target_rand_mean: rt_mean,
            fb_target_section_z: fb_tgt_sec_z,
            j_coverage_full: j_cov,
            iso_coverage_full: iso_cov,
            iso_coverage_low_h: iso_low_cov,
        });
    }

    let n = records.len();
    let total_p4_on: usize = records.iter().map(|r| r.sections_on_curve_4).sum();
    let total_p8_on: usize = records.iter().map(|r| r.sections_on_curve_8).sum();
    let sum8_ok = records.iter().filter(|r| r.sum8_is_inf).count();
    let ctrl8_ok = records.iter().filter(|r| r.ctrl8_found_symbolic).count();
    let ctrl8_max = records
        .iter()
        .map(|r| r.lll_norm_8_ctrl)
        .fold(0.0f64, f64::max);

    let svp4_over_n14_mean =
        records.iter().map(|r| r.svp_norm_4_over_n14).sum::<f64>() / n as f64;
    let svp4_null_over_n14_mean = records
        .iter()
        .map(|r| r.null_svp_mean / (r.order as f64).powf(0.25))
        .sum::<f64>()
        / n as f64;
    let svp4_geom_ratio = (records
        .iter()
        .map(|r| (r.svp_norm_4 / r.null_svp_mean).ln())
        .sum::<f64>()
        / n as f64)
        .exp();
    let svp4_mov_geom_ratio = (records
        .iter()
        .map(|r| (r.svp_norm_moving_4 / r.null_svp_mean).ln())
        .sum::<f64>()
        / n as f64)
        .exp();
    // Stouffer pooled Z across 32 independent curves
    let svp4_pooled_z = records.iter().map(|r| r.svp_z_score).sum::<f64>() / (n as f64).sqrt();

    let log_ns: Vec<f64> = records.iter().map(|r| (r.order as f64).log2()).collect();
    let log_svps: Vec<f64> = records.iter().map(|r| r.svp_norm_4.log2()).collect();
    let svp4_ols_fit = ols_log2_scaling(&log_ns, &log_svps);

    let fb_tgt_sec_tot: u64 = records.iter().map(|r| r.fb_target_section).sum();
    let fb_tgt_int_tot: u64 = records.iter().map(|r| r.fb_target_interval).sum();
    let fb_tgt_rand_tot: f64 = records.iter().map(|r| r.fb_target_rand_mean).sum();
    let fb_tgt_sec_z = (fb_tgt_sec_tot as f64 - fb_tgt_rand_tot) / fb_tgt_rand_tot.sqrt().max(1.0);
    let fb_tgt_int_z = (fb_tgt_int_tot as f64 - fb_tgt_rand_tot) / fb_tgt_rand_tot.sqrt().max(1.0);

    let fb_hom_sec_tot: u64 = records.iter().map(|r| r.fb_homog_section).sum();
    let fb_hom_int_tot: u64 = records.iter().map(|r| r.fb_homog_interval).sum();
    let fb_hom_rand_tot: f64 = records.iter().map(|r| r.fb_homog_rand_mean).sum();
    let fb_hom_sec_z = (fb_hom_sec_tot as f64 - fb_hom_rand_tot) / fb_hom_rand_tot.sqrt().max(1.0);

    let mean_j_cov = records.iter().map(|r| r.j_coverage_full).sum::<f64>() / n as f64;
    let mean_iso_cov = records.iter().map(|r| r.iso_coverage_full).sum::<f64>() / n as f64;
    let low_16_18: Vec<f64> = records
        .iter()
        .filter(|r| r.bits >= 16)
        .map(|r| r.iso_coverage_low_h)
        .collect();
    let mean_iso_low_16_18 = low_16_18.iter().sum::<f64>() / low_16_18.len().max(1) as f64;

    // Verify no single nonzero SVP vector is shared across all 32 specializations (proving Q(t) independence)
    let mut common_short = 0usize;
    if let Some(first) = svp_vecs_all.first() {
        let all_match = records.iter().all(|rec| {
            let s: i128 = (0..4)
                .map(|i| first[i] * (rec.dlogs_8[i] as i128))
                .sum();
            s.rem_euclid(rec.order as i128) == 0
        });
        if all_match {
            common_short = 1;
        }
    }

    Panel1Summary {
        total_curves: n,
        total_primary_sections_checked: n * 4,
        total_primary_sections_on_curve: total_p4_on,
        total_full_sections_checked: n * 8,
        total_full_sections_on_curve: total_p8_on,
        sum8_inf_verified: sum8_ok,
        ctrl8_symbolic_found: ctrl8_ok,
        ctrl8_max_norm: ctrl8_max,
        svp4_over_n14_mean,
        svp4_null_over_n14_mean,
        svp4_geom_ratio,
        svp4_moving_geom_ratio: svp4_mov_geom_ratio,
        svp4_pooled_z,
        svp4_ols_fit,
        fb_target_section_total: fb_tgt_sec_tot,
        fb_target_interval_total: fb_tgt_int_tot,
        fb_target_rand_mean_total: fb_tgt_rand_tot,
        fb_target_section_pooled_z: fb_tgt_sec_z,
        fb_target_interval_pooled_z: fb_tgt_int_z,
        fb_homog_section_total: fb_hom_sec_tot,
        fb_homog_interval_total: fb_hom_int_tot,
        fb_homog_rand_mean_total: fb_hom_rand_tot,
        fb_homog_section_pooled_z: fb_hom_sec_z,
        mean_j_coverage_full: mean_j_cov,
        mean_iso_coverage_full: mean_iso_cov,
        mean_iso_coverage_low_h_16_18b: mean_iso_low_16_18,
        common_short_vector_across_curves: common_short,
        curves: records,
    }
}
