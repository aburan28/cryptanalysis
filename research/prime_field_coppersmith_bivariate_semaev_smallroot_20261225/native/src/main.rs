#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

use prime_coppersmith_s3::bigint::BigInt;
use prime_coppersmith_s3::coppersmith::{
    build_deg2_planted_poly, build_rectangular_bideg2_lattice, build_s3_direct_poly,
    build_s3_sym_poly, build_triangular_deg2_lattice, extract_integer_roots_resultant,
    howgrave_graham_norm_check, lll_reduce, min_nonconstant_hg_ratio,
    minkowski_det_ratio_triangular_deg2, recover_x1_x2_from_uv, row_to_bivpoly,
};
use prime_coppersmith_s3::ec::{
    sample_prime_bits, sample_prime_order_curve, solve_pollard_rho_w16, Curve, Point, SplitMix64,
};

struct SeedsConfig {
    s_p1_s3: u64,
    s_p1_deg2: u64,
    s_p2_cliff: u64,
    s_p2_cold_curves: u64,
    s_p2_cold_targets: u64,
    s_p3_rho_curves: u64,
    s_p3_rho_targets: u64,
    s_p3_rho_walks: u64,
    p1_s3_bits: Vec<u32>,
    p1_s3_betas: Vec<f64>,
    p1_deg2_bits: Vec<u32>,
    p1_deg2_betas: Vec<f64>,
    s3_sym_m: usize,
    s3_sym_t: usize,
    s3_direct_m: usize,
    s3_direct_t: usize,
    s3_direct_beta: f64,
    deg2_m: usize,
    deg2_t: usize,
    p2_cliff_bits: Vec<u32>,
    p2_cliff_betas: Vec<f64>,
    p2_cold_bits: Vec<u32>,
    p2_cold_betas: Vec<f64>,
    cliff_m: usize,
    cliff_t: usize,
    cold_targets_per_curve: usize,
    p3_rho_bits: Vec<u32>,
    higher_m_values: Vec<u32>,
    rho_targets_per_curve: usize,
}

fn parse_u64_key(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn parse_f64_key(text: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().unwrap()
}

fn parse_u32_array(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest.find(']').unwrap();
    rest[lb + 1..rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().unwrap())
            }
        })
        .collect()
}

fn parse_f64_array(text: &str, key: &str) -> Vec<f64> {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest.find(']').unwrap();
    rest[lb + 1..rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<f64>().unwrap())
            }
        })
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        s_p1_s3: parse_u64_key(&text, "panel1_s3_curves"),
        s_p1_deg2: parse_u64_key(&text, "panel1_deg2_controls"),
        s_p2_cliff: parse_u64_key(&text, "panel2_cliff_curves"),
        s_p2_cold_curves: parse_u64_key(&text, "panel2_cold_scan_curves"),
        s_p2_cold_targets: parse_u64_key(&text, "panel2_cold_targets"),
        s_p3_rho_curves: parse_u64_key(&text, "panel3_rho_curves"),
        s_p3_rho_targets: parse_u64_key(&text, "panel3_rho_targets"),
        s_p3_rho_walks: parse_u64_key(&text, "panel3_rho_walks"),
        p1_s3_bits: parse_u32_array(&text, "panel1_s3_curve_bits"),
        p1_s3_betas: parse_f64_array(&text, "panel1_s3_betas"),
        p1_deg2_bits: parse_u32_array(&text, "panel1_deg2_bits"),
        p1_deg2_betas: parse_f64_array(&text, "panel1_deg2_betas"),
        s3_sym_m: parse_u64_key(&text, "s3_sym_m") as usize,
        s3_sym_t: parse_u64_key(&text, "s3_sym_t") as usize,
        s3_direct_m: parse_u64_key(&text, "s3_direct_m") as usize,
        s3_direct_t: parse_u64_key(&text, "s3_direct_t") as usize,
        s3_direct_beta: parse_f64_key(&text, "s3_direct_beta"),
        deg2_m: parse_u64_key(&text, "deg2_m") as usize,
        deg2_t: parse_u64_key(&text, "deg2_t") as usize,
        p2_cliff_bits: parse_u32_array(&text, "panel2_cliff_curve_bits"),
        p2_cliff_betas: parse_f64_array(&text, "panel2_cliff_betas"),
        p2_cold_bits: parse_u32_array(&text, "panel2_cold_scan_curve_bits"),
        p2_cold_betas: parse_f64_array(&text, "panel2_cold_scan_betas"),
        cliff_m: parse_u64_key(&text, "cliff_m") as usize,
        cliff_t: parse_u64_key(&text, "cliff_t") as usize,
        cold_targets_per_curve: parse_u64_key(&text, "cold_targets_per_curve") as usize,
        p3_rho_bits: parse_u32_array(&text, "panel3_rho_curve_bits"),
        higher_m_values: parse_u32_array(&text, "higher_m_values"),
        rho_targets_per_curve: parse_u64_key(&text, "rho_targets_per_curve") as usize,
    }
}

fn find_two_small_points(curve: &Curve, x_cap: u64) -> Option<(Point, Point)> {
    let mut pts = Vec::new();
    for x in 1..x_cap.min(curve.p) {
        if let Some(pt @ Point::Affine(_, y)) = curve.lift_x(x) {
            if y != 0 {
                pts.push(pt);
            }
        }
    }
    if pts.len() < 2 {
        return None;
    }
    let p2 = pts[pts.len() - 1];
    let p1 = pts[pts.len() - 2];
    Some((p1, p2))
}

/// Deterministic work-stealing parallel map over a slice using zero-dep `std::thread::scope`.
fn par_map<T: Sync, R: Send, F: Fn(&T) -> R + Sync>(items: &[T], n_threads: usize, f: F) -> Vec<R> {
    if items.is_empty() {
        return Vec::new();
    }
    let workers = n_threads.max(1).min(items.len());
    let next_idx = AtomicUsize::new(0);
    let results: Vec<Mutex<Option<R>>> = (0..items.len()).map(|_| Mutex::new(None)).collect();
    thread::scope(|s| {
        for _ in 0..workers {
            let next_ref = &next_idx;
            let res_ref = &results;
            let f_ref = &f;
            s.spawn(move || loop {
                let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                if idx >= items.len() {
                    break;
                }
                let val = f_ref(&items[idx]);
                *res_ref[idx].lock().unwrap() = Some(val);
            });
        }
    });
    results
        .into_iter()
        .map(|m| m.into_inner().unwrap().unwrap())
        .collect()
}

fn ols_slope_ci(xs: &[f64], ys: &[f64]) -> (f64, f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
        syy += (y - my) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        rss += e * e;
    }
    let se = ((rss / (n - 2.0)) / sxx).sqrt();
    let r2 = 1.0 - rss / syy.max(1e-18);
    let t_crit = if xs.len() >= 60 { 1.999 } else { 2.145 };
    (slope, slope - t_crit * se, slope + t_crit * se, r2)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            _ => i += 1,
        }
    }
    assert!(
        !seeds_path.is_empty() && !out_path.is_empty(),
        "usage: --seeds <path> --out <path>"
    );

    let cfg = load_seeds(&seeds_path);
    let n_threads = thread::available_parallelism()
        .map(|n| n.get().min(32))
        .unwrap_or(8);
    let t_total = Instant::now();

    // Pre-generate all deterministic panel inputs sequentially from their independent SEEDS.json streams,
    // then run all heavy compute panels concurrently across `n_threads` workers (bit-for-bit identical!).
    let mut rng_p1 = SplitMix64::new(cfg.s_p1_s3);
    let mut rng_deg2 = SplitMix64::new(cfg.s_p1_deg2);
    let mut rng_p2c = SplitMix64::new(cfg.s_p2_cliff);
    let mut rng_cold_c = SplitMix64::new(cfg.s_p2_cold_curves);
    let mut rng_cold_t = SplitMix64::new(cfg.s_p2_cold_targets);
    let mut rng_rc = SplitMix64::new(cfg.s_p3_rho_curves);
    let mut rng_rt = SplitMix64::new(cfg.s_p3_rho_targets);
    let mut rng_rw = SplitMix64::new(cfg.s_p3_rho_walks);

    let (p1_s3_curves, deg2_primes, p2_cliff_curves, cold_curves, rho_curves) = thread::scope(|s| {
        let h1 = s.spawn(|| {
            let mut v = Vec::new();
            for &bits in &cfg.p1_s3_bits {
                let min_cap = ((1u64 << (bits - 1)) as f64).powf(0.08).floor().max(4.0) as u64;
                v.push((bits, sample_prime_order_curve(bits, &mut rng_p1, 2, min_cap)));
            }
            v
        });
        let h2 = s.spawn(|| {
            cfg.p1_deg2_bits
                .iter()
                .map(|&b| (b, sample_prime_bits(b, &mut rng_deg2)))
                .collect::<Vec<_>>()
        });
        let h3 = s.spawn(|| {
            let mut v = Vec::new();
            for &bits in &cfg.p2_cliff_bits {
                let min_cap = ((1u64 << (bits - 1)) as f64).powf(0.08).floor().max(4.0) as u64;
                v.push((bits, sample_prime_order_curve(bits, &mut rng_p2c, 2, min_cap)));
            }
            v
        });
        let h4 = s.spawn(|| {
            let mut v = Vec::new();
            for &bits in &cfg.p2_cold_bits {
                v.push((bits, sample_prime_order_curve(bits, &mut rng_cold_c, 0, 0)));
            }
            v
        });
        let h5 = s.spawn(|| {
            let mut v = Vec::new();
            for &bits in &cfg.p3_rho_bits {
                v.push((bits, sample_prime_order_curve(bits, &mut rng_rc, 0, 0)));
            }
            v
        });
        (
            h1.join().unwrap(),
            h2.join().unwrap(),
            h3.join().unwrap(),
            h4.join().unwrap(),
            h5.join().unwrap(),
        )
    });

    struct P1ATask {
        c_idx: usize,
        bits: u32,
        curve: Curve,
        beta: f64,
        seed: u64,
    }
    let mut p1a_tasks = Vec::new();
    for (c_idx, &(bits, curve)) in p1_s3_curves.iter().enumerate() {
        for &beta in &cfg.p1_s3_betas {
            p1a_tasks.push(P1ATask {
                c_idx,
                bits,
                curve,
                beta,
                seed: rng_p1.next_u64(),
            });
        }
    }
    let p1a_dir_tasks: Vec<(Curve, u64)> = p1_s3_curves
        .iter()
        .map(|&(_, curve)| (curve, rng_p1.next_u64()))
        .collect();

    struct P1BTask {
        b_idx: usize,
        p: u64,
        beta: f64,
        x_star: u64,
        y_star: u64,
        poly_seed: u64,
        cz_seed: u64,
    }
    let mut p1b_tasks = Vec::new();
    for (b_idx, &beta) in cfg.p1_deg2_betas.iter().enumerate() {
        for &(_bits, p) in &deg2_primes {
            let x_bound = ((p as f64).powf(beta)).floor().max(6.0) as u64;
            let x_star = rng_deg2.gen_range(1, x_bound);
            let y_star = rng_deg2.gen_range(1, x_bound);
            p1b_tasks.push(P1BTask {
                b_idx,
                p,
                beta,
                x_star,
                y_star,
                poly_seed: rng_deg2.next_u64(),
                cz_seed: rng_deg2.next_u64(),
            });
        }
    }

    struct P2ATask {
        b_idx: usize,
        bits: u32,
        curve: Curve,
        beta: f64,
    }
    let mut p2a_tasks = Vec::new();
    for (b_idx, &beta) in cfg.p2_cliff_betas.iter().enumerate() {
        for &(bits, curve) in &p2_cliff_curves {
            p2a_tasks.push(P2ATask {
                b_idx,
                bits,
                curve,
                beta,
            });
        }
    }

    let (p1a_res, p1a_dir_res, p1b_res, p2a_res) = thread::scope(|s| {
        let h_p1b = s.spawn(|| {
            par_map(&p1b_tasks, 16, |task| {
                let p = task.p;
                let x_bound = ((p as f64).powf(task.beta)).floor().max(6.0) as u64;
                let mut poly_rng = SplitMix64::new(task.poly_seed);
                let poly = build_deg2_planted_poly(p, task.x_star, task.y_star, &mut poly_rng);
                let x0 = x_bound / 2;
                let x_eff = ((x_bound / 2) + 1) as u128;
                let shifted = poly.shift_mod_p(x0, x0, p);
                let mut lat = build_triangular_deg2_lattice(
                    &shifted,
                    p,
                    x_eff,
                    x_eff,
                    cfg.deg2_m,
                    cfg.deg2_t,
                );
                lll_reduce(&mut lat.basis, 0.99);
                let (ratio1, ok1) = howgrave_graham_norm_check(&lat.basis[0], p, cfg.deg2_m);
                let polys: Vec<_> = lat
                    .basis
                    .iter()
                    .take(10)
                    .map(|r| row_to_bivpoly(&lat, r))
                    .collect();
                let xp = BigInt::from_i128((task.x_star as i128) - (x0 as i128));
                let yp = BigInt::from_i128((task.y_star as i128) - (x0 as i128));
                let z1 = polys[0].eval_exact(&xp, &yp).is_zero();
                let z2 = polys[1].eval_exact(&xp, &yp).is_zero();
                let mut cz_rng = SplitMix64::new(task.cz_seed);
                let (roots, _, _) = extract_integer_roots_resultant(
                    &polys,
                    x_eff as i128,
                    x_eff as i128,
                    &mut cz_rng,
                );
                let rec = roots.contains(&(
                    (task.x_star as i128) - (x0 as i128),
                    (task.y_star as i128) - (x0 as i128),
                ));
                (task.b_idx, ok1, z1, z2, rec, ratio1)
            })
        });

        let h_p1a = s.spawn(|| {
            par_map(&p1a_tasks, 16, |task| {
                let curve = task.curve;
                let beta = task.beta;
                let x_bound = ((curve.p as f64).powf(beta)).floor().max(4.0) as u64;
                let (p1, p2) = find_two_small_points(&curve, x_bound)
                    .expect("curve sampled with >= 2 small points");
                let q = curve.add(p1, p2);
                let (x1, x2, xq) = match (p1, p2, q) {
                    (Point::Affine(a, _), Point::Affine(b, _), Point::Affine(c, _)) => (a, b, c),
                    _ => panic!("expected affine"),
                };
                assert_eq!(curve.eval_s3_mod_p(x1, x2, xq), 0);

                let t0 = Instant::now();
                let u_star = (x1 as u128) + (x2 as u128);
                let v_star = (x1 as u128) * (x2 as u128);
                let x_cap = x_bound as u128;
                let u0 = x_cap as u64;
                let v0 = ((x_cap * x_cap) / 2) as u64;
                let u_eff = x_cap;
                let v_eff = (x_cap * x_cap) / 2 + 1;

                let poly = build_s3_sym_poly(curve.p, curve.a, curve.b, xq);
                let shifted = poly.shift_mod_p(u0, v0, curve.p);
                let mut lat = build_triangular_deg2_lattice(
                    &shifted,
                    curve.p,
                    u_eff,
                    v_eff,
                    cfg.s3_sym_m,
                    cfg.s3_sym_t,
                );
                let dim = lat.basis.len();
                lll_reduce(&mut lat.basis, 0.99);

                let (ratio1, ok1) = howgrave_graham_norm_check(&lat.basis[0], curve.p, cfg.s3_sym_m);
                let (ratio2, _ok2) = howgrave_graham_norm_check(&lat.basis[1], curve.p, cfg.s3_sym_m);
                let polys: Vec<_> = lat
                    .basis
                    .iter()
                    .take(10)
                    .map(|r| row_to_bivpoly(&lat, r))
                    .collect();
                let u_p = BigInt::from_i128((u_star as i128) - (u0 as i128));
                let v_p = BigInt::from_i128((v_star as i128) - (v0 as i128));
                let z1 = polys[0].eval_exact(&u_p, &v_p).is_zero();
                let z2 = polys[1].eval_exact(&u_p, &v_p).is_zero();

                let mut local_rng = SplitMix64::new(task.seed);
                let (roots, partner_j, res_deg) = extract_integer_roots_resultant(
                    &polys,
                    u_eff as i128,
                    v_eff as i128,
                    &mut local_rng,
                );
                let mut curve_rec = false;
                for (ru, rv) in roots {
                    let uu = ru + (u0 as i128);
                    let vv = rv + (v0 as i128);
                    if let Some((rx1, rx2)) = recover_x1_x2_from_uv(uu, vv) {
                        if ((rx1 == x1 && rx2 == x2) || (rx1 == x2 && rx2 == x1))
                            && curve.verify_s3_decomposition(rx1, rx2, q)
                        {
                            curve_rec = true;
                            break;
                        }
                    }
                }
                let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
                let row_json = format!(
                    "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"beta\":{beta:.3},\"x_bound\":{x_bound},\"x1\":{x1},\"x2\":{x2},\"xq\":{xq},\"dim\":{dim},\"hg_ratio_h1\":{ratio1:.6},\"hg_ratio_h2\":{ratio2:.6},\"hg_ok\":{ok1},\"z_vanish_h1\":{z1},\"z_vanish_h2\":{z2},\"partner_j\":{partner_j},\"res_deg\":{res_deg},\"curve_recovered\":{curve_rec},\"wall_ms\":{elapsed_ms:.3}}}",
                    task.c_idx, task.bits, curve.p, curve.order
                );
                (ok1, z1, z2, curve_rec, ratio1, row_json)
            })
        });

        let h_dir = s.spawn(|| {
            par_map(&p1a_dir_tasks, 6, |&(curve, seed)| {
                let x_bound = ((curve.p as f64).powf(cfg.s3_direct_beta))
                    .floor()
                    .max(4.0) as u64;
                let (p1, p2) = find_two_small_points(&curve, x_bound).unwrap();
                let q = curve.add(p1, p2);
                let (x1, x2, xq) = match (p1, p2, q) {
                    (Point::Affine(a, _), Point::Affine(b, _), Point::Affine(c, _)) => (a, b, c),
                    _ => panic!("affine"),
                };
                let x0 = x_bound / 2;
                let x_eff = ((x_bound / 2) + 1) as u128;
                let poly = build_s3_direct_poly(curve.p, curve.a, curve.b, xq);
                let shifted = poly.shift_mod_p(x0, x0, curve.p);
                let mut lat = build_rectangular_bideg2_lattice(
                    &shifted,
                    curve.p,
                    x_eff,
                    x_eff,
                    cfg.s3_direct_m,
                    cfg.s3_direct_t,
                );
                lll_reduce(&mut lat.basis, 0.99);
                let (ratio1, ok1) =
                    howgrave_graham_norm_check(&lat.basis[0], curve.p, cfg.s3_direct_m);
                let polys: Vec<_> = lat
                    .basis
                    .iter()
                    .take(10)
                    .map(|r| row_to_bivpoly(&lat, r))
                    .collect();
                let x1p = BigInt::from_i128((x1 as i128) - (x0 as i128));
                let x2p = BigInt::from_i128((x2 as i128) - (x0 as i128));
                let z1 = polys[0].eval_exact(&x1p, &x2p).is_zero();
                let z2 = polys[1].eval_exact(&x1p, &x2p).is_zero();
                let mut local_rng = SplitMix64::new(seed);
                let (roots, _, _) = extract_integer_roots_resultant(
                    &polys,
                    x_eff as i128,
                    x_eff as i128,
                    &mut local_rng,
                );
                let mut rec = false;
                for (rx1p, rx2p) in roots {
                    let rx1 = (rx1p + x0 as i128) as u64;
                    let rx2 = (rx2p + x0 as i128) as u64;
                    if ((rx1 == x1 && rx2 == x2) || (rx1 == x2 && rx2 == x1))
                        && curve.verify_s3_decomposition(rx1, rx2, q)
                    {
                        rec = true;
                        break;
                    }
                }
                (ok1, z1, z2, rec, ratio1)
            })
        });

        let h_p2a = s.spawn(|| {
            par_map(&p2a_tasks, 16, |task| {
                let curve = task.curve;
                let beta = task.beta;
                let x_bound = ((curve.p as f64).powf(beta)).floor().max(4.0) as u64;
                let (p1, p2) = find_two_small_points(&curve, x_bound).unwrap();
                let q = curve.add(p1, p2);
                let (x1, x2, xq) = match (p1, p2, q) {
                    (Point::Affine(a, _), Point::Affine(b, _), Point::Affine(c, _)) => (a, b, c),
                    _ => panic!("affine"),
                };
                let u_star = (x1 as u128) + (x2 as u128);
                let v_star = (x1 as u128) * (x2 as u128);
                let x_cap = x_bound as u128;
                let u0 = x_cap as u64;
                let v0 = ((x_cap * x_cap) / 2) as u64;
                let u_eff = x_cap;
                let v_eff = (x_cap * x_cap) / 2 + 1;

                let mink_ratio = minkowski_det_ratio_triangular_deg2(
                    curve.p,
                    u_eff,
                    v_eff,
                    cfg.cliff_m,
                    cfg.cliff_t,
                );
                let poly = build_s3_sym_poly(curve.p, curve.a, curve.b, xq);
                let shifted = poly.shift_mod_p(u0, v0, curve.p);
                let mut lat = build_triangular_deg2_lattice(
                    &shifted,
                    curve.p,
                    u_eff,
                    v_eff,
                    cfg.cliff_m,
                    cfg.cliff_t,
                );
                lll_reduce(&mut lat.basis, 0.99);
                let (ratio1, ok1) = howgrave_graham_norm_check(&lat.basis[0], curve.p, cfg.cliff_m);
                let nonconst_ratio = min_nonconstant_hg_ratio(&lat.basis, curve.p, cfg.cliff_m);
                let h1 = row_to_bivpoly(&lat, &lat.basis[0]);
                let h2 = row_to_bivpoly(&lat, &lat.basis[1]);
                let u_p = BigInt::from_i128((u_star as i128) - (u0 as i128));
                let v_p = BigInt::from_i128((v_star as i128) - (v0 as i128));
                let z1 = h1.eval_exact(&u_p, &v_p).is_zero();
                let z2 = h2.eval_exact(&u_p, &v_p).is_zero();
                (
                    task.b_idx,
                    task.bits,
                    ok1,
                    z1,
                    z2,
                    ratio1,
                    nonconst_ratio,
                    mink_ratio,
                )
            })
        });

        (
            h_p1a.join().unwrap(),
            h_dir.join().unwrap(),
            h_p1b.join().unwrap(),
            h_p2a.join().unwrap(),
        )
    });

    let mut p1a_rows = Vec::with_capacity(p1a_res.len());
    let mut p1a_hg_ok = 0usize;
    let mut p1a_z1_ok = 0usize;
    let mut p1a_z2_ok = 0usize;
    let mut p1a_rec_ok = 0usize;
    let mut p1a_max_ratio = 0.0f64;
    for (ok1, z1, z2, rec, r1, rj) in p1a_res {
        if ok1 { p1a_hg_ok += 1; }
        if z1 { p1a_z1_ok += 1; }
        if z2 { p1a_z2_ok += 1; }
        if rec { p1a_rec_ok += 1; }
        if r1 > p1a_max_ratio { p1a_max_ratio = r1; }
        p1a_rows.push(rj);
    }

    let mut p1a_dir_hg_ok = 0usize;
    let mut p1a_dir_z1_ok = 0usize;
    let mut p1a_dir_z2_ok = 0usize;
    let mut p1a_dir_rec_ok = 0usize;
    let mut p1a_dir_max_ratio = 0.0f64;
    for (ok1, z1, z2, rec, r1) in p1a_dir_res {
        if ok1 { p1a_dir_hg_ok += 1; }
        if z1 { p1a_dir_z1_ok += 1; }
        if z2 { p1a_dir_z2_ok += 1; }
        if rec { p1a_dir_rec_ok += 1; }
        if r1 > p1a_dir_max_ratio { p1a_dir_max_ratio = r1; }
    }

    let mut p1b_hg_ok = 0usize;
    let mut p1b_z1_ok = 0usize;
    let mut p1b_z2_ok = 0usize;
    let mut p1b_rec_ok = 0usize;
    let mut p1b_max_ratio = 0.0f64;
    let mut b_rec_cnts = vec![0usize; cfg.p1_deg2_betas.len()];
    let mut b_ratio_sums = vec![0.0f64; cfg.p1_deg2_betas.len()];
    for (b_idx, ok1, z1, z2, rec, r1) in p1b_res {
        if ok1 { p1b_hg_ok += 1; }
        if z1 { p1b_z1_ok += 1; }
        if z2 { p1b_z2_ok += 1; }
        if rec {
            p1b_rec_ok += 1;
            b_rec_cnts[b_idx] += 1;
        }
        if r1 > p1b_max_ratio { p1b_max_ratio = r1; }
        b_ratio_sums[b_idx] += r1;
    }
    let p1b_summary_str: Vec<String> = cfg
        .p1_deg2_betas
        .iter()
        .enumerate()
        .map(|(bi, &b)| {
            format!(
                "{{\"beta\":{b:.3},\"recovered\":{},\"total\":{},\"mean_hg_ratio\":{:.6}}}",
                b_rec_cnts[bi],
                deg2_primes.len(),
                b_ratio_sums[bi] / (deg2_primes.len() as f64)
            )
        })
        .collect();

    let mut p2_cliff_summary_rows = Vec::new();
    for (bi, &beta) in cfg.p2_cliff_betas.iter().enumerate() {
        let mut log10_h1 = Vec::new();
        let mut log10_nc = Vec::new();
        let mut log10_mink = Vec::new();
        let mut nc_32b = Vec::new();
        let mut mink_32b = Vec::new();
        let mut hg_ok_cnt = 0usize;
        let mut z1_cnt = 0usize;
        let mut z2_cnt = 0usize;
        for &(b_idx, bits, ok1, z1, z2, r1, rnc, rmink) in &p2a_res {
            if b_idx != bi {
                continue;
            }
            if ok1 { hg_ok_cnt += 1; }
            if z1 { z1_cnt += 1; }
            if z2 { z2_cnt += 1; }
            log10_h1.push(r1.max(1e-30).log10());
            log10_nc.push(rnc.max(1e-30).log10());
            log10_mink.push(rmink.max(1e-30).log10());
            if bits == 32 {
                nc_32b.push(rnc);
                mink_32b.push(rmink);
            }
        }
        let n_c = log10_h1.len() as f64;
        let gm_h1 = 10f64.powf(log10_h1.iter().sum::<f64>() / n_c);
        let gm_nc = 10f64.powf(log10_nc.iter().sum::<f64>() / n_c);
        let gm_mink = 10f64.powf(log10_mink.iter().sum::<f64>() / n_c);
        let m32_nc = nc_32b.iter().sum::<f64>() / nc_32b.len().max(1) as f64;
        let m32_mink = mink_32b.iter().sum::<f64>() / mink_32b.len().max(1) as f64;
        p2_cliff_summary_rows.push(format!(
            "{{\"beta\":{beta:.3},\"n_curves\":{},\"hg_ok_count\":{hg_ok_cnt},\"z_vanish_h1_count\":{z1_cnt},\"z_vanish_h2_count\":{z2_cnt},\"geom_mean_hg_ratio_h1\":{gm_h1:.6e},\"geom_mean_hg_ratio_nonconst\":{gm_nc:.6e},\"geom_mean_minkowski_ratio\":{gm_mink:.6e},\"mean_32b_nonconst_ratio\":{m32_nc:.6e},\"mean_32b_minkowski_ratio\":{m32_mink:.6e}}}",
            p2_cliff_curves.len()
        ));
    }

    // =========================================================================
    // PANEL 2B: Exhaustive Cold S_3 Relation Density Scan (16 Curves 14..20b, 64 Cold Targets)
    // =========================================================================
    let n_cold_betas = cfg.p2_cold_betas.len();
    let mut cold_sol_totals = vec![0usize; n_cold_betas];
    let mut cold_targets_with_sol = vec![0usize; n_cold_betas];
    let mut cold_expected_totals = vec![0.0f64; n_cold_betas];
    let total_cold_targets = cold_curves.len() * cfg.cold_targets_per_curve;

    for &(_bits, curve) in &cold_curves {
        let max_beta = cfg.p2_cold_betas.iter().copied().fold(0.0f64, f64::max);
        let max_b = ((curve.p as f64).powf(max_beta)).floor() as u64;
        let mut fb_pts: Vec<(u64, Point)> = Vec::new();
        for x in 0..max_b.min(curve.p) {
            if let Some(pt) = curve.lift_x(x) {
                fb_pts.push((x, pt));
            }
        }
        let mut targets = Vec::new();
        for _ in 0..cfg.cold_targets_per_curve {
            let k_q = rng_cold_t.gen_range(2, curve.order - 1);
            targets.push(curve.scalar_mul(k_q, curve.g));
        }

        for (bi, &beta) in cfg.p2_cold_betas.iter().enumerate() {
            let cap = ((curve.p as f64).powf(beta)).floor() as u64;
            let fb = fb_pts.iter().filter(|&&(x, _)| x < cap).count() as f64;
            cold_expected_totals[bi] += (cfg.cold_targets_per_curve as f64)
                * (fb * (fb - 1.0) / 2.0)
                * (4.0 / (curve.order as f64));
        }

        for &q in &targets {
            let xq = match q {
                Point::Affine(x, _) => x,
                Point::Inf => continue,
            };
            let mut target_hits_per_beta = vec![0usize; n_cold_betas];
            for &(x1, p1) in &fb_pts {
                for s1 in [p1, curve.neg(p1)] {
                    let p2 = curve.add(q, curve.neg(s1));
                    if let Point::Affine(x2, _) = p2 {
                        if x1 < x2 && x2 < max_b {
                            debug_assert_eq!(curve.eval_s3_mod_p(x1, x2, xq), 0);
                            let xmax = x2;
                            for (bi, &beta) in cfg.p2_cold_betas.iter().enumerate() {
                                let cap = ((curve.p as f64).powf(beta)).floor() as u64;
                                if xmax < cap {
                                    target_hits_per_beta[bi] += 1;
                                }
                            }
                        }
                    }
                }
            }
            for bi in 0..n_cold_betas {
                if target_hits_per_beta[bi] > 0 {
                    cold_sol_totals[bi] += target_hits_per_beta[bi];
                    cold_targets_with_sol[bi] += 1;
                }
            }
        }
    }

    let mut p2_cold_rows = Vec::new();
    for (bi, &beta) in cfg.p2_cold_betas.iter().enumerate() {
        p2_cold_rows.push(format!(
            "{{\"beta\":{beta:.3},\"total_targets\":{total_cold_targets},\"targets_with_sol\":{},\"total_cold_sols\":{},\"expected_cold_sols\":{:.4}}}",
            cold_targets_with_sol[bi], cold_sol_totals[bi], cold_expected_totals[bi]
        ));
    }

    // =========================================================================
    // PANEL 3A: General S_{m+1} (m = 2..6) Exponential Divergence Table
    // =========================================================================
    let mut p3_higher_rows = Vec::new();
    for &m in &cfg.higher_m_values {
        let d_m = 1u64 << (m - 1);
        let beta_exist = 1.0 / (m as f64);
        let beta_jm = 2.0 / ((m as f64) * ((m + 1) as f64) * (d_m as f64));
        let beta_deg_naive = 1.0 / ((m as f64) * (d_m as f64));
        let beta_univ_oracle = 1.0 / (d_m as f64);
        let ratio_jm_exist = beta_jm / beta_exist;
        let ratio_deg_exist = beta_deg_naive / beta_exist;
        let dead_zone_width = beta_exist - beta_jm;
        let k1_lattice_dim = (d_m + 1).pow(m);
        p3_higher_rows.push(format!(
            "{{\"m\":{m},\"s_poly\":\"S_{}\",\"deg_xi\":{d_m},\"beta_exist\":{beta_exist:.6},\"beta_jm\":{beta_jm:.6},\"beta_deg_naive\":{beta_deg_naive:.6},\"beta_univ_oracle\":{beta_univ_oracle:.6},\"ratio_jm_to_exist\":{ratio_jm_exist:.6},\"ratio_deg_to_exist\":{ratio_deg_exist:.6},\"dead_zone_width\":{dead_zone_width:.6},\"k1_hypercube_dim\":{k1_lattice_dim}}}",
            m + 1
        ));
    }

    // =========================================================================
    // PANEL 3B: Cold W = 16 Pollard Rho Baseline (16 Curves 16..24b, 64 Verified Solves)
    // =========================================================================
    let mut rho_rows = Vec::new();
    let mut rho_log2_n = Vec::new();
    let mut rho_log2_ops30 = Vec::new();
    let mut rho_verified_cnt = 0usize;
    let mut rho_total_cnt = 0usize;
    let mut rho_max_bytes = 0usize;
    let mut rho_total_restarts = 0u32;

    for (c_idx, &(bits, curve)) in rho_curves.iter().enumerate() {
        let mut ops30_sum = 0u64;
        let mut steps_sum = 0u64;
        let mut c_ver = 0usize;
        for _ in 0..cfg.rho_targets_per_curve {
            let k_sec = rng_rt.gen_range(2, curve.order - 1);
            let q = curve.scalar_mul(k_sec, curve.g);
            let res = solve_pollard_rho_w16(&curve, q, &mut rng_rw);
            rho_total_cnt += 1;
            if res.verified && res.recovered_k == k_sec {
                rho_verified_cnt += 1;
                c_ver += 1;
            }
            if res.peak_bytes > rho_max_bytes {
                rho_max_bytes = res.peak_bytes;
            }
            rho_total_restarts += res.restarts;
            ops30_sum += res.ops30;
            steps_sum += res.total_steps;
            rho_log2_n.push((curve.order as f64).log2());
            rho_log2_ops30.push((res.ops30 as f64).log2());
        }
        let mean_ops30 = (ops30_sum as f64) / (cfg.rho_targets_per_curve as f64);
        let mean_steps = (steps_sum as f64) / (cfg.rho_targets_per_curve as f64);
        let s_rho = mean_steps / (curve.order as f64).sqrt();
        rho_rows.push(format!(
            "{{\"curve_idx\":{c_idx},\"bits\":{bits},\"p\":{},\"order\":{},\"verified\":{c_ver},\"targets\":{},\"mean_steps\":{mean_steps:.2},\"mean_ops30\":{mean_ops30:.2},\"steps_over_sqrt_n\":{s_rho:.4},\"peak_bytes\":{rho_max_bytes}}}",
            curve.p, curve.order, cfg.rho_targets_per_curve
        ));
    }
    let _ = n_threads;

    let (alpha_rho, alpha_lo, alpha_hi, alpha_r2) = ols_slope_ci(&rho_log2_n, &rho_log2_ops30);
    let total_wall_s = t_total.elapsed().as_secs_f64();

    let idx_167 = cfg
        .p2_cold_betas
        .iter()
        .position(|&b| (b - 0.167).abs() < 1e-4)
        .unwrap();
    let idx_250 = cfg
        .p2_cold_betas
        .iter()
        .position(|&b| (b - 0.25).abs() < 1e-4)
        .unwrap();
    let idx_500 = cfg
        .p2_cold_betas
        .iter()
        .position(|&b| (b - 0.50).abs() < 1e-4)
        .unwrap();

    let json = format!(
        "{{\n\
         \x20 \"study_id\": \"PRIME-COPPERSMITH-BIVARIATE-SEMAEV-SMALLROOT-20261225\",\n\
         \x20 \"total_wall_s\": {total_wall_s:.4},\n\
         \x20 \"panel1_summary\": {{\n\
         \x20   \"s3_sym_total\": {},\n\
         \x20   \"s3_sym_hg_ok\": {p1a_hg_ok},\n\
         \x20   \"s3_sym_z_vanish_h1\": {p1a_z1_ok},\n\
         \x20   \"s3_sym_z_vanish_h2\": {p1a_z2_ok},\n\
         \x20   \"s3_sym_curve_recovered\": {p1a_rec_ok},\n\
         \x20   \"s3_sym_max_hg_ratio\": {p1a_max_ratio:.6},\n\
         \x20   \"s3_direct_total\": {},\n\
         \x20   \"s3_direct_hg_ok\": {p1a_dir_hg_ok},\n\
         \x20   \"s3_direct_z_vanish_h1\": {p1a_dir_z1_ok},\n\
         \x20   \"s3_direct_z_vanish_h2\": {p1a_dir_z2_ok},\n\
         \x20   \"s3_direct_curve_recovered\": {p1a_dir_rec_ok},\n\
         \x20   \"s3_direct_max_hg_ratio\": {p1a_dir_max_ratio:.6},\n\
         \x20   \"deg2_total\": {},\n\
         \x20   \"deg2_hg_ok\": {p1b_hg_ok},\n\
         \x20   \"deg2_z_vanish_h1\": {p1b_z1_ok},\n\
         \x20   \"deg2_z_vanish_h2\": {p1b_z2_ok},\n\
         \x20   \"deg2_recovered\": {p1b_rec_ok},\n\
         \x20   \"deg2_max_hg_ratio\": {p1b_max_ratio:.6},\n\
         \x20   \"deg2_by_beta\": [{}]\n\
         \x20 }},\n\
         \x20 \"panel1_s3_rows\": [\n    {}\n  ],\n\
         \x20 \"panel2_cliff\": [\n    {}\n  ],\n\
         \x20 \"panel2_cold_scan_summary\": {{\n\
         \x20   \"total_cold_targets\": {total_cold_targets},\n\
         \x20   \"cold_sols_at_beta_1_6\": {},\n\
         \x20   \"cold_targets_with_sol_at_beta_1_6\": {},\n\
         \x20   \"cold_sols_at_beta_1_4\": {},\n\
         \x20   \"cold_targets_with_sol_at_beta_1_4\": {},\n\
         \x20   \"cold_sols_at_beta_1_2\": {},\n\
         \x20   \"cold_targets_with_sol_at_beta_1_2\": {},\n\
         \x20   \"expected_cold_sols_at_beta_1_2\": {:.4}\n\
         \x20 }},\n\
         \x20 \"panel2_cold_scan\": [\n    {}\n  ],\n\
         \x20 \"panel3_higher_sm\": [\n    {}\n  ],\n\
         \x20 \"panel3_rho_summary\": {{\n\
         \x20   \"total_solves\": {rho_total_cnt},\n\
         \x20   \"verified_solves\": {rho_verified_cnt},\n\
         \x20   \"alpha_rho_ols\": {alpha_rho:.6},\n\
         \x20   \"alpha_rho_ci_low\": {alpha_lo:.6},\n\
         \x20   \"alpha_rho_ci_high\": {alpha_hi:.6},\n\
         \x20   \"alpha_rho_r2\": {alpha_r2:.6},\n\
         \x20   \"max_peak_bytes\": {rho_max_bytes},\n\
         \x20   \"total_restarts\": {rho_total_restarts}\n\
         \x20 }},\n\
         \x20 \"panel3_rho_curves\": [\n    {}\n  ]\n\
         }}\n",
        p1a_rows.len(),
        p1_s3_curves.len(),
        deg2_primes.len() * cfg.p1_deg2_betas.len(),
        p1b_summary_str.join(", "),
        p1a_rows.join(",\n    "),
        p2_cliff_summary_rows.join(",\n    "),
        cold_sol_totals[idx_167],
        cold_targets_with_sol[idx_167],
        cold_sol_totals[idx_250],
        cold_targets_with_sol[idx_250],
        cold_sol_totals[idx_500],
        cold_targets_with_sol[idx_500],
        cold_expected_totals[idx_500],
        p2_cold_rows.join(",\n    "),
        p3_higher_rows.join(",\n    "),
        rho_rows.join(",\n    ")
    );

    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    eprintln!(
        "Wave 70B complete in {:.3}s | P1A S3={}/{} (dir={}/{}) | P1B deg2={}/{} | Cold@1/6={} Cold@1/4={} Cold@1/2={} | Rho={}/{} (alpha={:.4})",
        total_wall_s,
        p1a_rec_ok,
        p1a_rows.len(),
        p1a_dir_rec_ok,
        p1_s3_curves.len(),
        p1b_rec_ok,
        deg2_primes.len() * cfg.p1_deg2_betas.len(),
        cold_sol_totals[idx_167],
        cold_sol_totals[idx_250],
        cold_sol_totals[idx_500],
        rho_verified_cnt,
        rho_total_cnt,
        alpha_rho
    );
}
