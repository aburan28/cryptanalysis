#![forbid(unsafe_code)]

use sat_xor_pdp_pricing::{
    binom, encode_pdp_cnf, encode_pdp_cnf_mitm, encode_pdp_msolve, enumerate_pdp, AffinePoint,
    Curve, JacPoint, Rng,
};
use std::env;
use std::fs::{self, File};
use std::hint::black_box;
use std::io::Write;
use std::path::Path;
use std::time::Instant;

fn parse_list_u64(s: &str) -> Vec<u64> {
    s.split(',')
        .filter(|x| !x.is_empty())
        .map(|x| x.trim().parse::<u64>().expect("invalid u64"))
        .collect()
}

fn parse_list_usize(s: &str) -> Vec<usize> {
    s.split(',')
        .filter(|x| !x.is_empty())
        .map(|x| x.trim().parse::<usize>().expect("invalid usize"))
        .collect()
}

fn get_arg(args: &[String], flag: &str, default: &str) -> String {
    for i in 0..args.len() {
        if args[i] == flag && i + 1 < args.len() {
            return args[i + 1].clone();
        }
    }
    default.to_string()
}

fn cmd_calib(args: &[String]) {
    let primes = parse_list_u64(&get_arg(args, "--primes", "4099,16411,65537"));
    let warmup = get_arg(args, "--warmup", "50000")
        .parse::<u64>()
        .expect("invalid warmup");
    let iters = get_arg(args, "--iters", "1000000")
        .parse::<u64>()
        .expect("invalid iters");
    let seed = get_arg(args, "--seed", "2026122201")
        .parse::<u64>()
        .expect("invalid seed");

    let mut rng = Rng::new(seed);
    let mut entries = Vec::new();
    let mut aff_sum = 0.0f64;
    let mut jac_sum = 0.0f64;
    let mut dbl_sum = 0.0f64;

    for &p in &primes {
        let curve = Curve::new(p, 1, 1);
        let p0 = curve.sample_point(&mut rng);
        let p1 = curve.sample_point(&mut rng);
        let jp0 = JacPoint::from_affine(p0);
        let jp1 = JacPoint::from_affine(p1);

        // Warmup affine
        let mut acc_a = p0;
        for _ in 0..warmup {
            acc_a = curve.add_affine(black_box(acc_a), black_box(p1));
        }
        black_box(acc_a);
        let t0 = Instant::now();
        let mut acc_a = p0;
        for _ in 0..iters {
            acc_a = curve.add_affine(black_box(acc_a), black_box(p1));
        }
        let aff_ns = t0.elapsed().as_nanos() as f64 / iters as f64;
        black_box(acc_a);

        // Warmup Jacobian add
        let mut acc_j = jp0;
        for _ in 0..warmup {
            acc_j = curve.add_jac(black_box(acc_j), black_box(jp1));
        }
        black_box(acc_j);
        let t1 = Instant::now();
        let mut acc_j = jp0;
        for _ in 0..iters {
            acc_j = curve.add_jac(black_box(acc_j), black_box(jp1));
        }
        let jac_ns = t1.elapsed().as_nanos() as f64 / iters as f64;
        black_box(acc_j);

        // Warmup Jacobian double
        let mut acc_d = jp0;
        for _ in 0..warmup {
            acc_d = curve.double_jac(black_box(acc_d));
        }
        black_box(acc_d);
        let t2 = Instant::now();
        let mut acc_d = jp0;
        for _ in 0..iters {
            acc_d = curve.double_jac(black_box(acc_d));
        }
        let dbl_ns = t2.elapsed().as_nanos() as f64 / iters as f64;
        black_box(acc_d);

        aff_sum += aff_ns;
        jac_sum += jac_ns;
        dbl_sum += dbl_ns;
        entries.push(format!(
            "{{\"p\":{},\"ns_per_ec_add_affine\":{:.4},\"ns_per_ec_add_jacobian\":{:.4},\"ns_per_ec_double_jacobian\":{:.4}}}",
            p, aff_ns, jac_ns, dbl_ns
        ));
    }

    let n = primes.len() as f64;
    println!(
        "{{\"warmup_iters\":{},\"measure_iters\":{},\"by_prime\":[{}],\"mean_ns_per_ec_add_affine\":{:.4},\"mean_ns_per_ec_add_jacobian\":{:.4},\"mean_ns_per_ec_double_jacobian\":{:.4}}}",
        warmup,
        iters,
        entries.join(","),
        aff_sum / n,
        jac_sum / n,
        dbl_sum / n
    );
}

fn cmd_generate(args: &[String]) {
    let out_dir = get_arg(args, "--out", "instances");
    let seed = get_arg(args, "--seed", "2026122201")
        .parse::<u64>()
        .expect("invalid seed");
    let primes = parse_list_u64(&get_arg(args, "--primes", "4099,16411,65537"));
    let arities = parse_list_usize(&get_arg(args, "--arities", "2,3,4"));
    let fb_sizes = parse_list_usize(&get_arg(args, "--fb-sizes", "6,8,12,16"));
    let sat_per_cell = get_arg(args, "--sat-per-cell", "15")
        .parse::<usize>()
        .expect("invalid sat-per-cell");
    let unsat_per_cell = get_arg(args, "--unsat-per-cell", "15")
        .parse::<usize>()
        .expect("invalid unsat-per-cell");
    let msolve_per_cell = get_arg(args, "--msolve-per-cell", "2")
        .parse::<usize>()
        .expect("invalid msolve-per-cell");
    let encoding = get_arg(args, "--encoding", "mitm");

    let cnf_dir = Path::new(&out_dir).join("cnf");
    let ms_dir = Path::new(&out_dir).join("msolve");
    fs::create_dir_all(&cnf_dir).expect("create cnf dir");
    fs::create_dir_all(&ms_dir).expect("create msolve dir");

    let manifest_path = Path::new(&out_dir).join("manifest.jsonl");
    let mut manifest = File::create(&manifest_path).expect("create manifest");
    let mut rng = Rng::new(seed);
    let mut total = 0usize;

    for &m in &arities {
        for &p in &primes {
            let curve = Curve::new(p, 1, 1);
            for &v in &fb_sizes {
                let c_enum = binom(v + m - 1, m);
                let total_in_cell = sat_per_cell + unsat_per_cell;
                for r in 0..total_in_cell {
                    let is_sat = r < sat_per_cell;
                    let fb = curve.sample_factor_base(&mut rng, v);

                    let (target, gt_sat, gt_checked, witness) = if is_sat {
                        loop {
                            let mut idxs: Vec<usize> =
                                (0..m).map(|_| rng.gen_range(v as u64) as usize).collect();
                            idxs.sort_unstable();
                            let mut acc = AffinePoint::Infinity;
                            for &idx in &idxs {
                                acc = curve.add_affine(
                                    acc,
                                    AffinePoint::Point {
                                        x: fb[idx].0,
                                        y: fb[idx].1,
                                    },
                                );
                            }
                            if let AffinePoint::Point { x, y } = acc {
                                let (sol, checked) = enumerate_pdp(curve, &fb, m, (x, y));
                                assert!(sol.is_some(), "planted SAT must be found by enum");
                                break ((x, y), true, checked, idxs);
                            }
                        }
                    } else {
                        loop {
                            if let AffinePoint::Point { x, y } = curve.sample_point(&mut rng) {
                                let (sol, checked) = enumerate_pdp(curve, &fb, m, (x, y));
                                if sol.is_none() {
                                    break ((x, y), false, checked, Vec::new());
                                }
                            }
                        }
                    };

                    let id = format!("m{}_p{}_v{}_r{:02}_{}", m, p, v, r, if is_sat { "sat" } else { "unsat" });
                    let (cnf_str, nv, nc) = match encoding.as_str() {
                        "bitblast" => encode_pdp_cnf(curve, &fb, m, target),
                        "mitm" => encode_pdp_cnf_mitm(curve, &fb, m, target),
                        other => panic!("unknown encoding: {}", other),
                    };
                    let cnf_path = cnf_dir.join(format!("{}.cnf", id));
                    fs::write(&cnf_path, cnf_str).expect("write cnf");

                    let mut ms_path_str = String::new();
                    let in_ms_sat = is_sat && r < msolve_per_cell;
                    let in_ms_unsat = !is_sat && (r - sat_per_cell) < msolve_per_cell;
                    if (m == 2 || m == 3) && (in_ms_sat || in_ms_unsat) {
                        let ms_str = encode_pdp_msolve(curve, &fb, m, target);
                        let ms_path = ms_dir.join(format!("{}.ms", id));
                        fs::write(&ms_path, ms_str).expect("write msolve");
                        ms_path_str = ms_path.to_string_lossy().into_owned();
                    }

                    let wit_str = witness
                        .iter()
                        .map(|x| x.to_string())
                        .collect::<Vec<_>>()
                        .join(",");
                    writeln!(
                        manifest,
                        "{{\"id\":\"{}\",\"m\":{},\"p\":{},\"v\":{},\"r\":{},\"ground_truth_sat\":{},\"c_enum\":{},\"gt_enum_checked\":{},\"num_vars\":{},\"num_clauses\":{},\"target_x\":{},\"target_y\":{},\"witness\":[{}],\"cnf_path\":\"{}\",\"msolve_path\":\"{}\"}}",
                        id,
                        m,
                        p,
                        v,
                        r,
                        gt_sat,
                        c_enum,
                        gt_checked,
                        nv,
                        nc,
                        target.0,
                        target.1,
                        wit_str,
                        cnf_path.to_string_lossy(),
                        ms_path_str
                    )
                    .expect("write manifest line");
                    total += 1;
                }
            }
        }
    }

    println!("{{\"generated\":{},\"manifest\":\"{}\"}}", total, manifest_path.display());
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: sat_xor_pdp_pricing <calib|generate> [options]");
        std::process::exit(1);
    }
    match args[1].as_str() {
        "calib" => cmd_calib(&args[2..]),
        "generate" => cmd_generate(&args[2..]),
        other => {
            eprintln!("unknown subcommand: {}", other);
            std::process::exit(1);
        }
    }
}
