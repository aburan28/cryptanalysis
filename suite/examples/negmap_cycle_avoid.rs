//! **Does sterile-collision avoidance recover the negation-map restart penalty?**
//!
//! Five arms of single-walk full-table Pollard rho on generic prime-order
//! curves, so the two changes #3102/#3533 conflated can be separated:
//! `base` (fold off), `neg` (fold on, no avoidance), `bounded_point`
//! (#3102's buggy 2-/4-back point match — dodges solves), `bounded_sterile`
//! (the fix at the same 2-/4-back scope — isolates the bug), and `avoid`
//! (full-table sterile, an idealized unbounded oracle). `bounded_point` vs
//! `bounded_sterile` is the pure bug cost; `bounded_sterile` vs `avoid` is the
//! detection-scope effect. On #3099 the `neg` arm
//! realises ~98% of √2 and its restarts grow with size but do not track the
//! speedup; this asks whether escaping those fruitless cycles (at the honest
//! cost of the extra look-ahead additions, which ARE counted) reduces restarts
//! and moves the speedup.
//!
//! Single-walk theory: baseline `S` target `√(π/2) ≈ 1.2533`, ideal neg
//! `√(π/4) ≈ 0.8862`, ideal speedup `√2`. Per-instance `S` is near-exponential,
//! so the report states paired per-instance geomeans with bootstrap CIs and
//! does not read a per-size ranking from one run.
//!
//! ```text
//! cargo run --release --example negmap_cycle_avoid -- 16 18 20 22
//! ```
//! Dev measurement; the `bench.record/v1` run sets `NEGMAP_RAW`.

use std::io::Write;

use cryptanalysis_suite::cryptanalysis::residual_walk::{
    generate_instance, mix64, negation_rho_ops_mode, AvoidMode, Instance,
};

fn fingerprint(inst: &Instance) -> u64 {
    let c = &inst.curve;
    let mut h = 0x0bad_c0de_u64;
    for v in [c.p, c.a, c.b, c.n, c.g.x, c.g.y, inst.q.x, inst.q.y] {
        h = mix64(h ^ v).wrapping_add(v);
    }
    mix64(h)
}

const R: usize = 32;
const MAX_OPS: u64 = 1 << 26;

fn seeds() -> u64 {
    std::env::var("NEGMAP_SEEDS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(1024)
}

/// Extract an unsigned integer field `"key":N` from one flat JSON line.
fn json_u64(line: &str, key: &str) -> Option<u64> {
    let pat = format!("\"{key}\":");
    let start = line.find(&pat)? + pat.len();
    let rest = &line[start..];
    let end = rest.find(|c: char| !c.is_ascii_digit()).unwrap_or(rest.len());
    if end == 0 {
        return None;
    }
    rest[..end].parse().ok()
}

/// Offline self-verification: for each solved row in `NEGMAP_VERIFY`, re-derive
/// the instance from `(bits, seed)`, match its `fp`, and confirm every recorded
/// recovered log satisfies `[recovered]·G == Q` by the group law.
fn verify_raw(path: &str) {
    let text = std::fs::read_to_string(path).expect("open NEGMAP_VERIFY raw");
    let (mut checked, mut rows) = (0u64, 0u64);
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        rows += 1;
        if line.contains("\"censored\":true") {
            continue;
        }
        let bits = json_u64(line, "bits").expect("bits") as u32;
        let seed = json_u64(line, "seed").expect("seed");
        let inst = generate_instance(bits, 1_000 + seed);
        if let Some(fp) = json_u64(line, "fp") {
            assert_eq!(fp, fingerprint(&inst), "fp mismatch bits={bits} seed={seed}");
        }
        for key in [
            "base_recovered", "neg_recovered", "bp_recovered", "bs_recovered", "avoid_recovered",
        ] {
            if let Some(d) = json_u64(line, key) {
                assert!(
                    inst.curve.mul(&inst.curve.g, d) == inst.q,
                    "{key} is NOT a valid log ([d]G != Q) at bits={bits} seed={seed}"
                );
                checked += 1;
            }
        }
    }
    println!("verify: {checked} recovered logs over {rows} rows all satisfy [recovered]·G == Q");
}

fn main() {
    if let Ok(path) = std::env::var("NEGMAP_VERIFY") {
        verify_raw(&path);
        return;
    }
    let sizes: Vec<u32> = std::env::args()
        .skip(1)
        .filter_map(|s| s.parse().ok())
        .filter(|&b| (14..=28).contains(&b))
        .collect();
    let sizes = if sizes.is_empty() {
        vec![16, 18, 20, 22]
    } else {
        sizes
    };

    let mut raw = std::env::var("NEGMAP_RAW")
        .ok()
        .map(|p| std::io::BufWriter::new(std::fs::File::create(p).expect("open NEGMAP_RAW")));

    let n_inst = seeds();
    println!(
        "cycle-avoidance arm — {n_inst} instances/size, r={R}, single-walk full-table rho; neg vs neg+avoid"
    );
    println!("ideal: speedup vs base = √2 = {:.4}; look-ahead additions are counted", 2f64.sqrt());
    println!();
    println!(
        "{:>5} {:>6} {:>9} {:>9} {:>9} {:>14} {:>14} {:>10} {:>9}",
        "bits", "n", "S_base", "S_neg", "S_avoid", "neg gm(b/n)", "avoid gm(b/a)",
        "neg rst", "avd/avdd"
    );

    let mut censored_total = 0u64;
    for bits in sizes {
        let (mut sb, mut sn, mut sa) = (0.0, 0.0, 0.0);
        let (mut lr_neg, mut lr_av) = (0.0, 0.0);
        let (mut neg_rst, mut av_rst, mut av_avd) = (0u64, 0u64, 0u64);
        let mut solved = 0u64;
        for seed in 0..n_inst {
            let inst = generate_instance(bits, 1_000 + seed);
            let sqrt_n = (inst.curve.n as f64).sqrt();
            // Five arms. The two bounded arms isolate the #3102 bug (buggy vs
            // fixed, same 2-/4-back detection scope); the full-table arm adds
            // unbounded (idealized) detection. `avoid` = the fixed full-table arm.
            let base = negation_rho_ops_mode(&inst, R, seed, false, AvoidMode::None, MAX_OPS);
            let neg = negation_rho_ops_mode(&inst, R, seed, true, AvoidMode::None, MAX_OPS);
            let bp = negation_rho_ops_mode(&inst, R, seed, true, AvoidMode::BoundedPoint, MAX_OPS);
            let bs = negation_rho_ops_mode(&inst, R, seed, true, AvoidMode::BoundedSterile, MAX_OPS);
            let avoid = negation_rho_ops_mode(&inst, R, seed, true, AvoidMode::FullTableSterile, MAX_OPS);
            let (Some(base), Some(neg), Some(bp), Some(bs), Some(avoid)) = (base, neg, bp, bs, avoid)
            else {
                censored_total += 1;
                if let Some(w) = raw.as_mut() {
                    writeln!(
                        w,
                        "{{\"bits\":{bits},\"seed\":{seed},\"n\":{},\"fp\":{},\"censored\":true}}",
                        inst.curve.n,
                        fingerprint(&inst)
                    )
                    .expect("write raw");
                }
                continue;
            };
            // Independent group-law verification for every arm: [recovered]·G == Q.
            for (name, r) in [
                ("base", &base), ("neg", &neg), ("bounded_point", &bp),
                ("bounded_sterile", &bs), ("avoid", &avoid),
            ] {
                if inst.curve.mul(&inst.curve.g, r.recovered) != inst.q {
                    eprintln!("WRONG LOG {name} bits={bits} seed={seed} — aborting");
                    std::process::exit(1);
                }
            }
            if let Some(w) = raw.as_mut() {
                writeln!(
                    w,
                    "{{\"bits\":{bits},\"seed\":{seed},\"n\":{},\"fp\":{},\
                     \"base_ops\":{},\"neg_ops\":{},\"bp_ops\":{},\"bs_ops\":{},\"avoid_ops\":{},\
                     \"neg_restarts\":{},\"bp_restarts\":{},\"bs_restarts\":{},\"avoid_restarts\":{},\
                     \"bp_avoided\":{},\"bs_avoided\":{},\"avoid_avoided\":{},\
                     \"base_recovered\":{},\"neg_recovered\":{},\"bp_recovered\":{},\"bs_recovered\":{},\"avoid_recovered\":{}}}",
                    inst.curve.n, fingerprint(&inst),
                    base.group_ops, neg.group_ops, bp.group_ops, bs.group_ops, avoid.group_ops,
                    neg.restarts, bp.restarts, bs.restarts, avoid.restarts,
                    bp.avoided, bs.avoided, avoid.avoided,
                    base.recovered, neg.recovered, bp.recovered, bs.recovered, avoid.recovered
                )
                .expect("write raw");
            }
            sb += base.group_ops as f64 / sqrt_n;
            sn += neg.group_ops as f64 / sqrt_n;
            sa += avoid.group_ops as f64 / sqrt_n;
            lr_neg += (base.group_ops as f64 / neg.group_ops as f64).ln();
            lr_av += (base.group_ops as f64 / avoid.group_ops as f64).ln();
            neg_rst += neg.restarts as u64;
            av_rst += avoid.restarts as u64;
            av_avd += avoid.avoided as u64;
            solved += 1;
        }
        if solved == 0 {
            println!("{bits:>5}   (none converged)");
            continue;
        }
        let f = solved as f64;
        println!(
            "{bits:>5} {solved:>6} {:>9.4} {:>9.4} {:>9.4} {:>14.4} {:>14.4} {:>10} {:>4}/{:<4}",
            sb / f, sn / f, sa / f, (lr_neg / f).exp(), (lr_av / f).exp(),
            neg_rst, av_rst, av_avd
        );
    }
    println!("censored (MAX_OPS) total: {censored_total}");
}
