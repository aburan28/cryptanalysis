//! ZS-1 / ZS-6 milestone 1 runner: the Section 5 degeneration of K. Zhang's
//! preprint against the Stage A nets, on the frozen Stage A panel, as JSON
//! lines; and a `--report` mode that renders the tables of `RESULT.md` from
//! such a file. Protocol: `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs6-degeneration/PROTOCOL.md`.
//!
//!   cargo run --release --example zhang_degeneration -- \
//!     --stage-a ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-a/results.jsonl \
//!     --seed-hex <master> --kmax 400 --commit <head> --out results.jsonl
//!   cargo run --release --example zhang_degeneration -- --report results.jsonl

use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, Write};
use std::time::Instant;

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::zhang_degeneration::{
    build_degeneration, evaluate_quantities, lemma61_denominator, protocol_quantities, section7_roundtrip, summarise, CheckResult,
    Degeneration, LiftRing, Quantity,
};
use cryptanalysis_suite::cryptanalysis::zhang_sphere_sum::{params_for_bits, prime_power_blocks, Curve, F2m, Field, Fp, Net, Pt};
use rand::rngs::SmallRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

#[derive(Parser, Debug)]
struct Args {
    /// Stage A `results.jsonl` (frozen instances).
    #[arg(long, default_value = "")]
    stage_a: String,
    #[arg(long, default_value = "")]
    seed_hex: String,
    /// Truncation: the series have `kmax + 1` coefficients.
    #[arg(long, default_value_t = 400)]
    kmax: usize,
    /// Trailing zero coefficients required to call `G_e` a polynomial.
    #[arg(long, default_value_t = 16)]
    window: usize,
    /// Only instances whose label contains this string.
    #[arg(long, default_value = "")]
    only: String,
    #[arg(long, default_value = "")]
    commit: String,
    #[arg(long, default_value = "")]
    out: String,
    /// Render the tables of RESULT.md from a results file and exit.
    #[arg(long, default_value = "")]
    report: String,
}

fn derive_rng(master: &[u8; 32], label: &str) -> SmallRng {
    let mut h = blake3::Hasher::new_derive_key("isogeny-labs/zhang-zs6-degeneration/v1");
    h.update(master);
    h.update(label.as_bytes());
    let out = h.finalize();
    let mut s = [0u8; 8];
    s.copy_from_slice(&out.as_bytes()[..8]);
    SmallRng::seed_from_u64(u64::from_le_bytes(s))
}

fn odd_part(mut m: u64, ch: u64) -> u64 {
    while m.is_multiple_of(2) {
        m /= 2;
    }
    while ch > 2 && m.is_multiple_of(ch) {
        m /= ch;
    }
    m
}

fn checks_json(cs: &[CheckResult]) -> Value {
    json!(cs.iter().map(|c| json!({"name": c.name, "ok": c.ok, "detail": c.detail})).collect::<Vec<_>>())
}

struct Inst {
    label: String,
    kind: String,
    bits: u32,
    n_e: u64,
    line: Value,
}

fn field_str(v: &Value, k: &str) -> String {
    v.get(k).and_then(|x| x.as_str()).unwrap_or("").to_string()
}

/// Stage A's block pair: the largest sphere block's `(P_j, Q_j)`, else the
/// odd-part image.
#[allow(clippy::type_complexity)]
fn block_pair<F: Field>(curve: &Curve<F>, pp: Pt<F>, qq: Pt<F>, n_e: u64, scan: u64) -> (String, u64, Pt<F>, Pt<F>) {
    let m = odd_part(n_e, curve.f.characteristic());
    let cof = (n_e / m) as i64;
    let p_odd = curve.mul(cof, pp);
    let q_odd = curve.mul(cof, qq);
    let mut best: Option<(u64, Pt<F>, Pt<F>)> = None;
    for n_j in prime_power_blocks(m) {
        let c = (m / n_j) as i64;
        let pj = curve.mul(c, p_odd);
        let qj = curve.mul(c, q_odd);
        if pj.is_some() && n_j > scan && curve.order_brute(pj, scan).is_none() && best.as_ref().is_none_or(|b| n_j > b.0) {
            best = Some((n_j, pj, qj));
        }
    }
    match best {
        Some((n_j, pj, qj)) => ("sphere-block".into(), n_j, pj, qj),
        None => ("odd-part-image".into(), m, p_odd, q_odd),
    }
}

#[allow(clippy::too_many_arguments)]
fn run_one<F: Field>(
    args: &Args,
    master: &[u8; 32],
    inst: &Inst,
    curve: Curve<F>,
    pp: (F::E, F::E),
    qq: (F::E, F::E),
    rand_elem: &(dyn Fn(&mut SmallRng) -> F::E + Sync),
    low_ring: &(dyn Fn(u32) -> LiftRing + Sync),
    field_q: u128,
    out: &mut Vec<Value>,
) {
    let t0 = Instant::now();
    let f = curve.f.clone();
    let prm = params_for_bits(inst.bits);
    let y = prm.y;
    let scan = 8 * prm.a as u64 * prm.b;
    let (pair_kind, order_hint, pj, qj) = block_pair(&curve, Some(pp), Some(qq), inst.n_e, scan);
    let head = |extra: Value| -> Value {
        let mut v = json!({
            "study": "zhang-zs6-degeneration", "label": inst.label, "seed_hex": args.seed_hex, "commit": args.commit,
            "kmax": args.kmax, "window": args.window,
        });
        v.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
        v
    };
    let (Some(pj), Some(qj)) = (pj, qj) else {
        out.push(head(json!({"record": "instance", "excluded": "block pair has Q_j = O or P_j = O"})));
        return;
    };
    let mut net = match Net::<F, i64>::new(curve.clone(), pj, Some(qj)) {
        Ok(n) => n,
        Err(e) => {
            out.push(head(json!({"record": "instance", "excluded": format!("Net::new: {:?}", e)})));
            return;
        }
    };
    let n = args.kmax + 1;
    let mut rng = derive_rng(master, &format!("u|{}", inst.label));
    let built = build_degeneration(&curve, [pj, qj], n, &mut rng, rand_elem, None);
    let (dg, attempts): (Degeneration<F>, u32) = match built {
        Ok(x) => x,
        Err(e) => {
            out.push(head(json!({"record": "instance", "excluded": format!("degeneration: {:?}", e)})));
            return;
        }
    };
    let t_setup = t0.elapsed().as_secs_f64();
    let mut trng = derive_rng(master, &format!("tate-u|{}", inst.label));
    let tate_us = [rand_elem(&mut trng), rand_elem(&mut trng)]; // elements in [2, q): neither 0 nor 1
    let mut checks: Vec<CheckResult> = dg.setup_checks.clone();
    checks.extend(dg.point_checks(&tate_us, args.kmax.min(100) + 1));
    let branches = dg.branches();
    checks.extend(dg.weight_checks(&branches));
    let all_ok = checks.iter().all(|c| c.ok);
    let t_checks = t0.elapsed().as_secs_f64();

    let quantities = protocol_quantities(y);
    let results = evaluate_quantities(&dg, &mut net, &quantities, y, args.window);
    let summary = summarise(&results);

    // stress arm: u_2 = u_1^2 so that Z*_v(0) = 1 on a branch of v = (2, -1)
    let mut srng = derive_rng(master, &format!("u2stress|{}", inst.label));
    let fc = f.clone();
    let square = move |u1: F::E| fc.mul(u1, u1);
    let stress = build_degeneration(&curve, [pj, qj], n, &mut srng, rand_elem, Some(&square));
    let stress_results = match &stress {
        Ok((sdg, _)) => Some(evaluate_quantities(sdg, &mut net, &[Quantity::W((2, -1)), Quantity::C(3, (2, -1))], y, args.window)),
        Err(_) => None,
    };

    // Lemma 6.1 denominators and Section 7 round trip
    let ch = f.characteristic();
    let (mut e_h1, mut e_h2) = (None, None);
    let mut hm = (None, None);
    if let Some((h1, _, v1)) = lemma61_denominator(prm.arad, 1, ch) {
        e_h1 = Some(v1);
        hm.0 = Some(h1);
    }
    if let Some((h2, _, v2)) = lemma61_denominator(prm.arad, 2, ch) {
        e_h2 = Some(v2);
        hm.1 = Some(h2);
    }
    let e_level = e_h1.unwrap_or(0).max(e_h2.unwrap_or(0));
    let e_used = 2 * prm.g * e_level;
    let k_needed_max = results.iter().filter_map(|r| r.k_needed).max().unwrap_or(0);
    let n_nodes = (k_needed_max + 1).max(2);
    let fits = ((n_nodes + n_nodes / 4) as u128) < field_q;
    let rt = if fits {
        let ring = low_ring(e_used);
        let rt = section7_roundtrip(&ring, n_nodes + n_nodes / 4, n_nodes, 0x5eed ^ n_nodes as u64);
        Some(json!({"nodes": rt.nodes, "interpolated_exactly": rt.interpolated_exactly, "recovered": rt.recovered,
                    "nodes_not_divisible": rt.nodes_not_divisible, "m0": ring.m0, "e": ring.e}))
    } else {
        None
    };
    // the same mechanism at precisions e = 1, 2 (M0 = p^2, p^3), whatever the instance needs
    let extra_rt: Vec<Value> = [1u32, 2]
        .iter()
        .map(|&e| {
            let ring = low_ring(e);
            let low = n_nodes.min(100);
            let rt = section7_roundtrip(&ring, low + low / 4, low, 0x7e57 ^ e as u64);
            json!({"e": e, "m0": ring.m0, "nodes": rt.nodes, "low_len": low, "interpolated_exactly": rt.interpolated_exactly,
                   "recovered": rt.recovered, "nodes_not_divisible": rt.nodes_not_divisible})
        })
        .collect();
    let kp_max = results.iter().map(|r| r.k_paper).max().unwrap_or(0);

    out.push(head(json!({
        "record": "instance",
        "kind": inst.kind, "bits": inst.bits, "n": prm.n, "q_minus_1": (field_q - 1) as u64, "pair": pair_kind, "block_order": order_hint,
        "y": y, "y_squared": y * y, "four_y_squared": 4 * y * y, "params": {"a": prm.a, "d": prm.d, "g": prm.g, "arad": prm.arad, "bb": prm.b},
        "u": [f.hex(dg.u[0]), f.hex(dg.u[1])], "u_attempts": attempts, "d_degree": dg.d_deg,
        "checks": checks_json(&checks), "checks_all_ok": all_ok,
        "summary": summary,
        "stress_arm": match (&stress, &stress_results) {
            (Ok((sdg, att)), Some(sr)) => json!({"u": [f.hex(sdg.u[0]), f.hex(sdg.u[1])], "attempts": att,
                "results": sr.iter().map(|r| json!({"quantity": r.quantity.label(), "matched": r.matched, "e_min": r.analysis_e_min, "k_needed": r.k_needed})).collect::<Vec<_>>()}),
            (Err(e), _) => json!({"unavailable": format!("{:?}", e)}),
            _ => json!({"unavailable": "no results"}),
        },
        "lemma61": {"a": prm.arad, "b": prm.b, "h_min_h1": hm.0, "h_min_h2": hm.1, "e_h1": e_h1, "e_h2": e_h2, "e_level": e_level,
                    "tables_2g": 2 * prm.g, "e_used": e_used, "m0_exponent": e_used + 1},
        "section7_roundtrip": rt, "section7_roundtrip_extra_precision": extra_rt,
        "nodes_fit_in_field": fits, "n_nodes_min": n_nodes, "k_paper_max": kp_max, "k_paper_nodes_fit": ((kp_max + 1) as u128) < field_q,
        "wall_setup_s": t_setup, "wall_checks_s": t_checks - t_setup, "wall_s": t0.elapsed().as_secs_f64(),
    })));
    for r in &results {
        out.push(head(json!({
            "record": "quantity", "quantity": r.quantity.label(), "class": r.quantity.kind(),
            "e0": r.e0, "k_paper": r.k_paper, "bound_60s2e0": r.bound_60s2e0, "y_squared": y * y,
            "e_min": r.analysis_e_min, "k_needed": r.k_needed, "deg_at_e0": r.deg_at_e0, "n_min": r.k_needed.map(|k| k + 1),
            "matched": r.matched, "value": r.value_hex, "reference": r.reference_hex, "censored": r.censored,
            "e_min_le_e0": r.analysis_e_min.map(|e| e <= r.e0), "deg_le_60s2e0": r.deg_at_e0.map(|d| d <= r.bound_60s2e0),
        })));
    }
}

fn parse_instances(path: &str, only: &str) -> (Vec<Inst>, String) {
    let bytes = std::fs::read(path).expect("read stage-a results");
    let sha = hex::encode(Sha256::digest(&bytes));
    let mut v = Vec::new();
    for l in BufReader::new(&bytes[..]).lines() {
        let l = l.unwrap();
        let line: Value = serde_json::from_str(&l).unwrap();
        let kind = field_str(&line, "kind");
        if kind != "koblitz" && kind != "fp" {
            continue;
        }
        if line.get("excluded").is_some() {
            continue;
        }
        let label = field_str(&line, "label");
        if !only.is_empty() && !label.contains(only) {
            continue;
        }
        v.push(Inst { label, kind, bits: line["bits"].as_u64().unwrap() as u32, n_e: line["n_e"].as_u64().unwrap(), line });
    }
    (v, sha)
}

fn main() {
    let args = Args::parse();
    if !args.report.is_empty() {
        report(&args.report);
        return;
    }
    assert!(!args.stage_a.is_empty() && !args.out.is_empty() && args.seed_hex.len() == 64, "need --stage-a, --out, --seed-hex");
    let mut master = [0u8; 32];
    master.copy_from_slice(&hex::decode(&args.seed_hex).expect("seed hex"));
    let (insts, sha) = parse_instances(&args.stage_a, &args.only);
    eprintln!("stage-a results sha256 {} ; {} instances", sha, insts.len());
    let all: Vec<Vec<Value>> = insts
        .par_iter()
        .map(|inst| {
            let mut out = Vec::new();
            match inst.kind.as_str() {
                "koblitz" => {
                    let label = &inst.label; // koblitz|a=<a>|m=<m>|rep=<r>
                    let parts: Vec<&str> = label.split('|').collect();
                    let a: u8 = parts[1].trim_start_matches("a=").parse().unwrap();
                    let m: u32 = parts[2].trim_start_matches("m=").parse().unwrap();
                    let f = F2m::toy(m);
                    let curve = Curve::<F2m>::koblitz(f.clone(), a);
                    let pp = (f.from_hex(&field_str(&inst.line, "px")), f.from_hex(&field_str(&inst.line, "py")));
                    let qq = (f.from_hex(&field_str(&inst.line, "qx")), f.from_hex(&field_str(&inst.line, "qy")));
                    assert!(curve.on_curve(pp) && curve.on_curve(qq), "{}: stored points not on the curve", label);
                    let fr = f.clone();
                    let rand_elem = move |r: &mut SmallRng| fr.from_u64(r.gen_range(2..(1u64 << m)));
                    let low = f.low_terms.clone();
                    let low_ring = move |e: u32| LiftRing::binary(m, &low, e);
                    run_one(&args, &master, inst, curve, pp, qq, &rand_elem, &low_ring, 1u128 << m, &mut out);
                }
                _ => {
                    let fld = field_str(&inst.line, "field");
                    let p: u64 = fld.trim_start_matches("F_").parse().unwrap();
                    let cs = field_str(&inst.line, "curve"); // y^2 = x^3 + A x + B
                    let nums: Vec<u64> = cs.split(|c: char| !c.is_ascii_digit()).filter(|s| !s.is_empty()).map(|s| s.parse().unwrap()).collect();
                    // digits in "y^2 = x^3 + A x + B": 2, 3, A, B
                    let (ca, cb) = (nums[2], nums[3]);
                    let fp = Fp::new(p).unwrap();
                    let curve = Curve::<Fp>::short(fp, ca, cb).unwrap();
                    let hx = |k: &str| u64::from_str_radix(&field_str(&inst.line, k), 16).unwrap();
                    let (pp, qq) = ((hx("px"), hx("py")), (hx("qx"), hx("qy")));
                    assert!(curve.on_curve(pp) && curve.on_curve(qq), "{}: stored points not on the curve", inst.label);
                    let rand_elem = move |r: &mut SmallRng| r.gen_range(2..p);
                    let low_ring = move |e: u32| LiftRing::prime(p, e);
                    run_one(&args, &master, inst, curve, pp, qq, &rand_elem, &low_ring, p as u128, &mut out);
                }
            }
            eprintln!("{}: done", inst.label);
            out
        })
        .collect();
    let mut f = OpenOptions::new().create(true).truncate(true).write(true).open(&args.out).unwrap();
    let mut mism = 0usize;
    let mut compared = 0usize;
    let mut cens = 0usize;
    for lines in &all {
        for l in lines {
            if l["record"] == "quantity" {
                match l["matched"].as_bool() {
                    Some(true) => compared += 1,
                    Some(false) => {
                        compared += 1;
                        mism += 1
                    }
                    None => cens += 1,
                }
            }
            writeln!(f, "{}", l).unwrap();
        }
    }
    f.flush().unwrap();
    eprintln!("compared {} mismatches {} censored {}", compared, mism, cens);
}

// ── report mode ─────────────────────────────────────────────────────────────

fn report(path: &str) {
    let rdr = BufReader::new(File::open(path).expect("results"));
    let lines: Vec<Value> = rdr.lines().map(|l| serde_json::from_str(&l.unwrap()).unwrap()).collect();
    let insts: Vec<&Value> = lines.iter().filter(|l| l["record"] == "instance").collect();
    let quants: Vec<&Value> = lines.iter().filter(|l| l["record"] == "quantity").collect();
    let family = |label: &str| -> String {
        let p: Vec<&str> = label.split('|').collect();
        if p[0] == "koblitz" {
            format!("koblitz {} {}", p[1], p[2])
        } else {
            format!("fp {}", p[1])
        }
    };
    println!("### Match table (specialised degenerated value vs Stage A reference, exact in the field)\n");
    println!("| family | instances run | excluded | checks of items 1-4 all ok | values compared | mismatches | censored | stress-arm compared | stress-arm mismatches |");
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|");
    let mut fams: Vec<String> = Vec::new();
    for i in &insts {
        let f = family(i["label"].as_str().unwrap());
        if !fams.contains(&f) {
            fams.push(f);
        }
    }
    let (mut t_run, mut t_ex, mut t_ok, mut t_cmp, mut t_mis, mut t_cen, mut t_sc, mut t_sm) = (0, 0, 0, 0, 0, 0, 0, 0);
    for fam in &fams {
        let is: Vec<&&Value> = insts.iter().filter(|i| family(i["label"].as_str().unwrap()) == *fam).collect();
        let ex = is.iter().filter(|i| i.get("excluded").is_some()).count();
        let run: Vec<&&&Value> = is.iter().filter(|i| i.get("excluded").is_none()).collect();
        let ok = run.iter().filter(|i| i["checks_all_ok"] == true).count();
        let qs: Vec<&&Value> = quants.iter().filter(|q| family(q["label"].as_str().unwrap()) == *fam).collect();
        let cmp = qs.iter().filter(|q| q["matched"].is_boolean()).count();
        let mis = qs.iter().filter(|q| q["matched"] == false).count();
        let cen = qs.iter().filter(|q| q["censored"] == true).count();
        let (mut sc, mut sm) = (0, 0);
        for i in &run {
            if let Some(rs) = i["stress_arm"]["results"].as_array() {
                for r in rs {
                    if r["matched"].is_boolean() {
                        sc += 1;
                    }
                    if r["matched"] == false {
                        sm += 1;
                    }
                }
            }
        }
        println!("| {} | {} | {} | {} | {} | {} | {} | {} | {} |", fam, run.len(), ex, ok, cmp, mis, cen, sc, sm);
        t_run += run.len();
        t_ex += ex;
        t_ok += ok;
        t_cmp += cmp;
        t_mis += mis;
        t_cen += cen;
        t_sc += sc;
        t_sm += sm;
    }
    println!("| **total** | {} | {} | {} | {} | {} | {} | {} | {} |\n", t_run, t_ex, t_ok, t_cmp, t_mis, t_cen, t_sc, t_sm);

    println!("### Per-quantity table (min..max over the instances; `K_needed` = degree of `G` at `e_min`; `K_at_e0` = degree at the paper's `e0`)\n");
    println!("| quantity | e0 (paper) | e_min | e_min/e0 | K_needed | K_at_e0 | 60 s^2 e0 | K_paper (5.2) | censored (of instances) |");
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|");
    let mut names: Vec<String> = Vec::new();
    for q in &quants {
        let n = q["quantity"].as_str().unwrap().to_string();
        if !names.contains(&n) {
            names.push(n);
        }
    }
    let rng = |v: Vec<u64>| -> String {
        match (v.iter().min(), v.iter().max()) {
            (Some(a), Some(b)) if a == b => format!("{}", a),
            (Some(a), Some(b)) => format!("{}..{}", a, b),
            _ => "-".into(),
        }
    };
    for nm in &names {
        let qs: Vec<&&Value> = quants.iter().filter(|q| q["quantity"] == nm.as_str()).collect();
        let g = |k: &str| -> Vec<u64> { qs.iter().filter_map(|q| q[k].as_u64()).collect() };
        let cen = qs.iter().filter(|q| q["censored"] == true).count();
        let e0s = g("e0");
        let ems = g("e_min");
        let ratio = if !ems.is_empty() && !e0s.is_empty() { format!("{:.4}", *ems.iter().max().unwrap() as f64 / e0s[0] as f64) } else { "-".into() };
        println!(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {}/{} |",
            nm,
            rng(e0s),
            rng(ems),
            ratio,
            rng(g("k_needed")),
            rng(g("deg_at_e0")),
            rng(g("bound_60s2e0")),
            rng(g("k_paper")),
            cen,
            qs.len()
        );
    }
    println!("\n### Per-instance K / N / e table against Y^2\n");
    println!("| instance | n | Y | Y^2 | 4Y^2 | max K_needed (uncensored) | N = K+1 | q-1 | N fits | K_paper max | K_paper+1 fits | e_h1 | e_h2 | e_used (2g tables) | M0 | round trip (e_used) | round trip (e = 1, 2) |");
    println!("|---|---:|---:|---:|---:|---:|---:|---:|:--:|---:|:--:|---:|---:|---:|---:|:--:|:--:|");
    let mut fit_pts: Vec<(f64, f64)> = Vec::new();
    for i in &insts {
        if i.get("excluded").is_some() {
            println!("| {} | excluded: {} |", i["label"].as_str().unwrap(), i["excluded"]);
            continue;
        }
        let lab = i["label"].as_str().unwrap();
        let ks: Vec<u64> = quants.iter().filter(|q| q["label"] == lab).filter_map(|q| q["k_needed"].as_u64()).collect();
        let kmax = ks.iter().max().copied().unwrap_or(0);
        let rt = &i["section7_roundtrip"];
        let rts = if rt.is_null() { "n/a (N > q-1)".to_string() } else if rt["interpolated_exactly"] == true && rt["recovered"] == true { "pass".to_string() } else { "FAIL".to_string() };
        let m0 = rt["m0"].as_u64().map(|x| x.to_string()).unwrap_or_else(|| format!("p^{}", i["lemma61"]["m0_exponent"]));
        println!(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            lab,
            i["n"],
            i["y"],
            i["y_squared"],
            i["four_y_squared"],
            kmax,
            i["n_nodes_min"],
            i["q_minus_1"],
            i["nodes_fit_in_field"],
            i["k_paper_max"],
            i["k_paper_nodes_fit"],
            i["lemma61"]["e_h1"],
            i["lemma61"]["e_h2"],
            i["lemma61"]["e_used"],
            m0,
            rts,
            if i["section7_roundtrip_extra_precision"].as_array().is_some_and(|a| !a.is_empty() && a.iter().all(|r| r["interpolated_exactly"] == true && r["recovered"] == true)) { "pass" } else { "FAIL" }
        );
        // descriptive series for the labelled non-D* line: C_{Y,(1,0)}
        if let Some(q) = quants.iter().find(|q| q["label"] == lab && q["class"] == "C" && q["quantity"].as_str().unwrap().starts_with(&format!("C_{}(", i["y"]))) {
            if let (Some(k), Some(n), Some(y2)) = (q["k_needed"].as_f64(), i["n"].as_f64(), i["y_squared"].as_f64()) {
                fit_pts.push((n.sqrt(), (k / y2).log2()));
            }
        }
    }
    println!("\n### Descriptive line (not a measurement of delta)\n");
    let mut ns: Vec<i64> = insts.iter().filter_map(|i| i["n"].as_i64()).collect();
    ns.sort();
    ns.dedup();
    let mut ys: Vec<i64> = insts.iter().filter_map(|i| i["y"].as_i64()).collect();
    ys.sort();
    ys.dedup();
    println!("distinct n present: {:?}; distinct Y present: {:?}; points with an uncensored C_Y(1,0): {}", ns, ys, fit_pts.len());
    let mut by_n: std::collections::BTreeMap<i64, Vec<f64>> = Default::default();
    for (s, v) in &fit_pts {
        by_n.entry((s * s).round() as i64).or_default().push(*v);
    }
    let pts: Vec<(f64, f64)> = by_n.iter().map(|(n, v)| ((*n as f64).sqrt(), v.iter().sum::<f64>() / v.len() as f64)).collect();
    if pts.len() >= 2 {
        let m = pts.len() as f64;
        let (sx, sy) = (pts.iter().map(|p| p.0).sum::<f64>(), pts.iter().map(|p| p.1).sum::<f64>());
        let (sxx, sxy) = (pts.iter().map(|p| p.0 * p.0).sum::<f64>(), pts.iter().map(|p| p.0 * p.1).sum::<f64>());
        let den = m * sxx - sx * sx;
        if den.abs() > 1e-12 {
            let slope = (m * sxy - sx * sy) / den;
            println!("least-squares slope of log2(K_needed(C_Y,(1,0)) / Y^2) against sqrt(n) over {} distinct n: {:.4} (descriptive; the quantity does not depend on n except through Y, so this is not D*)", pts.len(), slope);
        }
    } else {
        println!("fewer than two distinct n with an uncensored C_Y(1,0): no line.");
    }
}
