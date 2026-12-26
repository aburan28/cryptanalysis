//! Stage A runner: brute-force falsification test of the search layer of
//! Zhang's L[1/2] sphere-sum ECDLP algorithm (Sections 3 and 4 only),
//! tailored to the ECC2K-130 family (`y^2 + xy = x^3 + a x^2 + 1` over
//! `GF(2^m)`), with a characteristic-`p` cross-check and single-weight
//! spot checks on the real ECC2K-130 curve.
//!
//! Protocol and seed manifest:
//! `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-a/{PROTOCOL.md,seeds.json}`.
//! Everything random is derived from the manifest's master seed with
//! `blake3::derive_key("isogeny-labs/zhang-stage-a/v1", master || label)`;
//! the first 8 bytes, little endian, seed `rand::rngs::SmallRng`.
//!
//! Output: one JSON object per line (`results.jsonl`), one per instance.

use std::fs::OpenOptions;
use std::io::Write;
use std::time::Instant;

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::zhang_sphere_sum::{
    is_prime_u64, koblitz_order, omega, params, params_for_bits, prime_power_blocks, solve_odd_part, Chain, Column,
    Curve, Ecc2k130, F2m, Field, Fp, Net, NetError, OmegaTable, Params, Path, Pt,
};
use num_bigint::{BigInt, BigUint};
use num_traits::ToPrimitive;
use rand::rngs::SmallRng;
use rand::{Rng, RngCore, SeedableRng};
use serde::Serialize;

#[derive(Parser, Debug)]
struct Args {
    /// Koblitz panel: comma-separated `a:m:replicates` (a in {0,1}).
    #[arg(long, default_value = "0:13:6,1:17:6,0:17:4,0:19:2")]
    koblitz: String,
    /// Prime-field cross-check panel: comma-separated `bits:replicates`.
    #[arg(long, default_value = "12:2,14:2")]
    fp: String,
    /// Number of `j = 1728` full-`l`-torsion absence instances over `F_p`.
    #[arg(long, default_value_t = 1)]
    absence: u32,
    /// Number of ECC2K-130 single-weight spot checks (planted logarithms).
    #[arg(long, default_value_t = 1)]
    ecc2k130_spots: u32,
    /// Master seed, 64 hex characters, from the frozen manifest.
    #[arg(long)]
    seed_hex: String,
    /// Output JSONL path (appended).
    #[arg(long)]
    out: String,
    /// Skip the exhaustive support test P1 (debugging only; the protocol runs it).
    #[arg(long, default_value_t = false)]
    skip_p1: bool,
    /// Resample limit for an inadmissible logarithm (small relation).
    #[arg(long, default_value_t = 20)]
    max_k_resample: u32,
    /// Git commit of the source, recorded verbatim.
    #[arg(long, default_value = "")]
    commit: String,
}

#[derive(Serialize)]
struct Record {
    study: &'static str,
    kind: &'static str,
    label: String,
    seed_hex: String,
    commit: String,
    field: String,
    curve: String,
    bits: u32,
    n_e: u64,
    m: u64,
    blocks: Vec<u64>,
    params: ParamsOut,
    curve_attempts: u32,
    k_resamples: u32,
    px: String,
    py: String,
    qx: String,
    qy: String,
    expected_order: u64,
    expected_log: Option<u64>,
    p1: Vec<P1Out>,
    p2: P2Out,
    control: Option<P2Out>,
    wall_s: f64,
}

#[derive(Serialize)]
struct ParamsOut {
    n: u32,
    a: u32,
    d: u32,
    g: u32,
    arad: u64,
    bb: u64,
    y: u64,
    jstar: u64,
    scan: u64,
}

#[derive(Serialize)]
struct P1Out {
    block: u64,
    order_range: (i64, i64),
    order_nonzero_expected: u64,
    order_violations: Vec<i64>,
    log_range: (i64, i64),
    log_nonzero_expected: u64,
    log_violations: Vec<i64>,
    omega_evals: u64,
    wall_s: f64,
}

#[derive(Serialize)]
struct P2Out {
    control_shift: i64,
    order: u64,
    log: Option<u64>,
    path: Vec<String>,
    k0: Vec<Option<u32>>,
    omega_evals: u64,
    queries: u64,
    bad_witnesses: Vec<i64>,
    order_witnesses: Vec<i64>,
    log_witnesses: Vec<i64>,
    excluded: Vec<String>,
    order_matches: bool,
    log_matches: bool,
    wall_s: f64,
}

#[derive(Serialize)]
struct SpotRecord {
    study: &'static str,
    kind: &'static str,
    label: String,
    seed_hex: String,
    commit: String,
    field: String,
    curve: String,
    r: String,
    generator: (String, String),
    planted_k: String,
    q: (String, String),
    params: ParamsOut,
    chain_steps: usize,
    checks: Vec<SpotCheck>,
    all_pass: bool,
    wall_s: f64,
}

#[derive(Serialize)]
struct SpotCheck {
    column: String,
    index: String,
    expected_nonzero: bool,
    omega_hex: String,
    pass: bool,
    recursive_evals: u64,
    wall_s: f64,
}

fn derive_rng(master: &[u8; 32], label: &str) -> SmallRng {
    let mut h = blake3::Hasher::new_derive_key("isogeny-labs/zhang-stage-a/v1");
    h.update(master);
    h.update(label.as_bytes());
    let out = h.finalize();
    let mut s = [0u8; 8];
    s.copy_from_slice(&out.as_bytes()[..8]);
    SmallRng::seed_from_u64(u64::from_le_bytes(s))
}

fn parse_seed(hex: &str) -> [u8; 32] {
    let bytes = hex::decode(hex).expect("seed-hex must be hex");
    assert_eq!(bytes.len(), 32, "seed-hex must be 32 bytes");
    let mut m = [0u8; 32];
    m.copy_from_slice(&bytes);
    m
}

fn params_out(prm: &Params) -> ParamsOut {
    ParamsOut {
        n: prm.n,
        a: prm.a,
        d: prm.d,
        g: prm.g,
        arad: prm.arad,
        bb: prm.b,
        y: prm.y,
        jstar: prm.jstar,
        scan: 8 * prm.a as u64 * prm.b,
    }
}

fn odd_part(mut m: u64, ch: u64) -> u64 {
    while m % 2 == 0 {
        m /= 2;
    }
    while ch > 2 && m % ch == 0 {
        m /= ch;
    }
    m
}

/// P1 on one sphere block: exhaustive support test of `Omega` on both
/// columns for the block points `(P_j, Q_j)` with annihilator `n_j`, block
/// order `r` and expected logarithm `k` (`None` for absence).
fn p1_support<F: Field>(curve: &Curve<F>, pp: (F::E, F::E), qq: Option<(F::E, F::E)>, n_j: u64, r: u64, k: Option<u64>, prm: &Params) -> P1Out {
    let t0 = Instant::now();
    let f = &curve.f;
    let chain = Chain::from_digits(&BigUint::from(n_j), prm.y);
    let net1: Net<F, i64> = Net::new(curve.clone(), pp, None).expect("admissible rank-1 net");
    let mut tab = OmegaTable::new(net1, chain.clone(), Column::Order);
    let (olo, ohi) = (0i64, 2 * r as i64);
    tab.ensure_range(olo, ohi);
    let mut order_violations = Vec::new();
    let mut order_nz = 0u64;
    for i in olo..=ohi {
        let expect = (i as u64) % r == 0;
        if expect {
            order_nz += 1;
        }
        if !f.is_zero(tab.lookup(i)) != expect {
            order_violations.push(i);
        }
    }
    let mut evals = tab.evals;
    let (llo, lhi) = (0i64, r as i64 - 1);
    let mut log_violations = Vec::new();
    let mut log_nz = 0u64;
    if let Some(qq) = qq {
        let net2: Net<F, i64> = Net::new(curve.clone(), pp, Some(qq)).expect("admissible rank-2 net");
        let mut tab2 = OmegaTable::new(net2, chain, Column::Log);
        tab2.ensure_range(llo, lhi);
        for i in llo..=lhi {
            let expect = k == Some(i as u64);
            if expect {
                log_nz += 1;
            }
            if !f.is_zero(tab2.lookup(i)) != expect {
                log_violations.push(i);
            }
        }
        evals += tab2.evals;
    }
    P1Out {
        block: n_j,
        order_range: (olo, ohi),
        order_nonzero_expected: order_nz,
        order_violations,
        log_range: (llo, lhi),
        log_nonzero_expected: log_nz,
        log_violations,
        omega_evals: evals,
        wall_s: t0.elapsed().as_secs_f64(),
    }
}

fn p2_search<F: Field>(curve: &Curve<F>, pp: Pt<F>, qq: Pt<F>, n_e: u64, prm: &Params, shift: i64, exp_order: u64, exp_log: Option<u64>) -> P2Out {
    let t0 = Instant::now();
    let res = solve_odd_part(curve, pp, qq, n_e, prm, shift);
    let path = res
        .blocks
        .iter()
        .map(|b| match b.path {
            Path::TrivialBase => "trivial".to_string(),
            Path::Enumerated => "enumerated".to_string(),
            Path::Sphere => "sphere".to_string(),
        })
        .collect();
    P2Out {
        control_shift: shift,
        order: res.order,
        log: res.log,
        path,
        k0: res.blocks.iter().map(|b| b.k0).collect(),
        omega_evals: res.blocks.iter().map(|b| b.omega_evals).sum(),
        queries: res.blocks.iter().map(|b| b.queries).sum(),
        bad_witnesses: res.blocks.iter().flat_map(|b| b.bad_witnesses.clone()).collect(),
        order_witnesses: res.blocks.iter().flat_map(|b| b.order_witnesses.clone()).collect(),
        log_witnesses: res.blocks.iter().flat_map(|b| b.log_witnesses.clone()).collect(),
        excluded: res.blocks.iter().filter_map(|b| b.excluded.map(|e| format!("{:?}", e))).collect(),
        order_matches: res.order == exp_order,
        log_matches: res.log == exp_log,
        wall_s: t0.elapsed().as_secs_f64(),
    }
}

/// The sphere blocks of an instance (`N_j` above the small-order scan whose
/// base point image is not `O`), with their block points.
fn sphere_blocks<F: Field>(curve: &Curve<F>, pp: Pt<F>, qq: Pt<F>, n_e: u64, prm: &Params) -> Vec<(u64, (F::E, F::E), Pt<F>)> {
    let m = odd_part(n_e, curve.f.characteristic());
    let cof = (n_e / m) as i64;
    let p_odd = curve.mul(cof, pp);
    let q_odd = curve.mul(cof, qq);
    let scan = 8 * prm.a as u64 * prm.b;
    let mut out = Vec::new();
    for n_j in prime_power_blocks(m) {
        let c = (m / n_j) as i64;
        let pj = curve.mul(c, p_odd);
        let qj = curve.mul(c, q_odd);
        if let Some(pjj) = pj {
            if n_j > scan && curve.order_brute(pj, scan).is_none() {
                out.push((n_j, pjj, qj));
            }
        }
    }
    out
}

/// Odd-part order of `P` and the expected odd-part logarithm `k mod ord`.
fn expected<F: Field>(curve: &Curve<F>, pp: Pt<F>, n_e: u64, k: u64) -> (u64, u64) {
    let m = odd_part(n_e, curve.f.characteristic());
    let cof = (n_e / m) as i64;
    let p_odd = curve.mul(cof, pp);
    let mut ord = 1u64;
    for n_j in prime_power_blocks(m) {
        let pj = curve.mul((m / n_j) as i64, p_odd);
        // order of pj divides the prime power n_j
        let mut o = 1u64;
        let mut acc = pj;
        let mut d = n_j;
        let mut ell = 3u64;
        while ell * ell <= d {
            if d % ell == 0 {
                break;
            }
            ell += 2;
        }
        if ell * ell > d {
            ell = d;
        }
        while acc.is_some() {
            acc = curve.mul(ell as i64, acc);
            o *= ell;
            d /= ell;
            if d == 0 {
                break;
            }
        }
        ord *= o;
    }
    (ord, k % ord)
}

/// Common body: P1 on every sphere block, P2, control, record.
#[allow(clippy::too_many_arguments)]
fn run_instance<F: Field>(
    args: &Args,
    out: &mut dyn Write,
    kind: &'static str,
    label: &str,
    field: String,
    curve_desc: String,
    bits: u32,
    curve: &Curve<F>,
    pp: (F::E, F::E),
    qq: (F::E, F::E),
    n_e: u64,
    exp_order: u64,
    exp_log: Option<u64>,
    prm: &Params,
    curve_attempts: u32,
    k_resamples: u32,
    t0: Instant,
) {
    let f = &curve.f;
    let blocks = prime_power_blocks(odd_part(n_e, f.characteristic()));
    let mut p1 = Vec::new();
    if !args.skip_p1 {
        for (n_j, pj, qj) in sphere_blocks(curve, Some(pp), Some(qq), n_e, prm) {
            // block order: the prime power n_j's prime divides it; for the
            // panel every sphere block has prime order n_j (P_j != O, n_j prime)
            let r = n_j;
            let kj = exp_log.map(|k| k % r);
            p1.push(p1_support(curve, pj, qj, n_j, r, kj, prm));
        }
    }
    let p2 = p2_search(curve, Some(pp), Some(qq), n_e, prm, 0, exp_order, exp_log);
    let control = p2_search(curve, Some(pp), Some(qq), n_e, prm, 1, exp_order, exp_log);
    let rec = Record {
        study: "zhang-stage-a",
        kind,
        label: label.to_string(),
        seed_hex: args.seed_hex.clone(),
        commit: args.commit.clone(),
        field,
        curve: curve_desc,
        bits,
        n_e,
        m: odd_part(n_e, f.characteristic()),
        blocks,
        params: params_out(prm),
        curve_attempts,
        k_resamples,
        px: f.hex(pp.0),
        py: f.hex(pp.1),
        qx: f.hex(qq.0),
        qy: f.hex(qq.1),
        expected_order: exp_order,
        expected_log: exp_log,
        p1,
        p2,
        control: Some(control),
        wall_s: t0.elapsed().as_secs_f64(),
    };
    writeln!(out, "{}", serde_json::to_string(&rec).unwrap()).unwrap();
    out.flush().unwrap();
    eprintln!(
        "{}: order_ok={} log_ok={} path={:?} bad={} p1_viol={} control_log={:?} evals={} wall={:.1}s",
        label,
        rec.p2.order_matches,
        rec.p2.log_matches,
        rec.p2.path,
        rec.p2.bad_witnesses.len(),
        rec.p1.iter().map(|x| x.order_violations.len() + x.log_violations.len()).sum::<usize>(),
        rec.control.as_ref().map(|c| c.log),
        rec.p2.omega_evals,
        rec.wall_s
    );
}

/// Koblitz panel instance: `E_a(F_{2^m})`, random `P` with nontrivial
/// odd-part image, random `k`, `Q = [k]P`.
fn koblitz_instance(args: &Args, master: &[u8; 32], a: u8, m: u32, rep: u32, out: &mut dyn Write) {
    let label = format!("koblitz|a={}|m={}|rep={}", a, m, rep);
    let mut rng = derive_rng(master, &label);
    let t0 = Instant::now();
    let f = F2m::toy(m);
    let curve = Curve::<F2m>::koblitz(f.clone(), a);
    let n_e = koblitz_order(a, m).to_u64().expect("toy order fits u64");
    let prm = params_for_bits(m);
    let modd = odd_part(n_e, 2);
    let cof = (n_e / modd) as i64;
    let pp = loop {
        let x = f.from_u64(rng.gen_range(1..(1u64 << m)));
        if let Some(pt) = curve.lift_x(x) {
            let pt = if rng.gen_bool(0.5) { pt } else { curve.neg(Some(pt)).unwrap() };
            if curve.mul(cof, Some(pt)).is_some() {
                break pt;
            }
        }
    };
    let mut k_resamples = 0u32;
    let (k, qq) = loop {
        let k = rng.gen_range(1..n_e);
        let Some(qq) = curve.mul(k as i64, Some(pp)) else {
            k_resamples += 1;
            continue;
        };
        // admissibility on every sphere block
        let mut ok = true;
        for (_, pj, qj) in sphere_blocks(&curve, Some(pp), Some(qq), n_e, &prm) {
            match qj {
                Some(qjj) => {
                    if Net::<F2m, i64>::new(curve.clone(), pj, Some(qjj)).is_err() {
                        ok = false;
                    }
                }
                None => ok = false, // Q_j = O: trivial block logarithm; resample to keep the sphere path
            }
        }
        if ok {
            break (k, qq);
        }
        k_resamples += 1;
        if k_resamples > args.max_k_resample {
            eprintln!("{}: excluded after {} resamples", label, k_resamples);
            let rec = serde_json::json!({"study": "zhang-stage-a", "kind": "koblitz", "label": label, "excluded": "k resample limit", "k_resamples": k_resamples});
            writeln!(out, "{}", rec).unwrap();
            return;
        }
    };
    let (exp_order, exp_log) = expected(&curve, Some(pp), n_e, k);
    run_instance(
        args,
        out,
        "koblitz",
        &label,
        format!("GF(2^{}) low terms {:?}", m, f.low_terms),
        format!("y^2 + xy = x^3 + {} x^2 + 1", a),
        m,
        &curve,
        pp,
        qq,
        n_e,
        exp_order,
        Some(exp_log),
        &prm,
        1,
        k_resamples,
        t0,
    );
}

fn random_prime(rng: &mut SmallRng, bits: u32) -> u64 {
    loop {
        let c: u64 = rng.gen_range((1u64 << (bits - 1))..(1u64 << bits)) | 1;
        if is_prime_u64(c) {
            return c;
        }
    }
}

/// Prime-field cross-check instance (short Weierstrass, prime odd part).
fn fp_instance(args: &Args, master: &[u8; 32], bits: u32, rep: u32, out: &mut dyn Write) {
    let label = format!("fp|bits={}|rep={}", bits, rep);
    let mut rng = derive_rng(master, &label);
    let t0 = Instant::now();
    let p = random_prime(&mut rng, bits);
    let fp = Fp::new(p).unwrap();
    let prm = params(p);
    let scan = 8 * prm.a as u64 * prm.b;
    let mut attempts = 0u32;
    let (curve, n_e, m) = loop {
        attempts += 1;
        let a = rng.gen_range(0..p);
        let b = rng.gen_range(0..p);
        let Some(c) = Curve::<Fp>::short(fp, a, b) else { continue };
        let n_e = c.count_points();
        if n_e % p == 0 {
            continue;
        }
        let m = odd_part(n_e, p);
        if is_prime_u64(m) && m > scan {
            break (c, n_e, m);
        }
    };
    let cof = (n_e / m) as i64;
    let pp = loop {
        let x = rng.gen_range(0..p);
        if let Some(pt) = curve.lift_x(x) {
            if pt.1 == 0 {
                continue;
            }
            let pt = if rng.gen_bool(0.5) { pt } else { (pt.0, p - pt.1) };
            if curve.mul(cof, Some(pt)).is_some() {
                break pt;
            }
        }
    };
    let mut k_resamples = 0u32;
    let (k, qq) = loop {
        let k = rng.gen_range(1..n_e);
        let Some(qq) = curve.mul(k as i64, Some(pp)) else {
            k_resamples += 1;
            continue;
        };
        let mut ok = true;
        for (_, pj, qj) in sphere_blocks(&curve, Some(pp), Some(qq), n_e, &prm) {
            match qj {
                Some(qjj) => {
                    if Net::<Fp, i64>::new(curve.clone(), pj, Some(qjj)).is_err() {
                        ok = false;
                    }
                }
                None => ok = false,
            }
        }
        if ok {
            break (k, qq);
        }
        k_resamples += 1;
        if k_resamples > args.max_k_resample {
            eprintln!("{}: excluded after {} resamples", label, k_resamples);
            let rec = serde_json::json!({"study": "zhang-stage-a", "kind": "fp", "label": label, "excluded": "k resample limit", "k_resamples": k_resamples, "p": p});
            writeln!(out, "{}", rec).unwrap();
            return;
        }
    };
    let (exp_order, exp_log) = expected(&curve, Some(pp), n_e, k);
    run_instance(
        args,
        out,
        "fp",
        &label,
        format!("F_{}", p),
        format!("y^2 = x^3 + {} x + {}", curve.a4, curve.a6),
        bits,
        &curve,
        pp,
        qq,
        n_e,
        exp_order,
        Some(exp_log),
        &prm,
        attempts,
        k_resamples,
        t0,
    );
}

/// Absence instance over `F_p`: `j = 1728` curve `y^2 = x^3 + c x` over
/// `p = 2 l^2 + 2 l + 1` with Frobenius `(l+1) + l i` in `Z[i]`, so `#E = 2
/// l^2` and `E(F_p)` has full rational `l`-torsion. `P, Q` independent of
/// order `l`: the block `l^2` has no logarithm.
fn absence_instance(args: &Args, master: &[u8; 32], idx: u32, start_ell: &mut u64, out: &mut dyn Write) {
    let label = format!("absence|idx={}", idx);
    let mut rng = derive_rng(master, &label);
    let t0 = Instant::now();
    let (ell, p, prm) = loop {
        let ell = *start_ell;
        *start_ell += 2;
        if !is_prime_u64(ell) {
            continue;
        }
        let p = 2 * ell * ell + 2 * ell + 1;
        if !is_prime_u64(p) {
            continue;
        }
        let prm = params(p);
        if 8 * prm.a as u64 * prm.b < ell {
            break (ell, p, prm);
        }
    };
    let fp = Fp::new(p).unwrap();
    let target = 2 * ell * ell;
    let mut attempts = 0u32;
    let curve = loop {
        attempts += 1;
        let c = rng.gen_range(1..p);
        let Some(cv) = Curve::<Fp>::short(fp, c, 0) else { continue };
        if cv.count_points() == target {
            break cv;
        }
    };
    let n_e = target;
    let random_pt = |rng: &mut SmallRng| loop {
        let x = rng.gen_range(0..p);
        if let Some(pt) = curve.lift_x(x) {
            if pt.1 != 0 {
                return pt;
            }
        }
    };
    let pp = loop {
        let r = random_pt(&mut rng);
        if let Some(po) = curve.mul(2, Some(r)) {
            break po;
        }
    };
    let mut span = std::collections::HashSet::new();
    let mut acc = None;
    for _ in 0..ell {
        acc = curve.add(acc, Some(pp));
        if let Some(pt) = acc {
            span.insert(pt);
        }
    }
    assert!(acc.is_none(), "P must have order l");
    let qq = loop {
        let r = random_pt(&mut rng);
        if let Some(qo) = curve.mul(2, Some(r)) {
            if !span.contains(&qo) {
                match Net::<Fp, i64>::new(curve.clone(), pp, Some(qo)) {
                    Ok(_) => break qo,
                    Err(NetError::SmallRelation(..)) => continue,
                    Err(e) => panic!("{:?}", e),
                }
            }
        }
    };
    let f = &curve.f;
    let p1 = if args.skip_p1 { Vec::new() } else { vec![p1_support(&curve, pp, Some(qq), ell * ell, ell, None, &prm)] };
    let p2 = p2_search(&curve, Some(pp), Some(qq), n_e, &prm, 0, ell, None);
    let k = rng.gen_range(2..ell - 1);
    let q2 = curve.mul(k as i64, Some(pp)).unwrap();
    let companion = p2_search(&curve, Some(pp), Some(q2), n_e, &prm, 0, ell, Some(k));
    let rec = Record {
        study: "zhang-stage-a",
        kind: "absence",
        label: label.clone(),
        seed_hex: args.seed_hex.clone(),
        commit: args.commit.clone(),
        field: format!("F_{}", p),
        curve: format!("y^2 = x^3 + {} x (j = 1728), l = {}", curve.a4, ell),
        bits: 64 - (p - 1).leading_zeros(),
        n_e,
        m: ell * ell,
        blocks: vec![ell * ell],
        params: params_out(&prm),
        curve_attempts: attempts,
        k_resamples: 0,
        px: f.hex(pp.0),
        py: f.hex(pp.1),
        qx: f.hex(qq.0),
        qy: f.hex(qq.1),
        expected_order: ell,
        expected_log: None,
        p1,
        p2,
        control: Some(companion),
        wall_s: t0.elapsed().as_secs_f64(),
    };
    writeln!(out, "{}", serde_json::to_string(&rec).unwrap()).unwrap();
    out.flush().unwrap();
    eprintln!(
        "{}: l={} p={} order_ok={} absence_ok={} bad={} companion_log_ok={} wall={:.1}s",
        label,
        ell,
        p,
        rec.p2.order_matches,
        rec.p2.log_matches,
        rec.p2.bad_witnesses.len(),
        rec.control.as_ref().map(|c| c.log_matches).unwrap_or(false),
        rec.wall_s
    );
}

/// ECC2K-130 spot check: single weights on the real curve with a planted
/// logarithm `k` (public curve, synthetic instance).
fn ecc2k130_spot(args: &Args, master: &[u8; 32], idx: u32, out: &mut dyn Write) {
    let label = format!("ecc2k130|idx={}", idx);
    let mut rng = derive_rng(master, &label);
    let t0 = Instant::now();
    let kc = Ecc2k130::new();
    let c = &kc.curve;
    let f = c.f.clone();
    let pp = kc.generator;
    let mut kb = [0u8; 24];
    rng.fill_bytes(&mut kb);
    let k = BigUint::from_bytes_le(&kb) % &kc.r;
    let kbi = BigInt::from(k.clone());
    let qq = c.mul_big(&kbi, Some(pp)).expect("Q != O");
    let prm = params_for_bits(131);
    let chain = Chain::from_digits(&kc.r, prm.y);
    let rbi = BigInt::from(kc.r.clone());
    let mut checks = Vec::new();
    let mut run = |net: &mut Net<F2m, BigInt>, column: &str, i: BigInt, j: i64, expect: bool| {
        let t = Instant::now();
        net.recursive_evals = 0;
        let o = omega(net, &chain, &(i.clone(), BigInt::from(j)));
        let nz = !f.is_zero(o);
        checks.push(SpotCheck {
            column: column.to_string(),
            index: i.to_string(),
            expected_nonzero: expect,
            omega_hex: f.hex(o),
            pass: nz == expect,
            recursive_evals: net.recursive_evals,
            wall_s: t.elapsed().as_secs_f64(),
        });
    };
    let mut net2: Net<F2m, BigInt> = Net::new(c.clone(), pp, Some(qq)).expect("admissible");
    run(&mut net2, "log", kbi.clone(), -1, true);
    run(&mut net2, "log", &kbi + 1, -1, false);
    run(&mut net2, "log", &kbi - 1, -1, false);
    run(&mut net2, "log", &kbi + &rbi, -1, true);
    let mut net1: Net<F2m, BigInt> = Net::new(c.clone(), pp, None).expect("admissible");
    run(&mut net1, "order", BigInt::from(0), 0, true);
    run(&mut net1, "order", BigInt::from(1), 0, false);
    run(&mut net1, "order", rbi.clone(), 0, true);
    run(&mut net1, "order", &rbi - 1, 0, false);
    let all_pass = checks.iter().all(|c| c.pass);
    let rec = SpotRecord {
        study: "zhang-stage-a",
        kind: "ecc2k130",
        label: label.clone(),
        seed_hex: args.seed_hex.clone(),
        commit: args.commit.clone(),
        field: "GF(2^131), z^131 + z^13 + z^2 + z + 1".to_string(),
        curve: "ECC2K-130: y^2 + xy = x^3 + 1".to_string(),
        r: kc.r.to_string(),
        generator: (f.hex(pp.0), f.hex(pp.1)),
        planted_k: k.to_string(),
        q: (f.hex(qq.0), f.hex(qq.1)),
        params: params_out(&prm),
        chain_steps: chain.steps.len(),
        checks,
        all_pass,
        wall_s: t0.elapsed().as_secs_f64(),
    };
    writeln!(out, "{}", serde_json::to_string(&rec).unwrap()).unwrap();
    out.flush().unwrap();
    eprintln!("{}: all_pass={} checks={} wall={:.1}s", label, rec.all_pass, rec.checks.len(), rec.wall_s);
}

fn main() {
    let args = Args::parse();
    let master = parse_seed(&args.seed_hex);
    let mut out = OpenOptions::new().create(true).append(true).open(&args.out).expect("open output");
    let t0 = Instant::now();
    if !args.koblitz.is_empty() {
        for spec in args.koblitz.split(',') {
            let parts: Vec<u32> = spec.split(':').map(|s| s.trim().parse().expect("a:m:reps")).collect();
            let (a, m, reps) = (parts[0] as u8, parts[1], parts[2]);
            for rep in 0..reps {
                koblitz_instance(&args, &master, a, m, rep, &mut out);
            }
        }
    }
    if !args.fp.is_empty() {
        for spec in args.fp.split(',') {
            let parts: Vec<u32> = spec.split(':').map(|s| s.trim().parse().expect("bits:reps")).collect();
            for rep in 0..parts[1] {
                fp_instance(&args, &master, parts[0], rep, &mut out);
            }
        }
    }
    let mut start_ell = 3001u64;
    for idx in 0..args.absence {
        absence_instance(&args, &master, idx, &mut start_ell, &mut out);
    }
    for idx in 0..args.ecc2k130_spots {
        ecc2k130_spot(&args, &master, idx, &mut out);
    }
    eprintln!("done in {:.1}s", t0.elapsed().as_secs_f64());
}
