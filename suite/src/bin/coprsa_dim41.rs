//! LEAD-3 COPRSA item 3: one Howgrave-Graham partial-`p` lattice at m = 20,
//! t = m (dimension 41), reduced by one arm per process.  Local development
//! check, not a benchmark record, [pcc:unverified].  Test-free by design.
//!
//! ```text
//! coprsa_dim41 params --instance rsa155|syn [--inst-seed HEX] [--bits 512] --m M
//! coprsa_dim41 run    --instance rsa155|syn [--inst-seed HEX] [--bits 512] --m M --u U
//!                     --arm lll_compress|lll_reduce_hp --prefix PATH [--export-only]
//! ```
//!
//! `run` prints one JSON line per stage and flushes each, so a hard wall cap
//! that kills the process during the exactness certificate or the root
//! search still leaves the reduction timing on disk:
//! `constructed` -> `reduced` -> `certified` -> `recovered`.  The lattice is
//! written to `PREFIX.lattice.txt` (one row per line, integers separated by
//! single spaces) and, after reduction, the reduced basis to
//! `PREFIX.reduced.txt`.  The attack sees only `n` and the top
//! `bits(p) - U` bits of `p`; success is `p*q = n` by one multiplication.
//! Instance streams follow `isogeny-labs/experiment-seeds/v1`:
//! `seed32 = SHA-256(policy | base_seed_hex | stream)`, ChaCha12 `StdRng`.

use cryptanalysis_suite::cryptanalysis::factoring::rsa_attacks::{
    coppersmith_partial_p_lattice, coppersmith_partial_p_reach_bits,
    coppersmith_recover_from_reduced, LatticeReduction, COPPERSMITH_DELTA,
};
use cryptanalysis_suite::cryptanalysis::lattice::{gram_determinant, is_lll_reduced};
use num_bigint::{BigInt, BigUint, RandBigInt};
use num_traits::{One, Zero};
use rand::rngs::StdRng;
use rand::SeedableRng;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::io::Write;
use std::time::Instant;

const RSA155_N: &str = "10941738641570527421809707322040357612003732945449205990913842131476349984288934784717997257891267332497625752899781833797076537244027146743531593354333897";
const RSA155_P: &str =
    "102639592829741105772054196573991675900716567808038066803341933521790711307779";

fn arg(args: &[String], key: &str) -> Option<String> {
    args.iter()
        .position(|a| a == key)
        .and_then(|i| args.get(i + 1))
        .cloned()
}

fn cpu_ns() -> u64 {
    let mut ts = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    unsafe { libc::clock_gettime(libc::CLOCK_PROCESS_CPUTIME_ID, &mut ts) };
    ts.tv_sec as u64 * 1_000_000_000 + ts.tv_nsec as u64
}

fn is_probable_prime(n: &BigUint) -> bool {
    let small: [u32; 24] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
    ];
    if n < &BigUint::from(2u32) {
        return false;
    }
    for &s in &small {
        let sb = BigUint::from(s);
        if n == &sb {
            return true;
        }
        if (n % &sb).is_zero() {
            return false;
        }
    }
    let one = BigUint::one();
    let nm1 = n - &one;
    let s = nm1.trailing_zeros().unwrap_or(0);
    let d = &nm1 >> s;
    'w: for &a in &small {
        let mut x = BigUint::from(a).modpow(&d, n);
        if x == one || x == nm1 {
            continue;
        }
        for _ in 1..s {
            x = (&x * &x) % n;
            if x == nm1 {
                continue 'w;
            }
        }
        return false;
    }
    true
}

fn gen_prime(rng: &mut StdRng, bits: u64) -> BigUint {
    loop {
        let mut c = rng.gen_biguint(bits);
        c |= BigUint::one() << (bits - 1);
        c |= BigUint::one();
        if is_probable_prime(&c) {
            return c;
        }
    }
}

/// Same generator as `coprsa_panel`'s `synthetic_instance` (copied, not shared).
fn synthetic_instance(hex_seed: &str, bits: u64) -> (BigUint, BigUint, BigUint) {
    let v = hex::decode(hex_seed).expect("seed hex");
    let seed: [u8; 32] = v.try_into().expect("32-byte seed");
    let mut rng = StdRng::from_seed(seed);
    loop {
        let a = gen_prime(&mut rng, bits / 2);
        let b = gen_prime(&mut rng, bits / 2);
        if a != b {
            let (p, q) = if a < b { (a, b) } else { (b, a) };
            return (&p * &q, p, q);
        }
    }
}

fn log2_biguint(x: &BigUint) -> f64 {
    let b = x.bits();
    if b <= 1000 {
        num_traits::ToPrimitive::to_f64(x).unwrap().log2()
    } else {
        let sh = b - 64;
        num_traits::ToPrimitive::to_f64(&(x >> sh as usize))
            .unwrap()
            .log2()
            + sh as f64
    }
}

fn big_bits(basis: &[Vec<BigInt>]) -> u64 {
    basis.iter().flatten().map(|x| x.bits()).max().unwrap_or(0)
}

fn instance(args: &[String]) -> (BigUint, BigUint, BigUint) {
    match arg(args, "--instance").expect("--instance").as_str() {
        "rsa155" => {
            let n: BigUint = RSA155_N.parse().unwrap();
            let p: BigUint = RSA155_P.parse().unwrap();
            let q = &n / &p;
            assert_eq!(&p * &q, n, "RSA-155 constants");
            (n, p, q)
        }
        "syn" => {
            let bits: u64 = arg(args, "--bits").unwrap_or("512".into()).parse().unwrap();
            synthetic_instance(&arg(args, "--inst-seed").expect("--inst-seed"), bits)
        }
        other => panic!("unknown instance {other}"),
    }
}

fn emit(v: Value) {
    let mut o = std::io::stdout().lock();
    writeln!(o, "{v}").unwrap();
    o.flush().unwrap();
}

fn serialize(basis: &[Vec<BigInt>]) -> String {
    let mut s = String::new();
    for row in basis {
        let line: Vec<String> = row.iter().map(|x| x.to_string()).collect();
        s.push_str(&line.join(" "));
        s.push('\n');
    }
    s
}

fn sha256_hex(s: &str) -> String {
    hex::encode(Sha256::digest(s.as_bytes()))
}

fn params_main(args: &[String]) {
    let (n, p, q) = instance(args);
    let m: u32 = arg(args, "--m").expect("--m").parse().unwrap();
    let log2_n = log2_biguint(&n);
    let log2_p = log2_biguint(&p);
    let finite = coppersmith_partial_p_reach_bits(log2_n, log2_p, m, m, COPPERSMITH_DELTA);
    emit(json!({
        "n_dec": n.to_string(), "n_bits": n.bits(), "p_bits": p.bits(), "q_bits": q.bits(),
        "p_dec": p.to_string(), "p_times_q_is_n": (&p * &q) == n,
        "log2_n": log2_n, "log2_p": log2_p, "m": m, "t": m, "dim": 2 * m + 1,
        "delta": COPPERSMITH_DELTA,
        "theory_asymptotic_bits": log2_n / 4.0,
        "theory_finite_bits": finite,
        "u_frozen_floor_minus_2": finite.floor() as i64 - 2,
    }));
}

fn run_main(args: &[String]) {
    unsafe {
        // 10 GiB address-space guard (same as coprsa_panel).
        let lim = libc::rlimit {
            rlim_cur: 10 << 30,
            rlim_max: 10 << 30,
        };
        libc::setrlimit(libc::RLIMIT_AS, &lim);
    }
    let (n, p, q) = instance(args);
    let m: u32 = arg(args, "--m").expect("--m").parse().unwrap();
    let u: u32 = arg(args, "--u").expect("--u").parse().unwrap();
    let arm_name = arg(args, "--arm").unwrap_or("export".into());
    let prefix = arg(args, "--prefix").expect("--prefix");
    let export_only = args.iter().any(|a| a == "--export-only");
    let pbits = p.bits() as u32;
    let k = pbits - u;
    let p_high = &p >> u as usize;
    let log2_n = log2_biguint(&n);
    let log2_p = log2_biguint(&p);
    let t_con = Instant::now();
    let mut basis = coppersmith_partial_p_lattice(&n, &p_high, u, m);
    let construct_ms = t_con.elapsed().as_secs_f64() * 1e3;
    let text = serialize(&basis);
    std::fs::write(format!("{prefix}.lattice.txt"), &text).unwrap();
    emit(json!({
        "stage": "constructed", "arm": arm_name, "m": m, "t": m, "u": u, "k_known": k,
        "dim": basis.len(), "max_entry_bits": big_bits(&basis),
        "lattice_sha256": sha256_hex(&text), "construct_wall_ms": construct_ms,
        "theory_finite_bits": coppersmith_partial_p_reach_bits(log2_n, log2_p, m, m, COPPERSMITH_DELTA),
        "theory_asymptotic_bits": log2_n / 4.0,
    }));
    if export_only {
        return;
    }
    let arm = match arm_name.as_str() {
        "lll_compress" => LatticeReduction::Compress,
        "lll_reduce_hp" => LatticeReduction::LllHp,
        other => panic!("unknown arm {other}"),
    };
    let vol_before = gram_determinant(&basis);
    let (c0, w0) = (cpu_ns(), Instant::now());
    let red = arm.reduce(&mut basis);
    let wall = w0.elapsed().as_secs_f64();
    let cpu = (cpu_ns() - c0) as f64 / 1e9;
    let status = match &red {
        Ok(()) => "ok".to_string(),
        Err(e) => format!("reduce_err: {e}"),
    };
    emit(json!({
        "stage": "reduced", "arm": arm_name, "status": status,
        "reduce_wall_s": wall, "reduce_cpu_s": cpu,
        "max_entry_bits_after": big_bits(&basis),
    }));
    let reduced_text = serialize(&basis);
    std::fs::write(format!("{prefix}.reduced.txt"), &reduced_text).unwrap();
    // Exactness certificate and volume check: not part of the reduction timing.
    let (cc0, cw0) = (cpu_ns(), Instant::now());
    let exact = is_lll_reduced(&basis, COPPERSMITH_DELTA);
    let vol_ok = gram_determinant(&basis) == vol_before;
    emit(json!({
        "stage": "certified", "arm": arm_name, "lll_reduced_exact": exact,
        "volume_preserved": vol_ok, "reduced_sha256": sha256_hex(&reduced_text),
        "certify_wall_s": cw0.elapsed().as_secs_f64(), "certify_cpu_s": (cpu_ns() - cc0) as f64 / 1e9,
    }));
    let mut success = false;
    let mut matches_true = Value::Null;
    let mut b0_log2 = Value::Null;
    let (rc0, rw0) = (cpu_ns(), Instant::now());
    if red.is_ok() {
        let b0 = basis[0].iter().map(|x| x * x).sum::<BigInt>();
        b0_log2 = json!(0.5 * log2_biguint(&b0.to_biguint().unwrap_or_default()));
        let r = coppersmith_recover_from_reduced(&n, &p_high, u, &basis);
        if let (Some(a), Some(b)) = (&r.p, &r.q) {
            success = (a * b) == n && !a.is_one() && !b.is_one();
            matches_true = json!(a == &p && b == &q);
        }
    }
    emit(json!({
        "stage": "recovered", "arm": arm_name, "success": success, "verified_pq_eq_n": success,
        "matches_true_p": matches_true, "b0_log2": b0_log2,
        "pm_over_sqrt_d_log2": m as f64 * log2_p - 0.5 * (basis.len() as f64).log2(),
        "recover_wall_s": rw0.elapsed().as_secs_f64(), "recover_cpu_s": (cpu_ns() - rc0) as f64 / 1e9,
        "child_total_cpu_s": cpu_ns() as f64 / 1e9,
    }));
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("params") => params_main(&args),
        Some("run") => run_main(&args),
        _ => {
            eprintln!("usage: coprsa_dim41 params|run ... (see source header)");
            std::process::exit(2);
        }
    }
}
