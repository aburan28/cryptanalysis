//! LEAD-3 COPRSA panel (local development check, not a benchmark record).
//!
//! Howgrave-Graham partial-`p` recovery on the public RSA-155 modulus and on
//! seeded synthetic 512-bit semiprimes, three lattice reducers, one child
//! process per reduction (so a 10-minute wall cap can kill it).
//!
//! ```text
//! coprsa_panel run   --seeds seeds.json --out results.jsonl [--timeout-secs 600]
//!                    [--roles primary,negative_control,...] [--max-m 5] [--limit N]
//! coprsa_panel cell  --instance rsa155|syn --inst-seed HEX --m M --k K --arm ARM
//! coprsa_panel probe --dim D --bits B --arm ARM [--seed S]
//! ```
//!
//! Every random choice derives from the frozen manifest `seeds.json`
//! (policy `isogeny-labs/experiment-seeds/v1`): the instance seed of a
//! replicate is `SHA-256(policy | base_seed | stream)`, the PRNG is ChaCha12
//! (`rand::rngs::StdRng`, rand 0.8.8).  The attack sees only `n` and the
//! top `k` bits of `p`; correctness is `p·q = n` by one multiplication.

use cryptanalysis_suite::cryptanalysis::factoring::rsa_attacks::{
    coppersmith_partial_p_lattice, coppersmith_partial_p_reach_bits,
    coppersmith_recover_from_reduced, LatticeReduction, COPPERSMITH_DELTA,
};
use cryptanalysis_suite::cryptanalysis::lattice::{gram_determinant, is_lll_reduced};
use num_bigint::{BigInt, BigUint, RandBigInt};
use num_traits::{One, Zero};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::HashSet;
use std::io::{Read, Write};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

const RSA155_N: &str = "10941738641570527421809707322040357612003732945449205990913842131476349984288934784717997257891267332497625752899781833797076537244027146743531593354333897";
const RSA155_P: &str =
    "102639592829741105772054196573991675900716567808038066803341933521790711307779";
const POLICY: &str = "isogeny-labs/experiment-seeds/v1";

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

fn children_cpu_ms() -> f64 {
    let mut ru: libc::rusage = unsafe { std::mem::zeroed() };
    unsafe { libc::getrusage(libc::RUSAGE_CHILDREN, &mut ru) };
    let tv = |t: libc::timeval| t.tv_sec as f64 * 1e3 + t.tv_usec as f64 / 1e3;
    tv(ru.ru_utime) + tv(ru.ru_stime)
}

fn sha256_hex(s: &str) -> String {
    hex::encode(Sha256::digest(s.as_bytes()))
}

/// Deterministic Miller–Rabin (fixed bases): the instance generator must not
/// consume OS randomness.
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

fn seed32(hex_seed: &str) -> [u8; 32] {
    let v = hex::decode(hex_seed).expect("seed hex");
    v.try_into().expect("32-byte seed")
}

/// (n, p, q) with p < q, both 256-bit primes, from a frozen instance seed.
fn synthetic_instance(hex_seed: &str, bits: u64) -> (BigUint, BigUint, BigUint) {
    let mut rng = StdRng::from_seed(seed32(hex_seed));
    loop {
        let a = gen_prime(&mut rng, bits / 2);
        let b = gen_prime(&mut rng, bits / 2);
        if a != b {
            let (p, q) = if a < b { (a, b) } else { (b, a) };
            return (&p * &q, p, q);
        }
    }
}

fn big_bits(basis: &[Vec<BigInt>]) -> u64 {
    basis.iter().flatten().map(|x| x.bits()).max().unwrap_or(0)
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

fn arm_of(name: &str) -> LatticeReduction {
    match name {
        "lll_hp" => LatticeReduction::LllHp,
        "compress" => LatticeReduction::Compress,
        "lll_f64" => LatticeReduction::Lll,
        other => panic!("unknown arm {other}"),
    }
}

/// Child: one (instance, m, k, arm) reduction.  Prints one JSON line.
fn cell_main(args: &[String]) {
    unsafe {
        // 10 GiB address-space guard so a runaway reduction cannot take the host down.
        let lim = libc::rlimit {
            rlim_cur: 10 << 30,
            rlim_max: 10 << 30,
        };
        libc::setrlimit(libc::RLIMIT_AS, &lim);
    }
    let instance = arg(args, "--instance").expect("--instance");
    let m: u32 = arg(args, "--m").expect("--m").parse().unwrap();
    let k: u32 = arg(args, "--k").expect("--k").parse().unwrap();
    let arm_name = arg(args, "--arm").expect("--arm");
    let (n, p, q) = if instance == "rsa155" {
        let n: BigUint = RSA155_N.parse().unwrap();
        let p: BigUint = RSA155_P.parse().unwrap();
        let q = &n / &p;
        assert_eq!(&p * &q, n, "RSA-155 constants");
        (n, p, q)
    } else {
        let bits: u64 = arg(args, "--bits").unwrap_or("512".into()).parse().unwrap();
        synthetic_instance(&arg(args, "--inst-seed").expect("--inst-seed"), bits)
    };
    let pbits = p.bits() as u32;
    let mut rec = json!({
        "instance": instance, "m": m, "k": k, "arm": arm_name,
        "bits_n": n.bits(), "bits_p": pbits,
    });
    if k > pbits {
        rec["status"] = json!("undefined_k_exceeds_bits_of_p");
        rec["success"] = json!(false);
        println!("{rec}");
        return;
    }
    let u = pbits - k;
    // The attack input: n and the top k bits of p.  p itself stays here.
    let p_high = &p >> u as usize;
    let log2_n = log2_biguint(&n);
    let log2_p = log2_biguint(&p);
    rec["unknown_bits"] = json!(u);
    rec["log2_n"] = json!(log2_n);
    rec["theory_asymptotic_bits"] = json!(log2_n / 4.0);
    rec["theory_finite_bits"] = json!(coppersmith_partial_p_reach_bits(
        log2_n,
        log2_p,
        m,
        m,
        COPPERSMITH_DELTA
    ));

    let t_con = Instant::now();
    let mut basis = coppersmith_partial_p_lattice(&n, &p_high, u, m);
    rec["construct_wall_ms"] = json!(t_con.elapsed().as_secs_f64() * 1e3);
    rec["lattice_dim"] = json!(basis.len());
    rec["max_entry_bits_before"] = json!(big_bits(&basis));

    let arm = arm_of(&arm_name);
    let vol_before = gram_determinant(&basis);
    let (c0, w0) = (cpu_ns(), Instant::now());
    let red = catch_unwind(AssertUnwindSafe(|| arm.reduce(&mut basis)));
    let wall = w0.elapsed().as_secs_f64() * 1e3;
    let cpu = (cpu_ns() - c0) as f64 / 1e6;
    rec["reduce_wall_ms"] = json!(wall);
    rec["reduce_cpu_ms"] = json!(cpu);
    let status = match red {
        Ok(Ok(())) => "ok".to_string(),
        Ok(Err(e)) => format!("reduce_err: {e}"),
        Err(_) => "panic".to_string(),
    };
    rec["status"] = json!(status);
    rec["max_entry_bits_after"] = json!(big_bits(&basis));
    // Exact certificate of the reducer's output (not timed, not the reducer's own report).
    rec["lll_reduced_exact"] = json!(is_lll_reduced(&basis, COPPERSMITH_DELTA));
    rec["volume_preserved"] = json!(gram_determinant(&basis) == vol_before);
    let mut success = false;
    if status == "ok" {
        let b0 = basis[0].iter().map(|x| x * x).sum::<BigInt>();
        rec["b0_log2"] = json!(0.5 * log2_biguint(&b0.to_biguint().unwrap_or_default()));
        rec["pm_over_sqrt_d_log2"] = json!(m as f64 * log2_p - 0.5 * (basis.len() as f64).log2());
        let t_rec = Instant::now();
        let r = coppersmith_recover_from_reduced(&n, &p_high, u, &basis);
        rec["recover_wall_ms"] = json!(t_rec.elapsed().as_secs_f64() * 1e3);
        // Instrument check, independent of the lattice code's own report:
        // one multiplication.
        if let (Some(a), Some(b)) = (&r.p, &r.q) {
            success = (a * b) == n && !a.is_one() && !b.is_one();
            rec["matches_true_p"] = json!(a == &p && b == &q);
        }
    }
    rec["success"] = json!(success);
    rec["verified_pq_eq_n"] = json!(success);
    rec["child_total_cpu_ms"] = json!(cpu_ns() as f64 / 1e6);
    println!("{rec}");
}

/// A random unimodular scramble of a small random lattice (entries ~`bits`).
fn probe_main(args: &[String]) {
    let dim: usize = arg(args, "--dim").unwrap_or("12".into()).parse().unwrap();
    let target: u64 = arg(args, "--bits")
        .unwrap_or("4000".into())
        .parse()
        .unwrap();
    let seed: u64 = arg(args, "--seed").unwrap_or("1".into()).parse().unwrap();
    let arm_name = arg(args, "--arm").expect("--arm");
    let mut rng = StdRng::seed_from_u64(seed);
    let mut b: Vec<Vec<BigInt>> = (0..dim)
        .map(|_| (0..dim).map(|_| rng.gen_bigint(16)).collect())
        .collect();
    while big_bits(&b) < target {
        let i = rng.gen_range(0..dim);
        let j = (i + 1 + rng.gen_range(0..dim - 1)) % dim;
        let q = rng.gen_bigint(120);
        let rj = b[j].clone();
        for (x, y) in b[i].iter_mut().zip(rj.iter()) {
            *x += &q * y;
        }
    }
    let before = big_bits(&b);
    let (c0, w0) = (cpu_ns(), Instant::now());
    let r = arm_of(&arm_name).reduce(&mut b);
    println!(
        "{}",
        json!({"dim": dim, "bits_before": before, "bits_after": big_bits(&b), "arm": arm_name,
               "status": format!("{r:?}"), "wall_ms": w0.elapsed().as_secs_f64()*1e3,
               "cpu_ms": (cpu_ns()-c0) as f64/1e6})
    );
}

/// Parent: run the cells of the manifest, one child per reduction.
fn run_main(args: &[String]) {
    let seeds_path = arg(args, "--seeds").expect("--seeds");
    let out_path = arg(args, "--out").expect("--out");
    let timeout = Duration::from_secs(
        arg(args, "--timeout-secs")
            .unwrap_or("600".into())
            .parse()
            .unwrap(),
    );
    let roles: Option<HashSet<String>> =
        arg(args, "--roles").map(|s| s.split(',').map(String::from).collect());
    let max_m: u32 = arg(args, "--max-m")
        .map(|s| s.parse().unwrap())
        .unwrap_or(99);
    let min_rep: u32 = arg(args, "--min-rep")
        .map(|s| s.parse().unwrap())
        .unwrap_or(0);
    let max_rep: u32 = arg(args, "--max-rep")
        .map(|s| s.parse().unwrap())
        .unwrap_or(999);
    let arms_filter: Option<HashSet<String>> =
        arg(args, "--arms").map(|s| s.split(',').map(String::from).collect());
    let limit: usize = arg(args, "--limit")
        .map(|s| s.parse().unwrap())
        .unwrap_or(usize::MAX);
    let manifest: Value =
        serde_json::from_str(&std::fs::read_to_string(&seeds_path).unwrap()).unwrap();
    let base = manifest["base_seed_hex"].as_str().unwrap().to_string();
    let exe = std::env::current_exe().unwrap();

    let mut done: HashSet<String> = HashSet::new();
    if let Ok(s) = std::fs::read_to_string(&out_path) {
        for line in s.lines() {
            if let Ok(v) = serde_json::from_str::<Value>(line) {
                done.insert(format!(
                    "{}|{}",
                    v["cell_id"].as_str().unwrap_or(""),
                    v["arm"].as_str().unwrap_or("")
                ));
            }
        }
    }
    let mut out = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(&out_path)
        .unwrap();
    let mut launched = 0usize;
    for cell in manifest["cells"].as_array().unwrap() {
        let role = cell["role"].as_str().unwrap();
        if roles.as_ref().is_some_and(|r| !r.contains(role)) {
            continue;
        }
        let m = cell["m"].as_u64().unwrap() as u32;
        let rep = cell["replicate"].as_u64().unwrap() as u32;
        if m > max_m || rep < min_rep || rep > max_rep {
            continue;
        }
        // Provenance: the recorded seeds must be the policy derivation.
        let stream = cell["stream"].as_str().unwrap();
        let want = sha256_hex(&format!("{POLICY}|{base}|{stream}"));
        assert_eq!(
            cell["cell_seed_hex"].as_str().unwrap(),
            want,
            "cell seed for {stream}"
        );
        let inst_stream = cell["instance_stream"].as_str().unwrap();
        let inst_seed = sha256_hex(&format!("{POLICY}|{base}|{inst_stream}"));
        assert_eq!(
            cell["instance_seed_hex"].as_str().unwrap(),
            inst_seed,
            "instance seed for {inst_stream}"
        );

        for (pos, arm) in cell["arm_order"].as_array().unwrap().iter().enumerate() {
            let arm = arm.as_str().unwrap();
            if arms_filter.as_ref().is_some_and(|a| !a.contains(arm)) {
                continue;
            }
            let cell_id = cell["cell_id"].as_str().unwrap();
            if done.contains(&format!("{cell_id}|{arm}")) {
                continue;
            }
            if launched >= limit {
                return;
            }
            launched += 1;
            let k = cell["k"].as_u64().unwrap();
            let cpu_before = children_cpu_ms();
            let t0 = Instant::now();
            let mut child = Command::new(&exe)
                .args([
                    "cell",
                    "--instance",
                    cell["instance"].as_str().unwrap(),
                    "--inst-seed",
                    &inst_seed,
                    "--bits",
                    &cell["bits"].to_string(),
                    "--m",
                    &m.to_string(),
                    "--k",
                    &k.to_string(),
                    "--arm",
                    arm,
                ])
                .stdout(Stdio::piped())
                .stderr(Stdio::piped())
                .spawn()
                .unwrap();
            let mut timed_out = false;
            let status = loop {
                match child.try_wait().unwrap() {
                    Some(s) => break s,
                    None => {
                        if t0.elapsed() > timeout {
                            let _ = child.kill();
                            timed_out = true;
                            break child.wait().unwrap();
                        }
                        std::thread::sleep(Duration::from_millis(25));
                    }
                }
            };
            let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            let cpu_ms = children_cpu_ms() - cpu_before;
            let mut so = String::new();
            let mut se = String::new();
            child.stdout.take().unwrap().read_to_string(&mut so).ok();
            child.stderr.take().unwrap().read_to_string(&mut se).ok();
            let mut rec: Value = if timed_out {
                json!({"status": "timeout", "success": false, "instance": cell["instance"], "m": m, "k": k, "arm": arm})
            } else {
                so.lines()
                    .rev()
                    .find_map(|l| serde_json::from_str::<Value>(l).ok())
                    .unwrap_or_else(|| {
                        json!({"status": format!("child_failed: {status}"), "success": false,
                               "stderr_tail": se.chars().rev().take(300).collect::<String>().chars().rev().collect::<String>(),
                               "instance": cell["instance"], "m": m, "k": k, "arm": arm})
                    })
            };
            rec["cell_id"] = cell["cell_id"].clone();
            rec["stream"] = cell["stream"].clone();
            rec["role"] = cell["role"].clone();
            rec["replicate"] = json!(rep);
            rec["order_pos"] = json!(pos);
            rec["cell_seed_hex"] = cell["cell_seed_hex"].clone();
            rec["process_wall_ms"] = json!(wall_ms);
            rec["process_cpu_ms"] = json!(cpu_ms);
            rec["timeout_secs"] = json!(timeout.as_secs());
            writeln!(out, "{rec}").unwrap();
            out.flush().unwrap();
            eprintln!(
                "{} {} status={} success={} wall={:.0}ms",
                cell_id, arm, rec["status"], rec["success"], wall_ms
            );
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("run") => run_main(&args),
        Some("cell") => cell_main(&args),
        Some("probe") => probe_main(&args),
        _ => {
            eprintln!("usage: coprsa_panel run|cell|probe ... (see source header)");
            std::process::exit(2);
        }
    }
}
