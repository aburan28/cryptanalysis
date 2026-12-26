#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

const MASTER_SEED: u64 = 2026122201;
const GENERATOR: u64 = 3;
const PRIMES: [u64; 2] = [65537, 131713];
const M_VALUES: [usize; 2] = [2, 3];
const K_VALUES: [usize; 3] = [3, 4, 5];
const SAT_PER_CELL: usize = 10;
const UNSAT_PER_CELL: usize = 10;
const DEFAULT_MSOLVE: &str = "/home/adamburan/.local/bin/msolve";

#[derive(Clone, Copy)]
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn next_range(&mut self, upper: usize) -> usize {
        (self.next_u64() % (upper as u64)) as usize
    }
}

fn cell_seed(p: u64, m: usize, k: usize) -> u64 {
    MASTER_SEED
        .wrapping_add(p.wrapping_mul(17))
        .wrapping_add((m as u64).wrapping_mul(1009))
        .wrapping_add((k as u64).wrapping_mul(97))
}

fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 1;
    }
    true
}

fn build_coset(p: u64, k: usize, g: u64) -> (Vec<u64>, u64) {
    let order = 1usize << k;
    assert_eq!((p - 1) % (order as u64), 0, "2^k must divide p - 1");
    let mut base = 2u64;
    let omega = loop {
        let cand = pow_mod(base, (p - 1) / (order as u64), p);
        if pow_mod(cand, (order / 2) as u64, p) == p - 1 {
            break cand;
        }
        base += 1;
        assert!(base < p, "no primitive 2^k-th root of unity found");
    };
    let c_v = pow_mod(g, order as u64, p);
    let mut coset = Vec::with_capacity(order);
    let mut cur = g % p;
    for _ in 0..order {
        coset.push(cur);
        cur = mul_mod(cur, omega, p);
    }
    (coset, c_v)
}

fn all_multiset_sums(coset: &[u64], m: usize, p: u64) -> BTreeSet<u64> {
    let mut sums = BTreeSet::new();
    match m {
        2 => {
            for i in 0..coset.len() {
                for j in i..coset.len() {
                    sums.insert(add_mod(coset[i], coset[j], p));
                }
            }
        }
        3 => {
            for i in 0..coset.len() {
                for j in i..coset.len() {
                    let s2 = add_mod(coset[i], coset[j], p);
                    for &cl in coset.iter().skip(j) {
                        sums.insert(add_mod(s2, cl, p));
                    }
                }
            }
        }
        _ => panic!("unsupported m={m}"),
    }
    sums
}

// Multivariate polynomial in e1, e2, e3 over F_p.
type MPoly = BTreeMap<[u8; 3], u64>;

fn mp_add(a: &MPoly, b: &MPoly, p: u64) -> MPoly {
    let mut out = a.clone();
    for (&k, &v) in b {
        let nv = add_mod(*out.get(&k).unwrap_or(&0), v, p);
        if nv == 0 {
            out.remove(&k);
        } else {
            out.insert(k, nv);
        }
    }
    out
}

fn mp_neg(a: &MPoly, p: u64) -> MPoly {
    let mut out = MPoly::new();
    for (&k, &v) in a {
        if v != 0 {
            out.insert(k, sub_mod(0, v, p));
        }
    }
    out
}

fn mp_sub(a: &MPoly, b: &MPoly, p: u64) -> MPoly {
    mp_add(a, &mp_neg(b, p), p)
}

fn mp_mul(a: &MPoly, b: &MPoly, p: u64) -> MPoly {
    let mut out = MPoly::new();
    for (&k1, &v1) in a {
        for (&k2, &v2) in b {
            let k = [k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2]];
            let prod = mul_mod(v1, v2, p);
            let nv = add_mod(*out.get(&k).unwrap_or(&0), prod, p);
            if nv == 0 {
                out.remove(&k);
            } else {
                out.insert(k, nv);
            }
        }
    }
    out
}

fn mp_const(c: u64, p: u64) -> MPoly {
    let mut out = MPoly::new();
    let v = c % p;
    if v != 0 {
        out.insert([0, 0, 0], v);
    }
    out
}

fn mp_var(idx: usize) -> MPoly {
    let mut k = [0u8; 3];
    k[idx] = 1;
    let mut out = MPoly::new();
    out.insert(k, 1);
    out
}

#[cfg(test)]
fn mp_eval(a: &MPoly, vals: [u64; 3], p: u64) -> u64 {
    let mut total = 0u64;
    for (&k, &v) in a {
        let mut term = v;
        for idx in 0..3 {
            if k[idx] > 0 {
                term = mul_mod(term, pow_mod(vals[idx], k[idx] as u64, p), p);
            }
        }
        total = add_mod(total, term, p);
    }
    total
}

fn mp_format(a: &MPoly, names: &[&str; 3]) -> String {
    if a.is_empty() {
        return "0".to_string();
    }
    let mut terms = Vec::with_capacity(a.len());
    for (&k, &v) in a.iter().rev() {
        let mut parts = vec![v.to_string()];
        for idx in 0..3 {
            if k[idx] == 1 {
                parts.push(names[idx].to_string());
            } else if k[idx] > 1 {
                parts.push(format!("{}^{}", names[idx], k[idx]));
            }
        }
        terms.push(parts.join("*"));
    }
    terms.join(" + ")
}

fn reduce_mod_n(mut coeffs: Vec<MPoly>, m: usize, p: u64) -> Vec<MPoly> {
    let e1 = mp_var(0);
    let e2 = mp_var(1);
    let e3 = mp_var(2);
    while coeffs.len() > m {
        let lead = coeffs.pop().unwrap();
        if lead.is_empty() {
            continue;
        }
        let len = coeffs.len();
        if m == 2 {
            // X^2 = e1*X - e2
            coeffs[len - 1] = mp_add(&coeffs[len - 1], &mp_mul(&lead, &e1, p), p);
            coeffs[len - 2] = mp_sub(&coeffs[len - 2], &mp_mul(&lead, &e2, p), p);
        } else if m == 3 {
            // X^3 = e1*X^2 - e2*X + e3
            coeffs[len - 1] = mp_add(&coeffs[len - 1], &mp_mul(&lead, &e1, p), p);
            coeffs[len - 2] = mp_sub(&coeffs[len - 2], &mp_mul(&lead, &e2, p), p);
            coeffs[len - 3] = mp_add(&coeffs[len - 3], &mp_mul(&lead, &e3, p), p);
        } else {
            panic!("unsupported m={m}");
        }
    }
    while coeffs.len() < m {
        coeffs.push(MPoly::new());
    }
    coeffs
}

fn compute_x_pow_2k_mod_n(m: usize, k: usize, p: u64) -> Vec<MPoly> {
    let mut r = vec![MPoly::new(); m];
    r[1] = mp_const(1, p); // R_0 = X
    for _ in 0..k {
        let mut sq = vec![MPoly::new(); 2 * m - 1];
        for i in 0..m {
            if r[i].is_empty() {
                continue;
            }
            for j in 0..m {
                if r[j].is_empty() {
                    continue;
                }
                let prod = mp_mul(&r[i], &r[j], p);
                sq[i + j] = mp_add(&sq[i + j], &prod, p);
            }
        }
        r = reduce_mod_n(sq, m, p);
    }
    r
}

fn gen_frob_chain_ms(m: usize, k: usize, p: u64, c_v: u64, target: u64) -> String {
    match m {
        2 => {
            let mut vars = vec!["e1".to_string(), "e2".to_string()];
            for j in 1..k {
                vars.push(format!("a{j}"));
            }
            for j in 1..k {
                vars.push(format!("b{j}"));
            }
            let mut eqs = vec![
                format!("e1 - {target}"),
                "a1 - e1".to_string(),
                "b1 + e2".to_string(),
            ];
            for j in 1..(k - 1) {
                eqs.push(format!("a{} - a{j}^2*e1 - 2*a{j}*b{j}", j + 1));
                eqs.push(format!("b{} - b{j}^2 + a{j}^2*e2", j + 1));
            }
            let last = k - 1;
            eqs.push(format!("a{last}^2*e1 + 2*a{last}*b{last}"));
            eqs.push(format!("b{last}^2 - a{last}^2*e2 - {c_v}"));
            format!("{}\n{p}\n{}\n", vars.join(", "), eqs.join(",\n"))
        }
        3 => {
            let mut vars = vec!["e1".to_string(), "e2".to_string(), "e3".to_string()];
            for j in 2..k {
                vars.push(format!("a{j}"));
            }
            for j in 2..k {
                vars.push(format!("b{j}"));
            }
            for j in 2..k {
                vars.push(format!("c{j}"));
            }
            let mut eqs = vec![
                format!("e1 - {target}"),
                "a2 - e1*e3".to_string(),
                "b2 - e3 + e1*e2".to_string(),
                "c2 - e1^2 + e2".to_string(),
            ];
            for j in 2..(k - 1) {
                let (a, b, c) = (format!("a{j}"), format!("b{j}"), format!("c{j}"));
                eqs.push(format!(
                    "a{} - {a}^2 - 2*{b}*{c}*e3 - {c}^2*e1*e3",
                    j + 1
                ));
                eqs.push(format!(
                    "b{} - 2*{a}*{b} + 2*{b}*{c}*e2 + {c}^2*e1*e2 - {c}^2*e3",
                    j + 1
                ));
                eqs.push(format!(
                    "c{} - {b}^2 - 2*{a}*{c} - 2*{b}*{c}*e1 - {c}^2*e1^2 + {c}^2*e2",
                    j + 1
                ));
            }
            let last = k - 1;
            let (a, b, c) = (
                format!("a{last}"),
                format!("b{last}"),
                format!("c{last}"),
            );
            eqs.push(format!("{a}^2 + 2*{b}*{c}*e3 + {c}^2*e1*e3 - {c_v}"));
            eqs.push(format!("2*{a}*{b} - 2*{b}*{c}*e2 - {c}^2*e1*e2 + {c}^2*e3"));
            eqs.push(format!(
                "{b}^2 + 2*{a}*{c} + 2*{b}*{c}*e1 + {c}^2*e1^2 - {c}^2*e2"
            ));
            format!("{}\n{p}\n{}\n", vars.join(", "), eqs.join(",\n"))
        }
        _ => panic!("unsupported m={m}"),
    }
}

fn gen_flat_sym_ms_from_rem(m: usize, p: u64, c_v: u64, target: u64, rem: &[MPoly]) -> String {
    let names = ["e1", "e2", "e3"];
    let vars: Vec<&str> = names[..m].to_vec();
    let mut eqs = vec![format!("e1 - {target}")];
    let c0 = mp_sub(&rem[0], &mp_const(c_v, p), p);
    eqs.push(mp_format(&c0, &names));
    for r in rem.iter().skip(1) {
        eqs.push(mp_format(r, &names));
    }
    format!("{}\n{p}\n{}\n", vars.join(", "), eqs.join(",\n"))
}

fn compute_x_pow_2k_mod_n_sub_e1(m: usize, k: usize, p: u64, target: u64) -> Vec<MPoly> {
    let e1 = mp_const(target, p);
    let e2 = mp_var(1);
    let e3 = mp_var(2);
    let mut r = vec![MPoly::new(); m];
    r[1] = mp_const(1, p);
    for _ in 0..k {
        let mut sq = vec![MPoly::new(); 2 * m - 1];
        for i in 0..m {
            if r[i].is_empty() {
                continue;
            }
            for j in 0..m {
                if r[j].is_empty() {
                    continue;
                }
                sq[i + j] = mp_add(&sq[i + j], &mp_mul(&r[i], &r[j], p), p);
            }
        }
        while sq.len() > m {
            let lead = sq.pop().unwrap();
            if lead.is_empty() {
                continue;
            }
            let len = sq.len();
            if m == 2 {
                sq[len - 1] = mp_add(&sq[len - 1], &mp_mul(&lead, &e1, p), p);
                sq[len - 2] = mp_sub(&sq[len - 2], &mp_mul(&lead, &e2, p), p);
            } else {
                sq[len - 1] = mp_add(&sq[len - 1], &mp_mul(&lead, &e1, p), p);
                sq[len - 2] = mp_sub(&sq[len - 2], &mp_mul(&lead, &e2, p), p);
                sq[len - 3] = mp_add(&sq[len - 3], &mp_mul(&lead, &e3, p), p);
            }
        }
        while sq.len() < m {
            sq.push(MPoly::new());
        }
        r = sq;
    }
    r
}

fn gen_point_chain_ms(m: usize, k: usize, p: u64, c_v: u64, target: u64) -> String {
    let mut vars = Vec::new();
    for i in 1..=m {
        vars.push(format!("x{i}"));
    }
    for i in 1..=m {
        for j in 1..k {
            vars.push(format!("z{i}_{j}"));
        }
    }
    let sum_x: Vec<String> = (1..=m).map(|i| format!("x{i}")).collect();
    let mut eqs = vec![format!("{} - {target}", sum_x.join(" + "))];
    for i in 1..=m {
        eqs.push(format!("z{i}_1 - x{i}^2"));
        for j in 1..(k - 1) {
            eqs.push(format!("z{i}_{} - z{i}_{j}^2", j + 1));
        }
        eqs.push(format!("z{i}_{}^2 - {c_v}", k - 1));
    }
    format!("{}\n{p}\n{}\n", vars.join(", "), eqs.join(",\n"))
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct MsolveMetrics {
    sat: bool,
    d_wall: u64,
    max_rows: u64,
    max_cols: u64,
    wall_ms: f64,
    rc: i32,
}

fn parse_msolve_stderr(stderr: &str) -> (u64, u64, u64) {
    let mut max_deg = 0u64;
    let mut max_rows = 0u64;
    let mut max_cols = 0u64;
    for line in stderr.lines() {
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let (Ok(d), Ok(r), Ok(c)) = (
                toks[0].parse::<u64>(),
                toks[3].parse::<u64>(),
                toks[5].parse::<u64>(),
            ) {
                if d > max_deg {
                    max_deg = d;
                }
                if c > max_cols {
                    max_cols = c;
                    max_rows = r;
                }
            }
        }
    }
    (max_deg, max_rows, max_cols)
}

fn run_msolve(msolve_bin: &str, text: &str, tmp_path: &Path) -> MsolveMetrics {
    fs::write(tmp_path, text).expect("write temp .ms file");
    let t0 = Instant::now();
    let out = Command::new(msolve_bin)
        .args(["-v", "2", "-t", "1", "-f"])
        .arg(tmp_path)
        .output()
        .expect("run msolve");
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let stdout = String::from_utf8_lossy(&out.stdout);
    let stderr = String::from_utf8_lossy(&out.stderr);
    let sat = stdout.trim_start().starts_with("[0,");
    let (d_wall, max_rows, max_cols) = parse_msolve_stderr(&stderr);
    MsolveMetrics {
        sat,
        d_wall,
        max_rows,
        max_cols,
        wall_ms,
        rc: out.status.code().unwrap_or(-1),
    }
}

fn binom(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut res = 1u128;
    for i in 0..k {
        res = res * ((n - i) as u128) / ((i + 1) as u128);
    }
    res
}

fn write_macaulay_table(path: &Path) {
    let mut csv = String::from(
        "m,k,arm,n_vars_raw,n_vars_after_lin,n_eqs,max_eq_deg,est_d_reg,macaulay_cols\n",
    );
    for m in [2usize, 3, 4] {
        for k in [3usize, 4, 5] {
            // frob_chain_mod_n
            let aux_steps = if m == 2 { k - 1 } else { k - 2 };
            let n_raw_f = m + m * aux_steps;
            let n_lin_f = n_raw_f - 1; // e1 = t
            let n_eqs_f = 1 + m * (aux_steps + 1);
            let deg_f = if m == 2 { 3 } else { 4 };
            let dreg_f = m + aux_steps + 1;
            csv.push_str(&format!(
                "{m},{k},frob_chain_mod_n,{n_raw_f},{n_lin_f},{n_eqs_f},{deg_f},{dreg_f},{}\n",
                binom(n_lin_f + dreg_f, dreg_f)
            ));

            // flat_sym_poly
            let n_raw_s = m;
            let n_lin_s = m - 1;
            let n_eqs_s = 1 + m;
            let deg_s = 1usize << k;
            let dreg_s = (1usize << (k - 1)) + m - 1;
            csv.push_str(&format!(
                "{m},{k},flat_sym_poly,{n_raw_s},{n_lin_s},{n_eqs_s},{deg_s},{dreg_s},{}\n",
                binom(n_lin_s + dreg_s, dreg_s)
            ));

            // point_level_chain
            let n_raw_p = m * k;
            let n_lin_p = n_raw_p - 1;
            let n_eqs_p = 1 + m * k;
            let deg_p = 2;
            let dreg_p = m + k;
            csv.push_str(&format!(
                "{m},{k},point_level_chain,{n_raw_p},{n_lin_p},{n_eqs_p},{deg_p},{dreg_p},{}\n",
                binom(n_lin_p + dreg_p, dreg_p)
            ));

            // chained_s3 (reference: m-2 intermediate curve points + m root x_i, flat membership)
            let n_raw_c = m + m.saturating_sub(2);
            let n_lin_c = n_raw_c;
            let n_eqs_c = (m - 1) + m;
            let deg_c = (1usize << k).max(4);
            let dreg_c = (1usize << (k - 1)) + m.saturating_sub(2) + 2;
            csv.push_str(&format!(
                "{m},{k},chained_s3,{n_raw_c},{n_lin_c},{n_eqs_c},{deg_c},{dreg_c},{}\n",
                binom(n_lin_c + dreg_c, dreg_c)
            ));
        }
    }
    fs::write(path, csv).expect("write macaulay_analytical.csv");
}

fn run_gf2_probe(msolve_bin: &str, out_path: &Path, tmp_path: &Path) {
    // Binary GF(2) linearized subspace probe: L_V(X) = X^{2^k} + X (defines F_{2^k} subset of algebraic closure)
    // m = 2, k in {3, 4}: compare frob_chain_mod_n vs flat_sym_poly vs point_level_chain over GF(2)
    let mut csv = String::from("m,k,arm,target,sat_msolve,d_wall,max_rows,max_cols,wall_ms,rc\n");
    for k in [3usize, 4] {
        let m = 2usize;
        // Over GF(2), N(X) = X^2 + e1*X + e2, X^2 = e1*X + e2
        // Linearized polynomial L(X) = X^{2^k} + X = 0 (all roots in F_{2^k})
        // Target: e1 = 1 (nonzero sum -> SAT since 0 + 1 = 1 in F_{2^k})
        let target = 1u64;
        // (a) frob_chain_mod_n over GF(2): R_j = a_j*X + b_j, R_{j+1} = R_j^2 mod N
        // Since char = 2: (a*X + b)^2 = a^2*X^2 + b^2 = a^2*e1*X + (a^2*e2 + b^2)
        let mut vars_a = vec!["e1".to_string(), "e2".to_string()];
        for j in 1..k {
            vars_a.push(format!("a{j}"));
        }
        for j in 1..k {
            vars_a.push(format!("b{j}"));
        }
        let mut eqs_a = vec![
            format!("e1 + {target}"),
            "a1 + e1".to_string(),
            "b1 + e2".to_string(),
        ];
        for j in 1..(k - 1) {
            eqs_a.push(format!("a{} + a{j}^2*e1", j + 1));
            eqs_a.push(format!("b{} + b{j}^2 + a{j}^2*e2", j + 1));
        }
        let last = k - 1;
        // R_k = X^{2^k} mod N must equal X (i.e. a_k = 1, b_k = 0)
        eqs_a.push(format!("a{last}^2*e1 + 1"));
        eqs_a.push(format!("b{last}^2 + a{last}^2*e2"));
        let txt_a = format!("{}\n2\n{}\n", vars_a.join(", "), eqs_a.join(",\n"));
        let met_a = run_msolve(msolve_bin, &txt_a, tmp_path);
        csv.push_str(&format!(
            "{m},{k},frob_chain_mod_n,{target},{},{},{},{},{:.3},{}\n",
            met_a.sat, met_a.d_wall, met_a.max_rows, met_a.max_cols, met_a.wall_ms, met_a.rc
        ));

        // (b) flat_sym_poly over GF(2) using exact char-2 reduction
        let rem = compute_x_pow_2k_mod_n(2, k, 2);
        let names = ["e1", "e2", "e3"];
        let c0 = mp_format(&rem[0], &names);
        let c1 = mp_format(&mp_add(&rem[1], &mp_const(1, 2), 2), &names);
        let txt_b = format!("e1, e2\n2\ne1 + {target},\n{c0},\n{c1}\n");
        let met_b = run_msolve(msolve_bin, &txt_b, tmp_path);
        csv.push_str(&format!(
            "{m},{k},flat_sym_poly,{target},{},{},{},{},{:.3},{}\n",
            met_b.sat, met_b.d_wall, met_b.max_rows, met_b.max_cols, met_b.wall_ms, met_b.rc
        ));

        // (c) point_level_chain over GF(2)
        let mut vars_c = vec!["x1".to_string(), "x2".to_string()];
        for i in 1..=2 {
            for j in 1..k {
                vars_c.push(format!("z{i}_{j}"));
            }
        }
        let mut eqs_c = vec![format!("x1 + x2 + {target}")];
        for i in 1..=2 {
            eqs_c.push(format!("z{i}_1 + x{i}^2"));
            for j in 1..(k - 1) {
                eqs_c.push(format!("z{i}_{} + z{i}_{j}^2", j + 1));
            }
            eqs_c.push(format!("z{i}_{}^2 + x{i}", k - 1));
        }
        let txt_c = format!("{}\n2\n{}\n", vars_c.join(", "), eqs_c.join(",\n"));
        let met_c = run_msolve(msolve_bin, &txt_c, tmp_path);
        csv.push_str(&format!(
            "{m},{k},point_level_chain,{target},{},{},{},{},{:.3},{}\n",
            met_c.sat, met_c.d_wall, met_c.max_rows, met_c.max_cols, met_c.wall_ms, met_c.rc
        ));
    }
    fs::write(out_path, csv).expect("write gf2_probe.csv");
}

#[derive(Default)]
struct ArmStats {
    n: usize,
    bijection_ok: usize,
    sum_d_wall: f64,
    sum_max_rows: f64,
    sum_max_cols: f64,
    sum_wall_ms: f64,
    min_cols: u64,
    max_cols: u64,
}

fn log2_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let num: f64 = xs.iter().zip(ys.iter()).map(|(x, y)| (x - mx) * (y - my)).sum();
    let den: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    if den == 0.0 { 0.0 } else { num / den }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_dir = args
        .get(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(".."));
    let msolve_bin = args.get(2).map(|s| s.as_str()).unwrap_or(DEFAULT_MSOLVE);
    fs::create_dir_all(&out_dir).expect("create out_dir");

    let tmp_path = out_dir.join(".tmp_input.ms");
    let cells_path = out_dir.join("cells.csv");
    let summary_path = out_dir.join("results-summary.json");
    let macaulay_path = out_dir.join("macaulay_analytical.csv");
    let gf2_path = out_dir.join("gf2_probe.csv");

    // Pre-compute flat_sym_poly remainders only once per (p, m, k); for m=3 substitute e1 = target directly (exact same ideal).

    let mut csv = String::from(
        "p,m,k,target_idx,kind,target,arm,ground_truth_sat,msolve_sat,bijection_ok,d_wall,max_rows,max_cols,wall_ms,rc\n",
    );

    let mut cell_stats: BTreeMap<(u64, usize, usize, String), ArmStats> = BTreeMap::new();
    let mut pooled_cols: BTreeMap<(usize, usize, String), Vec<u64>> = BTreeMap::new();
    let mut pooled_dwall: BTreeMap<(usize, usize, String), Vec<u64>> = BTreeMap::new();
    let mut pooled_wall: BTreeMap<(usize, usize, String), Vec<f64>> = BTreeMap::new();

    let mut total_runs = 0usize;
    let mut total_bijection_ok = 0usize;
    let mut total_rc_ok = 0usize;

    let t_suite = Instant::now();

    for &p in &PRIMES {
        assert!(is_prime(p));
        for &m in &M_VALUES {
            for &k in &K_VALUES {
                let (coset, c_v) = build_coset(p, k, GENERATOR);
                let sat_sums = all_multiset_sums(&coset, m, p);
                let mut rng = SplitMix64(cell_seed(p, m, k));

                let mut targets: Vec<(usize, &str, u64, bool)> = Vec::with_capacity(SAT_PER_CELL + UNSAT_PER_CELL);
                for idx in 0..SAT_PER_CELL {
                    let mut s = 0u64;
                    for _ in 0..m {
                        s = add_mod(s, coset[rng.next_range(coset.len())], p);
                    }
                    targets.push((idx, "SAT", s, true));
                }
                for idx in 0..UNSAT_PER_CELL {
                    loop {
                        let cand = rng.next_range(p as usize) as u64;
                        if !sat_sums.contains(&cand) {
                            targets.push((idx, "UNSAT", cand, false));
                            break;
                        }
                    }
                }

                // Pre-compute symbolic remainder for m=2 (fast for all k); for m=3 use exact e1=target substitution
                let rem_sym_m2 = if m == 2 {
                    Some(compute_x_pow_2k_mod_n(2, k, p))
                } else {
                    None
                };

                for &(idx, kind, target, truth) in &targets {
                    // Arm 1: frob_chain_mod_n
                    let txt_frob = gen_frob_chain_ms(m, k, p, c_v, target);
                    // Arm 2: flat_sym_poly
                    let txt_flat = if let Some(ref rem) = rem_sym_m2 {
                        gen_flat_sym_ms_from_rem(2, p, c_v, target, rem)
                    } else {
                        let rem = compute_x_pow_2k_mod_n_sub_e1(3, k, p, target);
                        let names = ["e1", "e2", "e3"];
                        let c0 = mp_format(&mp_sub(&rem[0], &mp_const(c_v, p), p), &names);
                        let c1 = mp_format(&rem[1], &names);
                        let c2 = mp_format(&rem[2], &names);
                        format!("e2, e3\n{p}\n{c0},\n{c1},\n{c2}\n")
                    };
                    // Arm 3: point_level_chain
                    let txt_pt = gen_point_chain_ms(m, k, p, c_v, target);

                    for (arm, txt) in [
                        ("frob_chain_mod_n", txt_frob),
                        ("flat_sym_poly", txt_flat),
                        ("point_level_chain", txt_pt),
                    ] {
                        let met = run_msolve(msolve_bin, &txt, &tmp_path);
                        let bij = met.sat == truth;
                        total_runs += 1;
                        if bij {
                            total_bijection_ok += 1;
                        }
                        if met.rc == 0 {
                            total_rc_ok += 1;
                        }
                        csv.push_str(&format!(
                            "{p},{m},{k},{idx},{kind},{target},{arm},{truth},{},{bij},{},{},{},{:.3},{}\n",
                            met.sat, met.d_wall, met.max_rows, met.max_cols, met.wall_ms, met.rc
                        ));
                        let st = cell_stats
                            .entry((p, m, k, arm.to_string()))
                            .or_insert_with(|| ArmStats {
                                min_cols: u64::MAX,
                                ..Default::default()
                            });
                        st.n += 1;
                        if bij {
                            st.bijection_ok += 1;
                        }
                        st.sum_d_wall += met.d_wall as f64;
                        st.sum_max_rows += met.max_rows as f64;
                        st.sum_max_cols += met.max_cols as f64;
                        st.sum_wall_ms += met.wall_ms;
                        st.min_cols = st.min_cols.min(met.max_cols);
                        st.max_cols = st.max_cols.max(met.max_cols);

                        pooled_cols
                            .entry((m, k, arm.to_string()))
                            .or_default()
                            .push(met.max_cols);
                        pooled_dwall
                            .entry((m, k, arm.to_string()))
                            .or_default()
                            .push(met.d_wall);
                        pooled_wall
                            .entry((m, k, arm.to_string()))
                            .or_default()
                            .push(met.wall_ms);
                    }
                }
                eprintln!(
                    "completed cell p={p} m={m} k={k} (runs so far: {total_runs}, elapsed: {:.1}s)",
                    t_suite.elapsed().as_secs_f64()
                );
            }
        }
    }

    let _ = fs::remove_file(&tmp_path);
    fs::write(&cells_path, csv).expect("write cells.csv");

    write_macaulay_table(&macaulay_path);
    run_gf2_probe(msolve_bin, &gf2_path, &tmp_path);
    let _ = fs::remove_file(&tmp_path);

    // Compute falsifier metrics (pooled across both primes)
    let mean_u64 = |v: &[u64]| v.iter().sum::<u64>() as f64 / (v.len() as f64);
    let mean_f64 = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
    let ks_f: Vec<f64> = K_VALUES.iter().map(|&k| k as f64).collect();

    let arm_slope = |m: usize, arm: &str| -> f64 {
        let ys: Vec<f64> = K_VALUES
            .iter()
            .map(|&k| mean_u64(&pooled_cols[&(m, k, arm.to_string())]).log2())
            .collect();
        log2_slope(&ks_f, &ys)
    };

    let s_frob_m3 = arm_slope(3, "frob_chain_mod_n");
    let s_flat_m3 = arm_slope(3, "flat_sym_poly");
    let s_pt_m3 = arm_slope(3, "point_level_chain");

    let c_frob_m3k5 = mean_u64(&pooled_cols[&(3, 5, "frob_chain_mod_n".to_string())]);
    let c_flat_m3k5 = mean_u64(&pooled_cols[&(3, 5, "flat_sym_poly".to_string())]);
    let c_pt_m3k5 = mean_u64(&pooled_cols[&(3, 5, "point_level_chain".to_string())]);

    let ratio_vs_flat_m3k5 = c_frob_m3k5 / c_flat_m3k5;
    let ratio_vs_pt_m3k5 = c_frob_m3k5 / c_pt_m3k5;
    let slope_red_vs_flat = (s_flat_m3 - s_frob_m3) / s_flat_m3;
    let slope_red_vs_pt = (s_pt_m3 - s_frob_m3) / s_pt_m3;

    let pass_vs_flat = (slope_red_vs_flat > 0.15) || (ratio_vs_flat_m3k5 < 0.50);
    let pass_vs_pt = (slope_red_vs_pt > 0.15) || (ratio_vs_pt_m3k5 < 0.50);
    let falsifier_passed = pass_vs_flat && pass_vs_pt;

    // Build JSON summary manually (zero external dependencies)
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"FROBENIUS-CHAIN-MOD-N-20261222\",\n");
    json.push_str(&format!("  \"total_runs\": {total_runs},\n"));
    json.push_str(&format!("  \"total_bijection_ok\": {total_bijection_ok},\n"));
    json.push_str(&format!("  \"total_rc_ok\": {total_rc_ok},\n"));
    json.push_str(&format!(
        "  \"suite_wall_sec\": {:.3},\n",
        t_suite.elapsed().as_secs_f64()
    ));
    json.push_str("  \"falsifier\": {\n");
    json.push_str(&format!("    \"m3_slope_frob\": {:.6},\n", s_frob_m3));
    json.push_str(&format!("    \"m3_slope_flat\": {:.6},\n", s_flat_m3));
    json.push_str(&format!("    \"m3_slope_point\": {:.6},\n", s_pt_m3));
    json.push_str(&format!(
        "    \"m3_slope_reduction_vs_flat\": {:.6},\n",
        slope_red_vs_flat
    ));
    json.push_str(&format!(
        "    \"m3_slope_reduction_vs_point\": {:.6},\n",
        slope_red_vs_pt
    ));
    json.push_str(&format!("    \"m3_k5_cols_frob\": {:.3},\n", c_frob_m3k5));
    json.push_str(&format!("    \"m3_k5_cols_flat\": {:.3},\n", c_flat_m3k5));
    json.push_str(&format!("    \"m3_k5_cols_point\": {:.3},\n", c_pt_m3k5));
    json.push_str(&format!(
        "    \"m3_k5_ratio_vs_flat\": {:.6},\n",
        ratio_vs_flat_m3k5
    ));
    json.push_str(&format!(
        "    \"m3_k5_ratio_vs_point\": {:.6},\n",
        ratio_vs_pt_m3k5
    ));
    json.push_str(&format!("    \"pass_vs_flat\": {pass_vs_flat},\n"));
    json.push_str(&format!("    \"pass_vs_point\": {pass_vs_pt},\n"));
    json.push_str(&format!("    \"passed\": {falsifier_passed}\n"));
    json.push_str("  },\n");
    json.push_str("  \"pooled\": [\n");
    let mut first = true;
    for &m in &M_VALUES {
        for &k in &K_VALUES {
            for arm in ["frob_chain_mod_n", "flat_sym_poly", "point_level_chain"] {
                if !first {
                    json.push_str(",\n");
                }
                first = false;
                let mc = mean_u64(&pooled_cols[&(m, k, arm.to_string())]);
                let md = mean_u64(&pooled_dwall[&(m, k, arm.to_string())]);
                let mw = mean_f64(&pooled_wall[&(m, k, arm.to_string())]);
                json.push_str(&format!(
                    "    {{\"m\": {m}, \"k\": {k}, \"arm\": \"{arm}\", \"mean_d_wall\": {md:.3}, \"mean_max_cols\": {mc:.3}, \"mean_wall_ms\": {mw:.3}}}"
                ));
            }
        }
    }
    json.push_str("\n  ]\n}\n");
    fs::write(&summary_path, json).expect("write results-summary.json");

    println!(
        "DONE: {total_bijection_ok}/{total_runs} bijection, {total_rc_ok}/{total_runs} rc=0, falsifier_passed={falsifier_passed}"
    );
    println!(
        "m=3 k=5 mean_max_cols: frob={c_frob_m3k5:.2}, flat={c_flat_m3k5:.2} (ratio={ratio_vs_flat_m3k5:.3}), point={c_pt_m3k5:.2} (ratio={ratio_vs_pt_m3k5:.3})"
    );
    println!(
        "m=3 log2(cols) slope: frob={s_frob_m3:.4}, flat={s_flat_m3:.4} (red={:.1}%), point={s_pt_m3:.4} (red={:.1}%)",
        slope_red_vs_flat * 100.0,
        slope_red_vs_pt * 100.0
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primes_satisfy_32_divides_p_minus_1() {
        for &p in &PRIMES {
            assert!(is_prime(p));
            assert_eq!((p - 1) % 32, 0);
        }
    }

    #[test]
    fn coset_elements_satisfy_power_condition() {
        for &p in &PRIMES {
            for &k in &K_VALUES {
                let (coset, c_v) = build_coset(p, k, GENERATOR);
                assert_eq!(coset.len(), 1usize << k);
                let set: BTreeSet<u64> = coset.iter().copied().collect();
                assert_eq!(set.len(), coset.len());
                for &v in &coset {
                    assert_eq!(pow_mod(v, 1u64 << k, p), c_v);
                }
            }
        }
    }

    #[test]
    fn remainder_vanishes_on_all_coset_roots() {
        let p = 65537u64;
        // m = 2, k = 3
        let (coset2, cv2) = build_coset(p, 3, GENERATOR);
        let rem2 = compute_x_pow_2k_mod_n(2, 3, p);
        let x1 = coset2[0];
        let x2 = coset2[3];
        let e1 = add_mod(x1, x2, p);
        let e2 = mul_mod(x1, x2, p);
        assert_eq!(mp_eval(&rem2[0], [e1, e2, 0], p), cv2);
        assert_eq!(mp_eval(&rem2[1], [e1, e2, 0], p), 0);

        // m = 3, k = 3
        let (coset3, cv3) = build_coset(p, 3, GENERATOR);
        let rem3 = compute_x_pow_2k_mod_n(3, 3, p);
        let (a, b, c) = (coset3[1], coset3[4], coset3[6]);
        let e1 = add_mod(add_mod(a, b, p), c, p);
        let e2 = add_mod(
            add_mod(mul_mod(a, b, p), mul_mod(a, c, p), p),
            mul_mod(b, c, p),
            p,
        );
        let e3 = mul_mod(mul_mod(a, b, p), c, p);
        assert_eq!(mp_eval(&rem3[0], [e1, e2, e3], p), cv3);
        assert_eq!(mp_eval(&rem3[1], [e1, e2, e3], p), 0);
        assert_eq!(mp_eval(&rem3[2], [e1, e2, e3], p), 0);
    }

    #[test]
    fn stderr_parser_extracts_max_cols_and_deg() {
        let sample = "\
deg     sel   pairs        mat          density            new data         time(rd) in sec (real|cpu)
  2       3       5         10 x 14      25.00%            2 new   0 zero    0.00 | 0.00
  5      12      18        139 x 168     12.34%            4 new   1 zero    0.01 | 0.01
  7       2       0         40 x 95      10.00%            0 new   2 zero    0.00 | 0.00
";
        let (d, r, c) = parse_msolve_stderr(sample);
        assert_eq!((d, r, c), (7, 139, 168));
    }

    #[test]
    fn binom_exactness() {
        assert_eq!(binom(5, 0), 1);
        assert_eq!(binom(5, 2), 10);
        assert_eq!(binom(10, 3), 120);
        assert_eq!(binom(12, 4), 495);
    }

    #[test]
    fn multiset_sums_contains_planted() {
        let p = 65537u64;
        let (coset, _) = build_coset(p, 3, GENERATOR);
        let sums = all_multiset_sums(&coset, 3, p);
        let s = add_mod(add_mod(coset[0], coset[2], p), coset[7], p);
        assert!(sums.contains(&s));
    }
}
