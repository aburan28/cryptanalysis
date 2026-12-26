//! Live subprocess drivers for `cadical 2.1.3`, `kissat 4.0.3`, and `msolve 0.11.0`,
//! plus exact 4-way XOR Tseitin CNF builder and Boolean Mobius ANF transform.

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::{Condvar, Mutex, OnceLock};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

static TMP_SEQ: AtomicU64 = AtomicU64::new(1);

/// Zero-dependency counting semaphore capping concurrent solver subprocesses
/// so every solver runs on an uncontended CPU core with clean wall-time measurements.
struct Semaphore {
    max: usize,
    active: Mutex<usize>,
    cv: Condvar,
}

struct SemGuard<'a>(&'a Semaphore);

impl Drop for SemGuard<'_> {
    fn drop(&mut self) {
        let mut g = self.0.active.lock().unwrap();
        *g -= 1;
        self.0.cv.notify_one();
    }
}

impl Semaphore {
    fn new(max: usize) -> Self {
        Self {
            max,
            active: Mutex::new(0),
            cv: Condvar::new(),
        }
    }

    fn acquire(&self) -> SemGuard<'_> {
        let mut g = self.active.lock().unwrap();
        while *g >= self.max {
            g = self.cv.wait(g).unwrap();
        }
        *g += 1;
        SemGuard(self)
    }
}

fn solver_sem() -> &'static Semaphore {
    static SEM: OnceLock<Semaphore> = OnceLock::new();
    SEM.get_or_init(|| Semaphore::new(28))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverStatus {
    Sat,
    Unsat,
    Censored,
}

impl SolverStatus {
    pub fn as_str(&self) -> &'static str {
        match self {
            SolverStatus::Sat => "SAT",
            SolverStatus::Unsat => "UNSAT",
            SolverStatus::Censored => "CENSORED",
        }
    }
}

#[derive(Clone, Debug)]
pub struct SatOut {
    pub status: SolverStatus,
    pub conflicts: u64,
    pub decisions: u64,
    pub propagations: u64,
    pub wall_ms: f64,
    pub model: Vec<bool>, // 1-indexed (model[v] = true iff literal +v is true)
}

#[derive(Clone, Debug)]
pub struct MsolveOut {
    pub status: SolverStatus,
    pub d_solv: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: u64,
    pub pairs_reduced: usize,
    pub zero_reductions: usize,
    pub basis_size: usize,
    pub wall_ms: f64,
    pub gb_polys: Vec<String>,
}

/// Run live `cadical` or `kissat` on a DIMACS CNF string with strict timeout & conflict cap.
pub fn run_sat_solver(
    solver: &str,
    dimacs: &str,
    timeout_ms: u64,
    conflict_cap: u64,
) -> SatOut {
    let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let dir = std::env::temp_dir();
    let path: PathBuf = dir.join(format!("bppd_{pid}_{solver}_{seq}.cnf"));
    let out_log: PathBuf = dir.join(format!("bppd_{pid}_{solver}_{seq}.log"));
    fs::write(&path, dimacs).expect("write temp cnf");
    let log_file = fs::File::create(&out_log).expect("create sat log file");

    let _permit = solver_sem().acquire();
    let t0 = Instant::now();
    let mut cmd = Command::new(solver);
    let secs = timeout_ms.div_ceil(1000).max(1);
    if solver == "cadical" {
        cmd.args([
            "-c",
            &conflict_cap.to_string(),
            "-t",
            &secs.to_string(),
            path.to_str().unwrap(),
        ]);
    } else {
        cmd.args([
            &format!("--conflicts={conflict_cap}"),
            &format!("--time={secs}"),
            path.to_str().unwrap(),
        ]);
    }
    let mut child = cmd
        .stdout(Stdio::from(log_file))
        .stderr(Stdio::null())
        .spawn()
        .unwrap_or_else(|e| panic!("failed to spawn {solver}: {e}"));

    let hard_limit = Duration::from_millis(timeout_ms + 350);
    let mut killed = false;
    let mut exit_code: Option<i32> = None;
    loop {
        if let Ok(Some(st)) = child.try_wait() {
            exit_code = st.code();
            break;
        }
        if t0.elapsed() >= hard_limit {
            let _ = child.kill();
            let _ = child.wait();
            killed = true;
            break;
        }
        std::thread::sleep(Duration::from_millis(2));
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let stdout = fs::read_to_string(&out_log).unwrap_or_default();
    let _ = fs::remove_file(&path);
    let _ = fs::remove_file(&out_log);

    if killed {
        return SatOut {
            status: SolverStatus::Censored,
            conflicts: conflict_cap,
            decisions: 0,
            propagations: 0,
            wall_ms,
            model: Vec::new(),
        };
    }

    let mut status = match exit_code {
        Some(10) => SolverStatus::Sat,
        Some(20) => SolverStatus::Unsat,
        _ => SolverStatus::Censored,
    };
    let mut conflicts = 0u64;
    let mut decisions = 0u64;
    let mut propagations = 0u64;
    let mut lits: Vec<i32> = Vec::new();

    for line in stdout.lines() {
        let t = line.trim();
        if t == "s SATISFIABLE" {
            status = SolverStatus::Sat;
        } else if t == "s UNSATISFIABLE" {
            status = SolverStatus::Unsat;
        } else if let Some(rest) = t.strip_prefix("c conflicts:") {
            if let Some(tok) = rest.split_whitespace().next()
                && let Ok(v) = tok.parse::<u64>()
            {
                conflicts = v;
            }
        } else if let Some(rest) = t.strip_prefix("c decisions:") {
            if let Some(tok) = rest.split_whitespace().next()
                && let Ok(v) = tok.parse::<u64>()
            {
                decisions = v;
            }
        } else if let Some(rest) = t.strip_prefix("c propagations:") {
            if let Some(tok) = rest.split_whitespace().next()
                && let Ok(v) = tok.parse::<u64>()
            {
                propagations = v;
            }
        } else if let Some(rest) = t.strip_prefix("v ") {
            for tok in rest.split_whitespace() {
                if let Ok(lit) = tok.parse::<i32>()
                    && lit != 0
                {
                    lits.push(lit);
                }
            }
        }
    }

    let max_var = lits
        .iter()
        .map(|l| l.unsigned_abs() as usize)
        .max()
        .unwrap_or(0);
    let mut model = vec![false; max_var + 1];
    for lit in lits {
        let idx = lit.unsigned_abs() as usize;
        model[idx] = lit > 0;
    }

    SatOut {
        status,
        conflicts,
        decisions,
        propagations,
        wall_ms,
        model,
    }
}

/// Parse reduced DRL Groebner basis output file from `msolve -g 2`.
pub fn parse_msolve_gb(content: &str) -> Vec<String> {
    let mut body = String::new();
    for line in content.lines() {
        let t = line.trim();
        if t.starts_with('#') || t.is_empty() {
            continue;
        }
        body.push_str(t);
    }
    let trimmed = body.trim();
    if trimmed.is_empty() {
        return Vec::new();
    }
    let inner = trimmed
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix("]:").or_else(|| s.strip_suffix(']')))
        .unwrap_or(trimmed);
    inner
        .split(',')
        .map(|p| p.trim().to_string())
        .filter(|p| !p.is_empty())
        .collect()
}

/// Run live `msolve 0.11.0` F4 (`-s 14 -t 1 -v 2 -g 2`) with strict wall timeout.
pub fn run_msolve(msolve_input: &str, timeout_ms: u64) -> MsolveOut {
    let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let dir = std::env::temp_dir();
    let in_path: PathBuf = dir.join(format!("bppd_ms_{pid}_{seq}.ms"));
    let out_path: PathBuf = dir.join(format!("bppd_ms_{pid}_{seq}.out"));
    let log_path: PathBuf = dir.join(format!("bppd_ms_{pid}_{seq}.log"));
    fs::write(&in_path, msolve_input).expect("write temp msolve input");
    let log_file = fs::File::create(&log_path).expect("create msolve log");
    let log_file_err = log_file.try_clone().expect("clone msolve log");

    let _permit = solver_sem().acquire();
    let t0 = Instant::now();
    let mut child = Command::new("msolve")
        .args([
            "-s",
            "14",
            "-t",
            "1",
            "-v",
            "2",
            "-g",
            "2",
            "-f",
            in_path.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
        ])
        .stdout(Stdio::from(log_file))
        .stderr(Stdio::from(log_file_err))
        .spawn()
        .expect("failed to spawn msolve");

    let hard_limit = Duration::from_millis(timeout_ms);
    let mut killed = false;
    loop {
        if let Ok(Some(_)) = child.try_wait() {
            break;
        }
        if t0.elapsed() >= hard_limit {
            let _ = child.kill();
            let _ = child.wait();
            killed = true;
            break;
        }
        std::thread::sleep(Duration::from_millis(2));
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    if killed {
        let _ = fs::remove_file(&in_path);
        let _ = fs::remove_file(&out_path);
        let _ = fs::remove_file(&log_path);
        return MsolveOut {
            status: SolverStatus::Censored,
            d_solv: 0,
            peak_rows: 0,
            peak_cols: 0,
            peak_cells: 0,
            pairs_reduced: 0,
            zero_reductions: 0,
            basis_size: 0,
            wall_ms,
            gb_polys: Vec::new(),
        };
    }

    let combined = fs::read_to_string(&log_path).unwrap_or_default();
    let gb_content = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);
    let _ = fs::remove_file(&log_path);

    let mut d_solv = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut peak_cells = 0u64;
    let mut pairs_reduced = 0usize;
    let mut zero_reductions = 0usize;
    let mut basis_size = 0usize;

    for line in combined.lines() {
        let t = line.trim();
        let toks: Vec<&str> = t.split_whitespace().collect();
        if toks.len() >= 6
            && toks[4] == "x"
            && let (Ok(deg), Ok(_sel), Ok(_pairs), Ok(rows), Ok(cols)) = (
                toks[0].parse::<usize>(),
                toks[1].parse::<usize>(),
                toks[2].parse::<usize>(),
                toks[3].parse::<usize>(),
                toks[5].parse::<usize>(),
            )
        {
            d_solv = d_solv.max(deg);
            let cells = (rows as u64).saturating_mul(cols as u64);
            if cells > peak_cells {
                peak_cells = cells;
                peak_rows = rows;
                peak_cols = cols;
            }
        }
        if let Some(rest) = t.strip_prefix("#pairs reduced") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                pairs_reduced = v;
            }
        } else if let Some(rest) = t.strip_prefix("#zero reductions") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                zero_reductions = v;
            }
        } else if let Some(rest) = t.strip_prefix("size of basis") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                basis_size = v;
            }
        } else if let Some(rest) = t.strip_prefix("max. matrix data") {
            let mtoks: Vec<&str> = rest.split_whitespace().collect();
            if mtoks.len() >= 3
                && mtoks[1] == "x"
                && let (Ok(r), Ok(c)) = (mtoks[0].parse::<usize>(), mtoks[2].parse::<usize>())
            {
                let cells = (r as u64).saturating_mul(c as u64);
                if cells >= peak_cells {
                    peak_cells = cells;
                    peak_rows = r;
                    peak_cols = c;
                }
            }
        }
    }

    let gb_polys = parse_msolve_gb(&gb_content);
    let status = if gb_polys.is_empty() {
        SolverStatus::Censored
    } else if gb_polys.len() == 1 && gb_polys[0].replace(' ', "") == "1" {
        SolverStatus::Unsat
    } else {
        SolverStatus::Sat
    };

    // For pure linear systems that finish in initial interreduction (no F4 pair rounds),
    // record d_solv = 1 if GB has degree-1 elements.
    if d_solv == 0 && !gb_polys.is_empty() {
        let mut max_gb_deg = 0usize;
        for p in &gb_polys {
            let clean = p.replace(' ', "");
            for term in clean.split('+') {
                if term == "1" || term == "0" || term.is_empty() {
                    continue;
                }
                let deg = term.split('*').filter(|f| f.starts_with('v')).count();
                max_gb_deg = max_gb_deg.max(deg);
            }
        }
        d_solv = max_gb_deg;
    }

    MsolveOut {
        status,
        d_solv,
        peak_rows,
        peak_cols,
        peak_cells,
        pairs_reduced,
        zero_reductions,
        basis_size,
        wall_ms,
        gb_polys,
    }
}

/// Evaluate a GF(2) Boolean polynomial string from `msolve` at a bit-vector assignment.
pub fn eval_gf2_msolve_poly(poly: &str, bits: &[u8]) -> u8 {
    let clean = poly.replace(' ', "");
    let mut acc = 0u8;
    for term in clean.split('+') {
        if term.is_empty() || term == "0" {
            continue;
        }
        if term == "1" {
            acc ^= 1;
            continue;
        }
        let mut val = 1u8;
        for factor in term.split('*') {
            if factor == "1" {
                continue;
            }
            if let Some(rest) = factor.strip_prefix('v') {
                let idx_str = rest.split('^').next().unwrap_or(rest);
                let idx: usize = idx_str.parse().expect("valid v-index");
                if bits[idx] == 0 {
                    val = 0;
                    break;
                }
            }
        }
        acc ^= val;
    }
    acc
}

/// Exact Boolean Mobius transform (truth table of length 2^k -> ANF coefficients of length 2^k).
pub fn mobius_anf(vals: &[u8], k: usize) -> Vec<u8> {
    assert_eq!(vals.len(), 1usize << k);
    let mut a = vals.to_vec();
    for i in 0..k {
        let step = 1usize << i;
        let mut m = 0usize;
        while m < (1usize << k) {
            for j in 0..step {
                a[m + j + step] ^= a[m + j];
            }
            m += step << 1;
        }
    }
    a
}

/// Compact Tseitin CNF builder with 4-way XOR clauses and memoized AND gates.
#[derive(Clone, Debug, Default)]
pub struct CnfBuilder {
    pub next_var: i32,
    pub clauses: Vec<Vec<i32>>,
    and_cache: HashMap<(i32, i32), i32>,
}

impl CnfBuilder {
    pub fn new() -> Self {
        Self {
            next_var: 1,
            clauses: Vec::new(),
            and_cache: HashMap::new(),
        }
    }

    pub fn new_var(&mut self) -> i32 {
        let v = self.next_var;
        self.next_var += 1;
        v
    }

    pub fn new_vec(&mut self, k: usize) -> Vec<i32> {
        (0..k).map(|_| self.new_var()).collect()
    }

    pub fn add_clause(&mut self, cl: Vec<i32>) {
        self.clauses.push(cl);
    }

    pub fn and_gate(&mut self, a: i32, b: i32) -> i32 {
        if a == b {
            return a;
        }
        let key = if a < b { (a, b) } else { (b, a) };
        if let Some(&y) = self.and_cache.get(&key) {
            return y;
        }
        let y = self.new_var();
        self.add_clause(vec![-key.0, -key.1, y]);
        self.add_clause(vec![key.0, -y]);
        self.add_clause(vec![key.1, -y]);
        self.and_cache.insert(key, y);
        y
    }

    pub fn or_gate(&mut self, a: i32, b: i32) -> i32 {
        if a == b {
            return a;
        }
        let y = self.new_var();
        self.add_clause(vec![a, b, -y]);
        self.add_clause(vec![-a, y]);
        self.add_clause(vec![-b, y]);
        y
    }

    pub fn xor_gate(&mut self, a: i32, b: i32) -> i32 {
        let y = self.new_var();
        self.add_clause(vec![-a, -b, -y]);
        self.add_clause(vec![a, b, -y]);
        self.add_clause(vec![a, -b, y]);
        self.add_clause(vec![-a, b, y]);
        y
    }

    /// Constrain XOR(lits) == rhs for `lits.len() <= 4`.
    fn xor_small(&mut self, lits: &[i32], rhs: u8) {
        let k = lits.len();
        assert!(k <= 4);
        if k == 0 {
            if rhs != 0 {
                self.add_clause(Vec::new());
            }
            return;
        }
        for mask in 0usize..(1usize << k) {
            if ((mask.count_ones() as u8) & 1) != rhs {
                let cl: Vec<i32> = (0..k)
                    .map(|i| if ((mask >> i) & 1) != 0 { -lits[i] } else { lits[i] })
                    .collect();
                self.add_clause(cl);
            }
        }
    }

    /// Constrain XOR(vars) == rhs (cancelling duplicate variables mod 2, chunked by 4).
    pub fn xor_eq(&mut self, vars: &[i32], rhs: u8) {
        let mut counts: HashMap<i32, u8> = HashMap::new();
        for &v in vars {
            *counts.entry(v).or_insert(0) ^= 1;
        }
        let mut cur: Vec<i32> = counts
            .into_iter()
            .filter_map(|(v, c)| if c != 0 { Some(v) } else { None })
            .collect();
        cur.sort_unstable();
        while cur.len() > 4 {
            let a = cur.pop().unwrap();
            let b = cur.pop().unwrap();
            let c = cur.pop().unwrap();
            let t = self.new_var();
            self.xor_small(&[a, b, c, t], 0);
            cur.push(t);
        }
        self.xor_small(&cur, rhs);
    }

    /// Forbid every bit-pattern `val in [0, 2^l)` for which `allowed[val] == false`.
    pub fn constrain_domain_mask(&mut self, bits: &[i32], allowed: &[bool]) {
        let l = bits.len();
        assert_eq!(allowed.len(), 1usize << l);
        for (val, &ok) in allowed.iter().enumerate() {
            if !ok {
                let cl: Vec<i32> = (0..l)
                    .map(|i| {
                        if ((val >> i) & 1) != 0 {
                            -bits[i]
                        } else {
                            bits[i]
                        }
                    })
                    .collect();
                self.add_clause(cl);
            }
        }
    }

    /// Exact lexicographic constraint `a <=_lex b` (MSB = index l-1 down to LSB = index 0),
    /// where `diff[k] = a[k] XOR b[k]`.
    pub fn constrain_le_lex(&mut self, a: &[i32], b: &[i32]) {
        let l = a.len();
        assert_eq!(l, b.len());
        // eq_hi[k] = true iff a[j] == b[j] for all j > k.
        // At k: if eq_hi[k] and a[k]=1 and b[k]=0, forbid!
        let mut eq_hi: Option<i32> = None;
        for k in (0..l).rev() {
            match eq_hi {
                None => {
                    // Highest bit: forbid a[k]=1, b[k]=0
                    self.add_clause(vec![-a[k], b[k]]);
                }
                Some(eh) => {
                    self.add_clause(vec![-eh, -a[k], b[k]]);
                }
            }
            if k > 0 {
                // bit_eq = (a[k] == b[k]) <=> NOT (a[k] XOR b[k])
                let d = self.xor_gate(a[k], b[k]);
                let next_eh = match eq_hi {
                    None => -d,
                    Some(eh) => {
                        let t = self.new_var();
                        // t <=> eh AND !d
                        self.add_clause(vec![-eh, d, t]);
                        self.add_clause(vec![eh, -t]);
                        self.add_clause(vec![-d, -t]);
                        t
                    }
                };
                eq_hi = Some(next_eh);
            }
        }
    }

    pub fn num_vars(&self) -> usize {
        (self.next_var - 1) as usize
    }

    pub fn num_clauses(&self) -> usize {
        self.clauses.len()
    }

    pub fn to_dimacs(&self) -> String {
        let mut out = format!("p cnf {} {}\n", self.num_vars(), self.num_clauses());
        for cl in &self.clauses {
            for &lit in cl {
                out.push_str(&lit.to_string());
                out.push(' ');
            }
            out.push_str("0\n");
        }
        out
    }
}
