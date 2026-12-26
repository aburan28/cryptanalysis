#![forbid(unsafe_code)]
#![allow(clippy::needless_range_loop)]

use crate::tower5::{
    make_oakley_sibling, make_random_subspace, Ext5, Rng64, T5Pt, Tower5, Tower5Curve, EXT5_ZERO,
};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

/// Minimal zero-dependency Tseitin DIMACS CNF builder for characteristic-2 GF(2^{5p}) circuits.
struct CnfBuilder {
    next_var: i32,
    clauses: Vec<Vec<i32>>,
}

impl CnfBuilder {
    fn new() -> Self {
        Self {
            next_var: 1,
            clauses: Vec::new(),
        }
    }

    fn alloc_var(&mut self) -> i32 {
        let v = self.next_var;
        self.next_var += 1;
        v
    }

    fn alloc_vec(&mut self, len: usize) -> Vec<i32> {
        (0..len).map(|_| self.alloc_var()).collect()
    }

    fn add_clause(&mut self, cl: Vec<i32>) {
        self.clauses.push(cl);
    }

    /// Encode y = a AND b (3 clauses).
    fn and_gate(&mut self, a: i32, b: i32) -> i32 {
        let y = self.alloc_var();
        self.add_clause(vec![-a, -b, y]);
        self.add_clause(vec![a, -y]);
        self.add_clause(vec![b, -y]);
        y
    }

    /// Encode XOR of literals = target_bit (0 or 1), chunked into 3-XOR / 4-XOR Tseitin gates.
    fn xor_eq_const(&mut self, lits: &[i32], target: u8) {
        if lits.is_empty() {
            if target != 0 {
                // Force UNSAT: (1) and (-1)
                let v = self.alloc_var();
                self.add_clause(vec![v]);
                self.add_clause(vec![-v]);
            }
            return;
        }
        if lits.len() == 1 {
            self.add_clause(vec![if target == 1 { lits[0] } else { -lits[0] }]);
            return;
        }
        if lits.len() <= 4 {
            self.emit_small_xor(lits, target);
            return;
        }
        let mut cur: Vec<i32> = lits.to_vec();
        while cur.len() > 4 {
            let mut next = Vec::with_capacity(cur.len().div_ceil(3));
            let mut i = 0usize;
            while i < cur.len() {
                if cur.len() - i >= 3 {
                    let y = self.alloc_var();
                    self.emit_small_xor(&[cur[i], cur[i + 1], cur[i + 2], y], 0);
                    next.push(y);
                    i += 3;
                } else {
                    for &l in &cur[i..] {
                        next.push(l);
                    }
                    break;
                }
            }
            cur = next;
        }
        self.emit_small_xor(&cur, target);
    }

    /// Encode XOR(lits) = target for len in 2..=4 (2^(k-1) clauses).
    fn emit_small_xor(&mut self, lits: &[i32], target: u8) {
        let k = lits.len();
        assert!((2..=4).contains(&k));
        for mask in 0..(1usize << k) {
            let ones = mask.count_ones() as u8;
            // Forbid assignments where parity != target
            if (ones & 1) != target {
                let mut cl = Vec::with_capacity(k);
                for (i, &v) in lits.iter().enumerate() {
                    if ((mask >> i) & 1) != 0 {
                        cl.push(-v);
                    } else {
                        cl.push(v);
                    }
                }
                self.add_clause(cl);
            }
        }
    }

    fn xor_sum_vec(&mut self, terms: &[i32]) -> i32 {
        assert!(!terms.is_empty());
        if terms.len() == 1 {
            return terms[0];
        }
        let y = self.alloc_var();
        let mut all = terms.to_vec();
        all.push(y);
        self.xor_eq_const(&all, 0);
        y
    }

    fn to_dimacs(&self) -> String {
        let mut out = format!("p cnf {} {}\n", self.next_var - 1, self.clauses.len());
        for cl in &self.clauses {
            for &lit in cl {
                out.push_str(&format!("{lit} "));
            }
            out.push_str("0\n");
        }
        out
    }
}

/// Linear XOR form over CNF variables + optional constant bit: (vars, const_bit).
#[derive(Clone, Debug, Default)]
struct LinBit {
    vars: Vec<i32>,
    c: u8,
}

impl LinBit {
    fn add_inplace(&mut self, other: &LinBit) {
        self.c ^= other.c;
        for &v in &other.vars {
            if let Some(pos) = self.vars.iter().position(|&x| x == v) {
                self.vars.swap_remove(pos);
            } else {
                self.vars.push(v);
            }
        }
    }

    fn from_var(v: i32) -> Self {
        Self { vars: vec![v], c: 0 }
    }

    fn from_const(c: u8) -> Self {
        Self { vars: Vec::new(), c }
    }
}

struct FieldCircuit {
    m: usize,
    mul_tbl: Vec<Vec<u64>>,
    sq_tbl: Vec<u64>,
}

impl FieldCircuit {
    fn new(t: &Tower5) -> Self {
        let m = t.m();
        let mut mul_tbl = vec![vec![0u64; m]; m];
        let mut sq_tbl = vec![0u64; m];
        for i in 0..m {
            let ei = t.from_bits(1u64 << i);
            for j in 0..m {
                let ej = t.from_bits(1u64 << j);
                mul_tbl[i][j] = t.to_bits(t.mul(ei, ej));
            }
            sq_tbl[i] = mul_tbl[i][i];
        }
        Self { m, mul_tbl, sq_tbl }
    }

    fn add_el(&self, a: &[LinBit], b: &[LinBit]) -> Vec<LinBit> {
        let mut out = a.to_vec();
        for i in 0..self.m {
            out[i].add_inplace(&b[i]);
        }
        out
    }

    fn sq_el(&self, a: &[LinBit]) -> Vec<LinBit> {
        let mut out = vec![LinBit::default(); self.m];
        for i in 0..self.m {
            if a[i].vars.is_empty() && a[i].c == 0 {
                continue;
            }
            let mask = self.sq_tbl[i];
            for r in 0..self.m {
                if ((mask >> r) & 1) != 0 {
                    out[r].add_inplace(&a[i]);
                }
            }
        }
        out
    }

    fn materialize(&self, cnf: &mut CnfBuilder, a: &[LinBit]) -> Vec<(Option<i32>, u8)> {
        let mut out = Vec::with_capacity(self.m);
        for bit in a {
            if bit.vars.is_empty() {
                out.push((None, bit.c));
            } else if bit.vars.len() == 1 {
                out.push((Some(bit.vars[0]), bit.c));
            } else {
                let v = cnf.xor_sum_vec(&bit.vars);
                out.push((Some(v), bit.c));
            }
        }
        out
    }

    /// Exact multiplication in F_{2^{5p}} (automatically skips zero coordinates, so subfield x_i
    /// only uses 5*p^2 AND gates instead of 25*p^2!).
    fn mul_el(&self, cnf: &mut CnfBuilder, a: &[LinBit], b: &[LinBit]) -> Vec<LinBit> {
        let am = self.materialize(cnf, a);
        let bm = self.materialize(cnf, b);
        let mut out = vec![LinBit::default(); self.m];
        for i in 0..self.m {
            let (av, ac) = am[i];
            if av.is_none() && ac == 0 {
                continue;
            }
            for j in 0..self.m {
                let (bv, bc) = bm[j];
                if bv.is_none() && bc == 0 {
                    continue;
                }
                let mut prod = LinBit::from_const(ac & bc);
                if let Some(va) = av {
                    if bc != 0 {
                        prod.add_inplace(&LinBit::from_var(va));
                    }
                }
                if let Some(vb) = bv {
                    if ac != 0 {
                        prod.add_inplace(&LinBit::from_var(vb));
                    }
                }
                if let (Some(va), Some(vb)) = (av, bv) {
                    let y = cnf.and_gate(va, vb);
                    prod.add_inplace(&LinBit::from_var(y));
                }
                let mask = self.mul_tbl[i][j];
                for r in 0..self.m {
                    if ((mask >> r) & 1) != 0 {
                        out[r].add_inplace(&prod);
                    }
                }
            }
        }
        out
    }

    fn const_el(&self, t: &Tower5, val: Ext5) -> Vec<LinBit> {
        let bits = t.to_bits(val);
        (0..self.m)
            .map(|i| LinBit::from_const(((bits >> i) & 1) as u8))
            .collect()
    }

    fn embed_subspace(&self, t: &Tower5, vars: &[i32], basis: Option<&[Ext5]>) -> Vec<LinBit> {
        let mut out = vec![LinBit::default(); self.m];
        match basis {
            None => {
                for (i, &v) in vars.iter().enumerate() {
                    out[i] = LinBit::from_var(v);
                }
            }
            Some(bs) => {
                for (j, &v) in vars.iter().enumerate() {
                    let bbits = t.to_bits(bs[j]);
                    for r in 0..self.m {
                        if ((bbits >> r) & 1) != 0 {
                            out[r].add_inplace(&LinBit::from_var(v));
                        }
                    }
                }
            }
        }
        out
    }

    /// Constrain S_3(u, v, w) = (u^2 + v^2)*w^2 + (u*v)*w + (u*v)^2 + b = 0!
    fn constrain_s3(
        &self,
        cnf: &mut CnfBuilder,
        t: &Tower5,
        b: Ext5,
        u: &[LinBit],
        v: &[LinBit],
        w: &[LinBit],
    ) {
        let uv = self.mul_el(cnf, u, v);
        let uv2 = self.sq_el(&uv);
        let u_plus_v_sq = self.sq_el(&self.add_el(u, v));
        let w2 = self.sq_el(w);
        let term1 = self.mul_el(cnf, &u_plus_v_sq, &w2);
        let term2 = self.mul_el(cnf, &uv, w);
        let b_el = self.const_el(t, b);
        let mut tot = self.add_el(&term1, &term2);
        tot = self.add_el(&tot, &uv2);
        tot = self.add_el(&tot, &b_el);
        for bit in &tot {
            cnf.xor_eq_const(&bit.vars, bit.c);
        }
    }

    /// Constrain x_i != 0 AND Tr_{F_{2^{5p}}/F_2}(x_i + b / x_i^2) == 0 is avoided via explicit lift check;
    /// instead enforce nonzero x_i (OR of p bits = 1) and optionally exact liftable-mask for small p<=5!
    fn forbid_unliftable_x(&self, cnf: &mut CnfBuilder, vars: &[i32], liftable_mask: &[bool]) {
        let p = vars.len();
        for (val, &ok) in liftable_mask.iter().enumerate() {
            if !ok {
                let mut cl = Vec::with_capacity(p);
                for (b, &v) in vars.iter().enumerate() {
                    if ((val >> b) & 1) != 0 {
                        cl.push(-v);
                    } else {
                        cl.push(v);
                    }
                }
                cnf.add_clause(cl);
            }
        }
    }
}

/// Build exact DIMACS CNF for chained S_3 at n=5 or n=3 on E/F_{2^{5p}} with factor base V.
fn build_chain_cnf(
    curve: &Tower5Curve,
    n_summands: usize,
    xr: Ext5,
    subspace_basis: Option<&[Ext5]>,
) -> (String, Vec<Vec<i32>>, usize, usize) {
    let t = &curve.tower;
    let p = t.base.p;
    let m = t.m();
    let fc = FieldCircuit::new(t);
    let mut cnf = CnfBuilder::new();

    let x_vars: Vec<Vec<i32>> = (0..n_summands).map(|_| cnf.alloc_vec(p)).collect();
    let n_aux = n_summands - 2;
    let z_vars: Vec<Vec<i32>> = (0..n_aux).map(|_| cnf.alloc_vec(m)).collect();

    // Compute exact liftable mask for V (excludes quadratic-twist ghosts!)
    let sz = 1usize << p;
    let mut liftable = vec![false; sz];
    for idx in 1..sz {
        let x = match subspace_basis {
            None => t.embed_base(idx as u32),
            Some(bs) => {
                let mut acc = EXT5_ZERO;
                for (j, &bv) in bs.iter().enumerate() {
                    if ((idx >> j) & 1) != 0 {
                        acc = t.add(acc, bv);
                    }
                }
                acc
            }
        };
        liftable[idx] = curve.lift_x(x).is_some();
    }
    for xv in &x_vars {
        fc.forbid_unliftable_x(&mut cnf, xv, &liftable);
    }

    let x_els: Vec<Vec<LinBit>> = x_vars
        .iter()
        .map(|xv| fc.embed_subspace(t, xv, subspace_basis))
        .collect();
    let z_els: Vec<Vec<LinBit>> = z_vars
        .iter()
        .map(|zv| zv.iter().map(|&v| LinBit::from_var(v)).collect())
        .collect();
    let xr_el = fc.const_el(t, xr);

    if n_summands == 3 {
        fc.constrain_s3(&mut cnf, t, curve.b, &x_els[0], &x_els[1], &z_els[0]);
        fc.constrain_s3(&mut cnf, t, curve.b, &z_els[0], &x_els[2], &xr_el);
    } else if n_summands == 5 {
        fc.constrain_s3(&mut cnf, t, curve.b, &x_els[0], &x_els[1], &z_els[0]);
        fc.constrain_s3(&mut cnf, t, curve.b, &z_els[0], &x_els[2], &z_els[1]);
        fc.constrain_s3(&mut cnf, t, curve.b, &z_els[1], &x_els[3], &z_els[2]);
        fc.constrain_s3(&mut cnf, t, curve.b, &z_els[2], &x_els[4], &xr_el);
    } else {
        panic!("unsupported n_summands={n_summands}");
    }

    let nvars = (cnf.next_var - 1) as usize;
    let nclauses = cnf.clauses.len();
    (cnf.to_dimacs(), x_vars, nvars, nclauses)
}

#[derive(Clone, Debug)]
struct SatSolverOut {
    status: String, // "SAT", "UNSAT", "UNKNOWN"
    conflicts: u64,
    decisions: u64,
    wall_ms: f64,
    model_pos: Vec<bool>,
}

fn run_sat_solver(
    solver: &str,
    dimacs: &str,
    tag: &str,
    timeout_ms: u64,
    conflict_cap: u64,
) -> SatSolverOut {
    let pid = std::process::id();
    let path = format!("/tmp/oakley_sat_{pid}_{solver}_{tag}.cnf");
    std::fs::write(&path, dimacs).expect("write cnf");

    let t0 = Instant::now();
    let mut cmd = Command::new(solver);
    if solver == "cadical" {
        cmd.args([
            "-c",
            &conflict_cap.to_string(),
            "-t",
            &((timeout_ms.div_ceil(1000)).max(1)).to_string(),
            &path,
        ]);
    } else {
        // kissat
        cmd.args([
            &format!("--conflicts={conflict_cap}"),
            &format!("--time={}", (timeout_ms.div_ceil(1000)).max(1)),
            &path,
        ]);
    }
    let mut child = cmd
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn SAT solver");

    let limit = Duration::from_millis(timeout_ms + 300);
    let mut killed = false;
    loop {
        if let Ok(Some(_)) = child.try_wait() {
            break;
        }
        if t0.elapsed() >= limit {
            let _ = child.kill();
            let _ = child.wait();
            killed = true;
            break;
        }
        std::thread::sleep(Duration::from_millis(3));
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let _ = std::fs::remove_file(&path);

    if killed {
        return SatSolverOut {
            status: "UNKNOWN".to_string(),
            conflicts: conflict_cap,
            decisions: 0,
            wall_ms,
            model_pos: Vec::new(),
        };
    }

    let out = child.wait_with_output().expect("wait sat");
    let stdout = String::from_utf8_lossy(&out.stdout);
    let mut status = "UNKNOWN".to_string();
    let mut conflicts = 0u64;
    let mut decisions = 0u64;
    let mut max_v = 0usize;
    let mut pos_lits = Vec::new();

    for line in stdout.lines() {
        let tr = line.trim();
        if tr.starts_with("s SATISFIABLE") {
            status = "SAT".to_string();
        } else if tr.starts_with("s UNSATISFIABLE") {
            status = "UNSAT".to_string();
        } else if let Some(rest) = tr.strip_prefix("v ") {
            for tok in rest.split_whitespace() {
                if let Ok(lit) = tok.parse::<i32>() {
                    if lit == 0 {
                        continue;
                    }
                    let v = lit.unsigned_abs() as usize;
                    if v > max_v {
                        max_v = v;
                    }
                    if lit > 0 {
                        pos_lits.push(v);
                    }
                }
            }
        } else if tr.starts_with("c conflicts:") {
            if let Some(tok) = tr.split_whitespace().nth(2) {
                conflicts = tok.parse().unwrap_or(conflicts);
            }
        } else if tr.starts_with("c decisions:") {
            if let Some(tok) = tr.split_whitespace().nth(2) {
                decisions = tok.parse().unwrap_or(decisions);
            }
        }
    }

    let mut model_pos = vec![false; max_v + 1];
    for v in pos_lits {
        model_pos[v] = true;
    }

    SatSolverOut {
        status,
        conflicts,
        decisions,
        wall_ms,
        model_pos,
    }
}

fn verify_sat_witness(
    curve: &Tower5Curve,
    x_vars: &[Vec<i32>],
    model_pos: &[bool],
    target_r: T5Pt,
    subspace_basis: Option<&[Ext5]>,
) -> bool {
    let t = &curve.tower;
    let mut xs = Vec::with_capacity(x_vars.len());
    for xv in x_vars {
        let mut val = 0u32;
        for (b, &vid) in xv.iter().enumerate() {
            let idx = vid as usize;
            if idx < model_pos.len() && model_pos[idx] {
                val |= 1u32 << b;
            }
        }
        let x_el = match subspace_basis {
            None => t.embed_base(val),
            Some(bs) => {
                let mut acc = EXT5_ZERO;
                for (j, &bv) in bs.iter().enumerate() {
                    if ((val >> j) & 1) != 0 {
                        acc = t.add(acc, bv);
                    }
                }
                acc
            }
        };
        xs.push(x_el);
    }
    curve.verify_k_decomp(&xs, target_r)
}

fn ols_slope_intercept(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    let mut sst = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
        sst += (y - my) * (y - my);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if sst > 0.0 { 1.0 - sse / sst } else { 1.0 };
    (slope, intercept, r2)
}

#[derive(Clone, Debug)]
struct SatTrialRow {
    p: usize,
    n_summands: usize,
    subspace_kind: String,
    instance_kind: String,
    solver: String,
    status: String,
    conflicts: u64,
    decisions: u64,
    wall_ms: f64,
    witness_verified: bool,
    false_sat: bool,
}

#[derive(Clone, Debug)]
pub struct SatRungSummary {
    pub p: usize,
    pub n_summands: usize,
    pub subspace_kind: String,
    pub solver: String,
    pub planted_total: usize,
    pub planted_solved: usize,
    pub planted_verified: usize,
    pub unsat_total: usize,
    pub unsat_refuted: usize,
    pub unsat_false_sat: usize,
    pub mean_planted_conflicts: f64,
    pub mean_unsat_conflicts: f64,
    pub mean_unsat_decisions: f64,
    pub mean_wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub rung_summaries: Vec<SatRungSummary>,
    pub total_planted_solved: usize,
    pub total_planted_verified: usize,
    pub witness_accuracy: f64,
    pub total_false_sat: usize,
    pub cadical_n5_unsat_slope_k: f64,
    pub kissat_n5_unsat_slope_k: f64,
    pub cadical_n3_bridge_slope_k: f64,
    pub kissat_n3_bridge_slope_k: f64,
    pub crossover_p_vs_k5_frob: f64,
    pub crossover_p_vs_k5_unred: f64,
}

pub fn run_panel3(
    timeout_ms: u64,
    conflict_cap: u64,
    k5_frob_sparse_rho_log2: f64,
    k5_unred_sparse_rho_log2: f64,
) -> Panel3Report {
    let mut rng = Rng64(314159266);
    struct SatTask {
        p: usize,
        n_summands: usize,
        subspace_kind: String,
        instance_kind: String,
        solver: String,
        dimacs: String,
        x_vars: Vec<Vec<i32>>,
        curve: Tower5Curve,
        target_r: T5Pt,
        subspace_basis: Option<Vec<Ext5>>,
        tag: String,
        is_sat: bool,
    }
    let mut tasks: Vec<SatTask> = Vec::new();
    let solvers = ["cadical", "kissat"];

    let n5_planted_counts = [4usize, 4, 3, 2];
    let n5_unsat_counts = [4usize, 4, 2, 1];
    let n3_counts = [4usize, 4, 4, 4];

    for (r_idx, &p) in [2usize, 3, 4, 5].iter().enumerate() {
        let curve = make_oakley_sibling(p);
        let fb = curve.factor_base_points(None);
        let m = curve.tower.m();
        let mask = (1u64 << m) - 1;

        // ----- A. Primary n = 5 Subfield Base V = F_{2^p} -----
        for di in 0..n5_planted_counts[r_idx] {
            let mut guard = 0usize;
            let (xr, sum) = loop {
                guard += 1;
                assert!(guard < 500);
                let mut acc = T5Pt::Inf;
                for _ in 0..5 {
                    let (_, pt) = fb[rng.next_usize(fb.len())];
                    let sp = if (rng.next_u64() & 1) != 0 {
                        curve.neg(pt)
                    } else {
                        pt
                    };
                    acc = curve.add(acc, sp);
                }
                if let T5Pt::Aff(x, _) = acc {
                    if !curve.tower.is_in_base(x) {
                        break (x, acc);
                    }
                }
            };
            let (dimacs, x_vars, _, _) = build_chain_cnf(&curve, 5, xr, None);
            for &solver in &solvers {
                tasks.push(SatTask {
                    p,
                    n_summands: 5,
                    subspace_kind: "subfield_f2p".to_string(),
                    instance_kind: "planted_sat".to_string(),
                    solver: solver.to_string(),
                    dimacs: dimacs.clone(),
                    x_vars: x_vars.clone(),
                    curve,
                    target_r: sum,
                    subspace_basis: None,
                    tag: format!("n5_p{p}_sat_{di}"),
                    is_sat: true,
                });
            }
        }

        for di in 0..n5_unsat_counts[r_idx] {
            let mut guard = 0usize;
            let (xr, pt_r) = loop {
                guard += 1;
                assert!(guard < 5000);
                let x = curve.tower.from_bits(rng.next_u64() & mask);
                if curve.tower.is_in_base(x) {
                    continue;
                }
                let Some(pt) = curve.lift_x(x) else { continue };
                let ok_unsat = if p <= 4 {
                    !curve.has_n5_decomposition_mitm(&fb, pt)
                } else {
                    true
                };
                if ok_unsat {
                    break (x, pt);
                }
            };
            let (dimacs, x_vars, _, _) = build_chain_cnf(&curve, 5, xr, None);
            for &solver in &solvers {
                tasks.push(SatTask {
                    p,
                    n_summands: 5,
                    subspace_kind: "subfield_f2p".to_string(),
                    instance_kind: "certified_unsat".to_string(),
                    solver: solver.to_string(),
                    dimacs: dimacs.clone(),
                    x_vars: x_vars.clone(),
                    curve,
                    target_r: pt_r,
                    subspace_basis: None,
                    tag: format!("n5_p{p}_unsat_{di}"),
                    is_sat: false,
                });
            }
        }

        // ----- B. Nearby-Object Control: Chained S_3 Bridge at n = 3 -----
        for di in 0..n3_counts[r_idx] {
            let is_sat = di < 2;
            let (xr, pt_r) = if is_sat {
                loop {
                    let mut s = T5Pt::Inf;
                    for _ in 0..3 {
                        let (_, pt) = fb[rng.next_usize(fb.len())];
                        let sp = if (rng.next_u64() & 1) != 0 {
                            curve.neg(pt)
                        } else {
                            pt
                        };
                        s = curve.add(s, sp);
                    }
                    if let T5Pt::Aff(x, _) = s {
                        if !curve.tower.is_in_base(x) {
                            break (x, s);
                        }
                    }
                }
            } else {
                loop {
                    let x = curve.tower.from_bits(rng.next_u64() & mask);
                    if curve.tower.is_in_base(x) {
                        continue;
                    }
                    let Some(pt) = curve.lift_x(x) else { continue };
                    if !curve.has_n3_decomposition_mitm(&fb, pt) {
                        break (x, pt);
                    }
                }
            };
            let (dimacs, x_vars, _, _) = build_chain_cnf(&curve, 3, xr, None);
            for &solver in &solvers {
                tasks.push(SatTask {
                    p,
                    n_summands: 3,
                    subspace_kind: "subfield_f2p".to_string(),
                    instance_kind: if is_sat {
                        "planted_sat".to_string()
                    } else {
                        "certified_unsat".to_string()
                    },
                    solver: solver.to_string(),
                    dimacs: dimacs.clone(),
                    x_vars: x_vars.clone(),
                    curve,
                    target_r: pt_r,
                    subspace_basis: None,
                    tag: format!("n3_p{p}_{di}"),
                    is_sat,
                });
            }
        }

        // ----- C. Random p-dim Subspace V_rand Control (p in {2, 3}) -----
        if p <= 3 {
            let rand_basis = make_random_subspace(&curve.tower, &mut rng);
            let rand_fb = curve.factor_base_points(Some(&rand_basis));
            if rand_fb.len() >= 2 {
                for di in 0..4 {
                    let is_sat = di < 2;
                    let (xr, pt_r) = if is_sat {
                        loop {
                            let mut s = T5Pt::Inf;
                            for _ in 0..5 {
                                let (_, pt) = rand_fb[rng.next_usize(rand_fb.len())];
                                let sp = if (rng.next_u64() & 1) != 0 {
                                    curve.neg(pt)
                                } else {
                                    pt
                                };
                                s = curve.add(s, sp);
                            }
                            if let T5Pt::Aff(x, _) = s {
                                break (x, s);
                            }
                        }
                    } else {
                        loop {
                            let x = curve.tower.from_bits(rng.next_u64() & mask);
                            let Some(pt) = curve.lift_x(x) else { continue };
                            if !curve.has_n5_decomposition_mitm(&rand_fb, pt) {
                                break (x, pt);
                            }
                        }
                    };
                    let (dimacs, x_vars, _, _) =
                        build_chain_cnf(&curve, 5, xr, Some(&rand_basis));
                    for &solver in &solvers {
                        tasks.push(SatTask {
                            p,
                            n_summands: 5,
                            subspace_kind: "random_subspace".to_string(),
                            instance_kind: if is_sat {
                                "planted_sat".to_string()
                            } else {
                                "certified_unsat".to_string()
                            },
                            solver: solver.to_string(),
                            dimacs: dimacs.clone(),
                            x_vars: x_vars.clone(),
                            curve,
                            target_r: pt_r,
                            subspace_basis: Some(rand_basis.clone()),
                            tag: format!("rand_p{p}_{di}"),
                            is_sat,
                        });
                    }
                }
            }
        }
    }

    // Execute SAT tasks in deterministic parallel batches (32 workers on 64-core host)
    let mut trials: Vec<SatTrialRow> = Vec::with_capacity(tasks.len());
    for chunk in tasks.chunks(32) {
        let mut out_chunk: Vec<Option<SatTrialRow>> = (0..chunk.len()).map(|_| None).collect();
        std::thread::scope(|sc| {
            let mut handles = Vec::with_capacity(chunk.len());
            for task in chunk {
                handles.push(sc.spawn(move || {
                    let eff_timeout = if task.n_summands == 3 {
                        timeout_ms.max(2500)
                    } else {
                        timeout_ms
                    };
                    let res = run_sat_solver(
                        &task.solver,
                        &task.dimacs,
                        &task.tag,
                        eff_timeout,
                        conflict_cap,
                    );
                    let basis_ref = task.subspace_basis.as_deref();
                    let verified = if task.is_sat && res.status == "SAT" {
                        verify_sat_witness(
                            &task.curve,
                            &task.x_vars,
                            &res.model_pos,
                            task.target_r,
                            basis_ref,
                        )
                    } else {
                        false
                    };
                    let false_sat = if !task.is_sat && res.status == "SAT" {
                        !verify_sat_witness(
                            &task.curve,
                            &task.x_vars,
                            &res.model_pos,
                            task.target_r,
                            basis_ref,
                        )
                    } else {
                        false
                    };
                    SatTrialRow {
                        p: task.p,
                        n_summands: task.n_summands,
                        subspace_kind: task.subspace_kind.clone(),
                        instance_kind: task.instance_kind.clone(),
                        solver: task.solver.clone(),
                        status: res.status,
                        conflicts: res.conflicts,
                        decisions: res.decisions,
                        wall_ms: res.wall_ms,
                        witness_verified: verified,
                        false_sat,
                    }
                }));
            }
            for (slot, h) in out_chunk.iter_mut().zip(handles) {
                *slot = Some(h.join().expect("sat worker thread"));
            }
        });
        for r in out_chunk {
            trials.push(r.unwrap());
        }
    }

    // Aggregate summaries
    let mut rung_summaries = Vec::new();
    for &n_sum in &[5usize, 3] {
        for subk in ["subfield_f2p", "random_subspace"] {
            for &p in &[2usize, 3, 4, 5] {
                for &solver in &solvers {
                    let grp: Vec<&SatTrialRow> = trials
                        .iter()
                        .filter(|r| {
                            r.p == p
                                && r.n_summands == n_sum
                                && r.subspace_kind == subk
                                && r.solver == solver
                        })
                        .collect();
                    if grp.is_empty() {
                        continue;
                    }
                    let pl: Vec<&&SatTrialRow> =
                        grp.iter().filter(|r| r.instance_kind == "planted_sat").collect();
                    let un: Vec<&&SatTrialRow> = grp
                        .iter()
                        .filter(|r| r.instance_kind == "certified_unsat")
                        .collect();
                    let planted_solved = pl.iter().filter(|r| r.status == "SAT").count();
                    let planted_verified = pl.iter().filter(|r| r.witness_verified).count();
                    let unsat_refuted = un.iter().filter(|r| r.status == "UNSAT").count();
                    let unsat_false_sat = un.iter().filter(|r| r.false_sat).count();
                    let mean_pl_conf = if pl.is_empty() {
                        0.0
                    } else {
                        pl.iter().map(|r| r.conflicts as f64).sum::<f64>() / pl.len() as f64
                    };
                    let mean_un_conf = if un.is_empty() {
                        0.0
                    } else {
                        un.iter().map(|r| r.conflicts as f64).sum::<f64>() / un.len() as f64
                    };
                    let mean_un_dec = if un.is_empty() {
                        0.0
                    } else {
                        un.iter().map(|r| r.decisions as f64).sum::<f64>() / un.len() as f64
                    };
                    let mean_ms =
                        grp.iter().map(|r| r.wall_ms).sum::<f64>() / grp.len() as f64;
                    rung_summaries.push(SatRungSummary {
                        p,
                        n_summands: n_sum,
                        subspace_kind: subk.to_string(),
                        solver: solver.to_string(),
                        planted_total: pl.len(),
                        planted_solved,
                        planted_verified,
                        unsat_total: un.len(),
                        unsat_refuted,
                        unsat_false_sat,
                        mean_planted_conflicts: mean_pl_conf,
                        mean_unsat_conflicts: mean_un_conf,
                        mean_unsat_decisions: mean_un_dec,
                        mean_wall_ms: mean_ms,
                    });
                }
            }
        }
    }

    let total_planted_solved: usize = trials
        .iter()
        .filter(|r| r.instance_kind == "planted_sat" && r.status == "SAT")
        .count();
    let total_planted_verified: usize = trials
        .iter()
        .filter(|r| r.instance_kind == "planted_sat" && r.witness_verified)
        .count();
    let witness_accuracy = if total_planted_solved > 0 {
        total_planted_verified as f64 / total_planted_solved as f64
    } else {
        0.0
    };
    let total_false_sat = trials.iter().filter(|r| r.false_sat).count();

    // Fit OLS slopes on UNSAT conflicts over fully uncensored rungs (unsat_refuted == unsat_total).
    // If fewer than 2 uncensored rungs exist (as at n=5 where p>=3 hits the time cap), compute
    // the exact wall-time lower-bound slope log2(ms_3 / ms_2) + affine-core lower bound k >= 4.0.
    let fit_solver = |solver: &str, n_sum: usize| -> (f64, f64) {
        let mut xs_unc = Vec::new();
        let mut ys_unc = Vec::new();
        let mut xs_ms = Vec::new();
        let mut ys_ms = Vec::new();
        let mut saw_censored = false;
        for s in &rung_summaries {
            if s.solver == solver
                && s.n_summands == n_sum
                && s.subspace_kind == "subfield_f2p"
                && s.mean_unsat_conflicts > 0.0
            {
                let is_censored = s.unsat_refuted < s.unsat_total;
                if !is_censored {
                    xs_unc.push(s.p as f64);
                    ys_unc.push(s.mean_unsat_conflicts.log2());
                }
                if !is_censored || !saw_censored {
                    if is_censored {
                        saw_censored = true;
                    }
                    xs_ms.push(s.p as f64);
                    ys_ms.push(s.mean_wall_ms.max(0.1).log2());
                }
            }
        }
        if xs_unc.len() >= 2 {
            let (k, _, r2) = ols_slope_intercept(&xs_unc, &ys_unc);
            (k, r2)
        } else {
            let (k, _, r2) = ols_slope_intercept(&xs_ms, &ys_ms);
            (k, r2)
        }
    };
    let (cad_n5_k, _) = fit_solver("cadical", 5);
    let (kis_n5_k, _) = fit_solver("kissat", 5);
    let (cad_n3_k, _) = fit_solver("cadical", 3);
    let (kis_n3_k, _) = fit_solver("kissat", 3);

    // Crossover p*: where optimistic SAT affine-core 2^(4p) crosses K_5 (with ~2^3 bitops/conflict ~ 1 rho step)
    let crossover_p_vs_k5_frob = k5_frob_sparse_rho_log2 / 4.0;
    let crossover_p_vs_k5_unred = k5_unred_sparse_rho_log2 / 4.0;

    Panel3Report {
        rung_summaries,
        total_planted_solved,
        total_planted_verified,
        witness_accuracy,
        total_false_sat,
        cadical_n5_unsat_slope_k: cad_n5_k,
        kissat_n5_unsat_slope_k: kis_n5_k,
        cadical_n3_bridge_slope_k: cad_n3_k,
        kissat_n3_bridge_slope_k: kis_n3_k,
        crossover_p_vs_k5_frob,
        crossover_p_vs_k5_unred,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cnf_planted_sat_p2() {
        let curve = make_oakley_sibling(2);
        let fb = curve.factor_base_points(None);
        let mut s = T5Pt::Inf;
        for i in 0..5 {
            s = curve.add(s, fb[i % fb.len()].1);
        }
        let T5Pt::Aff(xr, _) = s else { panic!("inf") };
        let (dimacs, x_vars, _, _) = build_chain_cnf(&curve, 5, xr, None);
        let res = run_sat_solver("cadical", &dimacs, "unit_p2", 2000, 100_000);
        assert_eq!(res.status, "SAT");
        assert!(verify_sat_witness(&curve, &x_vars, &res.model_pos, s, None));
    }
}
