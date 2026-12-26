//! Exact DIMACS CNF Tseitin encoder for binary `S_3(x_1, x_2, x_Q) = 0` over:
//!   (1) `E_a`-pure affine 2-flat unions `bigcup_{s=0}^{F-1} (a_s + span(u_1, u_2))`
//!   (2) Non-`tau`-invariant subspaces `B_V subset V` (with optional naive fixed-target
//!       `tau`-canonical breaking clause `x_1 = x_canon(x_1)` for Panel 2A)
//! and live `cadical 2.1.3` subprocess runner with tight wall-clock timeout.

use crate::gf2n::Gf2n;
use std::io::Write;
use std::process::{Command, Stdio};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct CnfBuilder {
    pub num_vars: i32,
    pub clauses: Vec<Vec<i32>>,
}

impl Default for CnfBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl CnfBuilder {
    pub fn new() -> Self {
        Self {
            num_vars: 0,
            clauses: Vec::new(),
        }
    }

    pub fn new_var(&mut self) -> i32 {
        self.num_vars += 1;
        self.num_vars
    }

    pub fn add_clause(&mut self, cl: Vec<i32>) {
        self.clauses.push(cl);
    }

    /// Encode `out <-> a /\ b`.
    pub fn encode_and(&mut self, a: i32, b: i32) -> i32 {
        let out = self.new_var();
        self.add_clause(vec![-out, a]);
        self.add_clause(vec![-out, b]);
        self.add_clause(vec![-a, -b, out]);
        out
    }

    /// Encode `out <-> (lits[0] /\ lits[1] /\ ...)`.
    pub fn encode_and_many(&mut self, lits: &[i32]) -> i32 {
        let out = self.new_var();
        for &l in lits {
            self.add_clause(vec![-out, l]);
        }
        let mut big = Vec::with_capacity(lits.len() + 1);
        for &l in lits {
            big.push(-l);
        }
        big.push(out);
        self.add_clause(big);
        out
    }

    /// Encode `out <-> OR(lits)` (assumes non-empty `lits`).
    pub fn encode_or(&mut self, lits: &[i32]) -> i32 {
        if lits.is_empty() {
            let v = self.new_var();
            self.add_clause(vec![-v]);
            return v;
        }
        if lits.len() == 1 {
            return lits[0];
        }
        let out = self.new_var();
        for &l in lits {
            self.add_clause(vec![-l, out]);
        }
        let mut big = Vec::with_capacity(lits.len() + 1);
        big.push(-out);
        big.extend_from_slice(lits);
        self.add_clause(big);
        out
    }

    /// Encode `a ^ b = c`.
    pub fn encode_xor2(&mut self, a: i32, b: i32) -> i32 {
        let c = self.new_var();
        self.add_clause(vec![-a, -b, -c]);
        self.add_clause(vec![a, b, -c]);
        self.add_clause(vec![a, -b, c]);
        self.add_clause(vec![-a, b, c]);
        c
    }

    /// Assert `XOR(lits) == rhs_bit` by balanced binary tree of 2-XOR Tseitin gates.
    pub fn assert_xor_eq(&mut self, lits: &[i32], rhs_bit: bool) {
        if lits.is_empty() {
            if rhs_bit {
                self.add_clause(vec![]);
            }
            return;
        }
        let mut cur: Vec<i32> = lits.to_vec();
        while cur.len() > 2 {
            let mut next = Vec::with_capacity(cur.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < cur.len() {
                next.push(self.encode_xor2(cur[i], cur[i + 1]));
                i += 2;
            }
            if i < cur.len() {
                next.push(cur[i]);
            }
            cur = next;
        }
        if cur.len() == 1 {
            let v = cur[0];
            self.add_clause(vec![if rhs_bit { v } else { -v }]);
        } else {
            let a = cur[0];
            let b = cur[1];
            if rhs_bit {
                // a ^ b == 1
                self.add_clause(vec![a, b]);
                self.add_clause(vec![-a, -b]);
            } else {
                // a ^ b == 0
                self.add_clause(vec![-a, b]);
                self.add_clause(vec![a, -b]);
            }
        }
    }

    pub fn to_dimacs(&self) -> String {
        let mut s = format!("p cnf {} {}\n", self.num_vars, self.clauses.len());
        for cl in &self.clauses {
            for &l in cl {
                s.push_str(&format!("{l} "));
            }
            s.push_str("0\n");
        }
        s
    }
}

#[derive(Clone, Debug)]
pub enum SatOutcome {
    Sat(u32, u32),
    Unsat,
    Timeout,
}

#[derive(Clone, Debug)]
pub struct SatRunResult {
    pub outcome: SatOutcome,
    pub num_vars: i32,
    pub num_clauses: usize,
    pub wall_us: u64,
}

/// Encode `x_bits[0..n]` as `Option<i32>` (`None` = constant `0`) constrained to lie in
/// `B_flat = { a_s ^ (c0*u1) ^ (c1*u2) : 0 <= s < F, c0, c1 in {0,1} }` (`F = 2^r`).
/// Returns `(x_bits, idx_bits_msb_first)`.
fn encode_flat_point(
    cnf: &mut CnfBuilder,
    n: u32,
    flats: &[u32],
    u1: u32,
    u2: u32,
) -> (Vec<Option<i32>>, Vec<i32>) {
    let f = flats.len();
    assert!(f.is_power_of_two());
    let r = f.trailing_zeros() as usize;
    let idx_bits: Vec<i32> = (0..r).map(|_| cnf.new_var()).collect();
    let c0 = cnf.new_var();
    let c1 = cnf.new_var();

    let mut sels = Vec::with_capacity(f);
    let mut lits = Vec::with_capacity(r);
    for s in 0..f {
        lits.clear();
        for (bit, &v) in idx_bits.iter().enumerate() {
            if ((s >> bit) & 1) != 0 {
                lits.push(v);
            } else {
                lits.push(-v);
            }
        }
        sels.push(cnf.encode_and_many(&lits));
    }

    let mut x_bits = Vec::with_capacity(n as usize);
    for bit in 0..n {
        let on_sels: Vec<i32> = (0..f)
            .filter(|&s| ((flats[s] >> bit) & 1) != 0)
            .map(|s| sels[s])
            .collect();
        let mut cur = if on_sels.is_empty() {
            None
        } else {
            Some(cnf.encode_or(&on_sels))
        };
        if ((u1 >> bit) & 1) != 0 {
            cur = Some(match cur {
                None => c0,
                Some(v) => cnf.encode_xor2(v, c0),
            });
        }
        if ((u2 >> bit) & 1) != 0 {
            cur = Some(match cur {
                None => c1,
                Some(v) => cnf.encode_xor2(v, c1),
            });
        }
        x_bits.push(cur);
    }

    let mut order_bits = Vec::with_capacity(r + 2);
    for &v in idx_bits.iter().rev() {
        order_bits.push(v);
    }
    order_bits.push(c1);
    order_bits.push(c0);
    (x_bits, order_bits)
}

/// Assert lexicographic `a <= b` on MSB-first bit vectors (sound `m = 2` swap symmetry).
fn assert_lex_le(cnf: &mut CnfBuilder, a: &[i32], b: &[i32]) {
    assert_eq!(a.len(), b.len());
    let mut eq_prev: Option<i32> = None;
    for (&ai, &bi) in a.iter().zip(b.iter()) {
        // eq_prev -> (ai -> bi), i.e., !eq_prev \/ !ai \/ bi
        match eq_prev {
            None => cnf.add_clause(vec![-ai, bi]),
            Some(ep) => cnf.add_clause(vec![-ep, -ai, bi]),
        }
        // eq_i <-> (ai == bi) /\ eq_prev
        let eq_bit = cnf.new_var();
        cnf.add_clause(vec![-eq_bit, -ai, bi]);
        cnf.add_clause(vec![-eq_bit, ai, -bi]);
        cnf.add_clause(vec![eq_bit, ai, bi]);
        cnf.add_clause(vec![eq_bit, -ai, -bi]);
        eq_prev = Some(match eq_prev {
            None => eq_bit,
            Some(ep) => cnf.encode_and(ep, eq_bit),
        });
    }
}

/// Encode `x_bits[0..n]` as `Option<i32>` constrained to an explicit pool of valid abscissae.
fn encode_pool_point(
    cnf: &mut CnfBuilder,
    field: &Gf2n,
    pool: &[u32],
    forbid_non_canon: bool,
) -> (Vec<Option<i32>>, Vec<i32>) {
    let m = pool.len();
    assert!(m >= 1);
    let r = (m.next_power_of_two()).trailing_zeros().max(1) as usize;
    let total = 1usize << r;
    let idx_bits: Vec<i32> = (0..r).map(|_| cnf.new_var()).collect();

    let mut sels = Vec::with_capacity(m);
    let mut lits = Vec::with_capacity(r);
    #[allow(clippy::needless_range_loop)]
    for s in 0..total {
        lits.clear();
        for (bit, &v) in idx_bits.iter().enumerate() {
            if ((s >> bit) & 1) != 0 {
                lits.push(v);
            } else {
                lits.push(-v);
            }
        }
        if s >= m {
            let neg_cl: Vec<i32> = lits.iter().map(|&l| -l).collect();
            cnf.add_clause(neg_cl);
        } else if forbid_non_canon && !field.is_tau_canon(pool[s]) {
            let neg_cl: Vec<i32> = lits.iter().map(|&l| -l).collect();
            cnf.add_clause(neg_cl);
            sels.push(None);
        } else {
            sels.push(Some(cnf.encode_and_many(&lits)));
        }
    }

    let mut x_bits = Vec::with_capacity(field.n as usize);
    for bit in 0..field.n {
        let on_sels: Vec<i32> = (0..m)
            .filter(|&s| ((pool[s] >> bit) & 1) != 0)
            .filter_map(|s| sels[s])
            .collect();
        if on_sels.is_empty() {
            x_bits.push(None);
        } else {
            x_bits.push(Some(cnf.encode_or(&on_sels)));
        }
    }
    let order_bits: Vec<i32> = idx_bits.iter().rev().copied().collect();
    (x_bits, order_bits)
}

/// Append exact `S_3(x1, x2, x_q) = 0` constraints in `GF(2^n)` skipping constant-zero bits.
fn encode_s3_constraint(
    cnf: &mut CnfBuilder,
    field: &Gf2n,
    x1: &[Option<i32>],
    x2: &[Option<i32>],
    x_q: u32,
) {
    let n = field.n as usize;
    let mut prod_terms: Vec<Vec<i32>> = vec![Vec::new(); n];
    for (i, &x1_opt) in x1.iter().enumerate().take(n) {
        let Some(x1_i) = x1_opt else { continue };
        let mut zi = 1u32 << i;
        for (j, &x2_opt) in x2.iter().enumerate().take(n) {
            let z_ij = if j == 0 {
                zi
            } else {
                zi = field.mul(zi, 2);
                zi
            };
            let Some(x2_j) = x2_opt else { continue };
            let m_ij = cnf.encode_and(x1_i, x2_j);
            for (k, bucket) in prod_terms.iter_mut().enumerate().take(n) {
                if ((z_ij >> k) & 1) != 0 {
                    bucket.push(m_ij);
                }
            }
        }
    }

    let mut p_vars: Vec<Option<i32>> = Vec::with_capacity(n);
    for terms in &prod_terms {
        if terms.is_empty() {
            p_vars.push(None);
        } else {
            let mut cur = terms.clone();
            while cur.len() > 1 {
                let mut next = Vec::with_capacity(cur.len().div_ceil(2));
                let mut idx = 0;
                while idx + 1 < cur.len() {
                    next.push(cnf.encode_xor2(cur[idx], cur[idx + 1]));
                    idx += 2;
                }
                if idx < cur.len() {
                    next.push(cur[idx]);
                }
                cur = next;
            }
            p_vars.push(Some(cur[0]));
        }
    }

    let xq2 = field.sq(x_q);
    let mut row_lits: Vec<Vec<i32>> = vec![Vec::new(); n];
    for i in 0..n {
        let ei = 1u32 << i;
        let ei2 = field.sq(ei);
        let lp_i = ei2 ^ field.mul(x_q, ei);
        let lx_i = field.mul(xq2, ei2);
        for (k, bucket) in row_lits.iter_mut().enumerate().take(n) {
            if ((lp_i >> k) & 1) != 0
                && let Some(pv) = p_vars[i]
            {
                bucket.push(pv);
            }
            if ((lx_i >> k) & 1) != 0 {
                if let Some(v1) = x1[i] {
                    bucket.push(v1);
                }
                if let Some(v2) = x2[i] {
                    bucket.push(v2);
                }
            }
        }
    }

    for (k, bucket) in row_lits.iter().enumerate().take(n) {
        cnf.assert_xor_eq(bucket, k == 0);
    }
}

fn run_cadical(
    cnf: &CnfBuilder,
    x1_vars: &[Option<i32>],
    x2_vars: &[Option<i32>],
    timeout_ms: u64,
) -> SatRunResult {
    let dimacs = cnf.to_dimacs();
    let timeout_s = timeout_ms.div_ceil(1000).max(1);
    let t0 = Instant::now();
    let mut child = Command::new("cadical")
        .arg("-q")
        .arg("-t")
        .arg(timeout_s.to_string())
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .expect("failed to spawn cadical 2.1.3");
    if let Some(mut stdin) = child.stdin.take() {
        stdin
            .write_all(dimacs.as_bytes())
            .expect("failed to write DIMACS to cadical");
    }
    let output = child.wait_with_output().expect("cadical wait failed");
    let wall_us = t0.elapsed().as_micros() as u64;
    let code = output.status.code().unwrap_or(0);
    let outcome = match code {
        10 => {
            let stdout = String::from_utf8_lossy(&output.stdout);
            let mut assign = vec![false; (cnf.num_vars + 1) as usize];
            for line in stdout.lines() {
                if let Some(rest) = line.strip_prefix("v ") {
                    for tok in rest.split_whitespace() {
                        if let Ok(lit) = tok.parse::<i32>()
                            && lit > 0
                            && (lit as usize) < assign.len()
                        {
                            assign[lit as usize] = true;
                        }
                    }
                }
            }
            let mut x1 = 0u32;
            for (i, &v_opt) in x1_vars.iter().enumerate() {
                if let Some(v) = v_opt
                    && assign[v as usize]
                {
                    x1 |= 1u32 << i;
                }
            }
            let mut x2 = 0u32;
            for (i, &v_opt) in x2_vars.iter().enumerate() {
                if let Some(v) = v_opt
                    && assign[v as usize]
                {
                    x2 |= 1u32 << i;
                }
            }
            SatOutcome::Sat(x1, x2)
        }
        20 => SatOutcome::Unsat,
        _ => SatOutcome::Timeout,
    };

    SatRunResult {
        outcome,
        num_vars: cnf.num_vars,
        num_clauses: cnf.clauses.len(),
        wall_us,
    }
}

/// Solve `S_3(x1, x2, x_q) = 0` over an `E_a`-pure affine 2-flat union via live `cadical 2.1.3`
/// with sound `m = 2` swap symmetry breaking (`idx_1 <= idx_2`).
pub fn solve_flat_sat_cadical(
    field: &Gf2n,
    flats: &[u32],
    u1: u32,
    u2: u32,
    x_q: u32,
    timeout_ms: u64,
) -> SatRunResult {
    let mut cnf = CnfBuilder::new();
    let (x1_vars, ord1) = encode_flat_point(&mut cnf, field.n, flats, u1, u2);
    let (x2_vars, ord2) = encode_flat_point(&mut cnf, field.n, flats, u1, u2);
    assert_lex_le(&mut cnf, &ord1, &ord2);
    encode_s3_constraint(&mut cnf, field, &x1_vars, &x2_vars, x_q);
    run_cadical(&cnf, &x1_vars, &x2_vars, timeout_ms)
}

/// Solve `S_3(x1, x2, x_q) = 0` over a subspace point pool `B_V`, optionally adding
/// the naive (unsound) fixed-target `tau`-canonical symmetry-breaking clause on `x_1`.
pub fn solve_pool_sat_cadical(
    field: &Gf2n,
    pool: &[u32],
    x_q: u32,
    forbid_non_canon_x1: bool,
    timeout_ms: u64,
) -> SatRunResult {
    let mut cnf = CnfBuilder::new();
    let (x1_vars, ord1) = encode_pool_point(&mut cnf, field, pool, forbid_non_canon_x1);
    let (x2_vars, ord2) = encode_pool_point(&mut cnf, field, pool, false);
    if !forbid_non_canon_x1 {
        assert_lex_le(&mut cnf, &ord1, &ord2);
    }
    encode_s3_constraint(&mut cnf, field, &x1_vars, &x2_vars, x_q);
    run_cadical(&cnf, &x1_vars, &x2_vars, timeout_ms)
}
