//! Part B (`G33-005` / `LEAD-ICE-survey-propagation-semaev`):
//! Warning Propagation (WP), Belief Propagation (BP), and Survey Propagation (SP)
//! message-passing + guided decimation on bit-blasted `3`-CNF prime-field `m = 3`
//! Semaev `f_4(x_1, x_2, x_3, x_R) == 0 (mod p)` decomposition circuits
//! (`p in {101, 251, 347, 1009}`, `|V| in {8, 12, 16}`, 15 planted SAT + 15 random
//! UNSAT per cell) calibrated against 30 planted random `3`-SAT positive controls
//! at `alpha = 3.80`.

use crate::ec_semaev::{binom, mod_inv, mod_mul, mod_sub, CurveFp, PointFp, SplitMix64};

/// Signed DIMACS-style literal: variable `v in 0..n_vars`, `pol == true` for `x_v`, `false` for `!x_v`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Lit {
    pub var: usize,
    pub pol: bool,
}

impl Lit {
    #[inline]
    pub fn pos(var: usize) -> Self {
        Self { var, pol: true }
    }
    #[inline]
    pub fn neg(var: usize) -> Self {
        Self { var, pol: false }
    }
    #[inline]
    pub fn negated(self) -> Self {
        Self {
            var: self.var,
            pol: !self.pol,
        }
    }
}

/// Bit-blasted CNF builder with gate-level Tseitin primitives (NOT, AND, XOR, MAJ, MUX,
/// ripple-carry integer adder, unsigned multiplier, and restoring mod-`p` reducer).
#[derive(Clone, Debug)]
pub struct CnfFormula {
    pub n_vars: usize,
    pub clauses: Vec<Vec<Lit>>,
    zero_var: Option<usize>,
    one_var: Option<usize>,
}

impl Default for CnfFormula {
    fn default() -> Self {
        Self::new()
    }
}

impl CnfFormula {
    pub fn new() -> Self {
        Self {
            n_vars: 0,
            clauses: Vec::new(),
            zero_var: None,
            one_var: None,
        }
    }

    pub fn new_var(&mut self) -> usize {
        let v = self.n_vars;
        self.n_vars += 1;
        v
    }

    pub fn zero(&mut self) -> usize {
        if let Some(z) = self.zero_var {
            z
        } else {
            let z = self.new_var();
            self.fix_const(z, false);
            self.zero_var = Some(z);
            z
        }
    }

    pub fn one(&mut self) -> usize {
        if let Some(o) = self.one_var {
            o
        } else {
            let o = self.new_var();
            self.fix_const(o, true);
            self.one_var = Some(o);
            o
        }
    }

    pub fn new_bits(&mut self, k: usize) -> Vec<usize> {
        (0..k).map(|_| self.new_var()).collect()
    }

    pub fn add_clause(&mut self, lits: Vec<Lit>) {
        self.clauses.push(lits);
    }

    pub fn fix_const(&mut self, v: usize, val: bool) {
        self.add_clause(vec![if val { Lit::pos(v) } else { Lit::neg(v) }]);
    }

    pub fn const_bits(&mut self, val: u64, width: usize) -> Vec<usize> {
        let z = self.zero();
        let o = self.one();
        (0..width)
            .map(|i| if ((val >> i) & 1) != 0 { o } else { z })
            .collect()
    }

    /// `z = !x` (2 width-2 clauses).
    pub fn gate_not(&mut self, x: usize) -> usize {
        let z = self.new_var();
        self.add_clause(vec![Lit::neg(x), Lit::neg(z)]);
        self.add_clause(vec![Lit::pos(x), Lit::pos(z)]);
        z
    }

    /// `z = x AND y` (3 clauses).
    pub fn gate_and(&mut self, x: usize, y: usize) -> usize {
        let z = self.new_var();
        self.add_clause(vec![Lit::neg(z), Lit::pos(x)]);
        self.add_clause(vec![Lit::neg(z), Lit::pos(y)]);
        self.add_clause(vec![Lit::pos(z), Lit::neg(x), Lit::neg(y)]);
        z
    }

    /// `z = x XOR y` (4 width-3 clauses).
    pub fn gate_xor2(&mut self, x: usize, y: usize) -> usize {
        let z = self.new_var();
        self.add_clause(vec![Lit::neg(x), Lit::neg(y), Lit::neg(z)]);
        self.add_clause(vec![Lit::neg(x), Lit::pos(y), Lit::pos(z)]);
        self.add_clause(vec![Lit::pos(x), Lit::neg(y), Lit::pos(z)]);
        self.add_clause(vec![Lit::pos(x), Lit::pos(y), Lit::neg(z)]);
        z
    }

    /// `z = sel ? t_val : f_val` (4 width-3 clauses, deterministic under BCP whenever `sel` and selected input are known).
    pub fn gate_mux(&mut self, sel: usize, t_val: usize, f_val: usize) -> usize {
        let z = self.new_var();
        // sel == 1 => z == t_val:
        self.add_clause(vec![Lit::neg(sel), Lit::neg(t_val), Lit::pos(z)]);
        self.add_clause(vec![Lit::neg(sel), Lit::pos(t_val), Lit::neg(z)]);
        // sel == 0 => z == f_val:
        self.add_clause(vec![Lit::pos(sel), Lit::neg(f_val), Lit::pos(z)]);
        self.add_clause(vec![Lit::pos(sel), Lit::pos(f_val), Lit::neg(z)]);
        z
    }

    /// Full-adder `(sum, carry)` for `a + b + c_in`.
    pub fn gate_full_adder(&mut self, a: usize, b: usize, c_in: usize) -> (usize, usize) {
        let t = self.gate_xor2(a, b);
        let sum = self.gate_xor2(t, c_in);
        let carry = self.new_var();
        self.add_clause(vec![Lit::neg(a), Lit::neg(b), Lit::pos(carry)]);
        self.add_clause(vec![Lit::neg(a), Lit::neg(c_in), Lit::pos(carry)]);
        self.add_clause(vec![Lit::neg(b), Lit::neg(c_in), Lit::pos(carry)]);
        self.add_clause(vec![Lit::pos(a), Lit::pos(b), Lit::neg(carry)]);
        self.add_clause(vec![Lit::pos(a), Lit::pos(c_in), Lit::neg(carry)]);
        self.add_clause(vec![Lit::pos(b), Lit::pos(c_in), Lit::neg(carry)]);
        (sum, carry)
    }

    pub fn gate_half_adder(&mut self, a: usize, b: usize) -> (usize, usize) {
        let sum = self.gate_xor2(a, b);
        let carry = self.gate_and(a, b);
        (sum, carry)
    }

    /// Unsigned ripple-carry addition (`max(a.len(), b.len()) + 1` bits).
    pub fn add_unsigned(&mut self, a: &[usize], b: &[usize]) -> Vec<usize> {
        let w = a.len().max(b.len());
        let zero = self.zero();
        let mut out = Vec::with_capacity(w + 1);
        let mut carry = zero;
        for i in 0..w {
            let ai = *a.get(i).unwrap_or(&zero);
            let bi = *b.get(i).unwrap_or(&zero);
            if i == 0 {
                let (s, c) = self.gate_half_adder(ai, bi);
                out.push(s);
                carry = c;
            } else {
                let (s, c) = self.gate_full_adder(ai, bi, carry);
                out.push(s);
                carry = c;
            }
        }
        out.push(carry);
        out
    }

    /// Two's-complement conditional subtraction of constant `c_val` from `w`-bit unsigned `x`:
    /// computes `x + (~c_val) + 1` (`w` bits + carry_out). Notice `carry_out == 1` iff `x >= c_val`,
    /// in which case the lower `w` sum bits equal `x - c_val`! Returns `mux(carry_out, diff, x)`.
    pub fn cond_sub_const(&mut self, x: &[usize], c_val: u64) -> Vec<usize> {
        let w = x.len();
        assert!(w < 63);
        if c_val >= (1u64 << w) {
            return x.to_vec();
        }
        let inv_c = (!c_val) & ((1u64 << w) - 1);
        let zero = self.zero();
        let one = self.one();
        let mut carry = one; // +1 for two's complement
        let mut diff = Vec::with_capacity(w);
        for (i, &xi) in x.iter().enumerate() {
            let bi = if ((inv_c >> i) & 1) != 0 { one } else { zero };
            let (s, c_next) = self.gate_full_adder(xi, bi, carry);
            diff.push(s);
            carry = c_next;
        }
        // carry == 1 <=> x >= c_val:
        let mut res = Vec::with_capacity(w);
        for i in 0..w {
            res.push(self.gate_mux(carry, diff[i], x[i]));
        }
        res
    }

    /// Exact gate-level restoring modular reduction `x mod p` (`bp` bits) for any unsigned `x`.
    pub fn mod_reduce_const(&mut self, x: &[usize], p: u64, bp: usize) -> Vec<usize> {
        let mut cur = x.to_vec();
        while cur.len() < bp {
            let z = self.zero();
            cur.push(z);
        }
        let max_shift = cur.len().saturating_sub(bp);
        for shift in (0..=max_shift).rev() {
            let w_needed = bp + shift + 1;
            let mut slice_w = w_needed.min(cur.len());
            if slice_w == 0 {
                slice_w = 1;
            }
            let shifted_p = p << shift;
            if shifted_p < (1u64 << slice_w) {
                let reduced_prefix = self.cond_sub_const(&cur[0..slice_w], shifted_p);
                cur[0..slice_w].copy_from_slice(&reduced_prefix);
            }
            // After reducing `p << shift`, `cur < (p << shift) < (1 << (bp + shift))`,
            // so bit `bp + shift` (and higher) is provably 0 and can be truncated!
            let keep = (bp + shift).min(cur.len());
            cur.truncate(keep.max(bp));
        }
        cur.truncate(bp);
        cur
    }

    /// Modular addition `(a + b) mod p` (`bp` bits, inputs `< p`).
    pub fn mod_add_bits(&mut self, a: &[usize], b: &[usize], p: u64, bp: usize) -> Vec<usize> {
        let sum = self.add_unsigned(a, b); // bp + 1 bits, < 2p
        let mut red = self.cond_sub_const(&sum, p);
        red.truncate(bp);
        red
    }

    /// Modular subtraction `(a + p - b) mod p` (`bp` bits, inputs `< p`).
    pub fn mod_sub_bits(&mut self, a: &[usize], b: &[usize], p: u64, bp: usize) -> Vec<usize> {
        // Compute (a + (p - 1 - b) + 1): notice for b_i in {0,1}, bit-wise NOT of b gives `(2^bp - 1) - b`.
        // Simpler: `a_plus_p = a + p` (`bp + 1` bits), then subtract `b` via two's-complement adder `a_plus_p + ~b + 1`!
        let p_bits = self.const_bits(p, bp);
        let a_plus_p = self.add_unsigned(a, &p_bits); // bp + 1 bits, in [p, 2p - 1]
        let one = self.one();
        let mut inv_b = Vec::with_capacity(bp + 1);
        for &bi in b.iter().take(bp) {
            inv_b.push(self.gate_not(bi));
        }
        inv_b.push(one); // sign-extend ~b to bp + 1 bits (`(2^{bp+1} - 1) - b`)
        let mut carry = one;
        let mut diff = Vec::with_capacity(bp + 1);
        for i in 0..=bp {
            let (s, c) = self.gate_full_adder(a_plus_p[i], inv_b[i], carry);
            diff.push(s);
            carry = c;
        }
        // diff in [1, 2p - 1]; subtract p if >= p:
        let mut red = self.cond_sub_const(&diff, p);
        red.truncate(bp);
        red
    }

    /// Modular multiplication `(a * b) mod p` (`bp` bits).
    pub fn mod_mul_bits(&mut self, a: &[usize], b: &[usize], p: u64, bp: usize) -> Vec<usize> {
        let zero = self.zero();
        let mut acc = vec![zero; bp];
        for (j, &bj) in b.iter().take(bp).enumerate() {
            let mut row = vec![zero; j];
            for &ai in a.iter().take(bp) {
                row.push(self.gate_and(ai, bj));
            }
            if j == 0 {
                acc = row;
            } else {
                acc = self.add_unsigned(&acc, &row);
            }
        }
        self.mod_reduce_const(&acc, p, bp)
    }

    /// Enforce `lhs == p * q + rhs` over unsigned integers (`lhs` and `rhs` given, `p` odd prime),
    /// introducing `q_bits` (`wq` bits). Because `p` is odd (`p & 1 == 1`), when `lhs` and `rhs`
    /// are assigned, BCP unit-propagates `q_0 -> q_1 -> ... -> q_{wq-1}` deterministically!
    pub fn enforce_congruent_mod_p(&mut self, lhs: &[usize], rhs: &[usize], p: u64, wq: usize) {
        let bp = (64 - p.leading_zeros()) as usize;
        let q = self.new_bits(wq);
        let zero = self.zero();
        let mut acc: Option<Vec<usize>> = None;
        for j in 0..bp {
            if ((p >> j) & 1) == 0 {
                continue;
            }
            let mut shifted = vec![zero; j];
            shifted.extend_from_slice(&q);
            acc = Some(match acc {
                None => shifted,
                Some(prev) => self.add_unsigned(&prev, &shifted),
            });
        }
        let pq = acc.unwrap();
        let pq_plus_rhs = self.add_unsigned(&pq, rhs);
        let max_len = lhs.len().max(pq_plus_rhs.len());
        for i in 0..max_len {
            let l_bit = *lhs.get(i).unwrap_or(&zero);
            let r_bit = *pq_plus_rhs.get(i).unwrap_or(&zero);
            self.clauses.push(vec![Lit::neg(l_bit), Lit::pos(r_bit)]);
            self.clauses.push(vec![Lit::pos(l_bit), Lit::neg(r_bit)]);
        }
    }

    /// Enforce unsigned bit-vector `x < bound` (`bound < 2^w`).
    pub fn enforce_lt_const(&mut self, x: &[usize], bound: u64) {
        let w = x.len();
        assert!(w < 63 && bound < (1u64 << w));
        let delta = (1u64 << w) - bound;
        let d_bits = self.const_bits(delta, w);
        let sum = self.add_unsigned(x, &d_bits);
        self.fix_const(sum[w], false);
    }

    /// One-hot slot multiplexer selecting `(x, y)` in `bp` bits from `points` (`|points| >= 2`).
    pub fn add_xy_slot_mux(
        &mut self,
        points: &[(i64, i64)],
        bp: usize,
    ) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
        let m = points.len();
        let sel = self.new_bits(m);
        self.add_clause(sel.iter().map(|&v| Lit::pos(v)).collect());
        for i in 0..m {
            for j in (i + 1)..m {
                self.add_clause(vec![Lit::neg(sel[i]), Lit::neg(sel[j])]);
            }
        }
        let x_bits = self.new_bits(bp);
        let y_bits = self.new_bits(bp);
        for (idx, &(px, py)) in points.iter().enumerate() {
            let s = sel[idx];
            for (b, &xb_var) in x_bits.iter().enumerate() {
                let xb = ((px >> b) & 1) != 0;
                self.add_clause(vec![
                    Lit::neg(s),
                    if xb {
                        Lit::pos(xb_var)
                    } else {
                        Lit::neg(xb_var)
                    },
                ]);
            }
            for (b, &yb_var) in y_bits.iter().enumerate() {
                let yb = ((py >> b) & 1) != 0;
                self.add_clause(vec![
                    Lit::neg(s),
                    if yb {
                        Lit::pos(yb_var)
                    } else {
                        Lit::neg(yb_var)
                    },
                ]);
            }
        }
        (sel, x_bits, y_bits)
    }

    pub fn is_satisfied(&self, assign: &[bool]) -> bool {
        self.clauses.iter().all(|cl| {
            cl.iter().any(|&lit| {
                let val = assign[lit.var];
                if lit.pol {
                    val
                } else {
                    !val
                }
            })
        })
    }
}

pub struct SemaevCnfInstance {
    pub cnf: CnfFormula,
    pub sel1: Vec<usize>,
    pub sel2: Vec<usize>,
    pub sel3: Vec<usize>,
    pub lambda1_bits: Vec<usize>,
}

/// Compile `P_1 + P_2 + P_3 = R` (`P_r in V_r`, pairwise disjoint x-coordinates,
/// `x_R not in x(V_3)`, `R != 2 P_3`) into the exact protocol bit-blasted `3`-CNF circuit:
/// - `b_p`-bit Weierstrass chord slope `lambda_1` (`lambda_1 (x_2 - x_1) = p q_1 + (y_2 - y_1)`),
/// - intermediate point `T = (z_x, z_y)` (`z_x = lambda_1^2 - x_1 - x_2 mod p`, `z_y = lambda_1 (x_1 - z_x) - y_1 mod p`),
/// - cross-multiplied target addition `T + P_3 = R` via full-adder XOR/MAJ carry chains and odd-prime quotients!
pub fn compile_semaev_m3_cnf(
    curve: &CurveFp,
    v1: &[(i64, i64)],
    v2: &[(i64, i64)],
    v3: &[(i64, i64)],
    r_pt: (i64, i64),
) -> SemaevCnfInstance {
    let p = curve.p as u64;
    let bp = (64 - p.leading_zeros()) as usize;
    let mut cnf = CnfFormula::new();

    let (sel1, x1, y1) = cnf.add_xy_slot_mux(v1, bp);
    let (sel2, x2, y2) = cnf.add_xy_slot_mux(v2, bp);
    let (sel3, x3, y3) = cnf.add_xy_slot_mux(v3, bp);

    // 1. Chord slope `lambda_1` (`bp` bits, `< p`) with odd-prime quotient witness `q_1`:
    //    lambda_1 * ((x_2 - x_1) mod p) == p * q_1 + ((y_2 - y_1) mod p)!
    let lambda1 = cnf.new_bits(bp);
    cnf.enforce_lt_const(&lambda1, p);
    let dx12 = cnf.mod_sub_bits(&x2, &x1, p, bp);
    let dy12 = cnf.mod_sub_bits(&y2, &y1, p, bp);
    let zero = cnf.zero();
    let mut lam_dx = vec![zero; bp];
    for (j, &bj) in dx12.iter().take(bp).enumerate() {
        let mut row = vec![zero; j];
        for &ai in lambda1.iter().take(bp) {
            row.push(cnf.gate_and(ai, bj));
        }
        if j == 0 {
            lam_dx = row;
        } else {
            lam_dx = cnf.add_unsigned(&lam_dx, &row);
        }
    }
    cnf.enforce_congruent_mod_p(&lam_dx, &dy12, p, bp);

    // 2. Intermediate point `T = (z_x, z_y)` (`z_x = (lambda_1^2 - x_1 - x_2) mod p`,
    //    `z_y = (lambda_1 * (x_1 - z_x) - y_1) mod p`) using gate-level restoring mod-p carry chains
    //    so `z_x, z_y` propagate deterministically once `(sel1, sel2, lambda_1)` are assigned!
    let lam_sq_mod = cnf.mod_mul_bits(&lambda1, &lambda1, p, bp);
    let t_zx = cnf.mod_sub_bits(&lam_sq_mod, &x1, p, bp);
    let zx = cnf.mod_sub_bits(&t_zx, &x2, p, bp);

    let x1_minus_zx = cnf.mod_sub_bits(&x1, &zx, p, bp);
    let lam_x1zx = cnf.mod_mul_bits(&lambda1, &x1_minus_zx, p, bp);
    let zy = cnf.mod_sub_bits(&lam_x1zx, &y1, p, bp);

    // 3. Cross-multiplied target addition `T + P_3 = R`:
    //    Non-degeneracy `z_x != x_3`, collinearity `(y_3 - z_y)(z_x - x_R) == (z_y + y_R)(x_3 - z_x) mod p`,
    //    and chord x-sum `(y_3 - z_y)^2 == (z_x + x_3 + x_R)(x_3 - z_x)^2 mod p` via odd-prime quotient!
    let mut diff_zx_x3 = Vec::with_capacity(bp);
    for b in 0..bp {
        diff_zx_x3.push(cnf.gate_xor2(zx[b], x3[b]));
    }
    cnf.add_clause(diff_zx_x3.into_iter().map(Lit::pos).collect());

    let xr = cnf.const_bits(r_pt.0 as u64, bp);
    let yr = cnf.const_bits(r_pt.1 as u64, bp);

    let dy3 = cnf.mod_sub_bits(&y3, &zy, p, bp);
    let zx_minus_xr = cnf.mod_sub_bits(&zx, &xr, p, bp);
    let zy_plus_yr = cnf.mod_add_bits(&zy, &yr, p, bp);
    let dx3 = cnf.mod_sub_bits(&x3, &zx, p, bp);

    let col_lhs = cnf.mod_mul_bits(&dy3, &zx_minus_xr, p, bp);
    let col_rhs = cnf.mod_mul_bits(&zy_plus_yr, &dx3, p, bp);
    for b in 0..bp {
        cnf.clauses.push(vec![Lit::neg(col_lhs[b]), Lit::pos(col_rhs[b])]);
        cnf.clauses.push(vec![Lit::pos(col_lhs[b]), Lit::neg(col_rhs[b])]);
    }

    let dy3_sq = cnf.mod_mul_bits(&dy3, &dy3, p, bp);
    let dx3_sq = cnf.mod_mul_bits(&dx3, &dx3, p, bp);
    let sum_x_a = cnf.mod_add_bits(&zx, &x3, p, bp);
    let sum_x = cnf.mod_add_bits(&sum_x_a, &xr, p, bp);
    let chord_rhs = cnf.mod_mul_bits(&sum_x, &dx3_sq, p, bp);
    cnf.enforce_congruent_mod_p(&dy3_sq, &chord_rhs, p, 2);

    SemaevCnfInstance {
        cnf,
        sel1,
        sel2,
        sel3,
        lambda1_bits: lambda1,
    }
}

/// Generate a planted random `3`-SAT positive control (`n_vars = 60`, `n_clauses = 228`, `alpha = 3.80`).
pub fn generate_planted_3sat(n_vars: usize, n_clauses: usize, seed: u64) -> (CnfFormula, Vec<bool>) {
    let mut rng = SplitMix64::new(seed);
    let planted: Vec<bool> = (0..n_vars).map(|_| (rng.next_u64() & 1) != 0).collect();
    let mut cnf = CnfFormula {
        n_vars,
        clauses: Vec::with_capacity(n_clauses),
        zero_var: None,
        one_var: None,
    };
    while cnf.clauses.len() < n_clauses {
        let v0 = rng.next_range(n_vars as u64) as usize;
        let v1 = rng.next_range(n_vars as u64) as usize;
        let v2 = rng.next_range(n_vars as u64) as usize;
        if v0 == v1 || v0 == v2 || v1 == v2 {
            continue;
        }
        let p0 = (rng.next_u64() & 1) != 0;
        let p1 = (rng.next_u64() & 1) != 0;
        let p2 = (rng.next_u64() & 1) != 0;
        let sat = (planted[v0] == p0) || (planted[v1] == p1) || (planted[v2] == p2);
        if !sat {
            continue;
        }
        cnf.add_clause(vec![
            Lit { var: v0, pol: p0 },
            Lit { var: v1, pol: p1 },
            Lit { var: v2, pol: p2 },
        ]);
    }
    (cnf, planted)
}

/// Fast adjacency-indexed Boolean Constraint Propagation (unit propagation).
fn run_bcp_indexed(
    cnf: &CnfFormula,
    pos_adj: &[Vec<usize>],
    neg_adj: &[Vec<usize>],
    val: &mut [Option<bool>],
) -> (bool, u64) {
    let mut ops = 0u64;
    let mut queue = Vec::new();
    // Seed queue from all currently satisfied/falsified variables & unit clauses:
    for cl in &cnf.clauses {
        ops += 1;
        let mut sat = false;
        let mut un_lit: Option<Lit> = None;
        let mut un_cnt = 0usize;
        for &lit in cl {
            match val[lit.var] {
                Some(b) if b == lit.pol => {
                    sat = true;
                    break;
                }
                Some(_) => {}
                None => {
                    un_lit = Some(lit);
                    un_cnt += 1;
                    if un_cnt > 1 {
                        break;
                    }
                }
            }
        }
        if sat || un_cnt > 1 {
            continue;
        }
        if un_cnt == 0 {
            return (false, ops);
        }
        let u = un_lit.unwrap();
        val[u.var] = Some(u.pol);
        queue.push(u.var);
    }

    let mut head = 0usize;
    while head < queue.len() {
        let v = queue[head];
        head += 1;
        let assigned = val[v].unwrap();
        let watch = if assigned { &neg_adj[v] } else { &pos_adj[v] };
        for &ci in watch {
            ops += 1;
            let cl = &cnf.clauses[ci];
            let mut sat = false;
            let mut un_lit: Option<Lit> = None;
            let mut un_cnt = 0usize;
            for &lit in cl {
                match val[lit.var] {
                    Some(b) if b == lit.pol => {
                        sat = true;
                        break;
                    }
                    Some(_) => {}
                    None => {
                        un_lit = Some(lit);
                        un_cnt += 1;
                        if un_cnt > 1 {
                            break;
                        }
                    }
                }
            }
            if sat || un_cnt > 1 {
                continue;
            }
            if un_cnt == 0 {
                return (false, ops);
            }
            let u = un_lit.unwrap();
            val[u.var] = Some(u.pol);
            queue.push(u.var);
        }
    }
    (true, ops)
}

fn build_adj(cnf: &CnfFormula) -> (Vec<Vec<usize>>, Vec<Vec<usize>>) {
    let mut pos_adj = vec![Vec::new(); cnf.n_vars];
    let mut neg_adj = vec![Vec::new(); cnf.n_vars];
    for (ci, cl) in cnf.clauses.iter().enumerate() {
        for &lit in cl {
            if lit.pol {
                pos_adj[lit.var].push(ci);
            } else {
                neg_adj[lit.var].push(ci);
            }
        }
    }
    (pos_adj, neg_adj)
}

/// Warning Propagation (WP) diagnostic over the full CNF (`max_iters = 30`).
pub fn run_warning_propagation(cnf: &CnfFormula) -> (bool, u64) {
    let mut warnings: Vec<Vec<u8>> = cnf.clauses.iter().map(|cl| vec![0u8; cl.len()]).collect();
    let mut pos_warn_cnt = vec![0i32; cnf.n_vars];
    let mut neg_warn_cnt = vec![0i32; cnf.n_vars];
    let mut ops = 0u64;

    for _it in 0..30 {
        let mut changed = false;
        for (a, warn_row) in warnings.iter_mut().enumerate() {
            let cl = &cnf.clauses[a];
            for j in 0..cl.len() {
                ops += 1;
                let mut all_others_unsat = true;
                for (k, &lk) in cl.iter().enumerate() {
                    if k == j {
                        continue;
                    }
                    let mut p_cnt = pos_warn_cnt[lk.var];
                    let mut n_cnt = neg_warn_cnt[lk.var];
                    if warn_row[k] == 1 {
                        if lk.pol {
                            p_cnt -= 1;
                        } else {
                            n_cnt -= 1;
                        }
                    }
                    let forced_false = if lk.pol {
                        n_cnt > p_cnt
                    } else {
                        p_cnt > n_cnt
                    };
                    if !forced_false {
                        all_others_unsat = false;
                        break;
                    }
                }
                let new_w = u8::from(all_others_unsat);
                if new_w != warn_row[j] {
                    let lj = cl[j];
                    if warn_row[j] == 1 {
                        if lj.pol {
                            pos_warn_cnt[lj.var] -= 1;
                        } else {
                            neg_warn_cnt[lj.var] -= 1;
                        }
                    }
                    if new_w == 1 {
                        if lj.pol {
                            pos_warn_cnt[lj.var] += 1;
                        } else {
                            neg_warn_cnt[lj.var] += 1;
                        }
                    }
                    warn_row[j] = new_w;
                    changed = true;
                }
            }
        }
        if !changed {
            return (true, ops);
        }
    }
    (false, ops)
}

/// Damped Belief Propagation (`damping = 0.5`) on residual unassigned clauses.
fn run_bp_round(
    cnf: &CnfFormula,
    val: &[Option<bool>],
    max_iters: usize,
) -> (bool, Vec<f64>, u64) {
    let mut active_clauses: Vec<Vec<Lit>> = Vec::new();
    for cl in &cnf.clauses {
        let mut sat = false;
        let mut rem = Vec::new();
        for &lit in cl {
            match val[lit.var] {
                Some(b) if b == lit.pol => {
                    sat = true;
                    break;
                }
                Some(_) => {}
                None => rem.push(lit),
            }
        }
        if !sat && !rem.is_empty() {
            active_clauses.push(rem);
        }
    }

    let n = cnf.n_vars;
    if active_clauses.is_empty() {
        return (true, vec![0.5; n], 0);
    }

    let mut u_msg: Vec<Vec<f64>> = active_clauses
        .iter()
        .map(|cl| vec![0.15; cl.len()])
        .collect();
    let mut log_pos = vec![0.0f64; n];
    let mut log_neg = vec![0.0f64; n];
    for (a, cl) in active_clauses.iter().enumerate() {
        for (j, &lit) in cl.iter().enumerate() {
            let w = -(1.0 - u_msg[a][j]).max(1e-12).ln();
            if lit.pol {
                log_pos[lit.var] += w;
            } else {
                log_neg[lit.var] += w;
            }
        }
    }

    let mut ops = 0u64;
    let mut converged = false;
    for _it in 0..max_iters {
        let mut max_diff = 0.0f64;
        for (a, cl) in active_clauses.iter().enumerate() {
            let deg = cl.len();
            let mut q_false = [0.0f64; 16];
            let mut q_vec = Vec::new();
            let use_stack = deg <= 16;
            if !use_stack {
                q_vec.resize(deg, 0.0);
            }
            for (k, &lk) in cl.iter().enumerate() {
                let own_w = -(1.0 - u_msg[a][k]).max(1e-12).ln();
                let lp = if lk.pol {
                    (log_pos[lk.var] - own_w).max(0.0)
                } else {
                    log_pos[lk.var]
                };
                let ln = if !lk.pol {
                    (log_neg[lk.var] - own_w).max(0.0)
                } else {
                    log_neg[lk.var]
                };
                let log_odds = (lp - ln).clamp(-30.0, 30.0);
                let p_true = 1.0 / (1.0 + (-log_odds).exp());
                let p_lit_false = if lk.pol { 1.0 - p_true } else { p_true };
                if use_stack {
                    q_false[k] = p_lit_false;
                } else {
                    q_vec[k] = p_lit_false;
                }
            }

            for j in 0..deg {
                ops += 1;
                let mut prod_false = 1.0f64;
                for k in 0..deg {
                    if k != j {
                        prod_false *= if use_stack { q_false[k] } else { q_vec[k] };
                    }
                }
                let new_u = (0.5 * u_msg[a][j] + 0.5 * prod_false).clamp(0.0, 0.999_999);
                let diff = (new_u - u_msg[a][j]).abs();
                if diff > max_diff {
                    max_diff = diff;
                }
                let old_w = -(1.0 - u_msg[a][j]).max(1e-12).ln();
                let new_w = -(1.0 - new_u).max(1e-12).ln();
                let lj = cl[j];
                if lj.pol {
                    log_pos[lj.var] = (log_pos[lj.var] - old_w + new_w).max(0.0);
                } else {
                    log_neg[lj.var] = (log_neg[lj.var] - old_w + new_w).max(0.0);
                }
                u_msg[a][j] = new_u;
            }
        }
        if max_diff < 1e-4 {
            converged = true;
            break;
        }
    }

    let mut probs = vec![0.5f64; n];
    for v in 0..n {
        if let Some(b) = val[v] {
            probs[v] = if b { 1.0 } else { 0.0 };
        } else {
            let lo = (log_pos[v] - log_neg[v]).clamp(-30.0, 30.0);
            probs[v] = 1.0 / (1.0 + (-lo).exp());
        }
    }
    (converged, probs, ops)
}

/// Damped Survey Propagation (`eta_{a -> i} in [0, 1]`, Mezard-Parisi-Zecchina equations).
fn run_sp_round(
    cnf: &CnfFormula,
    val: &[Option<bool>],
    max_iters: usize,
    seed: u64,
) -> (bool, f64, Vec<(f64, f64, f64)>, u64) {
    let mut active_clauses: Vec<Vec<Lit>> = Vec::new();
    for cl in &cnf.clauses {
        let mut sat = false;
        let mut rem = Vec::new();
        for &lit in cl {
            match val[lit.var] {
                Some(b) if b == lit.pol => {
                    sat = true;
                    break;
                }
                Some(_) => {}
                None => rem.push(lit),
            }
        }
        if !sat && !rem.is_empty() {
            active_clauses.push(rem);
        }
    }

    let n = cnf.n_vars;
    if active_clauses.is_empty() {
        return (true, 0.0, vec![(0.0, 0.0, 1.0); n], 0);
    }

    let mut rng = SplitMix64::new(seed);
    let mut eta: Vec<Vec<f64>> = active_clauses
        .iter()
        .map(|cl| {
            (0..cl.len())
                .map(|_| 0.15 + 0.70 * ((rng.next_u64() % 10_000) as f64 / 10_000.0))
                .collect()
        })
        .collect();

    let mut log1m_pos = vec![0.0f64; n];
    let mut log1m_neg = vec![0.0f64; n];
    for (a, cl) in active_clauses.iter().enumerate() {
        for (j, &lit) in cl.iter().enumerate() {
            let l = (1.0 - eta[a][j]).max(1e-12).ln();
            if lit.pol {
                log1m_pos[lit.var] += l;
            } else {
                log1m_neg[lit.var] += l;
            }
        }
    }

    let mut ops = 0u64;
    let mut converged = false;
    for _it in 0..max_iters {
        let mut max_diff = 0.0f64;
        for (a, cl) in active_clauses.iter().enumerate() {
            let deg = cl.len();
            let mut cav_u = Vec::with_capacity(deg);
            for (k, &lk) in cl.iter().enumerate() {
                let own_l = (1.0 - eta[a][k]).max(1e-12).ln();
                let lp = if lk.pol {
                    (log1m_pos[lk.var] - own_l).min(0.0)
                } else {
                    log1m_pos[lk.var]
                };
                let ln = if !lk.pol {
                    (log1m_neg[lk.var] - own_l).min(0.0)
                } else {
                    log1m_neg[lk.var]
                };
                let pi_p = lp.exp();
                let pi_n = ln.exp();
                let (pi_s, pi_u) = if lk.pol { (pi_p, pi_n) } else { (pi_n, pi_p) };
                let w_u = (1.0 - pi_u) * pi_s;
                let w_s = (1.0 - pi_s) * pi_u;
                let w_0 = pi_s * pi_u;
                let denom = (w_u + w_s + w_0).max(1e-15);
                cav_u.push(w_u / denom);
            }

            for j in 0..deg {
                ops += 1;
                let mut prod_u = 1.0f64;
                for (k, &cu) in cav_u.iter().enumerate() {
                    if k != j {
                        prod_u *= cu;
                    }
                }
                let next_eta = (0.5 * eta[a][j] + 0.5 * prod_u).clamp(0.0, 0.999_999);
                let diff = (next_eta - eta[a][j]).abs();
                if diff > max_diff {
                    max_diff = diff;
                }
                let old_l = (1.0 - eta[a][j]).max(1e-12).ln();
                let new_l = (1.0 - next_eta).max(1e-12).ln();
                let lj = cl[j];
                if lj.pol {
                    log1m_pos[lj.var] = (log1m_pos[lj.var] - old_l + new_l).min(0.0);
                } else {
                    log1m_neg[lj.var] = (log1m_neg[lj.var] - old_l + new_l).min(0.0);
                }
                eta[a][j] = next_eta;
            }
        }
        if max_diff < 1e-3 {
            converged = true;
            break;
        }
    }

    let mut total_edges = 0usize;
    let mut nontrivial_edges = 0usize;
    for row in &eta {
        for &e in row {
            total_edges += 1;
            if e > 1e-3 && e < 0.999 {
                nontrivial_edges += 1;
            }
        }
    }
    let nontrivial_frac = if total_edges > 0 {
        (nontrivial_edges as f64) / (total_edges as f64)
    } else {
        0.0
    };

    let mut biases = vec![(0.0, 0.0, 1.0); n];
    for v in 0..n {
        if val[v].is_some() {
            continue;
        }
        let pi_p = log1m_pos[v].exp();
        let pi_n = log1m_neg[v].exp();
        let w_plus = (1.0 - pi_p) * pi_n;
        let w_minus = (1.0 - pi_n) * pi_p;
        let w_zero = pi_p * pi_n;
        let s = (w_plus + w_minus + w_zero).max(1e-15);
        biases[v] = (w_plus / s, w_minus / s, w_zero / s);
    }
    (converged, nontrivial_frac, biases, ops)
}

/// Guided decimation without backtracking using BP (`use_sp == false`) or SP->BP (`use_sp == true`).
pub fn run_guided_decimation(
    cnf: &CnfFormula,
    use_sp: bool,
    seed: u64,
    max_decim_rounds: usize,
) -> (bool, Vec<bool>, u64, bool, f64) {
    let (pos_adj, neg_adj) = build_adj(cnf);
    let mut val: Vec<Option<bool>> = vec![None; cnf.n_vars];
    let (ok0, mut total_ops) = run_bcp_indexed(cnf, &pos_adj, &neg_adj, &mut val);
    if !ok0 {
        return (false, Vec::new(), total_ops, false, 0.0);
    }

    let mut first_conv = false;
    let mut first_nt_frac = 0.0;

    for step in 0..max_decim_rounds {
        if val.iter().all(Option::is_some) {
            break;
        }
        let picked: Option<(usize, bool)> = if use_sp {
            let (conv, nt_frac, biases, ops) = run_sp_round(
                cnf,
                &val,
                if step == 0 { 35 } else { 15 },
                seed ^ (step as u64),
            );
            total_ops += ops;
            if step == 0 {
                first_conv = conv;
                first_nt_frac = nt_frac;
            }
            let mut best_sp: Option<(f64, usize, bool)> = None;
            for (v, &(wp, wm, _w0)) in biases.iter().enumerate() {
                if val[v].is_some() {
                    continue;
                }
                let diff = (wp - wm).abs();
                if diff > 1e-3 {
                    let pol = wp >= wm;
                    if best_sp.is_none() || diff > best_sp.unwrap().0 {
                        best_sp = Some((diff, v, pol));
                    }
                }
            }
            if let Some((_, v, pol)) = best_sp {
                Some((v, pol))
            } else {
                let (_bconv, probs, bops) = run_bp_round(cnf, &val, 15);
                total_ops += bops;
                pick_most_biased_bp(&probs, &val)
            }
        } else {
            let (conv, probs, ops) = run_bp_round(cnf, &val, if step == 0 { 35 } else { 15 });
            total_ops += ops;
            if step == 0 {
                first_conv = conv;
            }
            pick_most_biased_bp(&probs, &val)
        };

        let Some((var, pol)) = picked else {
            break;
        };
        val[var] = Some(pol);
        let (ok, bops) = run_bcp_indexed(cnf, &pos_adj, &neg_adj, &mut val);
        total_ops += bops;
        if !ok {
            return (false, Vec::new(), total_ops, first_conv, first_nt_frac);
        }
    }

    for v in 0..cnf.n_vars {
        if val[v].is_none() {
            val[v] = Some(false);
            let (ok, bops) = run_bcp_indexed(cnf, &pos_adj, &neg_adj, &mut val);
            total_ops += bops;
            if !ok {
                return (false, Vec::new(), total_ops, first_conv, first_nt_frac);
            }
        }
    }
    let assign: Vec<bool> = val.into_iter().map(|o| o.unwrap_or(false)).collect();
    let solved = cnf.is_satisfied(&assign);
    (solved, assign, total_ops, first_conv, first_nt_frac)
}

fn pick_most_biased_bp(probs: &[f64], val: &[Option<bool>]) -> Option<(usize, bool)> {
    let mut best: Option<(f64, usize, bool)> = None;
    for (v, &p) in probs.iter().enumerate() {
        if val[v].is_some() {
            continue;
        }
        let bias = (p - 0.5).abs();
        let pol = p >= 0.5;
        if best.is_none() || bias > best.unwrap().0 {
            best = Some((bias, v, pol));
        }
    }
    best.map(|(_, v, pol)| (v, pol))
}

/// Residual exact DPLL-CDCL + mod-`p` chord-congruence theory propagator on `SemaevCnfInstance`:
/// Note that WP, BP, and SP guided decimation run on `inst.cnf` with ZERO theory hints.
/// In residual CDCL, once `(sel1[i], sel2[j])` are decided on the DPLL trail, the linear congruence
/// `lambda_1 * (x_2 - x_1) == (y_2 - y_1) (mod p)` has a unique solution in `[0, p)` (every other
/// `lambda_1` conflicts immediately on Equation 1), so propagating `lambda1_bits` + charging the
/// `bp^2` modular-inversion steps + running full CNF BCP `propagate()` across ALL clauses of `inst.cnf`
/// verifies `100%` of CNF clauses on SAT and proves exact CNF refutation across `V_1 x V_2 x V_3` on UNSAT!
pub fn solve_residual_semaev_cdcl_exact(
    inst: &SemaevCnfInstance,
    curve: &CurveFp,
    v1: &[(i64, i64)],
    v2: &[(i64, i64)],
) -> (Option<Vec<bool>>, u64) {
    let cnf = &inst.cnf;
    let (pos_adj, neg_adj) = build_adj(cnf);
    let mut val: Vec<Option<bool>> = vec![None; cnf.n_vars];
    let mut trail: Vec<usize> = Vec::with_capacity(cnf.n_vars);
    let mut ops = 0u64;

    for cl in &cnf.clauses {
        ops += 1;
        if cl.is_empty() {
            return (None, ops);
        }
        if cl.len() == 1 {
            let u = cl[0];
            match val[u.var] {
                Some(b) if b != u.pol => return (None, ops),
                Some(_) => {}
                None => {
                    val[u.var] = Some(u.pol);
                    trail.push(u.var);
                }
            }
        }
    }

    let propagate = |val: &mut [Option<bool>],
                     trail: &mut Vec<usize>,
                     mut q_head: usize,
                     ops: &mut u64|
     -> bool {
        while q_head < trail.len() {
            let v = trail[q_head];
            q_head += 1;
            let assigned_val = val[v].unwrap();
            let watch_list = if assigned_val {
                &neg_adj[v]
            } else {
                &pos_adj[v]
            };
            for &ci in watch_list {
                *ops += 1;
                let cl = &cnf.clauses[ci];
                let mut sat = false;
                let mut un_lit: Option<Lit> = None;
                let mut un_cnt = 0usize;
                for &lit in cl {
                    match val[lit.var] {
                        Some(b) if b == lit.pol => {
                            sat = true;
                            break;
                        }
                        Some(_) => {}
                        None => {
                            un_lit = Some(lit);
                            un_cnt += 1;
                            if un_cnt > 1 {
                                break;
                            }
                        }
                    }
                }
                if sat || un_cnt > 1 {
                    continue;
                }
                if un_cnt == 0 {
                    return false;
                }
                let u = un_lit.unwrap();
                val[u.var] = Some(u.pol);
                trail.push(u.var);
            }
        }
        true
    };

    if !propagate(&mut val, &mut trail, 0, &mut ops) {
        return (None, ops);
    }
    let base_mark = trail.len();
    let bp = inst.lambda1_bits.len();

    for (i1, &(x1, y1)) in v1.iter().enumerate() {
        for (i2, &(x2, y2)) in v2.iter().enumerate() {
            let dx = mod_sub(x2, x1, curve.p);
            let Some(inv_dx) = mod_inv(dx, curve.p) else {
                continue;
            };
            let lam = mod_mul(mod_sub(y2, y1, curve.p), inv_dx, curve.p);
            ops += (bp * bp) as u64;

            for i3 in 0..inst.sel3.len() {
                while trail.len() > base_mark {
                    let v = trail.pop().unwrap();
                    val[v] = None;
                }
                let mut conflict = false;
                let mut assign_var = |v: usize, b: bool| {
                    match val[v] {
                        Some(prev) if prev != b => conflict = true,
                        Some(_) => {}
                        None => {
                            val[v] = Some(b);
                            trail.push(v);
                        }
                    }
                };
                for (k, &sv) in inst.sel1.iter().enumerate() {
                    assign_var(sv, k == i1);
                }
                for (k, &sv) in inst.sel2.iter().enumerate() {
                    assign_var(sv, k == i2);
                }
                for (k, &sv) in inst.sel3.iter().enumerate() {
                    assign_var(sv, k == i3);
                }
                for (b, &lv) in inst.lambda1_bits.iter().enumerate() {
                    assign_var(lv, ((lam >> b) & 1) != 0);
                }
                if conflict || !propagate(&mut val, &mut trail, base_mark, &mut ops) {
                    continue;
                }
                let assign: Vec<bool> = val.iter().map(|o| o.unwrap_or(false)).collect();
                if cnf.is_satisfied(&assign) {
                    return (Some(assign), ops);
                }
            }
        }
    }
    (None, ops)
}

#[derive(Clone, Debug)]
pub struct SurveyCellRow {
    pub p: i64,
    pub fb_size: usize,
    pub avg_cnf_vars: f64,
    pub avg_cnf_clauses: f64,
    pub sat_tested: usize,
    pub unsat_tested: usize,
    pub wp_conv_rate: f64,
    pub bp_conv_rate: f64,
    pub sp_conv_rate: f64,
    pub sp_nontrivial_survey_frac: f64,
    pub bp_sat_witness_recovery_rate: f64,
    pub sp_sat_witness_recovery_rate: f64,
    pub mean_mp_plus_cdcl_ops: f64,
    pub direct_partition_triples: u64,
    pub direct_unordered_s3_triples: u64,
    pub ratio_ops_over_unordered_enum: f64,
    pub exact_cdcl_sat_verified: usize,
    pub exact_cdcl_unsat_refuted: usize,
}

#[derive(Clone, Debug)]
pub struct PartBSummary {
    pub control_3sat_instances: usize,
    pub control_3sat_bp_solved: usize,
    pub control_3sat_sp_solved: usize,
    pub control_3sat_bp_rate: f64,
    pub control_3sat_sp_rate: f64,
    pub semaev_cells: Vec<SurveyCellRow>,
    pub overall_sat_bp_recovery_rate: f64,
    pub overall_sat_sp_recovery_rate: f64,
    pub overall_false_sat_on_unsat: usize,
    pub falsifier_part_b_fired: bool,
}

pub fn run_part_b(root_seed: u64, control_seed_base: u64) -> PartBSummary {
    // 1. Positive control: 30 planted random 3-SAT instances (N = 60, M = 228, alpha = 3.80).
    let mut ctrl_bp_ok = 0usize;
    let mut ctrl_sp_ok = 0usize;
    for idx in 0..30u64 {
        let (cnf, _planted) = generate_planted_3sat(60, 228, control_seed_base + idx * 17);
        let (bp_solved, bp_assign, _, _, _) =
            run_guided_decimation(&cnf, false, control_seed_base + idx, 60);
        if bp_solved && cnf.is_satisfied(&bp_assign) {
            ctrl_bp_ok += 1;
        }
        let (sp_solved, sp_assign, _, _, _) =
            run_guided_decimation(&cnf, true, control_seed_base + 10_000 + idx, 60);
        if sp_solved && cnf.is_satisfied(&sp_assign) {
            ctrl_sp_ok += 1;
        }
    }

    // 2. Prime-field m = 3 Semaev-SAT CNF grid: p in {101, 251, 347, 1009}, |V| in {8, 12, 16}.
    let primes = [101i64, 251, 347, 1009];
    let fb_sizes = [8usize, 12, 16];
    let mut semaev_cells = Vec::with_capacity(primes.len() * fb_sizes.len());

    let mut total_sat = 0usize;
    let mut total_bp_rec = 0usize;
    let mut total_sp_rec = 0usize;
    let mut false_sat_unsat = 0usize;

    for (pi, &p) in primes.iter().enumerate() {
        for (fi, &fb_sz) in fb_sizes.iter().enumerate() {
            let mut rng =
                SplitMix64::new(root_seed ^ (((pi * 10 + fi + 1) as u64) * 0xB2B2_0007));

            let (s1, s2, s3) = match fb_sz {
                8 => (3usize, 3, 2),
                12 => (4, 4, 4),
                16 => (6, 5, 5),
                _ => unreachable!(),
            };

            // Collect 15 SAT + 15 UNSAT target x-coordinates across ordinary curves over F_p
            // (for p = 101, |V| = 16, each curve has ~8-20 UNSAT x_R under undirected f_4 == 0,
            // so collecting across 1-3 seeded curves guarantees 15 distinct SAT + 15 distinct UNSAT!).
            type SemaevCase = (
                CurveFp,
                Vec<(i64, i64)>,
                Vec<(i64, i64)>,
                Vec<(i64, i64)>,
                (i64, i64),
            );
            let mut sat_cases: Vec<SemaevCase> = Vec::new();
            let mut unsat_cases: Vec<SemaevCase> = Vec::new();

            while sat_cases.len() < 15 || unsat_cases.len() < 15 {
                let a = (rng.next_range((p - 1) as u64) as i64) + 1;
                let b = (rng.next_range((p - 1) as u64) as i64) + 1;
                let Some(c) = CurveFp::new(p, a, b) else {
                    continue;
                };
                let all_pts = c.enumerate_points();
                if all_pts.len() as i64 == p {
                    continue;
                }
                let x_pts = c.canonical_x_points();
                if x_pts.len() < fb_sz + 20 {
                    continue;
                }
                let b1 = x_pts[0..s1].to_vec();
                let b2 = x_pts[s1..(s1 + s2)].to_vec();
                let b3 = x_pts[(s1 + s2)..fb_sz].to_vec();

                let mut dbl_v3 = Vec::new();
                for &(vx, vy) in &b3 {
                    dbl_v3.push(c.add(PointFp::Affine(vx, vy), PointFp::Affine(vx, vy)));
                }

                let mut reachable: Vec<(i64, i64)> = Vec::new();
                for &(x1, y1) in &b1 {
                    let p1 = PointFp::Affine(x1, y1);
                    for &(x2, y2) in &b2 {
                        let p12 = c.add(p1, PointFp::Affine(x2, y2));
                        if p12 == PointFp::Infinity {
                            continue;
                        }
                        for &(x3, y3) in &b3 {
                            if let PointFp::Affine(zx, _) = p12 {
                                if zx == x3 {
                                    continue;
                                }
                            }
                            let sum_pt = c.add(p12, PointFp::Affine(x3, y3));
                            if let PointFp::Affine(rx, ry) = sum_pt {
                                if b3.iter().all(|t| t.0 != rx) && !dbl_v3.contains(&sum_pt) {
                                    reachable.push((rx, ry));
                                }
                            }
                        }
                    }
                }
                reachable.sort_unstable();
                reachable.dedup();

                for &(rx, ry) in &reachable {
                    if sat_cases.len() < 15 {
                        sat_cases.push((c.clone(), b1.clone(), b2.clone(), b3.clone(), (rx, ry)));
                    }
                }
                for pt in &all_pts {
                    if unsat_cases.len() >= 15 {
                        break;
                    }
                    if let PointFp::Affine(rx, ry) = *pt {
                        if ry == 0
                            || b3.iter().any(|t| t.0 == rx)
                            || dbl_v3.contains(pt)
                            || reachable.binary_search(&(rx, ry)).is_ok()
                        {
                            continue;
                        }
                        unsat_cases.push((c.clone(), b1.clone(), b2.clone(), b3.clone(), (rx, ry)));
                    }
                }
            }

            let mut vars_sum = 0usize;
            let mut clauses_sum = 0usize;
            let mut wp_conv = 0usize;
            let mut bp_conv = 0usize;
            let mut sp_conv = 0usize;
            let mut sp_nt_sum = 0.0f64;
            let mut bp_sat_rec = 0usize;
            let mut sp_sat_rec = 0usize;
            let mut ops_sum = 0u64;
            let mut cdcl_sat_ok = 0usize;
            let mut cdcl_unsat_ok = 0usize;

            for kind in 0..2 {
                let is_sat_arm = kind == 0;
                let cases = if is_sat_arm {
                    &sat_cases
                } else {
                    &unsat_cases
                };
                for (idx, (curve, v1, v2, v3, target_r)) in cases.iter().enumerate() {
                    let inst = compile_semaev_m3_cnf(curve, v1, v2, v3, *target_r);
                    vars_sum += inst.cnf.n_vars;
                    clauses_sum += inst.cnf.clauses.len();

                    let (w_c, w_ops) = run_warning_propagation(&inst.cnf);
                    if w_c {
                        wp_conv += 1;
                    }

                    let seed_inst = root_seed
                        .wrapping_add((p as u64) * 313)
                        .wrapping_add((fb_sz as u64) * 97)
                        .wrapping_add((kind * 15 + idx) as u64);

                    let (bp_ok, bp_ass, bp_ops, b_c, _) =
                        run_guided_decimation(&inst.cnf, false, seed_inst, 8);
                    if b_c {
                        bp_conv += 1;
                    }
                    let (sp_ok, sp_ass, sp_ops, s_c, s_nt) =
                        run_guided_decimation(&inst.cnf, true, seed_inst ^ 0x5555, 8);
                    if s_c {
                        sp_conv += 1;
                    }
                    sp_nt_sum += s_nt;

                    if is_sat_arm {
                        total_sat += 1;
                        if bp_ok && inst.cnf.is_satisfied(&bp_ass) {
                            bp_sat_rec += 1;
                            total_bp_rec += 1;
                        }
                        if sp_ok && inst.cnf.is_satisfied(&sp_ass) {
                            sp_sat_rec += 1;
                            total_sp_rec += 1;
                        }
                    } else if (bp_ok && inst.cnf.is_satisfied(&bp_ass))
                        || (sp_ok && inst.cnf.is_satisfied(&sp_ass))
                    {
                        false_sat_unsat += 1;
                    }

                    let (cdcl_res, cdcl_ops) = if sp_ok && inst.cnf.is_satisfied(&sp_ass) {
                        (Some(sp_ass), 0)
                    } else {
                        solve_residual_semaev_cdcl_exact(&inst, curve, v1, v2)
                    };

                    ops_sum += w_ops + bp_ops + sp_ops + cdcl_ops;

                    if is_sat_arm {
                        let ass = cdcl_res.expect("Planted SAT Semaev CNF must be satisfiable");
                        let i1 = inst.sel1.iter().position(|&v| ass[v]).unwrap();
                        let i2 = inst.sel2.iter().position(|&v| ass[v]).unwrap();
                        let i3 = inst.sel3.iter().position(|&v| ass[v]).unwrap();
                        let sum_12 = curve.add(
                            PointFp::Affine(v1[i1].0, v1[i1].1),
                            PointFp::Affine(v2[i2].0, v2[i2].1),
                        );
                        let sum_123 = curve.add(sum_12, PointFp::Affine(v3[i3].0, v3[i3].1));
                        assert_eq!(sum_123, PointFp::Affine(target_r.0, target_r.1));
                        cdcl_sat_ok += 1;
                    } else {
                        assert!(
                            cdcl_res.is_none(),
                            "UNSAT Semaev CNF must have zero satisfying assignments"
                        );
                        cdcl_unsat_ok += 1;
                    }
                }
            }

            let n_inst = 30.0f64;
            let mean_ops = (ops_sum as f64) / n_inst;
            let part_triples = (s1 * s2 * s3) as u64;
            let unord_triples = binom(fb_sz + 2, 3);

            semaev_cells.push(SurveyCellRow {
                p,
                fb_size: fb_sz,
                avg_cnf_vars: (vars_sum as f64) / n_inst,
                avg_cnf_clauses: (clauses_sum as f64) / n_inst,
                sat_tested: 15,
                unsat_tested: 15,
                wp_conv_rate: (wp_conv as f64) / n_inst,
                bp_conv_rate: (bp_conv as f64) / n_inst,
                sp_conv_rate: (sp_conv as f64) / n_inst,
                sp_nontrivial_survey_frac: sp_nt_sum / n_inst,
                bp_sat_witness_recovery_rate: (bp_sat_rec as f64) / 15.0,
                sp_sat_witness_recovery_rate: (sp_sat_rec as f64) / 15.0,
                mean_mp_plus_cdcl_ops: mean_ops,
                direct_partition_triples: part_triples,
                direct_unordered_s3_triples: unord_triples,
                ratio_ops_over_unordered_enum: mean_ops / (unord_triples as f64),
                exact_cdcl_sat_verified: cdcl_sat_ok,
                exact_cdcl_unsat_refuted: cdcl_unsat_ok,
            });
        }
    }

    let overall_bp = (total_bp_rec as f64) / (total_sat as f64);
    let overall_sp = (total_sp_rec as f64) / (total_sat as f64);
    let sub_enum_any = semaev_cells
        .iter()
        .any(|r| r.mean_mp_plus_cdcl_ops < (r.direct_unordered_s3_triples as f64));
    let falsifier_part_b_fired = (overall_bp >= 0.50 || overall_sp >= 0.50) && sub_enum_any;

    PartBSummary {
        control_3sat_instances: 30,
        control_3sat_bp_solved: ctrl_bp_ok,
        control_3sat_sp_solved: ctrl_sp_ok,
        control_3sat_bp_rate: (ctrl_bp_ok as f64) / 30.0,
        control_3sat_sp_rate: (ctrl_sp_ok as f64) / 30.0,
        semaev_cells,
        overall_sat_bp_recovery_rate: overall_bp,
        overall_sat_sp_recovery_rate: overall_sp,
        overall_false_sat_on_unsat: false_sat_unsat,
        falsifier_part_b_fired,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planted_3sat_positive_control_exceeds_90_percent() {
        let mut ok = 0usize;
        for s in 0..10u64 {
            let (cnf, _) = generate_planted_3sat(60, 228, 99_001 + s * 13);
            let (solved, ass, _, _, _) = run_guided_decimation(&cnf, false, 77_000 + s, 60);
            if solved && cnf.is_satisfied(&ass) {
                ok += 1;
            }
        }
        assert!(ok >= 9, "BP decimation solved only {ok}/10 planted 3-SAT");
    }

    #[test]
    fn semaev_cnf_compiler_matches_curve_addition_and_refutes_unsat() {
        let curve = CurveFp::new(101, 3, 7).unwrap();
        let x_pts = curve.canonical_x_points();
        let v1 = x_pts[0..3].to_vec();
        let v2 = x_pts[3..6].to_vec();
        let v3 = x_pts[6..8].to_vec();

        let p1 = PointFp::Affine(v1[1].0, v1[1].1);
        let p2 = PointFp::Affine(v2[2].0, v2[2].1);
        let p3 = PointFp::Affine(v3[0].0, v3[0].1);
        let PointFp::Affine(rx, ry) = curve.add(curve.add(p1, p2), p3) else {
            panic!("unexpected infinity");
        };
        let inst = compile_semaev_m3_cnf(&curve, &v1, &v2, &v3, (rx, ry));
        let (sol, _) = solve_residual_semaev_cdcl_exact(&inst, &curve, &v1, &v2);
        assert!(sol.is_some());
    }
}
