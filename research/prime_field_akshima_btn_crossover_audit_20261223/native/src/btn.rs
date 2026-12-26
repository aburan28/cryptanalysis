use crate::ec::{mod_add, mod_mul, mod_sub, Curve};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Wire {
    Const(bool),
    Var(usize),
}

#[derive(Clone, Debug)]
pub struct TensorGate {
    pub vars: Vec<usize>,
    pub table: Vec<u8>,
}

#[derive(Clone, Debug)]
pub struct BtnNetwork {
    pub num_vars: usize,
    pub gates: Vec<TensorGate>,
    pub parsimonious_edges: usize,
    pub parsimonious_vertices: usize,
    pub max_local_degree: usize,
}

#[derive(Clone, Debug)]
pub struct EliminationStats {
    pub tw_mindeg: usize,
    pub tw_minfill: usize,
    pub log2_flops_minfill: f64,
    pub order_minfill: Vec<usize>,
}

#[derive(Clone, Debug)]
pub struct ExactContractStats {
    pub count: u128,
    pub peak_rank: usize,
    pub exact_flops: u64,
}

pub struct BtnBuilder {
    num_vars: usize,
    free_inputs: Vec<usize>,
    gates: Vec<TensorGate>,
    unsatisfiable: bool,
}

impl BtnBuilder {
    pub fn new() -> Self {
        Self {
            num_vars: 0,
            free_inputs: Vec::new(),
            gates: Vec::new(),
            unsatisfiable: false,
        }
    }

    pub fn fresh_var(&mut self, is_free: bool) -> Wire {
        let id = self.num_vars;
        self.num_vars += 1;
        if is_free {
            self.free_inputs.push(id);
        }
        Wire::Var(id)
    }

    pub fn input_word(&mut self, bits: usize) -> Vec<Wire> {
        (0..bits).map(|_| self.fresh_var(true)).collect()
    }

    pub fn const_word(val: u64, bits: usize) -> Vec<Wire> {
        (0..bits)
            .map(|i| Wire::Const(((val >> i) & 1) == 1))
            .collect()
    }

    /// Add a Boolean constraint on up to 5 wires; constants are folded out.
    pub fn add_constraint(&mut self, wires: &[Wire], pred: impl Fn(&[bool]) -> bool) {
        let mut uniq_vars: Vec<usize> = Vec::new();
        for &w in wires {
            if let Wire::Var(v) = w {
                if !uniq_vars.contains(&v) {
                    uniq_vars.push(v);
                }
            }
        }
        assert!(uniq_vars.len() <= 5, "gate arity {} > 5", uniq_vars.len());
        if uniq_vars.is_empty() {
            let vals: Vec<bool> = wires
                .iter()
                .map(|w| match *w {
                    Wire::Const(b) => b,
                    Wire::Var(_) => unreachable!(),
                })
                .collect();
            if !pred(&vals) {
                self.unsatisfiable = true;
            }
            return;
        }
        let k = uniq_vars.len();
        let mut table = vec![0u8; 1 << k];
        let mut vals = vec![false; wires.len()];
        let mut any_one = false;
        for (mask, slot) in table.iter_mut().enumerate().take(1usize << k) {
            for (wi, &w) in wires.iter().enumerate() {
                vals[wi] = match w {
                    Wire::Const(b) => b,
                    Wire::Var(v) => {
                        let pos = uniq_vars.iter().position(|&u| u == v).unwrap();
                        ((mask >> pos) & 1) == 1
                    }
                };
            }
            if pred(&vals) {
                *slot = 1;
                any_one = true;
            }
        }
        if !any_one {
            self.unsatisfiable = true;
        }
        self.gates.push(TensorGate {
            vars: uniq_vars,
            table,
        });
    }

    pub fn assert_wire_eq(&mut self, a: Wire, b: Wire) {
        self.add_constraint(&[a, b], |v| v[0] == v[1]);
    }

    pub fn assert_word_eq(&mut self, a: &[Wire], b: &[Wire]) {
        assert_eq!(a.len(), b.len());
        for (&wa, &wb) in a.iter().zip(b.iter()) {
            self.assert_wire_eq(wa, wb);
        }
    }

    /// Compare `word < bound` (constant bound), asserting the result is true.
    pub fn assert_lt_const(&mut self, word: &[Wire], bound: u64) {
        let bits = word.len();
        // Track lt_i = (word[0..i] < bound[0..i]) from LSB to MSB.
        let mut lt = Wire::Const(false);
        for (i, &wi) in word.iter().enumerate().take(bits) {
            let bi = ((bound >> i) & 1) == 1;
            let next_lt = match (wi, lt) {
                (Wire::Const(x), Wire::Const(prev)) => Wire::Const((!x && bi) || ((x == bi) && prev)),
                _ => {
                    let out = self.fresh_var(false);
                    self.add_constraint(&[wi, lt, out], move |v| {
                        let expected = (!v[0] && bi) || ((v[0] == bi) && v[1]);
                        v[2] == expected
                    });
                    out
                }
            };
            lt = next_lt;
        }
        self.assert_wire_eq(lt, Wire::Const(true));
    }

    /// Modular double: (2 * acc) mod p, using only 2b new wires.
    pub fn mod_double(&mut self, acc: &[Wire], p: u64) -> Vec<Wire> {
        let b = acc.len();
        // d = 2 * acc (b+1 bits, LSB is 0)
        let mut d = Vec::with_capacity(b + 1);
        d.push(Wire::Const(false));
        d.extend_from_slice(acc);

        // Borrow chain for d - p (b+1 bits)
        let mut br = Vec::with_capacity(b + 2);
        br.push(Wire::Const(false));
        for (j, &dj) in d.iter().enumerate().take(b + 1) {
            let pj = ((p >> j) & 1) == 1;
            let b_prev = br[j];
            let b_next = match (dj, b_prev) {
                (Wire::Const(x), Wire::Const(bp)) => {
                    let sub = i32::from(x) - i32::from(pj) - i32::from(bp);
                    Wire::Const(sub < 0)
                }
                _ => {
                    let out = self.fresh_var(false);
                    self.add_constraint(&[dj, b_prev, out], move |v| {
                        let sub = i32::from(v[0]) - i32::from(pj) - i32::from(v[1]);
                        v[2] == (sub < 0)
                    });
                    out
                }
            };
            br.push(b_next);
        }
        let borrow_out = br[b + 1]; // true iff 2*acc < p

        let mut out = Vec::with_capacity(b);
        for j in 0..b {
            let pj = ((p >> j) & 1) == 1;
            let dj = d[j];
            let bj = br[j];
            let w = match (dj, bj, borrow_out) {
                (Wire::Const(x), Wire::Const(bp), Wire::Const(bo)) => {
                    Wire::Const(if bo { x } else { x ^ pj ^ bp })
                }
                _ => {
                    let o = self.fresh_var(false);
                    self.add_constraint(&[dj, bj, borrow_out, o], move |v| {
                        let expected = if v[2] { v[0] } else { v[0] ^ pj ^ v[1] };
                        v[3] == expected
                    });
                    o
                }
            };
            out.push(w);
        }
        out
    }

    /// Conditional modular add: (acc + en * addend) mod p (or unconditional if en = Const(true)).
    pub fn mod_add_cond(&mut self, acc: &[Wire], addend: &[Wire], en: Wire, p: u64) -> Vec<Wire> {
        let b = acc.len();
        assert_eq!(addend.len(), b);
        if en == Wire::Const(false) {
            return acc.to_vec();
        }
        let mut s = Vec::with_capacity(b + 1);
        let mut carry = Wire::Const(false);
        for j in 0..b {
            let aj = acc[j];
            let bj = addend[j];
            match (aj, bj, en, carry) {
                (Wire::Const(x), Wire::Const(y), Wire::Const(e), Wire::Const(c)) => {
                    let yb = y && e;
                    let sum = u8::from(x) + u8::from(yb) + u8::from(c);
                    s.push(Wire::Const((sum & 1) == 1));
                    carry = Wire::Const((sum >> 1) == 1);
                }
                _ => {
                    let sj = self.fresh_var(false);
                    self.add_constraint(&[aj, bj, en, carry, sj], |v| {
                        let yb = v[1] && v[2];
                        let sum = u8::from(v[0]) + u8::from(yb) + u8::from(v[3]);
                        v[4] == ((sum & 1) == 1)
                    });
                    let c_next = self.fresh_var(false);
                    self.add_constraint(&[aj, bj, en, carry, c_next], |v| {
                        let yb = v[1] && v[2];
                        let sum = u8::from(v[0]) + u8::from(yb) + u8::from(v[3]);
                        v[4] == ((sum >> 1) == 1)
                    });
                    s.push(sj);
                    carry = c_next;
                }
            }
        }
        s.push(carry);

        // Borrow chain for s - p (b+1 bits)
        let mut br = Vec::with_capacity(b + 2);
        br.push(Wire::Const(false));
        for (j, &sj) in s.iter().enumerate().take(b + 1) {
            let pj = ((p >> j) & 1) == 1;
            let b_prev = br[j];
            let b_next = match (sj, b_prev) {
                (Wire::Const(x), Wire::Const(bp)) => {
                    let sub = i32::from(x) - i32::from(pj) - i32::from(bp);
                    Wire::Const(sub < 0)
                }
                _ => {
                    let out = self.fresh_var(false);
                    self.add_constraint(&[sj, b_prev, out], move |v| {
                        let sub = i32::from(v[0]) - i32::from(pj) - i32::from(v[1]);
                        v[2] == (sub < 0)
                    });
                    out
                }
            };
            br.push(b_next);
        }
        let borrow_out = br[b + 1];

        let mut out = Vec::with_capacity(b);
        for j in 0..b {
            let pj = ((p >> j) & 1) == 1;
            let sj = s[j];
            let bj = br[j];
            let w = match (sj, bj, borrow_out) {
                (Wire::Const(x), Wire::Const(bp), Wire::Const(bo)) => {
                    Wire::Const(if bo { x } else { x ^ pj ^ bp })
                }
                _ => {
                    let o = self.fresh_var(false);
                    self.add_constraint(&[sj, bj, borrow_out, o], move |v| {
                        let expected = if v[2] { v[0] } else { v[0] ^ pj ^ v[1] };
                        v[3] == expected
                    });
                    o
                }
            };
            out.push(w);
        }
        out
    }

    pub fn mod_add(&mut self, a: &[Wire], b: &[Wire], p: u64) -> Vec<Wire> {
        self.mod_add_cond(a, b, Wire::Const(true), p)
    }

    pub fn mod_add_const(&mut self, a: &[Wire], c: u64, p: u64) -> Vec<Wire> {
        let cw = Self::const_word(c % p, a.len());
        self.mod_add(a, &cw, p)
    }

    pub fn mod_neg(&mut self, a: &[Wire], p: u64) -> Vec<Wire> {
        // (p - a) mod p: if a == 0 -> 0 else p - a
        let b = a.len();
        let mut nonzero = Wire::Const(false);
        for &aj in a {
            let next = match (aj, nonzero) {
                (Wire::Const(x), Wire::Const(nz)) => Wire::Const(x || nz),
                _ => {
                    let o = self.fresh_var(false);
                    self.add_constraint(&[aj, nonzero, o], |v| v[2] == (v[0] || v[1]));
                    o
                }
            };
            nonzero = next;
        }
        let mut br = Vec::with_capacity(b + 1);
        br.push(Wire::Const(false));
        let mut diff = Vec::with_capacity(b);
        for (j, &aj) in a.iter().enumerate().take(b) {
            let pj = ((p >> j) & 1) == 1;
            let bp = br[j];
            let (dj, bn) = match (aj, bp) {
                (Wire::Const(x), Wire::Const(bval)) => {
                    let sub = i32::from(pj) - i32::from(x) - i32::from(bval);
                    (Wire::Const((sub & 1) != 0), Wire::Const(sub < 0))
                }
                _ => {
                    let d = self.fresh_var(false);
                    self.add_constraint(&[aj, bp, d], move |v| {
                        let sub = i32::from(pj) - i32::from(v[0]) - i32::from(v[1]);
                        v[2] == ((sub & 1) != 0)
                    });
                    let bn_w = self.fresh_var(false);
                    self.add_constraint(&[aj, bp, bn_w], move |v| {
                        let sub = i32::from(pj) - i32::from(v[0]) - i32::from(v[1]);
                        v[2] == (sub < 0)
                    });
                    (d, bn_w)
                }
            };
            diff.push(dj);
            br.push(bn);
        }
        let mut out = Vec::with_capacity(b);
        for &dj in diff.iter().take(b) {
            let w = match (dj, nonzero) {
                (Wire::Const(d), Wire::Const(nz)) => Wire::Const(d && nz),
                _ => {
                    let o = self.fresh_var(false);
                    self.add_constraint(&[dj, nonzero, o], |v| v[2] == (v[0] && v[1]));
                    o
                }
            };
            out.push(w);
        }
        out
    }

    pub fn mod_sub(&mut self, a: &[Wire], b: &[Wire], p: u64) -> Vec<Wire> {
        let nb = self.mod_neg(b, p);
        self.mod_add(a, &nb, p)
    }

    pub fn mod_mul_const(&mut self, a: &[Wire], c: u64, p: u64) -> Vec<Wire> {
        let bits = a.len();
        let c = c % p;
        if c == 0 {
            return Self::const_word(0, bits);
        }
        if c == 1 {
            return a.to_vec();
        }
        let top = 63 - c.leading_zeros();
        let mut acc = a.to_vec();
        for i in (0..top).rev() {
            acc = self.mod_double(&acc, p);
            if ((c >> i) & 1) == 1 {
                acc = self.mod_add(&acc, a, p);
            }
        }
        acc
    }

    /// Simultaneous Shamir-trick double-and-add for `(c1 * a + c2 * b) mod p`.
    pub fn mod_lincomb_const(&mut self, a: &[Wire], c1: u64, b_w: &[Wire], c2: u64, p: u64) -> Vec<Wire> {
        let bits = a.len();
        let c1 = c1 % p;
        let c2 = c2 % p;
        if c1 == 0 {
            return self.mod_mul_const(b_w, c2, p);
        }
        if c2 == 0 {
            return self.mod_mul_const(a, c1, p);
        }
        let ab = self.mod_add(a, b_w, p);
        let top = 63 - (c1 | c2).leading_zeros();
        let mut acc = Self::const_word(0, bits);
        for i in (0..=top).rev() {
            if i < top {
                acc = self.mod_double(&acc, p);
            }
            let b1 = ((c1 >> i) & 1) == 1;
            let b2 = ((c2 >> i) & 1) == 1;
            acc = match (b1, b2) {
                (false, false) => acc,
                (true, false) => self.mod_add(&acc, a, p),
                (false, true) => self.mod_add(&acc, b_w, p),
                (true, true) => self.mod_add(&acc, &ab, p),
            };
        }
        acc
    }

    /// Parsimonious modular multiplication (a * b) mod p via MSB-first double-and-add.
    pub fn mod_mul(&mut self, a: &[Wire], b_word: &[Wire], p: u64) -> Vec<Wire> {
        let bits = a.len();
        assert_eq!(b_word.len(), bits);
        let mut acc = Self::const_word(0, bits);
        for i in (0..bits).rev() {
            if i < bits - 1 {
                acc = self.mod_double(&acc, p);
            }
            acc = self.mod_add_cond(&acc, a, b_word[i], p);
        }
        acc
    }

    pub fn finish(self) -> BtnNetwork {
        let mut var_uses = vec![0usize; self.num_vars];
        let mut max_gate_deg = 0usize;
        for g in &self.gates {
            max_gate_deg = max_gate_deg.max(g.vars.len());
            for &v in &g.vars {
                var_uses[v] += 1;
            }
        }
        // Expand multi-fanout variables (u > 2) into binary degree-3 equality-copy trees.
        // Each variable with u == 2 becomes 1 edge; u > 2 adds (u - 2) degree-3 vertices
        // and (2*u - 3) edges; u == 1 is 1 dangling/interface edge.
        let mut parsimonious_edges = 0usize;
        let mut copy_vertices = 0usize;
        for &u in &var_uses {
            match u {
                0 => {}
                1 | 2 => parsimonious_edges += 1,
                _ => {
                    copy_vertices += u - 2;
                    parsimonious_edges += 2 * u - 3;
                }
            }
        }
        let max_local_degree = if copy_vertices > 0 {
            max_gate_deg.max(3)
        } else {
            max_gate_deg
        };
        let gates = if self.unsatisfiable {
            vec![TensorGate {
                vars: vec![],
                table: vec![0],
            }]
        } else {
            self.gates
        };
        BtnNetwork {
            num_vars: self.num_vars,
            parsimonious_vertices: gates.len() + copy_vertices,
            gates,
            parsimonious_edges,
            max_local_degree,
        }
    }
}

/// Planted low-treewidth (tw = 2) bit-chain Boolean Tensor Network positive control.
pub fn build_planted_chain_btn(bits: usize, witness: u64) -> BtnNetwork {
    let mut b = BtnBuilder::new();
    let x = b.input_word(bits);
    let mut c_prev = Wire::Const(false);
    let mut expected_parity = false;
    for (i, &xi) in x.iter().enumerate().take(bits) {
        let wi = ((witness >> i) & 1) == 1;
        expected_parity ^= wi;
        let c_next = b.fresh_var(false);
        b.add_constraint(&[c_prev, xi, c_next], move |v| {
            v[1] == wi && v[2] == (v[0] ^ v[1])
        });
        c_prev = c_next;
    }
    b.assert_wire_eq(c_prev, Wire::Const(expected_parity));
    b.finish()
}

/// Parsimonious BTN encoding the exact Semaev S_3(x_1, x_2, x_R) == 0 elliptic-addition
/// predicate over E(F_p): y^2 = x^3 + a x + b, combined with affine-hash membership
/// ((hash_alpha * x_i + hash_beta) mod p) < hash_tau.
///
/// Exact identity:
///   S_3(x_1, x_2, x_R) = (P - x_R * S - a)^2 - 4*(x_R^2 * P + (a*x_R + b)*S + b*x_R) == 0 (mod p)
/// where S = (x_1 + x_2) mod p and P = (x_1 * x_2) mod p.
pub fn build_ec_add_btn(
    curve: &Curve,
    x_r: u64,
    hash_alpha: u64,
    hash_beta: u64,
    hash_tau: u64,
) -> BtnNetwork {
    let p = curve.p;
    let bits = curve.bits as usize;
    let mut b = BtnBuilder::new();
    let x1 = b.input_word(bits);
    let x2 = b.input_word(bits);
    b.assert_lt_const(&x1, p);
    b.assert_lt_const(&x2, p);

    // Affine-hash membership predicate on x1 and x2
    if hash_tau < p {
        let m1 = b.mod_mul_const(&x1, hash_alpha, p);
        let h1 = b.mod_add_const(&m1, hash_beta, p);
        let m2 = b.mod_mul_const(&x2, hash_alpha, p);
        let h2 = b.mod_add_const(&m2, hash_beta, p);
        b.assert_lt_const(&h1, hash_tau);
        b.assert_lt_const(&h2, hash_tau);
    }

    // S = x1 + x2 (mod p), P = x1 * x2 (mod p)
    let s_sum = b.mod_add(&x1, &x2, p);
    let prod = b.mod_mul(&x1, &x2, p);

    // W = (P - x_R * S - a) mod p
    let xr_s = b.mod_mul_const(&s_sum, x_r, p);
    let p_minus_xrs = b.mod_sub(&prod, &xr_s, p);
    let w = b.mod_add_const(&p_minus_xrs, mod_sub(0, curve.a, p), p);

    // LHS = W^2 mod p
    let lhs = b.mod_mul(&w, &w, p);

    // RHS = 4 * (x_R^2 * P + (a*x_R + b)*S + b*x_R) mod p
    let c_p = mod_mul(4, mod_mul(x_r, x_r, p), p);
    let c_s = mod_mul(4, mod_add(mod_mul(curve.a, x_r, p), curve.b, p), p);
    let c_0 = mod_mul(4, mod_mul(curve.b, x_r, p), p);

    let rhs0 = b.mod_lincomb_const(&prod, c_p, &s_sum, c_s, p);
    let rhs = b.mod_add_const(&rhs0, c_0, p);

    b.assert_word_eq(&lhs, &rhs);
    b.finish()
}

/// Build the same `S_3 + affine-hash` BTN restricted to the `(x1_fixed, w_fixed)` slice
/// (leaving `x2` completely free): exact algebraic specialization of `W` and `RHS` in `x2`
/// so all three subcircuits (`hash(x2)`, `W(x2) == w_fixed`, `RHS(x2) == w_fixed^2`) decouple
/// across `x2` and contract live well within `MAX_LIVE_TENSOR_RANK` on 5-bit calibration primes.
pub fn build_ec_add_btn_sliced(
    curve: &Curve,
    x_r: u64,
    hash_alpha: u64,
    hash_beta: u64,
    hash_tau: u64,
    x1_fixed: u64,
    w_fixed: u64,
) -> BtnNetwork {
    let p = curve.p;
    let bits = curve.bits as usize;
    let mut b = BtnBuilder::new();
    let x2 = b.input_word(bits);
    b.assert_lt_const(&x2, p);

    if hash_tau < p {
        if mod_add(mod_mul(hash_alpha, x1_fixed, p), hash_beta, p) >= hash_tau {
            b.unsatisfiable = true;
            return b.finish();
        }
        let m2 = b.mod_mul_const(&x2, hash_alpha, p);
        let h2 = b.mod_add_const(&m2, hash_beta, p);
        b.assert_lt_const(&h2, hash_tau);
    }

    // W = (x1_fixed - x_r)*x2 - (x_r*x1_fixed + a) (mod p)
    let coeff_w = mod_sub(x1_fixed, x_r, p);
    let const_w = mod_sub(0, mod_add(mod_mul(x_r, x1_fixed, p), curve.a, p), p);
    let w_term = b.mod_mul_const(&x2, coeff_w, p);
    let w = b.mod_add_const(&w_term, const_w, p);
    let w_const = BtnBuilder::const_word(w_fixed, bits);
    b.assert_word_eq(&w, &w_const);

    // RHS = (c_p*x1_fixed + c_s)*x2 + (c_s*x1_fixed + c_0) == w_fixed^2 (mod p)
    let c_p = mod_mul(4, mod_mul(x_r, x_r, p), p);
    let c_s = mod_mul(4, mod_add(mod_mul(curve.a, x_r, p), curve.b, p), p);
    let c_0 = mod_mul(4, mod_mul(curve.b, x_r, p), p);
    let coeff_rhs = mod_add(mod_mul(c_p, x1_fixed, p), c_s, p);
    let const_rhs = mod_add(mod_mul(c_s, x1_fixed, p), c_0, p);
    let rhs_term = b.mod_mul_const(&x2, coeff_rhs, p);
    let rhs = b.mod_add_const(&rhs_term, const_rhs, p);
    let lhs = BtnBuilder::const_word(mod_mul(w_fixed, w_fixed, p), bits);

    b.assert_word_eq(&lhs, &rhs);
    b.finish()
}

/// Independent brute-force count for the exact S_3 + affine-hash predicate (for calibration).
pub fn brute_force_ec_add_count(
    curve: &Curve,
    x_r: u64,
    hash_alpha: u64,
    hash_beta: u64,
    hash_tau: u64,
) -> u128 {
    let p = curve.p;
    let c_p = mod_mul(4, mod_mul(x_r, x_r, p), p);
    let c_s = mod_mul(4, mod_add(mod_mul(curve.a, x_r, p), curve.b, p), p);
    let c_0 = mod_mul(4, mod_mul(curve.b, x_r, p), p);
    let mut count = 0u128;
    for x1 in 0..p {
        if hash_tau < p && mod_add(mod_mul(hash_alpha, x1, p), hash_beta, p) >= hash_tau {
            continue;
        }
        for x2 in 0..p {
            if hash_tau < p && mod_add(mod_mul(hash_alpha, x2, p), hash_beta, p) >= hash_tau {
                continue;
            }
            let s = mod_add(x1, x2, p);
            let prod = mod_mul(x1, x2, p);
            let w = mod_sub(mod_sub(prod, mod_mul(x_r, s, p), p), curve.a, p);
            let lhs = mod_mul(w, w, p);
            let rhs = mod_add(
                mod_add(mod_mul(c_p, prod, p), mod_mul(c_s, s, p), p),
                c_0,
                p,
            );
            if lhs == rhs {
                count += 1;
            }
        }
    }
    count
}

fn log2_sum_exp(acc_log2: f64, term_log2: f64) -> f64 {
    if acc_log2.is_infinite() && acc_log2.is_sign_negative() {
        return term_log2;
    }
    let m = acc_log2.max(term_log2);
    let d = (acc_log2 - term_log2).abs();
    if d > 60.0 {
        m
    } else {
        m + (1.0 + 2.0f64.powf(-d)).log2()
    }
}

fn build_primal_adj(net: &BtnNetwork) -> Vec<Vec<usize>> {
    let mut adj = vec![Vec::<usize>::new(); net.num_vars];
    for g in &net.gates {
        for i in 0..g.vars.len() {
            for j in (i + 1)..g.vars.len() {
                let u = g.vars[i];
                let v = g.vars[j];
                adj[u].push(v);
                adj[v].push(u);
            }
        }
    }
    for list in &mut adj {
        list.sort_unstable();
        list.dedup();
    }
    adj
}

#[inline]
fn bit_get(row: &[u64], idx: usize) -> bool {
    ((row[idx >> 6] >> (idx & 63)) & 1) == 1
}

#[inline]
fn bit_set(row: &mut [u64], idx: usize) {
    row[idx >> 6] |= 1u64 << (idx & 63);
}

#[inline]
fn bit_clear(row: &mut [u64], idx: usize) {
    row[idx >> 6] &= !(1u64 << (idx & 63));
}

fn compute_fill_bits(adj: &[Vec<usize>], bit_adj: &[Vec<u64>], v: usize) -> usize {
    let nbrs = &adj[v];
    let mut fill = 0usize;
    for i in 0..nbrs.len() {
        let u = nbrs[i];
        let u_bits = &bit_adj[u];
        for &w in &nbrs[(i + 1)..] {
            if !bit_get(u_bits, w) {
                fill += 1;
            }
        }
    }
    fill
}

fn run_greedy_elim(
    adj_init: &[Vec<usize>],
    use_min_fill: bool,
    defer_first_k: usize,
) -> (usize, f64, Vec<usize>) {
    let n = adj_init.len();
    let words = n.div_ceil(64).max(1);
    let mut adj: Vec<Vec<usize>> = adj_init.to_vec();
    let mut bit_adj: Vec<Vec<u64>> = vec![vec![0u64; words]; n];
    for (u, nbrs) in adj.iter().enumerate() {
        for &w in nbrs {
            bit_set(&mut bit_adj[u], w);
        }
    }
    let mut alive = vec![true; n];
    let mut remaining = n;
    let mut max_deg = 0usize;
    let mut log2_flops = f64::NEG_INFINITY;
    let mut order = Vec::with_capacity(n);

    // Exact incremental fill-count cache (only recomputes vertices within distance <= 2 of eliminated v)
    let mut cached_fill = vec![0usize; n];
    let mut dirty = vec![false; n];
    if use_min_fill {
        for (v, slot) in cached_fill.iter_mut().enumerate().take(n) {
            *slot = compute_fill_bits(&adj, &bit_adj, v);
        }
    }

    while remaining > 0 {
        let mut best_v = 0usize;
        let mut best_primary = usize::MAX;
        let mut best_secondary = usize::MAX;
        let only_deferred_left =
            remaining <= defer_first_k && (defer_first_k..n).all(|v| !alive[v]);

        for v in 0..n {
            if !alive[v] {
                continue;
            }
            if !only_deferred_left && v < defer_first_k {
                continue;
            }
            let deg = adj[v].len();
            if deg == 0 {
                best_v = v;
                break;
            }
            if !use_min_fill {
                if deg < best_primary {
                    best_primary = deg;
                    best_v = v;
                    if deg <= 1 {
                        break;
                    }
                }
            } else {
                if dirty[v] {
                    cached_fill[v] = compute_fill_bits(&adj, &bit_adj, v);
                    dirty[v] = false;
                }
                let fill = cached_fill[v];
                if fill < best_primary || (fill == best_primary && deg < best_secondary) {
                    best_primary = fill;
                    best_secondary = deg;
                    best_v = v;
                    if fill == 0 && deg <= 2 {
                        break;
                    }
                }
            }
        }

        alive[best_v] = false;
        remaining -= 1;
        order.push(best_v);
        let nbrs = std::mem::take(&mut adj[best_v]);
        let deg = nbrs.len();
        max_deg = max_deg.max(deg);
        log2_flops = log2_sum_exp(log2_flops, (deg + 1) as f64);

        for &u in &nbrs {
            bit_clear(&mut bit_adj[u], best_v);
            if let Some(pos) = adj[u].iter().position(|&x| x == best_v) {
                adj[u].swap_remove(pos);
            }
        }
        // Make clique among nbrs and mark affected vertices dirty
        for i in 0..nbrs.len() {
            let u = nbrs[i];
            if use_min_fill {
                dirty[u] = true;
            }
            for &w in &nbrs[(i + 1)..] {
                if !bit_get(&bit_adj[u], w) {
                    bit_set(&mut bit_adj[u], w);
                    bit_set(&mut bit_adj[w], u);
                    adj[u].push(w);
                    adj[w].push(u);
                    if use_min_fill {
                        for &z in &adj[u] {
                            if alive[z] {
                                dirty[z] = true;
                            }
                        }
                        for &z in &adj[w] {
                            if alive[z] {
                                dirty[z] = true;
                            }
                        }
                    }
                }
            }
        }
    }

    (max_deg, log2_flops, order)
}

pub fn analyze_elimination(net: &BtnNetwork, max_vertices_cap: usize) -> EliminationStats {
    assert!(
        net.num_vars <= max_vertices_cap,
        "BTN num_vars {} exceeds cap {}",
        net.num_vars,
        max_vertices_cap
    );
    let adj = build_primal_adj(net);
    let (tw_mindeg, _, _) = run_greedy_elim(&adj, false, 0);
    let (tw_minfill, log2_flops_minfill, order_minfill) = run_greedy_elim(&adj, true, 0);
    EliminationStats {
        tw_mindeg,
        tw_minfill,
        log2_flops_minfill,
        order_minfill,
    }
}

struct Factor {
    scope: Vec<usize>,
    data: Vec<u128>,
}

/// Live exact tensor contraction following the min-fill elimination order.
/// Returns `None` cleanly if any intermediate tensor rank exceeds `max_rank`.
pub fn contract_exact(
    net: &BtnNetwork,
    order: &[usize],
    max_rank: usize,
) -> Option<ExactContractStats> {
    let mut factors: Vec<Factor> = net
        .gates
        .iter()
        .map(|g| Factor {
            scope: g.vars.clone(),
            data: g.table.iter().map(|&x| u128::from(x)).collect(),
        })
        .collect();

    let mut peak_rank = 0usize;
    let mut exact_flops = 0u64;

    for &elim_v in order {
        let mut involving = Vec::new();
        let mut remaining = Vec::with_capacity(factors.len());
        for f in factors {
            if f.scope.contains(&elim_v) {
                involving.push(f);
            } else {
                remaining.push(f);
            }
        }
        if involving.is_empty() {
            factors = remaining;
            continue;
        }
        let mut out_scope: Vec<usize> = Vec::new();
        for f in &involving {
            for &u in &f.scope {
                if u != elim_v && !out_scope.contains(&u) {
                    out_scope.push(u);
                }
            }
        }
        out_scope.sort_unstable();
        let rank = out_scope.len();
        if rank > max_rank {
            return None;
        }
        peak_rank = peak_rank.max(rank);

        // Precompute bit positions of each factor's scope inside out_scope (None for elim_v)
        let mappings: Vec<Vec<Option<usize>>> = involving
            .iter()
            .map(|f| {
                f.scope
                    .iter()
                    .map(|&u| {
                        if u == elim_v {
                            None
                        } else {
                            Some(out_scope.binary_search(&u).unwrap())
                        }
                    })
                    .collect()
            })
            .collect();

        let out_size = 1usize << rank;
        let mut out_data = vec![0u128; out_size];
        for (out_mask, slot) in out_data.iter_mut().enumerate().take(out_size) {
            let mut sum = 0u128;
            for bit in 0..2usize {
                let mut prod = 1u128;
                for (fi, f) in involving.iter().enumerate() {
                    let mut idx = 0usize;
                    for (pos, &m) in mappings[fi].iter().enumerate() {
                        let b = match m {
                            None => bit,
                            Some(op) => (out_mask >> op) & 1,
                        };
                        idx |= b << pos;
                    }
                    prod *= f.data[idx];
                    if prod == 0 {
                        break;
                    }
                }
                sum += prod;
            }
            *slot = sum;
        }
        exact_flops = exact_flops.saturating_add((out_size as u64) * 2);

        remaining.push(Factor {
            scope: out_scope,
            data: out_data,
        });
        factors = remaining;
    }

    let mut total = 1u128;
    for f in factors {
        assert!(f.scope.is_empty());
        total *= f.data[0];
    }
    Some(ExactContractStats {
        count: total,
        peak_rank,
        exact_flops,
    })
}
