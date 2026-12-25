//! Tseitin DIMACS CNF bit-blaster for F_p arithmetic, S_3(x1, x2, xr) = 0,
//! and the four Experiment S4 factor-base membership encodings.

use crate::fp::{bit_width, sub_mod, vanishing_poly_coeffs};

pub type FieldWord = Vec<i32>;

pub struct CnfBuilder {
    num_vars: i32,
    clauses: Vec<Vec<i32>>,
    true_lit: i32,
    false_lit: i32,
}

impl CnfBuilder {
    pub fn new() -> Self {
        let mut b = Self {
            num_vars: 1,
            clauses: Vec::new(),
            true_lit: 1,
            false_lit: -1,
        };
        b.clauses.push(vec![1]);
        b
    }

    pub fn num_vars(&self) -> usize {
        self.num_vars as usize
    }

    pub fn num_clauses(&self) -> usize {
        self.clauses.len()
    }

    pub fn true_lit(&self) -> i32 {
        self.true_lit
    }

    pub fn false_lit(&self) -> i32 {
        self.false_lit
    }

    pub fn new_var(&mut self) -> i32 {
        self.num_vars += 1;
        self.num_vars
    }

    pub fn add_clause(&mut self, lits: &[i32]) {
        let mut out = Vec::with_capacity(lits.len());
        for &l in lits {
            if l == self.true_lit {
                return;
            }
            if l == self.false_lit {
                continue;
            }
            out.push(l);
        }
        self.clauses.push(out);
    }

    pub fn add_and(&mut self, a: i32, b: i32) -> i32 {
        if a == self.false_lit || b == self.false_lit {
            return self.false_lit;
        }
        if a == self.true_lit {
            return b;
        }
        if b == self.true_lit {
            return a;
        }
        if a == b {
            return a;
        }
        if a == -b {
            return self.false_lit;
        }
        let c = self.new_var();
        self.add_clause(&[-a, -b, c]);
        self.add_clause(&[a, -c]);
        self.add_clause(&[b, -c]);
        c
    }

    pub fn add_or(&mut self, a: i32, b: i32) -> i32 {
        if a == self.true_lit || b == self.true_lit {
            return self.true_lit;
        }
        if a == self.false_lit {
            return b;
        }
        if b == self.false_lit {
            return a;
        }
        if a == b {
            return a;
        }
        if a == -b {
            return self.true_lit;
        }
        let c = self.new_var();
        self.add_clause(&[a, b, -c]);
        self.add_clause(&[-a, c]);
        self.add_clause(&[-b, c]);
        c
    }

    pub fn add_xor(&mut self, a: i32, b: i32) -> i32 {
        if a == self.false_lit {
            return b;
        }
        if b == self.false_lit {
            return a;
        }
        if a == self.true_lit {
            return -b;
        }
        if b == self.true_lit {
            return -a;
        }
        if a == b {
            return self.false_lit;
        }
        if a == -b {
            return self.true_lit;
        }
        let c = self.new_var();
        self.add_clause(&[-a, -b, -c]);
        self.add_clause(&[a, b, -c]);
        self.add_clause(&[a, -b, c]);
        self.add_clause(&[-a, b, c]);
        c
    }

    pub fn add_mux(&mut self, sel: i32, if_true: i32, if_false: i32) -> i32 {
        if sel == self.true_lit {
            return if_true;
        }
        if sel == self.false_lit {
            return if_false;
        }
        if if_true == if_false {
            return if_true;
        }
        if if_true == self.true_lit && if_false == self.false_lit {
            return sel;
        }
        if if_true == self.false_lit && if_false == self.true_lit {
            return -sel;
        }
        let c = self.new_var();
        self.add_clause(&[-sel, -if_true, c]);
        self.add_clause(&[-sel, if_true, -c]);
        self.add_clause(&[sel, -if_false, c]);
        self.add_clause(&[sel, if_false, -c]);
        // Consensus clauses for stronger unit propagation
        self.add_clause(&[-if_true, -if_false, c]);
        self.add_clause(&[if_true, if_false, -c]);
        c
    }

    /// Direct 2-variable Tseitin full adder: sum = a ^ b ^ cin, cout = maj(a, b, cin).
    fn full_adder(&mut self, a: i32, b: i32, cin: i32) -> (i32, i32) {
        // Fast constant-folded cases
        if cin == self.false_lit {
            return (self.add_xor(a, b), self.add_and(a, b));
        }
        if cin == self.true_lit {
            let x = self.add_xor(a, b);
            return (-x, self.add_or(a, b));
        }
        if a == self.false_lit {
            return (self.add_xor(b, cin), self.add_and(b, cin));
        }
        if a == self.true_lit {
            let x = self.add_xor(b, cin);
            return (-x, self.add_or(b, cin));
        }
        if b == self.false_lit {
            return (self.add_xor(a, cin), self.add_and(a, cin));
        }
        if b == self.true_lit {
            let x = self.add_xor(a, cin);
            return (-x, self.add_or(a, cin));
        }

        let sum = self.new_var();
        let cout = self.new_var();
        // sum <=> a ^ b ^ cin (8 clauses)
        self.add_clause(&[-a, -b, -cin, sum]);
        self.add_clause(&[-a, b, cin, sum]);
        self.add_clause(&[a, -b, cin, sum]);
        self.add_clause(&[a, b, -cin, sum]);
        self.add_clause(&[a, b, cin, -sum]);
        self.add_clause(&[a, -b, -cin, -sum]);
        self.add_clause(&[-a, b, -cin, -sum]);
        self.add_clause(&[-a, -b, cin, -sum]);
        // cout <=> maj(a, b, cin) (6 clauses)
        self.add_clause(&[-a, -b, cout]);
        self.add_clause(&[-a, -cin, cout]);
        self.add_clause(&[-b, -cin, cout]);
        self.add_clause(&[a, b, -cout]);
        self.add_clause(&[a, cin, -cout]);
        self.add_clause(&[b, cin, -cout]);
        (sum, cout)
    }

    /// Ripple-carry addition of two equal-width bitvectors with initial carry-in.
    /// Returns (sum_bits, carry_out).
    fn ripple_add(&mut self, a: &[i32], b: &[i32], cin: i32) -> (Vec<i32>, i32) {
        assert_eq!(a.len(), b.len());
        let mut out = Vec::with_capacity(a.len());
        let mut carry = cin;
        for (&ai, &bi) in a.iter().zip(b.iter()) {
            let (s, c) = self.full_adder(ai, bi, carry);
            out.push(s);
            carry = c;
        }
        (out, carry)
    }

    pub fn const_word(&self, val: u64, w: usize) -> FieldWord {
        (0..w)
            .map(|b| {
                if (val >> b) & 1 == 1 {
                    self.true_lit
                } else {
                    self.false_lit
                }
            })
            .collect()
    }

    /// Allocates a fresh w-bit field variable and enforces 0 <= a < p with zero aux vars.
    pub fn new_field_var(&mut self, p: u64) -> FieldWord {
        let w = bit_width(p);
        let word: FieldWord = (0..w).map(|_| self.new_var()).collect();
        self.assert_lt_const(&word, p);
        word
    }

    /// Zero-aux-variable exact CNF encoding of `word < p`.
    pub fn assert_lt_const(&mut self, word: &[i32], p: u64) {
        let w = word.len();
        let mut ones_above: Vec<i32> = Vec::new();
        for b in (0..w).rev() {
            let p_bit = ((p >> b) & 1) == 1;
            if p_bit {
                ones_above.push(-word[b]);
            } else {
                // If all higher 1-bits of p are 1 in word, word[b] cannot be 1.
                let mut clause = ones_above.clone();
                clause.push(-word[b]);
                self.add_clause(&clause);
            }
        }
        // Forbid matching all 1-bits of p (which implies word >= p).
        self.add_clause(&ones_above);
    }

    pub fn assert_eq_const(&mut self, word: &[i32], val: u64) {
        for (b, &lit) in word.iter().enumerate() {
            if (val >> b) & 1 == 1 {
                self.add_clause(&[lit]);
            } else {
                self.add_clause(&[-lit]);
            }
        }
    }

    pub fn assert_eq_words(&mut self, a: &[i32], b: &[i32]) {
        assert_eq!(a.len(), b.len());
        for (&ai, &bi) in a.iter().zip(b.iter()) {
            self.add_clause(&[-ai, bi]);
            self.add_clause(&[ai, -bi]);
        }
    }

    /// Reduces a (w+1)-bit unsigned value `s` satisfying `0 <= s < 2p` modulo `p`.
    fn reduce_lt_2p(&mut self, s: &[i32], p: u64) -> FieldWord {
        let w = bit_width(p);
        assert_eq!(s.len(), w + 1);
        let not_p: Vec<i32> = (0..=w)
            .map(|b| {
                if (p >> b) & 1 == 1 {
                    self.false_lit
                } else {
                    self.true_lit
                }
            })
            .collect();
        // s + (~p) + 1 = s - p + 2^(w+1): cout == 1 iff s >= p
        let (diff, ge_p) = self.ripple_add(s, &not_p, self.true_lit);
        (0..w)
            .map(|i| self.add_mux(ge_p, diff[i], s[i]))
            .collect()
    }

    pub fn add_mod(&mut self, a: &[i32], b: &[i32], p: u64) -> FieldWord {
        let w = bit_width(p);
        assert_eq!(a.len(), w);
        assert_eq!(b.len(), w);
        let (mut sum, cout) = self.ripple_add(a, b, self.false_lit);
        sum.push(cout);
        self.reduce_lt_2p(&sum, p)
    }

    pub fn sub_mod(&mut self, a: &[i32], b: &[i32], p: u64) -> FieldWord {
        let w = bit_width(p);
        assert_eq!(a.len(), w);
        assert_eq!(b.len(), w);
        let not_b: Vec<i32> = b.iter().map(|&l| -l).collect();
        // a + (~b) + 1 = a - b + 2^w: ge == 1 iff a >= b
        let (diff, ge) = self.ripple_add(a, &not_b, self.true_lit);
        let p_word = self.const_word(p, w);
        let (diff_plus_p, _) = self.ripple_add(&diff, &p_word, self.false_lit);
        (0..w)
            .map(|i| self.add_mux(ge, diff[i], diff_plus_p[i]))
            .collect()
    }

    pub fn dbl_mod(&mut self, a: &[i32], p: u64) -> FieldWord {
        let w = bit_width(p);
        assert_eq!(a.len(), w);
        let mut shifted = Vec::with_capacity(w + 1);
        shifted.push(self.false_lit);
        shifted.extend_from_slice(a);
        self.reduce_lt_2p(&shifted, p)
    }

    /// Functional array multiplication + restoring mod-p reduction: (a * b) mod p.
    pub fn mul_mod(&mut self, a: &[i32], b: &[i32], p: u64) -> FieldWord {
        let w = bit_width(p);
        assert_eq!(a.len(), w);
        assert_eq!(b.len(), w);

        // Compute 2w-bit unsigned product P = a * b via schoolbook ripple-carry array.
        let mut prod = vec![self.false_lit; 2 * w];
        for (i, &bi) in b.iter().enumerate() {
            if bi == self.false_lit {
                continue;
            }
            let mut carry = self.false_lit;
            for (j, &aj) in a.iter().enumerate() {
                let pp = self.add_and(aj, bi);
                let (s, c) = self.full_adder(prod[i + j], pp, carry);
                prod[i + j] = s;
                carry = c;
            }
            prod[i + w] = carry;
        }

        // Since a, b < p, P < p^2 < p * 2^w, so the upper w bits rem = P[w..2w] satisfy rem < p.
        let mut rem: FieldWord = prod[w..2 * w].to_vec();
        for bit in (0..w).rev() {
            let mut shifted = Vec::with_capacity(w + 1);
            shifted.push(prod[bit]);
            shifted.extend_from_slice(&rem);
            rem = self.reduce_lt_2p(&shifted, p);
        }
        rem
    }

    /// Modular multiplication by a known constant k in [0, p).
    pub fn mul_const_mod(&mut self, a: &[i32], k: u64, p: u64) -> FieldWord {
        let w = bit_width(p);
        let k = k % p;
        if k == 0 {
            return self.const_word(0, w);
        }
        if k == 1 {
            return a.to_vec();
        }
        let mut acc = self.const_word(0, w);
        let mut started = false;
        for bit in (0..w).rev() {
            if started {
                acc = self.dbl_mod(&acc, p);
            }
            if (k >> bit) & 1 == 1 {
                if started {
                    acc = self.add_mod(&acc, a, p);
                } else {
                    acc = a.to_vec();
                    started = true;
                }
            }
        }
        acc
    }

    /// Evaluates S_3(x1, x2, xr) mod p as a FieldWord.
    pub fn eval_s3(
        &mut self,
        x1: &[i32],
        x2: &[i32],
        xr: u64,
        a_coeff: u64,
        b_coeff: u64,
        p: u64,
    ) -> FieldWord {
        let w = bit_width(p);
        let sum = self.add_mod(x1, x2, p);
        let diff = self.sub_mod(x1, x2, p);
        let prod = self.mul_mod(x1, x2, p);

        // t1 = (x1 - x2)^2 * xr^2
        let diff2 = self.mul_mod(&diff, &diff, p);
        let xr2 = crate::fp::mul_mod(xr, xr, p);
        let t1 = self.mul_const_mod(&diff2, xr2, p);

        // t2 = 2 * ((x1 + x2)*(x1*x2 + a) + 2*b) * xr
        let a_word = self.const_word(a_coeff, w);
        let two_b_word = self.const_word(crate::fp::mul_mod(2, b_coeff, p), w);
        let prod_plus_a = self.add_mod(&prod, &a_word, p);
        let sum_times = self.mul_mod(&sum, &prod_plus_a, p);
        let inner = self.add_mod(&sum_times, &two_b_word, p);
        let two_xr = crate::fp::mul_mod(2, xr, p);
        let t2 = self.mul_const_mod(&inner, two_xr, p);

        // t3 = (x1*x2 - a)^2
        let prod_minus_a = self.sub_mod(&prod, &a_word, p);
        let t3 = self.mul_mod(&prod_minus_a, &prod_minus_a, p);

        // t4 = 4 * b * (x1 + x2)
        let four_b = crate::fp::mul_mod(4, b_coeff, p);
        let t4 = self.mul_const_mod(&sum, four_b, p);

        let pos = self.add_mod(&t1, &t3, p);
        let neg = self.add_mod(&t2, &t4, p);
        self.sub_mod(&pos, &neg, p)
    }

    /// Encodes `x^(2^t) = 1 (mod p)` via squaring chain.
    pub fn assert_kummer_qrs(&mut self, x: &[i32], t: usize, p: u64) {
        let mut cur = x.to_vec();
        for _ in 0..t {
            cur = self.mul_mod(&cur, &cur, p);
        }
        self.assert_eq_const(&cur, 1);
    }

    /// Encodes `P_V(x) = y_{t-1}^2 + sum_{k=0}^{2^t-1} c_k * m_k = 0 (mod p)`
    /// via squaring chain + quadratic binary-expansion monomial tree.
    pub fn assert_random_qrs(&mut self, x: &[i32], v: &[u64], t: usize, p: u64) {
        let deg = 1usize << t;
        assert_eq!(v.len(), deg);
        let w = bit_width(p);
        let coeffs = vanishing_poly_coeffs(v, p);

        // Squaring chain y[j] = x^(2^j) for j = 0..t, plus y_top = y[t-1]^2 = x^(2^t).
        let mut y: Vec<FieldWord> = Vec::with_capacity(t + 1);
        y.push(x.to_vec());
        for j in 0..t {
            let sq = self.mul_mod(&y[j], &y[j], p);
            y.push(sq);
        }

        // Build all monomials m[k] = x^k for 1 <= k < 2^t quadratically.
        let mut monoms: Vec<Option<FieldWord>> = vec![None; deg];
        for (j, yj) in y.iter().enumerate().take(t) {
            monoms[1usize << j] = Some(yj.clone());
        }
        for k in 1..deg {
            if monoms[k].is_some() {
                continue;
            }
            let lsb = k.trailing_zeros() as usize;
            let rest = k ^ (1usize << lsb);
            let m_rest = monoms[rest].as_ref().unwrap().clone();
            let prod = self.mul_mod(&y[lsb], &m_rest, p);
            monoms[k] = Some(prod);
        }

        // Accumulate y[t] + sum_{k=0}^{deg-1} c_k * m[k] == 0 (mod p).
        let mut acc = self.add_mod(&y[t], &self.const_word(coeffs[0], w), p);
        for k in 1..deg {
            if coeffs[k] == 0 {
                continue;
            }
            let term = self.mul_const_mod(monoms[k].as_ref().unwrap(), coeffs[k], p);
            acc = self.add_mod(&acc, &term, p);
        }
        self.assert_eq_const(&acc, 0);
    }

    /// Encodes `P_V(x) = 0 (mod p)` via flat Horner chain:
    /// h_1 = x + c_{deg-1}, h_j = h_{j-1} * x + c_{deg-j}, h_{deg} = 0.
    pub fn assert_flat_qrs(&mut self, x: &[i32], v: &[u64], p: u64) {
        let w = bit_width(p);
        let coeffs = vanishing_poly_coeffs(v, p);
        let deg = coeffs.len() - 1;
        let mut h = self.add_mod(x, &self.const_word(coeffs[deg - 1], w), p);
        for k in (0..deg - 1).rev() {
            let prod = self.mul_mod(&h, x, p);
            h = self.add_mod(&prod, &self.const_word(coeffs[k], w), p);
        }
        self.assert_eq_const(&h, 0);
    }

    /// Encodes `x in V` via one-hot boolean selectors and bit-implications.
    pub fn assert_direct_table(&mut self, x: &[i32], v: &[u64]) {
        let sels: Vec<i32> = (0..v.len()).map(|_| self.new_var()).collect();
        // At least one selector is true.
        self.add_clause(&sels);
        // Pairwise at most one selector is true.
        for i in 0..sels.len() {
            for j in (i + 1)..sels.len() {
                self.add_clause(&[-sels[i], -sels[j]]);
            }
        }
        // sel[k] => x == v[k] bit-by-bit.
        for (&sel, &val) in sels.iter().zip(v.iter()) {
            for (b, &lit) in x.iter().enumerate() {
                if (val >> b) & 1 == 1 {
                    self.add_clause(&[-sel, lit]);
                } else {
                    self.add_clause(&[-sel, -lit]);
                }
            }
        }
    }

    pub fn to_dimacs(&self) -> String {
        let mut out = String::with_capacity(self.clauses.len() * 14 + 64);
        out.push_str(&format!("p cnf {} {}\n", self.num_vars, self.clauses.len()));
        for cl in &self.clauses {
            for &l in cl {
                out.push_str(&l.to_string());
                out.push(' ');
            }
            out.push_str("0\n");
        }
        out
    }
}

impl Default for CnfBuilder {
    fn default() -> Self {
        Self::new()
    }
}

/// Decodes a FieldWord from a SAT solver model (1-indexed sign per variable).
pub fn decode_word(word: &[i32], model: &[bool]) -> u64 {
    let mut val = 0u64;
    for (b, &lit) in word.iter().enumerate() {
        let var = lit.unsigned_abs() as usize;
        let bit = if lit > 0 { model[var] } else { !model[var] };
        if bit {
            val |= 1u64 << b;
        }
    }
    val
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    KummerQrs,
    RandomQrs,
    FlatQrs,
    KummerDirect,
}

impl Arm {
    pub fn as_str(self) -> &'static str {
        match self {
            Arm::KummerQrs => "kummer-qrs",
            Arm::RandomQrs => "random-qrs",
            Arm::FlatQrs => "flat-qrs",
            Arm::KummerDirect => "kummer-direct",
        }
    }

    pub fn all() -> [Arm; 4] {
        [
            Arm::KummerQrs,
            Arm::RandomQrs,
            Arm::FlatQrs,
            Arm::KummerDirect,
        ]
    }
}

pub struct BuiltCnf {
    pub dimacs: String,
    pub num_vars: usize,
    pub num_clauses: usize,
    pub x1_word: FieldWord,
    pub x2_word: FieldWord,
}

pub fn build_cnf_instance(
    arm: Arm,
    p: u64,
    a: u64,
    b: u64,
    xr: u64,
    v: &[u64],
    t: usize,
) -> BuiltCnf {
    let mut cnf = CnfBuilder::new();
    let x1 = cnf.new_field_var(p);
    let x2 = cnf.new_field_var(p);

    // S_3(x1, x2, xr) = 0 (mod p)
    let s3_val = cnf.eval_s3(&x1, &x2, xr, a, b, p);
    cnf.assert_eq_const(&s3_val, 0);

    // Factor-base membership for x1 and x2
    match arm {
        Arm::KummerQrs => {
            cnf.assert_kummer_qrs(&x1, t, p);
            cnf.assert_kummer_qrs(&x2, t, p);
        }
        Arm::RandomQrs => {
            cnf.assert_random_qrs(&x1, v, t, p);
            cnf.assert_random_qrs(&x2, v, t, p);
        }
        Arm::FlatQrs => {
            cnf.assert_flat_qrs(&x1, v, p);
            cnf.assert_flat_qrs(&x2, v, p);
        }
        Arm::KummerDirect => {
            cnf.assert_direct_table(&x1, v);
            cnf.assert_direct_table(&x2, v);
        }
    }

    let _ = sub_mod(0, 0, p); // keep import used cleanly
    BuiltCnf {
        dimacs: cnf.to_dimacs(),
        num_vars: cnf.num_vars(),
        num_clauses: cnf.num_clauses(),
        x1_word: x1,
        x2_word: x2,
    }
}
