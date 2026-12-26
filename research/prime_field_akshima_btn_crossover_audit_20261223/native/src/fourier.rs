use crate::ec::SplitMix64;

/// Exact Fermat-ring arithmetic over Z / (2^J + 1) Z for J in {16, 32, 64}.
/// Every element lies in 0..=2^J, fitting in u128 with zero external crates.
#[derive(Clone, Copy, Debug)]
struct FermatRing {
    j: usize,
    modulus: u128, // 2^J + 1
    mask: u128,    // 2^J - 1
    two_j: u128,   // 2^J
}

impl FermatRing {
    fn new(j: usize) -> Self {
        assert!(j == 16 || j == 32 || j == 64);
        let two_j = 1u128 << j;
        Self {
            j,
            modulus: two_j + 1,
            mask: two_j - 1,
            two_j,
        }
    }

    #[inline]
    fn add(&self, a: u128, b: u128) -> u128 {
        let s = a + b;
        if s >= self.modulus {
            s - self.modulus
        } else {
            s
        }
    }

    #[inline]
    fn neg(&self, a: u128) -> u128 {
        if a == 0 {
            0
        } else {
            self.modulus - a
        }
    }

    #[inline]
    fn mul(&self, a: u128, b: u128) -> u128 {
        if a == 0 || b == 0 {
            return 0;
        }
        if a == self.two_j {
            return self.neg(b);
        }
        if b == self.two_j {
            return self.neg(a);
        }
        // Both a, b < 2^J <= 2^64, so a * b < 2^128 fits exactly in u128.
        let prod = a * b;
        let lo = prod & self.mask;
        let hi = prod >> self.j; // hi < 2^J
        if lo >= hi {
            lo - hi
        } else {
            lo + self.modulus - hi
        }
    }

    fn pow(&self, mut base: u128, mut exp: usize) -> u128 {
        let mut acc = 1u128;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    /// Exact modular inverse of a power of two (length = 2^mu) mod (2^J + 1).
    /// Since 2^J == -1 (mod 2^J + 1), 2^{-mu} == -2^{J - mu} (mod 2^J + 1).
    fn inv_pow2(&self, mu: usize) -> u128 {
        assert!(mu <= self.j);
        if mu == 0 {
            1
        } else {
            self.neg(1u128 << (self.j - mu))
        }
    }
}

#[derive(Clone, Debug)]
pub struct FourierParams {
    pub d: usize,
    pub j: usize,
    pub k: usize,
    pub n: usize,
    pub length: usize,
    pub first: usize,
    pub second: usize,
}

impl FourierParams {
    /// Bochum / Akshima Theorem 3 parameter selection.
    pub fn select(d: usize) -> Self {
        let bound = 64 * (d + 1);
        let mut j = 16usize;
        while j * j < bound {
            j *= 2;
        }
        let k = j / 4;
        let n = d.div_ceil(k);
        let length = (2 * n).next_power_of_two();
        let mu = length.trailing_zeros() as usize;
        let first = 1usize << (mu / 2);
        let second = length / first;
        assert!(length <= j / 2 && (2 * j).is_multiple_of(length));
        Self {
            d,
            j,
            k,
            n,
            length,
            first,
            second,
        }
    }
}

#[derive(Clone, Debug)]
pub struct FourierGadgetAudit {
    pub params: FourierParams,
    pub edge_count: usize,
    pub vertex_count: usize,
    pub max_degree: usize,
    pub edge_bound: usize,
    pub degree_bound_f64: f64,
    pub edge_bound_pass: bool,
    pub degree_bound_pass: bool,
    pub pairs_tested: usize,
    pub pairs_matched: usize,
    pub all_matched: bool,
}

#[derive(Clone, Copy)]
enum FBit {
    ConstZero,
    Sig(usize),
}

/// Structural parsimonious BTN builder for the Theorem 3 two-stage Fourier multiplier.
/// Tracks exact signal incidences and expands multi-fanout wires into degree-3 copy trees.
struct FourierBtnGraph {
    signal_uses: Vec<usize>,
    vertex_degrees: Vec<usize>,
}

impl FourierBtnGraph {
    fn new() -> Self {
        Self {
            signal_uses: Vec::new(),
            vertex_degrees: Vec::new(),
        }
    }

    fn fresh_word(&mut self, width: usize) -> Vec<FBit> {
        (0..width)
            .map(|_| {
                let id = self.signal_uses.len();
                self.signal_uses.push(0);
                FBit::Sig(id)
            })
            .collect()
    }

    fn const_zero_word(width: usize) -> Vec<FBit> {
        vec![FBit::ConstZero; width]
    }

    fn add_define(&mut self, inputs: &[&[FBit]], out_widths: &[usize]) -> Vec<Vec<FBit>> {
        let mut deg = 0usize;
        for w in inputs {
            for &b in *w {
                if let FBit::Sig(id) = b {
                    self.signal_uses[id] += 1;
                    deg += 1;
                }
            }
        }
        let mut outs = Vec::with_capacity(out_widths.len());
        for &ow in out_widths {
            let word = self.fresh_word(ow);
            for &b in &word {
                if let FBit::Sig(id) = b {
                    self.signal_uses[id] += 1;
                    deg += 1;
                }
            }
            outs.push(word);
        }
        self.vertex_degrees.push(deg);
        outs
    }

    fn assert_zero(&mut self, word: &[FBit]) {
        for &b in word {
            if let FBit::Sig(id) = b {
                self.signal_uses[id] += 1;
                self.vertex_degrees.push(1);
            }
        }
    }

    fn build_transform(&mut self, input: &[Vec<FBit>], p: &FourierParams) -> Vec<Vec<FBit>> {
        let width = p.j + 1;
        let mut middle = vec![Vec::<Vec<FBit>>::new(); p.second];
        for (j2, mid_slot) in middle.iter_mut().enumerate().take(p.second) {
            let in_refs: Vec<&[FBit]> = (0..p.first)
                .map(|j1| input[p.second * j1 + j2].as_slice())
                .collect();
            let out_widths = vec![width; p.first];
            *mid_slot = self.add_define(&in_refs, &out_widths);
        }
        let mut out: Vec<Option<Vec<FBit>>> = vec![None; p.length];
        for t1 in 0..p.first {
            let in_refs: Vec<&[FBit]> = (0..p.second)
                .map(|j2| middle[j2][t1].as_slice())
                .collect();
            let out_widths = vec![width; p.second];
            let res = self.add_define(&in_refs, &out_widths);
            for (t2, word) in res.into_iter().enumerate() {
                out[t1 + p.first * t2] = Some(word);
            }
        }
        out.into_iter().map(|w| w.unwrap()).collect()
    }

    fn finish(self) -> (usize, usize, usize) {
        let mut edges = 0usize;
        let mut copy_vertices = 0usize;
        let mut max_deg = self.vertex_degrees.iter().copied().max().unwrap_or(0);
        for &u in &self.signal_uses {
            match u {
                0 => {}
                1 | 2 => edges += 1,
                _ => {
                    copy_vertices += u - 2;
                    edges += 2 * u - 3;
                    max_deg = max_deg.max(3);
                }
            }
        }
        (edges, self.vertex_degrees.len() + copy_vertices, max_deg)
    }
}

/// Evaluate the exact Theorem 3 two-stage Fourier/NTT integer multiplier over Z / (2^J + 1) Z.
pub fn eval_fourier_multiply(a: u64, b: u64, p: &FourierParams) -> u128 {
    let ring = FermatRing::new(p.j);
    let omega_shift = 2 * p.j / p.length;
    let omega = ring.pow(2u128, omega_shift);
    let omega_inv = ring.pow(2u128, 2 * p.j - omega_shift);
    let mu = p.length.trailing_zeros() as usize;
    let inv_len = ring.inv_pow2(mu);

    let limb_mask = (1u64 << p.k) - 1;
    let split = |x: u64| -> Vec<u128> {
        (0..p.length)
            .map(|i| {
                if i < p.n {
                    u128::from((x >> (i * p.k)) & limb_mask)
                } else {
                    0
                }
            })
            .collect()
    };

    let dft_two_stage = |inp: &[u128], w: u128, scale: u128| -> Vec<u128> {
        let mut middle = vec![vec![0u128; p.first]; p.second];
        for (j2, mid_row) in middle.iter_mut().enumerate().take(p.second) {
            for (t1, mid_cell) in mid_row.iter_mut().enumerate().take(p.first) {
                let mut sum = 0u128;
                for j1 in 0..p.first {
                    let tw = ring.pow(w, p.second * j1 * t1);
                    sum = ring.add(sum, ring.mul(inp[p.second * j1 + j2], tw));
                }
                let tw2 = ring.pow(w, j2 * t1);
                *mid_cell = ring.mul(sum, tw2);
            }
        }
        let mut out = vec![0u128; p.length];
        for t1 in 0..p.first {
            for t2 in 0..p.second {
                let mut sum = 0u128;
                for (j2, mid_row) in middle.iter().enumerate().take(p.second) {
                    let tw = ring.pow(w, p.first * j2 * t2);
                    sum = ring.add(sum, ring.mul(mid_row[t1], tw));
                }
                out[t1 + p.first * t2] = ring.mul(sum, scale);
            }
        }
        out
    };

    let fa = dft_two_stage(&split(a), omega, 1);
    let fb = dft_two_stage(&split(b), omega, 1);
    let prod_freq: Vec<u128> = (0..p.length).map(|i| ring.mul(fa[i], fb[i])).collect();
    let coeffs = dft_two_stage(&prod_freq, omega_inv, inv_len);

    // Verify high coefficients vanish (Theorem 3 zero-assertions)
    for &c in coeffs.iter().skip(2 * p.n - 1) {
        assert_eq!(c, 0, "nonzero high Fourier coefficient");
    }

    // Carry propagation to 2d bits
    let k_mask = (1u128 << p.k) - 1;
    let mut carry = 0u128;
    let mut out = 0u128;
    for i in 0..(2 * p.n) {
        let c = coeffs.get(i).copied().filter(|_| i < 2 * p.n - 1).unwrap_or(0);
        let sum = c + carry;
        let limb = sum & k_mask;
        carry = sum >> p.k;
        out |= limb << (i * p.k);
    }
    assert_eq!(carry, 0, "nonzero final carry");
    assert_eq!(out >> (2 * p.d), 0, "product exceeds 2d bits");
    out
}

pub fn audit_fourier_gadget(d: usize, random_pairs: usize, rng: &mut SplitMix64) -> FourierGadgetAudit {
    let p = FourierParams::select(d);
    let mut g = FourierBtnGraph::new();
    let a_word = g.fresh_word(d);
    let b_word = g.fresh_word(d);
    // Mark a_word, b_word as interface signals (+1 use each)
    for &bit in a_word.iter().chain(b_word.iter()) {
        if let FBit::Sig(id) = bit {
            g.signal_uses[id] += 1;
        }
    }

    let pad_word = |word: &[FBit]| -> Vec<Vec<FBit>> {
        (0..p.length)
            .map(|i| {
                if i < p.n {
                    (0..p.k)
                        .map(|bit_idx| {
                            word.get(i * p.k + bit_idx)
                                .copied()
                                .unwrap_or(FBit::ConstZero)
                        })
                        .collect()
                } else {
                    FourierBtnGraph::const_zero_word(p.k)
                }
            })
            .collect()
    };

    let fa = g.build_transform(&pad_word(&a_word), &p);
    let fb = g.build_transform(&pad_word(&b_word), &p);
    let mut products = Vec::with_capacity(p.length);
    for i in 0..p.length {
        let mut res = g.add_define(&[fa[i].as_slice(), fb[i].as_slice()], &[p.j + 1]);
        products.push(res.remove(0));
    }
    let coeffs = g.build_transform(&products, &p);
    for c in coeffs.iter().skip(2 * p.n - 1) {
        g.assert_zero(c);
    }

    let mut carry = FourierBtnGraph::const_zero_word(p.j + 1);
    let mut out_bits = Vec::with_capacity(2 * p.n * p.k);
    for i in 0..(2 * p.n) {
        let coeff: &[FBit] = if i < 2 * p.n - 1 {
            coeffs.get(i).map(Vec::as_slice).unwrap_or(&[])
        } else {
            &[]
        };
        let mut res = g.add_define(&[coeff, carry.as_slice()], &[p.k, p.j + 1]);
        out_bits.extend(res[0].iter().copied());
        carry = res.remove(1);
    }
    g.assert_zero(&carry);
    for &bit in out_bits.iter().skip(2 * d) {
        g.assert_zero(&[bit]);
    }
    // Mark 2d product bits as interface
    for &bit in out_bits.iter().take(2 * d) {
        if let FBit::Sig(id) = bit {
            g.signal_uses[id] += 1;
        }
    }

    let (edge_count, vertex_count, max_degree) = g.finish();
    let edge_bound = 1100 * (d + 1);
    let edge_bound_pass = edge_count < edge_bound;
    // Exact integer check: max_degree^4 < 136^4 * (d + 1)^3
    let deg_lhs = (max_degree as u128).pow(4);
    let deg_rhs = 136u128.pow(4) * ((d as u128) + 1).pow(3);
    let degree_bound_pass = deg_lhs < deg_rhs;
    let degree_bound_f64 = 136.0 * ((d + 1) as f64).powf(0.75);

    // 100% exact verification on 5x5 boundary inputs + random_pairs deterministic SplitMix64 pairs
    let mask = (1u64 << d) - 1;
    let half = 1u64 << (d - 1);
    let boundaries = [0u64, 1, half - 1, half, mask];
    let mut pairs_tested = 0usize;
    let mut pairs_matched = 0usize;

    for &av in &boundaries {
        for &bv in &boundaries {
            let got = eval_fourier_multiply(av, bv, &p);
            let expected = u128::from(av) * u128::from(bv);
            pairs_tested += 1;
            if got == expected {
                pairs_matched += 1;
            }
        }
    }
    for _ in 0..random_pairs {
        let av = rng.next_u64() & mask;
        let bv = rng.next_u64() & mask;
        let got = eval_fourier_multiply(av, bv, &p);
        let expected = u128::from(av) * u128::from(bv);
        pairs_tested += 1;
        if got == expected {
            pairs_matched += 1;
        }
    }

    FourierGadgetAudit {
        params: p,
        edge_count,
        vertex_count,
        max_degree,
        edge_bound,
        degree_bound_f64,
        edge_bound_pass,
        degree_bound_pass,
        pairs_tested,
        pairs_matched,
        all_matched: pairs_tested == pairs_matched,
    }
}
