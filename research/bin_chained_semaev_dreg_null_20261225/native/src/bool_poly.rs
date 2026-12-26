#![forbid(unsafe_code)]

use crate::gf2n::{BinaryCurve, Gf2n, SplitMix64};

/// A Boolean polynomial in F_2[v_0, ..., v_{nb-1}] / (v_j^2 - v_j),
/// represented as a strictly sorted Vec of u32 monomial bitmasks (no duplicates).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BoolPoly {
    pub terms: Vec<u32>,
}

impl BoolPoly {
    pub fn from_raw(mut terms: Vec<u32>) -> Self {
        terms.sort_unstable();
        // Cancel pairs mod 2
        let mut out = Vec::with_capacity(terms.len());
        let mut i = 0;
        while i < terms.len() {
            if i + 1 < terms.len() && terms[i] == terms[i + 1] {
                i += 2;
            } else {
                out.push(terms[i]);
                i += 1;
            }
        }
        Self { terms: out }
    }

    pub fn degree(&self) -> usize {
        self.terms
            .iter()
            .map(|&m| m.count_ones() as usize)
            .max()
            .unwrap_or(0)
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn eval(&self, assignment_mask: u32) -> bool {
        let mut parity = false;
        for &m in &self.terms {
            if (m & assignment_mask) == m {
                parity = !parity;
            }
        }
        parity
    }

    pub fn xor_assign(&mut self, other: &BoolPoly) {
        let mut out = Vec::with_capacity(self.terms.len() + other.terms.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < self.terms.len() && j < other.terms.len() {
            match self.terms[i].cmp(&other.terms[j]) {
                std::cmp::Ordering::Less => {
                    out.push(self.terms[i]);
                    i += 1;
                }
                std::cmp::Ordering::Greater => {
                    out.push(other.terms[j]);
                    j += 1;
                }
                std::cmp::Ordering::Equal => {
                    i += 1;
                    j += 1;
                }
            }
        }
        out.extend_from_slice(&self.terms[i..]);
        out.extend_from_slice(&other.terms[j..]);
        self.terms = out;
    }
}

/// Complete Boolean system with metadata.
#[derive(Clone, Debug)]
pub struct BoolSystem {
    pub n: usize,
    pub k: usize,
    pub nb: usize,
    /// First n equations: Block B (cubics on U, X1, X2); next n equations: Block A (quadrics on U, X3)
    pub eqs: Vec<BoolPoly>,
}

impl BoolSystem {
    pub fn support_stats(&self) -> (usize, f64, usize) {
        let mut mn = usize::MAX;
        let mut mx = 0usize;
        let mut sum = 0usize;
        for eq in &self.eqs {
            let l = eq.terms.len();
            mn = mn.min(l);
            mx = mx.max(l);
            sum += l;
        }
        if self.eqs.is_empty() {
            (0, 0.0, 0)
        } else {
            (mn, sum as f64 / self.eqs.len() as f64, mx)
        }
    }
}

/// Variable layout matching semaev_tree.py:
/// U: 0..n, X1: n..n+k, X2: n+k..n+2k, X3: n+2k..n+3k.
pub fn build_chained_s3_true(curve: &BinaryCurve, k: usize, rx: u32) -> BoolSystem {
    let f = &curve.field;
    let n = f.n;
    let nb = n + 3 * k;
    assert!(nb <= 31, "u32 bitmask requires nb <= 31");

    // Precompute powers alpha^e mod poly up to 4*(n-1)
    let max_exp = 4 * n + 4;
    let mut alpha_pow = vec![0u32; max_exp];
    alpha_pow[0] = 1;
    for e in 1..max_exp {
        alpha_pow[e] = f.mul(alpha_pow[e - 1], 2);
    }

    let mut block_b_raw: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut block_a_raw: Vec<Vec<u32>> = vec![Vec::new(); n];

    let x1_off = n;
    let x2_off = n + k;
    let x3_off = n + 2 * k;

    // --- Block B: S_3(u, x1, x2) = u^2 x1^2 + u^2 x2^2 + x1^2 x2^2 + u x1 x2 + B = 0 ---
    // Constant B
    for (l, eq) in block_b_raw.iter_mut().enumerate() {
        if ((curve.b >> l) & 1) != 0 {
            eq.push(0);
        }
    }
    // u^2 * x1^2 = sum_{a,b} u_a x1_b alpha^{2a + 2b}
    for a in 0..n {
        for b in 0..k {
            let c = alpha_pow[2 * a + 2 * b];
            let m = (1u32 << a) | (1u32 << (x1_off + b));
            for (l, eq) in block_b_raw.iter_mut().enumerate() {
                if ((c >> l) & 1) != 0 {
                    eq.push(m);
                }
            }
        }
    }
    // u^2 * x2^2 = sum_{a,c} u_a x2_c alpha^{2a + 2c}
    for a in 0..n {
        for c_idx in 0..k {
            let c = alpha_pow[2 * a + 2 * c_idx];
            let m = (1u32 << a) | (1u32 << (x2_off + c_idx));
            for (l, eq) in block_b_raw.iter_mut().enumerate() {
                if ((c >> l) & 1) != 0 {
                    eq.push(m);
                }
            }
        }
    }
    // x1^2 * x2^2 = sum_{b,c} x1_b x2_c alpha^{2b + 2c}
    for b in 0..k {
        for c_idx in 0..k {
            let c = alpha_pow[2 * b + 2 * c_idx];
            let m = (1u32 << (x1_off + b)) | (1u32 << (x2_off + c_idx));
            for (l, eq) in block_b_raw.iter_mut().enumerate() {
                if ((c >> l) & 1) != 0 {
                    eq.push(m);
                }
            }
        }
    }
    // u * x1 * x2 = sum_{a,b,c} u_a x1_b x2_c alpha^{a + b + c}
    for a in 0..n {
        for b in 0..k {
            for c_idx in 0..k {
                let c = alpha_pow[a + b + c_idx];
                let m = (1u32 << a) | (1u32 << (x1_off + b)) | (1u32 << (x2_off + c_idx));
                for (l, eq) in block_b_raw.iter_mut().enumerate() {
                    if ((c >> l) & 1) != 0 {
                        eq.push(m);
                    }
                }
            }
        }
    }

    // --- Block A: S_3(u, x3, rx) = u^2 x3^2 + rx^2 u^2 + rx^2 x3^2 + rx u x3 + B = 0 ---
    let rx2 = f.sq(rx);
    for (l, eq) in block_a_raw.iter_mut().enumerate() {
        if ((curve.b >> l) & 1) != 0 {
            eq.push(0);
        }
    }
    // Linear in U: rx^2 * u^2
    for a in 0..n {
        let c = f.mul(rx2, alpha_pow[2 * a]);
        let m = 1u32 << a;
        for (l, eq) in block_a_raw.iter_mut().enumerate() {
            if ((c >> l) & 1) != 0 {
                eq.push(m);
            }
        }
    }
    // Linear in X3: rx^2 * x3^2
    for b in 0..k {
        let c = f.mul(rx2, alpha_pow[2 * b]);
        let m = 1u32 << (x3_off + b);
        for (l, eq) in block_a_raw.iter_mut().enumerate() {
            if ((c >> l) & 1) != 0 {
                eq.push(m);
            }
        }
    }
    // Bilinear U * X3: alpha^{2a + 2b} + rx * alpha^{a + b}
    for a in 0..n {
        for b in 0..k {
            let c = alpha_pow[2 * a + 2 * b] ^ f.mul(rx, alpha_pow[a + b]);
            let m = (1u32 << a) | (1u32 << (x3_off + b));
            for (l, eq) in block_a_raw.iter_mut().enumerate() {
                if ((c >> l) & 1) != 0 {
                    eq.push(m);
                }
            }
        }
    }

    let mut eqs = Vec::with_capacity(2 * n);
    for raw in block_b_raw {
        eqs.push(BoolPoly::from_raw(raw));
    }
    for raw in block_a_raw {
        eqs.push(BoolPoly::from_raw(raw));
    }
    BoolSystem { n, k, nb, eqs }
}

/// Verify the exact characteristic-2 S_3 trace-cancellation affine fall:
/// sum_{l=0}^{n-1} Tr(alpha^l / rx^2) * block_a[l] has degree <= 1 identically!
pub fn verify_trace_affine_fall(sys: &BoolSystem, field: &Gf2n, rx: u32, b_curve: u32) -> BoolPoly {
    let inv_rx2 = field.inv(field.sq(rx));
    let mut alpha_l = 1u32;
    let mut acc = BoolPoly { terms: Vec::new() };
    for l in 0..sys.n {
        let coeff = field.trace(field.mul(alpha_l, inv_rx2));
        if coeff == 1 {
            acc.xor_assign(&sys.eqs[sys.n + l]);
        }
        alpha_l = field.mul(alpha_l, 2);
    }
    // Expected: Tr(u) + Tr(x3) + Tr(B / rx^2)
    let mut expected_raw = Vec::new();
    if field.trace(field.mul(b_curve, inv_rx2)) == 1 {
        expected_raw.push(0);
    }
    let mut ap = 1u32;
    for a in 0..sys.n {
        if field.trace(ap) == 1 {
            expected_raw.push(1u32 << a);
        }
        ap = field.mul(ap, 2);
    }
    let mut bp = 1u32;
    for b in 0..sys.k {
        if field.trace(bp) == 1 {
            expected_raw.push(1u32 << (sys.n + 2 * sys.k + b));
        }
        bp = field.mul(bp, 2);
    }
    let expected = BoolPoly::from_raw(expected_raw);
    assert_eq!(acc, expected, "trace affine fall mismatch");
    assert!(acc.degree() <= 1, "trace combination did not drop to degree <= 1");
    acc
}

fn gen_monomials_upto_deg(vars: &[usize], max_d: usize) -> Vec<u32> {
    let mut out = vec![0u32];
    if max_d >= 1 {
        for &v in vars {
            out.push(1u32 << v);
        }
    }
    if max_d >= 2 {
        for i in 0..vars.len() {
            for j in (i + 1)..vars.len() {
                out.push((1u32 << vars[i]) | (1u32 << vars[j]));
            }
        }
    }
    if max_d >= 3 {
        for i in 0..vars.len() {
            for j in (i + 1)..vars.len() {
                for l in (j + 1)..vars.len() {
                    out.push((1u32 << vars[i]) | (1u32 << vars[j]) | (1u32 << vars[l]));
                }
            }
        }
    }
    out
}

fn sample_poly_on_template(template: &[u32], req_deg: usize, rng: &mut SplitMix64) -> BoolPoly {
    for _ in 0..1024 {
        let mut raw = Vec::with_capacity(template.len() / 2 + 4);
        let mut has_top = false;
        for &m in template {
            if rng.next_bit() {
                raw.push(m);
                if m.count_ones() as usize == req_deg {
                    has_top = true;
                }
            }
        }
        if has_top {
            return BoolPoly::from_raw(raw);
        }
    }
    panic!("failed to sample polynomial of exact degree {req_deg}");
}

/// Arm 2: Dense uniform random Boolean polynomials over ALL nb variables (n cubics + n quadrics).
pub fn build_null_semiregular_generic(n: usize, k: usize, rng: &mut SplitMix64) -> BoolSystem {
    let nb = n + 3 * k;
    let all_vars: Vec<usize> = (0..nb).collect();
    let tmpl_deg3 = gen_monomials_upto_deg(&all_vars, 3);
    let tmpl_deg2 = gen_monomials_upto_deg(&all_vars, 2);

    let mut eqs = Vec::with_capacity(2 * n);
    for _ in 0..n {
        eqs.push(sample_poly_on_template(&tmpl_deg3, 3, rng));
    }
    for _ in 0..n {
        eqs.push(sample_poly_on_template(&tmpl_deg2, 2, rng));
    }
    BoolSystem { n, k, nb, eqs }
}

/// Arm 3 (IDEA-20260805-f49efb): Block-matched null.
/// Block B: n random degree-3 polys on (U, X1, X2); Block A: n random degree-2 polys on (U, X3).
pub fn build_null_block_matched(n: usize, k: usize, rng: &mut SplitMix64) -> BoolSystem {
    let nb = n + 3 * k;
    let vars_b: Vec<usize> = (0..(n + 2 * k)).collect();
    let mut vars_a: Vec<usize> = (0..n).collect();
    vars_a.extend((n + 2 * k)..nb);

    let tmpl_b = gen_monomials_upto_deg(&vars_b, 3);
    let tmpl_a = gen_monomials_upto_deg(&vars_a, 2);

    let mut eqs = Vec::with_capacity(2 * n);
    for _ in 0..n {
        eqs.push(sample_poly_on_template(&tmpl_b, 3, rng));
    }
    for _ in 0..n {
        eqs.push(sample_poly_on_template(&tmpl_a, 2, rng));
    }
    BoolSystem { n, k, nb, eqs }
}

fn topology_templates(n: usize, k: usize) -> (Vec<u32>, Vec<u32>) {
    let x1_off = n;
    let x2_off = n + k;
    let x3_off = n + 2 * k;

    // Block B multidegree template: {1} U (U*X1) U (U*X2) U (X1*X2) U (U*X1*X2)
    let mut tmpl_b = vec![0u32];
    for a in 0..n {
        for b in 0..k {
            tmpl_b.push((1u32 << a) | (1u32 << (x1_off + b)));
        }
    }
    for a in 0..n {
        for c in 0..k {
            tmpl_b.push((1u32 << a) | (1u32 << (x2_off + c)));
        }
    }
    for b in 0..k {
        for c in 0..k {
            tmpl_b.push((1u32 << (x1_off + b)) | (1u32 << (x2_off + c)));
        }
    }
    for a in 0..n {
        for b in 0..k {
            for c in 0..k {
                tmpl_b.push((1u32 << a) | (1u32 << (x1_off + b)) | (1u32 << (x2_off + c)));
            }
        }
    }

    // Block A multidegree template: {1} U U U X3 U (U*X3)
    let mut tmpl_a = vec![0u32];
    for a in 0..n {
        tmpl_a.push(1u32 << a);
    }
    for b in 0..k {
        tmpl_a.push(1u32 << (x3_off + b));
    }
    for a in 0..n {
        for b in 0..k {
            tmpl_a.push((1u32 << a) | (1u32 << (x3_off + b)));
        }
    }

    (tmpl_b, tmpl_a)
}

/// Arm 4 (IDEA-20260808-11b8c7): Topology & bilinear/trilinear multidegree-matched null.
pub fn build_null_topology_matched(n: usize, k: usize, rng: &mut SplitMix64) -> BoolSystem {
    let nb = n + 3 * k;
    let (tmpl_b, tmpl_a) = topology_templates(n, k);

    let mut eqs = Vec::with_capacity(2 * n);
    for _ in 0..n {
        eqs.push(sample_poly_on_template(&tmpl_b, 3, rng));
    }
    for _ in 0..n {
        eqs.push(sample_poly_on_template(&tmpl_a, 2, rng));
    }
    BoolSystem { n, k, nb, eqs }
}

/// Arm 5 (Positive Control): Planted low-d_reg degenerate system on the exact topology template.
/// Injects `num_falls` linearly dependent quadratic parts in Block A (so `num_falls` independent
/// linear combinations of Block-A quadrics collapse to affine forms on (U, X3)), while every
/// individual equation remains degree 2 on the exact same bilinear support!
pub fn build_planted_low_dreg_degenerate(
    n: usize,
    k: usize,
    num_falls: usize,
    rng: &mut SplitMix64,
) -> BoolSystem {
    let mut sys = build_null_topology_matched(n, k, rng);
    let falls = num_falls.min(n.saturating_sub(2));
    let base_count = n - falls;
    let x3_off = n + 2 * k;

    // Extract quadratic parts of first base_count Block-A equations
    let base_quads: Vec<BoolPoly> = (0..base_count)
        .map(|i| {
            let qterms: Vec<u32> = sys.eqs[n + i]
                .terms
                .iter()
                .copied()
                .filter(|&m| m.count_ones() == 2)
                .collect();
            BoolPoly { terms: qterms }
        })
        .collect();

    // Linear template on (U, X3)
    let mut lin_tmpl = vec![0u32];
    for a in 0..n {
        lin_tmpl.push(1u32 << a);
    }
    for b in 0..k {
        lin_tmpl.push(1u32 << (x3_off + b));
    }

    for f_idx in 0..falls {
        // Combine a non-empty subset of base_quads so this equation still has degree 2!
        let mut combined_quad = BoolPoly { terms: Vec::new() };
        for attempt in 0..256 {
            combined_quad.terms.clear();
            for (bi, bq) in base_quads.iter().enumerate() {
                if rng.next_bit() || (attempt > 128 && bi == (f_idx % base_count)) {
                    combined_quad.xor_assign(bq);
                }
            }
            if !combined_quad.is_zero() {
                break;
            }
        }
        assert!(!combined_quad.is_zero());
        let lin_part = sample_poly_on_template(&lin_tmpl, 1, rng);
        combined_quad.xor_assign(&lin_part);
        sys.eqs[n + base_count + f_idx] = combined_quad;
    }
    sys
}

/// Exact Bardet-Faugere-Salvy semi-regular Macaulay rank prediction sr_pred(eq_degs, nb, D).
/// Matches src/h012_peel_rank.py bit-for-bit.
pub fn semireg_rank_pred(eq_degs: &[usize], nb: usize, d_max: usize) -> (Vec<usize>, Vec<usize>) {
    let len = d_max + 2;
    let mut coeff: Vec<i128> = (0..len)
        .map(|j| if j <= nb { binom_i128(nb, j) } else { 0 })
        .collect();
    for &d in eq_degs {
        for j in d..len {
            coeff[j] -= coeff[j - d];
        }
    }
    let mut hf = vec![0usize; len];
    let mut ok = true;
    for j in 0..len {
        if !ok || coeff[j] <= 0 {
            hf[j] = 0;
            if coeff[j] <= 0 {
                ok = false;
            }
        } else {
            hf[j] = coeff[j] as usize;
        }
    }
    let mut pred = vec![0usize; d_max + 1];
    let mut tot = 0usize;
    for d in 0..=d_max {
        tot += binom_usize(nb, d) - hf[d];
        pred[d] = tot;
    }
    (pred, hf)
}

pub fn binom_i128(n: usize, k: usize) -> i128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num: i128 = 1;
    for i in 1..=k {
        num = num * (n - k + i) as i128 / i as i128;
    }
    num
}

pub fn binom_usize(n: usize, k: usize) -> usize {
    binom_i128(n, k) as usize
}
