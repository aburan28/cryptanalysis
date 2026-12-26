//! Exact binary Weil-descended S_3 (m = 2) and chained S_4 (m = 3) encoders
//! for both DIMACS CNF (`cadical`/`kissat`) and Boolean ring `msolve 0.11.0`,
//! across all four encoding variants (`direct`, `sym`, `emem`, `sym_emem`),
//! plus planted full-rank linear GF(2) XOR/affine positive controls.

use std::collections::BTreeMap;

use crate::gf2n::{BinCurve, SplitMix64};
use crate::solvers::{CnfBuilder, mobius_anf};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BinaryEncoding {
    Direct,
    Sym,
    EMem,
    SymEMem,
}

impl BinaryEncoding {
    pub fn as_str(&self) -> &'static str {
        match self {
            BinaryEncoding::Direct => "direct",
            BinaryEncoding::Sym => "sym",
            BinaryEncoding::EMem => "emem",
            BinaryEncoding::SymEMem => "sym_emem",
        }
    }

    pub fn all() -> [BinaryEncoding; 4] {
        [
            BinaryEncoding::Direct,
            BinaryEncoding::Sym,
            BinaryEncoding::EMem,
            BinaryEncoding::SymEMem,
        ]
    }

    pub fn has_sym(&self) -> bool {
        matches!(self, BinaryEncoding::Sym | BinaryEncoding::SymEMem)
    }

    pub fn has_emem(&self) -> bool {
        matches!(self, BinaryEncoding::EMem | BinaryEncoding::SymEMem)
    }
}

/// Encoded binary PDP instance ready for `cadical`, `kissat`, and `msolve`.
#[derive(Clone, Debug)]
pub struct BinaryEncodedInstance {
    pub dimacs: String,
    pub cnf_vars: usize,
    pub cnf_clauses: usize,
    pub x_cnf_vars: Vec<Vec<i32>>,
    pub msolve_input: String,
    pub msolve_nvars: usize,
    pub msolve_npolys: usize,
}

/// Extract x_1..x_m values from a SAT model using `x_cnf_vars`.
pub fn extract_x_values(model: &[bool], x_cnf_vars: &[Vec<i32>]) -> Vec<u32> {
    x_cnf_vars
        .iter()
        .map(|bits| {
            let mut val = 0u32;
            for (i, &v) in bits.iter().enumerate() {
                let idx = v as usize;
                if idx < model.len() && model[idx] {
                    val |= 1u32 << i;
                }
            }
            val
        })
        .collect()
}

/// Compute liftable mask on V_l = [0, 2^l): `allowed[x] == curve.is_on_curve_x(x)`.
fn liftable_mask(curve: &BinCurve, l: usize) -> Vec<bool> {
    (0u32..(1u32 << l))
        .map(|x| curve.is_on_curve_x(x))
        .collect()
}

/// Build the exact Boolean ANF polynomial string for `T_E(x) = 0` on l variable indices `var_ids`.
/// `T_E(x) = 1` iff `x` is NOT on curve E.
fn emem_anf_poly(curve: &BinCurve, var_ids: &[usize]) -> String {
    let l = var_ids.len();
    let truth: Vec<u8> = (0u32..(1u32 << l))
        .map(|x| u8::from(!curve.is_on_curve_x(x)))
        .collect();
    let anf = mobius_anf(&truth, l);
    let mut terms = Vec::new();
    for (mask, &c) in anf.iter().enumerate() {
        if c != 0 {
            if mask == 0 {
                terms.push("1".to_string());
            } else {
                let mut factors = Vec::new();
                for (bit, &vid) in var_ids.iter().enumerate() {
                    if ((mask >> bit) & 1) != 0 {
                        factors.push(format!("v{vid}"));
                    }
                }
                terms.push(factors.join("*"));
            }
        }
    }
    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join("+")
    }
}

/// Build exact Boolean polynomial constraints for `a <=_lex b` where `diff = a XOR b`
/// on Boolean variables `a_ids[0..l]` and `d_ids[0..l]` (`d_ids` = `a XOR b`).
/// For each bit k = 0..l-1: `a[k] * d[k] * prod_{j=k+1}^{l-1} (1 + d[j]) = 0`.
fn lex_le_msolve_polys(a_ids: &[usize], d_ids: &[usize]) -> Vec<String> {
    let l = a_ids.len();
    let mut polys = Vec::with_capacity(l);
    for k in 0..l {
        // Expand a[k] * d[k] * prod_{j=k+1}^{l-1} (1 + d[j])
        let hi_len = l - 1 - k;
        let mut terms = Vec::with_capacity(1usize << hi_len);
        for subset in 0usize..(1usize << hi_len) {
            let mut factors = vec![format!("v{}", a_ids[k]), format!("v{}", d_ids[k])];
            for off in 0..hi_len {
                if ((subset >> off) & 1) != 0 {
                    factors.push(format!("v{}", d_ids[k + 1 + off]));
                }
            }
            terms.push(factors.join("*"));
        }
        polys.push(terms.join("+"));
    }
    polys
}

/// Helper for symbolic GF(2^n) polynomial arithmetic over Boolean variables `v0, v1, ...`.
/// Monomials are stored as sorted `Vec<usize>` (square-free because v_i^2 = v_i!).
type BoolPoly = BTreeMap<Vec<usize>, u32>;

fn bp_add(a: &BoolPoly, b: &BoolPoly) -> BoolPoly {
    let mut out = a.clone();
    for (m, &val) in b {
        let e = out.entry(m.clone()).or_insert(0);
        *e ^= val;
        if *e == 0 {
            out.remove(m);
        }
    }
    out
}

fn bp_sq(curve: &BinCurve, a: &BoolPoly) -> BoolPoly {
    let mut out = BTreeMap::new();
    for (m, &val) in a {
        let sq = curve.field.sq(val);
        if sq != 0 {
            out.insert(m.clone(), sq);
        }
    }
    out
}

fn merge_mon(a: &[usize], b: &[usize]) -> Vec<usize> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => {
                out.push(a[i]);
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                out.push(b[j]);
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                out.push(a[i]);
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
    out
}

fn bp_mul(curve: &BinCurve, a: &BoolPoly, b: &BoolPoly) -> BoolPoly {
    let mut out = BTreeMap::new();
    for (ma, &va) in a {
        for (mb, &vb) in b {
            let prod = curve.field.mul(va, vb);
            if prod != 0 {
                let m = merge_mon(ma, mb);
                let e = out.entry(m.clone()).or_insert(0);
                *e ^= prod;
                if *e == 0 {
                    out.remove(&m);
                }
            }
        }
    }
    out
}

fn bp_var_vec(var_ids: &[usize]) -> BoolPoly {
    let mut out = BTreeMap::new();
    for (bit, &vid) in var_ids.iter().enumerate() {
        out.insert(vec![vid], 1u32 << bit);
    }
    out
}

fn bp_const(val: u32) -> BoolPoly {
    let mut out = BTreeMap::new();
    if val != 0 {
        out.insert(Vec::new(), val);
    }
    out
}

fn bp_to_msolve_polys(n: usize, poly: &BoolPoly) -> Vec<String> {
    let mut out = Vec::with_capacity(n);
    for bit in 0..n {
        let mut terms = Vec::new();
        for (m, &val) in poly {
            if ((val >> bit) & 1) != 0 {
                if m.is_empty() {
                    terms.push("1".to_string());
                } else {
                    terms.push(
                        m.iter()
                            .map(|vid| format!("v{vid}"))
                            .collect::<Vec<_>>()
                            .join("*"),
                    );
                }
            }
        }
        out.push(if terms.is_empty() {
            "0".to_string()
        } else {
            terms.join("+")
        });
    }
    out
}

/// Build S_3(U, V, W) = (U^2 + V^2)*W^2 + U*V*W + (U*V)^2 + b as n Boolean equations.
fn s3_bool_polys(curve: &BinCurve, u: &BoolPoly, v: &BoolPoly, w: &BoolPoly) -> Vec<String> {
    let uv = bp_mul(curve, u, v);
    let u2_plus_v2 = bp_add(&bp_sq(curve, u), &bp_sq(curve, v));
    let t1 = bp_mul(curve, &u2_plus_v2, &bp_sq(curve, w));
    let t2 = bp_mul(curve, &uv, w);
    let t3 = bp_sq(curve, &uv);
    let tot = bp_add(&bp_add(&t1, &t2), &bp_add(&t3, &bp_const(curve.b)));
    bp_to_msolve_polys(curve.field.n, &tot)
}

/// Encode binary S_3 (m = 2) for both CNF and msolve under any of the 4 encodings.
pub fn encode_binary_s3(
    curve: &BinCurve,
    l: usize,
    xq: u32,
    enc: BinaryEncoding,
) -> BinaryEncodedInstance {
    let n = curve.field.n;
    let allowed = liftable_mask(curve, l);

    // --- 1. CNF encoding ---
    let mut cnf = CnfBuilder::new();
    let x1 = cnf.new_vec(l);
    let x2 = cnf.new_vec(l);
    if enc.has_emem() {
        cnf.constrain_domain_mask(&x1, &allowed);
        cnf.constrain_domain_mask(&x2, &allowed);
    }
    if enc.has_sym() {
        cnf.constrain_le_lex(&x1, &x2);
    }

    // S_3(x1, x2, xq):
    // In sym mode, compute via explicit elementary symmetric coordinates e1 = x1 + x2 (l bits),
    // e2 = x1 * x2 (min(n, 2l-1) bits), and S_3^sym(e1, e2; xq) = e2^2 + xq*e2 + xq^2*e1^2 + b = 0.
    // In direct mode, compute directly on (x1, x2).
    let xq2 = curve.field.sq(xq);
    if enc.has_sym() {
        let e1 = cnf.new_vec(l);
        for i in 0..l {
            cnf.xor_eq(&[x1[i], x2[i], e1[i]], 0);
        }
        let e2_len = n.min(2 * l - 1);
        let e2 = cnf.new_vec(e2_len);
        let mut p_terms = vec![Vec::new(); n];
        for (i, &x1v) in x1.iter().enumerate() {
            for (j, &x2v) in x2.iter().enumerate() {
                let m = curve.field.mul(1u32 << i, 1u32 << j);
                let g = cnf.and_gate(x1v, x2v);
                for (r, slot) in p_terms.iter_mut().enumerate() {
                    if ((m >> r) & 1) != 0 {
                        slot.push(g);
                    }
                }
            }
        }
        for r in 0..e2_len {
            let mut vs = p_terms[r].clone();
            vs.push(e2[r]);
            cnf.xor_eq(&vs, 0);
        }
        // If 2l-1 > n (only happens if l=6, n=11 where 2*6-1=11==n, so never > n here),
        // e2_len == n captures all reduced coordinates.
        let mut eqs: Vec<(Vec<i32>, u8)> = (0..n)
            .map(|r| (Vec::new(), ((curve.b >> r) & 1) as u8))
            .collect();
        for (i, &e1v) in e1.iter().enumerate() {
            let m = curve.field.mul(curve.field.sq(1u32 << i), xq2);
            for (r, eq) in eqs.iter_mut().enumerate() {
                if ((m >> r) & 1) != 0 {
                    eq.0.push(e1v);
                }
            }
        }
        for (i, &e2v) in e2.iter().enumerate() {
            let m = curve.field.sq(1u32 << i) ^ curve.field.mul(1u32 << i, xq);
            for (r, eq) in eqs.iter_mut().enumerate() {
                if ((m >> r) & 1) != 0 {
                    eq.0.push(e2v);
                }
            }
        }
        for (vs, rhs) in eqs {
            cnf.xor_eq(&vs, rhs);
        }
    } else {
        let mut eqs: Vec<(Vec<i32>, u8)> = (0..n)
            .map(|r| (Vec::new(), ((curve.b >> r) & 1) as u8))
            .collect();
        for i in 0..l {
            let m = curve.field.mul(curve.field.sq(1u32 << i), xq2);
            for (r, eq) in eqs.iter_mut().enumerate() {
                if ((m >> r) & 1) != 0 {
                    eq.0.push(x1[i]);
                    eq.0.push(x2[i]);
                }
            }
        }
        for (i, &x1v) in x1.iter().enumerate() {
            for (j, &x2v) in x2.iter().enumerate() {
                let prod = curve.field.mul(1u32 << i, 1u32 << j);
                let m = curve.field.mul(prod, xq) ^ curve.field.sq(prod);
                let g = cnf.and_gate(x1v, x2v);
                for (r, eq) in eqs.iter_mut().enumerate() {
                    if ((m >> r) & 1) != 0 {
                        eq.0.push(g);
                    }
                }
            }
        }
        for (vs, rhs) in eqs {
            cnf.xor_eq(&vs, rhs);
        }
    }

    // --- 2. msolve GF(2) Boolean ring encoding ---
    let mut ms_polys = Vec::new();
    let ms_nvars: usize;
    if enc.has_sym() {
        // Variables: e1 = v[0..l], x1 = v[l..2l], x2 = v[2l..3l] with x2 = x1 + e1
        ms_nvars = 3 * l;
        let e1_ids: Vec<usize> = (0..l).collect();
        let x1_ids: Vec<usize> = (l..2 * l).collect();
        let x2_ids: Vec<usize> = (2 * l..3 * l).collect();
        let e1_bp = bp_var_vec(&e1_ids);
        let x1_bp = bp_var_vec(&x1_ids);
        let x2_bp = bp_var_vec(&x2_ids);
        // Linear definition: x2 + x1 + e1 = 0
        for i in 0..l {
            ms_polys.push(format!("v{}+v{}+v{}", x2_ids[i], x1_ids[i], e1_ids[i]));
        }
        // S_3^sym(e1, e2; xq) with e2 = x1 * x2
        let e2_bp = bp_mul(curve, &x1_bp, &x2_bp);
        let t1 = bp_mul(curve, &bp_sq(curve, &e1_bp), &bp_const(xq2));
        let t2 = bp_mul(curve, &e2_bp, &bp_const(xq));
        let t3 = bp_sq(curve, &e2_bp);
        let tot = bp_add(&bp_add(&t1, &t2), &bp_add(&t3, &bp_const(curve.b)));
        ms_polys.extend(bp_to_msolve_polys(n, &tot));
        // Exact S_2 symmetry breaking: x1 <=_lex x2 (diff = e1)
        ms_polys.extend(lex_le_msolve_polys(&x1_ids, &e1_ids));
        if enc.has_emem() {
            ms_polys.push(emem_anf_poly(curve, &x1_ids));
            ms_polys.push(emem_anf_poly(curve, &x2_ids));
        }
    } else {
        ms_nvars = 2 * l;
        let x1_ids: Vec<usize> = (0..l).collect();
        let x2_ids: Vec<usize> = (l..2 * l).collect();
        let u_bp = bp_var_vec(&x1_ids);
        let v_bp = bp_var_vec(&x2_ids);
        ms_polys.extend(s3_bool_polys(curve, &u_bp, &v_bp, &bp_const(xq)));
        if enc.has_emem() {
            ms_polys.push(emem_anf_poly(curve, &x1_ids));
            ms_polys.push(emem_anf_poly(curve, &x2_ids));
        }
    }

    let ms_vars_line = (0..ms_nvars)
        .map(|i| format!("v{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let msolve_npolys = ms_polys.len();
    let msolve_input = format!("{ms_vars_line}\nboolean\n{}\n", ms_polys.join(",\n"));

    BinaryEncodedInstance {
        dimacs: cnf.to_dimacs(),
        cnf_vars: cnf.num_vars(),
        cnf_clauses: cnf.num_clauses(),
        x_cnf_vars: vec![x1, x2],
        msolve_input,
        msolve_nvars: ms_nvars,
        msolve_npolys,
    }
}

/// Encode binary chained S_4 (m = 3): S_3(x1, x2, z) = 0, S_3(z, x3, xq) = 0
/// for both CNF and msolve under all 4 encoding variants (`direct`, `sym`, `emem`, `sym_emem`).
pub fn encode_binary_s4(
    curve: &BinCurve,
    l: usize,
    xq: u32,
    enc: BinaryEncoding,
) -> BinaryEncodedInstance {
    let n = curve.field.n;
    let allowed = liftable_mask(curve, l);

    // --- 1. Compact 4-XOR CNF encoding ---
    let mut cnf = CnfBuilder::new();
    let x1 = cnf.new_vec(l);
    let x2 = cnf.new_vec(l);
    let x3 = cnf.new_vec(l);
    let z = cnf.new_vec(n);

    if enc.has_emem() {
        cnf.constrain_domain_mask(&x1, &allowed);
        cnf.constrain_domain_mask(&x2, &allowed);
        cnf.constrain_domain_mask(&x3, &allowed);
    }
    if enc.has_sym() {
        cnf.constrain_le_lex(&x1, &x2);
        cnf.constrain_le_lex(&x2, &x3);
    }

    // s12 = x1 + x2 (l bits)
    let s12 = cnf.new_vec(l);
    for i in 0..l {
        cnf.xor_eq(&[x1[i], x2[i], s12[i]], 0);
    }

    // In sym mode, explicitly expose e1 = x1 + x2 + x3 = s12 + x3 (l bits)
    if enc.has_sym() {
        let e1 = cnf.new_vec(l);
        for i in 0..l {
            cnf.xor_eq(&[s12[i], x3[i], e1[i]], 0);
        }
    }

    // p12 = x1 * x2 (min(n, 2l-1) bits; for l <= 5 and n >= 11, 2l-1 <= 9 < n)
    let p_len = n.min(2 * l - 1);
    let p12 = cnf.new_vec(p_len);
    let mut p_terms = vec![Vec::new(); n];
    for (i, &x1v) in x1.iter().enumerate() {
        for (j, &x2v) in x2.iter().enumerate() {
            let m = curve.field.mul(1u32 << i, 1u32 << j);
            let g = cnf.and_gate(x1v, x2v);
            for (r, slot) in p_terms.iter_mut().enumerate() {
                if ((m >> r) & 1) != 0 {
                    slot.push(g);
                }
            }
        }
    }
    for r in 0..p_len {
        let mut vs = p_terms[r].clone();
        vs.push(p12[r]);
        cnf.xor_eq(&vs, 0);
    }

    // Eq 1: (s12 * z)^2 + p12 * z + p12^2 + b = 0
    let mut eq1: Vec<(Vec<i32>, u8)> = (0..n)
        .map(|r| (Vec::new(), ((curve.b >> r) & 1) as u8))
        .collect();
    for (i, &sv) in s12.iter().enumerate() {
        for (j, &zv) in z.iter().enumerate() {
            let m = curve.field.sq(curve.field.mul(1u32 << i, 1u32 << j));
            let g = cnf.and_gate(sv, zv);
            for (r, eq) in eq1.iter_mut().enumerate() {
                if ((m >> r) & 1) != 0 {
                    eq.0.push(g);
                }
            }
        }
    }
    for (i, &pv) in p12.iter().enumerate() {
        for (j, &zv) in z.iter().enumerate() {
            let m = curve.field.mul(1u32 << i, 1u32 << j);
            let g = cnf.and_gate(pv, zv);
            for (r, eq) in eq1.iter_mut().enumerate() {
                if ((m >> r) & 1) != 0 {
                    eq.0.push(g);
                }
            }
        }
    }
    for (i, &pv) in p12.iter().enumerate() {
        let m = curve.field.sq(1u32 << i);
        for (r, eq) in eq1.iter_mut().enumerate() {
            if ((m >> r) & 1) != 0 {
                eq.0.push(pv);
            }
        }
    }
    for (vs, rhs) in eq1 {
        cnf.xor_eq(&vs, rhs);
    }

    // Eq 2: S_3(z, x3, xq) = (z^2 + x3^2)*xq^2 + (z*x3)*xq + (z*x3)^2 + b = 0
    let xq2 = curve.field.sq(xq);
    let mut eq2: Vec<(Vec<i32>, u8)> = (0..n)
        .map(|r| (Vec::new(), ((curve.b >> r) & 1) as u8))
        .collect();
    for (i, &zv) in z.iter().enumerate() {
        let m = curve.field.mul(curve.field.sq(1u32 << i), xq2);
        for (r, eq) in eq2.iter_mut().enumerate() {
            if ((m >> r) & 1) != 0 {
                eq.0.push(zv);
            }
        }
    }
    for (i, &xv) in x3.iter().enumerate() {
        let m = curve.field.mul(curve.field.sq(1u32 << i), xq2);
        for (r, eq) in eq2.iter_mut().enumerate() {
            if ((m >> r) & 1) != 0 {
                eq.0.push(xv);
            }
        }
    }
    for (i, &zv) in z.iter().enumerate() {
        for (j, &xv) in x3.iter().enumerate() {
            let zw = curve.field.mul(1u32 << i, 1u32 << j);
            let m = curve.field.mul(zw, xq) ^ curve.field.sq(zw);
            let g = cnf.and_gate(zv, xv);
            for (r, eq) in eq2.iter_mut().enumerate() {
                if ((m >> r) & 1) != 0 {
                    eq.0.push(g);
                }
            }
        }
    }
    for (vs, rhs) in eq2 {
        cnf.xor_eq(&vs, rhs);
    }

    // --- 2. msolve GF(2) Boolean ring encoding ---
    let mut ms_polys = Vec::new();
    let ms_nvars: usize;
    if enc.has_sym() {
        // Variables:
        // x1 = [0..l], x2 = [l..2l], x3 = [2l..3l], z = [3l..3l+n],
        // s12 = [3l+n..4l+n] (= x1 + x2), d23 = [4l+n..5l+n] (= x2 + x3), e1 = [5l+n..6l+n] (= x1 + x2 + x3)
        ms_nvars = 6 * l + n;
        let x1_ids: Vec<usize> = (0..l).collect();
        let x2_ids: Vec<usize> = (l..2 * l).collect();
        let x3_ids: Vec<usize> = (2 * l..3 * l).collect();
        let z_ids: Vec<usize> = (3 * l..3 * l + n).collect();
        let s12_ids: Vec<usize> = (3 * l + n..4 * l + n).collect();
        let d23_ids: Vec<usize> = (4 * l + n..5 * l + n).collect();
        let e1_ids: Vec<usize> = (5 * l + n..6 * l + n).collect();

        for i in 0..l {
            ms_polys.push(format!("v{}+v{}+v{}", s12_ids[i], x1_ids[i], x2_ids[i]));
            ms_polys.push(format!("v{}+v{}+v{}", d23_ids[i], x2_ids[i], x3_ids[i]));
            ms_polys.push(format!("v{}+v{}+v{}", e1_ids[i], s12_ids[i], x3_ids[i]));
        }

        let x1_bp = bp_var_vec(&x1_ids);
        let x2_bp = bp_var_vec(&x2_ids);
        let x3_bp = bp_var_vec(&x3_ids);
        let z_bp = bp_var_vec(&z_ids);
        ms_polys.extend(s3_bool_polys(curve, &x1_bp, &x2_bp, &z_bp));
        ms_polys.extend(s3_bool_polys(curve, &z_bp, &x3_bp, &bp_const(xq)));
        // Exact S_3 symmetry breaking: x1 <=_lex x2 and x2 <=_lex x3
        ms_polys.extend(lex_le_msolve_polys(&x1_ids, &s12_ids));
        ms_polys.extend(lex_le_msolve_polys(&x2_ids, &d23_ids));
        if enc.has_emem() {
            ms_polys.push(emem_anf_poly(curve, &x1_ids));
            ms_polys.push(emem_anf_poly(curve, &x2_ids));
            ms_polys.push(emem_anf_poly(curve, &x3_ids));
        }
    } else {
        ms_nvars = 3 * l + n;
        let x1_ids: Vec<usize> = (0..l).collect();
        let x2_ids: Vec<usize> = (l..2 * l).collect();
        let x3_ids: Vec<usize> = (2 * l..3 * l).collect();
        let z_ids: Vec<usize> = (3 * l..3 * l + n).collect();
        let x1_bp = bp_var_vec(&x1_ids);
        let x2_bp = bp_var_vec(&x2_ids);
        let x3_bp = bp_var_vec(&x3_ids);
        let z_bp = bp_var_vec(&z_ids);
        ms_polys.extend(s3_bool_polys(curve, &x1_bp, &x2_bp, &z_bp));
        ms_polys.extend(s3_bool_polys(curve, &z_bp, &x3_bp, &bp_const(xq)));
        if enc.has_emem() {
            ms_polys.push(emem_anf_poly(curve, &x1_ids));
            ms_polys.push(emem_anf_poly(curve, &x2_ids));
            ms_polys.push(emem_anf_poly(curve, &x3_ids));
        }
    }

    let ms_vars_line = (0..ms_nvars)
        .map(|i| format!("v{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let msolve_npolys = ms_polys.len();
    let msolve_input = format!("{ms_vars_line}\nboolean\n{}\n", ms_polys.join(",\n"));

    BinaryEncodedInstance {
        dimacs: cnf.to_dimacs(),
        cnf_vars: cnf.num_vars(),
        cnf_clauses: cnf.num_clauses(),
        x_cnf_vars: vec![x1, x2, x3],
        msolve_input,
        msolve_nvars: ms_nvars,
        msolve_npolys,
    }
}

/// Generate a planted full-rank linear GF(2) XOR/affine system of dimension k for Control 1A.
/// Returns `(msolve_input, planted_bits)`.
pub fn generate_planted_linear_xor(k: usize, rng: &mut SplitMix64) -> (String, Vec<u8>) {
    let planted: Vec<u8> = (0..k).map(|_| (rng.next_u64() & 1) as u8).collect();
    // Build an invertible k x k GF(2) matrix A = L * U with unit diagonal.
    let mut mat = vec![vec![0u8; k]; k];
    for (i, row) in mat.iter_mut().enumerate() {
        row[i] = 1;
        for cell in row.iter_mut().skip(i + 1) {
            *cell = (rng.next_u64() & 1) as u8;
        }
    }
    // Apply random row additions from top to bottom (preserves det = 1 mod 2).
    for i in (0..k).rev() {
        for j in 0..i {
            if (rng.next_u64() & 1) != 0 {
                let row_j = mat[j].clone();
                for c in 0..k {
                    mat[i][c] ^= row_j[c];
                }
            }
        }
    }
    let vars_line = (0..k).map(|i| format!("v{i}")).collect::<Vec<_>>().join(",");
    let mut polys = Vec::with_capacity(k);
    for row in &mat {
        let mut rhs = 0u8;
        let mut terms = Vec::new();
        for (c, &bit) in row.iter().enumerate() {
            if bit != 0 {
                rhs ^= planted[c];
                terms.push(format!("v{c}"));
            }
        }
        if rhs != 0 {
            terms.push("1".to_string());
        }
        polys.push(terms.join("+"));
    }
    let msolve_input = format!("{vars_line}\n2\n{}\n", polys.join(",\n"));
    (msolve_input, planted)
}
