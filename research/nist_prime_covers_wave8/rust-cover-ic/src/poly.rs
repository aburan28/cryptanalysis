//! Exact univariate polynomial arithmetic over F_p[X] with full OpCounter charging.

use crate::field::*;

fn trim(v: &mut Vec<u64>) {
    while v.len() > 1 && *v.last().unwrap() == 0 {
        v.pop();
    }
}

pub fn poly_eval(a: &[u64], x: u64, p: u64, oc: &mut OpCounter) -> u64 {
    let mut r = 0u64;
    for &c in a.iter().rev() {
        r = add_mod(mul_mod(r, x, p, oc), c, p, oc);
    }
    r
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, oc: &mut OpCounter) -> Vec<u64> {
    let mut res = vec![0u64; a.len() + b.len() - 1];
    for (i, &ca) in a.iter().enumerate() {
        if ca == 0 { continue; }
        for (j, &cb) in b.iter().enumerate() {
            let prod = mul_mod(ca, cb, p, oc);
            res[i + j] = add_mod(res[i + j], prod, p, oc);
        }
    }
    trim(&mut res);
    res
}

pub fn poly_divmod(a_in: &[u64], b_in: &[u64], p: u64, oc: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let mut a = a_in.to_vec();
    let mut b = b_in.to_vec();
    trim(&mut a);
    trim(&mut b);
    if a.len() < b.len() {
        return (vec![0], a);
    }
    let inv_lc = inv_mod(*b.last().unwrap(), p, oc);
    let deg_b = b.len() - 1;
    let mut q = vec![0u64; a.len() - deg_b];
    for i in (deg_b..a.len()).rev() {
        let ai = a[i];
        if ai == 0 { continue; }
        let coef = mul_mod(ai, inv_lc, p, oc);
        q[i - deg_b] = coef;
        for j in 0..=deg_b {
            let prod = mul_mod(coef, b[j], p, oc);
            a[i - deg_b + j] = sub_mod(a[i - deg_b + j], prod, p, oc);
        }
    }
    trim(&mut a);
    trim(&mut q);
    (q, a)
}

pub fn poly_extgcd(a: &[u64], b: &[u64], p: u64, oc: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let (mut old_r, mut r) = (a.to_vec(), b.to_vec());
    let (mut old_s, mut s) = (vec![1u64], vec![0u64]);
    trim(&mut old_r);
    trim(&mut r);
    while !(r.len() == 1 && r[0] == 0) {
        let (q, rem) = poly_divmod(&old_r, &r, p, oc);
        old_r = r;
        r = rem;
        let qs = poly_mul(&q, &s, p, oc);
        let mx = old_s.len().max(qs.len());
        let mut ns = vec![0u64; mx];
        for i in 0..mx {
            let v1 = if i < old_s.len() { old_s[i] } else { 0 };
            let v2 = if i < qs.len() { qs[i] } else { 0 };
            ns[i] = sub_mod(v1, v2, p, oc);
        }
        trim(&mut ns);
        old_s = s;
        s = ns;
    }
    let inv = inv_mod(*old_r.last().unwrap(), p, oc);
    for c in &mut old_r { *c = mul_mod(*c, inv, p, oc); }
    for c in &mut old_s { *c = mul_mod(*c, inv, p, oc); }
    (old_r, old_s)
}
