//! Panel 3: Live `msolve 0.11.0` F4 jet-lifted `S_3^{(E_eps)} mod eps^2` vs direct `E(F_p)` `S_3`.

use crate::{
    find_prime_order_curve_for_p, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, FpCurve, FpPoint,
    Jet, JetCurve, JetProj, SplitMix64,
};
use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

#[derive(Clone, Debug)]
pub struct MPoly4 {
    pub p: u64,
    pub terms: BTreeMap<[u8; 4], u64>,
}

impl MPoly4 {
    pub fn zero(p: u64) -> Self {
        Self {
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(p: u64, v: u64) -> Self {
        let mut m = Self::zero(p);
        let v = v % p;
        if v != 0 {
            m.terms.insert([0, 0, 0, 0], v);
        }
        m
    }

    pub fn var(p: u64, idx: usize) -> Self {
        let mut m = Self::zero(p);
        let mut exp = [0u8; 4];
        exp[idx] = 1;
        m.terms.insert(exp, 1);
        m
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let mut out = self.clone();
        for (&k, &v) in &rhs.terms {
            let cur = out.terms.get(&k).copied().unwrap_or(0);
            let nv = mod_add(cur, v, self.p);
            if nv == 0 {
                out.terms.remove(&k);
            } else {
                out.terms.insert(k, nv);
            }
        }
        out
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        let mut out = self.clone();
        for (&k, &v) in &rhs.terms {
            let cur = out.terms.get(&k).copied().unwrap_or(0);
            let nv = mod_sub(cur, v, self.p);
            if nv == 0 {
                out.terms.remove(&k);
            } else {
                out.terms.insert(k, nv);
            }
        }
        out
    }

    pub fn scale(&self, c: u64) -> Self {
        let c = c % self.p;
        if c == 0 {
            return Self::zero(self.p);
        }
        let mut out = Self::zero(self.p);
        for (&k, &v) in &self.terms {
            let nv = mod_mul(v, c, self.p);
            if nv != 0 {
                out.terms.insert(k, nv);
            }
        }
        out
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let mut out = Self::zero(self.p);
        for (&k1, &v1) in &self.terms {
            for (&k2, &v2) in &rhs.terms {
                let k = [k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3]];
                let cur = out.terms.get(&k).copied().unwrap_or(0);
                let nv = mod_add(cur, mod_mul(v1, v2, self.p), self.p);
                if nv == 0 {
                    out.terms.remove(&k);
                } else {
                    out.terms.insert(k, nv);
                }
            }
        }
        out
    }

    pub fn eval(&self, vals: [u64; 4]) -> u64 {
        let mut acc = 0u64;
        for (&k, &coeff) in &self.terms {
            let mut term = coeff;
            for (v, &e) in vals.iter().zip(k.iter()) {
                for _ in 0..e {
                    term = mod_mul(term, *v, self.p);
                }
            }
            acc = mod_add(acc, term, self.p);
        }
        acc
    }

    pub fn to_msolve_string(&self, var_names: &[&str]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut entries: Vec<([u8; 4], u64)> = self.terms.iter().map(|(&k, &v)| (k, v)).collect();
        entries.sort_by(|a, b| {
            let da: u16 = a.0.iter().map(|&e| u16::from(e)).sum();
            let db: u16 = b.0.iter().map(|&e| u16::from(e)).sum();
            db.cmp(&da).then_with(|| b.0.cmp(&a.0))
        });
        let mut parts = Vec::with_capacity(entries.len());
        for (k, v) in entries {
            let mut factors = Vec::new();
            for (i, &name) in var_names.iter().enumerate() {
                if k[i] == 1 {
                    factors.push(name.to_string());
                } else if k[i] > 1 {
                    factors.push(format!("{name}^{}", k[i]));
                }
            }
            if factors.is_empty() {
                parts.push(v.to_string());
            } else if v == 1 {
                parts.push(factors.join("*"));
            } else {
                parts.push(format!("{v}*{}", factors.join("*")));
            }
        }
        parts.join(" + ")
    }
}

pub fn poly_from_roots(roots: &[u64], var_idx: usize, p: u64) -> MPoly4 {
    let v = MPoly4::var(p, var_idx);
    let mut acc = MPoly4::constant(p, 1);
    for &r in roots {
        acc = acc.mul(&v.sub(&MPoly4::constant(p, r)));
    }
    acc
}

pub fn lagrange_interp_poly(xs: &[u64], ys: &[u64], var_idx: usize, p: u64) -> MPoly4 {
    let v = MPoly4::var(p, var_idx);
    let mut acc = MPoly4::zero(p);
    for i in 0..xs.len() {
        let mut num = MPoly4::constant(p, 1);
        let mut den = 1u64;
        for j in 0..xs.len() {
            if i == j {
                continue;
            }
            den = mod_mul(den, mod_sub(xs[i], xs[j], p), p);
            num = num.mul(&v.sub(&MPoly4::constant(p, xs[j])));
        }
        let fac = mod_mul(ys[i], mod_inv(den, p), p);
        acc = acc.add(&num.scale(fac));
    }
    acc
}

/// Build `(S_3^0, S_3^1)` for `S_3^{(E_eps)}(x1 + eps u1, x2 + eps u2, xQ + eps uQ) == 0 mod eps^2`
/// with variables `(x1=0, x2=1, u1=2, u2=3)`.
pub fn build_s3_jet_polys(
    p: u64,
    a0: u64,
    b0: u64,
    a1: u64,
    b1: u64,
    x_q: u64,
    u_q: u64,
) -> (MPoly4, MPoly4) {
    let x1 = MPoly4::var(p, 0);
    let x2 = MPoly4::var(p, 1);
    let u1 = MPoly4::var(p, 2);
    let u2 = MPoly4::var(p, 3);
    let c = |v: u64| MPoly4::constant(p, v);

    let dx = x1.sub(&x2);
    let dx2 = dx.mul(&dx);
    let s12 = x1.add(&x2);
    let p12 = x1.mul(&x2);
    let xq2 = mod_mul(x_q, x_q, p);

    // S_3^0 = (x1 - x2)^2 * xQ^2 - 2*((x1+x2)*(x1*x2 + A0) + 2*B0)*xQ + (x1*x2 - A0)^2 - 4*B0*(x1+x2)
    let p12_plus_a = p12.add(&c(a0));
    let p12_minus_a = p12.sub(&c(a0));
    let s3_0 = dx2
        .scale(xq2)
        .sub(&s12.mul(&p12_plus_a).add(&c(mod_mul(2, b0, p))).scale(mod_mul(2, x_q, p)))
        .add(&p12_minus_a.mul(&p12_minus_a))
        .sub(&s12.scale(mod_mul(4, b0, p)));

    // Partial derivatives of S_3(x1, x2, x3; A, B):
    let d_x1 = dx
        .scale(mod_mul(2, xq2, p))
        .sub(&p12_plus_a.add(&s12.mul(&x2)).scale(mod_mul(2, x_q, p)))
        .add(&p12_minus_a.mul(&x2).scale(2))
        .sub(&c(mod_mul(4, b0, p)));

    let d_x2 = dx
        .scale(mod_neg(mod_mul(2, xq2, p), p))
        .sub(&p12_plus_a.add(&s12.mul(&x1)).scale(mod_mul(2, x_q, p)))
        .add(&p12_minus_a.mul(&x1).scale(2))
        .sub(&c(mod_mul(4, b0, p)));

    let d_x3 = dx2
        .scale(mod_mul(2, x_q, p))
        .sub(&s12.mul(&p12_plus_a).add(&c(mod_mul(2, b0, p))).scale(2));

    let d_a = s12
        .scale(mod_neg(mod_mul(2, x_q, p), p))
        .sub(&p12_minus_a.scale(2));

    let d_b = c(mod_neg(mod_mul(4, x_q, p), p)).sub(&s12.scale(4));

    let s3_1 = d_x1
        .mul(&u1)
        .add(&d_x2.mul(&u2))
        .add(&d_x3.scale(u_q))
        .add(&d_a.scale(a1))
        .add(&d_b.scale(b1));

    (s3_0, s3_1)
}

#[derive(Clone, Debug)]
pub struct MsolveTelemetry {
    pub sat: bool,
    pub quotient_dim: i64,
    pub d_solv: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: usize,
    pub total_cells: usize,
    pub f4_rounds: usize,
}

pub fn run_msolve_fp(var_names: &[&str], p: u64, polys: &[MPoly4], tag: &str) -> MsolveTelemetry {
    let mut content = String::new();
    content.push_str(&var_names.join(", "));
    content.push('\n');
    content.push_str(&p.to_string());
    content.push('\n');
    for (idx, poly) in polys.iter().enumerate() {
        content.push_str(&poly.to_msolve_string(var_names));
        if idx + 1 < polys.len() {
            content.push_str(",\n");
        } else {
            content.push('\n');
        }
    }
    let tmp_path = format!("/tmp/msolve_pjks_{}_{}.ms", std::process::id(), tag);
    fs::write(&tmp_path, &content).expect("write msolve file");
    let output = Command::new("msolve")
        .args(["-v", "2", "-t", "1", "-f", &tmp_path])
        .output()
        .expect("execute msolve 0.11.0");
    let _ = fs::remove_file(&tmp_path);
    assert!(
        output.status.success(),
        "msolve failed on {tag}: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    let trimmed = stdout.trim();
    let (sat, quotient_dim) = if trimmed.starts_with("[-1]") {
        (false, 0i64)
    } else if trimmed.starts_with("[0,") {
        let parts: Vec<&str> = trimmed
            .trim_start_matches("[0,")
            .trim()
            .trim_start_matches('[')
            .split(',')
            .collect();
        let qdim = parts
            .get(2)
            .and_then(|s| s.trim().parse::<i64>().ok())
            .unwrap_or(-1);
        (qdim > 0, qdim)
    } else {
        (true, -1)
    };

    let mut d_solv = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut peak_cells = 0usize;
    let mut total_cells = 0usize;
    let mut f4_rounds = 0usize;
    for line in stderr.lines() {
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let (Ok(deg), Ok(r), Ok(c)) = (
                toks[0].parse::<usize>(),
                toks[3].parse::<usize>(),
                toks[5].parse::<usize>(),
            ) {
                f4_rounds += 1;
                d_solv = d_solv.max(deg);
                let cells = r * c;
                total_cells += cells;
                if cells > peak_cells {
                    peak_cells = cells;
                    peak_rows = r;
                    peak_cols = c;
                }
            }
        }
    }

    MsolveTelemetry {
        sat,
        quotient_dim,
        d_solv,
        peak_rows,
        peak_cols,
        peak_cells,
        total_cells,
        f4_rounds,
    }
}

#[derive(Clone, Debug)]
pub struct Panel3Cell {
    pub p: u64,
    pub order: u64,
    pub fb_size: usize,
    pub target_idx: usize,
    pub planted_hit: bool,
    pub brute_s3_0_roots: usize,
    pub brute_s3_jet_roots: usize,
    pub direct: MsolveTelemetry,
    pub jet_lagrange: MsolveTelemetry,
    pub jet_product: MsolveTelemetry,
    pub parity_exact: bool,
    pub peak_blowup_lagrange: f64,
    pub peak_blowup_product: f64,
    pub total_blowup_lagrange: f64,
    pub total_blowup_product: f64,
}

pub fn run_panel3_msolve(rng: &mut SplitMix64) -> Vec<Panel3Cell> {
    let primes = [103u64, 307u64, 1009u64];
    let fb_sizes = [4usize, 6usize, 8usize];
    let mut rows = Vec::new();

    for &p in &primes {
        let curve: FpCurve = find_prime_order_curve_for_p(p, rng);
        // Choose non-trivial Kodaira-Spencer deformation
        let mut a1 = 1u64;
        let b1 = 2u64;
        let mut jcurve = JetCurve::<2> {
            p,
            order: curve.order,
            a: Jet::from_coeffs([curve.a, a1], p),
            b: Jet::from_coeffs([curve.b, b1], p),
        };
        while jcurve.ks_invariant() == 0 {
            a1 = (a1 + 1) % p;
            jcurve.a = Jet::from_coeffs([curve.a, a1], p);
        }

        // Gather first 12 distinct-x canonical points with unique x_1 values for clean factor bases
        let mut pts = Vec::new();
        let mut spts: Vec<JetProj<2>> = Vec::new();
        let mut dummy = 0u64;
        for x in 1..p {
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(curve.a, x, p), p),
                curve.b,
                p,
            );
            if let Some(y) = crate::mod_sqrt(rhs, p) {
                if y != 0 {
                    let yc = y.min(p - y);
                    let lift = jcurve.lift_affine(x, yc, [0, 0]);
                    let sec = jcurve.sz_section_m2(lift, &mut dummy);
                    pts.push(FpPoint::Aff(x, yc));
                    spts.push(sec);
                    if pts.len() >= 16 {
                        break;
                    }
                }
            }
        }

        for &l in &fb_sizes {
            let xs: Vec<u64> = spts[..l].iter().map(|s| s.x.c[0]).collect();
            let us: Vec<u64> = spts[..l].iter().map(|s| s.x.c[1]).collect();

            // Target 0: planted m=2 hit Q = R_0 + R_1
            // Target 1: planted distinct hit Q = R_1 + R_2 (or R_0 + R_{l-1})
            let targets: [(bool, JetProj<2>); 2] = [
                (true, jcurve.normalize(jcurve.add(spts[0], spts[1], &mut dummy))),
                (
                    true,
                    jcurve.normalize(jcurve.add(spts[1], spts[l - 1], &mut dummy)),
                ),
            ];

            for (t_idx, &(planted, sq)) in targets.iter().enumerate() {
                let x_q = sq.x.c[0];
                let u_q = sq.x.c[1];
                let (s3_0, s3_1) = build_s3_jet_polys(p, curve.a, curve.b, a1, b1, x_q, u_q);

                // Exhaustive brute-force check over B x B
                let mut brute_0 = 0usize;
                let mut brute_jet = 0usize;
                for i in 0..l {
                    for j in 0..l {
                        let v0 = s3_0.eval([xs[i], xs[j], us[i], us[j]]);
                        if v0 == 0 {
                            brute_0 += 1;
                            let v1 = s3_1.eval([xs[i], xs[j], us[i], us[j]]);
                            if v1 == 0 {
                                brute_jet += 1;
                            }
                        }
                    }
                }
                assert_eq!(brute_0, brute_jet, "exact S_3^0 vs S_3^jet parity on B x B");

                let fb1 = poly_from_roots(&xs, 0, p);
                let fb2 = poly_from_roots(&xs, 1, p);
                let u1 = MPoly4::var(p, 2);
                let u2 = MPoly4::var(p, 3);
                let lu1 = u1.sub(&lagrange_interp_poly(&xs, &us, 0, p));
                let lu2 = u2.sub(&lagrange_interp_poly(&xs, &us, 1, p));
                let mut us_uniq = us.clone();
                us_uniq.sort_unstable();
                us_uniq.dedup();
                let gu1 = poly_from_roots(&us_uniq, 2, p);
                let gu2 = poly_from_roots(&us_uniq, 3, p);

                let tag_base = format!("p{p}_l{l}_t{t_idx}");
                let direct = run_msolve_fp(
                    &["x1", "x2"],
                    p,
                    &[s3_0.clone(), fb1.clone(), fb2.clone()],
                    &format!("{tag_base}_dir"),
                );
                let jet_lagrange = run_msolve_fp(
                    &["x1", "x2", "u1", "u2"],
                    p,
                    &[
                        s3_0.clone(),
                        s3_1.clone(),
                        fb1.clone(),
                        fb2.clone(),
                        lu1,
                        lu2,
                    ],
                    &format!("{tag_base}_jlag"),
                );
                let jet_product = run_msolve_fp(
                    &["x1", "x2", "u1", "u2"],
                    p,
                    &[s3_0, s3_1, fb1, fb2, gu1, gu2],
                    &format!("{tag_base}_jprod"),
                );

                // Notice: when distinct roots have multiplicity 1, qdim == brute_0;
                // exact parity checks BOTH direct.qdim == jet_lagrange.qdim AND brute_0 == brute_jet!
                let parity_exact = direct.quotient_dim == jet_lagrange.quotient_dim
                    && brute_0 == brute_jet
                    && direct.sat == jet_lagrange.sat;
                let peak_blowup_lagrange =
                    (jet_lagrange.peak_cells as f64) / (direct.peak_cells.max(1) as f64);
                let peak_blowup_product =
                    (jet_product.peak_cells as f64) / (direct.peak_cells.max(1) as f64);
                let total_blowup_lagrange =
                    (jet_lagrange.total_cells as f64) / (direct.total_cells.max(1) as f64);
                let total_blowup_product =
                    (jet_product.total_cells as f64) / (direct.total_cells.max(1) as f64);

                rows.push(Panel3Cell {
                    p,
                    order: curve.order,
                    fb_size: l,
                    target_idx: t_idx,
                    planted_hit: planted,
                    brute_s3_0_roots: brute_0,
                    brute_s3_jet_roots: brute_jet,
                    direct,
                    jet_lagrange,
                    jet_product,
                    parity_exact,
                    peak_blowup_lagrange,
                    peak_blowup_product,
                    total_blowup_lagrange,
                    total_blowup_product,
                });
            }
        }
    }
    rows
}
