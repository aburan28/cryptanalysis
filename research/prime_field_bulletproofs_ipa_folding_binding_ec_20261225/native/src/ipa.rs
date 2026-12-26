use crate::ec::{mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Curve, Point};
use crate::prng::FsTranscript;

#[derive(Clone, Debug)]
pub struct IpaBasis {
    pub g: Vec<Point>,
    pub h: Vec<Point>,
    pub u: Point,
}

#[derive(Clone, Debug)]
pub struct IpaProof {
    pub l_vec: Vec<Point>,
    pub r_vec: Vec<Point>,
    pub a0: u64,
    pub b0: u64,
}

#[derive(Clone, Debug)]
pub struct IpaTranscriptObs {
    pub x_l0: u64,
    pub x_r0: u64,
    pub chal_x0: u64,
    pub a0: u64,
    pub x_g_final: u64,
}

#[inline]
pub fn inner_product_mod(a: &[u64], b: &[u64], order: u64) -> u64 {
    debug_assert_eq!(a.len(), b.len());
    let mut acc = 0u64;
    for (&ai, &bi) in a.iter().zip(b.iter()) {
        acc = mod_add(acc, mod_mul(ai, bi, order), order);
    }
    acc
}

pub fn pedersen_commit(curve: &Curve, basis: &IpaBasis, a: &[u64], b: &[u64]) -> Point {
    let cg = curve.msm(a, &basis.g);
    let ch = curve.msm(b, &basis.h);
    curve.add(cg, ch)
}

fn init_ipa_transcript_domain(
    curve: &Curve,
    commit_c: Point,
    claimed_c: u64,
    n: usize,
    domain: u64,
) -> FsTranscript {
    let mut tr = FsTranscript::new(0x4255_4c4c_4554_4950 ^ domain); // "BULLETIP"
    tr.absorb_u64(curve.p);
    tr.absorb_u64(curve.a);
    tr.absorb_u64(curve.b);
    tr.absorb_u64(curve.order);
    tr.absorb_u64(n as u64);
    commit_c.absorb_into(&mut tr);
    tr.absorb_u64(claimed_c % curve.order);
    tr
}

/// Complete live recursive Bulletproofs Inner-Product Argument (IPA) prover with domain separation.
pub fn ipa_prove_with_domain(
    curve: &Curve,
    basis: &IpaBasis,
    a_init: &[u64],
    b_init: &[u64],
    claimed_c: u64,
    domain: u64,
) -> (Point, IpaProof, IpaTranscriptObs) {
    let n = a_init.len();
    debug_assert!(n.is_power_of_two() && n >= 2);
    debug_assert_eq!(b_init.len(), n);
    debug_assert_eq!(basis.g.len(), n);
    debug_assert_eq!(basis.h.len(), n);

    let ord = curve.order;
    let commit_c = pedersen_commit(curve, basis, a_init, b_init);
    let mut tr = init_ipa_transcript_domain(curve, commit_c, claimed_c, n, domain);

    let mut a = a_init.to_vec();
    let mut b = b_init.to_vec();
    let mut g = basis.g.clone();
    let mut h = basis.h.clone();

    let rounds = n.trailing_zeros() as usize;
    let mut l_vec = Vec::with_capacity(rounds);
    let mut r_vec = Vec::with_capacity(rounds);
    let mut chal_x0 = 0u64;

    for round in 0..rounds {
        let m = a.len() / 2;
        let (a_l, a_r) = a.split_at(m);
        let (b_l, b_r) = b.split_at(m);
        let (g_l, g_r) = g.split_at(m);
        let (h_l, h_r) = h.split_at(m);

        let c_l = inner_product_mod(a_l, b_r, ord);
        let c_r = inner_product_mod(a_r, b_l, ord);

        let l_pt = {
            let mut acc = curve.mul_jac(basis.u, c_l);
            for (&s, &pt) in a_l.iter().zip(g_r.iter()) {
                acc = curve.jac_add(acc, curve.mul_jac(pt, s % ord));
            }
            for (&s, &pt) in b_r.iter().zip(h_l.iter()) {
                acc = curve.jac_add(acc, curve.mul_jac(pt, s % ord));
            }
            curve.jac_to_affine(acc)
        };
        let r_pt = {
            let mut acc = curve.mul_jac(basis.u, c_r);
            for (&s, &pt) in a_r.iter().zip(g_l.iter()) {
                acc = curve.jac_add(acc, curve.mul_jac(pt, s % ord));
            }
            for (&s, &pt) in b_l.iter().zip(h_r.iter()) {
                acc = curve.jac_add(acc, curve.mul_jac(pt, s % ord));
            }
            curve.jac_to_affine(acc)
        };

        l_pt.absorb_into(&mut tr);
        r_pt.absorb_into(&mut tr);
        let x = tr.challenge_nonzero(ord);
        let x_inv = mod_inv(x, ord).expect("nonzero challenge invertible mod prime order");

        if round == 0 {
            chal_x0 = x;
        }
        l_vec.push(l_pt);
        r_vec.push(r_pt);

        let mut next_a = Vec::with_capacity(m);
        let mut next_b = Vec::with_capacity(m);
        let mut next_g = Vec::with_capacity(m);
        let mut next_h = Vec::with_capacity(m);

        for i in 0..m {
            next_a.push(mod_add(mod_mul(x, a_l[i], ord), mod_mul(x_inv, a_r[i], ord), ord));
            next_b.push(mod_add(mod_mul(x_inv, b_l[i], ord), mod_mul(x, b_r[i], ord), ord));
            next_g.push(curve.jac_to_affine(curve.jac_add(
                curve.mul_jac(g_l[i], x_inv),
                curve.mul_jac(g_r[i], x),
            )));
            next_h.push(curve.jac_to_affine(curve.jac_add(
                curve.mul_jac(h_l[i], x),
                curve.mul_jac(h_r[i], x_inv),
            )));
        }

        a = next_a;
        b = next_b;
        g = next_g;
        h = next_h;
    }

    let obs = IpaTranscriptObs {
        x_l0: l_vec[0].x_or_zero(),
        x_r0: r_vec[0].x_or_zero(),
        chal_x0,
        a0: a[0],
        x_g_final: g[0].x_or_zero(),
    };
    let proof = IpaProof {
        l_vec,
        r_vec,
        a0: a[0],
        b0: b[0],
    };
    (commit_c, proof, obs)
}

/// Complete live recursive Bulletproofs Inner-Product Argument (IPA) prover (default domain 0).
pub fn ipa_prove(
    curve: &Curve,
    basis: &IpaBasis,
    a_init: &[u64],
    b_init: &[u64],
    claimed_c: u64,
) -> (Point, IpaProof, IpaTranscriptObs) {
    ipa_prove_with_domain(curve, basis, a_init, b_init, claimed_c, 0)
}

/// Exact single-pass multi-scalar Bulletproofs IPA verifier with domain separation.
pub fn ipa_verify_with_domain(
    curve: &Curve,
    basis: &IpaBasis,
    commit_c: Point,
    claimed_c: u64,
    proof: &IpaProof,
    domain: u64,
) -> bool {
    let n = basis.g.len();
    if !n.is_power_of_two() || n < 2 || basis.h.len() != n {
        return false;
    }
    let rounds = n.trailing_zeros() as usize;
    if proof.l_vec.len() != rounds || proof.r_vec.len() != rounds {
        return false;
    }
    if !curve.is_on_curve(commit_c) {
        return false;
    }
    for j in 0..rounds {
        if !curve.is_on_curve(proof.l_vec[j]) || !curve.is_on_curve(proof.r_vec[j]) {
            return false;
        }
    }

    let ord = curve.order;
    let mut tr = init_ipa_transcript_domain(curve, commit_c, claimed_c, n, domain);

    let mut xs = Vec::with_capacity(rounds);
    let mut x_invs = Vec::with_capacity(rounds);
    let mut x_sqs = Vec::with_capacity(rounds);
    let mut x_inv_sqs = Vec::with_capacity(rounds);

    for j in 0..rounds {
        proof.l_vec[j].absorb_into(&mut tr);
        proof.r_vec[j].absorb_into(&mut tr);
        let x = tr.challenge_nonzero(ord);
        let x_inv = match mod_inv(x, ord) {
            Some(v) => v,
            None => return false,
        };
        xs.push(x);
        x_invs.push(x_inv);
        x_sqs.push(mod_mul(x, x, ord));
        x_inv_sqs.push(mod_mul(x_inv, x_inv, ord));
    }

    // Compute exact folded basis coefficients `s_i = prod_{j=0}^{k-1} x_j^{2*bit_{k-1-j}(i) - 1}`
    let mut s = vec![0u64; n];
    let mut s0 = 1u64;
    for &xi in &x_invs {
        s0 = mod_mul(s0, xi, ord);
    }
    s[0] = s0;
    for j in 0..rounds {
        let half = 1usize << j;
        let x2 = x_sqs[rounds - 1 - j];
        for i in 0..half {
            s[half + i] = mod_mul(s[i], x2, ord);
        }
    }

    // LHS = P + sum ([x_j^2] L_j + [x_j^{-2}] R_j), where P = C + [claimed_c] U
    let p_pt = curve.add(commit_c, curve.mul(basis.u, claimed_c % ord));
    let mut lhs = p_pt;
    for j in 0..rounds {
        lhs = curve.add(lhs, curve.mul(proof.l_vec[j], x_sqs[j]));
        lhs = curve.add(lhs, curve.mul(proof.r_vec[j], x_inv_sqs[j]));
    }

    // Single-pass RHS = sum [a0 * s_i] G_i + sum [b0 * s_i^{-1}] H_i + [a0 * b0] U
    // Note: s_i^{-1} == s[n - 1 - i] because flipping every bit inverts every factor x_j^{+-1}!
    let a0 = proof.a0 % ord;
    let b0 = proof.b0 % ord;
    let mut g_scalars = Vec::with_capacity(n);
    let mut h_scalars = Vec::with_capacity(n);
    for i in 0..n {
        g_scalars.push(mod_mul(a0, s[i], ord));
        h_scalars.push(mod_mul(b0, s[n - 1 - i], ord));
    }
    let rhs = curve.add(
        curve.add(curve.msm(&g_scalars, &basis.g), curve.msm(&h_scalars, &basis.h)),
        curve.mul(basis.u, mod_mul(a0, b0, ord)),
    );

    lhs == rhs
}

/// Exact single-pass multi-scalar Bulletproofs IPA verifier (default domain 0).
pub fn ipa_verify(
    curve: &Curve,
    basis: &IpaBasis,
    commit_c: Point,
    claimed_c: u64,
    proof: &IpaProof,
) -> bool {
    ipa_verify_with_domain(curve, basis, commit_c, claimed_c, proof, 0)
}

/// Trapdoor `O(n)` witness collision & false inner-product forgery.
/// Given trapdoor `w` (`G_i = [w_i] G`), honest `(a, b)`, and `c_fake != <a, b>`,
/// solves `delta_i w_i + delta_j w_j = 0`, `delta_i b_i + delta_j b_j = c_fake - c (mod N)`
/// to return `a_fake != a` such that `pedersen_commit(a_fake, b) == pedersen_commit(a, b)`
/// AND `<a_fake, b> == c_fake`.
pub fn forge_trapdoor_witness(
    order: u64,
    w: &[u64],
    a: &[u64],
    b: &[u64],
    c_fake: u64,
) -> Option<Vec<u64>> {
    let n = a.len();
    let c_true = inner_product_mod(a, b, order);
    let diff = mod_sub(c_fake % order, c_true, order);
    if diff == 0 {
        return None;
    }

    // Find any pair (i, j) with non-zero determinant `w_i b_j - w_j b_i != 0 mod N`
    for i in 0..n {
        for j in (i + 1)..n {
            let det = mod_sub(mod_mul(w[i], b[j], order), mod_mul(w[j], b[i], order), order);
            if det != 0 {
                let det_inv = mod_inv(det, order)?;
                // delta_i * w_i + delta_j * w_j = 0
                // delta_i * b_i + delta_j * b_j = diff
                // => delta_i = -w_j * diff * det_inv, delta_j = w_i * diff * det_inv
                let di = mod_mul(mod_neg(w[j], order), mod_mul(diff, det_inv, order), order);
                let dj = mod_mul(w[i], mod_mul(diff, det_inv, order), order);
                let mut a_fake = a.to_vec();
                a_fake[i] = mod_add(a_fake[i], di, order);
                a_fake[j] = mod_add(a_fake[j], dj, order);
                if a_fake != a {
                    return Some(a_fake);
                }
            }
        }
    }
    None
}

/// Interactive single-round prover state for live Bootle-Groth recursive 3-branch Vandermonde
/// forking extraction (re-executes honest/forged folding at distinct challenges `x_1, x_2, x_3`).
fn interactive_fold_round(
    order: u64,
    a: &[u64],
    b: &[u64],
    x: u64,
) -> (Vec<u64>, Vec<u64>) {
    let m = a.len() / 2;
    let x_inv = mod_inv(x, order).expect("nonzero challenge");
    let mut na = Vec::with_capacity(m);
    let mut nb = Vec::with_capacity(m);
    for i in 0..m {
        na.push(mod_add(mod_mul(x, a[i], order), mod_mul(x_inv, a[m + i], order), order));
        nb.push(mod_add(mod_mul(x_inv, b[i], order), mod_mul(x, b[m + i], order), order));
    }
    (na, nb)
}

/// Exact 3-point Vandermonde recombination weights `(lambda_1, lambda_2, lambda_3)` for nodes
/// `u_r = x_r^2` (pairwise distinct) satisfying:
///   `sum lambda_r * u_r == 0`, `sum lambda_r == 1`, `sum lambda_r * u_r^{-1} == 0 (mod order)`.
pub fn vandermonde_weights(order: u64, xs: [u64; 3]) -> [u64; 3] {
    let u = [
        mod_mul(xs[0], xs[0], order),
        mod_mul(xs[1], xs[1], order),
        mod_mul(xs[2], xs[2], order),
    ];
    let mut lam = [0u64; 3];
    for r in 0..3 {
        let s = (r + 1) % 3;
        let t = (r + 2) % 3;
        let num = mod_neg(mod_mul(u[r], mod_add(u[s], u[t], order), order), order);
        let den = mod_mul(mod_sub(u[r], u[s], order), mod_sub(u[r], u[t], order), order);
        let den_inv = mod_inv(den, order).expect("distinct x_r^2 guarantees invertible Vandermonde");
        lam[r] = mod_mul(num, den_inv, order);
    }
    lam
}

/// Live recursive Bootle-Groth 3-branch Vandermonde forking extractor.
/// Rewinds the prover across `3^k` distinct challenge branches (`xs_per_round[depth]`)
/// and extracts `(a_hat, b_hat)` solely from the `3^k` leaf responses `(a0, b0)`!
pub fn bootle_groth_fork_extract(
    order: u64,
    prover_a: &[u64],
    prover_b: &[u64],
    xs_per_round: &[[u64; 3]],
    depth: usize,
) -> (Vec<u64>, Vec<u64>) {
    if prover_a.len() == 1 {
        return (vec![prover_a[0] % order], vec![prover_b[0] % order]);
    }
    let xs = xs_per_round[depth];
    let lam = vandermonde_weights(order, xs);
    let m = prover_a.len() / 2;
    let mut a_l = vec![0u64; m];
    let mut a_r = vec![0u64; m];
    let mut b_l = vec![0u64; m];
    let mut b_r = vec![0u64; m];

    for r in 0..3 {
        let x = xs[r];
        let x_inv = mod_inv(x, order).expect("nonzero challenge");
        let (fa, fb) = interactive_fold_round(order, prover_a, prover_b, x);
        let (ea, eb) = bootle_groth_fork_extract(order, &fa, &fb, xs_per_round, depth + 1);
        let w_al = mod_mul(lam[r], x_inv, order);
        let w_ar = mod_mul(lam[r], x, order);
        let w_bl = mod_mul(lam[r], x, order);
        let w_br = mod_mul(lam[r], x_inv, order);
        for i in 0..m {
            a_l[i] = mod_add(a_l[i], mod_mul(w_al, ea[i], order), order);
            a_r[i] = mod_add(a_r[i], mod_mul(w_ar, ea[i], order), order);
            b_l[i] = mod_add(b_l[i], mod_mul(w_bl, eb[i], order), order);
            b_r[i] = mod_add(b_r[i], mod_mul(w_br, eb[i], order), order);
        }
    }

    a_l.extend_from_slice(&a_r);
    b_l.extend_from_slice(&b_r);
    (a_l, b_l)
}
