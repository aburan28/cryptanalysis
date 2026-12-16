//! Section 7.2 complex period reduction: one-dimensional Poisson transform
//! (equation (7.5)) for a rank-two complex period `tau = V + iG`.

use crate::cryptanalysis::ecc2k130_l12_fourier::C64;

fn cadd(a: C64, b: C64) -> C64 { a.add(b) }
fn cneg(a: C64) -> C64 { C64::new(-a.re, -a.im) }
fn csub(a: C64, b: C64) -> C64 { cadd(a, cneg(b)) }
fn cmul(a: C64, b: C64) -> C64 { a.mul(b) }
fn cdiv(a: C64, b: C64) -> C64 {
    let den = b.re * b.re + b.im * b.im;
    let num = a.mul(C64::new(b.re, -b.im));
    C64::new(num.re / den, num.im / den)
}
fn csqrt(a: C64) -> C64 {
    let r = a.abs();
    let re = ((r + a.re) / 2.0).max(0.0).sqrt();
    let im_abs = ((r - a.re) / 2.0).max(0.0).sqrt();
    let im = if a.im < 0.0 { -im_abs } else { im_abs };
    C64::new(re, im)
}

#[derive(Clone, Debug)]
pub struct Period2D {
    /// Symmetric 2x2 complex period matrix.
    pub tau: [[C64; 2]; 2],
    pub c: [C64; 2],
    pub w: [C64; 2],
    pub phi: C64,
    /// Outside amplitude `C0`.
    pub c0: C64,
}

impl Period2D {
    pub fn new(tau: [[C64; 2]; 2], c: [C64; 2], w: [C64; 2], phi: C64) -> Self {
        Self { tau, c, w, phi, c0: C64::new(1.0, 0.0) }
    }

    /// Imaginary quadratic form `G` (real part of `i*tau` relation: for
    /// `tau=V+iG`, `G=Im(tau)`).
    pub fn g(&self) -> [[f64; 2]; 2] {
        [
            [self.tau[0][0].im, self.tau[0][1].im],
            [self.tau[1][0].im, self.tau[1][1].im],
        ]
    }

    pub fn g_det(&self) -> f64 {
        let g = self.g();
        g[0][0] * g[1][1] - g[0][1] * g[1][0]
    }

    /// Apply the Poisson transform (7.5) in the first coordinate:
    ///
    /// ```text
    /// [zeta t; t W] -> [-1/zeta, t/zeta; t/zeta, W - t^2/zeta]
    /// (c1,w1,phi) -> (w1,-c1,phi-c1*w1)
    /// C0 -> C0 / sqrt(-i*zeta)  (with positive-real-part root)
    /// ```
    pub fn poisson_first(&mut self) -> Result<(), String> {
        let zeta = self.tau[0][0];
        let t = self.tau[0][1];
        let wmat = self.tau[1][1];
        if zeta.re.abs() < 1e-15 && zeta.im.abs() < 1e-15 {
            return Err("zero diagonal period".into());
        }
        let inv_z = cdiv(C64::new(1.0, 0.0), zeta);
        let new00 = cneg(inv_z);
        let new01 = cmul(t, inv_z);
        let new11 = csub(wmat, cdiv(cmul(t, t), zeta));
        self.tau = [
            [new00, new01],
            [new01, new11],
        ];
        let c1 = self.c[0];
        let w1 = self.w[0];
        self.c[0] = w1;
        self.w[0] = cneg(c1);
        self.phi = csub(self.phi, cmul(c1, w1));
        // sqrt(-i*zeta) with positive real part.
        let minus_i_zeta = C64::new(zeta.im, -zeta.re);
        let mut root = csqrt(minus_i_zeta);
        if root.re < 0.0 {
            root = cneg(root);
        }
        self.c0 = cdiv(self.c0, root);
        Ok(())
    }

    /// Whether the Section 7.2 stopping condition `G_00 < 1/2` holds.
    pub fn deberge_condition(&self) -> bool {
        self.g()[0][0] < 0.5
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poisson_transform_preserves_positive_definite_imaginary_part() {
        let tau = [
            [C64::new(0.25, 2.0), C64::new(0.1, 0.2)],
            [C64::new(0.1, 0.2), C64::new(0.5, 1.5)],
        ];
        let mut p = Period2D::new(
            tau,
            [C64::new(0.2, 0.1), C64::new(-0.3, 0.4)],
            [C64::new(0.5, -0.2), C64::new(0.1, 0.3)],
            C64::new(0.7, 0.0),
        );
        let det_before = p.g_det();
        let c1 = p.c[0];
        let w1 = p.w[0];
        let phi_before = p.phi;
        p.poisson_first().unwrap();
        assert!(p.g_det() > 0.0, "G determinant {}", p.g_det());
        assert!(p.g()[0][0] > 0.0 && p.g()[1][1] > 0.0);
        // Imaginary part increases when |zeta| > 1; here det may change but
        // remains positive definite.  Check c/w/phi transformation identities.
        assert_eq!(p.c[0].re, w1.re);
        assert_eq!(p.w[0].re, -c1.re);
        let expected_phi = csub(phi_before, cmul(c1, w1));
        assert!((p.phi.re - expected_phi.re).abs() < 1e-12);
        let _ = det_before;
    }
}
