//! Section 6.1/6.2 regular-quotient Laurent/Fourier expansion terms.
//!
//! The regular quotient is written as
//! `lambda_t^{-1}(G_b(Z)+Theta_t(Z^b)L_t(Z))`.  The two `L_t` modes expand
//! as
//!
//! ```text
//!   (l,nu,w):  omega_l d_nu t^{nu w} Z^{b l + w},
//!   (l,nu,w):  omega_l d_nu t^{nu w} Z^{b l - w - 1},
//! ```
//!
//! with `l in [-K0,K0+1]`, `1 <= nu <= K0`, `0 <= w <= K0`,
//! `omega_l=(-1)^l t^{l(l-1)/2}`, `d_nu=omega_{-nu}`.  In characteristic two
//! signs vanish, so `t`-exponent is
//! `l(l-1)/2 + nu(nu+1)/2 + nu*w`.

use num_bigint::BigInt;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LtSign {
    Plus,
    Minus,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LtExpansionTerm {
    pub l: i64,
    pub nu: i64,
    pub w: i64,
    pub t_exp: BigInt,
    pub z_exp: BigInt,
    pub sign: LtSign,
}

/// Exact finite `L_t` expansion modes for quotient multiplier `b` and
/// truncation cutoff `K0`.
pub fn expand_lt_modes(k0: i64, b: i64) -> Result<Vec<LtExpansionTerm>, String> {
    if k0 < 1 || b <= 0 {
        return Err("L_t expansion requires K0>=1 and b>0".into());
    }
    let mut out = Vec::with_capacity(((2 * k0 + 2) * k0 * (k0 + 1) * 2) as usize);
    for l in -k0..=(k0 + 1) {
        let lb = BigInt::from(l);
        let t_omega = &lb * (&lb - BigInt::from(1u8)) / BigInt::from(2u8);
        for nu in 1..=k0 {
            let nb = BigInt::from(nu);
            let t_d = &nb * (&nb + BigInt::from(1u8)) / BigInt::from(2u8);
            for w in 0..=k0 {
                let wb = BigInt::from(w);
                let t_exp = &t_omega + &t_d + &nb * &wb;
                let bl = BigInt::from(b) * &lb;
                let z_plus = &bl + &wb;
                let z_minus = &bl - &wb - BigInt::from(1u8);
                out.push(LtExpansionTerm {
                    l,
                    nu,
                    w,
                    t_exp: t_exp.clone(),
                    z_exp: z_plus,
                    sign: LtSign::Plus,
                });
                out.push(LtExpansionTerm {
                    l,
                    nu,
                    w,
                    t_exp,
                    z_exp: z_minus,
                    sign: LtSign::Minus,
                });
            }
        }
    }
    Ok(out)
}

/// Number of `L_t` modes for cutoff `K0`.
pub fn lt_mode_count(k0: i64) -> i64 {
    if k0 < 1 { 0 } else { (2 * k0 + 2) * k0 * (k0 + 1) * 2 }
}

/// Four regular-quotient mode choices: two `G_b` rectangular modes and the
/// `L_t` plus/minus modes.  This is the finite mode cardinality used at each
/// quotient factor in Section 6.2.
pub fn regular_quotient_mode_count(k0: i64) -> i64 {
    if k0 < 1 { 0 } else { 4 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lt_expansion_modes_counts_and_formula() {
        let k0 = 2i64;
        let b = 5i64;
        let terms = expand_lt_modes(k0, b).unwrap();
        assert_eq!(terms.len() as i64, lt_mode_count(k0));
        // Check a representative (l=1, nu=2, w=1):
        // t_exp=0 + 3 + 2 =5; plus z=5*1+1=6, minus z=5*1-1-1=3.
        let plus = terms
            .iter()
            .find(|t| t.l == 1 && t.nu == 2 && t.w == 1 && t.sign == LtSign::Plus)
            .unwrap();
        let minus = terms
            .iter()
            .find(|t| t.l == 1 && t.nu == 2 && t.w == 1 && t.sign == LtSign::Minus)
            .unwrap();
        assert_eq!(plus.t_exp, BigInt::from(5u8));
        assert_eq!(plus.z_exp, BigInt::from(6u8));
        assert_eq!(minus.t_exp, BigInt::from(5u8));
        assert_eq!(minus.z_exp, BigInt::from(3u8));
        assert_eq!(regular_quotient_mode_count(k0), 4);
    }
}
