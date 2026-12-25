//! `L_{C/F_q}` of a Frobenius fibre-product descent from twisted point
//! counts, without an explicit `F_q`-model.
//!
//! `C` is the normalization of `{ y_i² = F_i(x) : i ∈ Z/n }` over
//! `K = F_{q^n}`, `F_i = σ^i(F_0)`. Its `F_q`-structure is the twisted
//! Frobenius `Φ(x, (y_i)) = (σx, (σ y_{i−1}))`, whose `n`-th power is the
//! `K`-Frobenius. `#C(F_{q^j})` is the number of places of `C` fixed by
//! `Φ^j`. Above `x₀ ∈ P¹(F_{q^j})` the map `i ↦ i + j` on `Z/n` splits into
//! cycles; the `y_i` of one cycle `c` are chained by `σ^j`, and the chain
//! closes iff `∏_{i∈c} F_i(x₀)` is a square in `F_{q^j}`. So above an
//! unramified `x₀` the count is `∏_c (1 + χ_j(∏_{i∈c} F_i(x₀)))`. Where
//! some `F_i(x₀) = 0` the vanishing set `R` is a union of cycles and the
//! places above `x₀` are sign vectors `(t_i)_{i∈R}`, `t_i² = F_i'(x₀)`,
//! modulo `±1`; `Φ^j` fixes such a place iff `Φ^j t = ±t`, which chaining
//! around each cycle turns into a quadratic-character condition on the
//! norm of the derivatives (see `local_factor`). `∞` is handled as `t = 0`
//! of the reversed quartics `t⁴ F_i(1/t)`.
//!
//! With `N_1..N_g` in hand, Newton's identities give `L_{C/F_q}(T)`; then
//! `L_E(T^n) | L_{C/F_q}(T)` tests `Res_{K/F_q} E ⊂ Jac(C)` up to isogeny,
//! `L_{C/F_q}(1) = #Jac(C)(F_q)`, and lifting to `K` must reproduce the
//! Kani–Rosen product of the quotient L-polynomials.

use num_bigint::{BigInt, BigUint};
use num_traits::{One, Zero};

use crate::highgenus::fp::{Fe, Fp};
use crate::highgenus::poly::Poly;
use crate::highgenus::zeta::l_poly_from_counts;
use crate::highgenus::HgError;

/// Result of the twisted count: `N_1..N_g`, the L-polynomial, the Jacobian
/// order and the enumeration work spent.
#[derive(Clone, Debug)]
pub struct TwistedCounts {
    pub counts: Vec<u64>,
    pub l_poly: Vec<BigInt>,
    pub jac_order_fq: BigUint,
    pub work: u128,
}

/// Cycles of `i ↦ i + j` on `Z/n`, each as a sorted list of indices.
fn cycles(n: usize, j: usize) -> Vec<Vec<usize>> {
    let mut seen = vec![false; n];
    let mut out = Vec::new();
    for start in 0..n {
        if seen[start] {
            continue;
        }
        let mut c = Vec::new();
        let mut i = start;
        while !seen[i] {
            seen[i] = true;
            c.push(i);
            i = (i + j) % n;
        }
        out.push(c);
    }
    out
}

/// `F_q`-coefficient embedding of a `K`-polynomial into a field `B ⊇ K`,
/// given the image `rho` of `K`'s generator (a root in `B` of `K`'s modulus).
fn embed_poly(k_field: &Fp, b_field: &Fp, rho: Fe, p: u64, poly: &Poly) -> Poly {
    let embed = |z: Fe| -> Fe {
        let mut idx = k_field.index(z);
        let mut acc = Fe::ZERO;
        let mut pw = Fe::ONE;
        while idx > 0 {
            let d = idx % p;
            idx /= p;
            acc = b_field.add(acc, b_field.mul(b_field.element(d), pw));
            pw = b_field.mul(pw, rho);
        }
        acc
    };
    let deg = poly.degree().unwrap_or(0);
    Poly::from_fe((0..=deg).map(|i| embed(poly.coeff(i))).collect(), b_field)
}

/// `1 + χ(z)` in `F_{q^j} ⊂ B` for `z ≠ 0`: `2` if `z` is a square there,
/// else `0`.
fn one_plus_chi(b: &Fp, z: Fe, half: u64) -> u64 {
    if b.pow(z, half) == Fe::ONE {
        2
    } else {
        0
    }
}

/// Fixed places of `Φ^j` above one `x₀` (`vals[i] = F_i(x₀)`,
/// `derivs[i] = F_i'(x₀)`), or `None` when the vanishing set is not a
/// union of cycles (impossible for `x₀ ∈ F_{q^j}`; guards a bad input).
///
/// Unramified cycle `c`: the chain `y_{i+j} = σ^j(y_i)` closes iff
/// `∏_{i∈c} F_i(x₀)` is a square in `F_{q^j}`, giving `1 + χ_j(∏ F_i(x₀))`
/// points. Ramified cycles (`F_i(x₀) = 0` on all of them): a place is a
/// vector `t = (t_i)` with `t_i² = F_i'(x₀)` modulo `±1`, fixed iff
/// `Φ^j t = η t` for some `η = ±1`; chaining around a cycle of length `L`
/// gives `χ_j(∏_{i∈c} F_i'(x₀)) = η^L`, so the fixed places number
/// `2^{r−1} · #{η : every ramified cycle satisfies its condition}`, `r` the
/// number of ramified cycles.
fn local_factor(b: &Fp, half: u64, vals: &[Fe], derivs: &[Fe], cyc: &[Vec<usize>]) -> Option<u64> {
    let mut factor = 1u64;
    // (cycle length parity, χ_j of the derivative norm) per ramified cycle.
    let mut ramified: Vec<(bool, bool)> = Vec::new();
    for c in cyc {
        let in_r = c.iter().filter(|&&i| vals[i].is_zero()).count();
        if in_r == 0 {
            let mut prod = Fe::ONE;
            for &i in c {
                prod = b.mul(prod, vals[i]);
            }
            factor *= one_plus_chi(b, prod, half);
            if factor == 0 {
                return Some(0);
            }
        } else if in_r == c.len() {
            let mut prod = Fe::ONE;
            for &i in c {
                prod = b.mul(prod, derivs[i]);
            }
            if prod.is_zero() {
                // A multiple root: the base model is not squarefree.
                return None;
            }
            let chi_is_one = b.pow(prod, half) == Fe::ONE;
            ramified.push((c.len() % 2 == 0, chi_is_one));
        } else {
            return None;
        }
    }
    if ramified.is_empty() {
        return Some(factor);
    }
    let r = ramified.len() as u32;
    let mut etas = 0u64;
    for eta_is_one in [true, false] {
        let ok = ramified.iter().all(|&(even, chi_one)| {
            // η^L = 1 for even L or η = 1; else η^L = −1.
            let eta_pow_is_one = even || eta_is_one;
            chi_one == eta_pow_is_one
        });
        if ok {
            etas += 1;
        }
    }
    Some(factor * etas * (1u64 << (r - 1)))
}

/// `#C(F_{q^j})` for `j = 1..=genus`, then `L_{C/F_q}`. `Ok(None)` when the
/// count is outside `max_work` or the conjugates do not close after exactly
/// `n` steps.
pub fn descended_l_poly(
    k_field: &Fp,
    conj: &[Poly],
    magic_number: u32,
    q_base: u64,
    n: u32,
    genus: u32,
    max_work: u128,
) -> Result<Option<TwistedCounts>, HgError> {
    let n_usize = n as usize;
    // The count below is of the full fibre product `{y_i² = F_i}_{i ∈ Z/n}`,
    // which is the curve `C'` only when the `n` conjugates are independent
    // modulo squares (`m = n`); for `m < n` it is reducible (`2^{n−m}`
    // components) and its fixed-point counts are not those of `C`.
    if conj.len() != n_usize || magic_number != n || genus == 0 {
        return Ok(None);
    }
    let Some(p) = k_field.p_u64() else {
        return Ok(None);
    };
    let k_deg = k_field.degree();
    let e_base = k_deg / n; // q = p^{e_base}
                            // Work estimate: Σ_j q^j elements enumerated (each with O(n) field
                            // operations in B_j = F_{q^{lcm(n,j)}}, which must fit in u64).
    let mut work: u128 = 0;
    for j in 1..=genus {
        let l = lcm(n, j);
        let digits = u128::from(e_base) * u128::from(l);
        if (p as u128)
            .checked_pow(digits as u32)
            .is_none_or(|s| s > u128::from(u64::MAX))
        {
            return Ok(None);
        }
        let qj = (p as u128).pow(e_base * j);
        work = work.saturating_add(qj);
        if work > max_work {
            return Ok(None);
        }
    }
    let q_big = BigUint::from(q_base);
    let mut counts = Vec::with_capacity(genus as usize);
    for j in 1..=genus {
        let l = lcm(n, j);
        let cyc = cycles(n_usize, j as usize);
        // The field B = F_{q^l} and the conjugates inside it.
        let (b_field, polys): (Fp, Vec<Poly>) = if l == n {
            (*k_field, conj.to_vec())
        } else {
            let Ok(b) = Fp::new_ext(&BigUint::from(p), e_base * l) else {
                return Ok(None);
            };
            let modulus = Poly::from_coeffs(k_field.modulus_coeffs(), &b);
            let rho = *modulus
                .roots(&b)
                .first()
                .ok_or(HgError::BadCurve("K does not embed into B"))?;
            let embedded = conj
                .iter()
                .map(|c| embed_poly(k_field, &b, rho, p, c))
                .collect();
            (b, embedded)
        };
        let derivs: Vec<Poly> = polys.iter().map(|c| c.derivative(&b_field)).collect();
        let reversed: Vec<Poly> = polys
            .iter()
            .map(|c| {
                // t⁴ F(1/t): coefficient of t^i is F_{4−i}.
                Poly::from_fe((0..=4).map(|i| c.coeff(4 - i)).collect(), &b_field)
            })
            .collect();
        let reversed_derivs: Vec<Poly> = reversed.iter().map(|c| c.derivative(&b_field)).collect();
        let Some(qj) = q_base.checked_pow(j) else {
            return Ok(None);
        };
        let half = (qj - 1) / 2;
        let b_size = b_field.q_u64().ok_or(HgError::Unsupported("B too large"))?;
        let mut total: u64 = 0;
        // Finite x₀ ∈ F_{q^j} ⊂ B, enumerated through an F_p-basis of the
        // subfield (O(q^j), not O(|B|)).
        let subfield: Vec<Fe> = if b_size == qj {
            (0..b_size).map(|i| b_field.element(i)).collect()
        } else {
            subfield_elements(&b_field, p, qj).ok_or(HgError::BadCurve(
                "could not build an F_p-basis of F_{q^j} inside B",
            ))?
        };
        for x0 in subfield {
            let vals: Vec<Fe> = polys.iter().map(|c| c.eval(x0, &b_field)).collect();
            let dvals: Vec<Fe> = derivs.iter().map(|c| c.eval(x0, &b_field)).collect();
            match local_factor(&b_field, half, &vals, &dvals, &cyc) {
                Some(f) => total += f,
                None => return Ok(None),
            }
        }
        // x₀ = ∞ as t = 0 of the reversed quartics.
        let vals: Vec<Fe> = reversed
            .iter()
            .map(|c| c.eval(Fe::ZERO, &b_field))
            .collect();
        let dvals: Vec<Fe> = reversed_derivs
            .iter()
            .map(|c| c.eval(Fe::ZERO, &b_field))
            .collect();
        match local_factor(&b_field, half, &vals, &dvals, &cyc) {
            Some(f) => total += f,
            None => return Ok(None),
        }
        counts.push(total);
    }
    let big_counts: Vec<BigUint> = counts.iter().map(|&c| BigUint::from(c)).collect();
    let l_poly = l_poly_from_counts(&q_big, &big_counts)?;
    let order: BigInt = l_poly.iter().sum();
    let jac_order_fq = order
        .to_biguint()
        .ok_or(HgError::BadCurve("negative Jacobian order from the counts"))?;
    Ok(Some(TwistedCounts {
        counts,
        l_poly,
        jac_order_fq,
        work,
    }))
}

/// The elements of the subfield `F_{qj} ⊂ B` (`qj = q^j`), from an
/// `F_p`-basis made of traces `Tr_{B/F_{qj}}(t^i)` of the basis monomials of
/// `B`: the trace is `F_p`-linear onto the subfield, so the traces span it;
/// Gaussian elimination over `F_p` on the digit vectors picks a basis.
fn subfield_elements(b: &Fp, p: u64, qj: u64) -> Option<Vec<Fe>> {
    let deg_b = b.degree() as usize;
    let b_size = b.q_u64()?;
    // [B : F_{qj}] and the subfield's F_p-dimension.
    let mut ratio = 0u32;
    let mut acc = qj as u128;
    while acc <= b_size as u128 {
        ratio += 1;
        if acc == b_size as u128 {
            break;
        }
        acc *= qj as u128;
    }
    if acc != b_size as u128 || ratio == 0 {
        return None;
    }
    let dim = deg_b / ratio as usize;
    let trace = |z: Fe| -> Fe {
        let mut t = z;
        let mut pw = z;
        for _ in 1..ratio {
            pw = b.pow(pw, qj);
            t = b.add(t, pw);
        }
        t
    };
    let digits = |z: Fe| -> Vec<u64> {
        let mut idx = b.index(z);
        (0..deg_b)
            .map(|_| {
                let d = idx % p;
                idx /= p;
                d
            })
            .collect()
    };
    // Row-reduce the trace vectors over F_p, keeping the originating elements.
    let mut rows: Vec<(Vec<u64>, Fe)> = Vec::new(); // reduced digit vector, element
    let mut pivots: Vec<usize> = Vec::new();
    let inv_mod = |a: u64| -> u64 {
        // p prime: a^{p-2}
        let mut r = 1u128;
        let mut base = a as u128 % p as u128;
        let mut e = p - 2;
        while e > 0 {
            if e & 1 == 1 {
                r = r * base % p as u128;
            }
            base = base * base % p as u128;
            e >>= 1;
        }
        r as u64
    };
    let mut basis: Vec<Fe> = Vec::new();
    for i in 0..deg_b {
        if basis.len() == dim {
            break;
        }
        let z = trace(b.element(p.pow(i as u32)));
        let mut v = digits(z);
        for (r, (rv, _)) in rows.iter().enumerate() {
            let c = v[pivots[r]];
            if c != 0 {
                for k in 0..deg_b {
                    v[k] = (v[k] + p - (c as u128 * rv[k] as u128 % p as u128) as u64) % p;
                }
            }
        }
        if let Some(piv) = v.iter().position(|&d| d != 0) {
            let inv = inv_mod(v[piv]);
            for d in v.iter_mut() {
                *d = (*d as u128 * inv as u128 % p as u128) as u64;
            }
            rows.push((v, z));
            pivots.push(piv);
            basis.push(z);
        }
    }
    if basis.len() != dim {
        return None;
    }
    // All F_p-combinations.
    let mut out = Vec::with_capacity(qj as usize);
    let mut coeffs = vec![0u64; dim];
    loop {
        let mut z = Fe::ZERO;
        for (c, bz) in coeffs.iter().zip(&basis) {
            if *c != 0 {
                z = b.add(z, b.mul(b.element(*c), *bz));
            }
        }
        out.push(z);
        let mut k = 0;
        loop {
            if k == dim {
                return Some(out);
            }
            coeffs[k] += 1;
            if coeffs[k] == p {
                coeffs[k] = 0;
                k += 1;
            } else {
                break;
            }
        }
    }
}

fn gcd(a: u32, b: u32) -> u32 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

fn lcm(a: u32, b: u32) -> u32 {
    a / gcd(a, b) * b
}

/// `L(T^n)` as an ascending coefficient vector.
pub fn spread(l: &[BigInt], n: u32) -> Vec<BigInt> {
    if l.is_empty() {
        return vec![BigInt::one()];
    }
    let mut out = vec![BigInt::zero(); (l.len() - 1) * n as usize + 1];
    for (i, c) in l.iter().enumerate() {
        out[i * n as usize] = c.clone();
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cycles_of_shift() {
        assert_eq!(cycles(3, 1), vec![vec![0, 1, 2]]);
        assert_eq!(cycles(3, 3), vec![vec![0], vec![1], vec![2]]);
        assert_eq!(cycles(4, 2), vec![vec![0, 2], vec![1, 3]]);
    }

    #[test]
    fn subfield_enumeration_is_the_fixed_field_of_frobenius() {
        // F_{7^2} inside F_{7^6}: 49 distinct elements, all fixed by x ↦ x^49.
        let b = Fp::new_ext(&num_bigint::BigUint::from(7u64), 6).unwrap();
        let els = subfield_elements(&b, 7, 49).unwrap();
        assert_eq!(els.len(), 49);
        let set: std::collections::HashSet<u64> = els.iter().map(|&e| b.index(e)).collect();
        assert_eq!(set.len(), 49);
        for &e in &els {
            assert_eq!(b.pow(e, 49), e);
        }
        // F_{7^3} inside F_{7^6}.
        let els = subfield_elements(&b, 7, 343).unwrap();
        assert_eq!(els.len(), 343);
        assert!(els.iter().all(|&e| b.pow(e, 343) == e));
    }

    #[test]
    fn spread_of_empty_is_one() {
        assert_eq!(spread(&[], 3), vec![BigInt::one()]);
    }

    #[test]
    fn spread_places_coefficients() {
        let l = vec![BigInt::from(1), BigInt::from(-2), BigInt::from(7)];
        let s = spread(&l, 3);
        assert_eq!(s.len(), 7);
        assert_eq!(s[3], BigInt::from(-2));
        assert_eq!(s[6], BigInt::from(7));
        assert!(s[1].is_zero());
    }
}
