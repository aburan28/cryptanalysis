use crate::field::F;
use crate::{
    Backend, Curve, Error, FactorBase, FactorBaseEncoding, MultiRelation, MultiSignedRelation,
    Result, SignedTerm,
};

/// Cubic orbits of traces of a split torus for toy curves with `a = -3`.
/// Each liftable orbit gives one target-independent horizontal chord row.
pub struct CubicTorusBase<const B: u32> {
    /// Sorted representatives from the subgroup trace set.
    pub base: FactorBase<B>,
    /// Exact signed three-term zero sums, in orbit order.
    pub seed_rows: Vec<MultiRelation>,
}

impl<const B: u32> CubicTorusBase<B> {
    /// Project a subgroup of order `degree` of the multiplicative group by
    /// `z + z^-1`. The subgroup order must be divisible by three and at most
    /// 4096. The curve must have coefficient `a = -3` and at most 19 field bits.
    ///
    /// A cubic orbit needs only one square-root attempt because each trace
    /// `x` in it has the same value of `x³ - 3x`. Orbits with repeated
    /// traces retain those multiplicities in the seed rows.
    /// When `with_seed_rows` is false, skip constructing the rows while
    /// retaining the same lifted representatives.
    pub fn build(curve: Curve<B>, degree: u32, with_seed_rows: bool) -> Result<Self> {
        let p = curve.modulus();
        if B > 19 || curve.coefficients().0 != p - 3 {
            return Err(Error::Invalid("cubic torus requires a=-3 on a toy field"));
        }
        if !(3..=4096).contains(&degree) || degree % 3 != 0 || (p - 1) % u64::from(degree) != 0 {
            return Err(Error::Invalid(
                "cubic torus degree must be a multiple of three dividing p-1",
            ));
        }
        let degree = degree as usize;
        let step = trace_step::<B>(degree as u64)?;
        let mut roots = vec![2, step];
        for i in 2..=degree / 2 {
            roots.push(F::<B>::sub(F::<B>::mul(step, roots[i - 1]), roots[i - 2]));
        }

        let stride = degree / 3;
        let mut points = Vec::with_capacity(roots.len());
        let mut triples = Vec::new();
        for start in 0..=stride / 2 {
            // Multiplication by a cube root advances the exponent by stride.
            // Inversion identifies exponent i with degree-i.
            let xs = [start, start + stride, start + 2 * stride].map(|i| roots[i.min(degree - i)]);
            let Some(first) = curve.lift_x(xs[0])? else {
                continue;
            };
            points.push(first);
            for (i, &x) in xs.iter().enumerate().skip(1) {
                if !xs[..i].contains(&x) {
                    points.push(curve.point(x, first.y())?);
                }
            }
            if with_seed_rows {
                triples.push(xs);
            }
        }
        let base = FactorBase::assemble(
            curve,
            points,
            roots.len(),
            Vec::new(),
            None,
            FactorBaseEncoding::Direct,
            Backend::Scalar,
        )?;
        let mut seed_rows = Vec::with_capacity(triples.len());
        for xs in triples {
            let mut terms = [SignedTerm::default(); 3];
            for (term, x) in terms.iter_mut().zip(xs) {
                term.index = base
                    .representatives()
                    .binary_search_by_key(&x, |point| point.x())
                    .map_err(|_| Error::Invalid("incomplete cubic torus orbit"))?;
            }
            let decomposition = MultiSignedRelation::new(&terms)?;
            seed_rows.push(MultiRelation {
                a: 0,
                b: 0,
                decomposition,
            });
        }
        Ok(Self { base, seed_rows })
    }
}

fn trace_step<const B: u32>(degree: u64) -> Result<u64> {
    let g = split_generator::<B>(degree)?;
    Ok(F::<B>::add(g, F::<B>::pow(g, degree - 1)))
}

pub(crate) fn split_generator<const B: u32>(degree: u64) -> Result<u64> {
    let p = F::<B>::P;
    let divisors: Vec<_> = (2..=degree)
        .filter(|&q| degree % q == 0 && crate::field::is_prime(q))
        .collect();
    (2..p.min(4096))
        .map(|x| F::<B>::pow(x, (p - 1) / degree))
        .find(|&g| divisors.iter().all(|&q| F::<B>::pow(g, degree / q) != 1))
        .ok_or(Error::ResourceLimit(
            "cubic torus generator search exhausted",
        ))
}
