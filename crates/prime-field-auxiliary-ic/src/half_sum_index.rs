use crate::{
    BatchScratch, Curve, Error, FactorBase, MultiSignedRelation, Point, Result, SignedTerm,
    MAX_SUMMANDS,
};
use std::collections::{hash_map::DefaultHasher, HashMap};
use std::hash::BuildHasherDefault;

const MAX_TOY_FIELD_BITS: u32 = 19;
const MAX_HALF_SUMS: usize = 1 << 18;
const HALF_WIDTH: usize = MAX_SUMMANDS.div_ceil(2);
const LOOKUP_CHUNK: usize = 16;

type Half = [u16; HALF_WIDTH];

pub(crate) fn supports_extended_arity<const B: u32>(summands: u8) -> bool {
    B <= MAX_TOY_FIELD_BITS && (5..=MAX_SUMMANDS as u8).contains(&summands)
}

// A sorted split is compatible when the first suffix term is at least the
// last prefix term, excluding the opposite sign of the same base index.
// There is at most one excluded code above the threshold. Store the top two
// distinct first codes for each sum and one witness for each code.
#[derive(Clone, Copy)]
struct Suffixes {
    last: Half,
    previous: Option<Half>,
}

impl Suffixes {
    fn insert(&mut self, suffix: Half) {
        if suffix[0] > self.last[0] {
            self.previous = Some(self.last);
            self.last = suffix;
        } else if suffix[0] < self.last[0] && self.previous.map_or(true, |prev| suffix[0] > prev[0])
        {
            self.previous = Some(suffix);
        }
    }

    fn compatible(self, last_prefix: u16) -> Option<Half> {
        let first = self.last[0];
        if first < last_prefix {
            None
        } else if first == last_prefix ^ 1 {
            self.previous.filter(|prev| prev[0] == last_prefix)
        } else {
            Some(self.last)
        }
    }
}

/// Exact signed half-sum join for five through nine summands on at most
/// 19-bit toy fields. Build and query costs are separate and both matter
/// in a cold comparison. The join uses only the factor-base points.
pub struct ToyHalfSumIndex<const B: u32> {
    curve: Curve<B>,
    summands: u8,
    left: Vec<Half>,
    negative_left: Vec<Option<Point>>,
    right: HashMap<Option<Point>, Suffixes, BuildHasherDefault<DefaultHasher>>,
}

impl<const B: u32> ToyHalfSumIndex<B> {
    /// Build bounded target-independent tables for a single arity.
    ///
    /// `max_half_sums` caps an upper bound on the number of enumerated
    /// multisets in either half and must be in `1..=262144`.
    pub fn build(base: &FactorBase<B>, summands: u8, max_half_sums: usize) -> Result<Self> {
        if !supports_extended_arity::<B>(summands) {
            return Err(Error::Invalid(
                "half-sum index supports arities 5 to 9 on toy fields",
            ));
        }
        if !(1..=MAX_HALF_SUMS).contains(&max_half_sums) {
            return Err(Error::Invalid(
                "half-sum budget outside the supported range",
            ));
        }
        let curve = base.curve();
        let right_width = usize::from(summands).div_ceil(2);
        let left_width = usize::from(summands) / 2;
        let signed_len = base.representatives().len().saturating_mul(2);
        let signed_len =
            u16::try_from(signed_len).map_err(|_| Error::ResourceLimit("half-sum budget"))?;
        let mut counts = [1; HALF_WIDTH + 1];
        for width in 1..=right_width {
            counts[width] =
                counts[width - 1] * (u64::from(signed_len) + width as u64 - 1) / width as u64;
            if counts[width] > max_half_sums as u64 {
                return Err(Error::ResourceLimit("half-sum budget"));
            }
        }
        let signed: Vec<_> = base
            .representatives()
            .iter()
            .flat_map(|&point| {
                [
                    Some(point),
                    (point.y() != 0).then(|| curve.neg_inner(point)),
                ]
            })
            .collect();
        let mut left = Vec::with_capacity(counts[left_width] as usize);
        let mut negative_left = Vec::with_capacity(left.capacity());
        enumerate_halves(
            curve,
            &signed,
            &mut [0; HALF_WIDTH][..left_width],
            None,
            0,
            &mut |sum, terms| {
                left.push(terms);
                negative_left.push(sum.map(|point| curve.neg_inner(point)));
            },
        );
        let mut right = HashMap::default();
        enumerate_halves(
            curve,
            &signed,
            &mut [0; HALF_WIDTH][..right_width],
            None,
            0,
            &mut |sum, terms| {
                right
                    .entry(sum)
                    .and_modify(|choices: &mut Suffixes| choices.insert(terms))
                    .or_insert(Suffixes {
                        last: terms,
                        previous: None,
                    });
            },
        );
        Ok(Self {
            curve,
            summands,
            left,
            negative_left,
            right,
        })
    }

    /// Find one exact non-cancelling signed row per affine query, if one
    /// exists. Infinity lanes are skipped, as in the shared collector.
    pub fn decompose_batch(
        &self,
        summands: u8,
        targets: &[Option<Point>],
    ) -> Result<Vec<Option<MultiSignedRelation>>> {
        if summands != self.summands {
            return Err(Error::Invalid("half-sum index arity mismatch"));
        }
        let mut scratch = BatchScratch::default();
        targets
            .iter()
            .map(|&target| {
                if !self.curve.contains(target) {
                    return Err(Error::Invalid("query point is outside the curve"));
                }
                target.map_or(Ok(None), |point| self.decompose(point, &mut scratch))
            })
            .collect()
    }

    fn decompose(
        &self,
        target: Point,
        scratch: &mut BatchScratch,
    ) -> Result<Option<MultiSignedRelation>> {
        let arity = usize::from(self.summands);
        let split = arity / 2;
        let mut residuals = [None; LOOKUP_CHUNK];
        for (prefixes, steps) in self
            .left
            .chunks(LOOKUP_CHUNK)
            .zip(self.negative_left.chunks(LOOKUP_CHUNK))
        {
            let residuals = &mut residuals[..steps.len()];
            residuals.fill(Some(target));
            self.curve.batch_add_inner(residuals, steps, scratch);
            for (prefix, residual) in prefixes.iter().zip(residuals) {
                if let Some(suffix) = self
                    .right
                    .get(residual)
                    .and_then(|choices| choices.compatible(prefix[split - 1]))
                {
                    let mut terms = [SignedTerm::default(); MAX_SUMMANDS];
                    for (term, &code) in terms
                        .iter_mut()
                        .zip(prefix[..split].iter().chain(&suffix[..arity - split]))
                    {
                        *term = SignedTerm {
                            index: usize::from(code / 2),
                            negative: code & 1 != 0,
                        };
                    }
                    return MultiSignedRelation::new(&terms[..arity]).map(Some);
                }
            }
        }
        Ok(None)
    }
}

fn enumerate_halves<const B: u32>(
    curve: Curve<B>,
    signed: &[Option<Point>],
    terms: &mut [u16],
    sum: Option<Point>,
    depth: usize,
    visit: &mut impl FnMut(Option<Point>, Half),
) {
    if depth == terms.len() {
        let mut half = [0; HALF_WIDTH];
        half[..depth].copy_from_slice(terms);
        visit(sum, half);
        return;
    }
    let least = if depth == 0 { 0 } else { terms[depth - 1] };
    for (code, &point) in (least..).zip(signed.iter().skip(usize::from(least))) {
        if point.is_none() || (depth > 0 && code == least ^ 1) {
            continue;
        }
        terms[depth] = code;
        enumerate_halves(
            curve,
            signed,
            terms,
            curve.add_inner(sum, point),
            depth + 1,
            visit,
        );
    }
}
