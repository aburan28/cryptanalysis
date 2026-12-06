use crate::field::{is_prime, mul_mod, F};
use crate::pair_index::KeyHasher;
use crate::solve::{hasse_cofactor, SplitMix64};
use crate::split_cubic::split_generator;
use crate::{
    Backend, BatchScratch, Curve, Error, FactorBase, FactorBaseEncoding, MultiSignedRelation,
    Point, Result, SignedTerm,
};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::hash::BuildHasherDefault;

/// Validated order-three automorphism on a prime-order subgroup of a toy
/// curve with `a = 0`. Its eigenvalue is checked by point multiplication.
#[derive(Clone, Copy)]
pub struct CubicAction<const B: u32> {
    pub(crate) curve: Curve<B>,
    pub(crate) order: u64,
    pub(crate) generator: Point,
    omega: [u64; 3],
    eigenvalue: [u64; 3],
    cofactor: u64,
}

impl<const B: u32> CubicAction<B> {
    /// Set up the subgroup action given an oriented field cube root and its
    /// scalar eigenvalue. This bounded evaluator accepts fields up to 19 bits.
    pub fn new(
        curve: Curve<B>,
        order: u64,
        generator: Point,
        omega: u64,
        eigenvalue: u64,
    ) -> Result<Self> {
        let p = curve.modulus();
        if B > 19
            || curve.coefficients().0 != 0
            || !(5..=2 * p).contains(&order)
            || !is_prime(order)
            || !(2..p).contains(&omega)
            || F::<B>::pow(omega, 3) != 1
            || !(2..order).contains(&eigenvalue)
        {
            return Err(Error::Invalid("invalid toy cubic action parameters"));
        }
        let rotated = curve.point(F::<B>::mul(omega, generator.x()), generator.y())?;
        if curve.mul(Some(generator), order)?.is_some()
            || curve.mul(Some(generator), eigenvalue)? != Some(rotated)
        {
            return Err(Error::Invalid("cubic action does not match the subgroup"));
        }
        let cofactor = hasse_cofactor(p, order)
            .filter(|&h| h % order != 0)
            .ok_or(Error::Invalid("cubic action needs a certified cofactor"))?;
        Ok(Self {
            curve,
            order,
            generator,
            omega: [1, omega, F::<B>::sq(omega)],
            eigenvalue: [1, eigenvalue, mul_mod(eigenvalue, eigenvalue, order)],
            cofactor,
        })
    }

    /// Canonical abscissa, rotation and sign for a checked, finite
    /// subgroup point. The sign bit is true when the ordinate is negated.
    pub fn normalize(&self, point: Point) -> (u64, usize, bool) {
        let x = point.x();
        let x1 = F::<B>::mul(x, self.omega[1]);
        let x2 = F::<B>::mul(x, self.omega[2]);
        let (x, rotation) = if x <= x1 && x <= x2 {
            (x, 0)
        } else if x1 <= x2 {
            (x1, 1)
        } else {
            (x2, 2)
        };
        (x, rotation, point.y() > self.curve.modulus() / 2)
    }

    pub(crate) fn rotate(&self, point: Point, rotation: usize) -> Result<Point> {
        self.curve
            .point(F::<B>::mul(point.x(), self.omega[rotation]), point.y())
    }

    /// Map a rotation index to its checked scalar eigenvalue power.
    pub fn eigenvalue_power(&self, rotation: usize) -> u64 {
        self.eigenvalue[rotation % 3]
    }

    pub(crate) fn has_full_group(&self) -> bool {
        self.cofactor == 1
    }

    pub(crate) fn columns(&self, base: &FactorBase<B>) -> Result<OrbitColumns> {
        let points = base.representatives();
        if base.curve() != self.curve || points.len() > 4096 || points.len() % 3 != 0 {
            return Err(Error::Invalid("invalid cubic pair-index base"));
        }
        let count = points.len() / 3;
        let mut ids = BTreeMap::new();
        let mut groups = vec![[0; 3]; count];
        let mut filled = vec![[false; 3]; count];
        let mut projection = Vec::with_capacity(points.len());
        let mut orientation = Vec::with_capacity(points.len());
        for (i, &point) in points.iter().enumerate() {
            let (key, inverse_rotation, negative) = self.normalize(point);
            if key == 0 || negative || point.y() == 0 {
                return Err(Error::Invalid(
                    "cubic pair index needs free canonical orbits",
                ));
            }
            let next = ids.len();
            let group = *ids.entry(key).or_insert(next);
            if group >= count {
                return Err(Error::Invalid("factor base lacks complete cubic orbits"));
            }
            let rotation = (3 - inverse_rotation) % 3;
            groups[group][rotation] = i;
            filled[group][rotation] = true;
            projection.push((group, self.eigenvalue[rotation]));
            orientation.push((group, rotation));
        }
        if filled.iter().flatten().any(|&present| !present) {
            return Err(Error::Invalid("factor base lacks complete cubic orbits"));
        }
        for columns in &groups {
            let y = points[columns[0]].y();
            if columns.iter().any(|&i| points[i].y() != y) {
                return Err(Error::Invalid("inconsistent cubic orbit ordinate"));
            }
        }
        Ok(OrbitColumns {
            groups,
            projection,
            orientation,
        })
    }

    /// Build the orbit-closed split-torus base by lifting one abscissa per
    /// cubic coset and clearing the certified cofactor.
    pub fn torus_base(&self, degree: u32) -> Result<FactorBase<B>> {
        let degree = u64::from(degree);
        if !(3..=4096).contains(&degree) || degree % 3 != 0 || (F::<B>::P - 1) % degree != 0 {
            return Err(Error::Invalid(
                "split torus order must divide p-1 and contain cube roots",
            ));
        }
        let step = split_generator::<B>(degree)?;
        let mut x = 1;
        let mut points = Vec::new();
        let mut seen = BTreeSet::new();
        for _ in 0..degree / 3 {
            self.try_orbit(x, &mut seen, &mut points)?;
            x = F::<B>::mul(x, step);
        }
        self.assemble(points, degree as usize)
    }

    /// Build a random base of the requested signed width with the same
    /// orbit closure and cofactor clearing as the torus base.
    pub fn random_base(&self, width: usize, seed: u64, max_draws: u64) -> Result<FactorBase<B>> {
        if width == 0 || width > 4096 || width % 3 != 0 || width as u64 > (self.order - 1) / 2 {
            return Err(Error::Invalid(
                "random cubic base needs an attainable width divisible by three",
            ));
        }
        let p = self.curve.modulus();
        let threshold = p.wrapping_neg() % p;
        let mut rng = SplitMix64(seed);
        let mut points = Vec::with_capacity(width);
        let mut seen = BTreeSet::new();
        for _ in 0..max_draws {
            let value = rng.next();
            if value >= threshold {
                self.try_orbit(value % p, &mut seen, &mut points)?;
                if points.len() == width {
                    return self.assemble(points, width);
                }
            }
        }
        Err(Error::ResourceLimit("random cubic orbit draw budget"))
    }

    fn try_orbit(&self, x: u64, seen: &mut BTreeSet<u64>, points: &mut Vec<Point>) -> Result<()> {
        let Some(point) = self.curve.lift_x(x)? else {
            return Ok(());
        };
        let point = if self.cofactor == 1 {
            point
        } else {
            let Some(cleared) = self.curve.mul_inner(Some(point), self.cofactor) else {
                return Ok(());
            };
            cleared
        };
        let (key, _, negative) = self.normalize(point);
        if key != 0 && seen.insert(key) {
            let y = if negative {
                F::<B>::sub(0, point.y())
            } else {
                point.y()
            };
            for multiplier in self.omega {
                points.push(self.curve.point(F::<B>::mul(key, multiplier), y)?);
            }
        }
        Ok(())
    }

    fn assemble(&self, points: Vec<Point>, root_count: usize) -> Result<FactorBase<B>> {
        FactorBase::assemble(
            self.curve,
            points,
            root_count,
            Vec::new(),
            None,
            FactorBaseEncoding::Direct,
            Backend::Scalar,
        )
    }
}

pub(crate) struct OrbitColumns {
    groups: Vec<[usize; 3]>,
    pub(crate) projection: Vec<(usize, u64)>,
    orientation: Vec<(usize, usize)>,
}

impl OrbitColumns {
    pub(crate) fn representatives(&self) -> impl Iterator<Item = usize> + '_ {
        self.groups.iter().map(|columns| columns[0])
    }

    pub(crate) fn rotations(&self) -> Vec<[usize; 3]> {
        self.orientation
            .iter()
            .map(|&(group, r)| {
                [
                    self.groups[group][r],
                    self.groups[group][(r + 1) % 3],
                    self.groups[group][(r + 2) % 3],
                ]
            })
            .collect()
    }
}

type Pair = [SignedTerm; 2];

/// Bounded pair table with one witness per rotation-and-negation class.
pub struct OrbitPairIndex<const B: u32> {
    pub(crate) action: CubicAction<B>,
    base: Vec<Point>,
    pub(crate) projection: Vec<(usize, u64)>,
    rotations: Vec<[usize; 3]>,
    table: HashMap<u64, (Pair, usize, bool), BuildHasherDefault<KeyHasher>>,
    constructed: usize,
}

impl<const B: u32> OrbitPairIndex<B> {
    /// Prepare all relative rotations of each pair of base orbits. Retain
    /// each expanded column's orbit index and checked eigenvalue weight.
    pub fn new(base: &FactorBase<B>, action: CubicAction<B>, max_pairs: usize) -> Result<Self> {
        let points = base.representatives();
        let count = points.len() / 3;
        let constructed = 3 * count * count;
        if points.len() > 4096 || constructed > max_pairs {
            return Err(Error::ResourceLimit("cubic pair index reservation"));
        }
        let columns = action.columns(base)?;
        let rotations = columns.rotations();
        let OrbitColumns {
            groups, projection, ..
        } = columns;
        let mut table =
            HashMap::with_capacity_and_hasher(constructed, BuildHasherDefault::default());
        let mut left = Vec::with_capacity(constructed);
        let mut right = Vec::with_capacity(constructed);
        let mut terms = Vec::with_capacity(constructed);
        for (i, first) in groups.iter().enumerate() {
            let a = first[0];
            for (j, second) in groups.iter().enumerate().skip(i) {
                for (relative, &b) in second.iter().enumerate() {
                    if i == j && relative == 2 {
                        continue;
                    }
                    for negative in [false, true] {
                        if a == b && negative {
                            continue;
                        }
                        left.push(Some(points[a]));
                        right.push(Some(if negative {
                            action.curve.neg_inner(points[b])
                        } else {
                            points[b]
                        }));
                        terms.push([
                            SignedTerm {
                                index: a,
                                negative: false,
                            },
                            SignedTerm { index: b, negative },
                        ]);
                    }
                }
            }
        }
        debug_assert_eq!(terms.len(), constructed);
        action
            .curve
            .batch_add_inner(&mut left, &right, &mut BatchScratch::default());
        for (point, pair) in left.into_iter().zip(terms) {
            if let Some(point) = point {
                let (x, rotation, negative) = action.normalize(point);
                table.entry(x).or_insert((pair, rotation, negative));
            }
        }
        Ok(Self {
            action,
            base: points.to_vec(),
            projection,
            rotations,
            table,
            constructed,
        })
    }

    /// Number of raw pair additions and distinct rotation-and-negation keys.
    pub fn sizes(&self) -> (usize, usize) {
        (self.constructed, self.table.len())
    }

    pub(crate) fn matches(&self, base: &FactorBase<B>, order: u64, generator: Point) -> bool {
        self.action.curve == base.curve()
            && self.action.order == order
            && self.action.generator == generator
            && self.base == base.representatives()
    }

    /// Look up a finite, checked target on this index's curve.
    pub fn decompose(&self, target: Point) -> Result<Option<MultiSignedRelation>> {
        if !self.action.curve.contains(Some(target)) {
            return Err(Error::Invalid("orbit residual is off curve"));
        }
        let (key, rotation, negative) = self.action.normalize(target);
        let Some(&(mut pair, source_rotation, source_negative)) = self.table.get(&key) else {
            return Ok(None);
        };
        let step = (source_rotation + 3 - rotation) % 3;
        for term in &mut pair {
            term.index = self.rotations[term.index][step];
            term.negative ^= source_negative ^ negative;
        }
        Ok(Some(MultiSignedRelation::new(&pair)?))
    }
}
