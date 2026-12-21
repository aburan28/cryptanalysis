//! Exact, counted primitives for membership bases and same-labelled transport.
//!
//! This module deliberately implements only small, checkable building blocks:
//! sparse large-prime elimination, prime-modulus rank ledgers, multiplicative
//! Kummer characters, explicitly enumerated binary PKM towers, rational
//! 2-isogenies, 2-torsion square classes, and point-wise transport checks.
//!
//! # Scope and gaps
//!
//! * There is no F4/other polynomial-system solver and no full PKM attack.
//! * Towers are binary Kummer towers of height at most [`MAX_TOWER_HEIGHT`];
//!   they are not general auxiliary-isogeny or Riemann--Roch presentations.
//! * Only the explicit short-Weierstrass rational 2-isogeny below is supported.
//!   There is no isogeny-volcano level, orientation, or walk implementation.
//! * Same-labelled transport is not native-base equivalence. Every point and
//!   target must be mapped explicitly, and both relation equations are checked.
//!
//! All arithmetic uses `std` only. Multiplication is widened to `u128`, so the
//! full odd-prime `u64` range is supported without wrapping additions.

#![deny(warnings)]
#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::error::Error;
use std::fmt;

/// Largest explicitly enumerated binary PKM tower (`65_536` abscissae).
pub const MAX_TOWER_HEIGHT: u32 = 16;

/// Human-readable capability boundaries; these are not optional feature flags.
pub const SUPPORT_GAPS: &[&str] = &[
    "no F4 or other polynomial-system solver",
    "no full PKM relation collection, linear algebra, or target descent",
    "no general auxiliary-isogeny or Riemann-Roch tower",
    "no volcano level, orientation, or isogeny-walk support",
    "no transport without explicit point and target maps",
];

/// Invalid parameters, failed certificates, or cost-ledger overflow.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TransportError(pub String);

impl fmt::Display for TransportError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl Error for TransportError {}

fn invalid(message: impl Into<String>) -> TransportError {
    TransportError(message.into())
}

/// Counts semantic operations rather than wall time or estimated cycles.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OperationCount {
    pub additions: u64,
    pub subtractions: u64,
    pub multiplications: u64,
    pub inversions: u64,
    pub exponentiations: u64,
    pub group_additions: u64,
    pub group_doubles: u64,
    pub probes: u64,
    pub rejected_probes: u64,
}

impl OperationCount {
    /// Checked accumulation; no ledger counter silently wraps.
    pub fn checked_add_assign(&mut self, rhs: Self) -> Result<(), TransportError> {
        macro_rules! accumulate {
            ($field:ident) => {
                self.$field = self.$field.checked_add(rhs.$field).ok_or_else(|| {
                    invalid(concat!("operation counter overflow: ", stringify!($field)))
                })?;
            };
        }
        accumulate!(additions);
        accumulate!(subtractions);
        accumulate!(multiplications);
        accumulate!(inversions);
        accumulate!(exponentiations);
        accumulate!(group_additions);
        accumulate!(group_doubles);
        accumulate!(probes);
        accumulate!(rejected_probes);
        Ok(())
    }

    /// Sum of the individual counters. This is an accounting total, not a
    /// calibrated cost model: inversions and group operations are not weighted.
    pub fn raw_total(self) -> Result<u64, TransportError> {
        [
            self.additions,
            self.subtractions,
            self.multiplications,
            self.inversions,
            self.exponentiations,
            self.group_additions,
            self.group_doubles,
            self.probes,
            self.rejected_probes,
        ]
        .into_iter()
        .try_fold(0u64, |sum, value| {
            sum.checked_add(value)
                .ok_or_else(|| invalid("raw operation total overflow"))
        })
    }
}

fn tick(counter: &mut u64, label: &str) {
    *counter = counter.checked_add(1).expect(label);
}

/// Prime field with checked canonical representatives and an operation ledger.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CountedField {
    modulus: u64,
    ops: OperationCount,
}

impl CountedField {
    /// Constructs a field after deterministic all-`u64` Miller--Rabin testing.
    pub fn new(modulus: u64) -> Result<Self, TransportError> {
        if modulus < 3 || modulus.is_multiple_of(2) || !is_prime_u64(modulus) {
            return Err(invalid(format!("modulus {modulus} is not an odd prime")));
        }
        Ok(Self {
            modulus,
            ops: OperationCount::default(),
        })
    }

    pub fn modulus(&self) -> u64 {
        self.modulus
    }

    pub fn ops(&self) -> OperationCount {
        self.ops
    }

    pub fn take_ops(&mut self) -> OperationCount {
        std::mem::take(&mut self.ops)
    }

    pub fn canonical(&self, value: u64) -> u64 {
        value % self.modulus
    }

    pub fn add(&mut self, left: u64, right: u64) -> u64 {
        tick(&mut self.ops.additions, "field addition counter overflow");
        let p = self.modulus as u128;
        ((left as u128 % p + right as u128 % p) % p) as u64
    }

    pub fn sub(&mut self, left: u64, right: u64) -> u64 {
        tick(
            &mut self.ops.subtractions,
            "field subtraction counter overflow",
        );
        let p = self.modulus;
        let left = left % p;
        let right = right % p;
        if left >= right {
            left - right
        } else {
            p - (right - left)
        }
    }

    pub fn neg(&mut self, value: u64) -> u64 {
        self.sub(0, value)
    }

    pub fn mul(&mut self, left: u64, right: u64) -> u64 {
        tick(
            &mut self.ops.multiplications,
            "field multiplication counter overflow",
        );
        mul_mod(left, right, self.modulus)
    }

    pub fn square(&mut self, value: u64) -> u64 {
        self.mul(value, value)
    }

    pub fn pow(&mut self, mut base: u64, mut exponent: u64) -> u64 {
        tick(
            &mut self.ops.exponentiations,
            "field exponentiation counter overflow",
        );
        let p = self.modulus;
        let mut result = 1;
        base %= p;
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = self.mul(result, base);
            }
            exponent >>= 1;
            if exponent != 0 {
                base = self.square(base);
            }
        }
        result
    }

    pub fn inverse(&mut self, value: u64) -> Result<u64, TransportError> {
        let value = value % self.modulus;
        if value == 0 {
            return Err(invalid("attempted to invert zero"));
        }
        tick(&mut self.ops.inversions, "field inversion counter overflow");
        Ok(self.pow(value, self.modulus - 2))
    }

    /// Tonelli--Shanks with the smaller root as the canonical representative.
    pub fn sqrt(&mut self, value: u64) -> Option<u64> {
        let p = self.modulus;
        let value = value % p;
        if value == 0 {
            return Some(0);
        }
        if self.pow(value, (p - 1) / 2) != 1 {
            return None;
        }
        if p % 4 == 3 {
            let root = self.pow(value, (p + 1) / 4);
            return Some(root.min(p - root));
        }
        let mut q = p - 1;
        let mut s = q.trailing_zeros();
        q >>= s;
        let mut z = 2;
        while self.pow(z, (p - 1) / 2) != p - 1 {
            z += 1;
        }
        let mut c = self.pow(z, q);
        let mut t = self.pow(value, q);
        let mut root = self.pow(value, q.div_ceil(2));
        while t != 1 {
            let mut i = 0;
            let mut t2 = t;
            while t2 != 1 {
                t2 = self.square(t2);
                i += 1;
                if i >= s {
                    return None;
                }
            }
            let b = self.pow(c, 1u64 << (s - i - 1));
            s = i;
            c = self.square(b);
            t = self.mul(t, c);
            root = self.mul(root, b);
        }
        Some(root.min(p - root))
    }
}

fn mul_mod(left: u64, right: u64, modulus: u64) -> u64 {
    ((left as u128 % modulus as u128) * (right as u128 % modulus as u128) % modulus as u128) as u64
}

fn pow_mod_uncounted(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1 % modulus;
    base %= modulus;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul_mod(result, base, modulus);
        }
        base = mul_mod(base, base, modulus);
        exponent >>= 1;
    }
    result
}

/// Deterministic Miller--Rabin primality for every unsigned 64-bit integer.
pub fn is_prime_u64(value: u64) -> bool {
    if value < 2 {
        return false;
    }
    for prime in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if value == prime {
            return true;
        }
        if value.is_multiple_of(prime) {
            return false;
        }
    }
    let mut odd = value - 1;
    let powers_of_two = odd.trailing_zeros();
    odd >>= powers_of_two;
    'witness: for base in [2, 325, 9_375, 28_178, 450_775, 9_780_504, 1_795_265_022] {
        let base = base % value;
        if base == 0 {
            continue;
        }
        let mut x = pow_mod_uncounted(base, odd, value);
        if x == 1 || x == value - 1 {
            continue;
        }
        for _ in 1..powers_of_two {
            x = mul_mod(x, x, value);
            if x == value - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Accounting categories for a future experiment; no performance is claimed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum CostStage {
    Setup,
    RejectedProbes,
    Matching,
    Memory,
    LinearAlgebra,
    Descent,
    Transport,
}

/// Full stage ledger with checked aggregation and a separate memory-cell count.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CostLedger {
    stages: BTreeMap<CostStage, OperationCount>,
    pub memory_cells: u64,
}

impl CostLedger {
    pub fn charge(&mut self, stage: CostStage, ops: OperationCount) -> Result<(), TransportError> {
        self.stages
            .entry(stage)
            .or_default()
            .checked_add_assign(ops)
    }

    pub fn charge_memory(&mut self, cells: u64) -> Result<(), TransportError> {
        self.memory_cells = self
            .memory_cells
            .checked_add(cells)
            .ok_or_else(|| invalid("memory ledger overflow"))?;
        Ok(())
    }

    pub fn stage(&self, stage: CostStage) -> OperationCount {
        self.stages.get(&stage).copied().unwrap_or_default()
    }

    pub fn total(&self) -> Result<OperationCount, TransportError> {
        self.stages
            .values()
            .try_fold(OperationCount::default(), |mut sum, &ops| {
                sum.checked_add_assign(ops)?;
                Ok(sum)
            })
    }
}

/// Sparse relation over a prime-order scalar field. Large-prime identifiers
/// are arbitrary nonzero labels and are not required to be actual primes.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PartialRelation {
    pub ordinary: Vec<(usize, u64)>,
    pub large_primes: Vec<(u64, u64)>,
}

/// Per-matcher exact operation and disposition ledger.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MatchingLedger {
    pub submitted: u64,
    pub initially_full: u64,
    pub emitted_full: u64,
    pub dependent: u64,
    pub eliminations: u64,
    pub retained_large_prime_pivots: usize,
    pub peak_retained_pivots: usize,
    pub peak_sparse_terms: usize,
    pub ops: OperationCount,
}

/// Online Gaussian large-prime matching over the prime relation modulus.
///
/// Pivot rows are normalized to coefficient one. Combining two rows therefore
/// preserves their exact scalar relation; unmatched pivot rows remain available
/// through [`LargePrimeMatcher::unmatched_rows`]. A full emitted row may still
/// be linearly dependent on earlier full rows; use [`RelationRank`] for rank.
#[derive(Clone, Debug)]
pub struct LargePrimeMatcher {
    field: CountedField,
    pivots: BTreeMap<u64, PartialRelation>,
    ledger: MatchingLedger,
}

impl LargePrimeMatcher {
    pub fn new(relation_modulus: u64) -> Result<Self, TransportError> {
        Ok(Self {
            field: CountedField::new(relation_modulus)?,
            pivots: BTreeMap::new(),
            ledger: MatchingLedger::default(),
        })
    }

    pub fn ledger(&self) -> MatchingLedger {
        let mut ledger = self.ledger;
        ledger.retained_large_prime_pivots = self.pivots.len();
        ledger.ops = self.field.ops();
        ledger
    }

    pub fn unmatched_rows(&self) -> &BTreeMap<u64, PartialRelation> {
        &self.pivots
    }

    /// Inserts one row and emits a full row precisely when all large-prime
    /// coefficients cancel. Zero rows are reported as dependence, not matches.
    pub fn insert(
        &mut self,
        relation: &PartialRelation,
    ) -> Result<Option<PartialRelation>, TransportError> {
        tick(
            &mut self.ledger.submitted,
            "submitted relation counter overflow",
        );
        tick(
            &mut self.field.ops.probes,
            "relation probe counter overflow",
        );
        if relation.large_primes.is_empty() {
            tick(
                &mut self.ledger.initially_full,
                "full input counter overflow",
            );
        }
        let mut work = self.normalize(relation)?;
        loop {
            let Some(&(label, _)) = work.large_primes.first() else {
                self.ledger.ops = self.field.ops();
                if work.ordinary.is_empty() {
                    tick(
                        &mut self.ledger.dependent,
                        "dependent relation counter overflow",
                    );
                    tick(
                        &mut self.field.ops.rejected_probes,
                        "rejected probe counter overflow",
                    );
                    return Ok(None);
                }
                tick(
                    &mut self.ledger.emitted_full,
                    "emitted relation counter overflow",
                );
                return Ok(Some(work));
            };
            if let Some(pivot) = self.pivots.get(&label).cloned() {
                let factor = work.large_primes[0].1;
                work = self.combine(&work, &pivot, factor)?;
                tick(
                    &mut self.ledger.eliminations,
                    "large-prime elimination counter overflow",
                );
            } else {
                let inverse = self.field.inverse(work.large_primes[0].1)?;
                work = self.scale(&work, inverse)?;
                self.ledger.peak_sparse_terms = self
                    .ledger
                    .peak_sparse_terms
                    .max(work.ordinary.len() + work.large_primes.len());
                self.pivots.insert(label, work);
                self.ledger.retained_large_prime_pivots = self.pivots.len();
                self.ledger.peak_retained_pivots =
                    self.ledger.peak_retained_pivots.max(self.pivots.len());
                self.ledger.ops = self.field.ops();
                return Ok(None);
            }
        }
    }

    fn normalize(&mut self, relation: &PartialRelation) -> Result<PartialRelation, TransportError> {
        let mut ordinary = BTreeMap::<usize, u64>::new();
        for &(column, coefficient) in &relation.ordinary {
            let old = ordinary.get(&column).copied().unwrap_or(0);
            ordinary.insert(column, self.field.add(old, coefficient));
        }
        let mut large_primes = BTreeMap::<u64, u64>::new();
        for &(label, coefficient) in &relation.large_primes {
            if label == 0 {
                return Err(invalid("large-prime label zero is reserved"));
            }
            let old = large_primes.get(&label).copied().unwrap_or(0);
            large_primes.insert(label, self.field.add(old, coefficient));
        }
        Ok(PartialRelation {
            ordinary: ordinary
                .into_iter()
                .filter(|&(_, value)| value != 0)
                .collect(),
            large_primes: large_primes
                .into_iter()
                .filter(|&(_, value)| value != 0)
                .collect(),
        })
    }

    fn scale(
        &mut self,
        relation: &PartialRelation,
        scale: u64,
    ) -> Result<PartialRelation, TransportError> {
        let mut output = PartialRelation::default();
        for &(column, coefficient) in &relation.ordinary {
            let value = self.field.mul(coefficient, scale);
            if value != 0 {
                output.ordinary.push((column, value));
            }
        }
        for &(label, coefficient) in &relation.large_primes {
            let value = self.field.mul(coefficient, scale);
            if value != 0 {
                output.large_primes.push((label, value));
            }
        }
        Ok(output)
    }

    fn combine(
        &mut self,
        relation: &PartialRelation,
        pivot: &PartialRelation,
        factor: u64,
    ) -> Result<PartialRelation, TransportError> {
        fn merge(
            field: &mut CountedField,
            left: &[(usize, u64)],
            right: &[(usize, u64)],
            factor: u64,
        ) -> Vec<(usize, u64)> {
            let mut values: BTreeMap<usize, u64> = left.iter().copied().collect();
            for &(column, coefficient) in right {
                let product = field.mul(factor, coefficient);
                let old = values.get(&column).copied().unwrap_or(0);
                let next = field.sub(old, product);
                if next == 0 {
                    values.remove(&column);
                } else {
                    values.insert(column, next);
                }
            }
            values
                .into_iter()
                .filter(|&(_, value)| value != 0)
                .collect()
        }
        let ordinary = merge(&mut self.field, &relation.ordinary, &pivot.ordinary, factor);
        let mut large_primes: BTreeMap<u64, u64> = relation.large_primes.iter().copied().collect();
        for &(label, coefficient) in &pivot.large_primes {
            let product = self.field.mul(factor, coefficient);
            let old = large_primes.get(&label).copied().unwrap_or(0);
            let next = self.field.sub(old, product);
            if next == 0 {
                large_primes.remove(&label);
            } else {
                large_primes.insert(label, next);
            }
        }
        Ok(PartialRelation {
            ordinary,
            large_primes: large_primes
                .into_iter()
                .filter(|&(_, value)| value != 0)
                .collect(),
        })
    }
}

/// Exact sparse rank ledger over a prime relation modulus.
#[derive(Clone, Debug)]
pub struct RelationRank {
    field: CountedField,
    pivots: BTreeMap<usize, Vec<(usize, u64)>>,
    pub rows: u64,
    pub dependent_rows: u64,
    pub peak_sparse_terms: usize,
}

impl RelationRank {
    pub fn new(relation_modulus: u64) -> Result<Self, TransportError> {
        Ok(Self {
            field: CountedField::new(relation_modulus)?,
            pivots: BTreeMap::new(),
            rows: 0,
            dependent_rows: 0,
            peak_sparse_terms: 0,
        })
    }

    pub fn rank(&self) -> usize {
        self.pivots.len()
    }

    pub fn ops(&self) -> OperationCount {
        self.field.ops()
    }

    /// Adds a full row and returns whether it increased the certified rank.
    pub fn insert(&mut self, relation: &PartialRelation) -> Result<bool, TransportError> {
        if !relation.large_primes.is_empty() {
            return Err(invalid("rank tracker accepts full relations only"));
        }
        tick(&mut self.rows, "rank row counter overflow");
        let mut ordinary = BTreeMap::<usize, u64>::new();
        for &(column, coefficient) in &relation.ordinary {
            let old = ordinary.get(&column).copied().unwrap_or(0);
            ordinary.insert(column, self.field.add(old, coefficient));
        }
        let mut work: Vec<(usize, u64)> = ordinary
            .into_iter()
            .filter(|&(_, value)| value != 0)
            .collect();
        self.peak_sparse_terms = self.peak_sparse_terms.max(work.len());
        loop {
            let Some(&(lead, _)) = work.first() else {
                tick(
                    &mut self.dependent_rows,
                    "dependent rank row counter overflow",
                );
                return Ok(false);
            };
            if let Some(pivot) = self.pivots.get(&lead).cloned() {
                let factor = work[0].1;
                work = sparse_subtract(&mut self.field, &work, &pivot, factor);
            } else {
                let inverse = self.field.inverse(work[0].1)?;
                for entry in &mut work {
                    entry.1 = self.field.mul(entry.1, inverse);
                }
                self.pivots.insert(lead, work);
                return Ok(true);
            }
        }
    }
}

fn sparse_subtract(
    field: &mut CountedField,
    left: &[(usize, u64)],
    right: &[(usize, u64)],
    factor: u64,
) -> Vec<(usize, u64)> {
    let mut values: BTreeMap<usize, u64> = left.iter().copied().collect();
    for &(column, coefficient) in right {
        let product = field.mul(factor, coefficient);
        let old = values.get(&column).copied().unwrap_or(0);
        let next = field.sub(old, product);
        if next == 0 {
            values.remove(&column);
        } else {
            values.insert(column, next);
        }
    }
    values
        .into_iter()
        .filter(|&(_, value)| value != 0)
        .collect()
}

/// Result of evaluating the exact multiplicative Kummer character.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MembershipResult {
    pub member: bool,
    /// `(x / scale)^kappa`; zero is used for `x = 0` and is not a member.
    pub character: u64,
}

/// The two finite multiplicative cosets that are often both called Kummer sets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KummerCosetKind {
    /// `scale * mu_degree`, the size-`degree` set used by the small PKM tower.
    RootsOfUnity,
    /// `scale * (F_p^*)^degree`, a size-`(p-1)/degree` power-residue coset.
    PowerResidues,
}

/// Exact membership in one of two explicitly distinguished Kummer cosets.
#[derive(Clone, Debug)]
pub struct KummerMembership {
    field: CountedField,
    pub degree: u64,
    pub scale: u64,
    pub kind: KummerCosetKind,
    /// Algebraic membership exponent: `degree` for roots of unity and
    /// `(p-1)/degree` for degree-th power residues.
    pub kappa: u64,
    scale_inverse: u64,
}

impl KummerMembership {
    /// Membership in `scale * mu_degree`; `z^degree = 1` is the exact test.
    pub fn new(field: CountedField, degree: u64, scale: u64) -> Result<Self, TransportError> {
        Self::with_kind(field, degree, scale, KummerCosetKind::RootsOfUnity)
    }

    /// Membership in `scale * (F_p^*)^degree`, tested by the power-residue
    /// character `z^((p-1)/degree) = 1`. This is a different, larger set.
    pub fn power_residues(
        field: CountedField,
        degree: u64,
        scale: u64,
    ) -> Result<Self, TransportError> {
        Self::with_kind(field, degree, scale, KummerCosetKind::PowerResidues)
    }

    pub fn with_kind(
        mut field: CountedField,
        degree: u64,
        scale: u64,
        kind: KummerCosetKind,
    ) -> Result<Self, TransportError> {
        let p = field.modulus();
        if degree == 0 || !(p - 1).is_multiple_of(degree) {
            return Err(invalid("Kummer degree must be a positive divisor of p - 1"));
        }
        let scale = field.canonical(scale);
        let scale_inverse = field.inverse(scale)?;
        let kappa = match kind {
            KummerCosetKind::RootsOfUnity => degree,
            KummerCosetKind::PowerResidues => (p - 1) / degree,
        };
        Ok(Self {
            field,
            degree,
            scale,
            kind,
            kappa,
            scale_inverse,
        })
    }

    /// Evaluates the exact character for the declared coset kind. This does
    /// not claim to optimize polynomial-system solving.
    pub fn contains(&mut self, value: u64) -> MembershipResult {
        let normalized = self.field.mul(value, self.scale_inverse);
        let character = if normalized == 0 {
            0
        } else {
            self.field.pow(normalized, self.kappa)
        };
        MembershipResult {
            member: character == 1,
            character,
        }
    }

    pub fn ops(&self) -> OperationCount {
        self.field.ops()
    }
}

/// Explicit binary PKM tower `x = scale*y_0`, `y_(j+1) = y_j^2`,
/// `y_(height-1)^2 = 1`. The enumerated set is `scale * mu_(2^height)`.
#[derive(Clone, Debug)]
pub struct SmallPkmTower {
    field: CountedField,
    pub height: u32,
    pub scale: u64,
    abscissae: Vec<u64>,
}

impl SmallPkmTower {
    /// Deterministically finds an exact `2^height`-th root of unity.
    pub fn new(field: CountedField, height: u32, scale: u64) -> Result<Self, TransportError> {
        if height > MAX_TOWER_HEIGHT {
            return Err(invalid(format!("tower height exceeds {MAX_TOWER_HEIGHT}")));
        }
        let p = field.modulus();
        let size = 1u64 << height;
        if !(p - 1).is_multiple_of(size) {
            return Err(invalid("binary tower size does not divide p - 1"));
        }
        let mut generator = None;
        for base in 2..p {
            let candidate = pow_mod_uncounted(base, (p - 1) / size, p);
            if size == 1 || pow_mod_uncounted(candidate, size / 2, p) != 1 {
                generator = Some(candidate);
                break;
            }
        }
        Self::with_generator(
            field,
            height,
            scale,
            generator.ok_or_else(|| invalid("no tower generator"))?,
        )
    }

    /// Constructs a tower with an independently supplied root and checks its
    /// exact order before enumerating any abscissae.
    pub fn with_generator(
        mut field: CountedField,
        height: u32,
        scale: u64,
        generator: u64,
    ) -> Result<Self, TransportError> {
        if height > MAX_TOWER_HEIGHT {
            return Err(invalid(format!("tower height exceeds {MAX_TOWER_HEIGHT}")));
        }
        let p = field.modulus();
        let size = 1u64 << height;
        if !(p - 1).is_multiple_of(size) {
            return Err(invalid("binary tower size does not divide p - 1"));
        }
        let scale = field.canonical(scale);
        if scale == 0 {
            return Err(invalid("Kummer tower scale cannot be zero"));
        }
        let generator = field.canonical(generator);
        if field.pow(generator, size) != 1 || (size > 1 && field.pow(generator, size / 2) == 1) {
            return Err(invalid(
                "tower generator does not have the declared exact order",
            ));
        }
        let mut abscissae = Vec::with_capacity(1usize << height);
        let mut root = 1;
        for _ in 0..size {
            abscissae.push(field.mul(scale, root));
            root = field.mul(root, generator);
        }
        abscissae.sort_unstable();
        abscissae.dedup();
        if abscissae.len() != size as usize {
            return Err(invalid("tower enumeration collapsed"));
        }
        Ok(Self {
            field,
            height,
            scale,
            abscissae,
        })
    }

    pub fn abscissae(&self) -> &[u64] {
        &self.abscissae
    }

    pub fn ops(&self) -> OperationCount {
        self.field.ops()
    }

    /// Verifies a complete level path without consulting the enumerated list.
    /// `path` contains `[y_0, ..., y_(height-1)]`.
    pub fn verify_path(&mut self, value: u64, path: &[u64]) -> Result<bool, TransportError> {
        if path.len() != self.height as usize {
            return Err(invalid("tower path length must equal height"));
        }
        if self.height == 0 {
            return Ok(value % self.field.modulus() == self.scale);
        }
        if self.field.mul(self.scale, path[0]) != value % self.field.modulus() {
            return Ok(false);
        }
        for pair in path.windows(2) {
            if self.field.square(pair[0]) != pair[1] {
                return Ok(false);
            }
        }
        Ok(self.field.square(path[path.len() - 1]) == 1)
    }

    /// Finds a deterministic path by inverting the binary chain in the small
    /// enumerated tower. This is a toy witness extractor, not a root solver.
    pub fn membership_path(&self, value: u64) -> Option<Vec<u64>> {
        let p = self.field.modulus();
        let mut candidates = vec![1];
        for _ in 0..self.height {
            let mut next = Vec::with_capacity(candidates.len() * 2);
            for &top in &candidates {
                // Only small fields need path extraction; inversion below uses
                // square roots on a fresh uncounted mathematical copy.
                let mut field = CountedField::new(p).ok()?;
                let lower = field.sqrt(top)?;
                next.push(lower);
                if lower != 0 {
                    next.push(p - lower);
                }
            }
            candidates = next;
        }
        candidates.sort_unstable();
        candidates.dedup();
        candidates
            .into_iter()
            .find(|&root| mul_mod(self.scale, root, p) == value % p)
            .map(|root| {
                let mut path = vec![root];
                for _ in 1..self.height {
                    let next = mul_mod(path[path.len() - 1], path[path.len() - 1], p);
                    path.push(next);
                }
                path
            })
    }
}

/// Short Weierstrass curve over one fixed odd-prime field.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShortWeierstrass {
    pub modulus: u64,
    pub a: u64,
    pub b: u64,
}

impl ShortWeierstrass {
    pub fn new(field: &mut CountedField, a: u64, b: u64) -> Result<Self, TransportError> {
        let modulus = field.modulus();
        let curve = Self {
            modulus,
            a: a % modulus,
            b: b % modulus,
        };
        curve.validate(field)?;
        Ok(curve)
    }

    pub fn validate(&self, field: &mut CountedField) -> Result<(), TransportError> {
        self.check_field(field)?;
        let a2 = field.square(self.a);
        let a3 = field.mul(a2, self.a);
        let four_a3 = field.mul(4, a3);
        let b2 = field.square(self.b);
        let twenty_seven_b2 = field.mul(27, b2);
        if field.add(four_a3, twenty_seven_b2) == 0 {
            return Err(invalid("singular short Weierstrass curve"));
        }
        Ok(())
    }

    fn check_field(&self, field: &CountedField) -> Result<(), TransportError> {
        if self.modulus != field.modulus() {
            return Err(invalid("curve and counted field have different moduli"));
        }
        Ok(())
    }

    pub fn rhs(&self, field: &mut CountedField, x: u64) -> Result<u64, TransportError> {
        self.check_field(field)?;
        let x2 = field.square(x);
        let x3 = field.mul(x2, x);
        let ax = field.mul(self.a, x);
        let cubic_plus_linear = field.add(x3, ax);
        Ok(field.add(cubic_plus_linear, self.b))
    }

    pub fn contains(&self, field: &mut CountedField, point: Point) -> Result<bool, TransportError> {
        self.check_field(field)?;
        match point {
            Point::Infinity => Ok(true),
            Point::Affine { x, y } => {
                if x >= self.modulus || y >= self.modulus {
                    return Ok(false);
                }
                Ok(field.square(y) == self.rhs(field, x)?)
            }
        }
    }

    pub fn add(
        &self,
        field: &mut CountedField,
        left: Point,
        right: Point,
    ) -> Result<Point, TransportError> {
        self.check_field(field)?;
        if !self.contains(field, left)? || !self.contains(field, right)? {
            return Err(invalid("point addition input is not on the source curve"));
        }
        match (left, right) {
            (Point::Infinity, point) | (point, Point::Infinity) => Ok(point),
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 && field.add(y1, y2) == 0 {
                    return Ok(Point::Infinity);
                }
                let doubling = x1 == x2;
                let (numerator, denominator) = if doubling {
                    tick(
                        &mut field.ops.group_doubles,
                        "group-double counter overflow",
                    );
                    let x_squared = field.square(x1);
                    let three_x_squared = field.mul(3, x_squared);
                    (field.add(three_x_squared, self.a), field.mul(2, y1))
                } else {
                    (field.sub(y2, y1), field.sub(x2, x1))
                };
                tick(
                    &mut field.ops.group_additions,
                    "group-addition counter overflow",
                );
                let inverse_denominator = field.inverse(denominator)?;
                let slope = field.mul(numerator, inverse_denominator);
                let slope_squared = field.square(slope);
                let x3_minus_x1 = field.sub(slope_squared, x1);
                let x3 = field.sub(x3_minus_x1, x2);
                let x1_minus_x3 = field.sub(x1, x3);
                let y3_numerator = field.mul(slope, x1_minus_x3);
                let y3 = field.sub(y3_numerator, y1);
                Ok(Point::Affine { x: x3, y: y3 })
            }
        }
    }

    pub fn neg(&self, field: &mut CountedField, point: Point) -> Result<Point, TransportError> {
        self.check_field(field)?;
        match point {
            Point::Infinity => Ok(Point::Infinity),
            Point::Affine { x, y } => Ok(Point::Affine { x, y: field.neg(y) }),
        }
    }

    pub fn scalar_mul(
        &self,
        field: &mut CountedField,
        mut scalar: u64,
        point: Point,
    ) -> Result<Point, TransportError> {
        let mut result = Point::Infinity;
        let mut addend = point;
        while scalar != 0 {
            if scalar & 1 == 1 {
                result = self.add(field, result, addend)?;
            }
            scalar >>= 1;
            if scalar != 0 {
                addend = self.add(field, addend, addend)?;
            }
        }
        Ok(result)
    }
}

/// Affine point or identity; coordinates are canonical field representatives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

/// Explicit normalized Vélu 2-isogeny with kernel `{O, (kernel_x, 0)}`:
/// `x' = x + t/(x-r)`, `y' = y(1-t/(x-r)^2)`, `t = 3r^2+a`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TwoIsogenyCertificate {
    pub source: ShortWeierstrass,
    pub destination: ShortWeierstrass,
    pub kernel_x: u64,
    pub t: u64,
}

impl TwoIsogenyCertificate {
    pub fn new(
        field: &mut CountedField,
        source: ShortWeierstrass,
        kernel_x: u64,
    ) -> Result<Self, TransportError> {
        source.check_field(field)?;
        let kernel_x = field.canonical(kernel_x);
        if source.rhs(field, kernel_x)? != 0 {
            return Err(invalid(
                "declared kernel abscissa is not rational 2-torsion",
            ));
        }
        let r2 = field.square(kernel_x);
        let three_r2 = field.mul(3, r2);
        let t = field.add(three_r2, source.a);
        let five_t = field.mul(5, t);
        let a_destination = field.sub(source.a, five_t);
        let rt = field.mul(kernel_x, t);
        let seven_rt = field.mul(7, rt);
        let b_destination = field.sub(source.b, seven_rt);
        let destination = ShortWeierstrass::new(field, a_destination, b_destination)?;
        let certificate = Self {
            source,
            destination,
            kernel_x,
            t,
        };
        certificate.verify(field)?;
        Ok(certificate)
    }

    pub fn verify(&self, field: &mut CountedField) -> Result<(), TransportError> {
        self.source.validate(field)?;
        self.destination.validate(field)?;
        self.source.check_field(field)?;
        if self.source.rhs(field, self.kernel_x)? != 0 {
            return Err(invalid("isogeny kernel certificate lost its torsion root"));
        }
        let kernel_x_squared = field.square(self.kernel_x);
        let three_kernel_x_squared = field.mul(3, kernel_x_squared);
        let expected_t = field.add(three_kernel_x_squared, self.source.a);
        let five_t = field.mul(5, expected_t);
        let expected_a = field.sub(self.source.a, five_t);
        let kernel_t = field.mul(self.kernel_x, expected_t);
        let seven_kernel_t = field.mul(7, kernel_t);
        let expected_b = field.sub(self.source.b, seven_kernel_t);
        if self.t != expected_t
            || self.destination.a != expected_a
            || self.destination.b != expected_b
        {
            return Err(invalid("isogeny codomain or torsion parameter mismatch"));
        }
        Ok(())
    }

    pub fn map(&self, field: &mut CountedField, point: Point) -> Result<Point, TransportError> {
        self.verify(field)?;
        if !self.source.contains(field, point)? {
            return Err(invalid("isogeny input is not on its source curve"));
        }
        match point {
            Point::Infinity => Ok(Point::Infinity),
            Point::Affine { x, y } if x == self.kernel_x => {
                if y != 0 {
                    return Err(invalid("non-torsion pole in 2-isogeny"));
                }
                Ok(Point::Infinity)
            }
            Point::Affine { x, y } => {
                let delta = field.sub(x, self.kernel_x);
                let inverse = field.inverse(delta)?;
                let quotient = field.mul(self.t, inverse);
                let image_x = field.add(x, quotient);
                let quotient_inverse = field.mul(quotient, inverse);
                let y_factor = field.sub(1, quotient_inverse);
                let image_y = field.mul(y, y_factor);
                let image = Point::Affine {
                    x: image_x,
                    y: image_y,
                };
                if !self.destination.contains(field, image)? {
                    return Err(invalid("explicit 2-isogeny formula left its codomain"));
                }
                Ok(image)
            }
        }
    }

    /// Exact translation by the kernel point, independent of the isogeny map.
    pub fn translate_by_kernel(
        &self,
        field: &mut CountedField,
        point: Point,
    ) -> Result<Point, TransportError> {
        self.source.add(
            field,
            point,
            Point::Affine {
                x: self.kernel_x,
                y: 0,
            },
        )
    }

    pub fn square_class_certificate(
        &self,
        field: &mut CountedField,
        point: Point,
    ) -> Result<TorsionSquareClassCertificate, TransportError> {
        self.verify(field)?;
        let Point::Affine { x, .. } = point else {
            return Err(invalid("square-class certificate needs an affine point"));
        };
        if x == self.kernel_x {
            return Err(invalid(
                "square-class certificate excludes the torsion pole",
            ));
        }
        let translated = self.translate_by_kernel(field, point)?;
        let Point::Affine {
            x: translated_x, ..
        } = translated
        else {
            return Err(invalid("translation unexpectedly reached infinity"));
        };
        let source_delta = field.sub(x, self.kernel_x);
        let translated_delta = field.sub(translated_x, self.kernel_x);
        let product = field.mul(source_delta, translated_delta);
        let quotient = torsion_quotient(field, self.source, self.kernel_x, x);
        let certificate = TorsionSquareClassCertificate {
            source: self.source,
            kernel_x: self.kernel_x,
            source_point: point,
            translated_point: translated,
            t: self.t,
            source_delta,
            translated_delta,
            product,
            quotient,
        };
        certificate.verify(field)?;
        Ok(certificate)
    }
}

/// Explicit identity `(x-r)(x(P+T)-r) = t` and `y^2 = (x-r)q(x)`.
/// It certifies a square-class ratio without assuming that `t` is a square.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TorsionSquareClassCertificate {
    pub source: ShortWeierstrass,
    pub kernel_x: u64,
    pub source_point: Point,
    pub translated_point: Point,
    pub t: u64,
    pub source_delta: u64,
    pub translated_delta: u64,
    pub product: u64,
    pub quotient: u64,
}

impl TorsionSquareClassCertificate {
    pub fn verify(&self, field: &mut CountedField) -> Result<(), TransportError> {
        self.source.validate(field)?;
        if self.source.rhs(field, self.kernel_x)? != 0
            || !self.source.contains(field, self.source_point)?
            || !self.source.contains(field, self.translated_point)?
        {
            return Err(invalid("invalid torsion square-class point or kernel"));
        }
        let (
            Point::Affine { x, y },
            Point::Affine {
                x: translated_x, ..
            },
        ) = (self.source_point, self.translated_point)
        else {
            return Err(invalid("square-class points must be affine"));
        };
        let expected_translation = self.source.add(
            field,
            self.source_point,
            Point::Affine {
                x: self.kernel_x,
                y: 0,
            },
        )?;
        if expected_translation != self.translated_point {
            return Err(invalid("square-class translation mismatch"));
        }
        let kernel_x_squared = field.square(self.kernel_x);
        let three_kernel_x_squared = field.mul(3, kernel_x_squared);
        let expected_t = field.add(three_kernel_x_squared, self.source.a);
        let source_delta = field.sub(x, self.kernel_x);
        let translated_delta = field.sub(translated_x, self.kernel_x);
        if source_delta == 0 || translated_delta == 0 {
            return Err(invalid("zero delta in square-class certificate"));
        }
        let quotient = torsion_quotient(field, self.source, self.kernel_x, x);
        let expected_product = field.mul(source_delta, translated_delta);
        let y_squared = field.square(y);
        let expected_y_squared = field.mul(source_delta, quotient);
        if self.t != expected_t
            || self.source_delta != source_delta
            || self.translated_delta != translated_delta
            || self.product != expected_product
            || self.product != expected_t
            || self.quotient != quotient
            || y_squared != expected_y_squared
        {
            return Err(invalid("torsion square-class identity failed"));
        }
        Ok(())
    }
}

fn torsion_quotient(
    field: &mut CountedField,
    curve: ShortWeierstrass,
    kernel_x: u64,
    x: u64,
) -> u64 {
    let x_squared = field.square(x);
    let kernel_times_x = field.mul(kernel_x, x);
    let first = field.add(x_squared, kernel_times_x);
    let kernel_squared = field.square(kernel_x);
    let second = field.add(kernel_squared, curve.a);
    field.add(first, second)
}

/// Closed abscissa set under explicit 2-torsion Möbius involutions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrbitClosure {
    pub abscissae: Vec<u64>,
    pub transitions: u64,
    pub pole_transitions: u64,
}

/// Computes deterministic orbit closure and fails rather than truncating at
/// `max_size`. Poles are reported and skipped; all accepted edges use `t`.
pub fn orbit_closure(
    field: &mut CountedField,
    source: ShortWeierstrass,
    seeds: &[u64],
    certificates: &[TwoIsogenyCertificate],
    max_size: usize,
) -> Result<OrbitClosure, TransportError> {
    if max_size == 0 {
        return Err(invalid("orbit cap must be positive"));
    }
    for certificate in certificates {
        if certificate.source != source {
            return Err(invalid("orbit certificate belongs to another source curve"));
        }
        certificate.verify(field)?;
    }
    let mut values = BTreeSet::new();
    let mut queue = VecDeque::new();
    for &seed in seeds {
        let seed = field.canonical(seed);
        if values.insert(seed) {
            queue.push_back(seed);
        }
    }
    let mut transitions = 0;
    let mut pole_transitions = 0;
    while let Some(value) = queue.pop_front() {
        for certificate in certificates {
            let delta = field.sub(value, certificate.kernel_x);
            if delta == 0 {
                tick(&mut pole_transitions, "orbit pole counter overflow");
                continue;
            }
            let inverse_delta = field.inverse(delta)?;
            let quotient = field.mul(certificate.t, inverse_delta);
            let translated = field.add(certificate.kernel_x, quotient);
            tick(&mut transitions, "orbit transition counter overflow");
            if values.insert(translated) {
                if values.len() > max_size {
                    return Err(invalid("orbit closure exceeded its explicit cap"));
                }
                queue.push_back(translated);
            }
        }
    }
    if values.len() > max_size {
        return Err(invalid("orbit seeds exceed their explicit cap"));
    }
    Ok(OrbitClosure {
        abscissae: values.into_iter().collect(),
        transitions,
        pole_transitions,
    })
}

/// A factor-base point whose label is stable across an explicit transport.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LabelledPoint {
    pub label: String,
    pub point: Point,
}

/// What was actually verified by [`verify_same_base_transport`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TransportReport {
    pub base_points: usize,
    pub relation_checked: bool,
    pub arbitrary_target_checked: bool,
    pub same_labelled_base: bool,
    /// True only for identical curves and identical point coordinates. A valid
    /// nonidentity isogeny transport is therefore explicitly not native-base.
    pub native_base: bool,
}

/// Verifies same-labelled base transport and an arbitrary-target relation.
///
/// The relation convention is `sum coefficients[i] * base[i] = target`.
/// Labels must match exactly. Each source point and the target must map to the
/// supplied destination coordinates, and both group equations are independently
/// recomputed. No scalar, known-target law, or base-name similarity is accepted.
pub fn verify_same_base_transport(
    field: &mut CountedField,
    isogeny: &TwoIsogenyCertificate,
    source_base: &[LabelledPoint],
    destination_base: &[LabelledPoint],
    source_target: Point,
    destination_target: Point,
    relation: &[(usize, u64)],
) -> Result<TransportReport, TransportError> {
    isogeny.verify(field)?;
    if source_base.len() != destination_base.len() {
        return Err(invalid("same-labelled bases have different lengths"));
    }
    let source_labels: BTreeSet<&str> = source_base
        .iter()
        .map(|point| point.label.as_str())
        .collect();
    let destination_labels: BTreeSet<&str> = destination_base
        .iter()
        .map(|point| point.label.as_str())
        .collect();
    if source_labels.len() != source_base.len()
        || destination_labels.len() != destination_base.len()
        || source_labels != destination_labels
    {
        return Err(invalid("transport labels are duplicate or not identical"));
    }
    let native_base = isogeny.source == isogeny.destination
        && source_base.iter().all(|source| {
            destination_base.iter().any(|destination| {
                source.label == destination.label && source.point == destination.point
            })
        });
    for source in source_base {
        if source.point == Point::Infinity {
            return Err(invalid("identity cannot be a factor-base point"));
        }
        let destination = destination_base
            .iter()
            .find(|destination| destination.label == source.label)
            .ok_or_else(|| invalid("missing destination base label"))?;
        if isogeny.map(field, source.point)? != destination.point {
            return Err(invalid(format!(
                "point transport failed for label {}",
                source.label
            )));
        }
    }
    if isogeny.map(field, source_target)? != destination_target {
        return Err(invalid("arbitrary target transport mismatch"));
    }
    let source_sum = relation_sum(field, isogeny.source, source_base, relation)?;
    let destination_sum = relation_sum(field, isogeny.destination, destination_base, relation)?;
    if source_sum != source_target || destination_sum != destination_target {
        return Err(invalid("source or destination relation equation failed"));
    }
    Ok(TransportReport {
        base_points: source_base.len(),
        relation_checked: !relation.is_empty(),
        arbitrary_target_checked: true,
        same_labelled_base: true,
        native_base,
    })
}

fn relation_sum(
    field: &mut CountedField,
    curve: ShortWeierstrass,
    base: &[LabelledPoint],
    relation: &[(usize, u64)],
) -> Result<Point, TransportError> {
    let mut sum = Point::Infinity;
    for &(index, coefficient) in relation {
        let point = base
            .get(index)
            .ok_or_else(|| invalid("relation base index out of bounds"))?
            .point;
        let term = curve.scalar_mul(field, coefficient, point)?;
        sum = curve.add(field, sum, term)?;
    }
    Ok(sum)
}

/// Maximum number of non-scaling isogeny steps in a certified chain (PROTOCOL v2 §2 A6(i)).
pub const MAX_ISOGENY_CHAIN_STEPS: usize = 64;

/// Explicit normalized Vélu 3-isogeny with cyclic kernel `{O, T, -T}`,
/// where `T = (kernel_x, kernel_y)` has exact order 3 (`2T = -T`, `kernel_y != 0`).
///
/// Formulas: `t = 6 x_0^2 + 2a`, `u = 4 y_0^2`, `w = u + x_0 t`,
/// `a' = a - 5t`, `b' = b - 7w`,
/// `x' = x + t/(x-x_0) + u/(x-x_0)^2`, `y' = y(1 - t/(x-x_0)^2 - 2u/(x-x_0)^3)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ThreeIsogenyCertificate {
    pub source: ShortWeierstrass,
    pub destination: ShortWeierstrass,
    pub kernel_x: u64,
    pub kernel_y: u64,
    pub t: u64,
    pub u: u64,
    pub w: u64,
}

impl ThreeIsogenyCertificate {
    pub fn new(
        field: &mut CountedField,
        source: ShortWeierstrass,
        kernel: Point,
    ) -> Result<Self, TransportError> {
        source.check_field(field)?;
        let Point::Affine { x, y } = kernel else {
            return Err(invalid("3-isogeny kernel generator must be affine"));
        };
        let kernel_x = field.canonical(x);
        let kernel_y = field.canonical(y);
        if kernel_y == 0 {
            return Err(invalid("3-isogeny kernel cannot have order 2"));
        }
        let k_pt = Point::Affine {
            x: kernel_x,
            y: kernel_y,
        };
        if !source.contains(field, k_pt)? {
            return Err(invalid("3-isogeny kernel point is not on source curve"));
        }
        let twice = source.add(field, k_pt, k_pt)?;
        let neg = source.neg(field, k_pt)?;
        if twice != neg {
            return Err(invalid("3-isogeny kernel point does not have exact order 3"));
        }
        let x2 = field.square(kernel_x);
        let six_x2 = field.mul(6, x2);
        let two_a = field.mul(2, source.a);
        let t = field.add(six_x2, two_a);
        let y2 = field.square(kernel_y);
        let u = field.mul(4, y2);
        let xt = field.mul(kernel_x, t);
        let w = field.add(u, xt);
        let five_t = field.mul(5, t);
        let a_dest = field.sub(source.a, five_t);
        let seven_w = field.mul(7, w);
        let b_dest = field.sub(source.b, seven_w);
        let destination = ShortWeierstrass::new(field, a_dest, b_dest)?;
        let cert = Self {
            source,
            destination,
            kernel_x,
            kernel_y,
            t,
            u,
            w,
        };
        cert.verify(field)?;
        Ok(cert)
    }

    pub fn verify(&self, field: &mut CountedField) -> Result<(), TransportError> {
        self.source.validate(field)?;
        self.destination.validate(field)?;
        self.source.check_field(field)?;
        if self.kernel_y == 0 {
            return Err(invalid("3-isogeny kernel lost odd order"));
        }
        let k_pt = Point::Affine {
            x: self.kernel_x,
            y: self.kernel_y,
        };
        if !self.source.contains(field, k_pt)? {
            return Err(invalid("3-isogeny kernel not on source curve"));
        }
        let twice = self.source.add(field, k_pt, k_pt)?;
        let neg = self.source.neg(field, k_pt)?;
        if twice != neg {
            return Err(invalid("3-isogeny kernel failed [2]T = -T"));
        }
        let x2 = field.square(self.kernel_x);
        let six_x2 = field.mul(6, x2);
        let two_a = field.mul(2, self.source.a);
        let expected_t = field.add(six_x2, two_a);
        let y2 = field.square(self.kernel_y);
        let expected_u = field.mul(4, y2);
        let xt = field.mul(self.kernel_x, expected_t);
        let expected_w = field.add(expected_u, xt);
        let five_t = field.mul(5, expected_t);
        let expected_a = field.sub(self.source.a, five_t);
        let seven_w = field.mul(7, expected_w);
        let expected_b = field.sub(self.source.b, seven_w);
        if self.t != expected_t
            || self.u != expected_u
            || self.w != expected_w
            || self.destination.a != expected_a
            || self.destination.b != expected_b
        {
            return Err(invalid("3-isogeny codomain or Vélu parameter mismatch"));
        }
        Ok(())
    }

    pub fn map(&self, field: &mut CountedField, point: Point) -> Result<Point, TransportError> {
        self.verify(field)?;
        if !self.source.contains(field, point)? {
            return Err(invalid("3-isogeny input is not on its source curve"));
        }
        match point {
            Point::Infinity => Ok(Point::Infinity),
            Point::Affine { x, y } if x == self.kernel_x => {
                let neg_ky = field.neg(self.kernel_y);
                if y != self.kernel_y && y != neg_ky {
                    return Err(invalid("non-kernel point at 3-isogeny pole"));
                }
                Ok(Point::Infinity)
            }
            Point::Affine { x, y } => {
                let delta = field.sub(x, self.kernel_x);
                let inv = field.inverse(delta)?;
                let inv2 = field.square(inv);
                let inv3 = field.mul(inv2, inv);
                let t_inv = field.mul(self.t, inv);
                let u_inv2 = field.mul(self.u, inv2);
                let x_plus = field.add(x, t_inv);
                let image_x = field.add(x_plus, u_inv2);

                let t_inv2 = field.mul(self.t, inv2);
                let two_u = field.mul(2, self.u);
                let two_u_inv3 = field.mul(two_u, inv3);
                let sub_term = field.add(t_inv2, two_u_inv3);
                let y_factor = field.sub(1, sub_term);
                let image_y = field.mul(y, y_factor);

                let image = Point::Affine {
                    x: image_x,
                    y: image_y,
                };
                if !self.destination.contains(field, image)? {
                    return Err(invalid("explicit 3-isogeny formula left its codomain"));
                }
                Ok(image)
            }
        }
    }
}

/// Curve scaling isomorphism `(x, y) -> (u_inv^2 * x, u_inv^3 * y)` used to
/// normalize dual Vélu codomains `(d^4 a, d^6 b)` back onto `(a, b)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ScalingIsomorphism {
    pub source: ShortWeierstrass,
    pub destination: ShortWeierstrass,
    pub u_inv: u64,
}

impl ScalingIsomorphism {
    pub fn new(
        field: &mut CountedField,
        source: ShortWeierstrass,
        u: u64,
    ) -> Result<Self, TransportError> {
        source.check_field(field)?;
        let u_inv = field.inverse(u)?;
        let u2 = field.square(u_inv);
        let u4 = field.square(u2);
        let u6 = field.mul(u4, u2);
        let dest_a = field.mul(source.a, u4);
        let dest_b = field.mul(source.b, u6);
        let destination = ShortWeierstrass::new(field, dest_a, dest_b)?;
        Ok(Self {
            source,
            destination,
            u_inv,
        })
    }

    pub fn verify(&self, field: &mut CountedField) -> Result<(), TransportError> {
        self.source.validate(field)?;
        self.destination.validate(field)?;
        let u2 = field.square(self.u_inv);
        let u4 = field.square(u2);
        let u6 = field.mul(u4, u2);
        if field.mul(self.source.a, u4) != self.destination.a
            || field.mul(self.source.b, u6) != self.destination.b
        {
            return Err(invalid("scaling isomorphism codomain mismatch"));
        }
        Ok(())
    }

    pub fn map(&self, field: &mut CountedField, point: Point) -> Result<Point, TransportError> {
        self.verify(field)?;
        match point {
            Point::Infinity => Ok(Point::Infinity),
            Point::Affine { x, y } => {
                let u2 = field.square(self.u_inv);
                let u3 = field.mul(u2, self.u_inv);
                let ix = field.mul(x, u2);
                let iy = field.mul(y, u3);
                let image = Point::Affine { x: ix, y: iy };
                if !self.destination.contains(field, image)? {
                    return Err(invalid("scaling isomorphism left its codomain"));
                }
                Ok(image)
            }
        }
    }
}

/// One step in a certified prime-field isogeny chain.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IsogenyStep {
    Deg2(TwoIsogenyCertificate),
    Deg3(ThreeIsogenyCertificate),
    Scale(ScalingIsomorphism),
}

impl IsogenyStep {
    pub fn source(&self) -> ShortWeierstrass {
        match self {
            Self::Deg2(c) => c.source,
            Self::Deg3(c) => c.source,
            Self::Scale(s) => s.source,
        }
    }

    pub fn destination(&self) -> ShortWeierstrass {
        match self {
            Self::Deg2(c) => c.destination,
            Self::Deg3(c) => c.destination,
            Self::Scale(s) => s.destination,
        }
    }

    pub fn degree(&self) -> u64 {
        match self {
            Self::Deg2(_) => 2,
            Self::Deg3(_) => 3,
            Self::Scale(_) => 1,
        }
    }

    pub fn verify(&self, field: &mut CountedField) -> Result<(), TransportError> {
        match self {
            Self::Deg2(c) => c.verify(field),
            Self::Deg3(c) => c.verify(field),
            Self::Scale(s) => s.verify(field),
        }
    }

    pub fn map(&self, field: &mut CountedField, point: Point) -> Result<Point, TransportError> {
        match self {
            Self::Deg2(c) => c.map(field, point),
            Self::Deg3(c) => c.map(field, point),
            Self::Scale(s) => s.map(field, point),
        }
    }
}

/// Certified multi-step 2/3-isogeny chain over `F_p` (up to 64 non-scaling steps).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IsogenyChain {
    pub steps: Vec<IsogenyStep>,
    pub degree: u64,
}

impl IsogenyChain {
    pub fn new(field: &mut CountedField, steps: Vec<IsogenyStep>) -> Result<Self, TransportError> {
        if steps.is_empty() {
            return Err(invalid("isogeny chain must have at least one step"));
        }
        let non_scaling = steps.iter().filter(|s| s.degree() > 1).count();
        if non_scaling > MAX_ISOGENY_CHAIN_STEPS {
            return Err(invalid("isogeny chain exceeds 64 non-scaling steps"));
        }
        let mut degree = 1u64;
        for (idx, step) in steps.iter().enumerate() {
            step.verify(field)?;
            if idx > 0 && steps[idx - 1].destination() != step.source() {
                return Err(invalid("isogeny chain discontinuity between steps"));
            }
            degree = degree
                .checked_mul(step.degree())
                .ok_or_else(|| invalid("isogeny chain degree overflow"))?;
        }
        Ok(Self { steps, degree })
    }

    pub fn source(&self) -> ShortWeierstrass {
        self.steps[0].source()
    }

    pub fn destination(&self) -> ShortWeierstrass {
        self.steps[self.steps.len() - 1].destination()
    }

    pub fn verify(&self, field: &mut CountedField) -> Result<(), TransportError> {
        let mut degree = 1u64;
        for (idx, step) in self.steps.iter().enumerate() {
            step.verify(field)?;
            if idx > 0 && self.steps[idx - 1].destination() != step.source() {
                return Err(invalid("isogeny chain discontinuity"));
            }
            degree = degree
                .checked_mul(step.degree())
                .ok_or_else(|| invalid("isogeny chain degree overflow"))?;
        }
        if degree != self.degree {
            return Err(invalid("isogeny chain declared degree mismatch"));
        }
        Ok(())
    }

    pub fn map(&self, field: &mut CountedField, mut point: Point) -> Result<Point, TransportError> {
        for step in &self.steps {
            point = step.map(field, point)?;
        }
        Ok(point)
    }

    /// Constructs the explicit dual chain `Phi_hat: E' -> E` satisfying
    /// `Phi_hat(Phi(P)) = [deg Phi]P`. Works for any chain of 2-isogenies
    /// (closed-form dual kernel `(-2r, 0)` + scaling `u=2`) and 3-isogenies
    /// (deterministic root of the degree-4 3-division polynomial + scaling `u=3`).
    pub fn dual(&self, field: &mut CountedField) -> Result<Self, TransportError> {
        let mut dual_steps = Vec::new();
        for step in self.steps.iter().rev() {
            match *step {
                IsogenyStep::Deg2(c) => {
                    let two_kx = field.mul(2, c.kernel_x);
                    let dual_kx = field.neg(two_kx);
                    let dual_iso = TwoIsogenyCertificate::new(field, c.destination, dual_kx)?;
                    let scale = ScalingIsomorphism::new(field, dual_iso.destination, 2)?;
                    if scale.destination != c.source {
                        return Err(invalid("2-isogeny dual scaling did not return to source"));
                    }
                    dual_steps.push(IsogenyStep::Deg2(dual_iso));
                    dual_steps.push(IsogenyStep::Scale(scale));
                }
                IsogenyStep::Deg3(c) => {
                    let dual_kernel = find_dual_three_kernel(field, c)?;
                    let dual_iso = ThreeIsogenyCertificate::new(field, c.destination, dual_kernel)?;
                    let scale = ScalingIsomorphism::new(field, dual_iso.destination, 3)?;
                    if scale.destination != c.source {
                        return Err(invalid("3-isogeny dual scaling did not return to source"));
                    }
                    dual_steps.push(IsogenyStep::Deg3(dual_iso));
                    dual_steps.push(IsogenyStep::Scale(scale));
                }
                IsogenyStep::Scale(s) => {
                    let inv_u = field.inverse(s.u_inv)?;
                    let back = ScalingIsomorphism::new(field, s.destination, inv_u)?;
                    if back.destination != s.source {
                        return Err(invalid("inverse scaling isomorphism mismatch"));
                    }
                    dual_steps.push(IsogenyStep::Scale(back));
                }
            }
        }
        Self::new(field, dual_steps)
    }
}

/// Finds the unique rational 3-torsion kernel on `c.destination` whose Vélu
/// 3-isogeny lands on `(3^4 a, 3^6 b)` (the scaled image of `c.source`).
fn find_dual_three_kernel(
    field: &mut CountedField,
    c: ThreeIsogenyCertificate,
) -> Result<Point, TransportError> {
    let dest = c.destination;
    // 3-division polynomial: 3 x^4 + 6 a' x^2 + 12 b' x - (a')^2
    let a = dest.a;
    let b = dest.b;
    let a2 = field.square(a);
    let neg_a2 = field.neg(a2);
    let twelve_b = field.mul(12, b);
    let six_a = field.mul(6, a);
    let psi3 = PolyFp::from_coeffs(field, vec![neg_a2, twelve_b, six_a, 0, 3]);
    let roots = psi3.roots_fp(field)?;

    let u4 = field.mul(9, 9); // 3^4 = 81
    let u6 = field.mul(u4, 9); // 3^6 = 729
    let target_a = field.mul(c.source.a, u4);
    let target_b = field.mul(c.source.b, u6);

    for x in roots {
        let rhs = dest.rhs(field, x)?;
        if let Some(y) = field.sqrt(rhs) {
            if y == 0 {
                continue;
            }
            let pt = Point::Affine { x, y };
            if let Ok(cand) = ThreeIsogenyCertificate::new(field, dest, pt) {
                if cand.destination.a == target_a && cand.destination.b == target_b {
                    return Ok(pt);
                }
            }
        }
    }
    Err(invalid("no rational dual 3-isogeny kernel found on codomain"))
}

/// Finds all rational 2-torsion abscissae on `curve` via roots of `x^3 + a x + b`.
pub fn find_rational_two_torsion(
    field: &mut CountedField,
    curve: ShortWeierstrass,
) -> Result<Vec<u64>, TransportError> {
    curve.check_field(field)?;
    let poly = PolyFp::from_coeffs(field, vec![curve.b, curve.a, 0, 1]);
    poly.roots_fp(field)
}

/// Finds all rational 3-torsion points `(x, y)` (with canonical smaller `y > 0`)
/// on `curve` via roots of the 3-division polynomial.
pub fn find_rational_three_torsion(
    field: &mut CountedField,
    curve: ShortWeierstrass,
) -> Result<Vec<Point>, TransportError> {
    curve.check_field(field)?;
    let a2 = field.square(curve.a);
    let neg_a2 = field.neg(a2);
    let twelve_b = field.mul(12, curve.b);
    let six_a = field.mul(6, curve.a);
    let psi3 = PolyFp::from_coeffs(field, vec![neg_a2, twelve_b, six_a, 0, 3]);
    let mut out = Vec::new();
    for x in psi3.roots_fp(field)? {
        let rhs = curve.rhs(field, x)?;
        if let Some(y) = field.sqrt(rhs) {
            if y != 0 {
                let pt = Point::Affine { x, y };
                if ThreeIsogenyCertificate::new(field, curve, pt).is_ok() {
                    out.push(pt);
                }
            }
        }
    }
    Ok(out)
}

/// Dense univariate polynomial over `F_p` (low-degree coefficient first).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { coeffs: vec![1] }
    }

    pub fn from_coeffs(field: &CountedField, mut coeffs: Vec<u64>) -> Self {
        for c in &mut coeffs {
            *c = field.canonical(*c);
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn degree(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn lead(&self) -> u64 {
        self.coeffs.last().copied().unwrap_or(0)
    }

    pub fn eval(&self, field: &mut CountedField, x: u64) -> u64 {
        let mut acc = 0;
        for &c in self.coeffs.iter().rev() {
            acc = field.mul(acc, x);
            acc = field.add(acc, c);
        }
        acc
    }

    pub fn monic(&self, field: &mut CountedField) -> Result<Self, TransportError> {
        if self.is_zero() {
            return Ok(Self::zero());
        }
        let inv = field.inverse(self.lead())?;
        let coeffs = self.coeffs.iter().map(|&c| field.mul(c, inv)).collect();
        Ok(Self::from_coeffs(field, coeffs))
    }

    pub fn add(&self, field: &mut CountedField, other: &Self) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            out.push(field.add(a, b));
        }
        Self::from_coeffs(field, out)
    }

    pub fn sub(&self, field: &mut CountedField, other: &Self) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            out.push(field.sub(a, b));
        }
        Self::from_coeffs(field, out)
    }

    pub fn mul(&self, field: &mut CountedField, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = field.mul(a, b);
                out[i + j] = field.add(out[i + j], prod);
            }
        }
        Self::from_coeffs(field, out)
    }

    pub fn div_rem(
        &self,
        field: &mut CountedField,
        divisor: &Self,
    ) -> Result<(Self, Self), TransportError> {
        let Some(d_deg) = divisor.degree() else {
            return Err(invalid("polynomial division by zero"));
        };
        let mut rem = self.coeffs.clone();
        let inv_lead = field.inverse(divisor.lead())?;
        if rem.len() <= d_deg {
            return Ok((Self::zero(), Self::from_coeffs(field, rem)));
        }
        let mut quot = vec![0u64; rem.len() - d_deg];
        while rem.len() > d_deg {
            let r_deg = rem.len() - 1;
            let coeff = field.mul(rem[r_deg], inv_lead);
            let shift = r_deg - d_deg;
            quot[shift] = coeff;
            for (i, &dc) in divisor.coeffs.iter().enumerate() {
                let prod = field.mul(coeff, dc);
                rem[shift + i] = field.sub(rem[shift + i], prod);
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        Ok((
            Self::from_coeffs(field, quot),
            Self::from_coeffs(field, rem),
        ))
    }

    pub fn rem(&self, field: &mut CountedField, modulus: &Self) -> Result<Self, TransportError> {
        Ok(self.div_rem(field, modulus)?.1)
    }

    pub fn derivative(&self, field: &mut CountedField) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(field.mul(c, i as u64));
        }
        Self::from_coeffs(field, out)
    }

    /// Extended Euclidean algorithm: returns `(g, s, t)` with `g` monic and `s*a + t*b = g`.
    pub fn egcd(
        field: &mut CountedField,
        a: &Self,
        b: &Self,
    ) -> Result<(Self, Self, Self), TransportError> {
        let (mut old_r, mut r) = (a.clone(), b.clone());
        let (mut old_s, mut s) = (Self::one(), Self::zero());
        let (mut old_t, mut t) = (Self::zero(), Self::one());
        while !r.is_zero() {
            let (q, rem) = old_r.div_rem(field, &r)?;
            let qs = q.mul(field, &s);
            let next_s = old_s.sub(field, &qs);
            let qt = q.mul(field, &t);
            let next_t = old_t.sub(field, &qt);
            old_r = r;
            r = rem;
            old_s = s;
            s = next_s;
            old_t = t;
            t = next_t;
        }
        if old_r.is_zero() {
            return Ok((Self::zero(), Self::zero(), Self::zero()));
        }
        let inv = field.inverse(old_r.lead())?;
        let scale = |p: &Self, f: &mut CountedField| {
            let c = p.coeffs.iter().map(|&v| f.mul(v, inv)).collect();
            Self::from_coeffs(f, c)
        };
        Ok((
            scale(&old_r, field),
            scale(&old_s, field),
            scale(&old_t, field),
        ))
    }

    pub fn gcd(field: &mut CountedField, a: &Self, b: &Self) -> Result<Self, TransportError> {
        Ok(Self::egcd(field, a, b)?.0)
    }

    pub fn pow_mod(
        &self,
        field: &mut CountedField,
        mut exp: u64,
        modulus: &Self,
    ) -> Result<Self, TransportError> {
        let mut base = self.rem(field, modulus)?;
        let mut acc = Self::one().rem(field, modulus)?;
        while exp != 0 {
            if exp & 1 == 1 {
                acc = acc.mul(field, &base).rem(field, modulus)?;
            }
            exp >>= 1;
            if exp != 0 {
                base = base.mul(field, &base).rem(field, modulus)?;
            }
        }
        Ok(acc)
    }

    /// Deterministic distinct roots in `F_p` via `gcd(f, x^p - x)` and
    /// deterministic Cantor--Zassenhaus splitting (`delta = 0, 1, 2, ...`).
    pub fn roots_fp(&self, field: &mut CountedField) -> Result<Vec<u64>, TransportError> {
        if self.is_zero() {
            return Err(invalid("zero polynomial has infinitely many roots"));
        }
        let p = field.modulus();
        let f = self.monic(field)?;
        let x_poly = Self::from_coeffs(field, vec![0, 1]);
        let xp = x_poly.pow_mod(field, p, &f)?;
        let xp_minus_x = xp.sub(field, &x_poly);
        let mut split_target = Self::gcd(field, &f, &xp_minus_x)?;
        let mut roots = Vec::new();
        // Check root 0 explicitly
        if split_target.eval(field, 0) == 0 {
            roots.push(0);
            split_target = split_target.div_rem(field, &x_poly)?.0;
        }
        let mut queue = VecDeque::new();
        if split_target.degree().unwrap_or(0) > 0 {
            queue.push_back(split_target);
        }
        let half = (p - 1) / 2;
        while let Some(poly) = queue.pop_front() {
            let deg = poly.degree().unwrap_or(0);
            if deg == 0 {
                continue;
            }
            if deg == 1 {
                let root = field.neg(poly.coeffs.first().copied().unwrap_or(0));
                roots.push(root);
                continue;
            }
            if deg == 2 {
                // x^2 + b x + c = 0
                let c = poly.coeffs.first().copied().unwrap_or(0);
                let b = poly.coeffs.get(1).copied().unwrap_or(0);
                let b2 = field.square(b);
                let four_c = field.mul(4, c);
                let disc = field.sub(b2, four_c);
                if let Some(s) = field.sqrt(disc) {
                    let inv2 = field.inverse(2)?;
                    let neg_b = field.neg(b);
                    let sum_s = field.add(neg_b, s);
                    let r1 = field.mul(sum_s, inv2);
                    let diff_s = field.sub(neg_b, s);
                    let r2 = field.mul(diff_s, inv2);
                    roots.push(r1);
                    if r2 != r1 {
                        roots.push(r2);
                    }
                }
                continue;
            }
            // Deterministic Cantor-Zassenhaus shift search
            let mut split = false;
            for delta in 0..p.min(256) {
                let linear = Self::from_coeffs(field, vec![delta, 1]);
                let pwr = linear.pow_mod(field, half, &poly)?;
                let shifted = pwr.sub(field, &Self::one());
                let g = Self::gcd(field, &poly, &shifted)?;
                let gdeg = g.degree().unwrap_or(0);
                if gdeg > 0 && gdeg < deg {
                    let q = poly.div_rem(field, &g)?.0;
                    queue.push_back(g);
                    queue.push_back(q);
                    split = true;
                    break;
                }
            }
            if !split {
                return Err(invalid("Cantor-Zassenhaus failed to split polynomial"));
            }
        }
        roots.sort_unstable();
        roots.dedup();
        Ok(roots)
    }
}

/// Hyperelliptic curve `y^2 = f(x)` over `F_p`, with `f` monic squarefree of
/// degree `2*genus + 1` (covers F2 genus 2 and F5 genus 3).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HyperellipticCurve {
    pub modulus: u64,
    pub genus: usize,
    pub f: PolyFp,
}

/// Reduced Mumford divisor `(u, v)` on `J(C)`: `u` monic of degree `<= genus`,
/// `deg(v) < deg(u)`, and `u | (v^2 - f)`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct MumfordDivisor {
    pub u: Vec<u64>,
    pub v: Vec<u64>,
}

impl HyperellipticCurve {
    pub fn new(
        field: &mut CountedField,
        genus: usize,
        f_coeffs: Vec<u64>,
    ) -> Result<Self, TransportError> {
        if genus == 0 {
            return Err(invalid("hyperelliptic genus must be positive"));
        }
        let f = PolyFp::from_coeffs(field, f_coeffs);
        if f.degree() != Some(2 * genus + 1) || f.lead() != 1 {
            return Err(invalid("f(x) must be monic of degree 2*genus + 1"));
        }
        let df = f.derivative(field);
        let g = PolyFp::gcd(field, &f, &df)?;
        if g.degree() != Some(0) {
            return Err(invalid("hyperelliptic curve polynomial f(x) is not squarefree"));
        }
        Ok(Self {
            modulus: field.modulus(),
            genus,
            f,
        })
    }

    pub fn identity(&self) -> MumfordDivisor {
        MumfordDivisor {
            u: vec![1],
            v: Vec::new(),
        }
    }

    pub fn from_point(
        &self,
        field: &mut CountedField,
        x: u64,
        y: u64,
    ) -> Result<MumfordDivisor, TransportError> {
        let x = field.canonical(x);
        let y = field.canonical(y);
        if field.square(y) != self.f.eval(field, x) {
            return Err(invalid("point is not on hyperelliptic curve"));
        }
        let u = vec![field.neg(x), 1];
        let v = if y == 0 { Vec::new() } else { vec![y] };
        Ok(MumfordDivisor { u, v })
    }

    pub fn is_valid(
        &self,
        field: &mut CountedField,
        div: &MumfordDivisor,
    ) -> Result<bool, TransportError> {
        let u = PolyFp::from_coeffs(field, div.u.clone());
        let v = PolyFp::from_coeffs(field, div.v.clone());
        let Some(u_deg) = u.degree() else {
            return Ok(false);
        };
        if u.lead() != 1 || u_deg > self.genus {
            return Ok(false);
        }
        if let Some(v_deg) = v.degree() {
            if v_deg >= u_deg {
                return Ok(false);
            }
        }
        let v2_minus_f = v.mul(field, &v).sub(field, &self.f);
        let rem = v2_minus_f.rem(field, &u)?;
        Ok(rem.is_zero())
    }

    pub fn neg(
        &self,
        field: &mut CountedField,
        div: &MumfordDivisor,
    ) -> Result<MumfordDivisor, TransportError> {
        let v_coeffs = div.v.iter().map(|&c| field.neg(c)).collect();
        let v = PolyFp::from_coeffs(field, v_coeffs);
        Ok(MumfordDivisor {
            u: div.u.clone(),
            v: v.coeffs,
        })
    }

    /// Cantor composition + reduction over `F_p` for any genus `g >= 1`.
    pub fn add(
        &self,
        field: &mut CountedField,
        d1: &MumfordDivisor,
        d2: &MumfordDivisor,
    ) -> Result<MumfordDivisor, TransportError> {
        if self.modulus != field.modulus() {
            return Err(invalid("hyperelliptic curve and field moduli differ"));
        }
        tick(
            &mut field.ops.group_additions,
            "hyperelliptic group addition overflow",
        );
        if d1 == d2 {
            tick(
                &mut field.ops.group_doubles,
                "hyperelliptic group double overflow",
            );
        }
        let u1 = PolyFp::from_coeffs(field, d1.u.clone());
        let v1 = PolyFp::from_coeffs(field, d1.v.clone());
        let u2 = PolyFp::from_coeffs(field, d2.u.clone());
        let v2 = PolyFp::from_coeffs(field, d2.v.clone());

        if u1.degree() == Some(0) {
            return Ok(d2.clone());
        }
        if u2.degree() == Some(0) {
            return Ok(d1.clone());
        }

        // Step 1: d1 = gcd(u1, u2) = e1*u1 + e2*u2
        let (g1, e1, e2) = PolyFp::egcd(field, &u1, &u2)?;
        // Step 2: d = gcd(g1, v1 + v2) = c1*g1 + c2*(v1 + v2)
        let v_sum = v1.add(field, &v2);
        let (d, c1, c2) = PolyFp::egcd(field, &g1, &v_sum)?;
        let s1 = c1.mul(field, &e1);
        let s2 = c1.mul(field, &e2);
        let s3 = c2;

        // u = u1*u2 / d^2
        let d2_poly = d.mul(field, &d);
        let mut u = u1.mul(field, &u2).div_rem(field, &d2_poly)?.0;
        // v = (s1*u1*v2 + s2*u2*v1 + s3*(v1*v2 + f)) / d mod u
        let term1 = s1.mul(field, &u1).mul(field, &v2);
        let term2 = s2.mul(field, &u2).mul(field, &v1);
        let v1v2 = v1.mul(field, &v2);
        let v1v2_f = v1v2.add(field, &self.f);
        let term3 = s3.mul(field, &v1v2_f);
        let num = term1.add(field, &term2).add(field, &term3);
        let mut v = num.div_rem(field, &d)?.0.rem(field, &u)?;

        // Reduction loop until deg(u) <= genus
        while u.degree().unwrap_or(0) > self.genus {
            let v2_poly = v.mul(field, &v);
            let f_minus_v2 = self.f.sub(field, &v2_poly);
            let u_next = f_minus_v2.div_rem(field, &u)?.0.monic(field)?;
            let neg_v = PolyFp::zero().sub(field, &v);
            let v_next = neg_v.rem(field, &u_next)?;
            u = u_next;
            v = v_next;
        }
        u = u.monic(field)?;
        v = v.rem(field, &u)?;
        Ok(MumfordDivisor {
            u: u.coeffs,
            v: v.coeffs,
        })
    }

    pub fn scalar_mul(
        &self,
        field: &mut CountedField,
        mut scalar: u64,
        div: &MumfordDivisor,
    ) -> Result<MumfordDivisor, TransportError> {
        let mut acc = self.identity();
        let mut addend = div.clone();
        while scalar != 0 {
            if scalar & 1 == 1 {
                acc = self.add(field, &acc, &addend)?;
            }
            scalar >>= 1;
            if scalar != 0 {
                addend = self.add(field, &addend, &addend)?;
            }
        }
        Ok(acc)
    }
}

/// Element of cubic extension `F_{q^3} = F_q[t] / (t^3 - alpha)`.
/// Every operation decomposes into base-field `CountedField` ops (PROTOCOL v2 §5).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Fp3Elem(pub [u64; 3]);

impl Fp3Elem {
    pub const ZERO: Self = Self([0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0]);

    pub fn from_base(c: u64) -> Self {
        Self([c, 0, 0])
    }

    pub fn is_zero(self) -> bool {
        self.0 == [0, 0, 0]
    }
}

/// Cubic extension `F_{q^3} = F_q[t] / (t^3 - alpha)` where `alpha` is a
/// non-cube in `F_q`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3Field {
    pub modulus: u64,
    pub alpha: u64,
    /// `alpha^((q-1)/3)` for `q = 1 (mod 3)`, or general Frobenius images of `t` and `t^2`.
    pub frob_t: Fp3Elem,
    pub frob_t2: Fp3Elem,
}

impl Fp3Field {
    pub fn new(field: &mut CountedField, alpha: u64) -> Result<Self, TransportError> {
        let q = field.modulus();
        let alpha = field.canonical(alpha);
        if alpha == 0 {
            return Err(invalid("cubic non-residue alpha cannot be zero"));
        }
        // Check irreducibility of t^3 - alpha: over F_q, irreducible iff alpha is not a cube.
        if (q - 1).is_multiple_of(3) && field.pow(alpha, (q - 1) / 3) == 1 {
            return Err(invalid("alpha is a cube in F_q; t^3 - alpha is reducible"));
        }
        // Compute t^q mod (t^3 - alpha): since q = 3k + r, t^q = alpha^k * t^r.
        let k1 = q / 3;
        let r1 = (q % 3) as usize;
        let ak1 = field.pow(alpha, k1);
        let mut ft = [0u64; 3];
        ft[r1] = ak1;

        let k2 = (2 * q) / 3;
        let r2 = ((2 * q) % 3) as usize;
        let ak2 = field.pow(alpha, k2);
        let mut ft2 = [0u64; 3];
        ft2[r2] = ak2;

        Ok(Self {
            modulus: q,
            alpha,
            frob_t: Fp3Elem(ft),
            frob_t2: Fp3Elem(ft2),
        })
    }

    pub fn add(&self, field: &mut CountedField, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        Fp3Elem([
            field.add(a.0[0], b.0[0]),
            field.add(a.0[1], b.0[1]),
            field.add(a.0[2], b.0[2]),
        ])
    }

    pub fn sub(&self, field: &mut CountedField, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        Fp3Elem([
            field.sub(a.0[0], b.0[0]),
            field.sub(a.0[1], b.0[1]),
            field.sub(a.0[2], b.0[2]),
        ])
    }

    pub fn neg(&self, field: &mut CountedField, a: Fp3Elem) -> Fp3Elem {
        Fp3Elem([field.neg(a.0[0]), field.neg(a.0[1]), field.neg(a.0[2])])
    }

    pub fn mul(&self, field: &mut CountedField, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        let c0 = field.mul(a.0[0], b.0[0]);
        let a1b2 = field.mul(a.0[1], b.0[2]);
        let a2b1 = field.mul(a.0[2], b.0[1]);
        let sum12 = field.add(a1b2, a2b1);
        let wrap0 = field.mul(self.alpha, sum12);
        let r0 = field.add(c0, wrap0);

        let a0b1 = field.mul(a.0[0], b.0[1]);
        let a1b0 = field.mul(a.0[1], b.0[0]);
        let a2b2 = field.mul(a.0[2], b.0[2]);
        let wrap1 = field.mul(self.alpha, a2b2);
        let sum01 = field.add(a0b1, a1b0);
        let r1 = field.add(sum01, wrap1);

        let a0b2 = field.mul(a.0[0], b.0[2]);
        let a1b1 = field.mul(a.0[1], b.0[1]);
        let a2b0 = field.mul(a.0[2], b.0[0]);
        let sum02 = field.add(a0b2, a1b1);
        let r2 = field.add(sum02, a2b0);
        Fp3Elem([r0, r1, r2])
    }

    pub fn square(&self, field: &mut CountedField, a: Fp3Elem) -> Fp3Elem {
        self.mul(field, a, a)
    }

    pub fn scale(&self, field: &mut CountedField, s: u64, a: Fp3Elem) -> Fp3Elem {
        Fp3Elem([
            field.mul(s, a.0[0]),
            field.mul(s, a.0[1]),
            field.mul(s, a.0[2]),
        ])
    }

    pub fn frobenius(&self, field: &mut CountedField, a: Fp3Elem) -> Fp3Elem {
        let t0 = Fp3Elem::from_base(a.0[0]);
        let t1 = self.scale(field, a.0[1], self.frob_t);
        let t2 = self.scale(field, a.0[2], self.frob_t2);
        let t12 = self.add(field, t1, t2);
        self.add(field, t0, t12)
    }

    /// Exact inverse in `F_{q^3}` via norm `N(a) = a * pi(a) * pi^2(a) in F_q`.
    pub fn inverse(&self, field: &mut CountedField, a: Fp3Elem) -> Result<Fp3Elem, TransportError> {
        if a.is_zero() {
            return Err(invalid("attempted to invert zero in F_{q^3}"));
        }
        let a_q = self.frobenius(field, a);
        let a_q2 = self.frobenius(field, a_q);
        let adj = self.mul(field, a_q, a_q2);
        let norm = self.mul(field, a, adj);
        let norm_inv = field.inverse(norm.0[0])?;
        Ok(self.scale(field, norm_inv, adj))
    }
}

/// Point on an elliptic curve over `F_{q^3}`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum PointFp3 {
    Infinity,
    Affine { x: Fp3Elem, y: Fp3Elem },
}

/// Short Weierstrass curve `y^2 = x^3 + a x + b` over `F_{q^3}` (F3 and F3T).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EllipticCurveFp3 {
    pub ext: Fp3Field,
    pub a: Fp3Elem,
    pub b: Fp3Elem,
}

impl EllipticCurveFp3 {
    pub fn new(
        field: &mut CountedField,
        ext: Fp3Field,
        a: Fp3Elem,
        b: Fp3Elem,
    ) -> Result<Self, TransportError> {
        let a2 = ext.square(field, a);
        let a3 = ext.mul(field, a2, a);
        let four_a3 = ext.scale(field, 4, a3);
        let b2 = ext.square(field, b);
        let twenty_seven_b2 = ext.scale(field, 27, b2);
        if ext.add(field, four_a3, twenty_seven_b2).is_zero() {
            return Err(invalid("singular elliptic curve over F_{q^3}"));
        }
        Ok(Self { ext, a, b })
    }

    pub fn rhs(&self, field: &mut CountedField, x: Fp3Elem) -> Fp3Elem {
        let x2 = self.ext.square(field, x);
        let x3 = self.ext.mul(field, x2, x);
        let ax = self.ext.mul(field, self.a, x);
        let x3_ax = self.ext.add(field, x3, ax);
        self.ext.add(field, x3_ax, self.b)
    }

    pub fn contains(&self, field: &mut CountedField, p: PointFp3) -> bool {
        match p {
            PointFp3::Infinity => true,
            PointFp3::Affine { x, y } => self.ext.square(field, y) == self.rhs(field, x),
        }
    }

    pub fn neg(&self, field: &mut CountedField, p: PointFp3) -> PointFp3 {
        match p {
            PointFp3::Infinity => PointFp3::Infinity,
            PointFp3::Affine { x, y } => PointFp3::Affine {
                x,
                y: self.ext.neg(field, y),
            },
        }
    }

    pub fn add(
        &self,
        field: &mut CountedField,
        left: PointFp3,
        right: PointFp3,
    ) -> Result<PointFp3, TransportError> {
        match (left, right) {
            (PointFp3::Infinity, q) | (q, PointFp3::Infinity) => Ok(q),
            (PointFp3::Affine { x: x1, y: y1 }, PointFp3::Affine { x: x2, y: y2 }) => {
                if x1 == x2 && self.ext.add(field, y1, y2).is_zero() {
                    return Ok(PointFp3::Infinity);
                }
                let (num, den) = if x1 == x2 {
                    tick(
                        &mut field.ops.group_doubles,
                        "F_{q^3} curve double overflow",
                    );
                    let x1_2 = self.ext.square(field, x1);
                    let three_x1_2 = self.ext.scale(field, 3, x1_2);
                    (
                        self.ext.add(field, three_x1_2, self.a),
                        self.ext.scale(field, 2, y1),
                    )
                } else {
                    (self.ext.sub(field, y2, y1), self.ext.sub(field, x2, x1))
                };
                tick(
                    &mut field.ops.group_additions,
                    "F_{q^3} curve addition overflow",
                );
                let den_inv = self.ext.inverse(field, den)?;
                let lam = self.ext.mul(field, num, den_inv);
                let lam2 = self.ext.square(field, lam);
                let lam2_x1 = self.ext.sub(field, lam2, x1);
                let x3 = self.ext.sub(field, lam2_x1, x2);
                let x1_x3 = self.ext.sub(field, x1, x3);
                let lam_dx = self.ext.mul(field, lam, x1_x3);
                let y3 = self.ext.sub(field, lam_dx, y1);
                Ok(PointFp3::Affine { x: x3, y: y3 })
            }
        }
    }

    pub fn scalar_mul(
        &self,
        field: &mut CountedField,
        mut k: u64,
        p: PointFp3,
    ) -> Result<PointFp3, TransportError> {
        let mut acc = PointFp3::Infinity;
        let mut addend = p;
        while k != 0 {
            if k & 1 == 1 {
                acc = self.add(field, acc, addend)?;
            }
            k >>= 1;
            if k != 0 {
                addend = self.add(field, addend, addend)?;
            }
        }
        Ok(acc)
    }

    /// Frobenius endomorphism `pi(x, y) = (x^q, y^q)` for subfield curves (`a, b in F_q`).
    pub fn frobenius(&self, field: &mut CountedField, p: PointFp3) -> PointFp3 {
        match p {
            PointFp3::Infinity => PointFp3::Infinity,
            PointFp3::Affine { x, y } => PointFp3::Affine {
                x: self.ext.frobenius(field, x),
                y: self.ext.frobenius(field, y),
            },
        }
    }

    /// Trace map `Tr(P) = P + pi(P) + pi^2(P)` for subfield curves `E/F_q` over `F_{q^3}`.
    pub fn trace(&self, field: &mut CountedField, p: PointFp3) -> Result<PointFp3, TransportError> {
        let p1 = self.frobenius(field, p);
        let p2 = self.frobenius(field, p1);
        let sum = self.add(field, p, p1)?;
        self.add(field, sum, p2)
    }
}

/// Immutable C0 negative-control pin from the Dec-14 study
/// `research/prime_field_graeffe_membership_20261214` (PR #2884).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct C0PinSpec {
    pub study: &'static str,
    pub merge_commit: &'static str,
    pub finisher_commit: &'static str,
    pub seeds_root_sha256: &'static str,
    pub comparator: &'static str,
    pub discrete_count_tolerance: u64,
    pub k1_p: u64,
    pub d1_p: u64,
}

impl C0PinSpec {
    pub const DEC14_PIN: Self = Self {
        study: "prime_field_graeffe_membership_20261214",
        merge_commit: "3f3c426fb4a77223c28356f7b569b2954214ca5f",
        finisher_commit: "d08a396d18",
        seeds_root_sha256: "5be2ffb044aff8e0beedaefa15c5121a2690038b5ca281cdd1425aa0d2600327",
        comparator: "graeffe_vs_qring_dense_mul_count",
        discrete_count_tolerance: 0,
        k1_p: 12_289,
        d1_p: 8_191,
    };

    /// Exact closed-form dense multiplication count for `t` Graeffe steps on a
    /// degree-`m` monic polynomial as established in PR #2884:
    /// `t * (m + 1)^2 + m * (m + 1) / 2`.
    pub fn expected_graeffe_muls(m: u64, t: u64) -> u64 {
        t * (m + 1) * (m + 1) + m * (m + 1) / 2
    }
}

/// Runs one dense Graeffe membership step `C_next(x^2) = (-1)^m C(x) C(-x)`
/// over `CountedField`, charging every coefficient product densely (including zeros).
pub fn dense_graeffe_step(field: &mut CountedField, coeffs: &[u64]) -> Vec<u64> {
    let m = coeffs.len() - 1;
    let mut neg_coeffs = Vec::with_capacity(coeffs.len());
    for (i, &c) in coeffs.iter().enumerate() {
        neg_coeffs.push(if i % 2 == 1 { field.neg(c) } else { c });
    }
    let mut prod = vec![0u64; 2 * m + 1];
    for (i, &a) in coeffs.iter().enumerate() {
        for (j, &b) in neg_coeffs.iter().enumerate() {
            let p = field.mul(a, b);
            prod[i + j] = field.add(prod[i + j], p);
        }
    }
    let flip = m % 2 == 1;
    let mut next = Vec::with_capacity(m + 1);
    for k in 0..=m {
        let v = prod[2 * k];
        next.push(if flip { field.neg(v) } else { v });
    }
    next
}

/// Evaluates `t` dense Graeffe steps and compares against `(x - c_top)^m`
/// (recomputed cold in `m(m+1)/2` muls), matching the Dec-14 C0 dense cost model.
pub fn dense_graeffe_membership_check(
    field: &mut CountedField,
    monic_poly: &[u64],
    t: usize,
    c_top: u64,
) -> (bool, u64) {
    let m = monic_poly.len() - 1;
    let start_muls = field.ops().multiplications;
    let mut cur = monic_poly.to_vec();
    for _ in 0..t {
        cur = dense_graeffe_step(field, &cur);
    }
    // Cold recomputation of (x - c_top)^m using m*(m+1)/2 multiplications.
    let neg_c = field.neg(c_top);
    let mut target = vec![1u64];
    for _ in 0..m {
        let mut next = vec![0u64; target.len() + 1];
        for (i, &v) in target.iter().enumerate() {
            let prod = field.mul(v, neg_c);
            next[i] = field.add(next[i], prod);
            next[i + 1] = field.add(next[i + 1], v);
        }
        target = next;
    }
    let muls = field.ops().multiplications - start_muls;
    (cur == target, muls)
}

#[cfg(test)]
mod tests {
    #![deny(warnings)]

    use super::*;

    fn field(modulus: u64) -> CountedField {
        CountedField::new(modulus).expect("test prime")
    }

    fn relation(ordinary: &[(usize, u64)], large_primes: &[(u64, u64)]) -> PartialRelation {
        PartialRelation {
            ordinary: ordinary.to_vec(),
            large_primes: large_primes.to_vec(),
        }
    }

    fn p41() -> (ShortWeierstrass, TwoIsogenyCertificate) {
        let mut field = field(41);
        let source = ShortWeierstrass::new(&mut field, 1, 0).expect("nonsingular source");
        let isogeny =
            TwoIsogenyCertificate::new(&mut field, source, 0).expect("rational 2-torsion");
        (source, isogeny)
    }

    #[test]
    fn full_u64_field_kat_and_composite_rejection() {
        let p = 18_446_744_073_709_551_557;
        let mut field = field(p);
        let a = 18_446_744_073_709_551_556;
        assert_eq!(field.add(a, a), p - 2);
        assert_eq!(field.mul(a, a), 1);
        assert_eq!(field.mul(p - 2, 3), p - 6);
        let inverse = field.inverse(123_456_789).expect("nonzero inverse");
        assert_eq!(field.mul(123_456_789, inverse), 1);
        assert!(CountedField::new(18_446_744_073_709_551_615).is_err());
        assert!(is_prime_u64(p));
        assert!(!is_prime_u64(p + 2));
    }

    #[test]
    fn large_prime_matching_kat_and_rank_are_independent() {
        let mut matcher = LargePrimeMatcher::new(17).expect("prime relation field");
        assert!(matcher
            .insert(&relation(&[(0, 1)], &[(101, 1)]))
            .expect("insert")
            .is_none());
        let matched = matcher
            .insert(&relation(&[(1, 1)], &[(101, 1)]))
            .expect("insert")
            .expect("large prime cancels");
        assert_eq!(matched, relation(&[(0, 16), (1, 1)], &[]));
        assert_eq!(matcher.unmatched_rows().len(), 1);
        let second = matcher
            .insert(&relation(&[(2, 2), (2, 16)], &[]))
            .expect("insert")
            .expect("full row");
        assert_eq!(second, relation(&[(2, 1)], &[]));
        let ledger = matcher.ledger();
        assert_eq!(ledger.submitted, 3);
        assert_eq!(ledger.initially_full, 1);
        assert_eq!(ledger.emitted_full, 2);
        assert_eq!(ledger.eliminations, 1);
        assert!(ledger.ops.multiplications > 0);

        let mut rank = RelationRank::new(17).expect("rank field");
        assert!(rank.insert(&matched).expect("rank insert"));
        assert!(rank.insert(&second).expect("rank insert"));
        assert!(!rank.insert(&second).expect("dependent rank insert"));
        assert_eq!(rank.rank(), 2);
        assert_eq!(rank.dependent_rows, 1);
        assert!(rank.insert(&relation(&[], &[(7, 1)])).is_err());
    }

    #[test]
    fn cost_ledger_aggregates_all_stages_without_weighting() {
        let mut ledger = CostLedger::default();
        let ops = OperationCount {
            multiplications: 3,
            inversions: 1,
            probes: 2,
            rejected_probes: 1,
            ..OperationCount::default()
        };
        ledger.charge(CostStage::Setup, ops).expect("setup charge");
        ledger
            .charge(CostStage::Matching, ops)
            .expect("matching charge");
        ledger.charge_memory(12).expect("memory charge");
        assert_eq!(ledger.stage(CostStage::Matching).multiplications, 3);
        assert_eq!(
            ledger
                .total()
                .expect("total")
                .raw_total()
                .expect("raw total"),
            14
        );
        assert_eq!(ledger.memory_cells, 12);
        assert_eq!(SUPPORT_GAPS.len(), 5);
    }

    #[test]
    fn kummer_character_and_binary_tower_kat() {
        let mut character = KummerMembership::new(field(41), 5, 3).expect("degree divides forty");
        assert_eq!(character.kappa, 5);
        assert_eq!(
            character.contains(30),
            MembershipResult {
                member: true,
                character: 1
            }
        );
        assert!(!character.contains(31).member);
        let mut power_residues =
            KummerMembership::power_residues(field(41), 5, 3).expect("power-residue coset");
        assert_eq!(power_residues.kappa, 8);
        assert!(power_residues.contains(14).member);
        assert!(!power_residues.contains(30).member);
        assert_eq!(
            character.contains(0),
            MembershipResult {
                member: false,
                character: 0
            }
        );

        let mut tower =
            SmallPkmTower::with_generator(field(41), 2, 3, 32).expect("order-four root");
        assert_eq!(tower.abscissae(), &[3, 14, 27, 38]);
        let path = tower.membership_path(14).expect("member path");
        assert_eq!(path, &[32, 40]);
        assert!(tower.verify_path(14, &path).expect("path verification"));
        assert!(!tower
            .verify_path(14, &[32, 1])
            .expect("bad path verification"));
        assert!(tower.membership_path(15).is_none());
        assert!(SmallPkmTower::new(field(43), 2, 1).is_err());
        assert!(SmallPkmTower::new(field(41), MAX_TOWER_HEIGHT + 1, 1).is_err());
    }

    #[test]
    fn two_isogeny_and_torsion_square_class_kat() {
        let (source, isogeny) = p41();
        assert_eq!(isogeny.t, 1);
        assert_eq!(
            isogeny.destination,
            ShortWeierstrass {
                modulus: 41,
                a: 37,
                b: 0
            }
        );
        let point = Point::Affine { x: 2, y: 16 };
        let mut field = field(41);
        assert!(source.contains(&mut field, point).expect("source point"));
        assert_eq!(
            isogeny.map(&mut field, point).expect("map"),
            Point::Affine { x: 23, y: 12 }
        );
        assert_eq!(
            isogeny
                .map(&mut field, Point::Affine { x: 0, y: 0 })
                .expect("kernel map"),
            Point::Infinity
        );
        let certificate = isogeny
            .square_class_certificate(&mut field, point)
            .expect("square class");
        assert_eq!(certificate.translated_point, Point::Affine { x: 21, y: 37 });
        assert_eq!(certificate.product, 1);
        assert_eq!(certificate.quotient, 5);
        certificate
            .verify(&mut field)
            .expect("independent square-class replay");
        let mut tampered = certificate;
        tampered.product = 2;
        assert!(tampered.verify(&mut field).is_err());
    }

    #[test]
    fn two_isogeny_is_an_exhaustive_small_curve_homomorphism() {
        let (source, isogeny) = p41();
        let mut enumeration_field = field(41);
        let mut points = vec![Point::Infinity];
        for x in 0..41 {
            let rhs = source.rhs(&mut enumeration_field, x).expect("rhs");
            if let Some(y) = enumeration_field.sqrt(rhs) {
                points.push(Point::Affine { x, y });
                if y != 0 {
                    points.push(Point::Affine { x, y: 41 - y });
                }
            }
        }
        assert!(points.len() > 10);
        let mut field = field(41);
        let images: Vec<Point> = points
            .iter()
            .map(|&point| isogeny.map(&mut field, point).expect("mapped point"))
            .collect();
        for (&left, &left_image) in points.iter().zip(&images) {
            for (&right, &right_image) in points.iter().zip(&images) {
                let source_sum = source.add(&mut field, left, right).expect("source sum");
                let mapped_sum = isogeny.map(&mut field, source_sum).expect("mapped sum");
                let image_sum = isogeny
                    .destination
                    .add(&mut field, left_image, right_image)
                    .expect("destination sum");
                assert_eq!(mapped_sum, image_sum);
            }
            if let Point::Affine { x, .. } = left {
                if x != isogeny.kernel_x {
                    isogeny
                        .square_class_certificate(&mut field, left)
                        .expect("square-class certificate");
                }
            }
        }
    }

    #[test]
    fn orbit_closes_under_torsion_involution_and_reports_poles() {
        let (source, isogeny) = p41();
        let mut field = field(41);
        let orbit =
            orbit_closure(&mut field, source, &[2, 0], &[isogeny], 3).expect("closed orbit");
        assert_eq!(orbit.abscissae, &[0, 2, 21]);
        assert_eq!(orbit.pole_transitions, 1);
        assert!(orbit_closure(&mut field, source, &[2, 0], &[isogeny], 1).is_err());
    }

    #[test]
    fn same_base_transport_checks_points_target_and_relation() {
        let (_, isogeny) = p41();
        let point = Point::Affine { x: 2, y: 16 };
        let image = Point::Affine { x: 23, y: 12 };
        let source_base = vec![LabelledPoint {
            label: "P0".into(),
            point,
        }];
        let destination_base = vec![LabelledPoint {
            label: "P0".into(),
            point: image,
        }];
        let mut field = field(41);
        let source_target = isogeny
            .source
            .scalar_mul(&mut field, 3, point)
            .expect("source target");
        let destination_target = isogeny
            .destination
            .scalar_mul(&mut field, 3, image)
            .expect("destination target");
        let report = verify_same_base_transport(
            &mut field,
            &isogeny,
            &source_base,
            &destination_base,
            source_target,
            destination_target,
            &[(0, 3)],
        )
        .expect("valid arbitrary-target transport");
        assert_eq!(report.base_points, 1);
        assert!(report.relation_checked);
        assert!(!report.native_base);

        assert!(verify_same_base_transport(
            &mut field,
            &isogeny,
            &source_base,
            &destination_base,
            point,
            point,
            &[(0, 1)],
        )
        .is_err());
        let wrong_label = vec![LabelledPoint {
            label: "Q0".into(),
            point: image,
        }];
        assert!(verify_same_base_transport(
            &mut field,
            &isogeny,
            &source_base,
            &wrong_label,
            image,
            image,
            &[(0, 1)],
        )
        .is_err());
    }

    #[test]
    fn invalid_curve_points_and_nonprime_relation_moduli_are_rejected() {
        let mut field = field(41);
        let source = ShortWeierstrass::new(&mut field, 1, 0).expect("curve");
        assert!(source
            .add(&mut field, Point::Affine { x: 2, y: 1 }, Point::Infinity)
            .is_err());
        assert!(ShortWeierstrass::new(&mut field, 0, 0).is_err());
        assert!(TwoIsogenyCertificate::new(&mut field, source, 2).is_err());
        assert!(LargePrimeMatcher::new(21).is_err());
        assert!(KummerMembership::new(CountedField::new(41).expect("field"), 6, 1).is_err());
    }

    #[test]
    fn three_isogeny_is_exhaustive_small_curve_homomorphism_and_rejects_bad_kernels() {
        // E: y^2 = x^3 + 1 over F_43 has #E = 48 (divisible by 3) and rational 3-torsion (0, 1).
        let mut field = field(43);
        let source = ShortWeierstrass::new(&mut field, 0, 1).expect("nonsingular");
        let kernel = Point::Affine { x: 0, y: 1 };
        let iso = ThreeIsogenyCertificate::new(&mut field, source, kernel).expect("3-isogeny");
        // Exceptional branches: infinity, 2-torsion, non-3-torsion rejected as kernel
        assert!(ThreeIsogenyCertificate::new(&mut field, source, Point::Infinity).is_err());
        assert!(ThreeIsogenyCertificate::new(&mut field, source, Point::Affine { x: 42, y: 0 }).is_err());
        // Enumerate all affine points on E(F_43)
        let mut points = vec![Point::Infinity];
        for x in 0..43 {
            let rhs = source.rhs(&mut field, x).expect("rhs");
            if let Some(y) = field.sqrt(rhs) {
                points.push(Point::Affine { x, y });
                if y != 0 {
                    points.push(Point::Affine { x, y: 43 - y });
                }
            }
        }
        assert!(points.len() >= 12);
        let images: Vec<Point> = points
            .iter()
            .map(|&pt| iso.map(&mut field, pt).expect("map"))
            .collect();
        // Kernel {O, (0,1), (0,42)} maps to Infinity
        assert_eq!(iso.map(&mut field, kernel).expect("k"), Point::Infinity);
        assert_eq!(
            iso.map(&mut field, Point::Affine { x: 0, y: 42 }).expect("-k"),
            Point::Infinity
        );
        // Exhaustive homomorphism check
        for (&p1, &im1) in points.iter().zip(&images) {
            for (&p2, &im2) in points.iter().zip(&images) {
                let sum = source.add(&mut field, p1, p2).expect("sum");
                let mapped_sum = iso.map(&mut field, sum).expect("mapped sum");
                let im_sum = iso.destination.add(&mut field, im1, im2).expect("im sum");
                assert_eq!(mapped_sum, im_sum);
            }
        }
    }

    #[test]
    fn mixed_isogeny_chain_dual_satisfies_phi_hat_compose_phi_eq_deg() {
        // E: y^2 = x^3 + 1 over F_43 has both rational 2-torsion (-1,0) and 3-torsion (0,1).
        let mut field = field(43);
        let e0 = ShortWeierstrass::new(&mut field, 0, 1).expect("e0");
        let step1 = TwoIsogenyCertificate::new(&mut field, e0, 42).expect("2-iso");
        let three_pts = find_rational_three_torsion(&mut field, step1.destination).expect("3-tor");
        assert!(!three_pts.is_empty(), "codomain retains rational 3-torsion");
        let step2 = ThreeIsogenyCertificate::new(&mut field, step1.destination, three_pts[0])
            .expect("3-iso");
        let chain = IsogenyChain::new(
            &mut field,
            vec![IsogenyStep::Deg2(step1), IsogenyStep::Deg3(step2)],
        )
        .expect("chain");
        assert_eq!(chain.degree, 6);
        let dual = chain.dual(&mut field).expect("dual chain");
        assert_eq!(dual.source(), chain.destination());
        assert_eq!(dual.destination(), chain.source());
        assert_eq!(dual.degree, 6);

        // Verify Phi_hat(Phi(P)) = [6]P on every point of E0(F_43)
        for x in 0..43 {
            let rhs = e0.rhs(&mut field, x).expect("rhs");
            if let Some(y) = field.sqrt(rhs) {
                let pt = Point::Affine { x, y };
                let im = chain.map(&mut field, pt).expect("phi");
                let back = dual.map(&mut field, im).expect("phi_hat");
                let expected = e0.scalar_mul(&mut field, 6, pt).expect("[6]P");
                assert_eq!(back, expected);
            }
        }
        // Empty chain rejected
        assert!(IsogenyChain::new(&mut field, vec![]).is_err());
    }

    #[test]
    fn cantor_genus2_and_genus3_group_law_and_exceptional_branches() {
        // Genus 2 over F_101: y^2 = x^5 + 3x^3 + 2x + 7
        let mut f101 = field(101);
        let c2 = HyperellipticCurve::new(&mut f101, 2, vec![7, 2, 0, 3, 0, 1]).expect("g=2");
        // Non-squarefree f(x) = x^2*(x-1)*(x-2)*(x-3) must be rejected
        assert!(HyperellipticCurve::new(&mut f101, 2, vec![0, 0, 95, 11, 95, 1]).is_err());
        // Collect first three affine curve points
        let mut pts = Vec::new();
        for x in 0..101 {
            let rhs = c2.f.eval(&mut f101, x);
            if let Some(y) = f101.sqrt(rhs) {
                if y != 0 {
                    pts.push(c2.from_point(&mut f101, x, y).expect("pt"));
                    if pts.len() == 3 {
                        break;
                    }
                }
            }
        }
        let d1 = c2.add(&mut f101, &pts[0], &pts[1]).expect("d1");
        let d2 = c2.add(&mut f101, &pts[1], &pts[2]).expect("d2");
        let d3 = c2.add(&mut f101, &pts[0], &pts[2]).expect("d3");
        assert!(c2.is_valid(&mut f101, &d1).expect("valid"));
        // Associativity: (d1 + d2) + d3 == d1 + (d2 + d3)
        let d12 = c2.add(&mut f101, &d1, &d2).expect("l1");
        let lhs = c2.add(&mut f101, &d12, &d3).expect("lhs");
        let d23 = c2.add(&mut f101, &d2, &d3).expect("r1");
        let rhs = c2.add(&mut f101, &d1, &d23).expect("rhs");
        assert_eq!(lhs, rhs);
        // Exceptional branches: repeated abscissa (doubling), opposite points (cancellation), identity
        let dbl = c2.add(&mut f101, &d1, &d1).expect("dbl");
        assert_eq!(dbl, c2.scalar_mul(&mut f101, 2, &d1).expect("2*d1"));
        let neg_d1 = c2.neg(&mut f101, &d1).expect("neg");
        assert_eq!(c2.add(&mut f101, &d1, &neg_d1).expect("cancel"), c2.identity());
        assert_eq!(c2.add(&mut f101, &d1, &c2.identity()).expect("id"), d1);

        // Genus 3 over F_13: y^2 = x^7 + x + 1
        let mut f13 = field(13);
        let c3 = HyperellipticCurve::new(&mut f13, 3, vec![1, 1, 0, 0, 0, 0, 0, 1]).expect("g=3");
        let p0 = c3.from_point(&mut f13, 0, 1).expect("p0");
        let p3 = c3.scalar_mul(&mut f13, 3, &p0).expect("3p0");
        let p4 = c3.scalar_mul(&mut f13, 4, &p0).expect("4p0");
        let p7 = c3.scalar_mul(&mut f13, 7, &p0).expect("7p0");
        assert_eq!(c3.add(&mut f13, &p3, &p4).expect("3+4"), p7);
        assert!(c3.is_valid(&mut f13, &p7).expect("valid g=3"));
    }

    #[test]
    fn fp3_tower_and_subfield_frobenius_trace_work() {
        // q = 13: 2 is a non-cube mod 13 (2^4 = 16 = 3 != 1).
        let mut f = field(13);
        let ext = Fp3Field::new(&mut f, 2).expect("F_{13^3}");
        let a = Fp3Elem([3, 5, 7]);
        let a_inv = ext.inverse(&mut f, a).expect("inv");
        assert_eq!(ext.mul(&mut f, a, a_inv), Fp3Elem::ONE);
        // Frobenius pi^3 = id
        let p1 = ext.frobenius(&mut f, a);
        let p2 = ext.frobenius(&mut f, p1);
        let p3 = ext.frobenius(&mut f, p2);
        assert_eq!(p3, a);
        // Subfield curve E/F_13: y^2 = x^3 + x + 1 lifted to F_{13^3}
        let curve = EllipticCurveFp3::new(
            &mut f,
            ext,
            Fp3Elem::from_base(1),
            Fp3Elem::from_base(1),
        )
        .expect("E/F_{13^3}");
        // Find a point not in E(F_13) by trying x = t + k
        let mut found = None;
        for c0 in 0..13 {
            let x = Fp3Elem([c0, 1, 0]);
            let rhs = curve.rhs(&mut f, x);
            // Check if rhs is a square in F_{13^3}: y = rhs^((q^3 + 1)/4) since q^3 = 2197 = 1 mod 4 -> use trace/scan
            // Easier: pick y = Fp3Elem([y0, y1, 0]) and check curve? No, just check norm or square!
            // Actually just build (x, y) by taking a base point P0 = (0, 1) and checking Frobenius on a known point:
            // Better: check rhs^((2197-1)/2) == 1 and verify Frobenius is a homomorphism on any point.
            if !rhs.is_zero() {
                // Quick deterministic search for y with y^2 == rhs in small subfield/extension
                let mut acc = Fp3Elem::ONE;
                let mut base = rhs;
                let mut e = (13u64 * 13 * 13 - 1) / 2;
                while e != 0 {
                    if e & 1 == 1 {
                        acc = ext.mul(&mut f, acc, base);
                    }
                    base = ext.square(&mut f, base);
                    e >>= 1;
                }
                if acc == Fp3Elem::ONE {
                    found = Some(x);
                    break;
                }
            }
        }
        assert!(found.is_some());
        // On base-field point P = (0, 1), pi(P) = P and Tr(P) = [3]P
        let base_pt = PointFp3::Affine {
            x: Fp3Elem::ZERO,
            y: Fp3Elem::ONE,
        };
        assert!(curve.contains(&mut f, base_pt));
        assert_eq!(curve.frobenius(&mut f, base_pt), base_pt);
        assert_eq!(
            curve.trace(&mut f, base_pt).expect("tr"),
            curve.scalar_mul(&mut f, 3, base_pt).expect("3P")
        );
    }

    #[test]
    fn c0_dec14_pin_graeffe_dense_mul_formula_matches_exact() {
        let pin = C0PinSpec::DEC14_PIN;
        let mut f = field(pin.k1_p); // K1: p = 12289, p - 1 = 3 * 2^12
        // Build a degree-4 polynomial whose roots all lie in the Kummer tower V_{t=4} (r^16 = c_top).
        // Take root g = 7^((p-1)/16) mod p, roots {g, g^2, g^3, g^4} -> each r^16 = 1 = c_top.
        let root_gen = f.pow(7, (pin.k1_p - 1) / 16);
        let mut poly = vec![1u64];
        let mut r = root_gen;
        for _ in 0..4 {
            let neg_r = f.neg(r);
            let mut next = vec![0u64; poly.len() + 1];
            for (i, &c) in poly.iter().enumerate() {
                let prod = f.mul(c, neg_r);
                next[i] = f.add(next[i], prod);
                next[i + 1] = f.add(next[i + 1], c);
            }
            poly = next;
            r = f.mul(r, root_gen);
        }
        let (accepted, muls) = dense_graeffe_membership_check(&mut f, &poly, 4, 1);
        assert!(accepted, "squarefree Kummer-tower polynomial must pass");
        assert_eq!(
            muls,
            C0PinSpec::expected_graeffe_muls(4, 4),
            "exact Dec-14 closed form t(m+1)^2 + m(m+1)/2"
        );
        // Perturb constant term -> must reject with identical dense mul count
        let mut bad = poly.clone();
        bad[0] = f.add(bad[0], 1);
        let (rejected, muls_bad) = dense_graeffe_membership_check(&mut f, &bad, 4, 1);
        assert!(!rejected);
        assert_eq!(muls_bad, muls);
    }
}
