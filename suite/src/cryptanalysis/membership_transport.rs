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
}
