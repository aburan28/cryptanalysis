//! Exact, deliberately tiny CNF/SMT ECDLP correctness experiment.
//!
//! The SMT theory variables are one-hot finite-domain variables.  Field,
//! curve-point, scalar-multiplication, and Semaev constraints are encoded by
//! complete support tables over the tiny prime field.  This is not a scalable
//! bit-blasted attack: it is a checkable CNF writer and solver harness.
//!
//! Run with `cargo run --example pencils_jets_ribbons_sat_covers_experiment`.
//! Add `--dimacs` to print the deterministic DIMACS instance.  There are no
//! timings or benchmark claims.  `BOUNDED_UNKNOWN` never means UNSAT.

use std::fmt;

type Lit = i32;

const TOY_P: u64 = 17;
const TOY_A: u64 = 2;
const TOY_B: u64 = 2;
const TOY_ORDER: u64 = 19;
const TOY_H_MUL: u64 = 3;
const TOY_TARGET_MUL: u64 = 11;
const INFINITY_VALUE: u64 = TOY_P;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct PrimeField {
    p: u64,
}

impl PrimeField {
    fn new(p: u64) -> Result<Self, String> {
        if p < 5 || !is_prime(p) {
            return Err("the toy requires a prime field of characteristic >= 5".into());
        }
        Ok(Self { p })
    }

    fn add(self, x: u64, y: u64) -> u64 {
        (x + y) % self.p
    }

    fn sub(self, x: u64, y: u64) -> u64 {
        (x + self.p - y % self.p) % self.p
    }

    fn mul(self, x: u64, y: u64) -> u64 {
        (x * y) % self.p
    }

    fn pow(self, mut x: u64, mut e: u64) -> u64 {
        let mut out = 1;
        while e != 0 {
            if e & 1 == 1 {
                out = self.mul(out, x);
            }
            x = self.mul(x, x);
            e >>= 1;
        }
        out
    }

    fn inv(self, x: u64) -> Option<u64> {
        (x % self.p != 0).then(|| self.pow(x, self.p - 2))
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    field: PrimeField,
    a: u64,
    b: u64,
}

impl Curve {
    fn new(p: u64, a: u64, b: u64) -> Result<Self, String> {
        let field = PrimeField::new(p)?;
        if a >= p || b >= p || field.add(field.mul(4, field.pow(a, 3)), field.mul(27, b * b)) == 0 {
            return Err("noncanonical coefficients or singular curve".into());
        }
        Ok(Self { field, a, b })
    }

    fn is_on_curve(self, point: Point) -> bool {
        match point {
            Point::Infinity => true,
            Point::Affine { x, y } if x < self.field.p && y < self.field.p => {
                let f = self.field;
                f.pow(y, 2) == f.add(f.pow(x, 3), f.add(f.mul(self.a, x), self.b))
            }
            Point::Affine { .. } => false,
        }
    }

    fn neg(self, point: Point) -> Point {
        match point {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: self.field.sub(0, y),
            },
        }
    }

    fn add(self, left: Point, right: Point) -> Point {
        let f = self.field;
        match (left, right) {
            (Point::Infinity, p) | (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                assert!(self.is_on_curve(left) && self.is_on_curve(right));
                if x1 == x2 && f.add(y1, y2) == 0 {
                    return Point::Infinity;
                }
                let slope = if left == right {
                    let numerator = f.add(f.mul(3, f.mul(x1, x1)), self.a);
                    let denominator = f.inv(f.mul(2, y1)).expect("nonzero doubling slope");
                    f.mul(numerator, denominator)
                } else {
                    let numerator = f.sub(y2, y1);
                    let denominator = f.inv(f.sub(x2, x1)).expect("distinct noninverse points");
                    f.mul(numerator, denominator)
                };
                let x3 = f.sub(f.sub(f.mul(slope, slope), x1), x2);
                let y3 = f.sub(f.mul(slope, f.sub(x1, x3)), y1);
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    /// Double-and-add is used by the encoder, never to validate its answer.
    fn scalar_mul(self, mut scalar: u64, mut point: Point) -> Point {
        let mut out = Point::Infinity;
        while scalar != 0 {
            if scalar & 1 == 1 {
                out = self.add(out, point);
            }
            point = self.add(point, point);
            scalar >>= 1;
        }
        out
    }

    /// Deliberately separate repeated-addition implementation for replay.
    fn scalar_mul_independent(self, scalar: u64, point: Point) -> Point {
        let mut out = Point::Infinity;
        for _ in 0..scalar {
            out = self.add(out, point);
        }
        out
    }
}

/// Semaev S3(X1,X2,X3), for P1+P2+P3=O on y^2=x^3+ax+b.
/// A target Q in P+H=Q enters with x3=x(Q), since x(-Q)=x(Q).
fn semaev_s3(curve: Curve, x1: u64, x2: u64, x3: u64) -> u64 {
    let f = curve.field;
    let d2 = f.pow(f.sub(x1, x2), 2);
    let sum = f.add(x1, x2);
    let product = f.mul(x1, x2);
    let t1 = f.mul(d2, f.pow(x3, 2));
    let inner = f.add(f.mul(sum, f.add(product, curve.a)), f.mul(2, curve.b));
    let t2 = f.sub(0, f.mul(2, f.mul(inner, x3)));
    let square = f.pow(f.sub(product, curve.a), 2);
    let t3 = f.sub(square, f.mul(4, f.mul(curve.b, sum)));
    f.add(f.add(t1, t2), t3)
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Cnf {
    n_vars: usize,
    clauses: Vec<Vec<Lit>>,
    names: Vec<String>,
}

impl Cnf {
    fn new() -> Self {
        Self {
            n_vars: 0,
            clauses: Vec::new(),
            names: Vec::new(),
        }
    }

    fn var(&mut self, name: String) -> Lit {
        self.n_vars += 1;
        self.names.push(name);
        self.n_vars as Lit
    }

    /// Canonicalizes clauses, removes duplicates, and drops tautologies.
    fn clause(&mut self, mut literals: Vec<Lit>) {
        assert!(literals
            .iter()
            .all(|&l| l != 0 && l.unsigned_abs() as usize <= self.n_vars));
        literals.sort_unstable_by_key(|l| (l.unsigned_abs(), *l < 0));
        literals.dedup();
        if literals
            .windows(2)
            .any(|w| w[0].unsigned_abs() == w[1].unsigned_abs())
        {
            return;
        }
        self.clauses.push(literals);
    }

    fn to_dimacs(&self) -> String {
        let mut out = format!(
            "c exact toy ECDLP; BOUNDED_UNKNOWN is not UNSAT\np cnf {} {}\n",
            self.n_vars,
            self.clauses.len()
        );
        for (i, name) in self.names.iter().enumerate() {
            out.push_str(&format!("c var {} {}\n", i + 1, name));
        }
        for clause in &self.clauses {
            for lit in clause {
                out.push_str(&format!("{lit} "));
            }
            out.push_str("0\n");
        }
        out
    }

    fn satisfied_by(&self, model: &[bool]) -> bool {
        model.len() == self.n_vars
            && self.clauses.iter().all(|clause| {
                clause.iter().any(|&lit| {
                    let value = model[lit.unsigned_abs() as usize - 1];
                    if lit > 0 {
                        value
                    } else {
                        !value
                    }
                })
            })
    }
}

#[derive(Clone, Debug)]
struct DomainVar {
    values: Vec<Lit>,
}

impl DomainVar {
    fn new(cnf: &mut Cnf, name: &'static str, size: usize) -> Self {
        assert!(size > 0);
        let values = (0..size)
            .map(|i| cnf.var(format!("{name}={i}")))
            .collect::<Vec<_>>();
        cnf.clause(values.clone());
        // Exact pairwise cardinality: correct and intentionally simple for
        // domains of at most 2*19 values. No untested XOR/cardinality engine.
        for i in 0..values.len() {
            for j in i + 1..values.len() {
                cnf.clause(vec![-values[i], -values[j]]);
            }
        }
        Self { values }
    }

    fn lit(&self, value: usize) -> Lit {
        self.values[value]
    }

    fn decode(&self, model: &[bool]) -> Option<usize> {
        let selected = self
            .values
            .iter()
            .enumerate()
            .filter_map(|(i, &lit)| model[lit as usize - 1].then_some(i))
            .collect::<Vec<_>>();
        (selected.len() == 1).then_some(selected[0])
    }
}

/// Unary support encoding: each selected value must have an allowed value.
fn allow_unary(cnf: &mut Cnf, variable: &DomainVar, allowed: impl Fn(usize) -> bool) {
    for value in 0..variable.values.len() {
        if !allowed(value) {
            cnf.clause(vec![-variable.lit(value)]);
        }
    }
}

/// Binary support encoding, exact because both arguments are exactly-one.
fn allow_binary(
    cnf: &mut Cnf,
    left: &DomainVar,
    right: &DomainVar,
    mut allowed: impl FnMut(usize, usize) -> bool,
) {
    for a in 0..left.values.len() {
        let mut support = vec![-left.lit(a)];
        support.extend(
            (0..right.values.len())
                .filter(|&b| allowed(a, b))
                .map(|b| right.lit(b)),
        );
        cnf.clause(support);
    }
}

#[derive(Clone, Debug)]
struct ToyEncoding {
    cnf: Cnf,
    /// choice = 2*k + sign, sign 0 means P+H=Q and sign 1 means P-H=Q.
    choice: DomainVar,
    x: DomainVar,
    y: DomainVar,
    scalar: DomainVar,
    curve: Curve,
    generator: Point,
    h: Point,
    target: Point,
}

impl ToyEncoding {
    fn build(secret: u64) -> Result<Self, String> {
        let curve = Curve::new(TOY_P, TOY_A, TOY_B)?;
        let generator = Point::Affine { x: 5, y: 1 };
        assert!(curve.is_on_curve(generator));
        let h = curve.scalar_mul(TOY_H_MUL, generator);
        let target = curve.scalar_mul(secret, generator);
        if target == Point::Infinity {
            return Err("this two-summand toy requires a nonidentity target".into());
        }
        let mut cnf = Cnf::new();
        let choice = DomainVar::new(&mut cnf, "choice(k,sign)", (2 * TOY_ORDER) as usize);
        let x = DomainVar::new(&mut cnf, "P.x(or17=inf)", TOY_P as usize + 1);
        let y = DomainVar::new(&mut cnf, "P.y(or17=inf)", TOY_P as usize + 1);
        let scalar = DomainVar::new(&mut cnf, "recovered_scalar", TOY_ORDER as usize);

        // Field/point domain constraint: infinity has a unique sentinel, and
        // every affine pair satisfies y^2=x^3+ax+b exactly in F_17.
        allow_binary(&mut cnf, &x, &y, |xv, yv| {
            let point = if xv as u64 == INFINITY_VALUE && yv as u64 == INFINITY_VALUE {
                Point::Infinity
            } else if xv as u64 == INFINITY_VALUE || yv as u64 == INFINITY_VALUE {
                return false;
            } else {
                Point::Affine {
                    x: xv as u64,
                    y: yv as u64,
                }
            };
            curve.is_on_curve(point)
        });

        let point_for_choice = |c: usize| curve.scalar_mul((c / 2) as u64, generator);
        let coordinates = |point: Point| match point {
            Point::Infinity => (INFINITY_VALUE as usize, INFINITY_VALUE as usize),
            Point::Affine { x, y } => (x as usize, y as usize),
        };

        // Exact scalar multiplication and point-coordinate constraints.
        allow_binary(&mut cnf, &choice, &x, |c, xv| {
            coordinates(point_for_choice(c)).0 == xv
        });
        allow_binary(&mut cnf, &choice, &y, |c, yv| {
            coordinates(point_for_choice(c)).1 == yv
        });

        // Semaev relation S3(x(P),x(H),x(Q))=0. This is an x-only necessary
        // relation; the ordered point relation below determines its sign.
        let hx = match h {
            Point::Affine { x, .. } => x,
            Point::Infinity => return Err("H is infinity".into()),
        };
        let qx = match target {
            Point::Affine { x, .. } => x,
            Point::Infinity => unreachable!(),
        };
        allow_unary(&mut cnf, &x, |xv| {
            xv as u64 != INFINITY_VALUE && semaev_s3(curve, xv as u64, hx, qx) == 0
        });

        // Ordered full-point relation, not merely an x-only match.
        allow_unary(&mut cnf, &choice, |c| {
            let p = point_for_choice(c);
            let signed_h = if c & 1 == 0 { h } else { curve.neg(h) };
            curve.add(p, signed_h) == target
        });

        // Expose the recovered ECDLP scalar as its own assumption variable.
        allow_binary(&mut cnf, &choice, &scalar, |c, d| {
            let k = (c / 2) as u64;
            let recovered = if c & 1 == 0 {
                (k + TOY_H_MUL) % TOY_ORDER
            } else {
                (k + TOY_ORDER - TOY_H_MUL) % TOY_ORDER
            };
            recovered as usize == d
        });

        Ok(Self {
            cnf,
            choice,
            x,
            y,
            scalar,
            curve,
            generator,
            h,
            target,
        })
    }

    fn scalar_assumption(&self, scalar: u64) -> Lit {
        self.scalar.lit(scalar as usize)
    }

    fn decode(&self, model: &[bool]) -> Result<Witness, String> {
        if !self.cnf.satisfied_by(model) {
            return Err("SAT model does not satisfy the independent CNF checker".into());
        }
        let c = self
            .choice
            .decode(model)
            .ok_or("choice is not exactly one")?;
        let d = self
            .scalar
            .decode(model)
            .ok_or("scalar is not exactly one")? as u64;
        let xv = self.x.decode(model).ok_or("x is not exactly one")?;
        let yv = self.y.decode(model).ok_or("y is not exactly one")?;
        let point = if xv as u64 == INFINITY_VALUE && yv as u64 == INFINITY_VALUE {
            Point::Infinity
        } else if xv as u64 != INFINITY_VALUE && yv as u64 != INFINITY_VALUE {
            Point::Affine {
                x: xv as u64,
                y: yv as u64,
            }
        } else {
            return Err("mixed infinity sentinel".into());
        };
        Ok(Witness {
            scalar: d,
            split_scalar: (c / 2) as u64,
            subtract_h: c & 1 == 1,
            point,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Witness {
    scalar: u64,
    split_scalar: u64,
    subtract_h: bool,
    point: Point,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Verification {
    point: bool,
    semaev: bool,
    relation: bool,
    scalar: bool,
}

/// Independent semantic verification: this reads no CNF or solver state.
fn verify_witness(encoding: &ToyEncoding, witness: Witness) -> Verification {
    let curve = encoding.curve;
    let point = curve.is_on_curve(witness.point)
        && curve.scalar_mul_independent(witness.split_scalar, encoding.generator) == witness.point;
    let semaev = match (witness.point, encoding.h, encoding.target) {
        (Point::Affine { x, .. }, Point::Affine { x: hx, .. }, Point::Affine { x: qx, .. }) => {
            semaev_s3(curve, x, hx, qx) == 0
        }
        _ => false,
    };
    let signed_h = if witness.subtract_h {
        curve.neg(encoding.h)
    } else {
        encoding.h
    };
    let relation = curve.add(witness.point, signed_h) == encoding.target;
    let expected = if witness.subtract_h {
        (witness.split_scalar + TOY_ORDER - TOY_H_MUL) % TOY_ORDER
    } else {
        (witness.split_scalar + TOY_H_MUL) % TOY_ORDER
    };
    let scalar = witness.scalar < TOY_ORDER
        && witness.scalar == expected
        && curve.scalar_mul_independent(witness.scalar, encoding.generator) == encoding.target;
    Verification {
        point,
        semaev,
        relation,
        scalar,
    }
}

impl Verification {
    fn all(self) -> bool {
        self.point && self.semaev && self.relation && self.scalar
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct SolverStats {
    assumptions: u64,
    decisions: u64,
    conflicts: u64,
    backtracks: u64,
    propagations: u64,
    nodes: u64,
    clause_visits: u64,
    literal_visits: u64,
    max_depth: u64,
    learnt_clauses: u64,
    restarts: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SolveStatus {
    Sat,
    Unsat,
    BoundedUnknown,
}

impl fmt::Display for SolveStatus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Sat => "SAT",
            Self::Unsat => "UNSAT",
            Self::BoundedUnknown => "BOUNDED_UNKNOWN",
        })
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct SolveOutcome {
    status: SolveStatus,
    model: Option<Vec<bool>>,
    stats: SolverStats,
}

/// Deterministic direct DPLL baseline with literal assumptions.  It performs
/// no learning or restarts (the corresponding counters are explicitly zero).
/// A conflict cap is a resource bound, never a refutation.
fn solve_dpll(cnf: &Cnf, assumptions: &[Lit], conflict_budget: u64) -> SolveOutcome {
    let mut stats = SolverStats::default();
    let mut assignment = vec![-1i8; cnf.n_vars];
    for &lit in assumptions {
        assert!(lit != 0 && lit.unsigned_abs() as usize <= cnf.n_vars);
        stats.assumptions += 1;
        let index = lit.unsigned_abs() as usize - 1;
        let value = if lit > 0 { 1 } else { 0 };
        if assignment[index] != -1 && assignment[index] != value {
            stats.conflicts = 1;
            return SolveOutcome {
                status: SolveStatus::Unsat,
                model: None,
                stats,
            };
        }
        assignment[index] = value;
    }
    let mut model = None;
    let status = search(
        cnf,
        &mut assignment,
        conflict_budget,
        0,
        &mut stats,
        &mut model,
    );
    SolveOutcome {
        status,
        model,
        stats,
    }
}

fn propagate(cnf: &Cnf, assignment: &mut [i8], stats: &mut SolverStats) -> bool {
    loop {
        let mut changed = false;
        for clause in &cnf.clauses {
            stats.clause_visits += 1;
            let mut satisfied = false;
            let mut unassigned = None;
            let mut unassigned_count = 0usize;
            for &lit in clause {
                stats.literal_visits += 1;
                let index = lit.unsigned_abs() as usize - 1;
                match assignment[index] {
                    -1 => {
                        unassigned = Some(lit);
                        unassigned_count += 1;
                    }
                    value => {
                        let is_true = (value == 1) == (lit > 0);
                        if is_true {
                            satisfied = true;
                            break;
                        }
                    }
                }
            }
            if satisfied {
                continue;
            }
            match (unassigned_count, unassigned) {
                (0, _) => {
                    stats.conflicts += 1;
                    return true;
                }
                (1, Some(lit)) => {
                    assignment[lit.unsigned_abs() as usize - 1] = if lit > 0 { 1 } else { 0 };
                    stats.propagations += 1;
                    changed = true;
                }
                _ => {}
            }
        }
        if !changed {
            return false;
        }
    }
}

fn search(
    cnf: &Cnf,
    assignment: &mut Vec<i8>,
    conflict_budget: u64,
    depth: u64,
    stats: &mut SolverStats,
    model: &mut Option<Vec<bool>>,
) -> SolveStatus {
    stats.nodes += 1;
    stats.max_depth = stats.max_depth.max(depth);
    if propagate(cnf, assignment, stats) {
        return if stats.conflicts >= conflict_budget {
            SolveStatus::BoundedUnknown
        } else {
            SolveStatus::Unsat
        };
    }
    let variable = match assignment.iter().position(|&value| value == -1) {
        Some(index) => index,
        None => {
            *model = Some(assignment.iter().map(|&value| value == 1).collect());
            return SolveStatus::Sat;
        }
    };
    stats.decisions += 1;
    // Fixed variable order and false-before-true phase make replay byte-exact.
    for value in [0i8, 1i8] {
        let mut branch = assignment.clone();
        branch[variable] = value;
        match search(cnf, &mut branch, conflict_budget, depth + 1, stats, model) {
            SolveStatus::Sat => return SolveStatus::Sat,
            SolveStatus::BoundedUnknown => return SolveStatus::BoundedUnknown,
            SolveStatus::Unsat => stats.backtracks += 1,
        }
    }
    SolveStatus::Unsat
}

fn print_outcome(label: &str, outcome: &SolveOutcome) {
    let s = outcome.stats;
    println!(
        "{label}: status={} assumptions={} decisions={} conflicts={} backtracks={} propagations={} nodes={} clause_visits={} literal_visits={} max_depth={} learnt_clauses={} restarts={}",
        outcome.status, s.assumptions, s.decisions, s.conflicts, s.backtracks,
        s.propagations, s.nodes, s.clause_visits, s.literal_visits, s.max_depth,
        s.learnt_clauses, s.restarts
    );
}

fn run() -> Result<(), String> {
    let encoding = ToyEncoding::build(TOY_TARGET_MUL)?;
    if std::env::args().any(|arg| arg == "--dimacs") {
        print!("{}", encoding.cnf.to_dimacs());
        return Ok(());
    }
    println!("kind=exact_toy correctness_control_only p=17 order=19 target=[11]G");
    println!(
        "cnf: variables={} clauses={}",
        encoding.cnf.n_vars,
        encoding.cnf.clauses.len()
    );

    let first = solve_dpll(&encoding.cnf, &[], u64::MAX);
    print_outcome("solve", &first);
    if first.status != SolveStatus::Sat {
        return Err("planted toy control did not solve".into());
    }
    let witness = encoding.decode(first.model.as_ref().unwrap())?;
    let verification = verify_witness(&encoding, witness);
    println!(
        "witness: scalar={} split_scalar={} subtract_h={} point={:?} independent_point={} independent_semaev={} independent_relation={} independent_scalar={}",
        witness.scalar, witness.split_scalar, witness.subtract_h, witness.point,
        verification.point, verification.semaev, verification.relation, verification.scalar
    );
    if !verification.all() {
        return Err("independent semantic verification rejected the model".into());
    }

    let replay = solve_dpll(&encoding.cnf, &[], u64::MAX);
    print_outcome("deterministic_replay", &replay);
    if replay != first {
        return Err("deterministic replay differed".into());
    }

    let wrong_scalar = (TOY_TARGET_MUL + 1) % TOY_ORDER;
    let unsat = solve_dpll(
        &encoding.cnf,
        &[encoding.scalar_assumption(wrong_scalar)],
        u64::MAX,
    );
    print_outcome("wrong_scalar_assumption", &unsat);
    if unsat.status != SolveStatus::Unsat {
        return Err("wrong scalar assumption was not refuted".into());
    }

    let bounded = solve_dpll(
        &encoding.cnf,
        &[encoding.scalar_assumption(wrong_scalar)],
        0,
    );
    print_outcome("zero_conflict_budget", &bounded);
    if bounded.status != SolveStatus::BoundedUnknown {
        return Err("zero conflict budget must be BOUNDED_UNKNOWN".into());
    }

    println!("BLOCKED full_SAT_solvers: no external full solver is integrated or claimed");
    println!("BLOCKED large_ECDLP: finite-domain CNF tables are toy-only and do not scale");
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toy() -> ToyEncoding {
        ToyEncoding::build(TOY_TARGET_MUL).unwrap()
    }

    #[test]
    fn curve_group_and_exceptions_are_exact() {
        let encoding = toy();
        let c = encoding.curve;
        let g = encoding.generator;
        assert_eq!(c.scalar_mul(TOY_ORDER, g), Point::Infinity);
        for k in 0..TOY_ORDER {
            assert_eq!(c.scalar_mul(k, g), c.scalar_mul_independent(k, g));
            let p = c.scalar_mul(k, g);
            assert_eq!(c.add(p, c.neg(p)), Point::Infinity);
            assert_eq!(c.add(p, Point::Infinity), p);
            assert!(c.is_on_curve(p));
        }
        // Use an even-order control curve for the exceptional y=0 doubling;
        // the primary toy group has prime order 19 and no affine 2-torsion.
        let even_curve = Curve::new(7, 6, 0).unwrap(); // y^2=x^3-x
        let two_torsion = Point::Affine { x: 0, y: 0 };
        assert!(even_curve.is_on_curve(two_torsion));
        assert_eq!(even_curve.add(two_torsion, two_torsion), Point::Infinity);
    }

    #[test]
    fn semaev_and_witness_verification_cover_all_targets() {
        for secret in 1..TOY_ORDER {
            let encoding = ToyEncoding::build(secret).unwrap();
            let h = encoding.h;
            let q = encoding.target;
            for k in 0..TOY_ORDER {
                for subtract in [false, true] {
                    let p = encoding.curve.scalar_mul(k, encoding.generator);
                    let sh = if subtract { encoding.curve.neg(h) } else { h };
                    if encoding.curve.add(p, sh) != q {
                        continue;
                    }
                    let scalar = if subtract {
                        (k + TOY_ORDER - TOY_H_MUL) % TOY_ORDER
                    } else {
                        (k + TOY_H_MUL) % TOY_ORDER
                    };
                    let witness = Witness {
                        scalar,
                        split_scalar: k,
                        subtract_h: subtract,
                        point: p,
                    };
                    let checked = verify_witness(&encoding, witness);
                    assert!(
                        checked.point && checked.relation && checked.scalar,
                        "secret={secret} k={k} subtract={subtract}: {checked:?}"
                    );
                    if p != Point::Infinity {
                        assert!(
                            checked.semaev,
                            "affine Semaev check: secret={secret} k={k} subtract={subtract}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn dimacs_writer_is_deterministic_and_canonical() {
        let mut cnf = Cnf::new();
        let a = cnf.var("a".into());
        let b = cnf.var("b".into());
        cnf.clause(vec![b, a, b]);
        cnf.clause(vec![a, -a]);
        cnf.clause(vec![]);
        let text = cnf.to_dimacs();
        assert!(text.contains("p cnf 2 2\n"));
        assert!(text.contains("1 2 0\n"));
        assert!(text.ends_with("0\n"));
        assert_eq!(text, cnf.to_dimacs());
        assert!(!cnf.satisfied_by(&[true, true]));
    }

    #[test]
    fn dpll_distinguishes_sat_unsat_and_bounded_unknown() {
        let mut cnf = Cnf::new();
        let a = cnf.var("a".into());
        let b = cnf.var("b".into());
        cnf.clause(vec![a, b]);
        cnf.clause(vec![-a, b]);
        let sat = solve_dpll(&cnf, &[], u64::MAX);
        assert_eq!(sat.status, SolveStatus::Sat);
        assert!(cnf.satisfied_by(sat.model.as_ref().unwrap()));
        assert_eq!(sat.stats.learnt_clauses, 0);
        assert_eq!(sat.stats.restarts, 0);

        let unsat = solve_dpll(&cnf, &[-b], u64::MAX);
        assert_eq!(unsat.status, SolveStatus::Unsat);
        let mut needs_conflict = Cnf::new();
        let x = needs_conflict.var("x".into());
        let y = needs_conflict.var("y".into());
        needs_conflict.clause(vec![x, y]);
        needs_conflict.clause(vec![-x, y]);
        needs_conflict.clause(vec![x, -y]);
        needs_conflict.clause(vec![-x, -y]);
        let bounded = solve_dpll(&needs_conflict, &[], 0);
        assert_eq!(bounded.status, SolveStatus::BoundedUnknown);
        assert!(bounded.model.is_none());
    }

    #[test]
    fn contradictory_assumptions_are_unsat_even_with_zero_budget() {
        let mut cnf = Cnf::new();
        let a = cnf.var("a".into());
        cnf.clause(vec![a]);
        let result = solve_dpll(&cnf, &[a, -a], 0);
        assert_eq!(result.status, SolveStatus::Unsat);
        assert_eq!(result.stats.assumptions, 2);
    }

    #[test]
    fn end_to_end_model_replay_and_assumptions() {
        let encoding = toy();
        let first = solve_dpll(&encoding.cnf, &[], u64::MAX);
        assert_eq!(first.status, SolveStatus::Sat);
        let witness = encoding.decode(first.model.as_ref().unwrap()).unwrap();
        assert!(verify_witness(&encoding, witness).all());
        assert_eq!(witness.scalar, TOY_TARGET_MUL);
        assert_eq!(solve_dpll(&encoding.cnf, &[], u64::MAX), first);

        let correct = solve_dpll(
            &encoding.cnf,
            &[encoding.scalar_assumption(TOY_TARGET_MUL)],
            u64::MAX,
        );
        assert_eq!(correct.status, SolveStatus::Sat);
        for wrong in 0..TOY_ORDER {
            if wrong == TOY_TARGET_MUL {
                continue;
            }
            let result = solve_dpll(
                &encoding.cnf,
                &[encoding.scalar_assumption(wrong)],
                u64::MAX,
            );
            assert_eq!(result.status, SolveStatus::Unsat, "wrong scalar {wrong}");
        }
    }

    #[test]
    fn independent_verifier_rejects_mutations() {
        let encoding = toy();
        let result = solve_dpll(&encoding.cnf, &[], u64::MAX);
        let witness = encoding.decode(result.model.as_ref().unwrap()).unwrap();
        let mut wrong_scalar = witness;
        wrong_scalar.scalar = (wrong_scalar.scalar + 1) % TOY_ORDER;
        assert!(!verify_witness(&encoding, wrong_scalar).scalar);
        let mut wrong_sign = witness;
        wrong_sign.subtract_h = !wrong_sign.subtract_h;
        assert!(!verify_witness(&encoding, wrong_sign).all());
        let mut wrong_point = witness;
        wrong_point.point = encoding.generator;
        assert!(!verify_witness(&encoding, wrong_point).all());
    }

    #[test]
    fn zero_budget_is_unknown_not_a_refutation_or_certificate() {
        let encoding = toy();
        let wrong = (TOY_TARGET_MUL + 1) % TOY_ORDER;
        let result = solve_dpll(&encoding.cnf, &[encoding.scalar_assumption(wrong)], 0);
        assert_eq!(result.status, SolveStatus::BoundedUnknown);
        assert!(result.model.is_none());
        assert!(result.stats.conflicts > 0);
    }
}
