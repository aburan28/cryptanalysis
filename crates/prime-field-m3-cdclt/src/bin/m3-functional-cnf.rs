use prime_field_m3_cdclt::field::{is_prime_u64, sha256_hex};
use prime_field_m3_cdclt::selector::Lit;
use prime_field_m3_cdclt::{sqrt_mod_canonical, CurveFp, FpOps, PointFp};
use std::collections::{HashMap, HashSet};
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::Path;

const W: usize = 20;
const TRUE: Lit = 19;

struct Instance {
    curve: CurveFp,
    target: PointFp,
    points: [Vec<PointFp>; 3],
}

fn field<'a>(fields: &HashMap<&str, &'a str>, name: &str) -> Result<&'a str, String> {
    fields
        .get(name)
        .copied()
        .ok_or_else(|| format!("missing IR field {name}"))
}

fn number(fields: &HashMap<&str, &str>, name: &str) -> Result<u64, String> {
    field(fields, name)?
        .parse()
        .map_err(|_| format!("invalid integer in IR field {name}"))
}

fn parse_ir(ir: &str) -> Result<Instance, String> {
    let mut lines = ir.lines();
    if lines.next() != Some("prime-field-m3-ir/v2") {
        return Err("wrong canonical IR version".into());
    }
    let mut fields = HashMap::new();
    for line in lines {
        let (key, value) = line
            .split_once('=')
            .ok_or_else(|| format!("malformed IR line {line}"))?;
        if fields.insert(key, value).is_some() {
            return Err(format!("duplicate IR field {key}"));
        }
    }
    if number(&fields, "rung_s")? != 5
        || field(&fields, "selector_semantics")?
            != "compact-binary-radix-index-plus-rational-lift-sign"
    {
        return Err("unsupported rung or selector semantics".into());
    }
    let curve = CurveFp {
        p: number(&fields, "p")?,
        a: number(&fields, "a")?,
        b: number(&fields, "b")?,
    };
    if !is_prime_u64(curve.p)
        || !is_prime_u64(number(&fields, "group_order")?)
        || !curve.is_nonsingular()
    {
        return Err("invalid prime-field curve or group order".into());
    }
    let (qx, qy) = field(&fields, "target")?
        .split_once(',')
        .ok_or("invalid target coordinates")?;
    let target = PointFp::affine(
        qx.parse().map_err(|_| "invalid target x")?,
        qy.parse().map_err(|_| "invalid target y")?,
    );
    let mut ops = FpOps::default();
    if !curve.on_curve(target, &mut ops) {
        return Err("target is not on the IR curve".into());
    }
    let mut points: [Vec<PointFp>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut seen_x = HashSet::new();
    for w in 0..3 {
        let name = format!("window{w}");
        let xs: Vec<u64> = field(&fields, &name)?
            .split(',')
            .map(|x| x.parse().map_err(|_| format!("invalid {name} abscissa")))
            .collect::<Result<_, _>>()?;
        if xs.len() != 32 || xs.windows(2).any(|pair| pair[0] >= pair[1]) {
            return Err(format!("{name} must have 32 sorted distinct abscissae"));
        }
        for x in xs {
            if x >= curve.p || !seen_x.insert(x) {
                return Err(format!("{name} has an out-of-field or repeated abscissa"));
            }
            let y = sqrt_mod_canonical(curve.rhs(x, &mut ops), curve.p, &mut ops)
                .ok_or_else(|| format!("{name} contains a non-rational abscissa"))?;
            if y == 0 {
                return Err(format!("{name} contains a one-lift abscissa"));
            }
            points[w].push(curve.point_from_canonical_lift(x, y, 0));
            points[w].push(curve.point_from_canonical_lift(x, y, 1));
        }
    }
    if points[2].iter().any(|point| point.x == target.x) {
        return Err("target and third window must have disjoint abscissae".into());
    }
    Ok(Instance {
        curve,
        target,
        points,
    })
}

#[derive(Clone)]
struct Circuit {
    values: Vec<bool>,
    defined: Vec<bool>,
    clauses: Vec<Vec<Lit>>,
}

impl Circuit {
    fn new(selector: u32) -> Self {
        let mut values = vec![false];
        let mut defined = vec![true];
        for bit in 0..18 {
            values.push((selector >> bit) & 1 != 0);
            defined.push(true);
        }
        values.push(true);
        defined.push(true);
        Self {
            values,
            defined,
            clauses: vec![vec![TRUE]],
        }
    }

    fn val(&self, lit: Lit) -> bool {
        let value = self.values[lit.unsigned_abs() as usize];
        if lit > 0 {
            value
        } else {
            !value
        }
    }

    fn fresh(&mut self, value: bool, defined: bool) -> usize {
        let var = self.values.len();
        self.values.push(value);
        self.defined.push(defined);
        var
    }

    fn and_(&mut self, a: Lit, b: Lit) -> Lit {
        if a == -TRUE || b == -TRUE || a == -b {
            return -TRUE;
        }
        if a == TRUE || a == b {
            return b;
        }
        if b == TRUE {
            return a;
        }
        let z = self.fresh(self.val(a) && self.val(b), true) as Lit;
        self.clauses
            .extend([vec![-a, -b, z], vec![a, -z], vec![b, -z]]);
        z
    }

    fn or_(&mut self, a: Lit, b: Lit) -> Lit {
        -self.and_(-a, -b)
    }

    fn xor(&mut self, a: Lit, b: Lit) -> Lit {
        if a == -TRUE {
            return b;
        }
        if b == -TRUE {
            return a;
        }
        if a == TRUE {
            return -b;
        }
        if a == b {
            return -TRUE;
        }
        if a == -b {
            return TRUE;
        }
        let z = self.fresh(self.val(a) != self.val(b), true) as Lit;
        self.clauses.extend([
            vec![a, b, -z],
            vec![-a, -b, -z],
            vec![a, -b, z],
            vec![-a, b, z],
        ]);
        z
    }

    fn mux(&mut self, selector: Lit, a: Lit, b: Lit) -> Lit {
        if a == b {
            return a;
        }
        let z = self.fresh(
            if self.val(selector) {
                self.val(b)
            } else {
                self.val(a)
            },
            true,
        ) as Lit;
        self.clauses.extend([
            vec![selector, -a, z],
            vec![selector, a, -z],
            vec![-selector, -b, z],
            vec![-selector, b, -z],
        ]);
        z
    }

    fn constant(&self, n: u64, width: usize) -> Vec<Lit> {
        assert!(width < 64 && n < (1u64 << width));
        (0..width)
            .map(|bit| if (n >> bit) & 1 != 0 { TRUE } else { -TRUE })
            .collect()
    }

    #[cfg(test)]
    fn input_word(&mut self, n: u64) -> Vec<Lit> {
        (0..W)
            .map(|bit| self.fresh((n >> bit) & 1 != 0, false) as Lit)
            .collect()
    }

    #[cfg(test)]
    fn value(&self, word: &[Lit]) -> u64 {
        word.iter().enumerate().fold(0u64, |value, (bit, lit)| {
            value | (u64::from(self.val(*lit)) << bit)
        })
    }

    fn add_bits(&mut self, a: &[Lit], b: &[Lit], width: usize) -> Vec<Lit> {
        let mut carry = -TRUE;
        let mut out = Vec::with_capacity(width);
        for bit in 0..width {
            let x = a.get(bit).copied().unwrap_or(-TRUE);
            let y = b.get(bit).copied().unwrap_or(-TRUE);
            let t = self.xor(x, y);
            out.push(self.xor(t, carry));
            let xy = self.and_(x, y);
            let tc = self.and_(t, carry);
            carry = self.or_(xy, tc);
        }
        out
    }

    fn sub_bits(&mut self, a: &[Lit], b: &[Lit], width: usize) -> (Vec<Lit>, Lit) {
        let mut carry = TRUE;
        let mut out = Vec::with_capacity(width);
        for bit in 0..width {
            let x = a.get(bit).copied().unwrap_or(-TRUE);
            let y = -b.get(bit).copied().unwrap_or(-TRUE);
            let t = self.xor(x, y);
            out.push(self.xor(t, carry));
            let xy = self.and_(x, y);
            let tc = self.and_(t, carry);
            carry = self.or_(xy, tc);
        }
        (out, carry)
    }

    fn assert_equal(&mut self, a: &[Lit], b: &[Lit]) {
        assert_eq!(a.len(), b.len());
        for (&x, &y) in a.iter().zip(b) {
            self.clauses.extend([vec![-x, y], vec![x, -y]]);
        }
    }

    fn mod_add(&mut self, a: &[Lit], b: &[Lit], p: u64) -> Vec<Lit> {
        let sum = self.add_bits(a, b, W + 1);
        let modulus = self.constant(p, W + 1);
        let (reduced, ge) = self.sub_bits(&sum, &modulus, W + 1);
        (0..W)
            .map(|bit| self.mux(ge, sum[bit], reduced[bit]))
            .collect()
    }

    fn mod_sub(&mut self, a: &[Lit], b: &[Lit], p: u64) -> Vec<Lit> {
        let modulus = self.constant(p, W + 1);
        let (direct, ge) = self.sub_bits(a, b, W + 1);
        let plus_p = self.add_bits(a, &modulus, W + 1);
        let (adjusted, _) = self.sub_bits(&plus_p, b, W + 1);
        (0..W)
            .map(|bit| self.mux(ge, adjusted[bit], direct[bit]))
            .collect()
    }

    fn product(&mut self, a: &[Lit], b: &[Lit]) -> Vec<Lit> {
        let mut total = self.constant(0, 2 * W + 1);
        for (j, &bj) in b.iter().enumerate() {
            let mut row = vec![-TRUE; 2 * W + 1];
            for (i, &ai) in a.iter().enumerate() {
                row[i + j] = self.and_(ai, bj);
            }
            total = self.add_bits(&total, &row, 2 * W + 1);
        }
        total
    }

    fn mod_mul(&mut self, a: &[Lit], b: &[Lit], p: u64) -> Vec<Lit> {
        let product = self.product(a, b);
        let modulus = self.constant(p, W + 1);
        let mut remainder = self.constant(0, W);
        for &product_bit in product.iter().rev() {
            let mut shifted = Vec::with_capacity(W + 1);
            shifted.push(product_bit);
            shifted.extend_from_slice(&remainder);
            let (reduced, ge) = self.sub_bits(&shifted, &modulus, W + 1);
            remainder = (0..W)
                .map(|bit| self.mux(ge, shifted[bit], reduced[bit]))
                .collect();
        }
        remainder
    }

    fn select_point(&mut self, table: &[PointFp], w: usize) -> (Vec<Lit>, Vec<Lit>) {
        let mut chosen = Vec::new();
        for coordinate in 0..2 {
            let mut row: Vec<Vec<Lit>> = table
                .iter()
                .map(|point| self.constant(if coordinate == 0 { point.x } else { point.y }, W))
                .collect();
            for selector in [
                16 + w,
                5 * w + 1,
                5 * w + 2,
                5 * w + 3,
                5 * w + 4,
                5 * w + 5,
            ] {
                row = (0..row.len() / 2)
                    .map(|i| {
                        (0..W)
                            .map(|bit| {
                                self.mux(selector as Lit, row[2 * i][bit], row[2 * i + 1][bit])
                            })
                            .collect()
                    })
                    .collect();
            }
            chosen.push(row.pop().expect("64-point mux table"));
        }
        (chosen[0].clone(), chosen[1].clone())
    }

    fn chord(
        &mut self,
        u: &(Vec<Lit>, Vec<Lit>),
        v: &(Vec<Lit>, Vec<Lit>),
        p: u64,
    ) -> (Vec<Lit>, Vec<Lit>, Vec<Lit>, Vec<Lit>) {
        let (x, y) = u;
        let (vx, vy) = v;
        let d = self.mod_sub(vx, x, p);
        let n = self.mod_sub(vy, y, p);
        let d2 = self.mod_mul(&d, &d, p);
        let d3 = self.mod_mul(&d2, &d, p);
        let n2 = self.mod_mul(&n, &n, p);
        let xsum = self.mod_add(x, vx, p);
        let xsum_d2 = self.mod_mul(&xsum, &d2, p);
        let a = self.mod_sub(&n2, &xsum_d2, p);
        let xd2 = self.mod_mul(x, &d2, p);
        let inner = self.mod_sub(&xd2, &a, p);
        let ninner = self.mod_mul(&n, &inner, p);
        let yd3 = self.mod_mul(y, &d3, p);
        let b = self.mod_sub(&ninner, &yd3, p);
        (a, b, d2, d3)
    }

    #[cfg(test)]
    fn all_clauses_satisfied(&self) -> bool {
        self.clauses.iter().all(|clause| {
            clause.iter().any(|lit| {
                let value = self.values[lit.unsigned_abs() as usize];
                if *lit > 0 {
                    value
                } else {
                    !value
                }
            })
        })
    }
}

fn build(inst: &Instance, selector: u32) -> Circuit {
    let mut circuit = Circuit::new(selector);
    let p0 = circuit.select_point(&inst.points[0], 0);
    let p1 = circuit.select_point(&inst.points[1], 1);
    let p2 = circuit.select_point(&inst.points[2], 2);
    let q = (
        circuit.constant(inst.target.x, W),
        circuit.constant(inst.target.y, W),
    );
    let zero = circuit.constant(0, W);
    let neg_y = circuit.mod_sub(&zero, &p2.1, inst.curve.p);
    let neg_p2 = (p2.0.clone(), neg_y);
    let (a, b, d2, d3) = circuit.chord(&p0, &p1, inst.curve.p);
    let (c, e, f2, f3) = circuit.chord(&q, &neg_p2, inst.curve.p);
    let af2 = circuit.mod_mul(&a, &f2, inst.curve.p);
    let cd2 = circuit.mod_mul(&c, &d2, inst.curve.p);
    circuit.assert_equal(&af2, &cd2);
    let bf3 = circuit.mod_mul(&b, &f3, inst.curve.p);
    let ed3 = circuit.mod_mul(&e, &d3, inst.curve.p);
    circuit.assert_equal(&bf3, &ed3);
    circuit
}

fn write_dimacs(circuit: &Circuit, ir: &str, path: &Path) -> Result<(), String> {
    let mut out = format!(
        "c m3-functional-two-chord-cnf/v1\nc canonical_ir_sha256={}\nc all production auxiliaries are functionally defined\np cnf {} {}\n",
        sha256_hex(ir.as_bytes()),
        circuit.values.len() - 1,
        circuit.clauses.len()
    );
    for clause in &circuit.clauses {
        for lit in clause {
            write!(out, "{lit} ").map_err(|e| e.to_string())?;
        }
        out.push_str("0\n");
    }
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| e.to_string())?;
    file.write_all(out.as_bytes()).map_err(|e| e.to_string())
}

fn write_solution(circuit: &Circuit, path: &Path) -> Result<(), String> {
    let mut out = String::from("s SATISFIABLE\nv ");
    for var in 1..circuit.values.len() {
        write!(
            out,
            "{}{} ",
            if circuit.values[var] { "" } else { "-" },
            var
        )
        .map_err(|e| e.to_string())?;
    }
    out.push_str("0\n");
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| e.to_string())?;
    file.write_all(out.as_bytes()).map_err(|e| e.to_string())
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.len() != 2 && args.len() != 5 {
        panic!("usage: m3-functional-cnf INPUT.ir OUTPUT.cnf [--witness SELECTOR SOLUTION.txt]");
    }
    let ir = fs::read_to_string(&args[0]).expect("read IR");
    let inst = parse_ir(&ir).expect("valid IR");
    let selector = if args.len() == 5 {
        if args[2] != "--witness" {
            panic!("expected --witness");
        }
        args[3].parse::<u32>().expect("selector integer")
    } else {
        0
    };
    let circuit = build(&inst, selector);
    assert!(circuit.defined[20..].iter().all(|defined| *defined));
    write_dimacs(&circuit, &ir, Path::new(&args[1])).expect("exclusive CNF output");
    if args.len() == 5 {
        write_solution(&circuit, Path::new(&args[4])).expect("exclusive witness output");
    }
    println!(
        "vars={} clauses={} functional_aux={}",
        circuit.values.len() - 1,
        circuit.clauses.len(),
        circuit.values.len() - 20
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    const PLANTED: &str = include_str!("../../fixtures/s5/lead2b-s5-planted.ir");

    #[test]
    fn primitive_gates_replay_and_reject_output_mutation() {
        for inputs in 0..8u32 {
            let mut c = Circuit::new(inputs);
            let outputs = [c.and_(1, 2), c.xor(1, 2), c.mux(3, 1, 2)];
            assert!(c.all_clauses_satisfied());
            for output in outputs {
                if output.unsigned_abs() <= TRUE as u32 {
                    continue;
                }
                let index = output.unsigned_abs() as usize;
                c.values[index] = !c.values[index];
                assert!(!c.all_clauses_satisfied());
                c.values[index] = !c.values[index];
            }
        }
    }

    #[test]
    fn functional_modular_arithmetic_matches_all_f5_pairs() {
        for a in 0..5u64 {
            for b in 0..5u64 {
                for operation in 0..3 {
                    let mut c = Circuit::new(0);
                    let x = c.input_word(a);
                    let y = c.input_word(b);
                    let out = match operation {
                        0 => c.mod_add(&x, &y, 5),
                        1 => c.mod_sub(&x, &y, 5),
                        _ => c.mod_mul(&x, &y, 5),
                    };
                    let expected = match operation {
                        0 => (a + b) % 5,
                        1 => (a + 5 - b) % 5,
                        _ => (a * b) % 5,
                    };
                    assert_eq!(c.value(&out), expected, "a={a} b={b} op={operation}");
                    assert!(c.all_clauses_satisfied());
                    if let Some(lit) = out.iter().find(|lit| lit.unsigned_abs() > TRUE as u32) {
                        let index = lit.unsigned_abs() as usize;
                        c.values[index] = !c.values[index];
                        assert!(!c.all_clauses_satisfied());
                    }
                }
            }
        }
    }

    #[test]
    fn planted_full_assignment_is_functional_and_replays_every_clause() {
        let inst = parse_ir(PLANTED).expect("planted IR");
        let circuit = build(&inst, 0x2EDDF);
        assert!(circuit.defined[20..].iter().all(|defined| *defined));
        assert!(circuit.all_clauses_satisfied());
        let wrong = build(&inst, 0x2EDDE);
        assert!(!wrong.all_clauses_satisfied());
    }
}
