use prime_field_m3_cdclt::field::{is_prime_u64, sha256_hex};
use prime_field_m3_cdclt::selector::{CompactBinarySelector, Lit};
use prime_field_m3_cdclt::{sqrt_mod_canonical, CurveFp, FpOps, PointFp};
use std::collections::{HashMap, HashSet};
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::Path;

struct Instance {
    curve: CurveFp,
    target: PointFp,
    points: [Vec<PointFp>; 3],
    selector: CompactBinarySelector,
}

struct Cnf {
    variables: usize,
    clauses: Vec<Vec<Lit>>,
}

struct Receipt {
    selected: [[usize; 2]; 3],
    selector_assignment: u32,
    blocking_clause: Vec<Lit>,
    clauses_checked: usize,
    variables: usize,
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
    if number(&fields, "rung_s")? != 5 {
        return Err("only s=5 witness replay is supported".into());
    }
    if field(&fields, "selector_semantics")? != "compact-binary-radix-index-plus-rational-lift-sign"
    {
        return Err("unexpected selector semantics".into());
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
            let rhs = curve.rhs(x, &mut ops);
            let y = sqrt_mod_canonical(rhs, curve.p, &mut ops)
                .ok_or_else(|| format!("{name} contains a non-rational abscissa"))?;
            if y == 0 {
                return Err(format!("{name} contains a one-lift abscissa"));
            }
            points[w].push(curve.point_from_canonical_lift(x, y, 0));
            points[w].push(curve.point_from_canonical_lift(x, y, 1));
        }
    }
    if inst_target_x_in_window(&points[2], target) {
        return Err("target and third window must have disjoint abscissae".into());
    }
    let selector = CompactBinarySelector::new([32, 32, 32]);
    if selector.total_vars != 18 || !selector.range_clauses.is_empty() {
        return Err("unexpected compact selector layout".into());
    }
    Ok(Instance {
        curve,
        target,
        points,
        selector,
    })
}

fn inst_target_x_in_window(points: &[PointFp], target: PointFp) -> bool {
    points.iter().any(|point| point.x == target.x)
}

fn parse_cnf(text: &str, ir_sha256: &str) -> Result<Cnf, String> {
    let mut variables = None;
    let mut expected_clauses = None;
    let mut clauses = Vec::new();
    for line in text.lines() {
        if line.starts_with("c ") {
            if let Some(value) = line.strip_prefix("c canonical_ir_sha256=") {
                if value.trim() != ir_sha256 {
                    return Err("CNF canonical IR digest mismatch".into());
                }
            }
            continue;
        }
        if line.starts_with("p ") {
            let words: Vec<&str> = line.split_whitespace().collect();
            if words.len() != 4 || words[0] != "p" || words[1] != "cnf" || variables.is_some() {
                return Err("invalid or duplicate DIMACS header".into());
            }
            variables = Some(
                words[2]
                    .parse::<usize>()
                    .map_err(|_| "invalid DIMACS variables")?,
            );
            expected_clauses = Some(
                words[3]
                    .parse::<usize>()
                    .map_err(|_| "invalid DIMACS clauses")?,
            );
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        let words: Vec<&str> = line.split_whitespace().collect();
        if words.last() != Some(&"0") {
            return Err("unterminated DIMACS clause".into());
        }
        let clause = words[..words.len() - 1]
            .iter()
            .map(|word| word.parse::<Lit>().map_err(|_| "invalid DIMACS literal"))
            .collect::<Result<Vec<_>, _>>()?;
        if clause.iter().any(|lit| *lit == 0) {
            return Err("zero literal inside DIMACS clause".into());
        }
        clauses.push(clause);
    }
    let variables = variables.ok_or("missing DIMACS header")?;
    let expected_clauses = expected_clauses.ok_or("missing DIMACS clause count")?;
    if clauses.len() != expected_clauses
        || clauses
            .iter()
            .flatten()
            .any(|lit| lit.unsigned_abs() as usize > variables)
    {
        return Err("DIMACS header/literal mismatch".into());
    }
    Ok(Cnf { variables, clauses })
}

fn parse_solution(text: &str, variables: usize) -> Result<Vec<Option<bool>>, String> {
    let mut sat = false;
    let mut assignment = vec![None; variables];
    for line in text.lines() {
        if let Some(status) = line.strip_prefix("s ") {
            if status.trim() != "SATISFIABLE" {
                return Err("witness replay requires SATISFIABLE".into());
            }
            sat = true;
        } else if let Some(values) = line.strip_prefix("v ") {
            for word in values.split_whitespace() {
                let lit = word.parse::<i32>().map_err(|_| "invalid witness literal")?;
                if lit == 0 {
                    continue;
                }
                let index = lit
                    .checked_abs()
                    .and_then(|v| usize::try_from(v).ok())
                    .and_then(|v| v.checked_sub(1))
                    .ok_or("witness literal index overflow")?;
                if index >= variables || assignment[index].is_some() {
                    return Err("out-of-range or duplicate witness variable".into());
                }
                assignment[index] = Some(lit > 0);
            }
        } else if !line.trim().is_empty() && !line.starts_with("c ") {
            return Err("unknown witness line".into());
        }
    }
    if !sat || assignment.iter().any(Option::is_none) {
        return Err("incomplete SAT witness".into());
    }
    Ok(assignment)
}

fn verify(inst: &Instance, cnf: &Cnf, assignment: &[Option<bool>]) -> Result<Receipt, String> {
    for (index, clause) in cnf.clauses.iter().enumerate() {
        let satisfied = clause.iter().any(|lit| {
            let value = assignment[lit.unsigned_abs() as usize - 1]
                .expect("complete assignment checked by parser");
            if *lit > 0 {
                value
            } else {
                !value
            }
        });
        if !satisfied {
            return Err(format!("witness falsifies CNF clause {}", index + 1));
        }
    }
    let mut selected = [[0usize; 2]; 3];
    let mut points = [PointFp::identity(); 3];
    let mut selector_assignment = 0u32;
    let mut blocking_clause = Vec::with_capacity(18);
    for (var, value) in assignment.iter().enumerate().take(18) {
        let value = value.expect("complete selector assignment");
        if value {
            selector_assignment |= 1u32 << var;
        }
        blocking_clause.push(if value {
            -((var as i32) + 1)
        } else {
            (var as i32) + 1
        });
    }
    for w in 0..3 {
        let index =
            inst.selector.index_bits[w]
                .iter()
                .enumerate()
                .fold(0usize, |value, (bit, &var)| {
                    value | (usize::from(assignment[var].expect("selector bit")) << bit)
                });
        let sign = usize::from(assignment[inst.selector.sign_vars[w]].expect("selector sign"));
        selected[w] = [index, sign];
        points[w] = inst.points[w][2 * index + sign];
    }
    let mut ops = FpOps::default();
    let sum = inst.curve.add(
        inst.curve.add(points[0], points[1], &mut ops),
        points[2],
        &mut ops,
    );
    if sum != inst.target {
        return Err("selected signed points do not replay to the IR target".into());
    }
    Ok(Receipt {
        selected,
        selector_assignment,
        blocking_clause,
        clauses_checked: cnf.clauses.len(),
        variables: cnf.variables,
    })
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.len() != 4 {
        panic!("usage: m3-cnf-replay INPUT.ir INPUT.cnf SOLUTION.txt NEW_RECEIPT.json");
    }
    let ir = fs::read_to_string(&args[0]).expect("read IR");
    let cnf_text = fs::read_to_string(&args[1]).expect("read CNF");
    let solution = fs::read_to_string(&args[2]).expect("read solution");
    let ir_sha256 = sha256_hex(ir.as_bytes());
    let inst = parse_ir(&ir).expect("valid IR");
    let cnf = parse_cnf(&cnf_text, &ir_sha256).expect("valid CNF");
    let assignment = parse_solution(&solution, cnf.variables).expect("complete SAT witness");
    let receipt = verify(&inst, &cnf, &assignment).expect("independent witness replay");
    let mut out = String::new();
    writeln!(out, "{{").unwrap();
    writeln!(out, "  \"schema\": \"prime-m3-cnf-witness-replay/v1\",").unwrap();
    writeln!(out, "  \"ir_sha256\": \"{}\",", sha256_hex(ir.as_bytes())).unwrap();
    writeln!(
        out,
        "  \"cnf_sha256\": \"{}\",",
        sha256_hex(cnf_text.as_bytes())
    )
    .unwrap();
    writeln!(
        out,
        "  \"solution_sha256\": \"{}\",",
        sha256_hex(solution.as_bytes())
    )
    .unwrap();
    writeln!(out, "  \"variables\": {},", receipt.variables).unwrap();
    writeln!(out, "  \"clauses_checked\": {},", receipt.clauses_checked).unwrap();
    writeln!(
        out,
        "  \"selector_assignment\": {},",
        receipt.selector_assignment
    )
    .unwrap();
    writeln!(
        out,
        "  \"selector_assignment_hex\": \"{:05x}\",",
        receipt.selector_assignment
    )
    .unwrap();
    writeln!(
        out,
        "  \"selected\": [{}, {}, {}],",
        receipt.selected[0][0], receipt.selected[1][0], receipt.selected[2][0]
    )
    .unwrap();
    writeln!(
        out,
        "  \"signs\": [{}, {}, {}],",
        receipt.selected[0][1], receipt.selected[1][1], receipt.selected[2][1]
    )
    .unwrap();
    out.push_str("  \"blocking_clause\": [");
    for (index, lit) in receipt.blocking_clause.iter().enumerate() {
        if index != 0 {
            out.push_str(", ");
        }
        write!(out, "{lit}").unwrap();
    }
    out.push_str("],\n");
    writeln!(out, "  \"group_replay\": true").unwrap();
    writeln!(out, "}}").unwrap();
    let path = Path::new(&args[3]);
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .expect("exclusive replay receipt creation");
    file.write_all(out.as_bytes())
        .expect("write replay receipt");
    println!(
        "CNF and signed group replay passed: selector 0x{:05x}",
        receipt.selector_assignment
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    const PLANTED: &str = include_str!("../../fixtures/s5/lead2b-s5-planted.ir");

    fn assignment(words: usize, selector: u32) -> Vec<Option<bool>> {
        (0..words)
            .map(|bit| {
                Some(if bit < 18 {
                    (selector >> bit) & 1 != 0
                } else {
                    false
                })
            })
            .collect()
    }

    #[test]
    fn planted_selector_replays_and_mutations_fail() {
        let inst = parse_ir(PLANTED).expect("planted IR");
        let cnf = Cnf {
            variables: 18,
            clauses: vec![vec![1]],
        };
        let receipt = verify(&inst, &cnf, &assignment(18, 0x2EDDF)).expect("planted replay");
        assert_eq!(receipt.selector_assignment, 0x2EDDF);
        assert_eq!(receipt.selected, [[31, 1], [14, 0], [27, 1]]);
        assert!(verify(&inst, &cnf, &assignment(18, 0x2EDDE)).is_err());
        let wrong_clause = Cnf {
            variables: 18,
            clauses: vec![],
        };
        assert!(verify(&inst, &wrong_clause, &assignment(18, 0x2EDDE)).is_err());
    }

    #[test]
    fn strict_dimacs_and_witness_parsing_reject_corruption() {
        let digest = sha256_hex(PLANTED.as_bytes());
        assert!(parse_cnf("p cnf 18 1\n1 0\n", &digest).is_ok());
        assert!(parse_cnf("p cnf 18 2\n1 0\n", &digest).is_err());
        assert!(parse_cnf("p cnf 18 1\n19 0\n", &digest).is_err());
        assert!(parse_cnf("p cnf 18 1\n1\n", &digest).is_err());
        let solution = "s SATISFIABLE\nv 1 -2 3 0\n";
        assert!(parse_solution(solution, 3).is_ok());
        assert!(parse_solution(solution, 2).is_err());
        assert!(parse_solution("s SATISFIABLE\nv 1 -2 3 0\nv 2 0\n", 3).is_err());
        assert!(parse_solution("s SATISFIABLE\nv 1 -2 0\n", 3).is_err());
    }
}
