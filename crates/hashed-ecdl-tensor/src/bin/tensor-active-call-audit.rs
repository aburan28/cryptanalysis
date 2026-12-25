//! `tensor-active-call-audit`: exact port of the `Setup::new` / `parameters()`
//! root-schedule gate in
//! `crates/hashed-ecdl-tensor/src/contraction/recursive.rs`.
//!
//! HONESTY / SCOPE. This is a GATE / DIAGNOSTIC binary, not an attack. It audits
//! the strict-induction ("active" recursion) entry condition and reports a
//! structural finding, reproduced from committed code:
//!
//!   lambda  = bitlen(size - 1)                      (recursive.rs:40)
//!   root_u  = lambda / (128 * 1024)                 (recursive.rs:64, eps = 2^-17)
//!
//! For ANY Rust graph, `size: usize`, so `lambda <= usize::BITS = 64 < 131072`.
//! Hence `root_u = 0` at every allocatable size, so `parameters()` returns None
//! (recursive.rs:66-68), so `contract()` takes the finite-size `brute_tensor`
//! fallback (recursive.rs:478-480) and `active()` is never entered. The strict
//! edge/degree shrink guard inside `active()`/`evaluate_at`
//! (recursive.rs:367-377, `8 * child.edges > parent.edges`) and the `u == 0`
//! error (recursive.rs:412) are therefore DEAD CODE on every allocatable input:
//! no production call path reaches `strict = true` with recursive parameters.
//!
//! A strict root (u >= 1) needs `lambda >= 128*1024 = 131072 = 2^17`, i.e.
//! `size - 1` of bit length at least 2^17, i.e. `s >= ~2^131071` edges, far
//! outside any representable `usize`. This is a structural gap in the recursion
//! as implemented, not an ECDLP result; the subexponential route stays
//! conditional on the UNVERIFIED external tensor-contraction theorem (D.1).
//!
//! The `root_u` formula is replicated here (not called) because `Setup` and
//! `Setup::parameters` are `pub(super)` in `contraction::recursive`
//! (recursive.rs:30, :59); reaching them from a separate bin crate would require
//! making the struct, its fields and the method fully `pub`, i.e. widening
//! visibility broadly. The two load-bearing lines are copied verbatim below with
//! citations, and cross-checked against the exact-integer Python port in
//! `docs/notes/parallel-lead-chase-20261204/evidence/`
//! `G-curve25519-tensor-contraction/gate_check.py`.

/// `lambda = usize::BITS - (size - 1).leading_zeros()` — recursive.rs:40.
/// This is the bit length of `size - 1`. Requires `size >= 2`.
fn lambda_of(size: usize) -> usize {
    assert!(size >= 2, "contraction size parameter");
    (usize::BITS - (size - 1).leading_zeros()) as usize
}

/// `root_u = lambda / (128 * 1024)` — recursive.rs:64 (epsilon = 1/(128*1024)).
fn root_u_of(lambda: usize) -> usize {
    lambda / (128 * 1024)
}

/// First-level retained scale `u = root_u >> depth` — recursive.rs:65.
fn u_at_depth(root_u: usize, depth: u32) -> usize {
    root_u.checked_shr(depth).unwrap_or(0)
}

/// epsilon denominator: `128 * 1024 = 131072 = 2^17` — the strict-root threshold.
const EPS_DEN: usize = 128 * 1024;

/// One scanned size and its schedule.
struct Row {
    label: String,
    lambda: usize,
    root_u: usize,
    u0: usize,
    active: bool,
}

fn scan_row(label: String, size: usize) -> Row {
    let lambda = lambda_of(size);
    let root_u = root_u_of(lambda);
    Row {
        label,
        lambda,
        root_u,
        u0: u_at_depth(root_u, 0),
        active: root_u >= 1,
    }
}

/// Representative allocatable sizes from `s = 2^10` up to `usize::MAX`.
/// (`2^64` is deliberately absent: it is not representable as a `usize`; the
/// largest allocatable graph is `usize::MAX = 2^64 - 1`, giving lambda = 64.)
fn scan() -> Vec<Row> {
    let mut rows = Vec::new();
    for exp in [10u32, 20, 40, 60, 63] {
        rows.push(scan_row(format!("s = 2^{exp}"), 1usize << exp));
    }
    rows.push(scan_row("s = usize::MAX = 2^64 - 1".into(), usize::MAX));
    rows
}

fn report() {
    println!("tensor-active-call-audit: strict-induction (root_u) entry gate");
    println!("source: crates/hashed-ecdl-tensor/src/contraction/recursive.rs");
    println!("  lambda = bitlen(size-1)          (recursive.rs:40)");
    println!("  root_u = lambda / (128*1024)     (recursive.rs:64, 128*1024 = {EPS_DEN} = 2^17)");
    println!("  u      = root_u >> depth         (recursive.rs:65)\n");
    println!(
        "{:<28} {:>8} {:>10} {:>12} {:>9}",
        "size (edge count)", "lambda", "root_u", "u (depth 0)", "active?"
    );
    for r in scan() {
        println!(
            "{:<28} {:>8} {:>10} {:>12} {:>9}",
            r.label,
            r.lambda,
            r.root_u,
            r.u0,
            if r.active { "YES" } else { "NO" }
        );
    }
    println!();
    println!("finding: root_u = 0 at every allocatable size (lambda <= usize::BITS = 64).");
    println!("  => parameters() returns None (recursive.rs:66-68) for every usize graph,");
    println!("  => contract() takes the brute_tensor finite-size fallback (recursive.rs:478),");
    println!("  => active() and its strict shrink guard 8*child.edges>parent.edges");
    println!("     (recursive.rs:367-377) and the u==0 error (recursive.rs:412) are DEAD CODE.");
    println!();
    println!("threshold: a strict root (u >= 1) requires lambda >= {EPS_DEN} = 2^17,");
    println!("  i.e. bitlen(size-1) >= 2^17, i.e. s >= ~2^131071 edges (2^(2^17-1) + 1),");
    println!("  unreachable by any representable usize graph. Structural gap, not a break.");
}

/// Check item.
struct Check {
    label: &'static str,
    pass: bool,
    detail: String,
}

fn checks() -> Vec<Check> {
    let mut out = Vec::new();
    let rows = scan();

    // root_u = 0 stall across every scanned allocatable size.
    let all_stalled = rows.iter().all(|r| r.root_u == 0 && r.u0 == 0 && !r.active);
    out.push(Check {
        label: "root_u == 0 (and u == 0, inactive) for all s in 2^10..=usize::MAX",
        pass: all_stalled,
        detail: format!(
            "root_u values = {:?}",
            rows.iter().map(|r| r.root_u).collect::<Vec<_>>()
        ),
    });

    // lambda <= 64 for every usize, and exactly 64 at usize::MAX.
    let lambda_max = lambda_of(usize::MAX);
    out.push(Check {
        label: "lambda(usize::MAX) == 64",
        pass: lambda_max == 64,
        detail: format!("lambda = {lambda_max}"),
    });
    out.push(Check {
        label: "lambda <= 64 for every scanned size",
        pass: rows.iter().all(|r| r.lambda <= 64),
        detail: format!(
            "lambda values = {:?}",
            rows.iter().map(|r| r.lambda).collect::<Vec<_>>()
        ),
    });

    // epsilon denominator / strict-root threshold is exactly 2^17 = 131072.
    out.push(Check {
        label: "epsilon denominator 128*1024 == 131072 == 2^17",
        pass: EPS_DEN == (1usize << 17),
        detail: format!("128*1024 = {EPS_DEN} = 2^{}", EPS_DEN.trailing_zeros()),
    });

    // The threshold is tight: lambda = 2^17 - 1 stalls, lambda = 2^17 activates.
    out.push(Check {
        label: "root_u(2^17 - 1) == 0 and root_u(2^17) == 1 (tight threshold)",
        pass: root_u_of(EPS_DEN - 1) == 0 && root_u_of(EPS_DEN) == 1,
        detail: format!(
            "root_u(131071) = {}, root_u(131072) = {}",
            root_u_of(EPS_DEN - 1),
            root_u_of(EPS_DEN)
        ),
    });

    out
}

fn self_check() -> Result<(), String> {
    let results = checks();
    let mut failures = Vec::new();
    println!("tensor-active-call-audit --test");
    for c in &results {
        println!(
            "  [{}] {:<58} {}",
            if c.pass { "PASS" } else { "FAIL" },
            c.label,
            c.detail
        );
        if !c.pass {
            failures.push(c.label);
        }
    }
    if failures.is_empty() {
        println!("all {} active-call audit checks passed", results.len());
        Ok(())
    } else {
        Err(format!(
            "{} failed check(s): {:?}",
            failures.len(),
            failures
        ))
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("--test") | Some("--self-check") => {
            if let Err(e) = self_check() {
                eprintln!("tensor-active-call-audit: {e}");
                std::process::exit(1);
            }
        }
        Some("--help") => {
            println!("usage: tensor-active-call-audit [--test]");
            println!("  (no args)  print the root_u schedule scan and strict-call threshold");
            println!(
                "  --test     assert the root_u=0 stall and 2^17 threshold, exit nonzero on fail"
            );
        }
        None => report(),
        Some(other) => {
            eprintln!("tensor-active-call-audit: unknown argument {other:?}; try --help");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn root_u_stalls_at_zero_for_every_allocatable_size() {
        for r in scan() {
            assert_eq!(r.root_u, 0, "{}: root_u", r.label);
            assert_eq!(r.u0, 0, "{}: u at depth 0", r.label);
            assert!(!r.active, "{}: must be inactive", r.label);
        }
    }

    #[test]
    fn lambda_bounded_by_usize_bits() {
        assert_eq!(lambda_of(usize::MAX), 64);
        assert_eq!(lambda_of(1usize << 10), 10);
        assert_eq!(lambda_of(1usize << 63), 63);
    }

    #[test]
    fn strict_root_threshold_is_two_to_the_seventeen() {
        assert_eq!(EPS_DEN, 1usize << 17);
        assert_eq!(root_u_of(EPS_DEN - 1), 0);
        assert_eq!(root_u_of(EPS_DEN), 1);
    }

    #[test]
    fn all_documented_audit_checks_pass() {
        for c in checks() {
            assert!(c.pass, "{}: {}", c.label, c.detail);
        }
    }
}
