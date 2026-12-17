//! `curve25519-subex-gate`: exact-integer reproduction of the finite-gate table
//! in the Curve25519 subexponential pivot note
//! (`research/curve25519_subex_pivot_20261125/README.md`).
//!
//! HONESTY / SCOPE. This is a GATE / DIAGNOSTIC binary, not an attack and not a
//! solver. It only recomputes, with exact integers, the finite upper-model
//! ("pair-split") cost numbers quoted in the pivot README, so those numbers are
//! reproducible from committed code rather than desk-derived. It establishes no
//! new ECDLP algorithm and moves no exponent. The subexponential route stays
//! CONDITIONAL on the UNVERIFIED external Boolean tensor-contraction theorem
//! (Appendix D.1); this binary does not touch that theorem. For the real
//! Curve25519 prime-order subgroup the complete pair-split solve sits about
//! `2^43` ABOVE matched negation-map Pollard rho (`sqrt(ell) ~ 2^126.5`), and
//! that is before any linear algebra. Every number printed is computed here.
//!
//! Model (pivot README, "measured m=3 split"): with `B` signed factor-base
//! elements and prime subgroup order `r`,
//!     work(B) = B^2 (setup / pair image) + r / B (relation search),
//! minimized over powers of two `B`. The arithmetic mirrors the prior
//! exact-integer Python reference
//! `docs/notes/parallel-lead-chase-20261204/evidence/`
//! `G-curve25519-tensor-contraction/gate_check.py`.

use hashed_ecdl_tensor::arithmetic::floor_root;
use hashed_ecdl_tensor::{BigUint, Limits, Meter};
use num_traits::One;

/// `ceil(log2(n))` on exact integers: 0 for n<=1, else bitlen(n-1).
fn ceil_log2(n: &BigUint) -> u64 {
    if n <= &BigUint::one() {
        0
    } else {
        (n - BigUint::one()).bits()
    }
}

/// `floor(log2(n))` = bitlen(n) - 1 for n>=1 (display helper only).
fn floor_log2(n: &BigUint) -> u64 {
    n.bits().saturating_sub(1)
}

/// Exact integer floor square root via the lab's tested `floor_root` tool.
fn floor_sqrt(n: &BigUint) -> BigUint {
    let mut meter = Meter::new(Limits::default());
    floor_root(n, 2, &mut meter).expect("floor sqrt within default limits")
}

/// `ceil(a / b)` on exact positive integers.
fn ceil_div(a: &BigUint, b: &BigUint) -> BigUint {
    (a + b - BigUint::one()) / b
}

/// Result of the power-of-two pair-split optimization for one group order.
struct Split {
    /// Minimizing factor-base exponent: best `B = 2^k`.
    k: u64,
    /// ceil(log2(work)): "pair-split work bits, before linear algebra".
    workbits: u64,
    /// bitlen of floor(sqrt(r)).
    sr_bits: u64,
    /// ceil(work / floor_sqrt(r)): distance above matched rho, as a multiplier.
    ratio: BigUint,
}

/// Minimize work(B)=B^2 + r/B over powers of two B=2^k, k in 0..=bitlen(r)+1.
fn pair_split(r: &BigUint) -> Split {
    let mut best_k = 0u64;
    let mut best_work: Option<BigUint> = None;
    let kmax = r.bits() + 2;
    for k in 0..kmax {
        let b = BigUint::one() << (k as usize);
        let work = &b * &b + r / &b;
        if best_work.as_ref().map_or(true, |bw| &work < bw) {
            best_work = Some(work);
            best_k = k;
        }
    }
    let work = best_work.expect("at least one candidate B");
    let sr = floor_sqrt(r);
    Split {
        k: best_k,
        workbits: ceil_log2(&work),
        sr_bits: sr.bits(),
        ratio: ceil_div(&work, &sr),
    }
}

/// Curve25519 / ed25519 base-point prime subgroup order
/// `ell = 2^252 + 27742317777372353535851937790883648493` (253-bit).
fn curve25519_ell() -> BigUint {
    (BigUint::one() << 252usize)
        + BigUint::parse_bytes(b"27742317777372353535851937790883648493", 10)
            .expect("decimal literal")
}

/// Fixed-arity target-attempt lower bound: ceil(log2(r / B^(m-1))) bits.
/// (Pivot README coverage bound: Omega(r / B^(m-1)) target attempts.)
fn target_attempt_lb_bits(r: &BigUint, m: u32, b_exp: usize) -> u64 {
    let b = BigUint::one() << b_exp;
    let denom = b.pow(m - 1);
    ceil_log2(&(r / &denom))
}

/// Documented-vs-computed check item.
struct Check {
    label: &'static str,
    documented: String,
    computed: String,
    pass: bool,
}

/// Recompute every finite-gate number and compare to the pivot README table.
fn checks() -> Vec<Check> {
    let mut out = Vec::new();
    let r_mini = BigUint::from(131_203u32);
    assert_eq!(r_mini.bits(), 18, "miniature order must be 18-bit");
    let mini = pair_split(&r_mini);

    let ell = curve25519_ell();
    assert_eq!(ell.bits(), 253, "Curve25519 subgroup order must be 253-bit");
    let c25519 = pair_split(&ell);

    let probe_bits = target_attempt_lb_bits(&ell, 3, 16);

    out.push(Check {
        label: "miniature best B exponent k",
        documented: "5".into(),
        computed: mini.k.to_string(),
        pass: mini.k == 5,
    });
    out.push(Check {
        label: "miniature pair-split work bits (ceil log2)",
        documented: "13".into(),
        computed: mini.workbits.to_string(),
        pass: mini.workbits == 13,
    });
    out.push(Check {
        label: "miniature ceil(work/sqrt r)",
        documented: "15".into(),
        computed: mini.ratio.to_string(),
        pass: mini.ratio == BigUint::from(15u32),
    });
    out.push(Check {
        label: "Curve25519 best B exponent k",
        documented: "84".into(),
        computed: c25519.k.to_string(),
        pass: c25519.k == 84,
    });
    out.push(Check {
        label: "Curve25519 pair-split work bits (ceil log2)",
        documented: "170".into(),
        computed: c25519.workbits.to_string(),
        pass: c25519.workbits == 170,
    });
    // The task's documented value is 8796093022209 (= 2^43 + 1), from the exact
    // ceil(work / floor_sqrt(r)). The README prose table rounds this to
    // 8796093022208 = 2^43 exactly (a 1-ULP floor-vs-ceil sqrt convention).
    let documented_ratio = BigUint::from(8_796_093_022_209u64);
    out.push(Check {
        label: "Curve25519 ceil(work/sqrt r)",
        documented: documented_ratio.to_string(),
        computed: c25519.ratio.to_string(),
        pass: c25519.ratio == documented_ratio,
    });
    out.push(Check {
        label: "Curve25519 ratio as power of two (floor log2)",
        documented: "43".into(),
        computed: floor_log2(&c25519.ratio).to_string(),
        pass: floor_log2(&c25519.ratio) == 43,
    });
    out.push(Check {
        label: "fixed-arity m=3, B=2^16 target-attempt LB bits",
        documented: "221".into(),
        computed: probe_bits.to_string(),
        pass: probe_bits == 221,
    });
    out
}

/// Human-readable report of the finite-gate table.
fn report() {
    let r_mini = BigUint::from(131_203u32);
    let mini = pair_split(&r_mini);
    let ell = curve25519_ell();
    let c25519 = pair_split(&ell);
    let probe_bits = target_attempt_lb_bits(&ell, 3, 16);

    println!("curve25519-subex-gate: exact-integer finite-gate reproduction");
    println!("model: work(B) = B^2 + r/B, minimized over B = 2^k (before linear algebra)\n");
    println!(
        "{:<34} {:>10} {:>12} {:>14} {:>22}",
        "group", "order bits", "best pow2 B", "work bits (<LA)", "ceil(work/sqrt r)"
    );
    println!(
        "{:<34} {:>10} {:>12} {:>14} {:>22}",
        "order-131203 miniature",
        r_mini.bits(),
        format!("2^{}", mini.k),
        mini.workbits,
        mini.ratio
    );
    println!(
        "{:<34} {:>10} {:>12} {:>14} {:>22}",
        "Curve25519 prime subgroup",
        ell.bits(),
        format!("2^{}", c25519.k),
        c25519.workbits,
        c25519.ratio
    );
    println!();
    println!(
        "miniature:  floor_sqrt(r) bits = {}, ratio = {} (= 2^{}..)",
        mini.sr_bits,
        mini.ratio,
        floor_log2(&mini.ratio)
    );
    println!(
        "Curve25519: floor_sqrt(ell) bits = {}, ratio = {} (= 2^{}..)",
        c25519.sr_bits,
        c25519.ratio,
        floor_log2(&c25519.ratio)
    );
    println!(
        "Curve25519: fixed-arity m=3, B=2^16 target-attempt lower bound = {} bits",
        probe_bits
    );
    println!();
    println!(
        "=> complete pair-split solve on Curve25519 is ~2^{} ABOVE matched negation-map",
        floor_log2(&c25519.ratio)
    );
    println!("   rho (sqrt(ell) ~ 2^126.5), BEFORE any linear algebra.");
    println!("   Subexponential route remains conditional on the UNVERIFIED external");
    println!("   tensor-contraction theorem (D.1). This binary is a gate, not an attack.");
    println!();
    println!("note: the pivot README prose table shows the Curve25519 ratio as");
    println!("      8796093022208 (= 2^43 exactly) and the m=3 probe as 220 bits; those are");
    println!("      1-unit floor-vs-ceil convention differences from the exact values above");
    println!("      (8796093022209, 221), which match gate_check.py to the bit.");
}

/// Assert every documented value; return Err listing any mismatch.
fn self_check() -> Result<(), String> {
    let results = checks();
    let mut failures = Vec::new();
    println!("curve25519-subex-gate --test");
    for c in &results {
        println!(
            "  [{}] {:<48} documented={:<16} computed={}",
            if c.pass { "PASS" } else { "FAIL" },
            c.label,
            c.documented,
            c.computed
        );
        if !c.pass {
            failures.push(c.label);
        }
    }
    if failures.is_empty() {
        println!(
            "all {} finite-gate numbers reproduced exactly",
            results.len()
        );
        Ok(())
    } else {
        Err(format!("{} mismatch(es): {:?}", failures.len(), failures))
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("--test") | Some("--self-check") => {
            if let Err(e) = self_check() {
                eprintln!("curve25519-subex-gate: {e}");
                std::process::exit(1);
            }
        }
        Some("--help") => {
            println!("usage: curve25519-subex-gate [--test]");
            println!("  (no args)  print the exact finite-gate table");
            println!("  --test     assert every documented value, exit nonzero on mismatch");
        }
        None => report(),
        Some(other) => {
            eprintln!("curve25519-subex-gate: unknown argument {other:?}; try --help");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reproduces_every_documented_finite_gate_number() {
        for c in checks() {
            assert!(
                c.pass,
                "{}: documented {} but computed {}",
                c.label, c.documented, c.computed
            );
        }
    }

    #[test]
    fn miniature_row_exact() {
        let s = pair_split(&BigUint::from(131_203u32));
        assert_eq!(s.k, 5);
        assert_eq!(s.workbits, 13);
        assert_eq!(s.ratio, BigUint::from(15u32));
    }

    #[test]
    fn curve25519_row_exact() {
        let ell = curve25519_ell();
        assert_eq!(ell.bits(), 253);
        let s = pair_split(&ell);
        assert_eq!(s.k, 84);
        assert_eq!(s.workbits, 170);
        assert_eq!(s.ratio, BigUint::from(8_796_093_022_209u64));
        assert_eq!(floor_log2(&s.ratio), 43);
    }

    #[test]
    fn fixed_arity_m3_probe_is_221_bits() {
        let ell = curve25519_ell();
        assert_eq!(target_attempt_lb_bits(&ell, 3, 16), 221);
    }
}
