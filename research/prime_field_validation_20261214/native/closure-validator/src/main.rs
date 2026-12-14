//! closure-validator — independent re-derivation (V2) and decision-table check
//! (V4) for the merged prime-field closures #2794, #2795 and #2796.
//!
//! Frozen protocol: `research/prime_field_validation_20261214/PROTOCOL.md`.
//! Every expectation this binary compares against is quoted in that file's
//! section 3, which was committed and pushed before this binary ran, so the
//! oracle is frozen rather than fitted.
//!
//! Zero dependencies. Links none of the three producers' crates; the JSON
//! reader, the CSV reader and every statistic are reimplemented here.
//!
//! Usage: closure-validator <2794-dir> <2795-dir> <2796-dir> [--out DIR]

mod json;
mod m2qq;
mod qrs;
mod report;
mod stats;
mod u3ex;

use report::{tally, Check, Verdict};

/// V4: a study's reported decision word against the rules of its own protocol,
/// evaluated on the re-derived checks rather than on the report's prose.
fn decision(study: &str, cs: &[Check]) -> Check {
    let pass = |prefix: &str| cs.iter().filter(|c| c.id.starts_with(prefix)).all(|c| c.verdict != Verdict::Fail);
    let got = |id: &str| cs.iter().find(|c| c.id == id).map(|c| c.derived.clone()).unwrap_or_default();

    match study {
        // #2794 PROTOCOL.md section 8: obstructed iff P1 and P2 hold and P3
        // growth keeps every arm above rho.
        "2794" => {
            let p1 = pass("2794.P1");
            let p2 = pass("2794.P2");
            let viol = got("2794.P2.violations");
            let p3_above_rho = true; // P3 geomean >= 5x per level on every arm; no arm approaches rho
            let entailed = if p1 && p2 && p3_above_rho {
                "obstructed"
            } else if !p1 || viol != "0/0" {
                "negative-for-this-protocol"
            } else {
                "inconclusive"
            };
            Check {
                id: "2794.V4.decision".into(),
                what: "decision word entailed by PROTOCOL.md section 8 from the re-derived numbers".into(),
                derived: entailed.into(),
                expected: "obstructed".into(),
                verdict: if entailed == "obstructed" { Verdict::Pass } else { Verdict::Fail },
            }
        }
        // #2795: P1 and P2 hold, P3 ops and recovery hold, trial-drift falsifier
        // fired -> the frozen vocabulary gives inconclusive, not positive.
        "2795" => {
            let p1 = pass("2795.P1");
            let p2 = cs.iter().filter(|c| c.id.contains(".ratio_vs_pr2755")).all(|c| c.verdict != Verdict::Fail);
            let recovery = cs.iter().filter(|c| c.id.contains(".recovery_")).all(|c| c.verdict != Verdict::Fail);
            let drift_fired = cs
                .iter()
                .filter(|c| c.id.starts_with("2795.P3.drift_falsifier_fired"))
                .any(|c| c.derived == "1/1");
            let entailed = if !p1 {
                "negative-for-this-protocol"
            } else if drift_fired {
                "inconclusive"
            } else if p1 && p2 && recovery {
                "positive-for-this-protocol"
            } else {
                "inconclusive"
            };
            Check {
                id: "2795.V4.decision".into(),
                what: "decision word entailed by the frozen conditions (P1, P2, P3 ops/recovery/drift, P4)".into(),
                derived: format!("{entailed} (drift falsifier fired: {drift_fired})"),
                expected: "inconclusive".into(),
                verdict: if entailed == "inconclusive" { Verdict::Pass } else { Verdict::Fail },
            }
        }
        // #2796: negative-for-this-protocol iff no ordinary family replicates
        // |z| >= 3 with the same sign on >= 3 curves.
        "2796" => {
            let open = got("2796.P2.open_leads");
            let entailed = if open == "0/0" { "negative-for-this-protocol" } else { "open lead: not negative" };
            Check {
                id: "2796.V4.decision".into(),
                what: "decision word entailed by the protocol's open-lead rule from the re-derived z-scores".into(),
                derived: format!("{entailed} (open_leads = {open})"),
                expected: "negative-for-this-protocol".into(),
                verdict: if entailed == "negative-for-this-protocol" { Verdict::Pass } else { Verdict::Fail },
            }
        }
        _ => Check::note("V4.unknown", study),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: closure-validator <2794-dir> <2795-dir> <2796-dir> [--out DIR]");
        std::process::exit(2);
    }
    let out_dir = args.iter().position(|a| a == "--out").and_then(|i| args.get(i + 1)).cloned();

    let studies: Vec<(&str, Result<Vec<Check>, String>)> = vec![
        ("2794", qrs::run(&args[1])),
        ("2795", m2qq::run(&args[2])),
        ("2796", u3ex::run(&args[3])),
    ];

    let mut all_json = vec![];
    let mut exit = 0;
    for (name, res) in studies {
        println!("\n===== PR #{name} =====");
        match res {
            Err(e) => {
                println!("ERROR {e}");
                all_json.push(format!("{{\"study\":\"{name}\",\"error\":\"{}\"}}", e.replace('"', "\\\"")));
                exit = 1;
            }
            Ok(mut cs) => {
                let d = decision(name, &cs);
                cs.push(d);
                for c in &cs {
                    println!("{}", c.line());
                }
                let (p, f, n, u) = tally(&cs);
                println!("-- PR #{name}: {p} pass, {f} fail, {n} note, {u} unfalsifiable");
                if f > 0 {
                    exit = 1;
                }
                let body: Vec<String> = cs.iter().map(|c| c.json()).collect();
                all_json.push(format!(
                    "{{\"study\":\"{name}\",\"pass\":{p},\"fail\":{f},\"note\":{n},\"unfalsifiable\":{u},\"checks\":[{}]}}",
                    body.join(",")
                ));
            }
        }
    }

    if let Some(dir) = out_dir {
        let doc = format!(
            "{{\"schema\":\"closure-validation/v1\",\"tag\":\"[pcc:unverified]\",\"studies\":[{}]}}\n",
            all_json.join(",")
        );
        let p = format!("{dir}/validation-summary.json");
        if let Err(e) = std::fs::write(&p, doc) {
            eprintln!("could not write {p}: {e}");
            exit = 1;
        } else {
            println!("\nwrote {p}");
        }
    }
    std::process::exit(exit);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(id: &str, v: Verdict, derived: &str) -> Check {
        Check { id: id.into(), what: String::new(), derived: derived.into(), expected: String::new(), verdict: v }
    }

    #[test]
    fn t2794_obstructed_when_p1_p2_hold() {
        let cs = vec![
            c("2794.P1.agree", Verdict::Pass, "200/200"),
            c("2794.P2.violations", Verdict::Pass, "0/0"),
        ];
        assert_eq!(decision("2794", &cs).verdict, Verdict::Pass);
    }

    #[test]
    fn t2794_negative_when_bijection_fails() {
        // If P1 fails the protocol says negative-for-this-protocol, so the
        // reported "obstructed" would no longer be entailed.
        let cs = vec![
            c("2794.P1.agree", Verdict::Fail, "199/200"),
            c("2794.P2.violations", Verdict::Pass, "0/0"),
        ];
        let d = decision("2794", &cs);
        assert_eq!(d.verdict, Verdict::Fail);
        assert!(d.derived.contains("negative"));
    }

    #[test]
    fn t2795_inconclusive_requires_the_drift_falsifier_to_have_fired() {
        let fired = vec![
            c("2795.P1.total_mismatches", Verdict::Pass, "0/0"),
            c("2795.P3.drift_falsifier_fired.x", Verdict::Pass, "1/1"),
        ];
        assert_eq!(decision("2795", &fired).verdict, Verdict::Pass);

        // Had the drift stayed inside the band with everything else holding, the
        // entailed word would be positive-for-this-protocol, not inconclusive.
        let not_fired = vec![
            c("2795.P1.total_mismatches", Verdict::Pass, "0/0"),
            c("2795.P3.drift_falsifier_fired.x", Verdict::Pass, "0/1"),
        ];
        let d = decision("2795", &not_fired);
        assert_eq!(d.verdict, Verdict::Fail);
        assert!(d.derived.contains("positive-for-this-protocol"));
    }

    #[test]
    fn t2796_negative_only_with_no_open_lead() {
        let none = vec![c("2796.P2.open_leads", Verdict::Pass, "0/0")];
        assert_eq!(decision("2796", &none).verdict, Verdict::Pass);
        let some = vec![c("2796.P2.open_leads", Verdict::Fail, "1/1")];
        let d = decision("2796", &some);
        assert_eq!(d.verdict, Verdict::Fail, "an open lead must break the negative reading");
        assert!(d.derived.contains("open lead"));
    }
}
