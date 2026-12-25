//! Hand-written SVG for the report figure. No plotting dependency: the figure
//! is generated from `results-summary.json` by this crate, so it cannot drift
//! from the rows it draws. Eight panels: for each arity `m` and each
//! presentation, the F4 solving degree `D` and the Macaulay width (largest
//! matrix columns) against `|V|`, one bar per factor-base set. With retained
//! logs (`--logs`) the width drawn is that of the FIRST Gröbner computation
//! of each cell, which is reproducible at fixed input; without logs it is the
//! receipt's maximum over all of msolve's computations.

use crate::audit::{self, Phase};
use crate::rows::{Row, SETS, SIZES};
use std::path::Path;

const COLOURS: [&str; 4] = ["#2f6f9f", "#d08420", "#3f8f55", "#a04070"];
const COLS: [(&str, &str); 4] = [
    ("dense", "degree"),
    ("qrs", "degree"),
    ("dense", "cols"),
    ("qrs", "cols"),
];

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// A bar label: thousands abbreviated to `12.9k` so that four labels fit
/// side by side over a group of four bars.
#[allow(clippy::inconsistent_digit_grouping)]
fn fmt_val(v: f64) -> String {
    if v >= 10000.0 {
        format!("{:.1}k", v / 1000.0)
    } else {
        format!("{}", v as u64)
    }
}

#[derive(Debug, Clone, Copy)]
struct Box2 {
    x0: f64,
    y0: f64,
    w: f64,
    h: f64,
}

/// The parsed rows with their audited phases and first-Gröbner-computation
/// columns.
struct Data<'a> {
    rows: &'a [Row],
    phases: &'a [Phase],
    /// Each row's first-Gröbner-computation columns when its retained log
    /// gives them; the cols metric prefers them.
    first: &'a [Option<u64>],
    /// Retained logs were supplied.
    with_logs: bool,
}

/// The value drawn for one `(m, pres, set, N)` group: the median over the
/// exact rows when there are any, else over the lower bounds. `phase` is the
/// weakest phase in the group, so a group with any unsolved row is marked.
fn pick(d: &Data, m: u64, pres: &str, set: &str, n: u64, metric: &str) -> Option<(f64, Phase)> {
    let Data { rows, phases, first, .. } = *d;
    let mut idx: Vec<usize> = (0..rows.len())
        .filter(|&i| {
            let r = &rows[i];
            r.m == Some(m)
                && r.pres.as_deref() == Some(pres)
                && r.set.as_deref() == Some(set)
                && r.n == Some(n)
                && r.target.as_deref() == Some("planted")
                && r.status != "not_constructed"
        })
        .collect();
    if idx.is_empty() {
        return None;
    }
    let val = |i: usize| {
        let r = &rows[i];
        if metric == "degree" {
            r.degree
        } else {
            first[i].or(r.cols).or(r.width)
        }
    };
    let exact: Vec<usize> = idx.iter().copied().filter(|&i| val(i).is_some()).collect();
    if exact.is_empty() {
        return None;
    }
    let exact_idx: Vec<usize> = idx.iter().copied().filter(|&i| phases[i].degree_is_exact()).collect();
    if !exact_idx.is_empty() {
        idx = exact_idx;
    }
    let vals: Vec<u64> = idx.iter().map(|&i| val(i).unwrap_or(0)).collect();
    let med = crate::rows::median(&vals)?;
    // The weakest phase present decides the marker.
    let weakest = idx
        .iter()
        .map(|&i| phases[i])
        .fold(Phase::NotCensored, |acc, p| if acc.degree_is_exact() { p } else { acc });
    Some((med as f64, weakest))
}

fn panel(d: &Data, m: u64, pres: &str, metric: &str, bx: Box2) -> String {
    let Data { with_logs, .. } = *d;
    let Box2 { x0, y0, w, h } = bx;
    let mut maxv: f64 = 1.0;
    for set in SETS {
        for n in SIZES {
            if let Some((v, _)) = pick(d, m, pres, set, n, metric) {
                maxv = maxv.max(v);
            }
        }
    }
    let maxv = maxv * 1.18;

    let mut s = String::new();
    s.push_str(&format!(
        "<rect x='{x0}' y='{y0}' width='{w}' height='{h}' fill='#ffffff' stroke='#b0b0b0'/>"
    ));
    s.push_str(&format!(
        "<text x='{}' y='{}' font-family='DejaVu Sans,sans-serif' font-size='11' font-weight='bold' fill='#202020'>m = {m}, `{}` — {}</text>",
        x0 + 6.0,
        y0 - 7.0,
        esc(pres),
        if metric == "degree" {
            "F4 solving degree D"
        } else if with_logs {
            "Macaulay width (first basis)"
        } else {
            "Macaulay width (max columns)"
        }
    ));
    for k in 0..=4 {
        let frac = k as f64 / 4.0;
        let y = y0 + h - 18.0 - frac * (h - 42.0);
        let v = frac * maxv;
        s.push_str(&format!(
            "<line x1='{}' y1='{y}' x2='{}' y2='{y}' stroke='#e4e4e4'/>",
            x0 + 44.0,
            x0 + w - 8.0
        ));
        s.push_str(&format!(
            "<text x='{}' y='{}' font-family='DejaVu Sans,sans-serif' font-size='9' fill='#666' text-anchor='end'>{v:.0}</text>",
            x0 + 40.0,
            y + 3.0
        ));
    }
    let group_w = (w - 56.0) / SIZES.len() as f64;
    let bar_w = group_w / (SETS.len() as f64 + 0.6);
    for (gi, n) in SIZES.iter().enumerate() {
        let gx = x0 + 48.0 + gi as f64 * group_w;
        s.push_str(&format!(
            "<text x='{}' y='{}' font-family='DejaVu Sans,sans-serif' font-size='10' fill='#333' text-anchor='middle'>|V| = {n}</text>",
            gx + group_w / 2.0 - bar_w * 0.3,
            y0 + h - 4.0
        ));
        for (si, set) in SETS.iter().enumerate() {
            let Some((v, phase)) = pick(d, m, pres, set, *n, metric) else {
                continue;
            };
            let bh = (v / maxv) * (h - 42.0);
            let bx = gx + si as f64 * bar_w;
            let by = y0 + h - 18.0 - bh;
            let exact = phase.degree_is_exact();
            s.push_str(&format!(
                "<rect x='{bx:.1}' y='{by:.1}' width='{:.1}' height='{bh:.1}' fill='{}' opacity='{}'/>",
                bar_w * 0.86,
                COLOURS[si],
                if exact { 0.92 } else { 0.45 }
            ));
            s.push_str(&format!(
                "<text x='{:.1}' y='{:.1}' font-family='DejaVu Sans,sans-serif' font-size='6' fill='#202020' text-anchor='middle'>{}{}</text>",
                bx + bar_w * 0.43,
                by - 3.0,
                fmt_val(v),
                phase.marker()
            ));
        }
    }
    s
}

/// Render the figure. `logs` (optional) enables the phase audit of censored rows.
pub fn render_summary(summary: &str, logs: Option<&Path>) -> String {
    let rows = Row::from_summary(summary);
    let empty = Path::new("");
    let logs = logs.unwrap_or(empty);
    let phases: Vec<Phase> = rows.iter().map(|r| audit::phase_of(r, logs)).collect();
    let with_logs = logs != Path::new("");
    let first: Vec<Option<u64>> = rows
        .iter()
        .map(|r| audit::blocks_of(r, logs).first().filter(|b| b.complete).map(|b| b.max_cols))
        .collect();
    let primes: Vec<u64> = {
        let mut v: Vec<u64> = rows.iter().filter_map(|r| r.p).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let w = 1360.0;
    let ph = 250.0;
    let top = 146.0;
    let h = top + 2.0 * (ph + 46.0) + 34.0;
    let mut s = String::new();
    s.push_str(&format!(
        "<?xml version='1.0' encoding='UTF-8'?>\n<svg xmlns='http://www.w3.org/2000/svg' width='{w}' height='{h}' viewBox='0 0 {w} {h}'>"
    ));
    s.push_str(&format!("<rect width='{w}' height='{h}' fill='#fbfbfb'/>"));
    s.push_str("<text x='24' y='30' font-family='DejaVu Sans,sans-serif' font-size='17' font-weight='bold' fill='#101010'>Matched-|V| presentation sweep of the prime-field F4 wall</text>");
    s.push_str(&format!("<text x='24' y='48' font-family='DejaVu Sans,sans-serif' font-size='11' fill='#555'>Planted targets; median over {} primes and all replicates; one bar per factor-base set. Every number is an unverified assertion [pcc:unverified].</text>", primes.len()));
    s.push_str(&format!(
        "<text x='24' y='62' font-family='DejaVu Sans,sans-serif' font-size='11' fill='#555'>Macaulay width = {}; a label 12.9k means 12,900.</text>",
        if with_logs {
            "max columns of the first Gröbner computation, reproducible at fixed input"
        } else {
            "max columns over all of msolve's Gröbner computations (receipt value)"
        }
    ));
    s.push_str("<text x='24' y='76' font-family='DejaVu Sans,sans-serif' font-size='11' fill='#555'>Pale &quot;+&quot;: killed inside the first Gröbner computation at the 300 s cap (lower bound). Solid &quot;†&quot;: first computation complete, msolve cost censored.</text>");

    for (i, set) in SETS.iter().enumerate() {
        let lx = 24.0 + i as f64 * 150.0;
        s.push_str(&format!("<rect x='{lx}' y='88' width='12' height='12' fill='{}'/>", COLOURS[i]));
        s.push_str(&format!(
            "<text x='{}' y='98' font-family='DejaVu Sans,sans-serif' font-size='11' fill='#333'>{}</text>",
            lx + 17.0,
            esc(match *set {
                "kummer" => "kummer (mu_N)",
                "flat" => "flat (interval)",
                "kernel" => "aux-curve kernel",
                _ => "random (null)",
            })
        ));
    }

    let pw = (w - 48.0 - 3.0 * 14.0) / 4.0;
    for (ri, m) in [2u64, 3].iter().enumerate() {
        for (ci, (pres, metric)) in COLS.iter().enumerate() {
            let bx = Box2 {
                x0: 24.0 + ci as f64 * (pw + 14.0),
                y0: top + ri as f64 * (ph + 46.0),
                w: pw,
                h: ph,
            };
            s.push_str(&panel(
                &Data { rows: &rows, phases: &phases, first: &first, with_logs },
                *m,
                pres,
                metric,
                bx,
            ));
        }
    }

    let censored = phases.iter().filter(|p| !p.degree_is_exact()).count();
    s.push_str(&format!(
        "<text x='24' y='{}' font-family='DejaVu Sans,sans-serif' font-size='10' fill='#666'>{} rows parsed from results-summary.json · {} rows with no exact degree · msolve 0.9.4, degrevlex, one thread, one pinned CPU · study {}</text>",
        h - 12.0,
        rows.len(),
        censored,
        crate::sweep::STUDY_ID
    ));
    s.push_str("</svg>\n");
    s
}

pub fn render_from_results(results: &str, out: &str, logs: Option<&Path>) {
    let summary = std::fs::read_to_string(results).expect("reading results-summary.json");
    let svg = render_summary(&summary, logs);
    std::fs::write(out, &svg).expect("writing the SVG");
    eprintln!("wrote {} ({} bytes)", out, svg.len());
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::json as j;

    fn fake_summary() -> String {
        let mk = |m: u64, n: u64, set: &str, pres: &str, d: u64, wd: u64, status: &str| {
            j::obj(&[
                j::s("cell", &format!("p7-m{m}-N{n}-{set}-{pres}-planted-r0")),
                j::n("m", m),
                j::n("N", n),
                j::s("set", set),
                j::s("presentation", pres),
                j::s("target_kind", "planted"),
                j::n("solving_degree", d),
                j::n("macaulay_width", wd),
                j::n("max_matrix_cols", wd),
                j::b("solving_degree_is_lower_bound", status != "ok"),
                j::s("msolve_status", status),
            ])
        };
        let rows = vec![
            mk(2, 4, "kummer", "qrs", 4, 20, "ok"),
            mk(2, 8, "kummer", "qrs", 5, 44, "ok"),
            mk(2, 16, "kummer", "qrs", 5, 90, "ok"),
            mk(2, 16, "random", "qrs", 6, 140, "timeout"),
            mk(2, 16, "random", "qrs", 6, 150, "ok"),
            mk(2, 8, "random", "dense", 10, 120, "ok"),
        ];
        j::obj(&[j::n("cells", 5u64), format!("\"rows\":{}", j::arr(&rows))])
    }

    #[test]
    fn rows_are_parsed_from_a_summary() {
        let rows = Row::from_summary(&fake_summary());
        assert_eq!(rows.len(), 6);
        let k16 = rows.iter().find(|r| r.set.as_deref() == Some("kummer") && r.n == Some(16)).expect("kummer N=16 row");
        assert_eq!((k16.degree, k16.width), (Some(5), Some(90)));
        assert!(!k16.lower_bound);
    }

    #[test]
    fn object_splitting_respects_strings() {
        let src = r#"[{"a":"x}y","b":1},{"a":"{","b":2}]"#;
        let objs = crate::rows::split_objects(src);
        assert_eq!(objs.len(), 2, "braces inside strings must not split: {objs:?}");
        assert_eq!(j::field_of(&objs[0], "b").as_deref(), Some("1"));
        assert_eq!(j::field_of(&objs[1], "b").as_deref(), Some("2"));
    }

    #[test]
    fn exact_rows_win_over_lower_bounds_in_a_group() {
        let rows = Row::from_summary(&fake_summary());
        let phases: Vec<Phase> = rows.iter().map(|r| audit::phase_of(r, Path::new("/nonexistent"))).collect();
        // Two random-qrs N=16 rows: one censored inside F4 (6), one exact (6).
        let nofirst = vec![None; rows.len()];
        let d = Data { rows: &rows, phases: &phases, first: &nofirst, with_logs: false };
        let (v, p) = pick(&d, 2, "qrs", "random", 16, "degree").expect("a group");
        assert_eq!(v, 6.0);
        assert_eq!(p, Phase::NotCensored, "the exact row decides the value and the marker");
        // Censored-only group (no phase field, no retained log): still drawn,
        // as a lower bound marked `+`.
        let one = j::obj(&[format!(
            "\"rows\":{}",
            j::arr(&[j::obj(&[
                j::s("cell", "p7-m2-N16-random-qrs-planted-r0"),
                j::n("solving_degree", 6u64),
                j::n("max_matrix_cols", 140u64),
                j::b("solving_degree_is_lower_bound", true),
                j::s("msolve_status", "timeout"),
            ])])
        )]);
        let rows2 = Row::from_summary(&one);
        let phases2: Vec<Phase> = rows2.iter().map(|r| audit::phase_of(r, Path::new("/nonexistent"))).collect();
        let d2 = Data { rows: &rows2, phases: &phases2, first: &vec![None; rows2.len()], with_logs: false };
        let (v2, p2) = pick(&d2, 2, "qrs", "random", 16, "cols").expect("a group");
        assert_eq!(v2, 140.0);
        assert_eq!(p2, Phase::F4Interrupted);
        assert_eq!(p2.marker(), "+");
    }

    #[test]
    fn svg_is_well_formed_and_mentions_every_set() {
        let svg = render_summary(&fake_summary(), None);
        assert!(svg.starts_with("<?xml"));
        assert!(svg.trim_end().ends_with("</svg>"));
        assert_eq!(svg.matches("<svg").count(), 1);
        for set in ["kummer", "flat", "kernel", "random"] {
            assert!(svg.contains(set), "legend is missing {set}");
        }
        assert!(svg.contains("[pcc:unverified]"), "the figure must carry the tag");
        assert!(svg.contains("Macaulay width"), "the cols panels are required by the brief");
        assert!(svg.contains("F4 solving degree"));
        assert_eq!(svg.matches("font-weight='bold' fill='#202020'>m = ").count(), 8, "eight panels");
        assert!(!svg.contains("<<"));
    }

    #[test]
    fn empty_summary_still_renders() {
        let svg = render_summary("{}", None);
        assert!(svg.contains("</svg>"));
        assert!(svg.contains("0 rows parsed"));
    }
}
