//! Hand-written SVG for the report figure. No plotting dependency: the figure
//! is generated from `results-summary.json` by this crate, so it cannot drift
//! from the rows it draws.

use crate::json as j;

#[derive(Debug, Clone)]
struct Row {
    m: u64,
    n: u64,
    set: String,
    pres: String,
    target: String,
    degree: u64,
    width: u64,
    lower_bound: bool,
    status: String,
}

/// Split the `rows` array into per-object slices without a real JSON parser:
/// the rows this crate writes contain no nested objects, so a depth counter on
/// braces outside strings is exact.
fn split_objects(src: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut depth = 0usize;
    let mut start = 0usize;
    let mut in_str = false;
    let mut escaped = false;
    for (i, ch) in src.char_indices() {
        if in_str {
            if escaped {
                escaped = false;
            } else if ch == '\\' {
                escaped = true;
            } else if ch == '"' {
                in_str = false;
            }
            continue;
        }
        match ch {
            '"' => in_str = true,
            '{' => {
                if depth == 0 {
                    start = i;
                }
                depth += 1;
            }
            '}' => {
                depth -= 1;
                if depth == 0 {
                    out.push(src[start..=i].to_string());
                }
            }
            _ => {}
        }
    }
    out
}

fn parse_rows(summary: &str) -> Vec<Row> {
    let Some(idx) = summary.find("\"rows\"") else {
        return Vec::new();
    };
    split_objects(&summary[idx..])
        .into_iter()
        .filter_map(|o| {
            Some(Row {
                m: j::field_of(&o, "m")?.parse().ok()?,
                n: j::field_of(&o, "N")?.parse().ok()?,
                set: j::field_of(&o, "set")?,
                pres: j::field_of(&o, "presentation")?,
                target: j::field_of(&o, "target_kind")?,
                degree: j::field_of(&o, "solving_degree").and_then(|s| s.parse().ok())?,
                width: j::field_of(&o, "macaulay_width").and_then(|s| s.parse().ok())?,
                lower_bound: j::field_of(&o, "solving_degree_is_lower_bound").as_deref()
                    == Some("true"),
                status: j::field_of(&o, "msolve_status")?,
            })
        })
        .collect()
}

const SET_ORDER: [&str; 4] = ["kummer", "flat", "kernel", "random"];
const COLOURS: [&str; 4] = ["#2f6f9f", "#d08420", "#3f8f55", "#a04070"];

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// Where one panel sits on the canvas.
#[derive(Debug, Clone, Copy)]
struct Box2 {
    x0: f64,
    y0: f64,
    w: f64,
    h: f64,
}

fn panel(rows: &[Row], m: u64, pres: &str, metric: &str, bx: Box2) -> String {
    let Box2 { x0, y0, w, h } = bx;
    let sizes = [4u64, 8, 16];
    let pick = |set: &str, n: u64| -> Option<(f64, bool, bool)> {
        let cand: Vec<&Row> = rows
            .iter()
            .filter(|r| {
                r.m == m && r.pres == pres && r.set == set && r.n == n && r.target == "planted"
            })
            .collect();
        if cand.is_empty() {
            return None;
        }
        let vals: Vec<u64> = cand
            .iter()
            .map(|r| if metric == "degree" { r.degree } else { r.width })
            .collect();
        let med = {
            let mut v = vals.clone();
            v.sort_unstable();
            v[v.len() / 2]
        };
        let lb = cand.iter().any(|r| r.lower_bound);
        let censored = cand.iter().any(|r| r.status != "ok");
        Some((med as f64, lb, censored))
    };

    let mut maxv: f64 = 1.0;
    for set in SET_ORDER {
        for n in sizes {
            if let Some((v, _, _)) = pick(set, n) {
                maxv = maxv.max(v);
            }
        }
    }
    let maxv = maxv * 1.15;

    let mut s = String::new();
    s.push_str(&format!(
        "<rect x='{x0}' y='{y0}' width='{w}' height='{h}' fill='#ffffff' stroke='#b0b0b0'/>"
    ));
    s.push_str(&format!(
        "<text x='{}' y='{}' font-family='DejaVu Sans,sans-serif' font-size='13' font-weight='bold' fill='#202020'>m = {m}, {} presentation — {}</text>",
        x0 + 6.0,
        y0 - 7.0,
        esc(pres),
        if metric == "degree" { "F4 solving degree D" } else { "Macaulay width (max columns)" }
    ));
    // axes
    for k in 0..=4 {
        let frac = k as f64 / 4.0;
        let y = y0 + h - frac * (h - 24.0) - 18.0;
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
    let group_w = (w - 56.0) / sizes.len() as f64;
    let bar_w = group_w / (SET_ORDER.len() as f64 + 0.8);
    for (gi, n) in sizes.iter().enumerate() {
        let gx = x0 + 48.0 + gi as f64 * group_w;
        s.push_str(&format!(
            "<text x='{}' y='{}' font-family='DejaVu Sans,sans-serif' font-size='10' fill='#333' text-anchor='middle'>|V| = {n}</text>",
            gx + group_w / 2.0 - bar_w / 2.0,
            y0 + h - 4.0
        ));
        for (si, set) in SET_ORDER.iter().enumerate() {
            let Some((v, lb, censored)) = pick(set, *n) else {
                continue;
            };
            let bh = (v / maxv) * (h - 42.0);
            let bx = gx + si as f64 * bar_w;
            let by = y0 + h - 18.0 - bh;
            s.push_str(&format!(
                "<rect x='{bx:.1}' y='{by:.1}' width='{:.1}' height='{bh:.1}' fill='{}' opacity='{}'/>",
                bar_w * 0.86,
                COLOURS[si],
                if censored { 0.45 } else { 0.92 }
            ));
            s.push_str(&format!(
                "<text x='{:.1}' y='{:.1}' font-family='DejaVu Sans,sans-serif' font-size='9' fill='#202020' text-anchor='middle'>{}{}</text>",
                bx + bar_w * 0.43,
                by - 3.0,
                v as u64,
                if lb { "+" } else { "" }
            ));
        }
    }
    s
}

pub fn render_summary(summary: &str) -> String {
    let rows = parse_rows(summary);
    let w = 1180.0;
    let h = 760.0;
    let mut s = String::new();
    s.push_str(&format!(
        "<?xml version='1.0' encoding='UTF-8'?>\n<svg xmlns='http://www.w3.org/2000/svg' width='{w}' height='{h}' viewBox='0 0 {w} {h}'>"
    ));
    s.push_str(&format!("<rect width='{w}' height='{h}' fill='#fbfbfb'/>"));
    s.push_str("<text x='24' y='30' font-family='DejaVu Sans,sans-serif' font-size='17' font-weight='bold' fill='#101010'>Matched-|V| presentation sweep of the prime-field F4 wall</text>");
    s.push_str("<text x='24' y='50' font-family='DejaVu Sans,sans-serif' font-size='11' fill='#555'>Planted targets, median over replicates. Pale bars are censored (timeout or memory cap); &quot;+&quot; marks a degree recorded as a lower bound. Every number is [pcc:unverified].</text>");

    // legend
    for (i, set) in SET_ORDER.iter().enumerate() {
        let lx = 24.0 + i as f64 * 150.0;
        s.push_str(&format!(
            "<rect x='{lx}' y='62' width='12' height='12' fill='{}'/>",
            COLOURS[i]
        ));
        s.push_str(&format!(
            "<text x='{}' y='72' font-family='DejaVu Sans,sans-serif' font-size='11' fill='#333'>{}</text>",
            lx + 17.0,
            esc(match *set {
                "kummer" => "kummer (mu_N)",
                "flat" => "flat (interval)",
                "kernel" => "aux-curve kernel",
                _ => "random (null)",
            })
        ));
    }

    let pw = (w - 72.0) / 2.0;
    let ph = 290.0;
    let row2 = 118.0 + ph + 50.0;
    s.push_str(&panel(&rows, 2, "dense", "degree", Box2 { x0: 24.0, y0: 118.0, w: pw, h: ph }));
    s.push_str(&panel(&rows, 2, "qrs", "degree", Box2 { x0: 48.0 + pw, y0: 118.0, w: pw, h: ph }));
    s.push_str(&panel(&rows, 3, "dense", "degree", Box2 { x0: 24.0, y0: row2, w: pw, h: ph }));
    s.push_str(&panel(&rows, 3, "qrs", "degree", Box2 { x0: 48.0 + pw, y0: row2, w: pw, h: ph }));

    s.push_str(&format!(
        "<text x='24' y='{}' font-family='DejaVu Sans,sans-serif' font-size='10' fill='#666'>{} rows parsed from results-summary.json · msolve 0.9.4, degrevlex, one thread, one pinned CPU · study {}</text>",
        h - 12.0,
        rows.len(),
        crate::sweep::STUDY_ID
    ));
    s.push_str("</svg>\n");
    s
}

pub fn render_from_results(results: &str, out: &str) {
    let summary = std::fs::read_to_string(results).expect("reading results-summary.json");
    let svg = render_summary(&summary);
    std::fs::write(out, &svg).expect("writing the SVG");
    eprintln!("wrote {} ({} bytes)", out, svg.len());
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fake_summary() -> String {
        let mk = |m: u64, n: u64, set: &str, pres: &str, d: u64, wd: u64| {
            j::obj(&[
                j::n("m", m),
                j::n("N", n),
                j::s("set", set),
                j::s("presentation", pres),
                j::s("target_kind", "planted"),
                j::n("solving_degree", d),
                j::n("macaulay_width", wd),
                j::b("solving_degree_is_lower_bound", false),
                j::s("msolve_status", "ok"),
            ])
        };
        let rows = vec![
            mk(2, 4, "kummer", "qrs", 4, 20),
            mk(2, 8, "kummer", "qrs", 5, 44),
            mk(2, 16, "kummer", "qrs", 5, 90),
            mk(2, 4, "random", "qrs", 6, 61),
            mk(2, 8, "random", "dense", 10, 120),
        ];
        j::obj(&[j::n("cells", 5u64), format!("\"rows\":{}", j::arr(&rows))])
    }

    #[test]
    fn rows_are_parsed_from_a_summary() {
        let rows = parse_rows(&fake_summary());
        assert_eq!(rows.len(), 5);
        let k16 = rows
            .iter()
            .find(|r| r.set == "kummer" && r.n == 16)
            .expect("kummer N=16 row");
        assert_eq!((k16.degree, k16.width), (5, 90));
        assert!(!k16.lower_bound);
    }

    #[test]
    fn object_splitting_respects_strings() {
        let src = r#"[{"a":"x}y","b":1},{"a":"{","b":2}]"#;
        let objs = split_objects(src);
        assert_eq!(objs.len(), 2, "braces inside strings must not split: {objs:?}");
        assert_eq!(j::field_of(&objs[0], "b").as_deref(), Some("1"));
        assert_eq!(j::field_of(&objs[1], "b").as_deref(), Some("2"));
    }

    #[test]
    fn svg_is_well_formed_and_mentions_every_set() {
        let svg = render_summary(&fake_summary());
        assert!(svg.starts_with("<?xml"));
        assert!(svg.trim_end().ends_with("</svg>"));
        assert_eq!(svg.matches("<svg").count(), 1);
        for set in ["kummer", "flat", "kernel", "random"] {
            assert!(svg.contains(set), "legend is missing {set}");
        }
        assert!(svg.contains("[pcc:unverified]"), "the figure must carry the tag");
        // No stray raw angle brackets from the data.
        assert!(!svg.contains("<<"));
    }

    #[test]
    fn empty_summary_still_renders() {
        let svg = render_summary("{}");
        assert!(svg.contains("</svg>"));
        assert!(svg.contains("0 rows parsed"));
    }
}
