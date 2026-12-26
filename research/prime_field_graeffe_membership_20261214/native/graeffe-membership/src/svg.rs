//! The report figure: four panels, at most three series each, built from `draw` primitives.

use crate::draw::{Anchor, Canvas, Panel, SERIES, TEXT_PRIMARY, TEXT_SECONDARY};
use crate::run::CellRow;
use crate::symbolic::TowerGrowth;

/// Median multiplications for one arm across a slice selected by a predicate.
fn pick(cells: &[CellRow], arm: usize, f: impl Fn(&CellRow) -> bool, key: impl Fn(&CellRow) -> f64) -> Vec<(f64, f64)> {
    let mut v: Vec<(f64, f64)> = cells
        .iter()
        .filter(|c| f(c))
        .map(|c| (key(c), c.median_mul[arm] as f64))
        .collect();
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    v
}

fn log_bounds(all: &[Vec<(f64, f64)>]) -> (f64, f64) {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for s in all {
        for &(_, v) in s {
            if v > 0.0 {
                lo = lo.min(v.log10());
                hi = hi.max(v.log10());
            }
        }
    }
    if !lo.is_finite() || !hi.is_finite() {
        return (0.0, 1.0);
    }
    (lo.floor(), (hi + 0.15).ceil())
}

/// Build the figure canvas. `cells` is the measured panel; `growths` the symbolic towers.
pub fn build_canvas(cells: &[CellRow], growths: &[TowerGrowth]) -> Canvas {
    let mut c = Canvas::new(980.0, 700.0);
    c.text(
        40.0,
        34.0,
        17.0,
        "Graeffe membership for Kummer / Dickson tower factor bases",
        Anchor::Start,
        TEXT_PRIMARY,
        true,
    );
    c.text(
        40.0,
        54.0,
        11.0,
        "Exact F_p multiplications per membership call (deterministic counters, not timings) and symbolic degree growth. Every number [pcc:unverified].",
        Anchor::Start,
        TEXT_SECONDARY,
        false,
    );

    // ---- Panel A: cost vs m at the deepest common tower depth, instance K1 ----
    let t_fix = 8u32;
    let a_g = pick(cells, 0, |c| c.instance == "K1" && c.t == t_fix, |c| c.m as f64);
    let a_q = pick(cells, 2, |c| c.instance == "K1" && c.t == t_fix, |c| c.m as f64);
    let a_r = pick(cells, 3, |c| c.instance == "K1" && c.t == t_fix, |c| c.m as f64);
    let (lo, hi) = log_bounds(&[a_g.clone(), a_q.clone(), a_r.clone()]);
    let pa = Panel { x0: 90.0, y0: 110.0, w: 330.0, h: 200.0, xmin: 2.0, xmax: 8.0, ymin_log: lo, ymax_log: hi };
    c.frame(&pa, "A. Cost vs degree m (K1, Kummer, t = 8)", "degree m of C", "F_p muls", &[2.0, 3.0, 4.0, 5.0, 6.0, 8.0]);
    c.series(&pa, &a_r, SERIES[2], "rootfind");
    // graeffe and qring end within a few percent of each other: keep the end labels apart
    c.series_at(&pa, &a_q, SERIES[1], "qring", -10.0);
    c.series_at(&pa, &a_g, SERIES[0], "graeffe", 10.0);

    // ---- Panel B: cost vs t at the largest degree, instance K1 ----
    let m_fix = 8usize;
    let b_g = pick(cells, 0, |c| c.instance == "K1" && c.m == m_fix, |c| c.t as f64);
    let b_q = pick(cells, 2, |c| c.instance == "K1" && c.m == m_fix, |c| c.t as f64);
    let b_r = pick(cells, 3, |c| c.instance == "K1" && c.m == m_fix, |c| c.t as f64);
    let (lo, hi) = log_bounds(&[b_g.clone(), b_q.clone(), b_r.clone()]);
    let pb = Panel { x0: 570.0, y0: 110.0, w: 300.0, h: 200.0, xmin: 3.0, xmax: 8.0, ymin_log: lo, ymax_log: hi };
    c.frame(&pb, "B. Cost vs tower depth t (K1, m = 8)", "tower depth t", "F_p muls", &[3.0, 4.0, 6.0, 8.0]);
    c.series(&pb, &b_r, SERIES[2], "rootfind");
    c.series_at(&pb, &b_q, SERIES[1], "qring", -10.0);
    c.series_at(&pb, &b_g, SERIES[0], "graeffe", 10.0);

    // ---- Panel C: the two Graeffe step forms ----
    let c_full = pick(cells, 0, |c| c.instance == "K1" && c.t == t_fix, |c| c.m as f64);
    let c_sym = pick(cells, 1, |c| c.instance == "K1" && c.t == t_fix, |c| c.m as f64);
    let (lo, hi) = log_bounds(&[c_full.clone(), c_sym.clone()]);
    let pc = Panel { x0: 90.0, y0: 420.0, w: 330.0, h: 190.0, xmin: 2.0, xmax: 8.0, ymin_log: lo, ymax_log: hi };
    c.frame(&pc, "C. Graeffe step form (K1, t = 8)", "degree m of C", "F_p muls", &[2.0, 3.0, 4.0, 5.0, 6.0, 8.0]);
    c.series(&pc, &c_full, SERIES[0], "full convolution");
    c.series(&pc, &c_sym, SERIES[1], "symmetric");

    // ---- Panel D: symbolic total degree per level ----
    let m_sym = 4usize;
    let series_for = |name: &str| -> Vec<(f64, f64)> {
        growths
            .iter()
            .find(|g| g.presentation == name && g.m == m_sym)
            .map(|g| {
                g.levels
                    .iter()
                    .map(|l| (l.k as f64, l.total_degree.unwrap_or(0) as f64))
                    .collect()
            })
            .unwrap_or_default()
    };
    let d_g = series_for("graeffe_kummer");
    let d_q = series_for("qring_kummer");
    let (lo, hi) = log_bounds(&[d_g.clone(), d_q.clone()]);
    let pd = Panel { x0: 570.0, y0: 420.0, w: 300.0, h: 190.0, xmin: 0.0, xmax: (d_g.len().max(1) - 1) as f64, ymin_log: lo.min(0.0), ymax_log: hi };
    c.frame(
        &pd,
        &format!("D. Symbolic total degree in e_0..e_{} (m = {m_sym})", m_sym - 1),
        "tower level k",
        "total degree",
        &(0..d_g.len().max(1)).map(|i| i as f64).collect::<Vec<_>>(),
    );
    c.series_at(&pd, &d_q, SERIES[1], "qring tower", -10.0);
    c.series_at(&pd, &d_g, SERIES[0], "Graeffe tower", 10.0);

    c.text(
        40.0,
        660.0,
        10.0,
        "Legend: graeffe = protocol arm A (full convolution of C(x)C(-x)); qring = the adjacent lead's quotient-ring tower; rootfind = Cantor-Zassenhaus split + per-root tower.",
        Anchor::Start,
        TEXT_SECONDARY,
        false,
    );
    c.text(
        40.0,
        676.0,
        10.0,
        "Series are directly labelled at their right-hand ends; the complete numeric table is in REPORT.md. A component multiplication count is not an end-to-end or sub-rho claim.",
        Anchor::Start,
        TEXT_SECONDARY,
        false,
    );
    c
}

/// The figure as SVG text.
pub fn build(cells: &[CellRow], growths: &[TowerGrowth]) -> String {
    build_canvas(cells, growths).to_svg()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tower::Kind;

    fn fake_cells() -> Vec<CellRow> {
        let mut v = Vec::new();
        for m in [2usize, 3, 4, 5, 6, 8] {
            for t in [3u32, 4, 6, 8] {
                v.push(CellRow {
                    instance: "K1",
                    kind: Kind::Kummer,
                    p: 12289,
                    m,
                    t,
                    samples: 84,
                    median_mul: [
                        (t as u64) * (m as u64) * (m as u64),
                        (t as u64) * (m as u64) * (m as u64) / 3 + 1,
                        (t as u64) * (m as u64) * (m as u64) * 2,
                        (t as u64) * (m as u64) * (m as u64) * 40,
                    ],
                    disagreement_ac: 0,
                    disagreement_ab: 0,
                    factor_base_setup_mul: 1000,
                });
            }
        }
        v
    }

    #[test]
    fn figure_renders_with_every_panel_and_label() {
        let growths = vec![
            crate::symbolic::graeffe_growth(12289, 4, 3, false),
            crate::symbolic::qring_growth(12289, 4, 3, false),
        ];
        let s = build(&fake_cells(), &growths);
        assert!(s.starts_with("<svg"));
        for needle in [
            "A. Cost vs degree m",
            "B. Cost vs tower depth",
            "C. Graeffe step form",
            "D. Symbolic total degree",
            "rootfind",
            "qring",
            "graeffe",
            "pcc:unverified",
        ] {
            assert!(s.contains(needle), "figure is missing {needle}");
        }
        // every series is directly labelled (contrast-warning relief)
        assert!(s.matches("polyline").count() >= 8);
        // the end labels that would collide are displaced (leader lines present)
        assert!(s.matches("<line").count() >= 10, "displaced end labels need leader lines");
    }
}
