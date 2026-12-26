//! Resolution-independent drawing primitives, rendered to both SVG and PDF so the two figures
//! cannot drift apart.
//!
//! Palette: the validated default categorical slots 1-3 (`#257de0`, `#f47230`, `#00b894`), which
//! clear the lightness band, chroma floor, all-pairs CVD separation and the normal-vision floor
//! (worst all-pairs CVD dE 12.6 deutan, normal-vision dE 23.0). The contrast-vs-surface warning
//! is relieved as the method requires: every series carries a direct end label **and** the full
//! numeric table ships in `REPORT.md`. No panel carries more than three series.

pub const SERIES: [&str; 3] = ["#257de0", "#f47230", "#00b894"];
pub const TEXT_PRIMARY: &str = "#191919";
pub const TEXT_SECONDARY: &str = "#666666";
pub const GRID: &str = "#e6e6e6";
pub const AXIS: &str = "#c4c4c4";
pub const SURFACE: &str = "#ffffff";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Anchor {
    Start,
    Middle,
    End,
}

#[derive(Clone, Debug)]
pub enum Prim {
    Line {
        x1: f64,
        y1: f64,
        x2: f64,
        y2: f64,
        w: f64,
        color: String,
    },
    Poly {
        pts: Vec<(f64, f64)>,
        w: f64,
        color: String,
    },
    Dot {
        cx: f64,
        cy: f64,
        r: f64,
        color: String,
    },
    Text {
        x: f64,
        y: f64,
        size: f64,
        text: String,
        anchor: Anchor,
        color: String,
        bold: bool,
    },
}

/// A linear-x, log10-y panel.
#[derive(Clone, Debug)]
pub struct Panel {
    pub x0: f64,
    pub y0: f64,
    pub w: f64,
    pub h: f64,
    pub xmin: f64,
    pub xmax: f64,
    pub ymin_log: f64,
    pub ymax_log: f64,
}

impl Panel {
    pub fn px(&self, x: f64) -> f64 {
        if (self.xmax - self.xmin).abs() < 1e-12 {
            self.x0
        } else {
            self.x0 + (x - self.xmin) / (self.xmax - self.xmin) * self.w
        }
    }

    pub fn py(&self, v: f64) -> f64 {
        let l = if v <= 0.0 { self.ymin_log } else { v.log10() };
        let l = l.clamp(self.ymin_log, self.ymax_log);
        let span = (self.ymax_log - self.ymin_log).max(1e-12);
        self.y0 + self.h - (l - self.ymin_log) / span * self.h
    }
}

pub struct Canvas {
    pub width: f64,
    pub height: f64,
    pub prims: Vec<Prim>,
}

impl Canvas {
    pub fn new(width: f64, height: f64) -> Self {
        Self {
            width,
            height,
            prims: Vec::new(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn text(&mut self, x: f64, y: f64, size: f64, t: &str, anchor: Anchor, color: &str, bold: bool) {
        self.prims.push(Prim::Text {
            x,
            y,
            size,
            text: t.to_string(),
            anchor,
            color: color.to_string(),
            bold,
        });
    }

    pub fn line(&mut self, x1: f64, y1: f64, x2: f64, y2: f64, w: f64, color: &str) {
        self.prims.push(Prim::Line {
            x1,
            y1,
            x2,
            y2,
            w,
            color: color.to_string(),
        });
    }

    /// Axes, recessive gridlines at each power of ten, and the x ticks given.
    pub fn frame(&mut self, p: &Panel, title: &str, xlabel: &str, ylabel: &str, xticks: &[f64]) {
        self.text(p.x0, p.y0 - 26.0, 13.0, title, Anchor::Start, TEXT_PRIMARY, true);
        let lo = p.ymin_log.ceil() as i32;
        let hi = p.ymax_log.floor() as i32;
        for e in lo..=hi {
            let y = p.py(10f64.powi(e));
            self.line(p.x0, y, p.x0 + p.w, y, 1.0, GRID);
            let lab = if e == 0 {
                "1".to_string()
            } else {
                format!("1e{e}")
            };
            self.text(p.x0 - 7.0, y + 3.5, 10.0, &lab, Anchor::End, TEXT_SECONDARY, false);
        }
        self.line(p.x0, p.y0, p.x0, p.y0 + p.h, 1.0, AXIS);
        self.line(p.x0, p.y0 + p.h, p.x0 + p.w, p.y0 + p.h, 1.0, AXIS);
        for &xt in xticks {
            let x = p.px(xt);
            self.line(x, p.y0 + p.h, x, p.y0 + p.h + 4.0, 1.0, AXIS);
            self.text(
                x,
                p.y0 + p.h + 16.0,
                10.0,
                &format!("{xt:.0}"),
                Anchor::Middle,
                TEXT_SECONDARY,
                false,
            );
        }
        self.text(
            p.x0 + p.w / 2.0,
            p.y0 + p.h + 32.0,
            11.0,
            xlabel,
            Anchor::Middle,
            TEXT_SECONDARY,
            false,
        );
        self.text(p.x0 - 44.0, p.y0 - 10.0, 11.0, ylabel, Anchor::Start, TEXT_SECONDARY, false);
    }

    /// A 2px series polyline with >=8px markers and a direct end label `dy` pixels off the data point
    /// (used to keep two end labels apart when the series end close together).
    pub fn series_at(&mut self, p: &Panel, pts: &[(f64, f64)], color: &str, label: &str, dy: f64) {
        if pts.is_empty() {
            return;
        }
        let dev: Vec<(f64, f64)> = pts.iter().map(|&(x, v)| (p.px(x), p.py(v))).collect();
        self.prims.push(Prim::Poly {
            pts: dev.clone(),
            w: 2.0,
            color: color.to_string(),
        });
        for &(cx, cy) in &dev {
            self.prims.push(Prim::Dot {
                cx,
                cy,
                r: 2.0,
                color: SURFACE.to_string(),
            });
            self.prims.push(Prim::Dot {
                cx,
                cy,
                r: 4.0,
                color: color.to_string(),
            });
            self.prims.push(Prim::Dot {
                cx,
                cy,
                r: 2.2,
                color: SURFACE.to_string(),
            });
        }
        let (lx, ly) = *dev.last().unwrap();
        // a short leader from the data point to a displaced label
        if dy.abs() > 0.5 {
            self.line(lx + 5.0, ly, lx + 5.0, ly + dy, 1.0, color);
        }
        self.text(lx + 7.0, ly + dy + 3.5, 10.0, label, Anchor::Start, TEXT_PRIMARY, false);
    }

    /// A 2px series polyline with >=8px markers and a direct end label.
    pub fn series(&mut self, p: &Panel, pts: &[(f64, f64)], color: &str, label: &str) {
        self.series_at(p, pts, color, label, 0.0)
    }

    pub fn to_svg(&self) -> String {
        let mut s = String::new();
        s.push_str(&format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{}\" height=\"{}\" viewBox=\"0 0 {} {}\" font-family=\"DejaVu Sans, Helvetica, Arial, sans-serif\">\n",
            self.width, self.height, self.width, self.height
        ));
        s.push_str(&format!(
            "<rect width=\"{}\" height=\"{}\" fill=\"{SURFACE}\"/>\n",
            self.width, self.height
        ));
        for pr in &self.prims {
            match pr {
                Prim::Line { x1, y1, x2, y2, w, color } => s.push_str(&format!(
                    "<line x1=\"{x1:.2}\" y1=\"{y1:.2}\" x2=\"{x2:.2}\" y2=\"{y2:.2}\" stroke=\"{color}\" stroke-width=\"{w}\"/>\n"
                )),
                Prim::Poly { pts, w, color } => {
                    let d: Vec<String> = pts.iter().map(|(x, y)| format!("{x:.2},{y:.2}")).collect();
                    s.push_str(&format!(
                        "<polyline points=\"{}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{w}\" stroke-linejoin=\"round\" stroke-linecap=\"round\"/>\n",
                        d.join(" ")
                    ));
                }
                Prim::Dot { cx, cy, r, color } => s.push_str(&format!(
                    "<circle cx=\"{cx:.2}\" cy=\"{cy:.2}\" r=\"{r:.2}\" fill=\"{color}\"/>\n"
                )),
                Prim::Text { x, y, size, text, anchor, color, bold } => {
                    let a = match anchor {
                        Anchor::Start => "start",
                        Anchor::Middle => "middle",
                        Anchor::End => "end",
                    };
                    let weight = if *bold { " font-weight=\"600\"" } else { "" };
                    s.push_str(&format!(
                        "<text x=\"{x:.2}\" y=\"{y:.2}\" font-size=\"{size}\" text-anchor=\"{a}\" fill=\"{color}\"{weight}>{}</text>\n",
                        escape(text)
                    ));
                }
            }
        }
        s.push_str("</svg>\n");
        s
    }
}

pub fn escape(t: &str) -> String {
    t.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

/// Hex `#rrggbb` to PDF's 0..1 RGB triple.
pub fn rgb(hex: &str) -> (f64, f64, f64) {
    let h = hex.trim_start_matches('#');
    let v = u32::from_str_radix(h, 16).unwrap_or(0);
    (
        ((v >> 16) & 0xff) as f64 / 255.0,
        ((v >> 8) & 0xff) as f64 / 255.0,
        (v & 0xff) as f64 / 255.0,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log_axis_maps_decades_evenly() {
        let p = Panel {
            x0: 0.0,
            y0: 0.0,
            w: 100.0,
            h: 100.0,
            xmin: 0.0,
            xmax: 10.0,
            ymin_log: 1.0,
            ymax_log: 3.0,
        };
        let a = p.py(10.0);
        let b = p.py(100.0);
        let c = p.py(1000.0);
        assert!((a - 100.0).abs() < 1e-9);
        assert!((b - 50.0).abs() < 1e-9);
        assert!((c - 0.0).abs() < 1e-9);
    }

    #[test]
    fn svg_is_well_formed_and_escaped() {
        let mut c = Canvas::new(200.0, 100.0);
        c.text(10.0, 10.0, 12.0, "a<b&c", Anchor::Start, TEXT_PRIMARY, false);
        let s = c.to_svg();
        assert!(s.starts_with("<svg"));
        assert!(s.trim_end().ends_with("</svg>"));
        assert!(s.contains("a&lt;b&amp;c"));
    }

    #[test]
    fn rgb_parses_the_palette() {
        let (r, g, b) = rgb("#257de0");
        assert!((r - 37.0 / 255.0).abs() < 1e-9);
        assert!((g - 125.0 / 255.0).abs() < 1e-9);
        assert!((b - 224.0 / 255.0).abs() < 1e-9);
    }
}
