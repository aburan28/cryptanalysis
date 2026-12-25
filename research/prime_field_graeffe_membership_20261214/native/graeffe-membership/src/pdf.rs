//! A minimal single-page PDF of the same figure, rendered from the same `draw` primitives.
//! `typst` is not installed on this host, so the PDF is emitted directly rather than typeset.

use crate::draw::{rgb, Anchor, Canvas, Prim};

fn esc(t: &str) -> String {
    t.replace('\\', r"\\").replace('(', r"\(").replace(')', r"\)")
}

/// Helvetica advance widths are not available without a font program; a 0.5 em-per-glyph
/// estimate is good enough to anchor `middle` and `end` text in a static figure.
fn text_width(t: &str, size: f64) -> f64 {
    t.chars().count() as f64 * size * 0.5
}

fn content_stream(c: &Canvas) -> String {
    let mut s = String::new();
    let h = c.height;
    // white surface
    s.push_str(&format!("1 1 1 rg 0 0 {} {} re f\n", c.width, h));
    for pr in &c.prims {
        match pr {
            Prim::Line { x1, y1, x2, y2, w, color } => {
                let (r, g, b) = rgb(color);
                s.push_str(&format!(
                    "{r:.4} {g:.4} {b:.4} RG {w} w {x1:.2} {:.2} m {x2:.2} {:.2} l S\n",
                    h - y1,
                    h - y2
                ));
            }
            Prim::Poly { pts, w, color } => {
                if pts.is_empty() {
                    continue;
                }
                let (r, g, b) = rgb(color);
                s.push_str(&format!("{r:.4} {g:.4} {b:.4} RG {w} w 1 J 1 j\n"));
                for (i, (x, y)) in pts.iter().enumerate() {
                    s.push_str(&format!(
                        "{x:.2} {:.2} {}\n",
                        h - y,
                        if i == 0 { "m" } else { "l" }
                    ));
                }
                s.push_str("S\n");
            }
            Prim::Dot { cx, cy, r: rad, color } => {
                let (r, g, b) = rgb(color);
                let k = rad * 0.5523;
                let (x, y) = (*cx, h - *cy);
                s.push_str(&format!("{r:.4} {g:.4} {b:.4} rg\n"));
                s.push_str(&format!("{:.2} {:.2} m\n", x + rad, y));
                s.push_str(&format!(
                    "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c\n",
                    x + rad,
                    y + k,
                    x + k,
                    y + rad,
                    x,
                    y + rad
                ));
                s.push_str(&format!(
                    "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c\n",
                    x - k,
                    y + rad,
                    x - rad,
                    y + k,
                    x - rad,
                    y
                ));
                s.push_str(&format!(
                    "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c\n",
                    x - rad,
                    y - k,
                    x - k,
                    y - rad,
                    x,
                    y - rad
                ));
                s.push_str(&format!(
                    "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c f\n",
                    x + k,
                    y - rad,
                    x + rad,
                    y - k,
                    x + rad,
                    y
                ));
            }
            Prim::Text { x, y, size, text, anchor, color, bold } => {
                let (r, g, b) = rgb(color);
                let wpx = text_width(text, *size);
                let dx = match anchor {
                    Anchor::Start => 0.0,
                    Anchor::Middle => -wpx / 2.0,
                    Anchor::End => -wpx,
                };
                let font = if *bold { "/F2" } else { "/F1" };
                s.push_str(&format!(
                    "BT {r:.4} {g:.4} {b:.4} rg {font} {size} Tf {:.2} {:.2} Td ({}) Tj ET\n",
                    x + dx,
                    h - y,
                    esc(text)
                ));
            }
        }
    }
    s
}

/// Write `report.pdf` next to `report.svg`.
pub fn write(study: &std::path::Path, canvas: &Canvas) -> std::io::Result<()> {
    let content = content_stream(canvas);
    let mut objs: Vec<String> = Vec::new();
    objs.push("<< /Type /Catalog /Pages 2 0 R >>".to_string());
    objs.push(format!(
        "<< /Type /Pages /Kids [3 0 R] /Count 1 /MediaBox [0 0 {:.0} {:.0}] >>",
        canvas.width, canvas.height
    ));
    objs.push(
        "<< /Type /Page /Parent 2 0 R /Resources << /Font << /F1 5 0 R /F2 6 0 R >> >> /Contents 4 0 R >>"
            .to_string(),
    );
    objs.push(format!(
        "<< /Length {} >>\nstream\n{content}endstream",
        content.len()
    ));
    objs.push("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>".to_string());
    objs.push(
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"
            .to_string(),
    );

    let mut out = String::from("%PDF-1.4\n");
    let mut offsets = Vec::with_capacity(objs.len());
    for (i, o) in objs.iter().enumerate() {
        offsets.push(out.len());
        out.push_str(&format!("{} 0 obj\n{o}\nendobj\n", i + 1));
    }
    let xref_at = out.len();
    out.push_str(&format!("xref\n0 {}\n0000000000 65535 f \n", objs.len() + 1));
    for off in &offsets {
        out.push_str(&format!("{off:010} 00000 n \n"));
    }
    out.push_str(&format!(
        "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{xref_at}\n%%EOF\n",
        objs.len() + 1
    ));
    std::fs::write(study.join("report.pdf"), out.as_bytes())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::draw::{Panel, SERIES, TEXT_PRIMARY};

    #[test]
    fn pdf_has_the_expected_structure() {
        let mut c = Canvas::new(400.0, 300.0);
        let p = Panel { x0: 40.0, y0: 40.0, w: 300.0, h: 200.0, xmin: 0.0, xmax: 4.0, ymin_log: 0.0, ymax_log: 3.0 };
        c.frame(&p, "T", "x", "y", &[0.0, 2.0, 4.0]);
        c.series(&p, &[(0.0, 10.0), (2.0, 100.0), (4.0, 1000.0)], SERIES[0], "s");
        c.text(10.0, 20.0, 12.0, "hi (paren)", Anchor::Start, TEXT_PRIMARY, true);
        let dir = std::env::temp_dir().join(format!("gm-pdf-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        write(&dir, &c).unwrap();
        let bytes = std::fs::read(dir.join("report.pdf")).unwrap();
        let text = String::from_utf8_lossy(&bytes);
        assert!(text.starts_with("%PDF-1.4"));
        assert!(text.trim_end().ends_with("%%EOF"));
        assert!(text.contains("/Type /Catalog"));
        assert!(text.contains("startxref"));
        assert!(text.contains(r"hi \(paren\)"), "parentheses must be escaped");
        assert!(bytes.len() > 500);
        std::fs::remove_dir_all(&dir).ok();
    }
}
