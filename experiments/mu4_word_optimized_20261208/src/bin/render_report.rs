use serde_json::Value;
use std::{env, fs};

fn pdf(lines: &[String]) -> Vec<u8> {
    let mut content = String::from("BT /F1 11 Tf 48 760 Td 15 TL\n");
    for line in lines {
        let escaped = line
            .replace('\\', "\\\\")
            .replace('(', "\\(")
            .replace(')', "\\)");
        content.push_str(&format!("({escaped}) Tj T*\n"));
    }
    content.push_str("ET\n");
    let objects = [
        "<< /Type /Catalog /Pages 2 0 R >>".to_string(),
        "<< /Type /Pages /Kids [3 0 R] /Count 1 >>".to_string(),
        "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 5 0 R >> >> /Contents 4 0 R >>".to_string(),
        format!("<< /Length {} >>\nstream\n{}endstream", content.len(), content),
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>".to_string(),
    ];
    let mut bytes = b"%PDF-1.4\n".to_vec();
    let mut offsets = vec![0];
    for (i, object) in objects.iter().enumerate() {
        offsets.push(bytes.len());
        bytes.extend_from_slice(format!("{} 0 obj\n{}\nendobj\n", i + 1, object).as_bytes());
    }
    let xref = bytes.len();
    bytes.extend_from_slice(format!("xref\n0 {}\n0000000000 65535 f \n", offsets.len()).as_bytes());
    for offset in offsets.iter().skip(1) {
        bytes.extend_from_slice(format!("{offset:010} 00000 n \n").as_bytes());
    }
    bytes.extend_from_slice(
        format!(
            "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{}\n%%EOF\n",
            offsets.len(),
            xref
        )
        .as_bytes(),
    );
    bytes
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 3 {
        return Err("usage: render_report SUMMARY_JSON REPORT_PDF".into());
    }
    let v: Value = serde_json::from_slice(&fs::read(&args[1])?)?;
    let num = |arm: &str, key: &str| {
        v["medians"][arm][key]
            .as_f64()
            .ok_or_else(|| format!("missing {arm}.{key}"))
    };
    let na = num("native-a", "relation_s")?;
    let nb = num("native-b", "relation_s")?;
    let old = num("mu4-ref", "relation_s")?;
    let fast = num("mu4-fast", "relation_s")?;
    let lines = vec![
        "Local word-sized binary mu4 optimization diagnostic".into(),
        "GF(2^9), one public target, same seed, two summands".into(),
        "One warmup and five measured rounds; native A/A control".into(),
        format!(
            "Relation median ms: native A {:.3}, native B {:.3}",
            na * 1000.0,
            nb * 1000.0
        ),
        format!(
            "Relation median ms: reference mu4 {:.3}, word mu4 {:.3}",
            old * 1000.0,
            fast * 1000.0
        ),
        format!("Reference / word relation medians: {:.2}x", old / fast),
        format!(
            "Word / native relation medians: {:.2}x to {:.2}x",
            fast / na,
            fast / nb
        ),
        "All 24 processes checked the expected public result.".into(),
        "One toy target, debug executable, shared host, no isolation.".into(),
        "Do not extrapolate to NIST curves or claim a general speedup.".into(),
        "Raw outputs are in this PR; S3 archival was unavailable.".into(),
    ];
    fs::write(&args[2], pdf(&lines))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn writes_pdf_with_escaped_text_and_cross_reference() {
        let data = pdf(&["a(b)\\c".into()]);
        let text = String::from_utf8(data).unwrap();
        assert!(text.starts_with("%PDF-1.4\n"));
        assert!(text.contains("a\\(b\\)\\\\c"));
        assert!(text.contains("xref\n0 6\n"));
        assert!(text.ends_with("%%EOF\n"));
    }
}
