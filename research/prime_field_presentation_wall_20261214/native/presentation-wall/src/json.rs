//! Minimal JSON emitter (zero dependencies). Only what the receipts need.

pub fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    for ch in s.chars() {
        match ch {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\r' => o.push_str("\\r"),
            '\t' => o.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                use std::fmt::Write as _;
                let _ = write!(o, "\\u{:04x}", c as u32);
            }
            c => o.push(c),
        }
    }
    o
}

pub fn s(key: &str, val: &str) -> String {
    format!("\"{}\":\"{}\"", esc(key), esc(val))
}

pub fn n(key: &str, val: impl std::fmt::Display) -> String {
    format!("\"{}\":{}", esc(key), val)
}

/// A float that is always valid JSON: NaN and infinities become `null`, which
/// is the receipt convention for "not measured" (never zero).
pub fn f(key: &str, val: f64) -> String {
    if val.is_finite() {
        format!("\"{}\":{val:.6}", esc(key))
    } else {
        format!("\"{}\":null", esc(key))
    }
}

pub fn b(key: &str, val: bool) -> String {
    format!("\"{}\":{}", esc(key), val)
}

pub fn opt_u64(key: &str, val: Option<u64>) -> String {
    match val {
        Some(v) => format!("\"{}\":{}", esc(key), v),
        None => format!("\"{}\":null", esc(key)),
    }
}

pub fn obj(fields: &[String]) -> String {
    format!("{{{}}}", fields.join(","))
}

pub fn arr(items: &[String]) -> String {
    format!("[{}]", items.join(","))
}

pub fn arr_u64(items: &[u64]) -> String {
    let v: Vec<String> = items.iter().map(|x| x.to_string()).collect();
    format!("[{}]", v.join(","))
}

/// Pretty-print with two-space indentation, for committed receipts.
pub fn pretty(src: &str) -> String {
    let mut out = String::with_capacity(src.len() * 2);
    let mut depth = 0usize;
    let mut in_str = false;
    let mut escaped = false;
    for ch in src.chars() {
        if in_str {
            out.push(ch);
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
            '"' => {
                in_str = true;
                out.push(ch);
            }
            '{' | '[' => {
                depth += 1;
                out.push(ch);
                out.push('\n');
                out.push_str(&"  ".repeat(depth));
            }
            '}' | ']' => {
                depth = depth.saturating_sub(1);
                out.push('\n');
                out.push_str(&"  ".repeat(depth));
                out.push(ch);
            }
            ',' => {
                out.push(ch);
                out.push('\n');
                out.push_str(&"  ".repeat(depth));
            }
            ':' => {
                out.push(ch);
                out.push(' ');
            }
            c if c.is_whitespace() => {}
            c => out.push(c),
        }
    }
    out.push('\n');
    out
}

/// Extremely small reader for the flat fields this crate writes back in.
/// Returns the raw token after `"key":` at any depth, first occurrence.
pub fn field_of(src: &str, key: &str) -> Option<String> {
    let pat = format!("\"{key}\"");
    let i = src.find(&pat)? + pat.len();
    let rest = src[i..].trim_start();
    let rest = rest.strip_prefix(':')?.trim_start();
    if let Some(stripped) = rest.strip_prefix('"') {
        let end = stripped.find('"')?;
        Some(stripped[..end].to_string())
    } else {
        let end = rest
            .find(|c: char| c == ',' || c == '}' || c == ']' || c.is_whitespace())
            .unwrap_or(rest.len());
        Some(rest[..end].to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn escaping_and_scalars() {
        assert_eq!(esc("a\"b\\c\nd"), "a\\\"b\\\\c\\nd");
        assert_eq!(s("k", "v"), "\"k\":\"v\"");
        assert_eq!(n("k", 7u64), "\"k\":7");
        assert_eq!(b("k", true), "\"k\":true");
        assert_eq!(opt_u64("k", None), "\"k\":null");
        assert_eq!(f("k", f64::NAN), "\"k\":null");
        assert_eq!(f("k", 1.5), "\"k\":1.500000");
    }

    #[test]
    fn pretty_preserves_strings_with_braces() {
        let src = obj(&[s("note", "a{b}c,d"), n("x", 1u64)]);
        let p = pretty(&src);
        assert!(p.contains("a{b}c,d"), "string content must survive: {p}");
        assert_eq!(field_of(&p, "note").as_deref(), Some("a{b}c,d"));
        assert_eq!(field_of(&p, "x").as_deref(), Some("1"));
    }

    #[test]
    fn field_of_reads_nested_values() {
        let src = r#"{"a": {"root": "deadbeef", "k": 12}, "b": [1,2]}"#;
        assert_eq!(field_of(src, "root").as_deref(), Some("deadbeef"));
        assert_eq!(field_of(src, "k").as_deref(), Some("12"));
        assert_eq!(field_of(src, "zzz"), None);
    }
}
