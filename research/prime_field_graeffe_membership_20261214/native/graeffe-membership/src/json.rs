//! A minimal zero-dependency JSON writer. Unknown values are emitted as `null`, never as `0`
//! (`PROTOCOL.md` section 8: "A missing counter makes a total unknown, never zero").

use std::fmt::Write as _;

#[derive(Clone, Debug)]
pub enum J {
    Null,
    Bool(bool),
    U(u64),
    I(i64),
    F(f64),
    S(String),
    A(Vec<J>),
    O(Vec<(String, J)>),
}

impl J {
    pub fn s(v: &str) -> J {
        J::S(v.to_string())
    }

    pub fn obj(pairs: Vec<(&str, J)>) -> J {
        J::O(pairs.into_iter().map(|(k, v)| (k.to_string(), v)).collect())
    }

    /// `Some(v)` as a number, `None` as `null`.
    pub fn opt_u(v: Option<u64>) -> J {
        match v {
            Some(x) => J::U(x),
            None => J::Null,
        }
    }

    pub fn write(&self, out: &mut String, indent: usize, pretty: bool) {
        let pad = |n: usize| "  ".repeat(n);
        match self {
            J::Null => out.push_str("null"),
            J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            J::U(v) => {
                let _ = write!(out, "{v}");
            }
            J::I(v) => {
                let _ = write!(out, "{v}");
            }
            J::F(v) => {
                if v.is_finite() {
                    let _ = write!(out, "{v:.6}");
                } else {
                    out.push_str("null");
                }
            }
            J::S(v) => {
                out.push('"');
                for ch in v.chars() {
                    match ch {
                        '"' => out.push_str("\\\""),
                        '\\' => out.push_str("\\\\"),
                        '\n' => out.push_str("\\n"),
                        '\r' => out.push_str("\\r"),
                        '\t' => out.push_str("\\t"),
                        c if (c as u32) < 0x20 => {
                            let _ = write!(out, "\\u{:04x}", c as u32);
                        }
                        c => out.push(c),
                    }
                }
                out.push('"');
            }
            J::A(items) => {
                if items.is_empty() {
                    out.push_str("[]");
                    return;
                }
                out.push('[');
                for (i, it) in items.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    if pretty {
                        out.push('\n');
                        out.push_str(&pad(indent + 1));
                    }
                    it.write(out, indent + 1, pretty);
                }
                if pretty {
                    out.push('\n');
                    out.push_str(&pad(indent));
                }
                out.push(']');
            }
            J::O(pairs) => {
                if pairs.is_empty() {
                    out.push_str("{}");
                    return;
                }
                out.push('{');
                for (i, (k, v)) in pairs.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    if pretty {
                        out.push('\n');
                        out.push_str(&pad(indent + 1));
                    }
                    J::S(k.clone()).write(out, indent + 1, pretty);
                    out.push(':');
                    if pretty {
                        out.push(' ');
                    }
                    v.write(out, indent + 1, pretty);
                }
                if pretty {
                    out.push('\n');
                    out.push_str(&pad(indent));
                }
                out.push('}');
            }
        }
    }

    pub fn to_pretty(&self) -> String {
        let mut s = String::new();
        self.write(&mut s, 0, true);
        s.push('\n');
        s
    }

    pub fn to_compact(&self) -> String {
        let mut s = String::new();
        self.write(&mut s, 0, false);
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn null_is_used_for_unknown_not_zero() {
        assert_eq!(J::opt_u(None).to_compact(), "null");
        assert_eq!(J::opt_u(Some(0)).to_compact(), "0");
    }

    #[test]
    fn strings_are_escaped() {
        assert_eq!(J::s("a\"b\\c\nd").to_compact(), r#""a\"b\\c\nd""#);
    }

    #[test]
    fn objects_and_arrays_round_trip_shape() {
        let v = J::obj(vec![
            ("a", J::U(1)),
            ("b", J::A(vec![J::Bool(true), J::Null])),
            ("c", J::obj(vec![("d", J::s("x"))])),
        ]);
        assert_eq!(v.to_compact(), r#"{"a":1,"b":[true,null],"c":{"d":"x"}}"#);
        assert!(v.to_pretty().contains("\n  \"a\": 1"));
    }
}
