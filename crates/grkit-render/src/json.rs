//! Just enough JSON writing for the renderers' meta files (no dependency): numbers as JavaScript's `JSON.stringify`
//! would round-trip them, strings without escapes.

/// A JSON value.
pub enum J {
    /// number (non-finite becomes null, as in JavaScript)
    N(f64),
    /// string (no characters needing escapes)
    S(String),
    /// boolean
    B(bool),
    /// null
    Null,
    /// array
    A(Vec<J>),
    /// object, in order
    O(Vec<(&'static str, J)>),
    /// already-serialised JSON, written as it is (e.g. a `grkit-methods` tag)
    Raw(String),
}

impl J {
    /// Serialise.
    pub fn write(&self, out: &mut String) {
        match self {
            J::N(x) if x.is_finite() => out.push_str(&format!("{x}")),
            J::N(_) | J::Null => out.push_str("null"),
            J::S(s) => {
                out.push('"');
                out.push_str(s);
                out.push('"');
            }
            J::B(b) => out.push_str(if *b { "true" } else { "false" }),
            J::Raw(s) => out.push_str(s),
            J::A(v) => {
                out.push('[');
                for (i, x) in v.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    x.write(out);
                }
                out.push(']');
            }
            J::O(v) => {
                out.push('{');
                for (i, (k, x)) in v.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    out.push('"');
                    out.push_str(k);
                    out.push_str("\":");
                    x.write(out);
                }
                out.push('}');
            }
        }
    }

    /// Serialise to a new string.
    pub fn render(&self) -> String {
        let mut s = String::new();
        self.write(&mut s);
        s
    }
}

/// `+x.toFixed(d)`: rounded to `d` decimals, as a number.
pub fn fixed(x: f64, d: usize) -> f64 {
    format!("{x:.d$}").parse().unwrap_or(f64::NAN)
}
