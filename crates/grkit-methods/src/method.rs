//! The tag every method carries: what it is (exact, approximate, data), how it is evaluated, where it holds, and
//! how wrong it is predicted to be at a given input.
//!
//! The tag is data, so a caller (a renderer, a demo, a table) can print it next to its output and nothing
//! approximate passes as exact. Each approximate method's claimed domain is checked in the crate's tests by
//! measuring its error against an exact method inside that domain; see `docs/methods.md`.

use std::fmt::Write;

/// What a method is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// An exact solution of Einstein's equations (or an exact consequence of one). Its only error is the
    /// evaluation's (rounding, quadrature or integrator tolerance).
    Exact,
    /// A model that is not an exact solution, with a stated domain and a predicted error inside it.
    Approximate,
    /// Values read from an external computation (e.g. a numerical-relativity catalogue), not solved here.
    Data,
}

impl Kind {
    /// Lower-case name, as written in metadata.
    pub fn as_str(self) -> &'static str {
        match self {
            Kind::Exact => "exact",
            Kind::Approximate => "approximate",
            Kind::Data => "data",
        }
    }
}

/// How the numbers are produced.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Evaluation {
    /// A closed form (elementary or elliptic functions).
    ClosedForm,
    /// Adaptive quadrature of a closed-form integrand.
    Quadrature,
    /// Numerical integration of differential equations (geodesics), to a stated tolerance.
    Integration,
    /// Interpolation of tabulated data.
    Table,
}

impl Evaluation {
    /// Lower-case name, as written in metadata.
    pub fn as_str(self) -> &'static str {
        match self {
            Evaluation::ClosedForm => "closed-form",
            Evaluation::Quadrature => "quadrature",
            Evaluation::Integration => "integration",
            Evaluation::Table => "table",
        }
    }
}

/// The tag of one method.
#[derive(Clone, Debug, PartialEq)]
pub struct MethodInfo {
    /// Stable identifier, e.g. `"born"`.
    pub id: &'static str,
    /// Human name.
    pub name: &'static str,
    /// Exact, approximate or data.
    pub kind: Kind,
    /// The spacetime or model, with its coordinates where they matter.
    pub model: &'static str,
    /// How it is evaluated.
    pub evaluation: Evaluation,
    /// Where it holds, in words; the precise test is the method's `validity`.
    pub domain: &'static str,
    /// The leading error, in words (for an exact method, the evaluation's accuracy).
    pub error: &'static str,
    /// Where the formula comes from.
    pub reference: &'static str,
    /// Parameters of this instance (mass, spin, tolerance, ...), lengths in units of the mass unit.
    pub params: Vec<(&'static str, f64)>,
    /// For data: where the values come from (dataset, DOI, licence). `None` for methods solved here.
    pub source: Option<Source>,
}

/// Provenance of data: what dataset, where to cite it, under what licence.
#[derive(Clone, Debug, PartialEq)]
pub struct Source {
    /// Dataset identifier, e.g. `"SXS:BBH:0305"`.
    pub dataset: String,
    /// DOI of the dataset.
    pub doi: String,
    /// Licence, e.g. `"CC-BY-4.0"`.
    pub licence: String,
    /// Attribution to give with the data.
    pub attribution: String,
}

impl MethodInfo {
    /// The tag as a JSON object (keys in a fixed order, numbers in Rust's shortest round-trip form, non-finite
    /// numbers as `null`).
    pub fn to_json(&self) -> String {
        let mut s = String::from("{");
        let mut first = true;
        let mut kv = |s: &mut String, k: &str, v: &str| {
            if !first {
                s.push(',');
            }
            first = false;
            let _ = write!(s, "\"{k}\":{v}");
        };
        kv(&mut s, "id", &quote(self.id));
        kv(&mut s, "name", &quote(self.name));
        kv(&mut s, "kind", &quote(self.kind.as_str()));
        kv(&mut s, "model", &quote(self.model));
        kv(&mut s, "evaluation", &quote(self.evaluation.as_str()));
        kv(&mut s, "domain", &quote(self.domain));
        kv(&mut s, "error", &quote(self.error));
        kv(&mut s, "reference", &quote(self.reference));
        let mut p = String::from("{");
        for (i, (k, v)) in self.params.iter().enumerate() {
            if i > 0 {
                p.push(',');
            }
            let _ = write!(p, "{}:{}", quote(k), number(*v));
        }
        p.push('}');
        kv(&mut s, "params", &p);
        if let Some(src) = &self.source {
            let v = format!(
                "{{\"dataset\":{},\"doi\":{},\"licence\":{},\"attribution\":{}}}",
                quote(&src.dataset),
                quote(&src.doi),
                quote(&src.licence),
                quote(&src.attribution)
            );
            kv(&mut s, "source", &v);
        }
        s.push('}');
        s
    }

    /// One line for logs: `born (approximate, closed-form): b ≥ b_min(tol)`.
    pub fn summary(&self) -> String {
        format!(
            "{} ({}, {}): {}",
            self.id,
            self.kind.as_str(),
            self.evaluation.as_str(),
            self.domain
        )
    }
}

fn quote(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            c if (c as u32) < 0x20 => {
                let _ = write!(o, "\\u{:04x}", c as u32);
            }
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn number(v: f64) -> String {
    if v.is_finite() {
        format!("{v:?}")
    } else {
        "null".into()
    }
}

/// Whether an input lies in a method's domain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Validity {
    /// Inside the domain. `predicted_error` is the predicted signed relative error (approximate − exact)/exact
    /// for an approximate method, and the evaluation's accuracy bound (positive) for an exact one.
    Inside {
        /// See the enum's doc.
        predicted_error: f64,
    },
    /// Outside the domain: the method's value there is not to be trusted (or is NaN).
    Outside {
        /// Why, in words.
        reason: &'static str,
    },
}

impl Validity {
    /// True if inside the domain.
    pub fn is_inside(self) -> bool {
        matches!(self, Validity::Inside { .. })
    }
}

/// Anything that carries a tag.
pub trait Method {
    /// The tag of this method instance.
    fn info(&self) -> MethodInfo;
}
