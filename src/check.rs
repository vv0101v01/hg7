//! The certificate format produced by every `#[theorem]` experiment.

use crate::cx::{C, rel_err};

/// Signature of a certified theorem: a nullary function returning its measurement record.
pub type TheoremFn = fn() -> Check;

#[derive(Clone, Debug)]
pub struct TheoremMeta {
    pub id: &'static str,
    pub title: &'static str,
    pub statement: &'static str,
    pub tol: f64,
}

#[derive(Clone, Debug)]
pub struct Check {
    pub max_err: f64,
    pub samples: usize,
    pub detail: String,
    pub worst: String,
}

impl Check {
    pub fn new() -> Self {
        Check {
            max_err: 0.0,
            samples: 0,
            detail: String::new(),
            worst: String::new(),
        }
    }
    /// Compare two complex numbers; `ctx` describes the sample.
    pub fn cmp(&mut self, got: C, want: C, ctx: &str) -> f64 {
        let e = rel_err(got, want);
        self.samples += 1;
        if e > self.max_err || !e.is_finite() {
            self.max_err = e;
            self.worst = ctx.to_string();
        }
        e
    }
    /// Compare two real numbers.
    pub fn cmp_real(&mut self, got: f64, want: f64, ctx: &str) -> f64 {
        let d = (got - want).abs();
        let s = got.abs().max(want.abs()).max(1e-30);
        let e = d / s;
        self.samples += 1;
        if e > self.max_err || !e.is_finite() {
            self.max_err = e;
            self.worst = ctx.to_string();
        }
        e
    }
    /// Absolute error (use when the reference value is 0).
    pub fn abs_cmp(&mut self, got: f64, want: f64, ctx: &str) -> f64 {
        let e = (got - want).abs();
        self.samples += 1;
        if e > self.max_err || !e.is_finite() {
            self.max_err = e;
            self.worst = ctx.to_string();
        }
        e
    }
    /// Assert a boolean structural fact (counts as one sample, error 0 or infinity).
    pub fn fact(&mut self, ok: bool, ctx: &str) {
        self.samples += 1;
        if !ok {
            self.max_err = f64::INFINITY;
            self.worst = ctx.to_string();
        }
    }
    pub fn note(&mut self, s: impl AsRef<str>) {
        self.detail.push_str(s.as_ref());
        self.detail.push('\n');
    }
    pub fn passed(&self, tol: f64) -> bool {
        self.max_err <= tol
    }
}

impl Default for Check {
    fn default() -> Self {
        Self::new()
    }
}
