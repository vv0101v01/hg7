//! One recurrence rules them all.
//!
//! Gauss 2F1, Kummer 1F1, Bessel-type 0F1 and the generalised pFq are *the same object*:
//! a sequence with rational term ratio
//! ```text
//! t_{k+1}/t_k = z ∏(a_i+k) / (∏(b_j+k) (k+1)).
//! ```
//! The macro `pfq!` fixes p, q, the convergence class and the termination degree at compile
//! time; the runtime only walks the recurrence.

use crate::cx::{C, cr};
use crate::pochhammer::{term_ratio, termination_degree};

#[derive(Clone, Debug)]
pub struct Eval {
    pub value: C,
    pub terms: usize,
    pub strategy: &'static str,
    /// Σ|t_k| / |Σ t_k| : the summation condition number (predicts lost digits).
    pub condition: f64,
}

#[derive(Clone, Debug)]
pub struct Pfq {
    pub a: Vec<C>,
    pub b: Vec<C>,
    pub degree_hint: Option<usize>,
    pub radius_hint: f64,
}

impl Pfq {
    pub fn new(a: &[C], b: &[C]) -> Self {
        let (p, q) = (a.len(), b.len());
        let degree_hint = termination_degree(a);
        // convergence radius of ₚF_q: ∞ if p ≤ q (or the series terminates), 1 if
        // p = q+1, 0 if p > q+1. Merging the first two branches is what clippy flagged.
        let radius_hint = if degree_hint.is_some() || p <= q {
            f64::INFINITY
        } else if p == q + 1 {
            1.0
        } else {
            0.0
        };
        Pfq {
            a: a.to_vec(),
            b: b.to_vec(),
            degree_hint,
            radius_hint,
        }
    }

    pub fn degree(&self) -> Option<usize> {
        self.degree_hint.or_else(|| termination_degree(&self.a))
    }

    /// Direct summation of the defining series. Returns NaN value if it cannot converge.
    pub fn eval_eps(&self, z: C, eps: f64, max_terms: usize) -> Eval {
        let deg = self.degree();
        let mut term = cr(1.0);
        let mut sum = cr(1.0);
        let mut abs_sum = 1.0f64;
        let mut small = 0usize;
        let mut k = 0usize;
        let mut terms;
        loop {
            if let Some(d) = deg
                && k >= d
            {
                terms = k;
                break;
            }
            let r = term_ratio(&self.a, &self.b, z, k);
            if !r.is_finite() {
                return Eval {
                    value: C::new(f64::NAN, f64::NAN),
                    terms: k,
                    strategy: "series(pole)",
                    condition: f64::INFINITY,
                };
            }
            term *= r;
            sum += term;
            abs_sum += term.norm();
            k += 1;
            terms = k;
            if !sum.is_finite() || !term.is_finite() {
                return Eval {
                    value: C::new(f64::NAN, f64::NAN),
                    terms: k,
                    strategy: "series(overflow)",
                    condition: f64::INFINITY,
                };
            }
            if term.norm() <= eps * sum.norm() {
                small += 1;
                if small >= 2 {
                    break;
                }
            } else {
                small = 0;
            }
            if k >= max_terms {
                return Eval {
                    value: sum,
                    terms: k,
                    strategy: "series(truncated)",
                    condition: abs_sum / sum.norm().max(1e-300),
                };
            }
        }
        Eval {
            value: sum,
            terms,
            strategy: "series",
            condition: abs_sum / sum.norm().max(1e-300),
        }
    }

    pub fn eval(&self, z: C) -> Eval {
        self.eval_eps(z, 2e-16, 200_000)
    }

    /// s = Σb − Σa — the exponent governing convergence at z = 1.
    pub fn exponent_at_one(&self) -> f64 {
        self.b.iter().map(|x| x.re).sum::<f64>() - self.a.iter().map(|x| x.re).sum::<f64>()
    }

    /// Evaluate at z = 1 without being told s. Terminating cases are summed exactly
    /// (Richardson would be a no-op — and with s = 0 its elimination factor degenerates
    /// to 0/0). Non-terminating cases need s > 0; otherwise this returns NaN.
    pub fn eval_at_one_auto(&self) -> Eval {
        if self.degree().is_some() {
            let mut e = self.eval_eps(cr(1.0), 2e-16, 200_000);
            e.strategy = "series(terminating, exact at z=1)";
            return e;
        }
        let s = self.exponent_at_one();
        if s <= 0.0 {
            let mut e = self.eval_eps(cr(1.0), 2e-16, 200_000);
            e.strategy = "series(1, no acceleration: s<=0)";
            return e;
        }
        self.eval_at_one(s)
    }

    /// p = q+1 series at z = 1 converges like n^{-s}, s = Σb − Σa. Tail-accelerated by
    /// Richardson extrapolation in 1/N (the derived algorithm A6).
    pub fn eval_at_one(&self, s_expected: f64) -> Eval {
        let mut acc = cr(1.0); // the k = 0 term
        let mut term = cr(1.0);
        let mut abs_sum = 1.0;
        let mut prev: Vec<(usize, C)> = Vec::new();
        let checkpoints = [64usize, 128, 256, 512, 1024, 2048, 4096, 8192, 16384];
        let mut k = 0usize;
        let mut ci = 0usize;
        while ci < checkpoints.len() {
            while k < checkpoints[ci] {
                term *= term_ratio(&self.a, &self.b, cr(1.0), k);
                acc += term;
                abs_sum += term.norm();
                k += 1;
            }
            prev.push((k, acc));
            ci += 1;
        }
        // Richardson: S(N) = S - C N^{-s} (1 + O(1/N)); eliminate the leading tail term.
        let s = s_expected;
        let mut table: Vec<C> = prev.iter().map(|(_, v)| *v).collect();
        let mut ns: Vec<f64> = prev.iter().map(|(n, _)| *n as f64).collect();
        let mut round = 0.0;
        while table.len() > 1 {
            let mut next = Vec::new();
            let mut nn = Vec::new();
            for i in 0..table.len() - 1 {
                // after eliminating N^{-s-j}, the next tail term is N^{-s-j-1}
                let f = (ns[i] / ns[i + 1]).powf(s + round);
                // f → 1 would make the elimination 0/0; skip that level instead.
                next.push(if (1.0 - f).abs() < 1e-12 {
                    table[i + 1]
                } else {
                    (table[i + 1] - cr(f) * table[i]) / cr(1.0 - f)
                });
                nn.push(ns[i + 1]);
            }
            table = next;
            ns = nn;
            round += 1.0;
        }
        Eval {
            value: table[0],
            terms: k,
            strategy: "series(1)+Richardson",
            condition: abs_sum / table[0].norm().max(1e-300),
        }
    }
}

/// `hg![a, b; c; z]` – Gauss function by direct series (no continuation).
#[macro_export]
macro_rules! hg_series {
    ($a:expr, $b:expr; $c:expr; $z:expr) => {{
        let s = $crate::series::Pfq::new(
            &[$crate::cx::IntoC::into_c($a), $crate::cx::IntoC::into_c($b)],
            &[$crate::cx::IntoC::into_c($c)],
        );
        s.eval($crate::cx::IntoC::into_c($z))
    }};
}

#[cfg(test)]
mod tests {
    #[test]
    fn dynamic_macro_parameters_recompute_termination_and_radius() {
        let a = -2i32;
        let dynamic = crate::pfq![a, 0.5; 1;];
        let constant = crate::pfq![-2, 0.5; 1;];
        assert_eq!(dynamic.degree_hint, Some(2));
        assert_eq!(dynamic.degree_hint, constant.degree_hint);
        assert!(dynamic.radius_hint.is_infinite());
        assert_eq!(dynamic.radius_hint, constant.radius_hint);
        assert_eq!(
            dynamic.eval(crate::cx::cr(0.3)).value,
            constant.eval(crate::cx::cr(0.3)).value
        );
    }
}
