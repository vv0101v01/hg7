//! Confluent family: Kummer M = 1F1, Tricomi U, 0F1, and the Bessel bridge.
//!
//! Confluence is the limit 2F1(a,b;c;z/b) → 1F1(a;c;z) as b → ∞: one regular singular point
//! is pushed to infinity and merges with the one already there. Everything below is the
//! same `Pfq` recurrence; only the *transformation group* changes (z → -z with e^z instead
//! of the S3 of Möbius maps).

use crate::cx::{C, cr, powc};
use crate::gamma::gamma_quotient;
use crate::series::{Eval, Pfq};

pub fn m_series(a: C, b: C, z: C) -> Eval {
    Pfq::new(&[a], &[b]).eval(z)
}

/// Asymptotic expansion of M for large |z| (DLMF 13.2.41), optimal truncation.
fn m_asymptotic(a: C, b: C, z: C) -> Eval {
    let mut s1 = cr(1.0);
    let mut t1 = cr(1.0);
    let mut best1 = 1e30f64;
    for n in 0..120 {
        let nn = cr(n as f64);
        let r = (a + nn) * (a - b + cr(1.0) + nn) / (nn + cr(1.0)) * (-cr(1.0) / z);
        t1 *= r;
        if t1.norm() > best1 && n > 2 {
            break;
        }
        best1 = best1.min(t1.norm());
        s1 += t1;
    }
    let mut s2 = cr(1.0);
    let mut t2 = cr(1.0);
    let mut best2 = 1e30f64;
    for n in 0..120 {
        let nn = cr(n as f64);
        let r = (b - a + nn) * (cr(1.0) - a + nn) / (nn + cr(1.0)) / z;
        t2 *= r;
        if t2.norm() > best2 && n > 2 {
            break;
        }
        best2 = best2.min(t2.norm());
        s2 += t2;
    }
    let phase = if z.im >= 0.0 || z.re >= 0.0 {
        cr(1.0)
    } else {
        cr(-1.0)
    };
    let term1 = gamma_quotient(&[b], &[b - a])
        * (C::new(0.0, std::f64::consts::PI) * a * phase).exp()
        * powc(z, -a)
        * s1;
    let term2 = gamma_quotient(&[b], &[a]) * z.exp() * powc(z, a - b) * s2;
    Eval {
        value: term1 + term2,
        terms: 0,
        strategy: "1F1-asymptotic",
        condition: 1.0,
    }
}

/// Kummer's transformation: M(a,b,z) = e^z M(b-a,b,-z).
pub fn kummer_transform(a: C, b: C, z: C) -> Eval {
    let inner = eval_m(b - a, b, -z);
    Eval {
        value: z.exp() * inner.value,
        terms: inner.terms,
        strategy: "Kummer-transform",
        condition: inner.condition,
    }
}

pub fn eval_m(a: C, b: C, z: C) -> Eval {
    if z.re < 0.0 {
        return kummer_transform(a, b, z);
    }
    if z.norm() > 200.0 {
        return m_asymptotic(a, b, z);
    }
    m_series(a, b, z)
}

pub fn m1f1(a: C, b: C, z: C) -> C {
    eval_m(a, b, z).value
}

/// Tricomi U(a,b,z) = Γ(1-b)/Γ(a-b+1) M(a,b,z) + Γ(b-1)/Γ(a) z^{1-b} M(a-b+1,2-b,z), b ∉ Z.
pub fn u_tricomi(a: C, b: C, z: C) -> C {
    gamma_quotient(&[cr(1.0) - b], &[a - b + cr(1.0)]) * m1f1(a, b, z)
        + gamma_quotient(&[b - cr(1.0)], &[a])
            * powc(z, cr(1.0) - b)
            * m1f1(a - b + cr(1.0), cr(2.0) - b, z)
}

/// 0F1(;b;z) — the entire, "most confluent" member.
pub fn zero_f1(b: C, z: C) -> C {
    Pfq::new(&[], &[b]).eval(z).value
}

/// Bessel J via 0F1:  J_ν(x) = (x/2)^ν / Γ(ν+1) · 0F1(;ν+1; -x²/4).
pub fn bessel_j(nu: C, x: C) -> C {
    powc(x * cr(0.5), nu) / crate::gamma::gamma(nu + cr(1.0))
        * zero_f1(nu + cr(1.0), -x * x * cr(0.25))
}

/// Independent Bessel J by its own power series (used to certify the 0F1 bridge).
pub fn bessel_j_series(nu: f64, x: f64) -> f64 {
    let mut term = (x / 2.0).powf(nu) / crate::gamma::gamma(cr(nu + 1.0)).re;
    let mut sum = term;
    for k in 1..200 {
        term *= -(x * x / 4.0) / (k as f64 * (nu + k as f64));
        sum += term;
        if term.abs() < 1e-17 * sum.abs() {
            break;
        }
    }
    sum
}

/// Confluence test: 2F1(a, b; c; z/b) → 1F1(a; c; z).
pub fn confluence_error(a: C, c: C, z: C, big_b: f64) -> f64 {
    let b = cr(big_b);
    let lhs = crate::gauss::f2f1(a, b, c, z / b);
    let rhs = m1f1(a, c, z);
    crate::cx::rel_err(lhs, rhs)
}
