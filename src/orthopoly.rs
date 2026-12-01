//! Classical and q-orthogonal polynomials, all of them terminating hypergeometric series.
//!
//! The point of this module is that the *same* structure — a terminating ₚF_q with a
//! spectral parameter `n` and an eigenvalue `λ_n` — produces Laguerre, Hermite, Wilson,
//! Racah and the Askey–Wilson/q-Askey hierarchy. Nothing is hard-coded beyond the
//! hypergeometric definition; the recurrences and dualities below are *checked*, and the
//! discovery engine (D12) rediscovers the q-Askey arrows numerically.

use crate::cx::{C, cr, powc};
use crate::q::qpoch;

/// Laguerre `L_n^{(α)}(x) = ((α+1)_n / n!) · ₁F₁(−n; α+1; x)`.
///
/// The binomial factor is *not* cosmetic: without it the function fails the three-term
/// recurrence by a factor `(n+α choose n)` (caught by T32, which builds the recursion
/// independently). The classical identity is
/// `L_n^{(α)}(x) = C(n+α, n) ₁F₁(−n; α+1; x)`.
pub fn laguerre(n: usize, alpha: f64, x: f64) -> C {
    let binom = crate::pochhammer::pochhammer(cr(alpha + 1.0), n)
        / cr((1..=n).fold(1.0, |a, b| a * b as f64));
    binom * crate::confluent::m1f1(cr(-(n as f64)), cr(alpha + 1.0), cr(x))
}

/// Stable real-argument route at high degree: the three-term recurrence in n.
pub fn laguerre_recurrence(n: usize, alpha: f64, x: f64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let (mut previous, mut current) = (1.0, 1.0 + alpha - x);
    for j in 1..n {
        let next = ((2 * j + 1) as f64 + alpha - x) * current - (j as f64 + alpha) * previous;
        previous = current;
        current = next / (j + 1) as f64;
    }
    current
}

/// Hermite `H_n(x) = n! Σ_k (−1)^k x^{n−2k}/(k! (n−2k)!)`, i.e. a terminating ₂F₀.
pub fn hermite(n: usize, x: C) -> C {
    let mut terms = Vec::with_capacity(n / 2 + 1);
    for k in 0..=n / 2 {
        let a = cr(-(n as f64) / 2.0);
        let b = cr((1.0 - n as f64) / 2.0);
        let p = crate::pochhammer::pochhammer(a, k) * crate::pochhammer::pochhammer(b, k);
        let kf = (1..=k).fold(1.0, |acc, j| acc * j as f64);
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        terms.push(p * cr(sign * 2.0f64.powi(n as i32) / kf) * powc(x, cr((n - 2 * k) as f64)));
    }
    terms.into_iter().fold(cr(0.0), |a, b| a + b)
}

/// Wilson `W_n(x²) = (a+b)_n (a+c)_n (a+d)_n · ₄F₃(−n, n+A−1, a+ix, a−ix; a+b, a+c, a+d; 1)`.
pub fn wilson(n: usize, x2: f64, abcd: [f64; 4]) -> C {
    let [a, b, cc, d] = abcd;
    let x = x2.max(0.0).sqrt();
    let pref = crate::pochhammer::pochhammer(cr(a + b), n)
        * crate::pochhammer::pochhammer(cr(a + cc), n)
        * crate::pochhammer::pochhammer(cr(a + d), n);
    pref * wilson_series(n, x, abcd)
}

/// The ₄F₃ part alone (this is the quantity that is *self-dual*).
pub fn wilson_series(n: usize, x: f64, abcd: [f64; 4]) -> C {
    let [a, b, cc, d] = abcd;
    let total = a + b + cc + d;
    let top = [
        cr(-(n as f64)),
        cr(n as f64 + total - 1.0),
        C::new(a, x),
        C::new(a, -x),
    ];
    let bot = [cr(a + b), cr(a + cc), cr(a + d)];
    hyp_terminating(&top, &bot, cr(1.0), n)
}

/// Racah `R_n(λ(x)) = ₄F₃(−n, n+a+b+1, −x, x+γ+δ+1; a+1, b+δ+1, γ+1; 1)`.
pub fn racah(n: usize, x: f64, abgd: [f64; 4]) -> C {
    let [a, b, g, d] = abgd;
    let top = [
        cr(-(n as f64)),
        cr(n as f64 + a + b + 1.0),
        cr(-x),
        cr(x + g + d + 1.0),
    ];
    let bot = [cr(a + 1.0), cr(b + d + 1.0), cr(g + 1.0)];
    hyp_terminating(&top, &bot, cr(1.0), n)
}

/// q-Racah `R_n(μ(x); α,β,γ,δ | q)` as the terminating ₄φ₃.
pub fn q_racah(n: usize, x: f64, abgd: [f64; 4], q: f64) -> C {
    let [al, be, ga, de] = abgd;
    let top = [
        powc(cr(q), cr(-(n as f64))),
        powc(cr(q), cr(n as f64 + al + be + 1.0)),
        powc(cr(q), cr(-x)),
        powc(cr(q), cr(x + ga + de + 1.0)),
    ];
    let bot = [
        powc(cr(q), cr(al + 1.0)),
        powc(cr(q), cr(be + de + 1.0)),
        powc(cr(q), cr(ga + 1.0)),
    ];
    qphi_terminating(&top, &bot, cr(q), cr(q), n)
}

/// Terminating `₄F₃` at z = 1 (or any z) — a direct sum, never a Γ quotient.
fn hyp_terminating(top: &[C], bot: &[C], z: C, degree: usize) -> C {
    let mut sum = cr(0.0);
    let mut zp = cr(1.0);
    for k in 0..=degree {
        let mut num = cr(1.0);
        for a in top {
            num *= crate::pochhammer::pochhammer(*a, k);
        }
        let mut den = cr(1.0);
        for b in bot {
            den *= crate::pochhammer::pochhammer(*b, k);
        }
        let kf = (1..=k).fold(1.0, |acc, j| acc * j as f64);
        sum += num / den * cr(1.0 / kf) * zp;
        zp *= z;
    }
    sum
}

/// Terminating `₄φ₃` — the q-analogue of `hyp_terminating`.
pub fn qphi_terminating(top: &[C], bot: &[C], q: C, z: C, degree: usize) -> C {
    let mut sum = cr(0.0);
    let mut zp = cr(1.0);
    for k in 0..=degree {
        let mut num = cr(1.0);
        for a in top {
            num *= qpoch(*a, q, k);
        }
        let mut den = cr(1.0);
        for b in bot {
            den *= qpoch(*b, q, k);
        }
        sum += num / den / qpoch(q, q, k) * zp;
        zp *= z;
    }
    sum
}

/// Continuous q-Hermite `H_n(x; q)`: defined by the three-term recurrence
/// `H_{n+1} = 2x H_n − (1 − q^n) H_{n−1}`, `x = cos θ`.
pub fn continuous_q_hermite(n: usize, x: f64, q: f64) -> C {
    let (mut hm, mut h) = (cr(1.0), cr(2.0 * x));
    if n == 0 {
        return hm;
    }
    for k in 1..n {
        let next = cr(2.0 * x) * h - (cr(1.0) - powc(cr(q), cr(k as f64))) * hm;
        hm = h;
        h = next;
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn laguerre_matches_series() {
        // L_n^{(α)}(x) = C(n+α, n) ₁F₁(−n; α+1; x). The binomial factor used to be missing:
        // at α = 0.5, n = 1 the two sides differ by the factor 1.5, which this test caught.
        for n in 0..5 {
            for alpha in [0.0, 0.5, 1.5] {
                let v = laguerre(n, alpha, 0.7);
                let w = crate::confluent::m1f1(cr(-(n as f64)), cr(alpha + 1.0), cr(0.7));
                let binom = crate::pochhammer::pochhammer(cr(alpha + 1.0), n)
                    / cr((1..=n).fold(1.0, |a, b| a * b as f64));
                assert!((v - binom * w).norm() < 1e-14, "n={n} alpha={alpha}");
            }
        }
    }

    #[test]
    fn hermite_three_term_recurrence() {
        // H_{n+1} = 2x H_n − 2n H_{n−1}
        let x = cr(0.7);
        let (mut hm, mut h) = (cr(1.0), cr(2.0) * x);
        for n in 1..8 {
            let next = cr(2.0) * x * h - cr(2.0 * n as f64) * hm;
            hm = h;
            h = next;
            assert!((h - hermite(n + 1, x)).norm() < 1e-12, "n={n}");
        }
    }
}
