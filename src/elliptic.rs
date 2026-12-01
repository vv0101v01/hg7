//! Elliptic integrals, their Legendre relation and the AGM.
//!
//! `K(m) = (π/2) ₂F₁(1/2, 1/2; 1; m)`, `E(m) = (π/2) ₂F₁(−1/2, 1/2; 1; m)`,
//! and the *descending* AGM gives K with quadratically many correct digits, which is why
//! the period of the mirror curve is cheap to evaluate even at the conifold.

use crate::cx::{C, cr};

/// Complete elliptic integral of the first kind, hypergeometric route.
pub fn ellip_k(m: f64) -> C {
    let _ = &m;
    crate::gauss::f2f1(cr(0.5), cr(0.5), cr(1.0), cr(m)) * cr(std::f64::consts::FRAC_PI_2)
}

/// Complete elliptic integral of the second kind.
pub fn ellip_e(m: f64) -> C {
    crate::gauss::f2f1(cr(-0.5), cr(0.5), cr(1.0), cr(m)) * cr(std::f64::consts::FRAC_PI_2)
}

/// Descending AGM: `a₀=1, b₀=√(1−m)`, `a←(a+b)/2, b←√(ab)`, `K = π/(2 a_∞)`.
/// Returns the value and the iteration count.
pub fn agm_k(m: f64) -> (f64, usize) {
    let (mut a, mut b) = (1.0f64, (1.0 - m).max(0.0).sqrt());
    let mut iters = 0;
    while (a - b).abs() > 2.0 * f64::EPSILON * a && iters < 60 {
        let t = 0.5 * (a + b);
        b = (a * b).sqrt();
        a = t;
        iters += 1;
    }
    (std::f64::consts::FRAC_PI_2 / a, iters)
}

/// `agm(1, √2)` converges to `Γ(1/4)²/(4π^{3/2})` — the quartic Γ value behind `K(1/2)`.
pub fn agm_one_sqrt2() -> f64 {
    let (mut a, mut b) = (1.0f64, 2.0f64.sqrt());
    for _ in 0..40 {
        let t = 0.5 * (a + b);
        b = (a * b).sqrt();
        a = t;
    }
    a
}

/// Landen (quadratic) transformation in AGM form: `K(m) = 2/(1+√(1−m)) · K(m')`
/// with `m' = ((1−√(1−m))/(1+√(1−m)))²`. Puts `m = −1` onto the convergent branch.
pub fn landen_k(m: f64) -> C {
    let s = (1.0 - m).max(0.0).sqrt();
    let mp = ((1.0 - s) / (1.0 + s)).powi(2);
    ellip_k(mp) * cr(2.0 / (1.0 + s))
}

/// Legendre's relation `K(m) E(1−m) + K(1−m) E(m) − K(m) K(1−m) = π/2`.
///
/// Both `E` and `K′` are subtracting numbers of size ≈ 1.5, so the identity is only
/// accurate to the *absolute* level of the Γ-chain rounding, ~5e-15 — not relatively.
pub fn legendre_relation(m: f64) -> C {
    let k = ellip_k(m);
    let e = ellip_e(m);
    let km = ellip_k(1.0 - m);
    let em = ellip_e(1.0 - m);
    k * em + km * e - k * km
}

/// The Jacobian nome `q = exp(−π K(1−m)/K(m))`, the bridge from elliptic to q-world.
pub fn nome(m: f64) -> f64 {
    let r = ellip_k(1.0 - m) / ellip_k(m);
    (-std::f64::consts::PI * r.re).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn agm_beats_series_and_legendre_holds() {
        for m in [0.1, 0.5, 0.9, 0.99] {
            let (k, iters) = agm_k(m);
            let exact = ellip_k(m).re;
            assert!((k - exact).abs() / exact < 1e-14, "m={m}, iters={iters}");
            let l = legendre_relation(m);
            assert!(
                (l.re - std::f64::consts::FRAC_PI_2).abs() < 1e-13,
                "m={m}: {}",
                l.re
            );
        }
    }
}
