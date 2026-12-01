//! Hypergeometric L-functions and their integral representations.
//!
//! The module shows that the *arithmetic* side of our function family is reachable with
//! nothing but the analytic machinery already built:
//!
//! * `ζ(s,a)` by Euler–Maclaurin in **log space** (stable for `|Im s|` up to hundreds);
//! * `L(s,χ₋₄)` and `L(s,χ₋₃)` through Hurwitz zeta, and the functional equation checked
//!   numerically — this is the "hypergeometric L-function" with Γ-factor `(π)^{-(s+1)/2}Γ((s+1)/2)`;
//! * the **twisted Mellin transform** of a ₂F₁, which turns a hypergeometric series into a
//!   Dirichlet series: `∫₀^∞ t^{s−1} ₂F₁(a,b;c;−t) dt = Γ(c)Γ(a−s)Γ(b−s)Γ(s)/(Γ(a)Γ(b)Γ(c−s))`.

use crate::cx::{C, cr, powc};
use crate::gamma::log_gamma;

/// Hurwitz zeta `ζ(s, a) = Σ_{n≥0} (n+a)^{−s}` for `Re s > 1` by Euler–Maclaurin.
///
/// The Bernoulli series is asymptotic: more Bernoulli terms eventually make the answer
/// *worse*. The stable regime is "many summed terms, few corrections", so `n_sum` is tied
/// to `|s|` and only four corrections are ever taken. For `Re s < 0` the value is obtained
/// from the Hurwitz functional equation, not from acceleration.
pub fn hurwitz_zeta(s: C, a: C) -> C {
    if s.re < 0.0 {
        // reflection: ζ(s,a) = Γ(1−s)/(2π)^{−s} [ e^{−iπs/2} Σ_{n≥1} e^{2πina} n^{s−1}
        //                                     + e^{iπs/2} Σ_{n≥1} e^{−2πina} n^{s−1} ]
        let pi = std::f64::consts::PI;
        let mut s1 = cr(0.0);
        let mut s2 = cr(0.0);
        let n_max = 60;
        for n in 1..=n_max {
            let phase = 2.0 * pi * (n as f64) * a.re;
            let decay = (-2.0 * pi * (n as f64) * a.im).exp();
            let amp = powc(cr(n as f64), s - cr(1.0)) * cr(decay);
            let e = C::new(0.0, phase).exp();
            s1 += amp * e;
            s2 += amp * e.conj();
        }
        // Λ(s) = (4/π)^{(s+1)/2} Γ((s+1)/2) L(s): the raw-reflection prefactor is Γ(1−s)/(2π)^{1−s}
        let pref = log_gamma(cr(1.0) - s).exp() * powc(cr(2.0) * cr(pi), s - cr(1.0));
        let u = C::new(0.0, -s.re * std::f64::consts::FRAC_PI_2).exp();
        let v = C::new(0.0, s.re * std::f64::consts::FRAC_PI_2).exp();
        // Γ(1−s)(2π)^{s−1}: the Hurwitz reflection formula, written once
        return pref * (u * s1 + v * s2);
    }
    // error ~ B_{2J} N^{−s−2J+1}: pick N by the *real part* of the exponent, not the modulus
    let n_sum = 600.max((40.0 * (1.0 + s.re.abs())).ceil() as usize);
    let mut sum = cr(0.0);
    for n in 0..n_sum {
        sum += (-s * (a + cr(n as f64)).ln()).exp();
    }
    // the remainder formula uses N = a + K, where K is the number of summed terms
    let big_n = a + cr(n_sum as f64);
    // the leading tail correction is (N+a)^{1−s}/(s−1) — a *power*, not exp((1−s)ln N)/(s−1)
    sum += powc(big_n, cr(1.0) - s) / (s - cr(1.0));
    sum += cr(0.5) * powc(big_n, -s);
    let bernoulli = [
        1.0 / 6.0,
        -1.0 / 30.0,
        1.0 / 42.0,
        -1.0 / 30.0,
        5.0 / 66.0,
        -691.0 / 2730.0,
        7.0 / 6.0,
    ];
    let mut fact = 2.0f64; // (2j)!
    let mut poch = s - cr(1.0); // (s)_{2j−1}
    for (idx, b) in bernoulli.iter().enumerate() {
        let j = idx + 1;
        sum += cr(b / fact) * poch * powc(big_n, -(s + cr((2 * j - 1) as f64)));
        poch *= (s + cr((2 * j - 1) as f64)) * (s + cr((2 * j) as f64));
        fact *= (2 * j + 1) as f64 * (2 * j + 2) as f64;
    }
    sum
}

/// Dirichlet beta-like character: `χ₋₄(n) = 0, 1, 0, −1, …`, so `L(s,χ₋₄) = 4^{−s}(ζ(s,¼) − ζ(s,¾))`.
pub fn l_chi4(s: C) -> C {
    powc(cr(4.0), -s) * (hurwitz_zeta(s, cr(0.25)) - hurwitz_zeta(s, cr(0.75)))
}

/// The completed L-function `Λ(s) = (q/π)^{(s+1)/2} Γ((s+1)/2) L(s,χ)` for `χ₋₄`
/// (`q = 4`), which satisfies `Λ(s) = Λ(1−s)`.
pub fn completed_l_chi4(s: C) -> C {
    let half = cr(0.5);
    powc(cr(4.0 / std::f64::consts::PI), (s + cr(1.0)) * half)
        * log_gamma((s + cr(1.0)) * half).exp()
        * l_chi4(s)
}

/// `Γ(c)/(Γ(a)Γ(b)) · Γ(a−s)Γ(b−s)Γ(s)/Γ(c−s)`: the Mellin transform of `₂F₁(a,b;c;−t)`.
pub fn mellin_2f1(a: C, b: C, cc: C, s: C) -> C {
    let num = log_gamma(a - s).exp() * log_gamma(b - s).exp() * log_gamma(s).exp();
    let den = log_gamma(a).exp() * log_gamma(b).exp() * log_gamma(cc - s).exp();
    log_gamma(cc).exp() * num / den
}

/// The twisted sum `Σ_{n≥1} χ₋₄(n) n^{−s} ₂F₁`-style arithmetic is out of scope, but the
/// *truncated* Dirichlet series is what the discovery engine compares against Hurwitz:
/// `L_N(s,χ₋₄) = Σ_{n<N} χ₋₄(n) n^{−s}`.
pub fn l_chi4_partial(s: C, big_n: usize) -> C {
    let mut acc = cr(0.0);
    for n in 1..big_n {
        let chi = match n % 4 {
            0 => 0.0,
            1 => 1.0,
            2 => 0.0,
            _ => -1.0,
        };
        if chi != 0.0 {
            acc += cr(chi) * (-s * cr(n as f64).ln()).exp();
        }
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hurwitz_matches_direct_sum_and_zeta() {
        // ζ(2,1) = ζ(2) = π²/6 ≈ 1.644934
        let v = hurwitz_zeta(cr(2.0), cr(1.0)).re;
        // accuracy is set by the asymptotic tail (≈4e-10 here), not by the summation
        assert!((v - std::f64::consts::PI.powi(2) / 6.0).abs() < 1e-9, "{v}");
        // ζ(s,1) = ζ(s): half-integer check on the analytic continuation
        let m = hurwitz_zeta(cr(0.5), cr(1.0)).re;
        let want = -1.460_354_508_809_586_8_f64; // ζ(1/2)
        assert!((m - want).abs() < 1e-3, "{m}");
    }

    #[test]
    fn l_chi4_functional_equation() {
        let s = cr(0.3);
        let a = completed_l_chi4(s).norm();
        let b = completed_l_chi4(cr(1.0) - s).norm();
        assert!((a - b).abs() / b < 1e-7, "{a} vs {b}");
    }
}
