//! Pochhammer symbol (rising factorial) and its ratios.
//!
//! `(a)_n = a(a+1)...(a+n-1) = Γ(a+n)/Γ(a)`.
//!
//! Two regimes, one invariant: for `Re a > 0` every factor lies in the right half plane, so
//! `Σ Log(a+k)` is the analytic continuation of `log (a)_n` and the Γ-difference formula is
//! exact *including the branch*. For `Re a ≤ 0` we peel off the finitely many left-half-plane
//! factors first (the "shift lemma"), which is also what makes negative-integer parameters
//! terminate instead of hitting a pole.

use crate::cx::{C, cr};
use crate::gamma::log_gamma;

/// Rising factorial. `n` is a non-negative integer.
pub fn pochhammer(a: C, n: usize) -> C {
    if n == 0 {
        return cr(1.0);
    }
    // how many factors must be taken explicitly to reach Re > 0
    let k0 = if a.re > 0.0 {
        0usize
    } else {
        (1.0 - a.re).ceil() as usize
    };
    if n <= k0 || n <= 40 {
        let mut p = cr(1.0);
        for k in 0..n {
            p *= a + cr(k as f64);
        }
        return p;
    }
    let mut head = cr(1.0);
    for k in 0..k0 {
        head *= a + cr(k as f64);
    }
    let a0 = a + cr(k0 as f64);
    let lg = log_gamma(a + cr(n as f64)) - log_gamma(a0);
    if lg.re > 700.0 {
        return C::new(f64::INFINITY, 0.0);
    }
    head * lg.exp()
}

/// Term ratio of a pFq series: t_{k+1}/t_k = z (a1+k)...(ap+k) / ((b1+k)...(bq+k)(k+1)).
#[inline]
pub fn term_ratio(a: &[C], b: &[C], z: C, k: usize) -> C {
    let kk = cr(k as f64);
    let mut num = z;
    for ai in a {
        num *= *ai + kk;
    }
    let mut den = kk + cr(1.0);
    for bi in b {
        den *= *bi + kk;
    }
    num / den
}

/// The degree of a terminating series: some numerator parameter is a non-positive integer.
pub fn termination_degree(a: &[C]) -> Option<usize> {
    let mut best: Option<usize> = None;
    for ai in a {
        if ai.im.abs() < 1e-14 && ai.re <= 0.0 && (ai.re - ai.re.round()).abs() < 1e-14 {
            let d = (-ai.re).round() as usize;
            best = Some(best.map_or(d, |b: usize| b.min(d)));
        }
    }
    best
}

/// `pochhammer![(a, n)]` and `pochhammer![a; n]` – declarative sugar over the function.
#[macro_export]
macro_rules! pochhammer {
    ($a:expr, $n:expr) => {
        $crate::pochhammer::pochhammer($crate::cx::IntoC::into_c($a), $n)
    };
}

/// `gamma_quotient![a, b => c, d]` builds Γ(a)Γ(b)/(Γ(c)Γ(d)) in log space.
#[macro_export]
macro_rules! gamma_quotient {
    ($($num:expr),* => $($den:expr),*) => {
        $crate::gamma::gamma_quotient(
            &[$($crate::cx::IntoC::into_c($num)),*],
            &[$($crate::cx::IntoC::into_c($den)),*],
        )
    };
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cx::rel_err;
    use crate::gamma::gamma_ratio;

    #[test]
    fn pochhammer_matches_gamma_ratio() {
        for a in [
            cr(0.3),
            cr(2.7),
            cr(-3.4),
            C::new(0.4, 1.3),
            C::new(-2.2, 0.7),
        ] {
            for n in [1usize, 5, 39, 40, 41, 120] {
                let p = pochhammer(a, n);
                let g = gamma_ratio(a + cr(n as f64), a);
                assert!(rel_err(p, g) < 2e-12, "a={a} n={n}: {p} vs {g}");
            }
        }
    }

    #[test]
    fn terminating() {
        assert_eq!(termination_degree(&[cr(-4.0), cr(0.7)]), Some(4));
        assert_eq!(pochhammer(cr(-4.0), 5), cr(0.0));
    }
}
