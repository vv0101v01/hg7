//! q-calculus: the q-Pochhammer symbol, the q-binomial, basic hypergeometric series,
//! Rogers–Szegő polynomials and the Rogers–Ramanujan identities.
//!
//! This is the q-analogue of `pochhammer` + `series`: the ratio of consecutive terms of a
//! basic hypergeometric series is a *rational function of q^k*, so once `q^k` replaces `k`
//! the same term-ratio driver powers everything. Products are used throughout instead of
//! Γ quotients, so nothing blows up at roots of unity.

use crate::cx::{C, cr};

/// `(a; q)_n = ∏_{j<n} (1 − a q^j)`.
pub fn qpoch(a: C, q: C, n: usize) -> C {
    let mut acc = cr(1.0);
    let mut qj = cr(1.0);
    for _ in 0..n {
        acc *= cr(1.0) - a * qj;
        qj *= q;
    }
    acc
}

/// `(a; q)_∞ = ∏_{j≥0} (1 − a q^j)` for |q| < 1.
///
/// Stops using the geometric tail scale `|a q^j|/(1−|q|)`; this is a numerical
/// heuristic, not a rigorous bound on the *relative* error near a zero of the product.
/// Invalid `q` returns NaN rather than a silently truncated product.
pub fn qpoch_inf(a: C, q: C) -> C {
    let qabs = q.norm();
    if !qabs.is_finite() || qabs >= 1.0 || !a.is_finite() {
        return C::new(f64::NAN, f64::NAN);
    }
    let mut acc = cr(1.0);
    let mut qj = cr(1.0);
    let stop = 1e-15 * (1.0 - qabs).max(1e-6);
    for _ in 0..20_000 {
        let term = a * qj;
        if term.norm() < stop {
            return acc;
        }
        acc *= cr(1.0) - term;
        qj *= q;
    }
    C::new(f64::NAN, f64::NAN)
}

/// Gauss q-binomial `[n choose k]_q = (q;q)_n / ((q;q)_k (q;q)_{n−k})`.
pub fn qbinom(n: usize, k: usize, q: C) -> C {
    if k > n {
        return cr(0.0);
    }
    qpoch(q, q, n) / (qpoch(q, q, k) * qpoch(q, q, n - k))
}

/// The same series written as an explicit finite sum.
///
/// The discovery engine uses this form on purpose: an incremental ratio update that is
/// wrong in a subtle way is otherwise indistinguishable from a right answer, whereas a
/// direct product of q-Pochhammers fails loudly.
pub fn bphi2_sum(a: C, b: C, c: C, q: C, z: C, n: usize) -> C {
    let mut sum = cr(0.0);
    let mut zp = cr(1.0);
    for k in 0..=n {
        sum += qpoch(a, q, k) * qpoch(b, q, k) / (qpoch(c, q, k) * qpoch(q, q, k)) * zp;
        zp *= z;
    }
    sum
}

/// Gauss's q-analogue: `₂φ₁(a, b; c; q, c/(ab)) = (c/a;q)_∞(c/b;q)_∞ / ((c;q)_∞(c/(ab);q)_∞)`.
pub fn q_gauss_series(a: C, b: C, c: C, q: C) -> C {
    bphi2_sum(a, b, c, q, c / (a * b), 200)
}

pub fn q_gauss_product(a: C, b: C, c: C, q: C) -> C {
    qpoch_inf(c / a, q) * qpoch_inf(c / b, q) / (qpoch_inf(c, q) * qpoch_inf(c / (a * b), q))
}

/// Rogers–Szegő polynomial `H_n(y; q) = Σ_k [n choose k]_q y^k`.
pub fn rogers_szego(n: usize, y: C, q: C) -> C {
    let mut sum = cr(0.0);
    let mut yp = cr(1.0);
    for k in 0..=n {
        sum += qbinom(n, k, q) * yp;
        yp *= y;
    }
    sum
}

/// Sum side of the first Rogers–Ramanujan identity: `1 + Σ_{k≥1} q^{k²}/(q;q)_k`.
///
/// `(q;q)_k` is built as a *product* `∏_{j=1}^{k}(1−q^j)`; the incremental form
/// `(q;q)_k = (q;q)_{k−1}·(1−q^k)` is equivalent only when the loop counter and the
/// exponent stay in step. An off-by-one there shifts the whole series by `q²` — the
/// failure that first made this sum disagree with the product side by 60 %.
pub fn rogers_ramanujan_sum(q: C) -> C {
    if !q.is_finite() || q.norm() >= 1.0 {
        return C::new(f64::NAN, f64::NAN);
    }
    let mut sum = cr(1.0);
    let mut qk2 = q; // q^{k²} for k = 1
    let mut qpow = q; // q^k
    for k in 1..600usize {
        let mut qq = cr(1.0); // (q; q)_k
        let mut qj = q;
        for _ in 1..=k {
            qq *= cr(1.0) - qj;
            qj *= q;
        }
        if qq.norm() < 1e-300 {
            break;
        }
        let t = qk2 / qq;
        sum += t;
        if t.norm() < 1e-34 * sum.norm() {
            break;
        }
        // q^{(k+1)²} = q^{k²} · q^{2k+1}
        qk2 *= qpow * qpow * q;
        qpow *= q;
    }
    sum
}

/// First Rogers–Ramanujan product: `1 / ((q; q⁵)_∞ (q⁴; q⁵)_∞)`.
///
/// The exponents are 1,6,11,… and 4,9,14,… (residues ±1 mod 5), not
/// 1,6,11,… and 1,5,9,… . This correction is checked against the *sum* in T38.
pub fn rogers_ramanujan_product(q: C) -> C {
    if !q.is_finite() || q.norm() >= 1.0 {
        return C::new(f64::NAN, f64::NAN);
    }
    let q5 = q.powu(5);
    cr(1.0) / (qpoch_inf(q, q5) * qpoch_inf(q.powu(4), q5))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cx::powc;

    #[test]
    fn qbinom_tends_to_binomial() {
        let n = 5;
        for k in 0..=n {
            let got = qbinom(n, k, cr(0.999999999999)).re;
            let want = (1..=k).fold(1.0, |a, j| a * (n + 1 - j) as f64 / j as f64);
            assert!((got - want).abs() < 1e-8, "k={k}: {got} vs {want}");
        }
    }

    #[test]
    fn rogers_szego_recurrence() {
        // H_{n+1}(y) = (1+y) H_n(y) − (1 − q^n) y H_{n−1}(y)
        let (q, y) = (cr(0.7), cr(0.3));
        let (mut hm, mut h) = (cr(1.0), rogers_szego(1, y, q));
        for n in 1..8 {
            let next = (cr(1.0) + y) * h - (cr(1.0) - powc(q, cr(n as f64))) * y * hm;
            hm = h;
            h = next;
            assert!((h - rogers_szego(n + 1, y, q)).norm() < 1e-13, "n={n}");
        }
    }
}
