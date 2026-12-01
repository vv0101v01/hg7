//! Jacobi's triple product: exact finite Laurent-polynomial arithmetic and numerical limit.
//!
//! The finite identity is
//! `(−z;q)_N (−q/z;q)_N = Σ_{k=−N}^N z^k q^{k(k−1)/2} [2N choose N+k]_q`.
//! Product expansion and Gaussian-binomial recursion are implemented separately. Their
//! agreement for finitely many N is an exact regression check, **not** a proof for all N.
//! The general identity follows from the finite q-binomial theorem (Cauchy's argument);
//! for `|q|<1` the central Gaussian polynomial tends to `1/(q;q)_∞`.

use crate::cx::{C, cr};
use crate::q::qpoch_inf;
use std::collections::BTreeMap;

/// Coefficient of `z^k` is a polynomial in `q` in ascending degree.
pub type LaurentPoly = BTreeMap<i32, Vec<u128>>;

fn add_shifted(dst: &mut Vec<u128>, src: &[u128], shift: usize) -> Option<()> {
    let needed = src.len().checked_add(shift)?;
    dst.resize(dst.len().max(needed), 0);
    for (degree, &value) in src.iter().enumerate() {
        dst[degree + shift] = dst[degree + shift].checked_add(value)?;
    }
    Some(())
}

/// Compute `[n choose k]_q` from the q-Pascal recurrence, without floating point.
/// Returns `None` if a coefficient overflows `u128` or `n > 64`.
pub fn gaussian_binomial(n: usize, k: usize) -> Option<Vec<u128>> {
    if n > 64 {
        return None;
    }
    if k > n {
        return Some(vec![0]);
    }
    let mut row = vec![vec![1]];
    for size in 1..=n {
        let mut next = Vec::with_capacity(size + 1);
        for index in 0..=size {
            let mut polynomial = Vec::new();
            if index < size {
                add_shifted(&mut polynomial, &row[index], index)?;
            }
            if index > 0 {
                add_shifted(&mut polynomial, &row[index - 1], 0)?;
            }
            next.push(polynomial);
        }
        row = next;
    }
    row.get(k).cloned()
}

/// Expand the two finite products independently, multiplying each four-term factor.
/// Returns `None` if a coefficient overflows or `n > 32`.
pub fn finite_product(n: usize) -> Option<LaurentPoly> {
    if n > 32 {
        return None;
    }
    let mut terms = LaurentPoly::from([(0, vec![1])]);
    for j in 0..n {
        let mut next = LaurentPoly::new();
        // (1 + z q^j)(1 + z^{-1} q^{j+1})
        for (&power_z, polynomial) in &terms {
            for (power_q, &coefficient) in polynomial.iter().enumerate() {
                if coefficient == 0 {
                    continue;
                }
                for (dz, dq) in [(0, 0), (1, j), (-1, j + 1), (0, 2 * j + 1)] {
                    add_shifted(
                        next.entry(power_z + dz).or_default(),
                        &[coefficient],
                        power_q + dq,
                    )?;
                }
            }
        }
        terms = next;
    }
    Some(terms)
}

/// Form the right-hand side by an *independent* Gaussian-binomial recursion.
pub fn finite_sum(n: usize) -> Option<LaurentPoly> {
    if n > 32 {
        return None;
    }
    let mut terms = LaurentPoly::new();
    for k in -(n as i32)..=(n as i32) {
        let shift = (k * (k - 1) / 2) as usize;
        let polynomial = gaussian_binomial(2 * n, (n as i32 + k) as usize)?;
        let mut shifted = Vec::new();
        add_shifted(&mut shifted, &polynomial, shift)?;
        terms.insert(k, shifted);
    }
    Some(terms)
}

/// `θ(z;q) = Σ_{n∈Z} q^{n(n−1)/2} z^n`; returns `None` outside `|q|<1`, `z≠0`,
/// or if 10,000 steps do not reach the floating-point stopping threshold.
/// For general q near the unit circle this is a heuristic approximation, not an error bound.
pub fn jacobi_series(z: C, q: C) -> Option<C> {
    if !z.is_finite() || z == cr(0.0) || !q.is_finite() || q.norm() >= 1.0 {
        return None;
    }
    let (mut sum, mut positive, mut negative, mut qk) = (cr(1.0), z, q / z, q);
    for k in 1..=10_000 {
        sum += positive + negative;
        if !sum.is_finite() {
            return None;
        }
        if k >= 3 && positive.norm() + negative.norm() < 2e-16 * sum.norm().max(1.0) {
            return Some(sum);
        }
        positive *= z * qk; // t_(k+1) / t_k = z q^k
        negative *= qk * q / z; // t_(-k-1) / t_(-k) = q^(k+1) / z
        qk *= q;
    }
    None
}

/// `(q;q)_∞(−z;q)_∞(−q/z;q)_∞` for `|q|<1`, `z≠0`.
pub fn jacobi_product(z: C, q: C) -> Option<C> {
    if !z.is_finite() || z == cr(0.0) || !q.is_finite() || q.norm() >= 1.0 {
        return None;
    }
    let product = qpoch_inf(q, q) * qpoch_inf(-z, q) * qpoch_inf(-q / z, q);
    product.is_finite().then_some(product)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cx::c;

    #[test]
    fn finite_triple_product_is_exact_in_two_independent_algorithms() {
        for n in 0..=8 {
            assert_eq!(finite_product(n), finite_sum(n), "N={n}");
        }
        assert_eq!(finite_product(1).unwrap().get(&0), Some(&vec![1, 1]));
        assert_eq!(gaussian_binomial(4, 2), Some(vec![1, 1, 2, 1, 1]));
        assert_eq!(finite_product(33), None);
    }

    #[test]
    fn bilateral_series_product_and_shift_equation() {
        for q in [0.12, 0.45, 0.75] {
            for z in [c(0.3, 0.2), c(-1.1, 0.4), c(2.0, -0.7)] {
                let lhs = jacobi_series(z, cr(q)).unwrap();
                let rhs = jacobi_product(z, cr(q)).unwrap();
                assert!(
                    (lhs - rhs).norm() < 3e-13 * rhs.norm().max(1.0),
                    "q={q} z={z}: {lhs} vs {rhs}"
                );
                let shifted = jacobi_series(cr(q) * z, cr(q)).unwrap();
                assert!((shifted - lhs / z).norm() < 3e-13 * (lhs / z).norm().max(1.0));
            }
        }
        assert_eq!(jacobi_series(cr(0.0), cr(0.5)), None);
        assert_eq!(jacobi_product(cr(1.0), cr(1.0)), None);
    }
}
