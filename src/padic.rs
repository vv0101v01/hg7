//! A finite-precision p-adic construction: digit-by-digit Hensel lifting of a simple root.
//!
//! If `f(a) ≡ 0 (mod p^k)` and `f'(a)` is a unit modulo `p`, then for
//! `a' = a + t p^k` the next digit is uniquely determined by
//! `t = −(f(a)/p^k) (f'(a))^{-1} (mod p)`.
//! These are residues modulo `p^k`, **not** Dwork cohomology or an infinite-precision p-adic type.

use crate::field::PrimeField;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Root {
    pub residue: u64,
    pub modulus: u64,
    pub digits: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LiftError {
    NonPrime,
    InvalidInput,
    NotARoot,
    SingularRoot,
    ModulusOverflow,
}

// Horner's rule for f and f' simultaneously. Both inputs are reduced modulo m;
// m <= i64::MAX makes each u128 multiply-add safe even for negative i64 coefficients.
fn value_and_derivative(coefficients: &[i64], x: u64, modulus: u64) -> (u64, u64) {
    let m = modulus as u128;
    let x = (x % modulus) as u128;
    let (mut value, mut derivative) = (0u128, 0u128);
    for &coefficient in coefficients.iter().rev() {
        derivative = (derivative * x + value) % m;
        let c = (coefficient as i128).rem_euclid(modulus as i128) as u128;
        value = (value * x + c) % m;
    }
    (value as u64, derivative as u64)
}

/// Evaluate a polynomial with ascending coefficients modulo `modulus`.
pub fn evaluate_mod(coefficients: &[i64], x: u64, modulus: u64) -> Option<u64> {
    if modulus < 2 || modulus > i64::MAX as u64 {
        return None;
    }
    Some(value_and_derivative(coefficients, x, modulus).0)
}

/// Lift the given simple root modulo prime `p` to `p^digits`.
///
/// The modulus is capped at `i64::MAX` to keep all intermediate operations exact in `u128`.
/// If the derivative vanishes modulo `p`, this *simple-root* algorithm refuses the input;
/// it does not claim that no multiple-root lifts exist.
pub fn lift_simple_root(
    coefficients: &[i64],
    p: u32,
    root_mod_p: u32,
    digits: u32,
) -> Result<Root, LiftError> {
    let field = PrimeField::new(p).ok_or(LiftError::NonPrime)?;
    if coefficients.is_empty() || digits == 0 || root_mod_p >= p {
        return Err(LiftError::InvalidInput);
    }
    let mut modulus = p as u64;
    let mut residue = root_mod_p as u64;
    let (value, derivative) = value_and_derivative(coefficients, residue, modulus);
    if value != 0 {
        return Err(LiftError::NotARoot);
    }
    let inverse = field
        .inverse(derivative as u32)
        .ok_or(LiftError::SingularRoot)?;
    for _ in 1..digits {
        let next_modulus = modulus
            .checked_mul(p as u64)
            .filter(|&m| m <= i64::MAX as u64)
            .ok_or(LiftError::ModulusOverflow)?;
        let value = value_and_derivative(coefficients, residue, next_modulus).0;
        debug_assert!(value.is_multiple_of(modulus));
        let digit = field.mul(field.sub(0, (value / modulus) as u32), inverse);
        residue += digit as u64 * modulus;
        modulus = next_modulus;
    }
    Ok(Root {
        residue,
        modulus,
        digits,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn square_root_of_two_in_seven_adics_has_one_digit_at_each_step() {
        let polynomial = [-2, 0, 1];
        for digits in 1..=7 {
            let root = lift_simple_root(&polynomial, 7, 3, digits).unwrap();
            assert_eq!(
                evaluate_mod(&polynomial, root.residue, root.modulus),
                Some(0)
            );
            assert_eq!(root.residue % 7, 3);
            if digits < 7 {
                let candidates = (0..7)
                    .filter(|&t| {
                        evaluate_mod(
                            &polynomial,
                            root.residue + t * root.modulus,
                            root.modulus * 7,
                        ) == Some(0)
                    })
                    .count();
                assert_eq!(candidates, 1);
            }
        }
    }

    #[test]
    fn invalid_roots_and_moduli_are_rejected() {
        assert_eq!(
            lift_simple_root(&[-2, 0, 1], 6, 3, 2),
            Err(LiftError::NonPrime)
        );
        assert_eq!(
            lift_simple_root(&[-2, 0, 1], 7, 2, 2),
            Err(LiftError::NotARoot)
        );
        assert_eq!(
            lift_simple_root(&[-1, 0, 1], 2, 1, 2),
            Err(LiftError::SingularRoot)
        );
        assert_eq!(
            lift_simple_root(&[1], 7, 7, 2),
            Err(LiftError::InvalidInput)
        );
        assert_eq!(
            lift_simple_root(&[-1, 1], 65_537, 1, 5),
            Err(LiftError::ModulusOverflow)
        );
    }
}
