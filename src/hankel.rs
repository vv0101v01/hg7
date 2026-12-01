//! Hankel matrices and Berlekamp–Massey over a checked prime field.
//!
//! A sequence satisfying a recurrence of order r has Hankel rank at most r: column r
//! is a linear combination of the preceding columns. Its generating function is rational,
//! with denominator `1 − c₀t − ⋯ − c_(r−1)t^r`. Conversely a finite prefix only suggests
//! a recurrence; later terms must be checked independently before inferring a global law.

use crate::field::PrimeField;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SequenceError {
    NonPrime,
    InvalidSample,
    NotEnoughTerms,
}

fn checked_field(p: u32, samples: &[u32]) -> Result<PrimeField, SequenceError> {
    let field = PrimeField::new(p).ok_or(SequenceError::NonPrime)?;
    if samples.iter().any(|&x| x >= p) {
        return Err(SequenceError::InvalidSample);
    }
    Ok(field)
}

/// Minimal recurrence fitting the *given finite prefix* via Berlekamp–Massey.
/// Returns `[c₀,…,c_(r−1)]` where `s_n = Σ_(i=0)^(r−1) c_i s_(n−i−1)`.
/// More terms (or a separate argument) are needed to establish an infinite identity.
pub fn minimal_recurrence(samples: &[u32], p: u32) -> Result<Vec<u32>, SequenceError> {
    let field = checked_field(p, samples)?;
    if samples.is_empty() {
        return Err(SequenceError::NotEnoughTerms);
    }
    let (mut connection, mut previous) = (vec![1u32], vec![1u32]);
    let (mut order, mut shift, mut last_discrepancy) = (0usize, 1usize, 1u32);
    for (n, &sample) in samples.iter().enumerate() {
        let mut discrepancy = sample;
        for i in 1..=order {
            discrepancy = field.add(discrepancy, field.mul(connection[i], samples[n - i]));
        }
        if discrepancy == 0 {
            shift += 1;
            continue;
        }
        let old = connection.clone();
        let factor = field.mul(discrepancy, field.inverse(last_discrepancy).unwrap());
        connection.resize(connection.len().max(previous.len() + shift), 0);
        for (i, &value) in previous.iter().enumerate() {
            connection[i + shift] = field.sub(connection[i + shift], field.mul(factor, value));
        }
        if 2 * order <= n {
            order = n + 1 - order;
            previous = old;
            last_discrepancy = discrepancy;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    Ok(connection
        .iter()
        .skip(1)
        .take(order)
        .map(|&x| field.sub(0, x))
        .collect())
}

/// Predict more terms from a candidate recurrence, keeping its defining prefix.
pub fn extend_recurrence(
    prefix: &[u32],
    recurrence: &[u32],
    extra: usize,
    p: u32,
) -> Result<Vec<u32>, SequenceError> {
    let field = checked_field(p, prefix)?;
    if recurrence.iter().any(|&x| x >= p) {
        return Err(SequenceError::InvalidSample);
    }
    if prefix.len() < recurrence.len() || (recurrence.is_empty() && prefix.iter().any(|&x| x != 0))
    {
        return Err(SequenceError::NotEnoughTerms);
    }
    let mut result = prefix.to_vec();
    for _ in 0..extra {
        let next = recurrence.iter().enumerate().fold(0, |acc, (i, &c)| {
            field.add(acc, field.mul(c, result[result.len() - i - 1]))
        });
        result.push(next);
    }
    Ok(result)
}

/// Determinant of `H_ij = s_(i+j)` (0 ≤ i,j < size), by modular elimination.
pub fn determinant(samples: &[u32], size: usize, p: u32) -> Result<u32, SequenceError> {
    let field = checked_field(p, samples)?;
    if size > 0
        && size
            .checked_mul(2)
            .and_then(|x| x.checked_sub(1))
            .is_none_or(|n| n > samples.len())
    {
        return Err(SequenceError::NotEnoughTerms);
    }
    let mut matrix: Vec<Vec<u32>> = (0..size)
        .map(|i| (0..size).map(|j| samples[i + j]).collect())
        .collect();
    let mut result = 1;
    for col in 0..size {
        let Some(pivot) = (col..size).find(|&row| matrix[row][col] != 0) else {
            return Ok(0);
        };
        if pivot != col {
            matrix.swap(pivot, col);
            result = field.sub(0, result);
        }
        let pivot_value = matrix[col][col];
        result = field.mul(result, pivot_value);
        let inverse = field.inverse(pivot_value).unwrap();
        for row in col + 1..size {
            let factor = field.mul(matrix[row][col], inverse);
            for j in col..size {
                matrix[row][j] = field.sub(matrix[row][j], field.mul(factor, matrix[col][j]));
            }
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recurrence_is_found_then_predicts_unseen_terms() {
        let p = 101;
        let f = PrimeField::new(p).unwrap();
        let (mut a, mut b) = (1, 1);
        let mut samples = Vec::new();
        for _ in 0..30 {
            samples.push(f.add(a, b));
            a = f.mul(a, 2);
            b = f.mul(b, 3);
        }
        let recurrence = minimal_recurrence(&samples[..8], p).unwrap();
        assert_eq!(recurrence, vec![5, p - 6]);
        assert_eq!(
            extend_recurrence(&samples[..8], &recurrence, 22, p).unwrap(),
            samples
        );
        assert_ne!(determinant(&samples, 2, p).unwrap(), 0);
        assert_eq!(determinant(&samples, 3, p).unwrap(), 0);
        assert_eq!(determinant(&samples[1..], 3, p).unwrap(), 0);
    }

    #[test]
    fn all_second_order_sequences_over_small_fields_predict_holdouts() {
        for p in [2, 3, 5] {
            let f = PrimeField::new(p).unwrap();
            for c0 in 0..p {
                for c1 in 0..p {
                    for s0 in 0..p {
                        for s1 in 0..p {
                            let mut data = vec![s0, s1];
                            for n in 2..20 {
                                data.push(f.add(f.mul(c0, data[n - 1]), f.mul(c1, data[n - 2])));
                            }
                            let guess = minimal_recurrence(&data[..8], p).unwrap();
                            let predicted = extend_recurrence(&data[..8], &guess, 12, p).unwrap();
                            assert_eq!(predicted, data, "p={p} c=({c0},{c1}) s=({s0},{s1})");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn finite_prefixes_and_invalid_fields_are_not_promoted_to_theorems() {
        assert_eq!(
            minimal_recurrence(&[], 101),
            Err(SequenceError::NotEnoughTerms)
        );
        assert_eq!(
            determinant(&[1, 2], 2, 101),
            Err(SequenceError::NotEnoughTerms)
        );
        assert_eq!(
            minimal_recurrence(&[1, 2], 10),
            Err(SequenceError::NonPrime)
        );
        assert_eq!(
            minimal_recurrence(&[101], 101),
            Err(SequenceError::InvalidSample)
        );
        assert_eq!(minimal_recurrence(&[0, 0, 0], 7), Ok(vec![]));
    }
}
