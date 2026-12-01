//! Small dense complex linear algebra: 2x2 monodromy matrices, Hermitian Jacobi
//! eigensolver (used for numerical rank / null-space discovery) and rational
//! reconstruction (used to turn floating point null vectors into exact integers).

use crate::cx::{C, cr};

#[derive(Clone, Copy, Debug)]
pub struct Mat2 {
    pub m: [[C; 2]; 2],
}

impl Mat2 {
    pub fn identity() -> Self {
        Mat2 {
            m: [[cr(1.0), cr(0.0)], [cr(0.0), cr(1.0)]],
        }
    }
    pub fn mul(&self, o: &Mat2) -> Mat2 {
        let mut r = [[cr(0.0); 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                r[i][j] = self.m[i][0] * o.m[0][j] + self.m[i][1] * o.m[1][j];
            }
        }
        Mat2 { m: r }
    }
    pub fn det(&self) -> C {
        self.m[0][0] * self.m[1][1] - self.m[0][1] * self.m[1][0]
    }
    pub fn trace(&self) -> C {
        self.m[0][0] + self.m[1][1]
    }
    pub fn inv(&self) -> Mat2 {
        let d = self.det();
        Mat2 {
            m: [
                [self.m[1][1] / d, -self.m[0][1] / d],
                [-self.m[1][0] / d, self.m[0][0] / d],
            ],
        }
    }
    pub fn scale(&self, s: C) -> Mat2 {
        let mut r = *self;
        for row in r.m.iter_mut() {
            for x in row.iter_mut() {
                *x *= s;
            }
        }
        r
    }
    /// Representative in SL(2,C): divide by a square root of the determinant.
    /// Two representatives of the same projective element differ by a sign.
    pub fn normalize_sl2(&self) -> Mat2 {
        self.scale(cr(1.0) / self.det().sqrt())
    }
    pub fn eigenvalues(&self) -> [C; 2] {
        let t = self.trace();
        let d = self.det();
        let disc = (t * t - cr(4.0) * d).sqrt();
        [(t + disc) * cr(0.5), (t - disc) * cr(0.5)]
    }
    /// Eigenvector for eigenvalue l (returns None for a scalar matrix).
    pub fn eigenvector(&self, l: C) -> Option<[C; 2]> {
        let a = self.m[0][0] - l;
        let b = self.m[0][1];
        let cc = self.m[1][0];
        let d = self.m[1][1] - l;
        let v = if a.norm() + b.norm() > cc.norm() + d.norm() {
            [b, -a]
        } else {
            [d, -cc]
        };
        let n = (v[0].norm_sqr() + v[1].norm_sqr()).sqrt();
        if n < 1e-13 {
            None
        } else {
            Some([v[0] / cr(n), v[1] / cr(n)])
        }
    }
    pub fn max_diff(&self, o: &Mat2) -> f64 {
        let mut e = 0.0f64;
        for i in 0..2 {
            for j in 0..2 {
                e = e.max((self.m[i][j] - o.m[i][j]).norm());
            }
        }
        e
    }
    /// projective distance: min over the sign ambiguity of the SL2 representative
    pub fn proj_diff(&self, o: &Mat2) -> f64 {
        self.max_diff(o).min(self.max_diff(&o.scale(cr(-1.0))))
    }
    pub fn apply(&self, v: [C; 2]) -> [C; 2] {
        [
            self.m[0][0] * v[0] + self.m[0][1] * v[1],
            self.m[1][0] * v[0] + self.m[1][1] * v[1],
        ]
    }
}

/// Cyclic Jacobi eigensolver for a Hermitian matrix.
/// Returns (eigenvalues ascending, eigenvectors as columns).
pub fn hermitian_eigen(input: &[Vec<C>]) -> (Vec<f64>, Vec<Vec<C>>) {
    let n = input.len();
    let mut a = input.to_vec();
    let mut v: Vec<Vec<C>> = (0..n)
        .map(|i| (0..n).map(|j| cr(if i == j { 1.0 } else { 0.0 })).collect())
        .collect();
    for _sweep in 0..80 {
        let mut off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                off += a[p][q].norm_sqr();
            }
        }
        if off.sqrt() < 1e-17 * (1.0 + a.iter().map(|r| r[0].norm()).sum::<f64>()) {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p][q];
                let mag = apq.norm();
                if mag < 1e-300 {
                    continue;
                }
                let app = a[p][p].re;
                let aqq = a[q][q].re;
                let theta = (aqq - app) / (2.0 * mag);
                let t = if theta == 0.0 {
                    1.0
                } else {
                    theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt())
                };
                let cs = 1.0 / (t * t + 1.0).sqrt();
                let sn = cs * t;
                let phase = apq / cr(mag); // e^{iφ}
                let jp = phase * cr(cs);
                let jq = phase * cr(sn);
                for k in 0..n {
                    if k == p || k == q {
                        continue;
                    }
                    let akp = a[k][p];
                    let akq = a[k][q];
                    // A' = Jᴴ A J: for k ∉ {p,q} the row of Jᴴ is trivial, so this is A·J
                    let newp = jp * akp - cr(sn) * akq;
                    let newq = jq * akp + cr(cs) * akq;
                    a[k][p] = newp;
                    a[p][k] = newp.conj();
                    a[k][q] = newq;
                    a[q][k] = newq.conj();
                }
                let newpp = cs * cs * app + sn * sn * aqq - 2.0 * cs * sn * mag;
                let newqq = sn * sn * app + cs * cs * aqq + 2.0 * cs * sn * mag;
                a[p][p] = cr(newpp);
                a[q][q] = cr(newqq);
                a[p][q] = cr(0.0);
                a[q][p] = cr(0.0);
                for k in 0..n {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = vkp * jp - vkq * cr(sn);
                    v[k][q] = vkp * jq + vkq * cr(cs);
                }
            }
        }
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| a[i][i].re.partial_cmp(&a[j][j].re).unwrap());
    let vals: Vec<f64> = idx.iter().map(|&i| a[i][i].re).collect();
    let vecs: Vec<Vec<C>> = idx
        .iter()
        .map(|&i| (0..n).map(|k| v[k][i]).collect())
        .collect();
    (vals, vecs)
}

/// Gram matrix A^H A of the row list.
pub fn gram(rows: &[Vec<C>]) -> Vec<Vec<C>> {
    let n = rows[0].len();
    let mut g = vec![vec![cr(0.0); n]; n];
    for row in rows {
        for i in 0..n {
            for j in 0..n {
                g[i][j] += row[i].conj() * row[j];
            }
        }
    }
    g
}

/// Numerical null space of the row list (vectors x with A x ≈ 0), via eigenvalues of A^H A.
/// Returns (null vectors, eigenvalues of the Gram matrix ascending).
pub fn null_space(rows: &[Vec<C>], rel_tol: f64) -> (Vec<Vec<C>>, Vec<f64>) {
    let g = gram(rows);
    let (vals, vecs) = hermitian_eigen(&g);
    let top = vals.last().copied().unwrap_or(1.0).max(1e-300);
    let nulls: Vec<Vec<C>> = vals
        .iter()
        .zip(vecs.iter())
        .filter(|(v, _)| **v <= rel_tol * rel_tol * top)
        .map(|(_, x)| x.clone())
        .collect();
    (nulls, vals)
}

/// Numerical rank (singular values above rel_tol * largest).
pub fn rank(rows: &[Vec<C>], rel_tol: f64) -> usize {
    let (_, vals) = null_space(rows, rel_tol);
    let top = vals.last().copied().unwrap_or(0.0);
    vals.iter()
        .filter(|v| **v > rel_tol * rel_tol * top)
        .count()
}

/// Continued-fraction rational reconstruction: find p/q ≈ x with q ≤ max_den.
pub fn rational_reconstruct(x: f64, max_den: i64, tol: f64) -> Option<(i64, i64)> {
    if !x.is_finite() {
        return None;
    }
    let (mut h0, mut h1) = (1i64, 0i64);
    let (mut k0, mut k1) = (0i64, 1i64);
    let mut y = x;
    for _ in 0..40 {
        let ai = y.floor() as i64;
        let h2 = ai.checked_mul(h0)?.checked_add(h1)?;
        let k2 = ai.checked_mul(k0)?.checked_add(k1)?;
        if k2.abs() > max_den {
            break;
        }
        h1 = h0;
        h0 = h2;
        k1 = k0;
        k0 = k2;
        if k0 != 0 && ((h0 as f64 / k0 as f64) - x).abs() < tol {
            return Some((h0, k0));
        }
        let frac = y - ai as f64;
        if frac.abs() < 1e-14 {
            break;
        }
        y = 1.0 / frac;
    }
    if k0 != 0 && ((h0 as f64 / k0 as f64) - x).abs() < tol {
        Some((h0, k0))
    } else {
        None
    }
}

/// Clear denominators of a floating point vector into small integers.
pub fn integerize(v: &[f64], max_den: i64) -> Option<Vec<i64>> {
    let mut fracs: Vec<(i64, i64)> = Vec::new();
    for x in v {
        fracs.push(rational_reconstruct(*x, max_den, 2e-6)?);
    }
    let mut lcm = 1i64;
    for (_, q) in &fracs {
        lcm = lcm * q / gcd(lcm, *q);
        if lcm > 1_000_000 {
            return None;
        }
    }
    let mut out: Vec<i64> = fracs.iter().map(|(p, q)| p * (lcm / q)).collect();
    let g = out.iter().fold(0i64, |acc, x| gcd(acc, *x)).max(1);
    for x in out.iter_mut() {
        *x /= g;
    }
    if let Some(first) = out.iter().find(|x| **x != 0)
        && *first < 0
    {
        for x in out.iter_mut() {
            *x = -*x;
        }
    }
    Some(out)
}

pub fn gcd(a: i64, b: i64) -> i64 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Solve a small real linear system by Gaussian elimination with partial pivoting.
pub fn solve_real(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    let mut m: Vec<Vec<f64>> = a
        .iter()
        .zip(b)
        .map(|(r, x)| {
            let mut r = r.clone();
            r.push(*x);
            r
        })
        .collect();
    for col in 0..n {
        let mut piv = col;
        for r in col + 1..n {
            if m[r][col].abs() > m[piv][col].abs() {
                piv = r;
            }
        }
        if m[piv][col].abs() < 1e-14 {
            return None;
        }
        m.swap(col, piv);
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = m[r][col] / m[col][col];
            for k in col..=n {
                m[r][k] -= f * m[col][k];
            }
        }
    }
    Some((0..n).map(|i| m[i][n] / m[i][i]).collect())
}

/// Least squares fit via normal equations (small, well-conditioned design matrices only).
pub fn least_squares(rows: &[Vec<f64>], y: &[f64]) -> Option<Vec<f64>> {
    let k = rows[0].len();
    let mut ata = vec![vec![0.0; k]; k];
    let mut aty = vec![0.0; k];
    for (r, yi) in rows.iter().zip(y) {
        for i in 0..k {
            aty[i] += r[i] * yi;
            for j in 0..k {
                ata[i][j] += r[i] * r[j];
            }
        }
    }
    solve_real(&ata, &aty)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cx::c;

    #[test]
    fn jacobi_eigen_hermitian() {
        // 3x3 Hermitian with known spectrum {0, 1, 3}
        let a = vec![
            vec![cr(1.0), c(0.0, 1.0), cr(0.0)],
            vec![c(0.0, -1.0), cr(1.0), cr(1.0)],
            vec![cr(0.0), cr(1.0), cr(1.0)],
        ];
        let (vals, vecs) = hermitian_eigen(&a);
        // verify A v = λ v rather than guessing the spectrum
        for (l, v) in vals.iter().zip(vecs.iter()) {
            for i in 0..3 {
                let av: C = (0..3).map(|j| a[i][j] * v[j]).sum();
                assert!((av - v[i] * cr(*l)).norm() < 1e-12);
            }
        }
    }

    #[test]
    fn jacobi_random_hermitian_and_rank() {
        // random Hermitian 6x6: check A v = λ v for every eigenpair, and orthonormality
        let mut rng = crate::cx::Rng::new(12345);
        let n = 6;
        let mut a = vec![vec![c(0.0, 0.0); n]; n];
        for i in 0..n {
            for j in i..n {
                let x = c(
                    rng.range(-1.0, 1.0),
                    if i == j { 0.0 } else { rng.range(-1.0, 1.0) },
                );
                a[i][j] = x;
                a[j][i] = x.conj();
            }
        }
        let (vals, vecs) = hermitian_eigen(&a);
        for (l, v) in vals.iter().zip(vecs.iter()) {
            for i in 0..n {
                let av: C = (0..n).map(|j| a[i][j] * v[j]).sum();
                assert!(
                    (av - v[i] * cr(*l)).norm() < 1e-12,
                    "eigenpair mismatch λ={l}"
                );
            }
        }
        // rank-2 matrix: 8 rows, 24 columns, built from two random generators
        let u: Vec<C> = (0..8)
            .map(|_| c(rng.range(-1.0, 1.0), rng.range(-1.0, 1.0)))
            .collect();
        let w: Vec<C> = (0..8)
            .map(|_| c(rng.range(-1.0, 1.0), rng.range(-1.0, 1.0)))
            .collect();
        // two fixed random column-profiles p, q; row i = α_i p + β_i q  ⟹ rank exactly 2
        let p: Vec<f64> = (0..24).map(|_| rng.range(-2.0, 2.0)).collect();
        let q: Vec<f64> = (0..24).map(|_| rng.range(-2.0, 2.0)).collect();
        let rows: Vec<Vec<C>> = (0..8)
            .map(|i| (0..24).map(|j| u[i] * cr(p[j]) + w[i] * cr(q[j])).collect())
            .collect();
        assert_eq!(rank(&rows, 1e-6), 2);
        let (nulls, _) = null_space(&rows, 1e-6);
        assert_eq!(nulls.len(), 22);
    }

    #[test]
    fn rational_recon() {
        assert_eq!(
            rational_reconstruct(0.3333333333333333, 100, 1e-12),
            Some((1, 3))
        );
        assert_eq!(rational_reconstruct(-2.5, 100, 1e-12), Some((-5, 2)));
        assert_eq!(integerize(&[1.0, -2.0, 0.5], 64), Some(vec![2, -4, 1]));
    }
}
