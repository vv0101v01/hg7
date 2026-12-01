//! Four-dimensional symplectic linear algebra over an odd prime field.
//!
//! The form pairs coordinates (0,2) and (1,3). The polarity v ↦ ω(−,v)
//! identifies V with V*, and transvections T_v,λ(x)=x+λω(x,v)v preserve ω.
//! For a skew 4×4 matrix A, Pf(A)=a₀₁a₂₃−a₀₂a₁₃+a₀₃a₁₂;
//! Pf(MᵀAM)=det(M)Pf(A). This is ordinary symplectic geometry, not a supermanifold.

use crate::field::PrimeField;

pub type Vector4 = [u32; 4];
pub type Matrix4 = [[u32; 4]; 4];

#[derive(Clone, Copy, Debug)]
pub struct Symplectic4 {
    field: PrimeField,
}

impl Symplectic4 {
    /// Requires odd prime characteristic so that the exterior-square proof can cancel 2.
    pub fn new(p: u32) -> Option<Self> {
        (p != 2)
            .then(|| PrimeField::new(p))
            .flatten()
            .map(|field| Self { field })
    }

    pub fn field(self) -> PrimeField {
        self.field
    }

    pub fn identity(self) -> Matrix4 {
        std::array::from_fn(|i| std::array::from_fn(|j| u32::from(i == j)))
    }

    pub fn form(self) -> Matrix4 {
        let minus_one = self.field.sub(0, 1);
        [
            [0, 0, 1, 0],
            [0, 0, 0, 1],
            [minus_one, 0, 0, 0],
            [0, minus_one, 0, 0],
        ]
    }

    pub fn omega(self, x: Vector4, y: Vector4) -> u32 {
        let f = self.field;
        let positive = f.add(f.mul(x[0], y[2]), f.mul(x[1], y[3]));
        let negative = f.add(f.mul(x[2], y[0]), f.mul(x[3], y[1]));
        f.sub(positive, negative)
    }

    /// Coefficients of the linear functional x ↦ ω(x,v).
    pub fn right_dual(self, v: Vector4) -> Vector4 {
        [
            v[2] % self.field.modulus(),
            v[3] % self.field.modulus(),
            self.field.sub(0, v[0]),
            self.field.sub(0, v[1]),
        ]
    }

    pub fn from_right_dual(self, covector: Vector4) -> Vector4 {
        [
            self.field.sub(0, covector[2]),
            self.field.sub(0, covector[3]),
            covector[0] % self.field.modulus(),
            covector[1] % self.field.modulus(),
        ]
    }

    /// Matrix of `x ↦ x + λω(x,v)v`; its inverse has coefficient −λ.
    pub fn transvection(self, v: Vector4, lambda: u32) -> Matrix4 {
        let mut matrix = self.identity();
        let dual = self.right_dual(v);
        for i in 0..4 {
            for j in 0..4 {
                matrix[i][j] = self.field.add(
                    matrix[i][j],
                    self.field.mul(self.field.mul(lambda, v[i]), dual[j]),
                );
            }
        }
        matrix
    }

    pub fn apply(self, matrix: Matrix4, vector: Vector4) -> Vector4 {
        std::array::from_fn(|i| {
            (0..4).fold(0, |acc, j| {
                self.field.add(acc, self.field.mul(matrix[i][j], vector[j]))
            })
        })
    }

    /// Matrix product a∘b, acting on column vectors from the right.
    pub fn compose(self, a: Matrix4, b: Matrix4) -> Matrix4 {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                (0..4).fold(0, |acc, k| {
                    self.field.add(acc, self.field.mul(a[i][k], b[k][j]))
                })
            })
        })
    }

    pub fn pullback(self, form: Matrix4, map: Matrix4) -> Matrix4 {
        let product = self.compose(form, map);
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                (0..4).fold(0, |acc, k| {
                    self.field
                        .add(acc, self.field.mul(map[k][i], product[k][j]))
                })
            })
        })
    }

    pub fn preserves_form(self, map: Matrix4) -> bool {
        self.pullback(self.form(), map) == self.form()
    }

    /// None if A is not alternating; skew matrices are checked modulo p.
    pub fn pfaffian(self, a: Matrix4) -> Option<u32> {
        for i in 0..4 {
            if !a[i][i].is_multiple_of(self.field.modulus()) {
                return None;
            }
            for j in 0..i {
                if self.field.add(a[i][j], a[j][i]) != 0 {
                    return None;
                }
            }
        }
        let f = self.field;
        Some(f.add(
            f.sub(f.mul(a[0][1], a[2][3]), f.mul(a[0][2], a[1][3])),
            f.mul(a[0][3], a[1][2]),
        ))
    }

    pub fn determinant(self, mut matrix: Matrix4) -> u32 {
        let f = self.field;
        let mut det = 1;
        for col in 0..4 {
            let Some(pivot) = (col..4).find(|&row| !matrix[row][col].is_multiple_of(f.modulus()))
            else {
                return 0;
            };
            if pivot != col {
                matrix.swap(col, pivot);
                det = f.sub(0, det);
            }
            let pivot_value = matrix[col][col] % f.modulus();
            det = f.mul(det, pivot_value);
            let inverse = f.inverse(pivot_value).expect("nonzero in a prime field");
            for row in col + 1..4 {
                let factor = f.mul(matrix[row][col], inverse);
                for j in col..4 {
                    matrix[row][j] = f.sub(matrix[row][j], f.mul(factor, matrix[col][j]));
                }
            }
        }
        det
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transvections_preserve_polarity_form_and_volume() {
        for p in [3, 5, 101] {
            let s = Symplectic4::new(p).unwrap();
            assert_eq!(s.pfaffian(s.form()), Some(s.field().sub(0, 1)));
            for seed in 0..60u32 {
                let vector = [
                    seed % p,
                    (2 * seed + 1) % p,
                    (3 * seed + 2) % p,
                    (5 * seed + 3) % p,
                ];
                let lambda = (seed + 1) % p;
                let t = s.transvection(vector, lambda);
                let inverse = s.transvection(vector, s.field().sub(0, lambda));
                assert!(s.preserves_form(t));
                assert_eq!(s.compose(t, inverse), s.identity());
                assert_eq!(s.determinant(t), 1);
                assert_eq!(s.from_right_dual(s.right_dual(vector)), vector);
                let nilpotent = std::array::from_fn(|i| {
                    std::array::from_fn(|j| s.field().sub(t[i][j], s.identity()[i][j]))
                });
                assert_eq!(s.compose(nilpotent, nilpotent), [[0; 4]; 4]);
            }
        }
        assert!(Symplectic4::new(2).is_none());
        assert!(Symplectic4::new(9).is_none());
    }

    #[test]
    fn pfaffian_congruence_detects_orientation_and_singular_maps() {
        let s = Symplectic4::new(7).unwrap();
        let f = s.field();
        let j = s.form();
        for seed in 0..100u32 {
            let map = std::array::from_fn(|i| {
                std::array::from_fn(|k| {
                    (seed * (i as u32 + 2)
                        + (k as u32 + 1) * (i as u32 + 3)
                        + seed * (k as u32 + 4))
                        % 7
                })
            });
            let pullback = s.pullback(j, map);
            assert_eq!(
                s.pfaffian(pullback),
                Some(f.mul(s.determinant(map), s.pfaffian(j).unwrap()))
            );
        }
        let anti_symplectic = [[6, 0, 0, 0], [0, 6, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
        assert_eq!(s.determinant(anti_symplectic), 1);
        assert!(!s.preserves_form(anti_symplectic)); // det=1 is necessary, not sufficient
    }
}
