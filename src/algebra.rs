//! Complexified quaternions and the three-dimensional Lie/exterior algebra they induce.
//!
//! The coefficients are complex, but quaternion conjugation negates only the three
//! quaternion units; it does **not** conjugate their complex coefficients. In the oriented
//! basis `(i,j,k)`, `[u,v] = uv-vu = 2 * (u × v) = 2 ⋆ (u ∧ v)`.

use crate::cx::{C, I, cr};
use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vector3(pub [C; 3]);

impl Vector3 {
    pub const fn new(x: C, y: C, z: C) -> Self {
        Self([x, y, z])
    }

    /// Complex-bilinear dot product (not the Hermitian inner product).
    pub fn dot(self, other: Self) -> C {
        (0..3).map(|i| self.0[i] * other.0[i]).sum()
    }

    pub fn wedge(self, other: Self) -> Bivector3 {
        let [x, y, z] = self.0;
        let [a, b, c] = other.0;
        Bivector3 {
            yz: y * c - z * b,
            zx: z * a - x * c,
            xy: x * b - y * a,
        }
    }

    pub fn cross(self, other: Self) -> Self {
        self.wedge(other).hodge()
    }

    /// Coefficient of `i ∧ j ∧ k` in `self ∧ v ∧ w`.
    pub fn triple(self, v: Self, w: Self) -> C {
        self.dot(v.cross(w))
    }
}

impl Add for Vector3 {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] + other.0[i]))
    }
}

impl Sub for Vector3 {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] - other.0[i]))
    }
}

impl Neg for Vector3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self(self.0.map(|x| -x))
    }
}

impl Mul<C> for Vector3 {
    type Output = Self;
    fn mul(self, scalar: C) -> Self {
        Self(self.0.map(|x| x * scalar))
    }
}

/// Bivector coordinates in the oriented basis `(j∧k, k∧i, i∧j)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bivector3 {
    pub yz: C,
    pub zx: C,
    pub xy: C,
}

impl Bivector3 {
    /// Hodge dual for the standard complex-bilinear Euclidean form and orientation.
    pub fn hodge(self) -> Vector3 {
        Vector3::new(self.yz, self.zx, self.xy)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quaternion {
    pub scalar: C,
    pub vector: Vector3,
}

impl Quaternion {
    pub const fn new(scalar: C, vector: Vector3) -> Self {
        Self { scalar, vector }
    }

    pub const fn pure(vector: Vector3) -> Self {
        Self::new(C { re: 0.0, im: 0.0 }, vector)
    }

    /// Quaternion conjugation over C; `q * q̄ = norm2(q)`.
    pub fn conjugate(self) -> Self {
        Self::new(self.scalar, -self.vector)
    }

    /// Quadratic norm, which can vanish for nonzero complex quaternions.
    pub fn norm2(self) -> C {
        self.scalar * self.scalar + self.vector.dot(self.vector)
    }

    pub fn commutator(self, other: Self) -> Self {
        self * other - other * self
    }

    /// Faithful algebra map H⊗C ≅ M₂(C), with determinant equal to `norm2`.
    pub fn matrix(self) -> [[C; 2]; 2] {
        let [x, y, z] = self.vector.0;
        let a = self.scalar;
        [[a + I * x, y + I * z], [-y + I * z, a - I * x]]
    }
}

impl Add for Quaternion {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self::new(self.scalar + other.scalar, self.vector + other.vector)
    }
}

impl Sub for Quaternion {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        Self::new(self.scalar - other.scalar, self.vector - other.vector)
    }
}

impl Mul for Quaternion {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        Self::new(
            self.scalar * other.scalar - self.vector.dot(other.vector),
            self.vector * other.scalar
                + other.vector * self.scalar
                + self.vector.cross(other.vector),
        )
    }
}

/// Brackets of the basis: `[x,y] = xy`, `[y,z] = yz`, `[z,x] = zx`.
///
/// Use [`crate::lie3!`] to construct this type with a compile-time Jacobi check.
/// Public fields permit unchecked values, so the compile-time guarantee applies only to
/// values produced by the macro (not arbitrary struct literals).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Lie3 {
    pub xy: [i32; 3],
    pub yz: [i32; 3],
    pub zx: [i32; 3],
}

impl Lie3 {
    pub fn bracket(self, u: Vector3, v: Vector3) -> Vector3 {
        let w = u.wedge(v);
        Vector3(std::array::from_fn(|i| {
            w.xy * cr(self.xy[i] as f64)
                + w.yz * cr(self.yz[i] as f64)
                + w.zx * cr(self.zx[i] as f64)
        }))
    }
}

/// Imaginary-quaternion commutator: `[i,j]=2k`, `[j,k]=2i`, `[k,i]=2j`.
pub const IMAGINARY_QUATERNIONS: Lie3 = crate::lie3! {
    xy = [0, 0, 2], yz = [2, 0, 0], zx = [0, 2, 0]
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cx::{c, rel_err};

    #[test]
    fn quaternion_matrix_and_norm() {
        let a = Quaternion::new(c(1.0, 0.5), Vector3::new(c(2.0, 1.0), cr(3.0), cr(-2.0)));
        let b = Quaternion::new(cr(-1.0), Vector3::new(cr(1.0), c(0.0, 2.0), cr(4.0)));
        let (am, bm, pm) = (a.matrix(), b.matrix(), (a * b).matrix());
        for i in 0..2 {
            for j in 0..2 {
                assert!(rel_err(pm[i][j], am[i][0] * bm[0][j] + am[i][1] * bm[1][j]) < 1e-14);
            }
        }
        assert!(rel_err(am[0][0] * am[1][1] - am[0][1] * am[1][0], a.norm2()) < 1e-14);
        assert!(rel_err((a * b).norm2(), a.norm2() * b.norm2()) < 1e-14);
        assert_eq!((a * a.conjugate()).vector, Vector3([cr(0.0); 3]));
    }

    #[test]
    fn wedge_bracket_and_jacobi() {
        let (x, y, z) = (
            Vector3::new(cr(1.0), cr(0.0), cr(0.0)),
            Vector3::new(cr(0.0), cr(1.0), cr(0.0)),
            Vector3::new(cr(0.0), cr(0.0), cr(1.0)),
        );
        assert_eq!(x.wedge(y).hodge(), z);
        assert_eq!(x.triple(y, z), cr(1.0));
        assert_eq!(IMAGINARY_QUATERNIONS.bracket(x, y), z * cr(2.0));
        let (u, v, w) = (x + y * cr(2.0), y + z * cr(3.0), z - x);
        let bracket = |a, b| IMAGINARY_QUATERNIONS.bracket(a, b);
        assert_eq!(
            bracket(u, bracket(v, w)) + bracket(v, bracket(w, u)) + bracket(w, bracket(u, v)),
            Vector3([cr(0.0); 3])
        );
        assert_eq!(
            Quaternion::pure(u).commutator(Quaternion::pure(v)).vector,
            bracket(u, v)
        );
    }
}
