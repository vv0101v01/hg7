//! Riemann's P-symbol and the 24 Kummer solutions, generated from the group structure
//! rather than typed in by hand.
//!
//! ```text
//! P { 0      1      ∞   }
//!   { 0      0      a   ; z }
//!   { 1-c  c-a-b    b   }
//! ```
//!
//! Two operations act on a P-symbol:
//!   (M) Möbius permutations of the three points  — the group S3, order 6
//!   (E) exponent shifts z^ρ (1-z)^σ, ρ∈{0,1-c}, σ∈{0,c-a-b} — the group (Z/2)², order 4
//! Their semidirect product has order 24: exactly Kummer's 24 solutions. The function
//! `kummer24` *derives* each solution's parameters by matching exponent differences.

use crate::cx::{C, cr, powc};
use crate::gauss;

#[derive(Clone, Copy, Debug)]
pub struct RiemannScheme {
    pub points: [f64; 3],
    pub upper: [f64; 3],
    pub lower: [f64; 3],
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub fuchs_sum: f64,
}

impl RiemannScheme {
    pub fn from_params(a: f64, b: f64, c: f64) -> Self {
        RiemannScheme {
            points: [0.0, 1.0, f64::INFINITY],
            upper: [0.0, 0.0, a],
            lower: [1.0 - c, c - a - b, b],
            a,
            b,
            c,
            fuchs_sum: 1.0,
        }
    }
    /// Derive Gauss parameters only if the *current* scheme is in normal form.
    /// A permutation or exponent shift need not preserve this form, and public fields
    /// can be edited at runtime; neither is protected by the compile-time macro.
    pub fn gauss_parameters(&self) -> Option<(C, C, C)> {
        if self.points != [0.0, 1.0, f64::INFINITY]
            || self.upper.iter().chain(&self.lower).any(|x| !x.is_finite())
            || self.upper[0].abs() > 1e-14
            || self.upper[1].abs() > 1e-14
        {
            return None;
        }
        let (a, b, c) = (self.upper[2], self.lower[2], 1.0 - self.lower[0]);
        let sum: f64 = self.upper.iter().chain(&self.lower).sum();
        if (sum - 1.0).abs() > 1e-12 || (self.lower[1] - (c - a - b)).abs() > 1e-12 {
            return None;
        }
        Some((cr(a), cr(b), cr(c)))
    }

    pub fn differences(&self) -> [f64; 3] {
        [
            self.upper[0] - self.lower[0],
            self.upper[1] - self.lower[1],
            self.upper[2] - self.lower[2],
        ]
    }
    /// (M) permute the three singular points by a permutation of columns.
    pub fn permute(&self, perm: [usize; 3]) -> RiemannScheme {
        let mut s = *self;
        s.points = [
            self.points[perm[0]],
            self.points[perm[1]],
            self.points[perm[2]],
        ];
        s.upper = [
            self.upper[perm[0]],
            self.upper[perm[1]],
            self.upper[perm[2]],
        ];
        s.lower = [
            self.lower[perm[0]],
            self.lower[perm[1]],
            self.lower[perm[2]],
        ];
        s
    }
    /// (E) multiply the function by z^rho (1-z)^sigma: exponents at 0 shift by rho,
    /// at 1 by sigma, at ∞ by -(rho+sigma). The Fuchs relation is preserved.
    pub fn shift(&self, rho: f64, sigma: f64) -> RiemannScheme {
        let mut s = *self;
        s.upper[0] += rho;
        s.lower[0] += rho;
        s.upper[1] += sigma;
        s.lower[1] += sigma;
        s.upper[2] -= rho + sigma;
        s.lower[2] -= rho + sigma;
        s.fuchs_sum = s.upper.iter().sum::<f64>() + s.lower.iter().sum::<f64>();
        s
    }
    pub fn show(&self) -> String {
        let p = |x: f64| {
            if x.is_infinite() {
                "∞".to_string()
            } else {
                format!("{x:.6}")
            }
        };
        format!(
            "P{{ {} {} {} ; upper [{:.6} {:.6} {:.6}] lower [{:.6} {:.6} {:.6}] }}  (Fuchs sum = {:.12})",
            p(self.points[0]),
            p(self.points[1]),
            p(self.points[2]),
            self.upper[0],
            self.upper[1],
            self.upper[2],
            self.lower[0],
            self.lower[1],
            self.lower[2],
            self.fuchs_sum
        )
    }
}

/// The six Möbius maps and the original point they send to 0 and to 1.
pub const MAPS: [(&str, usize, usize); 6] = [
    ("z", 0, 1),
    ("1-z", 1, 0),
    ("1/z", 2, 1),
    ("1/(1-z)", 2, 0),
    ("z/(z-1)", 0, 2),
    ("(z-1)/z", 1, 2),
];

pub fn apply_map(id: usize, z: C) -> C {
    let one = cr(1.0);
    match id {
        0 => z,
        1 => one - z,
        2 => one / z,
        3 => one / (one - z),
        4 => z / (z - one),
        5 => (z - one) / z,
        _ => unreachable!(),
    }
}

#[derive(Clone, Copy, Debug)]
pub struct KummerSolution {
    pub index: usize,
    pub map_id: usize,
    pub rho: C,
    pub sigma: C,
    pub a: C,
    pub b: C,
    pub c: C,
}

impl KummerSolution {
    pub fn value(&self, z: C, _a0: C, _b0: C, _c0: C) -> C {
        let pref = powc(z, self.rho) * powc(cr(1.0) - z, self.sigma);
        pref * gauss::f2f1(self.a, self.b, self.c, apply_map(self.map_id, z))
    }
    pub fn label(&self) -> String {
        format!(
            "z^({:.4})(1-z)^({:.4}) · 2F1({:.6},{:.6};{:.6}; {})",
            self.rho.re, self.sigma.re, self.a.re, self.b.re, self.c.re, MAPS[self.map_id].0
        )
    }
}

/// Generate all 24 Kummer solutions from (a,b,c).
///
/// Construction (this is the *correct* one — a naive "(Z/2)² of exponent flips" model
/// produces 24 expressions of rank 13, which the rank experiment falsifies):
/// for each Möbius map φ and each choice of which local exponent is realised at φ⁻¹(0)
/// and at φ⁻¹(1), the prefactor z^ρ(1-z)^σ is *forced* by the requirement that the whole
/// P-symbol matches, the exponent shift at ∞ being −(ρ+σ).
pub fn kummer24(a: C, b: C, c: C) -> Vec<KummerSolution> {
    let one = cr(1.0);
    let mu = c - a - b;
    let orig = [[cr(0.0), one - c], [cr(0.0), mu], [a, b]];
    let mut out = Vec::with_capacity(24);
    let mut index = 0;
    for (map_id, &(_, p0, p1)) in MAPS.iter().enumerate() {
        let pinf = 3 - p0 - p1;
        for i0 in 0..2 {
            for i1 in 0..2 {
                let e0 = orig[p0][i0];
                let e1 = orig[p1][i1];
                let mut shift = [cr(0.0); 3];
                shift[p0] = e0;
                shift[p1] = e1;
                shift[pinf] = -(e0 + e1);
                let lam = orig[p0][1 - i0] - e0; // = 1 - c'
                let c2 = one - lam;
                let a2 = orig[pinf][0] - shift[pinf];
                let b2 = orig[pinf][1] - shift[pinf];
                out.push(KummerSolution {
                    index,
                    map_id,
                    rho: shift[0],
                    sigma: shift[1],
                    a: a2,
                    b: b2,
                    c: c2,
                });
                index += 1;
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_parameters_reject_shifted_or_inconsistent_schemes() {
        let scheme = RiemannScheme::from_params(0.25, 0.5, 1.3);
        assert_eq!(
            scheme.gauss_parameters(),
            Some((cr(0.25), cr(0.5), cr(1.3)))
        );
        assert!(scheme.permute([1, 0, 2]).gauss_parameters().is_none());
        assert!(scheme.shift(0.2, 0.0).gauss_parameters().is_none());
        let mut invalid = scheme;
        invalid.lower[1] += 0.1;
        assert!(invalid.gauss_parameters().is_none());
    }
}
