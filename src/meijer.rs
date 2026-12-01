//! Meijer G: two independent evaluations of the same object.
//!
//!  (1) Mellin–Barnes contour integral
//! ```text
//! G^{m,n}_{p,q}(z) = 1/(2πi) ∫_L [∏_{j≤m}Γ(b_j-s) ∏_{j≤n}Γ(1-a_j+s)]
//!                              / [∏_{j>m}Γ(1-b_j+s) ∏_{j>n}Γ(a_j-s)] z^s ds
//! ```
//!  (2) Slater's theorem: the sum of the residues, i.e. a finite sum of pF_{q-1}'s.
//!
//! Agreement of (1) and (2) with the Γ-quotient normalisation is what *certifies* the
//! identification 2F1(a,b;c;z) = Γ(c)/(Γ(a)Γ(b)) · G^{1,2}_{2,2}(-z | 1-a,1-b ; 0,1-c).

use crate::cx::{C, cr, powc};
use crate::gamma::{gamma_quotient, log_gamma};
use crate::{confluent, gauss, series::Pfq};

#[derive(Clone, Debug)]
pub struct MeijerG {
    pub m: usize,
    pub n: usize,
    pub a: Vec<C>,
    pub b: Vec<C>,
}

impl MeijerG {
    pub fn p(&self) -> usize {
        self.a.len()
    }
    pub fn q(&self) -> usize {
        self.b.len()
    }

    /// Slater expansion (valid when no two b_j, j ≤ m, differ by an integer).
    pub fn slater(&self, z: C) -> C {
        let (m, n, p, q) = (self.m, self.n, self.p(), self.q());
        let sign = if (p as i64 - m as i64 - n as i64).rem_euclid(2) == 0 {
            1.0
        } else {
            -1.0
        };
        let mut total = cr(0.0);
        for h in 0..m {
            let bh = self.b[h];
            let mut num: Vec<C> = Vec::new();
            let mut den: Vec<C> = Vec::new();
            for j in 0..m {
                if j != h {
                    num.push(self.b[j] - bh);
                }
            }
            for j in 0..n {
                num.push(cr(1.0) + bh - self.a[j]);
            }
            for j in m..q {
                den.push(cr(1.0) + bh - self.b[j]);
            }
            for j in n..p {
                den.push(self.a[j] - bh);
            }
            let coeff = gamma_quotient(&num, &den);
            let ia: Vec<C> = (0..p).map(|j| cr(1.0) + bh - self.a[j]).collect();
            let ib: Vec<C> = (0..q)
                .filter(|&j| j != h)
                .map(|j| cr(1.0) + bh - self.b[j])
                .collect();
            let inner = inner_pfq(&ia, &ib, cr(sign) * z);
            total += coeff * powc(z, bh) * inner;
        }
        total
    }

    /// Contour abscissa σ and its distance d to the nearest pole. The trapezoidal rule on
    /// a vertical line has error ≈ e^{−2πd/h}: **h must be chosen from d**, not fixed.
    pub fn contour(&self) -> (f64, f64) {
        let hi = self.b[..self.m]
            .iter()
            .map(|x| x.re)
            .fold(f64::INFINITY, f64::min);
        let lo = self.a[..self.n]
            .iter()
            .map(|x| x.re - 1.0)
            .fold(f64::NEG_INFINITY, f64::max);
        let sigma = if lo.is_finite() && hi.is_finite() {
            0.5 * (lo + hi)
        } else if hi.is_finite() {
            hi - 0.5
        } else if lo.is_finite() {
            lo + 0.5
        } else {
            0.0
        };
        let d = (hi - sigma).min(sigma - lo).max(1e-3);
        (sigma, d)
    }

    /// Vertical Mellin–Barnes contour, trapezoidal rule (spectrally accurate).
    pub fn mellin_barnes(&self, z: C, half_width: f64, h: f64) -> C {
        let (m, n) = (self.m, self.n);
        let (sigma, _) = self.contour();
        let lnz = z.ln();
        let integrand = |t: f64| -> C {
            let s = cr(sigma) + cr(t) * C::new(0.0, 1.0);
            let mut lg = cr(0.0);
            for j in 0..m {
                lg += log_gamma(self.b[j] - s);
            }
            for j in 0..n {
                lg += log_gamma(cr(1.0) - self.a[j] + s);
            }
            for j in m..self.q() {
                lg -= log_gamma(cr(1.0) - self.b[j] + s);
            }
            for j in n..self.p() {
                lg -= log_gamma(self.a[j] - s);
            }
            (lg + s * lnz).exp()
        };
        let kmax = (half_width / h).ceil() as i64;
        let mut sum = integrand(0.0);
        for k in 1..=kmax {
            let t = k as f64 * h;
            sum += integrand(t) + integrand(-t);
        }
        sum * cr(h / std::f64::consts::TAU)
    }

    /// Adaptive contour quadrature: h from the pole distance (aliasing error e^{−2πd/h}),
    /// half-width from the sector decay rate δ (truncation error e^{−δπT}).
    pub fn mb(&self, z: C) -> C {
        let (_, d) = self.contour();
        let delta = self.sector_delta().max(0.05);
        // effective decay along the contour is e^{-(δπ-|arg z|)|t|}
        let rate = (delta * std::f64::consts::PI - z.arg().abs()).max(0.05);
        let h = (std::f64::consts::TAU * d / 38.0).min(0.25);
        let hw = (42.0 / rate).min(2000.0);
        self.mellin_barnes(z, hw, h)
    }

    /// Inversion: G^{m,n}_{p,q}(z | a; b) = G^{n,m}_{q,p}(1/z | 1-b; 1-a).
    pub fn inverted(&self) -> MeijerG {
        MeijerG {
            m: self.n,
            n: self.m,
            a: self.b.iter().map(|x| cr(1.0) - *x).collect(),
            b: self.a.iter().map(|x| cr(1.0) - *x).collect(),
        }
    }

    /// 2F1(a,b;c;z) = Γ(c)/(Γ(a)Γ(b)) G^{1,2}_{2,2}(-z | 1-a,1-b ; 0,1-c)
    pub fn from_2f1(a: C, b: C, c: C) -> (MeijerG, C) {
        (
            MeijerG {
                m: 1,
                n: 2,
                a: vec![cr(1.0) - a, cr(1.0) - b],
                b: vec![cr(0.0), cr(1.0) - c],
            },
            gamma_quotient(&[c], &[a, b]),
        )
    }

    /// 1F1(a;b;z) = Γ(b)/Γ(a) G^{1,1}_{1,2}(-z | 1-a ; 0,1-b)
    pub fn from_1f1(a: C, b: C) -> (MeijerG, C) {
        (
            MeijerG {
                m: 1,
                n: 1,
                a: vec![cr(1.0) - a],
                b: vec![cr(0.0), cr(1.0) - b],
            },
            gamma_quotient(&[b], &[a]),
        )
    }
}

impl MeijerG {
    /// Half-angle of the sector where the vertical Mellin–Barnes contour converges:
    /// |arg z| < δπ with δ = m+n−(p+q)/2. **Discovered numerically**: at δπ the integrand
    /// loses its exponential decay and the truncation error becomes O(1).
    pub fn sector_delta(&self) -> f64 {
        self.m as f64 + self.n as f64 - (self.p() + self.q()) as f64 / 2.0
    }
}

/// Meijer-G evaluation of 2F1 with the argument first moved into the convergence sector
/// (δ = 1, so only the ray z > 0 is forbidden, where −z sits on the cut).
pub fn mb_2f1(a: C, b: C, c: C, z: C) -> C {
    let real_pos = z.im.abs() < 1e-13 && z.re > 0.0;
    if !real_pos {
        let (g, pref) = MeijerG::from_2f1(a, b, c);
        return g.mb(-z) * pref;
    }
    if z.re < 1.0 {
        // Pfaff: the new argument w = z/(z-1) is negative, so −w > 0 is inside the sector
        let w = z / (z - cr(1.0));
        let (g, pref) = MeijerG::from_2f1(a, c - b, c);
        powc(cr(1.0) - z, -a) * g.mb(-w) * pref
    } else if (z.re - 1.0).abs() < 1e-13 {
        gauss::at_one(a, b, c)
    } else {
        let w = cr(1.0) / z;
        let t1 = gamma_quotient(&[c, b - a], &[b, c - a])
            * powc(-z, -a)
            * mb_2f1(a, a - c + cr(1.0), a - b + cr(1.0), w);
        let t2 = gamma_quotient(&[c, a - b], &[a, c - b])
            * powc(-z, -b)
            * mb_2f1(b, b - c + cr(1.0), b - a + cr(1.0), w);
        t1 + t2
    }
}

/// Meijer-G evaluation of 1F1 (δ = 1/2: the argument must have positive real part).
pub fn mb_1f1(a: C, b: C, z: C) -> C {
    if z.re > 0.0 {
        let (g, pref) = MeijerG::from_1f1(b - a, b);
        z.exp() * g.mb(z) * pref
    } else {
        let (g, pref) = MeijerG::from_1f1(a, b);
        g.mb(-z) * pref
    }
}

fn inner_pfq(a: &[C], b: &[C], z: C) -> C {
    match (a.len(), b.len()) {
        (0, 0) => z.exp(),
        (1, 1) => confluent::m1f1(a[0], b[0], z),
        (2, 1) => gauss::f2f1(a[0], a[1], b[0], z),
        (1, 0) => powc(cr(1.0) - z, -a[0]),
        _ => Pfq::new(a, b).eval(z).value,
    }
}
