//! The hypergeometric differential equation as a first-class object.
//!
//! ```text
//! z(1-z) w'' + [c-(a+b+1)z] w' - ab w = 0
//! ```
//!
//! Because P(z)=z(1-z) is quadratic and Q(z)=c-(a+b+1)z is linear, differentiating the
//! equation n times gives a **two-term recurrence for the Taylor coefficients** at any
//! regular point z0:
//!
//! ```text
//! t_{n+2} = -[ (n P' + Q)(n+1) t_{n+1} + (n(n-1)P''/2 + n Q' + R) t_n ] / (P (n+1)(n+2))
//! ```
//!
//! This is the engine behind algorithm A4 (path continuation) and A7 (monodromy): it needs
//! no Γ-functions, no connection formula, no case distinction for degenerate parameters.

use crate::cx::{C, cr};
use crate::linalg::Mat2;

#[derive(Clone, Copy, Debug)]
pub struct Hode {
    pub a: C,
    pub b: C,
    pub c: C,
}

impl Hode {
    pub fn new(a: C, b: C, c: C) -> Self {
        Hode { a, b, c }
    }
    /// Local exponents (Frobenius) at 0, 1, ∞.
    pub fn exponents(&self) -> [[C; 2]; 3] {
        [
            [cr(0.0), cr(1.0) - self.c],
            [cr(0.0), self.c - self.a - self.b],
            [self.a, self.b],
        ]
    }
    /// Fuchs relation: the six exponents sum to 1.
    pub fn fuchs_sum(&self) -> C {
        self.exponents().iter().flatten().copied().sum()
    }
    /// Exponent differences (λ at 0, μ at 1, ν at ∞).
    pub fn differences(&self) -> [C; 3] {
        [cr(1.0) - self.c, self.c - self.a - self.b, self.b - self.a]
    }

    /// Taylor coefficients of the solution with w(z0)=w, w'(z0)=wp.
    pub fn taylor(&self, z0: C, w: C, wp: C, n: usize) -> Vec<C> {
        let p = z0 * (cr(1.0) - z0);
        let dp = cr(1.0) - cr(2.0) * z0;
        let ddp = cr(-2.0);
        let q = self.c - (self.a + self.b + cr(1.0)) * z0;
        let dq = -(self.a + self.b + cr(1.0));
        let r = -(self.a * self.b);
        let mut t = vec![cr(0.0); n];
        if n == 0 {
            return t;
        }
        t[0] = w;
        if n == 1 {
            return t;
        }
        t[1] = wp;
        for k in 0..n - 2 {
            let kk = cr(k as f64);
            let num = (kk * dp + q) * cr(k as f64 + 1.0) * t[k + 1]
                + (kk * (kk - cr(1.0)) * ddp * cr(0.5) + kk * dq + r) * t[k];
            t[k + 2] = -num / (p * cr((k + 1) as f64) * cr((k + 2) as f64));
        }
        t
    }

    /// One Taylor step of size h. Returns (w, w') at z0+h.
    pub fn step(&self, z0: C, w: C, wp: C, h: C) -> (C, C) {
        let dist = z0.norm().min((z0 - cr(1.0)).norm()).max(1e-12);
        let ratio = (h.norm() / dist).min(0.95);
        let n = ((-36.0 / ratio.max(1e-6).ln()).ceil() as usize).clamp(12, 90);
        let t = self.taylor(z0, w, wp, n);
        let mut hv = cr(1.0);
        let mut sv = cr(0.0);
        let mut sd = cr(0.0);
        for (k, tk) in t.iter().enumerate() {
            sv += *tk * hv;
            if k >= 1 {
                sd += *tk * cr(k as f64) * hv / h;
            }
            hv *= h;
        }
        (sv, sd)
    }

    /// Continue (w,w') along a polyline. Step length is a fixed fraction of the distance
    /// to the nearest singular point, so the Taylor series always converges geometrically.
    pub fn transport(&self, path: &[C], w: C, wp: C) -> (C, C) {
        let (mut w, mut wp) = (w, wp);
        let mut z = path[0];
        for &target in &path[1..] {
            let mut remaining = target - z;
            let mut guard = 0;
            while remaining.norm() > 1e-15 && guard < 100_000 {
                guard += 1;
                let dist = z.norm().min((z - cr(1.0)).norm()).max(1e-9);
                let step_len = (0.55 * dist).min(remaining.norm());
                let h = remaining * cr(step_len / remaining.norm());
                let (nw, nwp) = self.step(z, w, wp, h);
                w = nw;
                wp = nwp;
                z += h;
                remaining = target - z;
            }
            z = target;
        }
        (w, wp)
    }

    /// Fundamental matrix transport with Y(path[0]) = I. The result *is* the monodromy
    /// matrix of the closed path in the "initial value at the base point" basis.
    pub fn transport_matrix(&self, path: &[C]) -> Mat2 {
        let (w1, w1p) = self.transport(path, cr(1.0), cr(0.0));
        let (w2, w2p) = self.transport(path, cr(0.0), cr(1.0));
        Mat2 {
            m: [[w1, w2], [w1p, w2p]],
        }
    }

    /// Residual of the ODE for a candidate solution sampled with its derivatives.
    pub fn residual(&self, z: C, w: C, wp: C, wpp: C) -> C {
        z * (cr(1.0) - z) * wpp + (self.c - (self.a + self.b + cr(1.0)) * z) * wp
            - self.a * self.b * w
    }
}

/// Circle polyline around `center`, `n` segments, starting at angle `theta0`,
/// `turns` full turns (negative = clockwise).
pub fn circle(center: C, radius: f64, theta0: f64, turns: f64, n: usize) -> Vec<C> {
    (0..=n)
        .map(|i| {
            let th = theta0 + turns * std::f64::consts::TAU * (i as f64 / n as f64);
            center + C::from_polar(radius, th)
        })
        .collect()
}

/// A straight path that detours into the upper (or lower) half plane when the segment
/// would run into the singular points 0 or 1. This fixes the branch for real z > 1:
/// approaching from above gives F(a,b;c;z+i0).
pub fn safe_path(from: C, to: C) -> Vec<C> {
    let mut bad = false;
    for i in 0..=40 {
        let t = i as f64 / 40.0;
        let p = from + (to - from) * cr(t);
        if p.norm() < 0.25 || (p - cr(1.0)).norm() < 0.25 {
            bad = true;
            break;
        }
    }
    if !bad {
        return vec![from, to];
    }
    let side = if to.im < -1e-12 { -1.0 } else { 1.0 };
    let mid = (from + to) * cr(0.5);
    let detour = C::new(mid.re.clamp(0.5, 1.5), side * 0.9);
    vec![
        from,
        C::new(from.re, side * 0.9),
        detour,
        C::new(to.re, side * 0.9),
        to,
    ]
}
