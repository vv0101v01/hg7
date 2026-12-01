//! Euler's integral representation and tanh–sinh (double exponential) quadrature.
//!
//! ```text
//! 2F1(a,b;c;z) = Γ(c)/(Γ(b)Γ(c-b)) ∫_0^1 t^{b-1} (1-t)^{c-b-1} (1-zt)^{-a} dt,
//! ```
//! valid for Re c > Re b > 0.
//!
//! Two theorems can be *read off* the integral by a change of variable:
//!   t → 1-t   gives Pfaff's transformation (with b ↔ c-b);
//!   z = 1     collapses the integrand to a Beta integral, giving Gauss's summation theorem.
//!
//! Implementation note discovered the hard way: with an endpoint factor t^{q-1}, the
//! double-exponential tail decays like e^{-2q x}, x=(π/2)sinh u. A *fixed* cut at u≈4
//! leaves an O(e^{-0.3·52}) ≈ 1e-7 error when q=0.15. Both the cut and the arithmetic
//! must therefore be adapted to q, and everything is kept in log space.

use crate::cx::{C, cr};
use crate::gamma::gamma_quotient;

/// u-cut needed so that the neglected tail is < e^{-90} for the weakest endpoint power q.
pub fn u_cut(q_min: f64) -> f64 {
    let q = q_min.max(1e-4);
    (2.0 * 45.0 / (std::f64::consts::PI * q)).asinh().min(12.0)
}

/// tanh–sinh on [0,1]. The callback receives (log t, log(1-t), log weight) and must
/// return the *whole* contribution in log space, so nothing over- or underflows.
pub fn tanh_sinh_log(f: impl Fn(f64, f64, f64) -> C, u_max: f64, levels: usize) -> C {
    let mut prev = cr(0.0);
    let mut acc = cr(0.0);
    for level in 3..=levels.max(9) {
        let h = 0.5f64.powi(level as i32);
        let kmax = (u_max / h).ceil() as i64;
        let mut sum = cr(0.0);
        for k in -kmax..=kmax {
            let u = k as f64 * h;
            let x = std::f64::consts::FRAC_PI_2 * u.sinh();
            let (ln_t, ln_1mt) = if x >= 0.0 {
                let q = (-2.0 * x).exp();
                (-q.ln_1p(), -2.0 * x - q.ln_1p())
            } else {
                let q = (2.0 * x).exp();
                (2.0 * x - q.ln_1p(), -q.ln_1p())
            };
            let ln_cosh = if u.abs() > 20.0 {
                u.abs() - 2.0f64.ln()
            } else {
                u.cosh().ln()
            };
            let ln_w = std::f64::consts::PI.ln() + ln_cosh + ln_t + ln_1mt + h.ln();
            sum += f(ln_t, ln_1mt, ln_w);
        }
        acc = sum;
        if level >= 6 && (acc - prev).norm() < 3e-16 * acc.norm().max(1e-30) {
            break;
        }
        prev = acc;
    }
    acc
}

/// Convenience wrapper for integrands written in terms of t itself.
pub fn tanh_sinh(f: impl Fn(C, f64, f64) -> C, levels: usize) -> C {
    tanh_sinh_log(
        move |lt, lo, lw| f(cr(lt.exp()), lt, lo) * cr(lw.exp()),
        6.5,
        levels,
    )
}

/// Euler integral with the Γ normalisation, endpoint powers adapted.
pub fn euler_integral(a: C, b: C, c: C, z: C) -> C {
    let pref = gamma_quotient(&[c], &[b, c - b]);
    let u = u_cut(b.re.min((c - b).re));
    pref * tanh_sinh_log(
        move |lt, lo, lw| {
            let t = cr(lt.exp());
            let one_minus_zt = cr(1.0) - z * t;
            ((b - cr(1.0)) * cr(lt) + (c - b - cr(1.0)) * cr(lo) - a * one_minus_zt.ln() + cr(lw))
                .exp()
        },
        u,
        9,
    )
}

/// The same integral after t → 1-t: this is the *proof* of Pfaff.
pub fn euler_integral_substituted(a: C, b: C, c: C, z: C) -> C {
    let pref = gamma_quotient(&[c], &[c - b, b]);
    let w = z / (z - cr(1.0));
    let factor = crate::cx::powc(cr(1.0) - z, -a);
    let u = u_cut(b.re.min((c - b).re));
    pref * factor
        * tanh_sinh_log(
            move |lt, lo, lw| {
                let t = cr(lt.exp());
                ((c - b - cr(1.0)) * cr(lt) + (b - cr(1.0)) * cr(lo) - a * (cr(1.0) - w * t).ln()
                    + cr(lw))
                .exp()
            },
            u,
            9,
        )
}

/// Beta integral: ∫_0^1 t^{p-1}(1-t)^{q-1} dt = B(p,q).
pub fn beta_integral(p: C, q: C) -> C {
    let u = u_cut(p.re.min(q.re));
    tanh_sinh_log(
        move |lt, lo, lw| ((p - cr(1.0)) * cr(lt) + (q - cr(1.0)) * cr(lo) + cr(lw)).exp(),
        u,
        9,
    )
}

/// U(a,b,z) = 1/Γ(a) ∫_0^∞ e^{-zs} s^{a-1}(1+s)^{b-a-1} ds, via s = t/(1-t).
pub fn tricomi_integral(a: C, b: C, z: C) -> C {
    let u = u_cut(a.re);
    tanh_sinh_log(
        move |lt, lo, lw| {
            let ls = cr(lt - lo);
            let s = ls.exp();
            let l1ps = cr(-lo);
            let ljac = cr(-2.0 * lo);
            (-z * s + (a - cr(1.0)) * ls + (b - a - cr(1.0)) * l1ps + ljac + cr(lw)).exp()
        },
        u,
        9,
    ) / crate::gamma::gamma(a)
}
