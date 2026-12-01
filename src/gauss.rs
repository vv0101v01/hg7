//! Gauss 2F1 on the whole complex plane, with the strategy that the computation selects.
//!
//! The six Möbius maps {z, 1-z, 1/z, 1/(1-z), z/(z-1), (z-1)/z} form an S3-action.
//! Experiment D3 shows that min over the orbit of |w| reaches **1** exactly at z = e^{±iπ/3},
//! so no Möbius map can bring those points inside the unit disk. That obstruction is what
//! forces the Taylor/ODE algorithm A4 — it is not an implementation detail, it is a theorem.

use crate::cx::{C, cr, near_int, powc};
use crate::gamma::{digamma, gamma_quotient};
use crate::ode::{Hode, safe_path};
use crate::pochhammer::termination_degree;
use crate::series::{Eval, Pfq};

/// Direct series (only for |z| < 1 or terminating).
pub fn series(a: C, b: C, c: C, z: C) -> Eval {
    Pfq::new(&[a, b], &[c]).eval(z)
}

/// Pfaff:  F(a,b;c;z) = (1-z)^{-a} F(a,c-b;c; z/(z-1))
pub fn pfaff(a: C, b: C, c: C, z: C) -> Eval {
    let w = z / (z - cr(1.0));
    let inner = series(a, c - b, c, w);
    Eval {
        value: powc(cr(1.0) - z, -a) * inner.value,
        terms: inner.terms,
        strategy: "Pfaff",
        condition: inner.condition,
    }
}

/// Euler: F(a,b;c;z) = (1-z)^{c-a-b} F(c-a,c-b;c;z)
pub fn euler(a: C, b: C, c: C, z: C) -> Eval {
    let inner = series(c - a, c - b, c, z);
    Eval {
        value: powc(cr(1.0) - z, c - a - b) * inner.value,
        terms: inner.terms,
        strategy: "Euler",
        condition: inner.condition,
    }
}

/// Connection formula at z = 1 (requires c-a-b ∉ Z).
pub fn conn_one_minus_z(a: C, b: C, c: C, z: C) -> Eval {
    let w = cr(1.0) - z;
    let t1 = gamma_quotient(&[c, c - a - b], &[c - a, c - b])
        * series(a, b, a + b - c + cr(1.0), w).value;
    let t2 = gamma_quotient(&[c, a + b - c], &[a, b])
        * powc(w, c - a - b)
        * series(c - a, c - b, c - a - b + cr(1.0), w).value;
    Eval {
        value: t1 + t2,
        terms: 0,
        strategy: "conn(1-z)",
        condition: 1.0,
    }
}

/// Connection formula at z = ∞ (requires a-b ∉ Z).
pub fn conn_inv_z(a: C, b: C, c: C, z: C) -> Eval {
    let w = cr(1.0) / z;
    let t1 = gamma_quotient(&[c, b - a], &[b, c - a])
        * powc(-z, -a)
        * series(a, a - c + cr(1.0), a - b + cr(1.0), w).value;
    let t2 = gamma_quotient(&[c, a - b], &[a, c - b])
        * powc(-z, -b)
        * series(b, b - c + cr(1.0), b - a + cr(1.0), w).value;
    Eval {
        value: t1 + t2,
        terms: 0,
        strategy: "conn(1/z)",
        condition: 1.0,
    }
}

/// Logarithmic case c = a+b (DLMF 15.8.10), |1-z| < 1.
pub fn log_case(a: C, b: C, z: C) -> Eval {
    let w = cr(1.0) - z;
    let pref = gamma_quotient(&[a + b], &[a, b]);
    let mut term = cr(1.0);
    let mut sum = cr(0.0);
    let lnw = w.ln();
    for n in 0..400 {
        let nn = cr(n as f64);
        let bracket = cr(2.0) * digamma(nn + cr(1.0)) - digamma(a + nn) - digamma(b + nn) - lnw;
        let add = term * bracket;
        sum += add;
        if n > 3 && add.norm() < 2e-16 * sum.norm() {
            return Eval {
                value: pref * sum,
                terms: n,
                strategy: "log(c=a+b)",
                condition: 1.0,
            };
        }
        term *= (a + nn) * (b + nn) / (nn + cr(1.0)).powi(2) * w;
    }
    Eval {
        value: pref * sum,
        terms: 400,
        strategy: "log(c=a+b)",
        condition: 1.0,
    }
}

/// **Falsified idea, kept for the record.** Shifting a by an integer preserves a-b, so
/// the contiguous relation can never remove the a-b ∈ Z degeneracy of the 1/z connection
/// formula. The numerical experiment (D8) shows this immediately: every shifted pair is
/// still degenerate and the Γ-quotients hit a pole.
pub fn contiguity_shift_preserves_degeneracy(a: C, b: C) -> bool {
    let m = a - b;
    let is_int = |x: C| x.im.abs() < 1e-12 && (x.re - x.re.round()).abs() < 1e-12;
    is_int(m) && is_int(m + cr(1.0)) && is_int(m - cr(1.0))
}

/// Degenerate 1/z connection (a-b ∈ Z): symmetric perturbation + Richardson in ε².
/// F(a+ε) and F(a-ε) are both non-degenerate; their average is F + O(ε²) because F is
/// analytic in a. Each evaluation amplifies round-off by 1/ε, so ε must not be too small:
/// ε = 0.02 … 0.00125 with four Richardson rounds balances truncation against cancellation.
pub fn conn_inv_z_degenerate(a: C, b: C, c: C, z: C) -> Eval {
    let mut eps = 0.02;
    let mut vals: Vec<C> = Vec::new();
    for _ in 0..5 {
        let g = cr(0.5)
            * (conn_inv_z(a + cr(eps), b, c, z).value + conn_inv_z(a - cr(eps), b, c, z).value);
        vals.push(g);
        eps *= 0.5;
    }
    let mut table = vals;
    let mut k = 1.0;
    while table.len() > 1 {
        let f = 4.0f64.powf(k);
        table = (0..table.len() - 1)
            .map(|i| (table[i + 1] * cr(f) - table[i]) / cr(f - 1.0))
            .collect();
        k += 1.0;
    }
    Eval {
        value: table[0],
        terms: 0,
        strategy: "conn(1/z)+Richardson",
        condition: 1.0,
    }
}

/// Taylor/ODE continuation from z0 = 0.4 (algorithm A4). Works for every parameter set
/// with c ∉ Z_{≤0}, including all degenerate cases and the Möbius-obstructed points.
pub fn taylor_continue(a: C, b: C, c: C, z: C) -> Eval {
    let ode = Hode::new(a, b, c);
    let z0 = cr(0.4);
    let w0 = series(a, b, c, z0).value;
    let wp0 = a * b / c * series(a + cr(1.0), b + cr(1.0), c + cr(1.0), z0).value;
    let path = safe_path(z0, z);
    let (w, _) = ode.transport(&path, w0, wp0);
    Eval {
        value: w,
        terms: 0,
        strategy: "Taylor-ODE",
        condition: 1.0,
    }
}

/// Gauss's summation theorem: F(a,b;c;1) = Γ(c)Γ(c-a-b)/(Γ(c-a)Γ(c-b)), Re(c-a-b) > 0.
pub fn at_one(a: C, b: C, c: C) -> C {
    gamma_quotient(&[c, c - a - b], &[c - a, c - b])
}

/// The dispatcher: pick the cheapest *valid* representation.
pub fn eval(a: C, b: C, c: C, z: C) -> Eval {
    let one = cr(1.0);
    if z == C::new(0.0, 0.0) {
        return Eval {
            value: one,
            terms: 0,
            strategy: "exact(z=0)",
            condition: 1.0,
        };
    }
    if let Some(d) = termination_degree(&[a, b]) {
        let mut e = Pfq::new(&[a, b], &[c]).eval(z);
        e.strategy = "polynomial";
        let _ = d;
        return e;
    }
    if (c - a).norm() < 1e-13 {
        return Eval {
            value: powc(one - z, -b),
            terms: 0,
            strategy: "exact(c=a)",
            condition: 1.0,
        };
    }
    if (c - b).norm() < 1e-13 {
        return Eval {
            value: powc(one - z, -a),
            terms: 0,
            strategy: "exact(c=b)",
            condition: 1.0,
        };
    }
    let az = z.norm();
    let wp = (z / (z - one)).norm();
    let om = (one - z).norm();
    let m = c - a - b;
    let m_int = m.im.abs() < 1e-10 && near_int(m.re, 1e-8).is_some();
    let dab = a - b;
    let dab_int = dab.im.abs() < 1e-10 && near_int(dab.re, 1e-8).is_some();

    if az <= 0.8 {
        // Euler improves the tail when Re(c-a-b) < 0
        if m.re < -0.5 && az > 0.4 {
            return euler(a, b, c, z);
        }
        return series(a, b, c, z);
    }
    if wp <= 0.8 {
        return pfaff(a, b, c, z);
    }
    if om <= 0.8 {
        if !m_int {
            return conn_one_minus_z(a, b, c, z);
        }
        if m.norm() < 1e-8 {
            return log_case(a, b, z);
        }
        return taylor_continue(a, b, c, z);
    }
    if az >= 1.25 {
        if !dab_int {
            return conn_inv_z(a, b, c, z);
        }
        return conn_inv_z_degenerate(a, b, c, z);
    }
    taylor_continue(a, b, c, z)
}

/// Plain value.
#[inline]
pub fn f2f1(a: C, b: C, c: C, z: C) -> C {
    eval(a, b, c, z).value
}

/// `f2f1!(a, b; c; z)`
#[macro_export]
macro_rules! f2f1 {
    ($a:expr, $b:expr; $c:expr; $z:expr) => {
        $crate::gauss::f2f1(
            $crate::cx::IntoC::into_c($a),
            $crate::cx::IntoC::into_c($b),
            $crate::cx::IntoC::into_c($c),
            $crate::cx::IntoC::into_c($z),
        )
    };
}
