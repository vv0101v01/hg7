//! Complex helpers. `C` is the only numeric type used by the whole library.
use num_complex::Complex64;

pub type C = Complex64;
pub const I: C = C { re: 0.0, im: 1.0 };
pub const ZERO: C = C { re: 0.0, im: 0.0 };
pub const ONE: C = C { re: 1.0, im: 0.0 };

#[inline]
pub fn c(re: f64, im: f64) -> C {
    C::new(re, im)
}
#[inline]
pub fn cr(re: f64) -> C {
    C::new(re, 0.0)
}

/// Lets the `pfq!` / `riemann_p!` macros accept integer literals, floats and complex values.
pub trait IntoC {
    fn into_c(self) -> C;
}
impl IntoC for f64 {
    fn into_c(self) -> C {
        cr(self)
    }
}
impl IntoC for f32 {
    fn into_c(self) -> C {
        cr(self as f64)
    }
}
impl IntoC for i32 {
    fn into_c(self) -> C {
        cr(self as f64)
    }
}
impl IntoC for i64 {
    fn into_c(self) -> C {
        cr(self as f64)
    }
}
impl IntoC for u32 {
    fn into_c(self) -> C {
        cr(self as f64)
    }
}
impl IntoC for usize {
    fn into_c(self) -> C {
        cr(self as f64)
    }
}
impl IntoC for C {
    fn into_c(self) -> C {
        self
    }
}

/// Principal-branch power, with the convention `0^0 = 1`.
#[inline]
pub fn powc(base: C, e: C) -> C {
    if base == ZERO {
        if e == ZERO { ONE } else { ZERO }
    } else {
        (e * base.ln()).exp()
    }
}

/// Is `x` (real) within `tol` of an integer?
pub fn near_int(x: f64, tol: f64) -> Option<i64> {
    let r = x.round();
    if (x - r).abs() <= tol {
        Some(r as i64)
    } else {
        None
    }
}

/// Relative error with a scale-aware denominator (never divides by ~0).
#[inline]
pub fn rel_err(got: C, want: C) -> f64 {
    let d = (got - want).norm();
    let s = want.norm().max(got.norm());
    if s < 1e-300 {
        if d < 1e-300 { 0.0 } else { d }
    } else {
        d / s
    }
}

/// Deterministic xorshift64* PRNG: reproducible experiments without external crates.
pub struct Rng(pub u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed | 1)
    }
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
    pub fn disk(&mut self, r: f64) -> C {
        let rad = r * self.unit().sqrt();
        let th = std::f64::consts::TAU * self.unit();
        C::from_polar(rad, th)
    }
}
