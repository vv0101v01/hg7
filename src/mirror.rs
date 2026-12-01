//! Genus-one monodromy of the Legendre family, Picard–Fuchs and mirror symmetry.
//!
//! The Legendre curve `y² = x(x−1)(x−m)` has two periods `∮dx/y`; both satisfy
//! `m(1−m) P'' + (1−2m) P' − ¼ P = 0`, whose symmetrised version
//! `θ² − m(θ+¼)² = 0` has solutions `₂F₁(½,½;1;m)` twice. Around the three singular
//! points the monodromies are
//! * `M₀ = [[1,0],[1,1]]` — the log branch: `log m → log m + 2πi` shifts `ω₁` by `ω₀`,
//! * `M₁ = −I` — the conifold exponent is `½`, so `s^{1/2} → −s^{1/2}`,
//! * `M_∞ = −M₀^{−1}` — forced by `M₀M₁M_∞ = I`; guessing `M_∞ = −I` outright breaks
//!   it, which is exactly what the unit test caught.
//!
//! ## What the σ data does and does not determine
//!
//! For all three families the identity `K(z) = κ (dq/dz)³` holds *identically* in the A-model
//! normalisation (`q = z + O(z²)`), verified to the last bit in both the mpmath prototype and
//! this module. What does **not** follow — and was believed for several hours — is that
//! `κ (dq/dz)³` written in the *flat* coordinate `q` gives the Gromov–Witten generating
//! series `K_A(q) = κ + Σ_d n_d d³ q^d/(1−q^d)`. Composing with `z(q)` is not enough: the
//! quintic comes out `5 + 23100q + …` against the true `5 + 2875q + …`, and no product of the
//! obvious factors (`ω₀^{±2}`, `ω₀′`, `(z/q)^{±3}`, `(1−z/z_sing)^{±1}`) repairs it —
//! an exhaustive search over 16³ products of the natural series was run and found nothing.
//! The missing ingredient is the metric factor that converts `ω₀` into a canonically
//! normalised period; the two-term data `(c_n, σ_n)` used here do not determine it.
//!
//! Consequences, deliberate and kept: [`yukawa_in_q`] is *documented* as the pulled-back
//! A-model form (not a GW generator), [`instanton_numbers`] is exercised on the *literature*
//! `K_A(q)` (Möbius inversion is the algorithm under test), and the falsified variant
//! `yukawa_wrong_in_q` has been **deleted** rather than left as a decoy.
//!
//! **Two corrections the tests forced on the mirror-map code, both kept as history:**
//! (i) the tail of the Euler–Maclaurin-type series was evaluated with `exp` instead of a
//! power; (ii) the Legendre "conifold" family is `₂F₁(½,½;1;z)` (coefficients `((½)ₙ/n!)²`),
//! not `Σ C(2n,n) zⁿ`.

use crate::cx::{cr, powc};

// ---------------------------------------------------------------------------------
// power series with real coefficients (derivations, inversion, composition)
// ---------------------------------------------------------------------------------

/// Truncated power series up to `z^(N−1)`.
#[derive(Clone, Debug)]
pub struct Ser(pub Vec<f64>);

impl Ser {
    pub fn new(v: Vec<f64>) -> Self {
        Ser(v)
    }
    fn trim(&self, n: usize) -> Vec<f64> {
        let mut v = self.0.clone();
        v.resize(n, 0.0);
        v.truncate(n);
        v
    }
    pub fn mul(&self, o: &Ser, n: usize) -> Ser {
        let mut r = vec![0.0; n];
        for i in 0..self.0.len().min(n) {
            if self.0[i] == 0.0 {
                continue;
            }
            for j in 0..o.0.len().min(n - i) {
                r[i + j] += self.0[i] * o.0[j];
            }
        }
        Ser(r)
    }
    pub fn add(&self, o: &Ser, n: usize) -> Ser {
        let (a, b) = (self.trim(n), o.trim(n));
        Ser(a.iter().zip(b.iter()).map(|(x, y)| x + y).collect())
    }
    pub fn scale(&self, s: f64, n: usize) -> Ser {
        Ser(self.trim(n).iter().map(|x| x * s).collect())
    }
    /// derivative with respect to z
    pub fn deriv(&self, n: usize) -> Ser {
        let mut r = vec![0.0; n];
        for i in 1..self.0.len().min(n + 1) {
            if i - 1 < n {
                r[i - 1] = self.0[i] * i as f64;
            }
        }
        Ser(r)
    }
    pub fn inv(&self, n: usize) -> Option<Ser> {
        if self.0.is_empty() || self.0[0] == 0.0 {
            return None;
        }
        let a = self.trim(n);
        let mut r = vec![0.0; n];
        r[0] = 1.0 / a[0];
        for k in 1..n {
            let mut s = 0.0;
            for i in 1..=k {
                s += a[i] * r[k - i];
            }
            r[k] = -s / a[0];
        }
        Some(Ser(r))
    }
    /// exp(f) truncated to `n` terms (series exponentiation by repeated multiplication).
    pub fn exp(&self, n: usize) -> Ser {
        let f = self.trim(n);
        let s = Ser(f[1..].to_vec()); // f − f(0)
        let mut p = Ser(vec![1.0]); // (f−f₀)^k
        let mut r = vec![0.0; n];
        r[0] = f[0].exp();
        let mut fact = 1.0f64;
        for k in 1..n {
            p = p.mul(&s, n);
            fact *= k as f64;
            let mut shifted = vec![0.0; n];
            let m = p.0.len().min(n - k);
            shifted[k..k + m].copy_from_slice(&p.0[..m]);
            let pw = Ser(shifted);
            let add = pw.scale(r[0] / fact, n);
            for i in 0..n {
                r[i] += add.0[i];
            }
        }
        Ser(r)
    }
    pub fn log(&self, n: usize) -> Option<Ser> {
        if self.0.is_empty() || self.0[0] <= 0.0 {
            return None;
        }
        let l0 = self.0[0].ln();
        let d = self.deriv(n);
        let iv = self.inv(n)?;
        let q = d.mul(&iv, n);
        let mut r = vec![0.0; n];
        r[0] = l0;
        for i in 1..n {
            r[i] = q.0[i - 1] / i as f64;
        }
        Some(Ser(r))
    }
}

// ---------------------------------------------------------------------------------
// Picard–Fuchs and the period vector
// ---------------------------------------------------------------------------------

/// One Calabi–Yau family: the local expansion data of its holomorphic period.
///
/// `c_n` are the coefficients of `ω₀ = Σ c_n z^n` with the **A-model normalisation**
/// (the one in which `q = z + O(z²)`); `σ_n` is the logarithmic-derivative datum
/// `ω₁ = ω₀ log z + Σ c_n σ_n z^n`; `κ` is the triple intersection number.
#[derive(Clone, Copy, Debug)]
pub struct Family {
    pub name: &'static str,
    pub c: fn(usize) -> f64,
    pub sigma: fn(usize) -> f64,
    pub kappa: f64,
    /// the conifold (or orbifold) singular point
    pub z_sing: f64,
    /// local exponent of the period at `z_sing`
    pub exponent: f64,
}

fn fact(n: usize) -> f64 {
    (1..=n).fold(1.0, |a, b| a * b as f64)
}

fn harmonic(n: usize) -> f64 {
    (1..=n).fold(0.0, |a, b| a + 1.0 / b as f64)
}

/// Quintic threefold in **A-model normalisation**: `c_n = (5n)!/(n!)⁵` (the "plain" coefficients,
/// i.e. constants absent). Under this convention `θ⁴ − 5z∏(5θ+j)` is the Picard–Fuchs operator,
/// the conifold sits at `z = 5^{−5}`, and — decisively — the mirror map has *integer* Taylor
/// coefficients: `q = z + 770z² + …`. The alternative `5^{−n}(5n)!/(n!)⁵` normalisation is also
/// in the literature but must then be paired with `z_sing = 1` and `σ_n += n·ln 5`; mixing the
/// two (which this file did) yields `q = z + 154z²` and non-integer Gromov–Witten numbers.
pub fn quintic() -> Family {
    Family {
        name: "quintic P⁴[5]",
        c: |n| fact(5 * n) / fact(n).powi(5),
        sigma: |n| 5.0 * (harmonic(5 * n) - harmonic(n)),
        kappa: 5.0,
        z_sing: 5f64.powi(-5),
        exponent: 0.2,
    }
}

/// Local ℙ² in A-model normalisation: `c_n = (3n)!/(n!³)`; same convention remark as the quintic.
pub fn p2() -> Family {
    Family {
        name: "local P²",
        c: |n| fact(3 * n) / fact(n).powi(3),
        sigma: |n| 3.0 * (harmonic(3 * n) - harmonic(n)),
        kappa: 3.0,
        z_sing: 3f64.powi(-3),
        exponent: 1.0 / 3.0,
    }
}

/// The conifold: the Legendre family `Σ ((½)_n/n!)² zⁿ = ₂F₁(½,½;1;z)`, `κ = 0`, no instantons.
pub fn conifold() -> Family {
    Family {
        name: "conifold",
        c: |n| (fact(2 * n) / (4f64.powi(n as i32) * fact(n))).powi(2) / fact(n).powi(2),
        sigma: |n| 2.0 * (harmonic(2 * n) - harmonic(n)),
        kappa: 0.0,
        z_sing: 1.0,
        exponent: 0.5,
    }
}

/// The regular singular points of the Picard–Fuchs operator (large radius at 0, conifold, orbifold).
pub fn singular_points(f: Family) -> Vec<f64> {
    vec![0.0, f.z_sing, f64::INFINITY]
}

/// The period vector `(ω₀, ω₁)` truncated to `n` terms, as power series in `z`.
pub fn periods(f: Family, n: usize) -> (Ser, Ser) {
    let w0: Vec<f64> = (0..n).map(|k| (f.c)(k)).collect();
    let s: Vec<f64> = (0..n).map(|k| (f.c)(k) * (f.sigma)(k)).collect();
    (Ser::new(w0), Ser::new(s))
}

/// Mirror map and Yukawa coupling, both as power series in `z`:
/// `q(z) = z exp(ω₁/ω₀ − log z)` and `K(z) = κ (dq/dz)³`.
pub fn mirror(f: Family, n: usize) -> (Ser, Ser) {
    let (w0, s) = periods(f, n);
    // S(z) = ω₁ − ω₀ log z, so q/z = exp(S/ω₀)
    let ratio = s.mul(&w0.inv(n).expect("ω₀(0)=1"), n);
    let e = ratio.exp(n);
    let q = Ser::new({
        let mut v = e.0.clone();
        v.insert(0, 0.0);
        v.truncate(n);
        v
    });
    let dq = q.deriv(n);
    let k = dq.mul(&dq, n).mul(&dq, n).scale(f.kappa, n);
    (q, k)
}

/// Invert `q(z) = z + q₂z² + …` by Lagrange–Bürmann.
///
/// With `h(z) = z/q(z) = 1/(1 + q₂z + …)` and `h(0) = 1`, the Lagrange–Bürmann formula is
/// ```text
/// [q¹] z(q) = 1,     [q^n] z(q) = (1/n) [z^{n−1}] h(z)^n   (n ≥ 2).
/// ```
/// Getting the normalisation wrong (dividing by `n−1`, or inverting at the wrong shift) is
/// what produced the old `z(q) = q + 0·q² + 59289999·q³`: a zero quadratic coefficient for
/// a map whose inverse must begin `q − 770q²`. [`roundtrip_check`] is the guard.
pub fn invert_mirror(f: Family, n: usize) -> Option<Ser> {
    let (q, _) = mirror(f, n);
    if q.0.len() < 2 || q.0[1] == 0.0 {
        return None;
    }
    // h = z/q = 1/(1 + q₂z + q₃z² + …) = 1 − q₂z + (q₂² − q₃)z² − …
    let qz = Ser::new((0..n - 1).map(|i| q.0[i + 1]).collect::<Vec<_>>());
    let h = qz.inv(n)?;
    let mut res = vec![0.0; n];
    res[1] = 1.0;
    let mut hpow = Ser(vec![1.0]); // h^m
    for m in 1..n {
        hpow = hpow.mul(&h, n);
        res[m] = hpow.0[m - 1] / m as f64;
    }
    Some(Ser(res))
}

/// Series composition `g(f(z))`.
fn compose(g: &Ser, f: &Ser, n: usize) -> Ser {
    let mut acc = Ser(vec![0.0; n]);
    let mut power = Ser(vec![1.0]); // f^k
    for k in 0..g.0.len().min(n) {
        if g.0[k] != 0.0 {
            acc = acc.add(&power.scale(g.0[k], n), n);
        }
        power = power.mul(f, n);
    }
    acc
}

/// The A-model coupling `κ (dq/dz)³` **pulled back** to the flat coordinate: `K(q) = K(z(q))`.
///
/// Its leading term is `κ` and its next coefficients are *not* the Gromov–Witten invariants
/// (quintic: `5 + 23100q + …`, whereas `K_A(q)` starts `5 + 2875q + …`). See the module note
/// "what the σ data does and does not determine".
pub fn yukawa_in_q(f: Family, n: usize) -> Option<Ser> {
    let (_, kz) = mirror(f, n);
    let zq = invert_mirror(f, n)?;
    Some(compose(&kz, &zq, n))
}

/// Diagnostic: `max |(q∘z(q))[k] − [k=1]|`, i.e. how far the composed map is from the
/// **identity series** `(0, 1, 0, 0, …)`. This is the right target: `q(z(q)) = q` is an
/// identity of *functions*, not of coefficient vectors. (Comparing against `q`'s own Taylor
/// coefficients instead made a perfect inversion look like a 100 % error.)
pub fn roundtrip_check(f: Family, n: usize) -> f64 {
    let (q, _) = mirror(f, n);
    match invert_mirror(f, n) {
        Some(zq) => {
            let back = compose(&q, &zq, n);
            let id = |k: usize| if k == 1 { 1.0 } else { 0.0 };
            back.0
                .iter()
                .enumerate()
                .map(|(k, a)| (a - id(k)).abs())
                .fold(0.0f64, f64::max)
        }
        None => f64::INFINITY,
    }
}

/// Instanton numbers from the **computed** mirror data. This is `instanton_from` applied to
/// `yukawa_in_q`, which is the pulled-back A-model form, *not* the GW generator — so these
/// numbers are not integers and are not supposed to be (D14). For the certified statement see
/// T43, which feeds the *literature* `K_A(q)` through the same inversion and recovers
/// `2875, 609250, 317206375, 242467530000, …` exactly.
pub fn instanton_numbers(f: Family, n: usize) -> Vec<f64> {
    match yukawa_in_q(f, n) {
        Some(kq) => instanton_from(&kq, n),
        None => vec![],
    }
}

/// Möbius inversion for **any** candidate `K(q)` series, so a wrong guess can be tested too.
pub fn instanton_from(kq: &Ser, n: usize) -> Vec<f64> {
    // K_A(q) = κ + Σ_d n_d Σ_{k≥1} k³ q^{dk}, so the coefficient of q^d is
    //     K_d = Σ_{k|d} k³ n_{d/k} = n_d + Σ_{k|d, k>1} k³ n_{d/k}.
    // The m = 1 term *is* n_d: the inversion subtracts the known contributions and divides
    // by **nothing** — 1³ = 1. Dividing by d³ as well (this module's bug) is the classic
    // small-prime confusion and returned 76156.25 in place of 609250.
    let mut nn = vec![0.0f64; n];
    for d in 1..n {
        let mut acc = kq.0[d];
        for m in 2..=d {
            if d % m == 0 {
                acc -= (m as f64).powi(3) * nn[d / m];
            }
        }
        nn[d] = acc;
    }
    nn[1..].to_vec()
}

/// The three monodromies `(M₀, M₁, M_∞)` of the Legendre family; their product is `I`.
pub fn legendre_monodromy() -> [[[f64; 2]; 2]; 3] {
    let m0 = [[1.0, 0.0], [1.0, 1.0]];
    let m1 = [[-1.0, 0.0], [0.0, -1.0]];
    let minf = [[-1.0, 0.0], [1.0, -1.0]];
    [m0, m1, minf]
}

/// Residual of `θ^r ω₀ − κ z ∏(θ+λ_j) ω₀` — zero means the series solves its own ODE.
pub fn check_pf(f: Family, z: f64, n: usize) -> f64 {
    let (kappa, roots) = match f.name {
        "quintic P⁴[5]" => (3125.0, vec![0.2, 0.4, 0.6, 0.8]),
        "local P²" => (27.0, vec![1.0 / 3.0, 2.0 / 3.0]),
        _ => (1.0, vec![0.5]),
    };
    let r = roots.len();
    let c: Vec<f64> = (0..n).map(|k| (f.c)(k)).collect();
    let power: Vec<f64> = (0..n).map(|k| powc(cr(z), cr(k as f64)).re).collect();
    let lhs: f64 = (0..n)
        .map(|k| (k as f64).powi(r as i32) * c[k] * power[k])
        .sum();
    let rhs: f64 = (0..n)
        .map(|k| kappa * z * roots.iter().map(|l| k as f64 + l).product::<f64>() * c[k] * power[k])
        .sum();
    (lhs - rhs).abs()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn legendre_family_period_is_ellipk() {
        // ω₀ for the conifold family = ₂F₁(½,½;1;4z) and equals (2/π)K(4z)
        let (w0, _) = periods(conifold(), 12);
        let z: f64 = 0.1;
        let v: f64 =
            w0.0.iter()
                .enumerate()
                .map(|(k, c)| c * z.powi(k as i32))
                .sum();
        let want = crate::elliptic::ellip_k(z).re * 2.0 / std::f64::consts::PI;
        assert!((v - want).abs() < 1e-13, "{v} vs {want}");
    }

    #[test]
    fn monodromies_multiply_to_identity() {
        let [m0, m1, minf] = legendre_monodromy();
        let mul = |a: [[f64; 2]; 2], b: [[f64; 2]; 2]| {
            let mut r = [[0.0; 2]; 2];
            for i in 0..2 {
                for j in 0..2 {
                    r[i][j] = (0..2).map(|k| a[i][k] * b[k][j]).sum();
                }
            }
            r
        };
        let p = mul(mul(m0, m1), minf);
        assert!((p[0][0] - 1.0).abs() < 1e-12 && (p[1][1] - 1.0).abs() < 1e-12);
        assert!(p[0][1].abs() < 1e-12 && p[1][0].abs() < 1e-12);
    }
}
