//! Genus-one monodromy of the Legendre family, Picard–Fuchs and mirror symmetry.
//!
//! The Legendre curve `y² = x(x−1)(x−m)` has periods satisfying
//! `m(1−m) P'' + (1−2m) P' − ¼ P = 0`, or `θ² − m(θ+½)² = 0`.
//! In the basis `(K(m), i K(1−m))`, counterclockwise loops around 0 and 1 give
//! `M₀ = [[1,0],[2,1]]` and `M₁ = [[1,−2],[0,1]]` respectively: **both** points have
//! repeated exponent zero and logarithmic (unipotent) monodromy. Their product fixes
//! `M_∞ = (M₀M₁)⁻¹ = [[−3,2],[−2,1]]`, with eigenvalue −1 at infinity.
//! The previous `M₁ = −I` had the wrong local exponents and passed a test that checked
//! only the product of hard-coded matrices.
//!
//! ## Yukawa normalization (quintic only)
//!
//! `κ(dq/dz)³` is a *trial expression* defined by [`mirror`], not an A-model coupling:
//! its pullback begins `5 + 23100q + …` instead of `5 + 2875q + …`. For the quintic the
//! additional B-model datum is `C_zzz = 5/[z³(1−3125z)]`. Dividing by the square of the
//! holomorphic period and transforming to `t = log q` gives
//! ```text
//! K_A(q) = 5 / [(1−3125z) ω₀(z)²] · [q/(z dq/dz)]³ |_(z=z(q)).
//! ```
//! [`quintic_yukawa_in_q`] implements this formula. The Lambert expansion is
//! `K_A(q) = 5 + Σ_d n_d d³ q^d/(1−q^d)`, so `[q^m]K_A = Σ_(d|m) d³ n_d`.
//! This B-model coupling is an *extra geometric input*, not a theorem inferred from a
//! failed finite search. The older search only refuted the particular trial expression.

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
    /// `θ^r ω₀ = pf_scale · z · ∏(θ+λ)ω₀`, with r = pf_roots.len().
    pub pf_scale: f64,
    pub pf_roots: &'static [f64],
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
        pf_scale: 3125.0,
        pf_roots: &[0.2, 0.4, 0.6, 0.8],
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
        pf_scale: 27.0,
        pf_roots: &[1.0 / 3.0, 2.0 / 3.0],
    }
}

/// Legendre family `Σ ((½)_n/n!)² zⁿ = ₂F₁(½,½;1;z)`; historical API name,
/// with `κ=0` used only as a trial-coupling placeholder (not a physical conifold).
pub fn conifold() -> Family {
    Family {
        name: "conifold",
        c: |n| (fact(2 * n) / (4f64.powi(n as i32) * fact(n))).powi(2) / fact(n).powi(2),
        sigma: |n| 2.0 * (harmonic(2 * n) - harmonic(n)),
        kappa: 0.0,
        z_sing: 1.0,
        pf_scale: 1.0,
        pf_roots: &[0.5, 0.5],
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

/// Mirror map and a *diagnostic trial coupling*, both as power series in `z`:
/// `q(z) = z exp(ω₁/ω₀ − log z)` and `K_trial(z) = κ (dq/dz)³`.
/// The latter is not the geometric Yukawa coupling; see [`quintic_yukawa_in_q`].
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
    if n < 2 {
        return None;
    }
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

/// Pull back the *trial* `κ(dq/dz)³` to q. This is not the geometric Yukawa coupling.
/// For the quintic it begins `5 + 23100q + …`, while the correctly normalized coupling
/// in [`quintic_yukawa_in_q`] starts `5 + 2875q + …`.
pub fn yukawa_in_q(f: Family, n: usize) -> Option<Ser> {
    let zq = invert_mirror(f, n)?;
    let (_, trial) = mirror(f, n);
    Some(compose(&trial, &zq, n))
}

/// Correctly normalized quintic Yukawa series in the flat coordinate q, to `q^(n−1)`.
/// Uses the extra geometric datum `C_zzz = 5/(z³(1−3125z))`, the holomorphic period
/// `ω₀`, and the Jacobian `dt/dz` for `t=log q`. This is not valid for other families.
/// At high orders the f64 coefficient cancellation warrants arbitrary-precision arithmetic.
pub fn quintic_yukawa_in_q(n: usize) -> Option<Ser> {
    if n < 2 {
        return None;
    }
    let f = quintic();
    let (w0, _) = periods(f, n);
    let (q, _) = mirror(f, n.checked_add(1)?);
    let q_over_z = Ser::new(q.0[1..=n].to_vec());
    let ratio = q_over_z.mul(&q.deriv(n).inv(n)?, n); // q / (z dq/dz)
    let inverse_period_sq = w0.mul(&w0, n).inv(n)?;
    let inverse_discriminant = Ser::new(vec![1.0, -1.0 / f.z_sing]).inv(n)?;
    let k_z = ratio
        .mul(&ratio, n)
        .mul(&ratio, n)
        .mul(&inverse_period_sq, n)
        .mul(&inverse_discriminant, n)
        .scale(f.kappa, n);
    let zq = invert_mirror(f, n)?;
    Some(compose(&k_z, &zq, n))
}

/// Recover the first `n−1` quintic instanton numbers from the normalized Yukawa series.
pub fn quintic_instanton_numbers(n: usize) -> Option<Vec<f64>> {
    let yukawa = quintic_yukawa_in_q(n)?;
    Some(instanton_from(&yukawa, n))
}

// Residuals and natural coefficient scales of q(z(q)) − q. High-degree quintic
// coefficients are enormous, so an *absolute* 1e3 residual may be f64 roundoff.
fn roundtrip_errors(f: Family, n: usize) -> Option<Vec<(f64, f64)>> {
    if n < 2 {
        return None;
    }
    let (q, _) = mirror(f, n);
    let zq = invert_mirror(f, n)?;
    let back = compose(&q, &zq, n);
    if q.0
        .iter()
        .chain(&zq.0)
        .chain(&back.0)
        .any(|v| !v.is_finite())
    {
        return None;
    }
    Some(
        back.0
            .iter()
            .enumerate()
            .map(|(k, actual)| {
                let expected = if k == 1 { 1.0 } else { 0.0 };
                (
                    (actual - expected).abs(),
                    q.0[k].abs().max(zq.0[k].abs()).max(1.0),
                )
            })
            .collect(),
    )
}

/// Maximum *absolute* coefficient residual of `q(z(q))−q`; useful at low order only.
pub fn roundtrip_check(f: Family, n: usize) -> f64 {
    roundtrip_errors(f, n)
        .map(|errors| errors.iter().map(|&(r, _)| r).fold(0.0f64, f64::max))
        .unwrap_or(f64::INFINITY)
}

/// Coefficientwise relative backward error, scaled by the map and inverse coefficients.
/// This remains informative when high-order coefficients dwarf f64 absolute precision.
pub fn roundtrip_relative(f: Family, n: usize) -> f64 {
    roundtrip_errors(f, n)
        .map(|errors| {
            errors
                .iter()
                .map(|&(r, scale)| r / scale)
                .fold(0.0f64, f64::max)
        })
        .unwrap_or(f64::INFINITY)
}

/// Möbius inversion of a Yukawa *Lambert* series, if the supplied coefficients are
/// from `K_A(q) = κ + Σ_d n_d d³ q^d/(1−q^d)`; returns n₁,…,n_(n−1).
///
/// Let `K_m = [q^m]K_A`. Then `K_m = Σ_(d|m) d³ n_d` and
/// `n_m = (K_m − Σ_(d|m, d<m) d³ n_d)/m³`. A round-trip of fabricated coefficients
/// only checks this inversion, not the geometric origin of the input.
pub fn instanton_from(kq: &Ser, n: usize) -> Vec<f64> {
    assert!(n <= kq.0.len(), "not enough Yukawa coefficients");
    if n == 0 {
        return Vec::new();
    }
    let mut numbers = vec![0.0f64; n];
    for m in 1..n {
        let mut residual = kq.0[m];
        for d in 1..m {
            if m.is_multiple_of(d) {
                residual -= (d as f64).powi(3) * numbers[d];
            }
        }
        numbers[m] = residual / (m as f64).powi(3);
    }
    numbers[1..].to_vec()
}

/// Exact finite Lambert coefficients `K_m = Σ_(d|m) d³ n_d` in `i128`.
/// Returns `None` on integer overflow; the leading element is `κ`.
pub fn lambert_coefficients_exact(kappa: i128, numbers: &[i128]) -> Option<Vec<i128>> {
    let len = numbers.len().checked_add(1)?;
    let mut coefficients = vec![0i128; len];
    coefficients[0] = kappa;
    for (i, &number) in numbers.iter().enumerate() {
        let degree = i + 1;
        let cube = i128::try_from(degree).ok()?.checked_pow(3)?;
        let contribution = number.checked_mul(cube)?;
        for multiple in (degree..len).step_by(degree) {
            coefficients[multiple] = coefficients[multiple].checked_add(contribution)?;
        }
    }
    Some(coefficients)
}

/// Exact inversion of integer Lambert coefficients. `None` means overflow or a
/// nonintegral n_d; integrality is an *observed arithmetic property* of the input,
/// not guaranteed for arbitrary sequences.
pub fn instanton_from_exact(coefficients: &[i128]) -> Option<Vec<i128>> {
    let mut numbers = vec![0i128; coefficients.len()];
    for m in 1..coefficients.len() {
        let mut residual = coefficients[m];
        for d in 1..m {
            if m.is_multiple_of(d) {
                let cube = i128::try_from(d).ok()?.checked_pow(3)?;
                residual = residual.checked_sub(cube.checked_mul(numbers[d])?)?;
            }
        }
        let cube = i128::try_from(m).ok()?.checked_pow(3)?;
        if residual % cube != 0 {
            return None;
        }
        numbers[m] = residual / cube;
    }
    Some(numbers.get(1..)?.to_vec())
}

/// Monodromies `(M₀, M₁, M_∞)` in the basis `(K(m), i K(1−m))`.
/// Near 0 and 1 the logarithmic terms give the off-diagonal ±2, while
/// `M₀ M₁ M_∞ = I` determines the matrix at infinity.
pub fn legendre_monodromy() -> [[[f64; 2]; 2]; 3] {
    let m0 = [[1.0, 0.0], [2.0, 1.0]];
    let m1 = [[1.0, -2.0], [0.0, 1.0]];
    let minf = [[-3.0, 2.0], [-2.0, 1.0]];
    [m0, m1, minf]
}

/// Maximum coefficientwise relative error of the Picard–Fuchs recurrence:
/// `k^r c_k = pf_scale · ∏_j(k−1+λ_j)c_(k−1)` for 1 ≤ k < n.
/// Checking each coefficient avoids hiding a wrong recurrence by evaluating at tiny z.
pub fn check_pf_coefficients(f: Family, n: usize) -> f64 {
    if n < 2 || f.pf_roots.is_empty() {
        return f64::INFINITY;
    }
    let mut worst = 0.0f64;
    for k in 1..n {
        let lhs = (k as f64).powi(f.pf_roots.len() as i32) * (f.c)(k);
        let rhs = f.pf_scale
            * f.pf_roots
                .iter()
                .map(|&root| k as f64 - 1.0 + root)
                .product::<f64>()
            * (f.c)(k - 1);
        let error = (lhs - rhs).abs() / lhs.abs().max(rhs.abs()).max(1.0);
        if !error.is_finite() {
            return f64::INFINITY;
        }
        worst = worst.max(error);
    }
    worst
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn legendre_family_period_is_ellipk() {
        // ω₀ for the Legendre family = ₂F₁(½,½;1;z) = (2/π)K(z).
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
    fn exact_lambert_inversion_uses_degree_cubes() {
        let numbers = [
            2875,
            609250,
            317206375,
            242467530000,
            229305888887625,
            248249742118022000,
        ];
        let coefficients = lambert_coefficients_exact(5, &numbers).unwrap();
        assert_eq!(coefficients[2], 4_876_875);
        assert_eq!(instanton_from_exact(&coefficients), Some(numbers.to_vec()));
        assert_eq!(instanton_from_exact(&[5, 1, 2]), None);
        assert_eq!(lambert_coefficients_exact(5, &[1, i128::MAX]), None);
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
        assert_eq!((m0[0][0] + m0[1][1], m0[1][0]), (2.0, 2.0));
        assert_eq!((m1[0][0] + m1[1][1], m1[0][1]), (2.0, -2.0));
        assert_eq!(minf[0][0] + minf[1][1], -2.0);
        assert_eq!(minf[0][0] * minf[1][1] - minf[0][1] * minf[1][0], 1.0);
    }
}
