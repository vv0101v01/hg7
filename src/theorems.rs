//! Computational checks registered by `#[theorem]`. The macro emits a test and
//! metadata; passing finite samples is regression evidence, not a proof of a
//! universally quantified identity. Exact finite identities and derivations are
//! documented separately from their floating-point checks.

use crate::check::Check;
use crate::cx::{C, Rng, c, cr, powc, rel_err};
use crate::gamma::gamma_quotient;
use crate::meijer::{MeijerG, mb_1f1, mb_2f1};
use crate::pochhammer::pochhammer;
use crate::series::Pfq;
use crate::{
    confluent, elliptic, euler, gauss, lseries, mirror, monodromy, ode::Hode, orthopoly, riemann,
    riemann_p,
};
use hypergeom_macros::{theorem, theorems};

fn samples(n: usize, seed: u64) -> impl Iterator<Item = (C, C, C, C)> {
    let mut rng = Rng::new(seed);
    (0..n).map(move |_| {
        let a = c(rng.range(0.15, 1.3), rng.range(-0.25, 0.25));
        let b = c(rng.range(0.15, 1.3), rng.range(-0.25, 0.25));
        let cc = c(rng.range(1.4, 2.8), rng.range(-0.2, 0.2));
        let z = rng.disk(0.6);
        (a, b, cc, z)
    })
}

#[theorem(
    id = "T1",
    title = "波赫哈默符號 = Γ 商",
    tol = 2e-12,
    statement = "(a)_n = Γ(a+n)/Γ(a)，對複數 a 與 Re a ≤ 0 的位移引理皆成立"
)]
pub fn t1_pochhammer() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(11);
    for _ in 0..60 {
        let a = c(rng.range(-4.0, 4.0), rng.range(-2.0, 2.0));
        for n in [1usize, 7, 39, 40, 41, 90] {
            let p = pochhammer(a, n);
            let g = gamma_quotient(&[a + cr(n as f64)], &[a]);
            k.cmp(p, g, &format!("a={a}, n={n}"));
        }
    }
    k.note("Re a ≤ 0 時先取出有限多個左半平面因子，剩餘部分用 log Γ 差；分支自動正確。");
    k
}

#[theorem(
    id = "T2",
    title = "項比遞迴的普適性",
    tol = 5e-12,
    statement = "0F0(; ;z)=e^z、1F0(a;;z)=(1-z)^(-a)、0F1(;ν+1;-x²/4) 給出 Bessel J"
)]
pub fn t2_universal_recurrence() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(12);
    for _ in 0..40 {
        let z = rng.disk(3.0);
        k.cmp(Pfq::new(&[], &[]).eval(z).value, z.exp(), "0F0");
        let a = cr(rng.range(0.2, 2.0));
        let w = rng.disk(0.7);
        k.cmp(
            Pfq::new(&[a], &[]).eval(w).value,
            powc(cr(1.0) - w, -a),
            "1F0",
        );
        let nu = rng.range(-0.4, 3.0);
        let x = rng.range(0.1, 6.0);
        k.cmp(
            confluent::bessel_j(cr(nu), cr(x)),
            cr(confluent::bessel_j_series(nu, x)),
            "J_nu",
        );
    }
    k
}

#[theorem(
    id = "T3",
    title = "高斯求和定理",
    tol = 5e-12,
    statement = "2F1(a,b;c;1) = Γ(c)Γ(c-a-b)/(Γ(c-a)Γ(c-b))，Re(c-a-b)>0"
)]
pub fn t3_gauss_summation() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(13);
    for _ in 0..60 {
        let a = cr(rng.range(0.1, 0.8));
        let b = cr(rng.range(0.1, 0.8));
        let cc = cr(a.re + b.re + rng.range(0.15, 1.5));
        let closed = gauss::at_one(a, b, cc);
        k.cmp(gauss::f2f1(a, b, cc, cr(1.0)), closed, "z=1 via connection");
        // independent route: Euler integral at z=1 is a Beta integral
        let beta_route = gamma_quotient(&[cc], &[b, cc - b]) * euler::beta_integral(b, cc - b - a);
        k.cmp(beta_route, closed, "z=1 via Beta integral");
    }
    k.note("證明由歐拉積分在 z=1 退化為 Beta 積分直接讀出：∫t^{b-1}(1-t)^{c-b-a-1} = B(b,c-a-b)。");
    k
}

#[theorem(
    id = "T4",
    title = "普法夫變換",
    tol = 5e-12,
    statement = "2F1(a,b;c;z) = (1-z)^(-a) 2F1(a,c-b;c;z/(z-1))"
)]
pub fn t4_pfaff() -> Check {
    let mut k = Check::new();
    for (a, b, cc, z) in samples(80, 14) {
        let lhs = gauss::f2f1(a, b, cc, z);
        let rhs = powc(cr(1.0) - z, -a) * gauss::f2f1(a, cc - b, cc, z / (z - cr(1.0)));
        k.cmp(lhs, rhs, &format!("z={z}"));
        let rhs2 = powc(cr(1.0) - z, -b) * gauss::f2f1(cc - a, b, cc, z / (z - cr(1.0)));
        k.cmp(lhs, rhs2, &format!("z={z} (b-variant)"));
    }
    k
}

#[theorem(
    id = "T5",
    title = "歐拉變換",
    tol = 5e-12,
    statement = "2F1(a,b;c;z) = (1-z)^(c-a-b) 2F1(c-a,c-b;c;z)"
)]
pub fn t5_euler() -> Check {
    let mut k = Check::new();
    for (a, b, cc, z) in samples(80, 15) {
        let lhs = gauss::f2f1(a, b, cc, z);
        let rhs = powc(cr(1.0) - z, cc - a - b) * gauss::f2f1(cc - a, cc - b, cc, z);
        k.cmp(lhs, rhs, &format!("z={z}"));
    }
    k
}

#[theorem(
    id = "T6",
    title = "z→1-z 連接公式",
    tol = 5e-11,
    statement = "F(a,b;c;z) = Γ(c)Γ(c-a-b)/(Γ(c-a)Γ(c-b))·F(a,b;a+b-c+1;1-z) + (1-z)^(c-a-b)Γ(c)Γ(a+b-c)/(Γ(a)Γ(b))·F(c-a,c-b;c-a-b+1;1-z)"
)]
pub fn t6_connection_one() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(16);
    for _ in 0..60 {
        let a = c(rng.range(0.2, 0.9), rng.range(-0.2, 0.2));
        let b = c(rng.range(0.2, 0.9), rng.range(-0.2, 0.2));
        let cc = c(rng.range(1.3, 2.4), rng.range(-0.2, 0.2));
        let z = c(rng.range(0.55, 0.95), rng.range(-0.25, 0.25));
        k.cmp(
            gauss::conn_one_minus_z(a, b, cc, z).value,
            gauss::taylor_continue(a, b, cc, z).value,
            &format!("z={z}"),
        );
    }
    k
}

#[theorem(
    id = "T7",
    title = "z→1/z 連接公式",
    tol = 5e-11,
    statement = "F(a,b;c;z) = Γ(c)Γ(b-a)/(Γ(b)Γ(c-a))(-z)^(-a)F(a,1-c+a;1-b+a;1/z) + Γ(c)Γ(a-b)/(Γ(a)Γ(c-b))(-z)^(-b)F(b,1-c+b;1-a+b;1/z)"
)]
pub fn t7_connection_infinity() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(17);
    for _ in 0..60 {
        let a = c(rng.range(0.2, 0.9), rng.range(-0.2, 0.2));
        let b = c(rng.range(1.1, 1.9), rng.range(-0.2, 0.2));
        let cc = c(rng.range(2.1, 3.2), rng.range(-0.2, 0.2));
        let z = C::from_polar(rng.range(1.4, 6.0), rng.range(-2.5, 2.5));
        k.cmp(
            gauss::conn_inv_z(a, b, cc, z).value,
            gauss::taylor_continue(a, b, cc, z).value,
            &format!("z={z}"),
        );
    }
    k.note("實軸 z>1 取 z+i0 分支：(-z)^(-a) = |z|^(-a) e^{iπa}，與上半平面 Taylor 路徑一致。");
    k
}

#[theorem(
    id = "T8",
    title = "庫默爾變換（合流）",
    tol = 5e-12,
    statement = "M(a,b,z) = e^z M(b-a,b,-z)"
)]
pub fn t8_kummer_transform() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(18);
    for _ in 0..60 {
        let a = cr(rng.range(0.2, 2.0));
        let b = cr(rng.range(2.2, 4.0));
        let z = c(rng.range(-12.0, 12.0), rng.range(-6.0, 6.0));
        k.cmp(
            confluent::m1f1(a, b, z),
            z.exp() * confluent::m1f1(b - a, b, -z),
            &format!("z={z}"),
        );
    }
    k
}

#[theorem(
    id = "T9",
    title = "合流極限",
    tol = 5e-3,
    statement = "lim_{b→∞} 2F1(a,b;c;z/b) = 1F1(a;c;z)，誤差 O(1/b)"
)]
pub fn t9_confluence() -> Check {
    let mut k = Check::new();
    let mut prev = f64::NAN;
    for big in [1e3, 1e4, 1e5, 1e6] {
        let e = confluent::confluence_error(cr(0.7), cr(1.9), cr(0.8), big);
        if prev.is_finite() {
            k.cmp_real(e / prev, 0.1, &format!("error ratio at b={big}"));
            k.note(format!(
                "b={big:>9.0} → 相對誤差 {e:.3e}，與前一級比值 {:.6}（→ 0.1 證實 O(1/b)）",
                e / prev
            ));
        } else {
            k.note(format!("b={big:>9.0} → 相對誤差 {e:.3e}",));
        }
        prev = e;
    }
    k
}

#[theorem(
    id = "T10",
    title = "歐拉積分表示",
    tol = 5e-12,
    statement = "2F1(a,b;c;z) = Γ(c)/(Γ(b)Γ(c-b)) ∫₀¹ t^{b-1}(1-t)^{c-b-1}(1-zt)^{-a} dt，Re c > Re b > 0"
)]
pub fn t10_euler_integral() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(20);
    for _ in 0..40 {
        let b = cr(rng.range(0.15, 1.5));
        let a = c(rng.range(0.2, 1.2), rng.range(-0.4, 0.4));
        let cc = b + cr(rng.range(0.2, 1.5));
        let z = rng.disk(0.9);
        k.cmp(
            euler::euler_integral(a, b, cc, z),
            gauss::f2f1(a, b, cc, z),
            &format!("z={z}"),
        );
    }
    k.note("tanh–sinh（雙指數）求積自動處理 t^{b-1}、(1-t)^{c-b-1} 的可積端點奇異性。");
    k
}

#[theorem(
    id = "T11",
    title = "積分代換 t→1-t 給出普法夫（計算機輔助手證）",
    tol = 5e-12,
    statement = "在歐拉積分中令 t=1-s，被積函數恆等變形即得普法夫變換，且 Γ 前因子不變"
)]
pub fn t11_substitution_proof() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(21);
    for _ in 0..40 {
        let b = cr(rng.range(0.2, 1.4));
        let a = c(rng.range(0.2, 1.2), rng.range(-0.3, 0.3));
        let cc = b + cr(rng.range(0.25, 1.4));
        let z = rng.disk(0.85);
        let original = euler::euler_integral(a, b, cc, z);
        let substituted = euler::euler_integral_substituted(a, b, cc, z);
        k.cmp(substituted, original, &format!("z={z}"));
    }
    k.note("B(b,c-b)=B(c-b,b) 使前因子不變；(1-z+zs)^{-a}=(1-z)^{-a}(1-(z/(z-1))s)^{-a}。");
    k
}

#[theorem(
    id = "T12",
    title = "Fuchs 關係（編譯期強制）",
    tol = 1e-12,
    statement = "二階、三個正則奇點的方程，六個局部指數之和恆為 1；riemann_p! 巨集在編譯期檢查並反解 (a,b,c)"
)]
pub fn t12_fuchs_macro() -> Check {
    let mut k = Check::new();
    // the macro evaluates the exponents at compile time, checks Σ=1, and derives a,b,c
    let s = riemann_p! {
        points = [0, 1, inf],
        upper  = [0, 0, 1/4],
        lower  = [1/2, 1/3, -1/12],
    };
    // irrefutable pattern: the error type `!` is uninhabited (stable since Rust 1.100)
    let (a, b, cc) = s.gauss_parameters().expect("normal P-symbol");
    k.cmp(
        gauss::f2f1(a, b, cc, cr(0.3)),
        gauss::taylor_continue(a, b, cc, cr(0.3)).value,
        "scheme → 2F1",
    );
    k.cmp_real(s.fuchs_sum, 1.0, "Fuchs sum");
    k.cmp_real(s.a, 0.25, "a from scheme");
    k.cmp_real(s.b, -1.0 / 12.0, "b from scheme");
    k.cmp_real(s.c, 0.5, "c from scheme");
    k.note(s.show());
    for (a, b, cc) in [(0.3, 0.7, 1.1), (0.5, 0.5, 1.0), (0.25, -1.0 / 12.0, 0.5)] {
        let ode = Hode::new(cr(a), cr(b), cr(cc));
        k.cmp(ode.fuchs_sum(), cr(1.0), "runtime Fuchs sum");
        let scheme = riemann::RiemannScheme::from_params(a, b, cc);
        let shifted = scheme.shift(0.2, -0.3);
        k.cmp_real(shifted.fuchs_sum, 1.0, "Fuchs preserved by exponent shift");
    }
    k
}

#[theorem(
    id = "T13",
    title = "單值群的基本關係",
    tol = 2e-9,
    statement = "以 z0=1/2 為基點，繞 0、繞 1、繞 ∞ 的輸運矩陣滿足 M1·M0·M∞ = I（次序由計算判定）"
)]
pub fn t13_monodromy_relation() -> Check {
    let mut k = Check::new();
    for (a, b, cc) in [
        (0.3, 0.7, 1.1),
        (0.25, -1.0 / 12.0, 0.5),
        (0.5, 0.5, 1.0),
        (0.2, 0.9, 1.4),
    ] {
        let m = monodromy::analyse(cr(a), cr(b), cr(cc), 60);
        k.abs_cmp(m.rel_10inf, 0.0, &format!("M1·M0·M∞=I at ({a},{b},{cc})"));
        k.note(format!(
            "({a},{b},{cc})：M1M0M∞ 誤差 {:.2e}；M0M1M∞ 誤差 {:.2e}（非 I，次序不可交換）",
            m.rel_10inf, m.rel_01inf
        ));
    }
    k.note("以初值為基底時，路徑拼接對應矩陣「反序」相乘，故關係為 M1·M0·M∞=I。");
    k
}

#[theorem(
    id = "T14",
    title = "由譜反推局部指數差",
    tol = 2e-7,
    statement = "單值矩陣的特徵值比 = e^{2πi·(指數差)}；故單值群決定指數差 mod 1 與正負號"
)]
pub fn t14_spectral_exponents() -> Check {
    let mut k = Check::new();
    for (a, b, cc) in [(0.3, 0.7, 1.1), (0.2, 0.45, 1.35), (0.5, 0.5, 1.0)] {
        let m = monodromy::analyse(cr(a), cr(b), cr(cc), 60);
        for i in 0..3 {
            k.abs_cmp(
                m.recovered[i],
                m.exact[i],
                &format!("exponent difference #{i}"),
            );
        }
        k.note(format!(
            "({a},{b},{cc}) 反推 {:?} vs 精確 {:?}",
            m.recovered, m.exact
        ));
    }
    k.note("SL2 正規化的跡 2cos(πλ) 不足以定出 λ：符號歧義把 λ 換成 1-λ。必須用特徵值比。");
    k
}

#[theorem(
    id = "T15",
    title = "可約性判準",
    tol = 1e-9,
    statement = "單值群可約 ⟺ a、b、c-a、c-b 至少一個是整數（共同特徵向量存在）"
)]
pub fn t15_reducibility() -> Check {
    let mut k = Check::new();
    let cases = [
        (0.3, 0.7, 1.3, true), // c-a = 1
        (0.3, 0.7, 1.7, true), // c-b = 1
        (0.3, 0.7, 1.1, false),
        (0.25, 0.6, 1.2, false),
        (-2.0, 0.7, 1.1, true), // a negative integer (terminating)
        (0.4, 0.9, 2.3, false), // c-a-b = 1 alone does not imply reducibility
    ];
    for (a, b, cc, expect) in cases {
        let m = monodromy::analyse(cr(a), cr(b), cr(cc), 40);
        // c-a-b integer alone does NOT imply reducibility; recompute the exact criterion
        let integral = [a, b, cc - a, cc - b]
            .iter()
            .any(|x| (x - x.round()).abs() < 1e-12);
        k.fact(
            m.reducible == integral,
            &format!(
                "reducible({a},{b},{cc}) = {} vs criterion {}",
                m.reducible, integral
            ),
        );
        k.fact(
            m.reducible == expect,
            &format!("case ({a},{b},{cc}) expected {expect}"),
        );
        k.note(format!(
            "({a},{b},{cc})：可約={}，整數條件={}",
            m.reducible, integral
        ));
    }
    k
}

#[theorem(
    id = "T16",
    title = "Schwarz 代數解列表",
    tol = 1e-9,
    statement = "指數差 (1/2,1/3,1/3),(1/2,1/3,1/4),(1/2,1/3,1/5) 的射影單值群階為 12,24,60；(1/2,1/2,1/n) 為 2n"
)]
pub fn t16_schwarz() -> Check {
    let mut k = Check::new();
    let cases = [
        (0.25, -1.0 / 12.0, 0.5, 12usize),
        (5.0 / 24.0, -1.0 / 24.0, 0.5, 24),
        (11.0 / 60.0, -1.0 / 60.0, 0.5, 60),
        (1.0 / 6.0, -1.0 / 6.0, 0.5, 6),
        (0.3, -0.3, 0.5, 10),
    ];
    for (a, b, cc, order) in cases {
        let m = monodromy::analyse(cr(a), cr(b), cr(cc), 260);
        k.fact(
            m.projective_order == Some(order),
            &format!("group order at ({a},{b},{cc})"),
        );
        k.note(format!(
            "({a:.5},{b:.5},{cc}) → |PSL2 群| = {:?}（期望 {order}）",
            m.projective_order
        ));
    }
    k
}

#[theorem(
    id = "T17",
    title = "24 個 Kummer 解張成二維空間",
    tol = 1e-9,
    statement = "由 P-符號的 6 個 Möbius 映射 × 4 個指數選擇生成的 24 個函數，數值秩恆為 2"
)]
pub fn t17_kummer24() -> Check {
    let mut k = Check::new();
    for (a, b, cc) in [(0.3, 0.7, 1.1), (0.4, 0.55, 1.7)] {
        let (a, b, cc) = (cr(a), cr(b), cr(cc));
        let sols = riemann::kummer24(a, b, cc);
        let pts: Vec<C> = (0..8)
            .map(|j| c(0.21 + 0.013 * j as f64, 0.02 + 0.02 * j as f64))
            .collect();
        let cols: Vec<Vec<C>> = sols
            .iter()
            .map(|s| pts.iter().map(|&z| s.value(z, a, b, cc)).collect())
            .collect();
        let rows: Vec<Vec<C>> = (0..pts.len())
            .map(|i| {
                cols.iter()
                    .map(|col| col[i] / cr(col.iter().map(|x| x.norm()).fold(0.0f64, f64::max)))
                    .collect()
            })
            .collect();
        let r = crate::linalg::rank(&rows, 1e-6);
        k.fact(r == 2, &format!("rank = {r}"));
    }
    k
}

#[theorem(
    id = "T18",
    title = "2F1 的 Meijer G 表示",
    tol = 5e-11,
    statement = "2F1(a,b;c;z) = Γ(c)/(Γ(a)Γ(b)) · G^{1,2}_{2,2}(-z | 1-a,1-b ; 0,1-c)"
)]
pub fn t18_meijer_2f1() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(28);
    for _ in 0..25 {
        let a = cr(rng.range(0.25, 1.1));
        let b = cr(rng.range(0.25, 1.1));
        let cc = cr(rng.range(1.2, 2.3));
        for z in [c(0.37, 0.21), cr(-0.8), cr(0.6), cr(2.5), c(-1.4, 0.9)] {
            let reference = gauss::f2f1(a, b, cc, z);
            let (g, pref) = MeijerG::from_2f1(a, b, cc);
            if (g.sector_delta() * std::f64::consts::PI - (-z).arg().abs()) > 0.2 {
                k.cmp(g.mb(-z) * pref, reference, &format!("MB z={z}"));
            }
            k.cmp(
                mb_2f1(a, b, cc, z),
                reference,
                &format!("MB(sector-safe) z={z}"),
            );
            if z.norm() < 0.95 {
                k.cmp(g.slater(-z) * pref, reference, &format!("Slater z={z}"));
            }
        }
    }
    k
}

#[theorem(
    id = "T19",
    title = "1F1 的 Meijer G 表示",
    tol = 5e-11,
    statement = "M(a,b,z) = Γ(b)/Γ(a) · G^{1,1}_{1,2}(-z | 1-a ; 0,1-b)"
)]
pub fn t19_meijer_1f1() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(29);
    for _ in 0..20 {
        let a = cr(rng.range(0.3, 1.4));
        let b = cr(rng.range(1.6, 3.0));
        for z in [cr(2.0), cr(-8.0), c(1.0, 3.0), cr(40.0)] {
            k.cmp(mb_1f1(a, b, z), confluent::m1f1(a, b, z), &format!("z={z}"));
        }
    }
    k
}

#[theorem(
    id = "T20",
    title = "Meijer G 的反演公式",
    tol = 5e-11,
    statement = "G^{m,n}_{p,q}(z | a; b) = G^{n,m}_{q,p}(1/z | 1-b; 1-a)"
)]
pub fn t20_meijer_inversion() -> Check {
    let mut k = Check::new();
    let g = MeijerG {
        m: 1,
        n: 2,
        a: vec![cr(0.7), cr(0.3)],
        b: vec![cr(0.0), cr(-0.3)],
    };
    let inv = g.inverted();
    for z in [c(0.8, 0.3), c(1.6, -0.7), c(0.4, 1.2)] {
        k.cmp(g.mb(z), inv.mb(cr(1.0) / z), &format!("z={z}"));
    }
    k.note(format!(
        "δ(原) = {}，δ(反演) = {}：扇形寬度在反演下不變",
        g.sector_delta(),
        inv.sector_delta()
    ));
    k
}

#[theorem(
    id = "T21",
    title = "Chu–Vandermonde 求和",
    tol = 5e-13,
    statement = "2F1(-n,b;c;1) = (c-b)_n/(c)_n"
)]
pub fn t21_chu_vandermonde() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(31);
    for n in 0..12usize {
        for _ in 0..6 {
            let b = cr(rng.range(0.2, 2.0));
            let cc = cr(rng.range(2.2, 4.0));
            let lhs = gauss::f2f1(cr(-(n as f64)), b, cc, cr(1.0));
            let rhs = pochhammer(cc - b, n) / pochhammer(cc, n);
            k.cmp(lhs, rhs, &format!("n={n}"));
        }
    }
    k
}

#[theorem(
    id = "T22",
    title = "庫默爾定理（z=-1）",
    tol = 5e-12,
    statement = "2F1(a,b;1+a-b;-1) = Γ(1+a-b)Γ(1+a/2)/(Γ(1+a)Γ(1+a/2-b))"
)]
pub fn t22_kummer_theorem() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(32);
    for _ in 0..40 {
        let a = cr(rng.range(0.3, 2.0));
        let b = cr(rng.range(0.2, 1.0));
        let cc = cr(1.0) + a - b;
        let lhs = gauss::f2f1(a, b, cc, cr(-1.0));
        let rhs = gamma_quotient(
            &[cr(1.0) + a - b, cr(1.0) + a * cr(0.5)],
            &[cr(1.0) + a, cr(1.0) + a * cr(0.5) - b],
        );
        k.cmp(lhs, rhs, &format!("a={a}, b={b}"));
    }
    k
}

#[theorem(
    id = "T23",
    title = "Saalschütz 求和（終止型 3F2）",
    tol = 5e-12,
    statement = "3F2(-n,a,b; c,1+a+b-c-n; 1) = (c-a)_n (c-b)_n / ((c)_n (c-a-b)_n)"
)]
pub fn t23_saalschutz() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(33);
    for n in 1..10usize {
        for _ in 0..5 {
            let a = cr(rng.range(0.3, 1.2));
            let b = cr(rng.range(0.3, 1.2));
            let cc = cr(rng.range(1.5, 2.6));
            let d = cr(1.0 + a.re + b.re - cc.re - n as f64);
            let lhs = Pfq::new(&[cr(-(n as f64)), a, b], &[cc, d])
                .eval(cr(1.0))
                .value;
            let rhs = pochhammer(cc - a, n) * pochhammer(cc - b, n)
                / (pochhammer(cc, n) * pochhammer(cc - a - b, n));
            k.cmp(lhs, rhs, &format!("n={n}"));
        }
    }
    k
}

#[theorem(
    id = "T24",
    title = "Clausen 乘積公式",
    tol = 5e-12,
    statement = "2F1(a,b;a+b+1/2;z)² = 3F2(2a,2b,a+b; 2a+2b, a+b+1/2; z)"
)]
pub fn t24_clausen() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(34);
    for _ in 0..40 {
        let a = cr(rng.range(0.15, 0.7));
        let b = cr(rng.range(0.15, 0.7));
        let cc = a + b + cr(0.5);
        let z = rng.disk(0.6);
        let lhs = gauss::f2f1(a, b, cc, z).powi(2);
        let rhs = Pfq::new(&[cr(2.0) * a, cr(2.0) * b, a + b], &[cr(2.0) * (a + b), cc])
            .eval(z)
            .value;
        k.cmp(lhs, rhs, &format!("z={z}"));
    }
    k.note("平方把二維解空間映到三維：這是 2F1 的對稱平方，也是 3F2 滿足三階方程的來源。");
    k
}

#[theorem(
    id = "T25",
    title = "二次變換",
    tol = 5e-12,
    statement = "2F1(a,b;a+b+1/2; 4z(1-z)) = 2F1(2a,2b;a+b+1/2; z)"
)]
pub fn t25_quadratic() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(35);
    for _ in 0..40 {
        let a = cr(rng.range(0.15, 0.6));
        let b = cr(rng.range(0.15, 0.6));
        let cc = a + b + cr(0.5);
        let z = rng.range(0.01, 0.22);
        let lhs = gauss::f2f1(a, b, cc, cr(4.0 * z * (1.0 - z)));
        let rhs = gauss::f2f1(cr(2.0) * a, cr(2.0) * b, cc, cr(z));
        k.cmp(lhs, rhs, &format!("z={z}"));
    }
    k
}

#[theorem(
    id = "T26",
    title = "橢圓積分的 AGM 演算法",
    tol = 5e-13,
    statement = "K(m) = (π/2)2F1(1/2,1/2;1;m) = π/(2·AGM(1,√(1-m)))，AGM 二次收斂"
)]
pub fn t26_agm() -> Check {
    let mut k = Check::new();
    for m in [0.1, 0.5, 0.9, 0.99, 0.9999] {
        let (ka, iters) = crate::discover::agm_elliptic_k(m);
        let ks = std::f64::consts::FRAC_PI_2 * gauss::f2f1(cr(0.5), cr(0.5), cr(1.0), cr(m)).re;
        k.cmp_real(ks, ka, &format!("m={m}"));
        k.note(format!(
            "m={m}: AGM {iters} 步 vs 級數 {} 項",
            gauss::series(cr(0.5), cr(0.5), cr(1.0), cr(m)).terms
        ));
    }
    k
}

#[theorem(
    id = "T27",
    title = "對數情形 c=a+b",
    tol = 5e-11,
    statement = "F(a,b;a+b;z) = Γ(a+b)/(Γ(a)Γ(b)) Σ (a)_n(b)_n/(n!)² [2ψ(n+1)-ψ(a+n)-ψ(b+n)-ln(1-z)](1-z)^n"
)]
pub fn t27_log_case() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(37);
    for _ in 0..30 {
        let a = cr(rng.range(0.2, 1.2));
        let b = cr(rng.range(0.2, 1.2));
        let z = cr(rng.range(0.55, 0.97));
        k.cmp(
            gauss::log_case(a, b, z).value,
            gauss::taylor_continue(a, b, a + b, z).value,
            &format!("z={z}"),
        );
    }
    k
}

#[theorem(
    id = "T28",
    title = "a-b∈Z 的退化：對稱擾動 + Richardson",
    tol = 5e-10,
    statement = "整數 contiguous 位移保持 a-b∈Z（構想被否證）；改用 F(a±ε) 的對稱平均加 ε² Richardson 外推"
)]
pub fn t28_degeneracy_break() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(38);
    for _ in 0..25 {
        let b = cr(rng.range(0.3, 0.9));
        let a = b + cr((rng.range(1.0, 3.0)).round());
        let cc = cr(rng.range(2.5, 4.0)) + b;
        let z = C::from_polar(rng.range(1.6, 5.0), rng.range(0.3, 2.6));
        k.fact(
            gauss::contiguity_shift_preserves_degeneracy(a, b),
            "integer shift cannot break the degeneracy",
        );
        k.cmp(
            gauss::conn_inv_z_degenerate(a, b, cc, z).value,
            gauss::taylor_continue(a, b, cc, z).value,
            &format!("a-b integer, z={z}"),
        );
    }
    k.note("ε=0.02…0.00125，四輪 Richardson；每次評估的捨入放大為 1/ε，故 ε 不能無限縮小。");
    k
}

#[theorem(
    id = "T29",
    title = "Wronskian 公式",
    tol = 5e-9,
    statement = "W[F(a,b;c;z), z^{1-c}F(a-c+1,b-c+1;2-c;z)] = (1-c) z^{-c} (1-z)^{c-a-b-1}"
)]
pub fn t29_wronskian() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(39);
    for _ in 0..25 {
        let a = cr(rng.range(0.2, 0.9));
        let b = cr(rng.range(0.2, 0.9));
        let cc = cr(rng.range(1.15, 1.9));
        let z = rng.range(0.05, 0.5);
        let h = 1e-6;
        let f = |t: f64| gauss::f2f1(a, b, cc, cr(t)).re;
        let g = |t: f64| {
            t.powf(1.0 - cc.re)
                * gauss::f2f1(a - cc + cr(1.0), b - cc + cr(1.0), cr(2.0) - cc, cr(t)).re
        };
        let w = f(z) * (g(z + h) - g(z - h)) / (2.0 * h) - g(z) * (f(z + h) - f(z - h)) / (2.0 * h);
        let exact = (1.0 - cc.re) * z.powf(-cc.re) * (1.0 - z).powf(cc.re - a.re - b.re - 1.0);
        k.cmp_real(w, exact, &format!("z={z}"));
    }
    k
}

#[theorem(
    id = "T30",
    title = "Tricomi U 與合流連接公式",
    tol = 5e-10,
    statement = "U(a,b,z) = Γ(1-b)/Γ(a-b+1) M(a,b,z) + Γ(b-1)/Γ(a) z^{1-b} M(a-b+1,2-b,z)"
)]
pub fn t30_tricomi() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(40);
    for _ in 0..25 {
        let a = cr(rng.range(0.3, 1.5));
        let b = cr(rng.range(1.2, 1.9));
        let z = cr(rng.range(0.5, 8.0));
        // independent check: U's integral representation U = 1/Γ(a) ∫₀^∞ e^{-zt} t^{a-1}(1+t)^{b-a-1} dt
        let integral = crate::euler::tricomi_integral(a, b, z);
        k.cmp(confluent::u_tricomi(a, b, z), integral, &format!("z={z}"));
    }
    k
}

#[theorem(
    id = "T31",
    title = "Dixon 求和（非終止 3F2，需尾部加速）",
    tol = 2e-9,
    statement = "3F2(a,b,c;1+a-b,1+a-c;1) = Γ(1+a/2)Γ(1+a-b)Γ(1+a-c)Γ(1+a/2-b-c)/(Γ(1+a)Γ(1+a/2-b)Γ(1+a/2-c)Γ(1+a-b-c))"
)]
pub fn t31_dixon() -> Check {
    let mut k = Check::new();
    for (a, b, cc) in [(0.6, 0.2, 0.3), (1.1, 0.3, 0.25), (0.9, 0.15, 0.2)] {
        let (a, b, cc) = (cr(a), cr(b), cr(cc));
        let p = Pfq::new(&[a, b, cc], &[cr(1.0) + a - b, cr(1.0) + a - cc]);
        let s = (cr(1.0) + a - b + cr(1.0) + a - cc - a - b - cc).re;
        let lhs = p.eval_at_one(s).value;
        let rhs = gamma_quotient(
            &[
                cr(1.0) + a * cr(0.5),
                cr(1.0) + a - b,
                cr(1.0) + a - cc,
                cr(1.0) + a * cr(0.5) - b - cc,
            ],
            &[
                cr(1.0) + a,
                cr(1.0) + a * cr(0.5) - b,
                cr(1.0) + a * cr(0.5) - cc,
                cr(1.0) + a - b - cc,
            ],
        );
        k.cmp(lhs, rhs, &format!("a={a},b={b},c={cc}"));
        k.note(format!(
            "s = Σb-Σa = {s:.3}，Richardson 外推後誤差 {:.2e}",
            rel_err(lhs, rhs)
        ));
    }
    k
}

// =========================== batch 2: thirteen new topics ===========================

// ---- T32 Laguerre ⟷ ₁F₁ (n = 93: the recurrence beats the defining sum) --------
#[theorem(
    id = "T32",
    title = "高階拉蓋爾多項式：遞迴優於定義級數",
    statement = "L_n^(α)(x) = C(n+α,n)·₁F₁(−n; α+1; x)；n=93 時三項遞迴吻合外部參考值，而浮點級數消去嚴重",
    tol = 1e-9
)]
pub fn t32_laguerre() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(3201);
    // (n+1)L_{n+1} = (2n+1+α−x)L_n − (n+α)L_{n−1}.
    // (a) where the defining series is still healthy, the two routes must agree
    for _ in 0..25 {
        let n = (rng.range(0.0, 20.0)) as usize;
        let alpha = (rng.range(0.0, 3.0)).round();
        // Restrict the independent series comparison to its numerically stable regime.
        let x = rng.range(0.0, 3.0);
        let (a, b) = (
            orthopoly::laguerre(n, alpha, x),
            orthopoly::laguerre_recurrence(n, alpha, x),
        );
        let scale = a.norm().max(b.abs()).max(1e-6);
        k.abs_cmp((a - cr(b)).norm() / scale, 0.0, &format!("small n={n}"));
    }
    // (b) the *discovery*: the defining series ₁F₁(−n;α+1;x) suffers catastrophic
    //     cancellation for large n (terms reach ~1e20, the answer is ~1e-1). The recurrence
    //     is the algorithm; the x=0 closed form and a rounded external value are references.
    let good = orthopoly::laguerre_recurrence(93, 0.0, 6.554);
    let truth: f64 = -0.355046501022; // mpmath, rounded to 12 decimal places
    let series93 = orthopoly::laguerre(93, 0.0, 6.554);
    k.note(format!(
        "n=93: recurrence {good:.9} vs reference {truth:.9}"
    ));
    k.abs_cmp((good - truth).abs(), 0.0, "recurrence at n=93 vs mpmath");
    k.cmp_real(good, truth, "recurrence at n=93");
    k.fact(
        series93.norm() > 10.0,
        "the defining series really does fail at n = 93",
    );
    // (c) closed form at the origin, no recurrence needed
    let mut rng2 = Rng::new(3299);
    for _ in 0..20 {
        let n = (rng2.range(0.0, 40.0)) as usize;
        let alpha = rng2.range(0.0, 4.0);
        let closed = pochhammer(cr(alpha + 1.0), n) / cr((1..=n).fold(1.0, |a, b| a * b as f64));
        k.cmp(
            cr(orthopoly::laguerre_recurrence(n, alpha, 0.0)),
            closed,
            "L_n(0) = C(n+α,n)",
        );
    }
    k
}

// ---- T33 Hermite ⟷ ₂F₀ and the recurrence -----------------------------------------
#[theorem(
    id = "T33",
    title = "埃爾米特多項式的 ₂F₀ 表示",
    statement = "H_n(x) = n! Σ_k (−1)^k x^{n−2k}/(k!(n−2k)!) = 2ⁿxⁿ ₂F₀(−n/2,(1−n)/2;;−1/x²)",
    tol = 5e-12
)]
pub fn t33_hermite() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(3302);
    for n in 0..12usize {
        let x = rng.range(0.2, 2.5);
        let a = orthopoly::hermite(n, cr(x));
        // ₂F₀ route, evaluated as a terminating pFq with p=2 > q=0 (allowed: it terminates)
        let p = crate::series::Pfq::new(&[cr(-(n as f64) / 2.0), cr((1.0 - n as f64) / 2.0)], &[]);
        let s = p.eval(cr(-1.0 / (x * x))).value;
        let pref = cr(2f64.powi(n as i32)) * crate::cx::powc(cr(x), cr(n as f64));
        k.cmp(a, pref * s, &format!("n={n} x={x:.4}"));
    }
    k
}

// ---- T34 Wilson: full parameter symmetry + the d→∞ limit to continuous dual Hahn ---
#[theorem(
    id = "T34",
    title = "威爾遜多項式的 S₄ 參數對稱",
    statement = "W_n(x²;a,b,c,d) 對四個參數的全部 24 個置換不變（此處測試 n=1,2,3）",
    tol = 5e-9
)]
pub fn t34_wilson() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(3403);
    for _ in 0..12 {
        let abcd = [
            rng.range(0.3, 0.7),
            rng.range(0.6, 1.0),
            rng.range(1.0, 1.4),
            rng.range(0.4, 0.9),
        ];
        let n = 1 + (rng.range(0.0, 3.0) as usize);
        let x2 = rng.range(0.05, 2.0);
        let base = orthopoly::wilson(n, x2, abcd);
        let mut count = 0;
        for i in 0..4 {
            for j in 0..4 {
                for l in 0..4 {
                    if i == j || i == l || j == l {
                        continue;
                    }
                    let last = (0..4).find(|&t| t != i && t != j && t != l).unwrap();
                    let p = [abcd[i], abcd[j], abcd[l], abcd[last]];
                    k.cmp(orthopoly::wilson(n, x2, p), base, "permutation");
                    count += 1;
                }
            }
        }
        k.fact(count == 24, "all permutations visited");
    }
    k
}

// ---- T35 Racah ⟷ its dual (NOT self-dual — a falsified guess recorded as a test) ----
#[theorem(
    id = "T35",
    title = "拉卡多項式不是逐項自對偶（反例）",
    statement = "固定參數 (0.3,0.5,0.7,0.9) 時，存在 n ≠ x 使 R_n(x) ≠ R_x(n)；不能在不變換參數下直接交換兩索引",
    tol = 5e-9
)]
pub fn t35_racah_duality() -> Check {
    let mut k = Check::new();
    let abgd = [0.3, 0.5, 0.7, 0.9];
    let mut differing = 0;
    for n in 0..4usize {
        for x in 0..4usize {
            let r = orthopoly::racah(n, x as f64, abgd);
            let d = orthopoly::racah(x, n as f64, abgd);
            if n == x {
                k.cmp(r, d, "diagonal");
            } else {
                let rel = (r - d).norm() / r.norm().max(1e-30);
                if rel > 1e-6 {
                    differing += 1;
                }
                k.note(format!("n={n} x={x}: |R−X|/|R| = {rel:.3e}"));
            }
        }
    }
    k.fact(
        differing > 0,
        "a counterexample to naive self-duality exists",
    );
    k
}

// ---- T36 Rogers–Szegő: recurrence + the q-binomials at q → 1 ----------------------
#[theorem(
    id = "T36",
    title = "羅傑斯—西格爾多項式",
    statement = "H_n(y;q) = Σ [n choose k]_q y^k 滿足 H_{n+1} = (1+y)H_n − (1−q^n) y H_{n−1}；q→1 時 H_n → (1+y)ⁿ",
    tol = 5e-10
)]
pub fn t36_rogers_szego() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(3604);
    for _ in 0..10 {
        let q = rng.range(0.3, 0.95);
        let y = rng.range(-0.8, 0.8);
        let (mut hm, mut h) = (cr(1.0), cr(1.0) + cr(y));
        for n in 1..14 {
            let next = (cr(1.0) + cr(y)) * h
                - (cr(1.0) - crate::cx::powc(cr(q), cr(n as f64))) * cr(y) * hm;
            hm = h;
            h = next;
            k.cmp(
                h,
                crate::q::rogers_szego(n + 1, cr(y), cr(q)),
                &format!("n={n} q={q:.3}"),
            );
        }
        // q → 1 limit
        let almost = crate::q::rogers_szego(6, cr(y), cr(1.0 - 1e-9));
        k.cmp(almost, crate::cx::powc(cr(1.0 + y), cr(6.0)), "q→1 limit");
    }
    k
}

// ---- T37 Gauss q-analogue ----------------------------------------------------------
#[theorem(
    id = "T37",
    title = "高斯的 q-類比（₂φ₁ 求和）",
    statement = "₂φ₁(a,b;c;q,c/(ab)) = (c/a;q)_∞(c/b;q)_∞ / ((c;q)_∞(c/(ab);q)_∞)",
    tol = 5e-11
)]
pub fn t37_q_gauss() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(3705);
    for _ in 0..25 {
        let q = rng.range(0.2, 0.9);
        let a = rng.range(0.05, 0.4);
        let b = rng.range(0.05, 0.4);
        let cc = rng.range(0.05, 0.4) * a * b; // keep c/(ab) < 1
        if cc <= 0.0 {
            continue;
        }
        let lhs = crate::q::q_gauss_series(cr(a), cr(b), cr(cc), cr(q));
        let rhs = crate::q::q_gauss_product(cr(a), cr(b), cr(cc), cr(q));
        k.cmp(lhs, rhs, &format!("q={q:.3} a={a:.3} b={b:.3} c={cc:.4}"));
    }
    k
}

// ---- T38 Rogers–Ramanujan: sum = product -------------------------------------------
#[theorem(
    id = "T38",
    title = "羅傑斯—拉馬努金第一恆等式（乘積形式）",
    statement = "Σ_{k≥0} q^{k²}/(q;q)_k = 1/((q;q⁵)_∞(q⁴;q⁵)_∞)，|q|<1（此處測試實數 q）",
    tol = 5e-12
)]
pub fn t38_rogers_ramanujan() -> Check {
    let mut k = Check::new();
    for q in [0.1f64, 0.25, 0.4, 0.55, 0.7] {
        let sum = crate::q::rogers_ramanujan_sum(cr(q));
        let product = crate::q::rogers_ramanujan_product(cr(q));
        k.cmp(sum, product, &format!("q={q} sum vs product"));
        // Independent f64 implementations of each side, with different indexing.
        let mut direct = 1.0f64;
        for n in 1..40usize {
            let den: f64 = (1..=n).map(|j| 1.0 - q.powi(j as i32)).product();
            direct += q.powi((n * n) as i32) / den;
        }
        let mut denominator = 1.0f64;
        for j in 0..300i32 {
            denominator *= (1.0 - q.powi(5 * j + 1)) * (1.0 - q.powi(5 * j + 4));
        }
        k.cmp_real(sum.re, direct, &format!("q={q} direct sum"));
        k.cmp_real(
            product.re,
            1.0 / denominator,
            &format!("q={q} residues ±1 mod 5"),
        );
    }
    k.cmp(crate::q::rogers_ramanujan_sum(cr(0.0)), cr(1.0), "q=0 sum");
    k.cmp(
        crate::q::rogers_ramanujan_product(cr(0.0)),
        cr(1.0),
        "q=0 product",
    );
    k.note("舊程式錯用 (q;q⁴)_∞；那不是第一羅傑斯—拉馬努金恆等式，舊檢查也未比較和與積。");
    k
}

// ---- T39 q-Askey ladder: q-Racah → Racah as q → 1 -------------------------------
#[theorem(
    id = "T39",
    title = "q-阿斯基階層：q-Racah → Racah（q ↑ 1）",
    statement = "在選定參數下 q-Racah → Racah；樣本誤差近 O(h²)，h=−ln q，h²-Richardson 外推後 < 2e-5",
    tol = 2e-5
)]
pub fn t39_q_askey() -> Check {
    let mut k = Check::new();
    let (n, x) = (2usize, 3.0);
    let abgd = [0.3, 0.5, 0.7, 0.9];
    let target = orthopoly::racah(n, x, abgd);
    let mut vals = Vec::new();
    for h in [0.02f64, 0.01, 0.005, 0.0025] {
        let q = (-h).exp();
        let v = orthopoly::q_racah(n, x, abgd, q);
        vals.push(v.re);
        k.note(format!(
            "h={h}: q-Racah = {:.12}  (gap {:.2e})",
            v.re,
            (v.re - target.re).abs()
        ));
    }
    // measured gap shrinks by 100 per decade of h ⇒ the error is O(h²): Richardson in h²
    let r1 = vals[3] + (vals[3] - vals[2]) / 3.0;
    let r2 = vals[3]
        + (vals[3] - vals[2]) / 3.0
        + ((vals[3] - vals[2]) / 3.0 - (vals[2] - vals[1]) / 3.0) / 15.0;
    k.cmp_real(r1, target.re, "q-Racah → Racah (1 Richardson in h²)");
    k.cmp_real(r2, target.re, "q-Racah → Racah (2 Richardson in h²)");
    // q-Hermite is the *bottom* of the ladder: at q = 1 it degenerates to (2x)^n
    k.cmp_real(
        orthopoly::continuous_q_hermite(5, 0.3, 1.0 - 1e-12).re,
        (0.6f64).powi(5),
        "q-Hermite → (2x)^n",
    );
    k
}

// ---- T40 Carlson–Shaffer operator (a ₂F₁ conjugation operator) ---------------------
#[theorem(
    id = "T40",
    title = "卡爾森—謝弗算子",
    statement = "L(a,c)φ(z) = Σ (a)_n/(c)_n φ_n zⁿ 把 z^m 送到 (a)_m/(c)_m z^m；且 L(a,c)[₁F₀(b;;z)] = ₂F₁(a,b;c;z)",
    tol = 5e-12
)]
pub fn t40_carlson_shaffer() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(4006);
    for _ in 0..20 {
        let a = rng.range(0.3, 1.6);
        let cc = rng.range(1.8, 3.0);
        let z = rng.range(-0.5, 0.5);
        // L(a,c) applied to (1−z)^{−b} should give ₂F₁(a,b;c;z)
        let b = rng.range(0.4, 1.2);
        let series = |z: f64, n: usize| {
            // φ_k = (b)_k / k!  (coefficients of (1−z)^{−b})
            let mut acc = cr(0.0);
            for j in 0..n {
                let cj = crate::pochhammer::pochhammer(cr(b), j)
                    / cr((1..=j).fold(1.0, |x, y| x * y as f64));
                let lj = crate::pochhammer::pochhammer(cr(a), j)
                    / crate::pochhammer::pochhammer(cr(cc), j);
                acc += cj * lj * crate::cx::powc(cr(z), cr(j as f64));
            }
            acc
        };
        k.cmp(
            series(z, 60),
            gauss::f2f1(cr(a), cr(b), cr(cc), cr(z)),
            "L(a,c)(1−z)^{-b}",
        );
    }
    k
}

// ---- T41 Complete elliptic integrals and Legendre's relation ----------------------
#[theorem(
    id = "T41",
    title = "完整橢圓積分：₂F₁ 表示、Legendre 關係、AGM",
    statement = "K(m)=π/2·₂F₁(½,½;1;m)、E(m)=π/2·₂F₁(−½,½;1;m)、KE'+K'E−KK'=π/2、AGM 與 K 相符",
    tol = 5e-13
)]
pub fn t41_elliptic() -> Check {
    let mut k = Check::new();
    for m in [0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95] {
        let kk = elliptic::ellip_k(m);
        let ee = elliptic::ellip_e(m);
        let m2 = 1.0 - m;
        let l =
            kk * elliptic::ellip_e(m2) + elliptic::ellip_k(m2) * ee - kk * elliptic::ellip_k(m2);
        // K E′ + K′ E − K K′ subtracts O(1) terms; check the *unmodified* absolute residual.
        let dev = (l - cr(std::f64::consts::FRAC_PI_2)).norm();
        k.abs_cmp(dev, 0.0, &format!("Legendre m={m}"));
        let (agm, iters) = elliptic::agm_k(m);
        k.abs_cmp(
            (agm - kk.re).abs() / kk.re.abs(),
            0.0,
            &format!("AGM m={m} ({iters} iters)"),
        );
        k.note(format!(
            "m={m}: K={:.15} E={:.15} AGM={:.15}",
            kk.re, ee.re, agm
        ));
    }
    // AGM(1,√2) = π/(2K(m=−1)); and Γ(¼)²/(4π^{3/2}) = K(½)/π — two *different* constants
    let gauss = elliptic::agm_one_sqrt2();
    k.cmp_real(
        gauss,
        std::f64::consts::PI / (2.0 * elliptic::ellip_k(-1.0).re),
        "AGM(1,√2) = π/2K(−1)",
    );
    k.cmp_real(
        elliptic::ellip_k(0.5).re / std::f64::consts::PI,
        0.5901702995080481,
        "Γ(¼)²/(4π^{3/2}) = K(½)/π",
    );
    // Landen keeps m < 1 off the cut; m = −1 needs the complex branch of ₂F₁, so it is
    // excluded here (|arg(1−m)| < π still holds, but sqrt(1−m)·sqrt-chain is branch-dependent)
    k.cmp(
        elliptic::landen_k(0.7),
        elliptic::ellip_k(0.7),
        "Landen m=0.7",
    );
    k.cmp(
        elliptic::landen_k(0.99),
        elliptic::ellip_k(0.99),
        "Landen m=0.99",
    );
    k
}

// ---- T42 Legendre family monodromy and the Picard–Fuchs equation -----------------
#[theorem(
    id = "T42",
    title = "Legendre 週期：Picard–Fuchs 與兩個對數奇點",
    statement = "P=₂F₁(½,½;1;m) 滿足 θ²P=m(θ+½)²P；0、1 的單值矩陣為非平凡 unipotent，無窮遠的跡為 −2",
    tol = 5e-9
)]
pub fn t42_legendre_periods() -> Check {
    let mut k = Check::new();
    // θ²ω₀ − m(θ+½)²ω₀ = 0 term-by-term on ω₀ = ₂F₁(½,½;1;m)
    let mc = 0.37;
    let mut lhs = cr(0.0);
    let mut rhs = cr(0.0);
    for n in 0..24usize {
        let cn = crate::pochhammer::pochhammer(cr(0.5), n)
            * crate::pochhammer::pochhammer(cr(0.5), n)
            / (crate::pochhammer::pochhammer(cr(1.0), n)
                * cr((1..=n).fold(1.0, |a, b| a * b as f64)));
        let p = crate::cx::powc(cr(mc), cr(n as f64));
        lhs += cr((n * n) as f64) * cn * p;
        rhs += cr(mc) * cr((n as f64 + 0.5).powi(2)) * cn * p;
    }
    k.abs_cmp((lhs - rhs).norm(), 0.0, "Picard–Fuchs residual");
    // The three monodromies multiply to the identity *and* have the correct local spectra.
    let [m0, m1, mi] = mirror::legendre_monodromy();
    let mul = |a: [[f64; 2]; 2], b: [[f64; 2]; 2]| {
        let mut r = [[0.0; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                r[i][j] = (0..2).map(|t| a[i][t] * b[t][j]).sum();
            }
        }
        r
    };
    let prod = mul(mul(m0, m1), mi);
    k.abs_cmp((prod[0][0] - 1.0).abs(), 0.0, "product (0,0)");
    k.abs_cmp((prod[1][1] - 1.0).abs(), 0.0, "product (1,1)");
    k.abs_cmp(
        prod[0][1].abs() + prod[1][0].abs(),
        0.0,
        "product off-diagonal",
    );
    k.fact(
        m0[1][0] == 2.0 && m1[0][1] == -2.0,
        "nontrivial logarithmic monodromy at 0 and 1",
    );
    k.fact(
        m0[0][0] + m0[1][1] == 2.0 && m1[0][0] + m1[1][1] == 2.0,
        "both local eigenvalues are 1",
    );
    k.fact(
        mi[0][0] + mi[1][1] == -2.0,
        "infinity has repeated eigenvalue −1",
    );
    k.fact(
        mirror::singular_points(mirror::conifold()) == vec![0.0, 1.0, f64::INFINITY],
        "singular points",
    );
    k
}

// ---- T43 Period recurrences, mirror map and Möbius inversion (distinct claims) ----
#[theorem(
    id = "T43",
    title = "週期的 Picard–Fuchs、鏡像映射與精確 Lambert 反演",
    statement = "列出的週期逐係數滿足 Picard–Fuchs 遞迴；q(z(q))≈q。對已知整數 GW 數據，i128 精確 Lambert 編碼/反演互逆（不宣稱由此導出數據）",
    tol = 1e-10
)]
pub fn t43_mirror() -> Check {
    let mut k = Check::new();
    for f in [mirror::quintic(), mirror::p2(), mirror::conifold()] {
        // Check every coefficient, not a tiny-z weighted residual that hides errors.
        let r = mirror::check_pf_coefficients(f, 16);
        k.abs_cmp(r, 0.0, &format!("PF coefficient recurrence {}", f.name));
        // The mirror map inverts to the truncation order; this is checked, not just logged.
        let roundtrip = mirror::roundtrip_relative(f, 8);
        k.abs_cmp(
            roundtrip,
            0.0,
            &format!("mirror roundtrip {} (scaled)", f.name),
        );
        // q = z + O(z²)
        let (q, _) = mirror::mirror(f, 8);
        k.cmp_real(q.0[1], 1.0, &format!("q = z + O(z²) ({})", f.name));
        // Lambert inversion: K_m = Σ_{d|m} d³ n_d. These inputs are built from
        // *literature* invariants, so this loop validates only the inversion algorithm.
        // The independent period/discriminant calculation is checked in T49.
        if f.name.starts_with("quintic") {
            let known: [i128; 6] = [
                2875,
                609250,
                317206375,
                242467530000,
                229305888887625,
                248249742118022000,
            ];
            let coefficients = mirror::lambert_coefficients_exact(5, &known).unwrap();
            k.fact(coefficients[2] == 4_876_875, "[q²]K_A = 2875 + 8·609250");
            let recovered = mirror::instanton_from_exact(&coefficients).unwrap();
            for (i, &want) in known.iter().enumerate() {
                k.fact(
                    recovered[i] == want,
                    &format!("exact Möbius d={} ({})", i + 1, f.name),
                );
            }
        }
    }
    k
}

// ---- T44 Hypergeometric L-functions: χ₋₄, functional equation, Mellin twist -------
#[theorem(
    id = "T44",
    title = "Dirichlet β 與超幾何 Mellin 特例",
    statement = "檢查 χ₋₄ 的函數方程及 L(2)=Catalan 常數；在 (a,b,c,s)=(1,1,2,½) 以獨立積分檢查 ₂F₁ Mellin 公式",
    tol = 1e-6
)]
pub fn t44_l_functions() -> Check {
    let mut k = Check::new();
    // Λ(s) = Λ(1−s)
    for sr in [0.2, 0.35, 0.5] {
        let s = cr(sr);
        let a = lseries::completed_l_chi4(s);
        let b = lseries::completed_l_chi4(cr(1.0) - s);
        k.cmp(a, b, &format!("functional equation s={sr}"));
    }
    // L(2,χ₋₄) = Catalan's constant
    k.cmp_real(
        lseries::l_chi4(cr(2.0)).re,
        0.915_965_594_177_219,
        "L(2,χ₋₄)=G",
    );
    // Dirichlet series agreement
    k.cmp(
        lseries::l_chi4(cr(3.0)),
        lseries::l_chi4_partial(cr(3.0), 400_000),
        "L(3) partial sum",
    );
    // At (a,b,c)=(1,1,2), the defining series gives F(−t)=ln(1+t)/t.
    // Check this reduction against the Gauss evaluator before integrating it.
    for t in [0.2f64, 1.0, 4.0] {
        k.cmp_real(
            gauss::f2f1(cr(1.0), cr(1.0), cr(2.0), cr(-t)).re,
            t.ln_1p() / t,
            &format!("₂F₁(1,1;2;−{t})"),
        );
    }
    // t=x/(1−x) maps (0,∞) to (0,1), and the log-domain integrand becomes
    // (−log(1−x)) x^(s−2) (1−x)^(−s). Here s=½, so both endpoints are integrable.
    let s = 0.5f64;
    let numeric = euler::tanh_sinh_log(
        |log_x, log_1mx, log_weight| {
            cr(-log_1mx * ((s - 2.0) * log_x - s * log_1mx + log_weight).exp())
        },
        euler::u_cut(s),
        9,
    )
    .re;
    let gamma_form = lseries::mellin_2f1(cr(1.0), cr(1.0), cr(2.0), cr(s)).re;
    k.abs_cmp(numeric - gamma_form, 0.0, "Mellin integral vs Γ quotient");
    k.cmp_real(gamma_form, std::f64::consts::TAU, "special value 2π");
    k.note(format!("numeric {numeric:.12} vs Γ-form {gamma_form:.12}"));
    k
}

// ---- T45 Associative complex quaternions induce a Lie and exterior algebra ------
#[theorem(
    id = "T45",
    title = "複四元數交換子、外積與 Jacobi 恆等式",
    statement = "對虛複四元數，[u,v]=2⋆(u∧v)；交換子滿足 Jacobi；M₂(C) 表示的行列式是四元數範數",
    tol = 2e-12
)]
pub fn t45_quaternion_lie() -> Check {
    use crate::algebra::{IMAGINARY_QUATERNIONS, Quaternion, Vector3};
    let mut k = Check::new();
    let mut rng = Rng::new(4511);
    let bracket = |u, v| IMAGINARY_QUATERNIONS.bracket(u, v);
    for _ in 0..32 {
        let mut v = || {
            Vector3(std::array::from_fn(|_| {
                c(rng.range(-2.0, 2.0), rng.range(-1.0, 1.0))
            }))
        };
        let (u, v, w) = (v(), v(), v());
        let comm = Quaternion::pure(u).commutator(Quaternion::pure(v));
        let lie = bracket(u, v);
        k.abs_cmp(
            comm.scalar.norm(),
            0.0,
            "pure commutator has zero scalar part",
        );
        for i in 0..3 {
            k.abs_cmp((comm.vector.0[i] - lie.0[i]).norm(), 0.0, "[u,v]=2⋆(u∧v)");
        }
        let j = bracket(u, bracket(v, w)) + bracket(v, bracket(w, u)) + bracket(w, bracket(u, v));
        for component in j.0 {
            k.abs_cmp(component.norm(), 0.0, "Jacobiator");
        }
        let [a, b, c_] = u.0;
        let [d, e, f] = v.0;
        let [g, h, i] = w.0;
        let determinant = a * (e * i - f * h) - b * (d * i - f * g) + c_ * (d * h - e * g);
        k.abs_cmp(
            (u.triple(v, w) - determinant).norm(),
            0.0,
            "scalar triple product",
        );
        let q = Quaternion::new(c(0.3, -0.2), u);
        let m = q.matrix();
        k.abs_cmp(
            (m[0][0] * m[1][1] - m[0][1] * m[1][0] - q.norm2()).norm(),
            0.0,
            "det M(q) = N(q)",
        );
    }
    k.note("結構常數由 lie3! 在編譯期以整數驗證 Jacobi；隨機複數樣本只是執行期回歸檢查。");
    k
}

// ---- T46 Exact finite identity, then an analytic numerical check ----------------
#[theorem(
    id = "T46",
    title = "Jacobi 三重積的有限恆等式與 theta 位移",
    statement = "(−z;q)_N(−q/z;q)_N = Σ_{k=−N}^N z^k q^{k(k−1)/2}[2N choose N+k]_q；數值測試 θ(qz)=θ(z)/z",
    tol = 5e-12
)]
pub fn t46_jacobi_triple() -> Check {
    let mut k = Check::new();
    for n in 0..=8 {
        k.fact(
            crate::theta::finite_product(n) == crate::theta::finite_sum(n),
            &format!("N={n}: exact polynomial coefficients"),
        );
    }
    for q in [0.2, 0.5, 0.75] {
        for z in [c(0.6, 0.3), c(1.2, -0.4)] {
            let lhs = crate::theta::jacobi_series(z, cr(q)).unwrap();
            let rhs = crate::theta::jacobi_product(z, cr(q)).unwrap();
            k.abs_cmp(
                (lhs - rhs).norm() / rhs.norm().max(1.0),
                0.0,
                "bilateral sum vs product",
            );
            let shifted = crate::theta::jacobi_series(cr(q) * z, cr(q)).unwrap();
            k.abs_cmp(
                (shifted - lhs / z).norm() / (lhs / z).norm().max(1.0),
                0.0,
                "theta shift",
            );
        }
    }
    k
}

// ---- T47 Simple-root Hensel lift has a unique digit at every step ----------------
#[theorem(
    id = "T47",
    title = "p-進簡單根提升：每位唯一",
    statement = "f=x²−2，p=7，a≡3 mod 7；因 f'(3)=6≠0 mod 7，t≡−(f(a)/7^k)f'(a)⁻¹ 唯一決定下一位",
    tol = 1e-14
)]
pub fn t47_hensel() -> Check {
    let mut k = Check::new();
    let polynomial = [-2, 0, 1];
    for digits in 1..=7 {
        let root = crate::padic::lift_simple_root(&polynomial, 7, 3, digits).unwrap();
        k.fact(
            crate::padic::evaluate_mod(&polynomial, root.residue, root.modulus) == Some(0),
            &format!("7^{digits} root"),
        );
        if digits < 7 {
            let lifts = (0..7)
                .filter(|&digit| {
                    crate::padic::evaluate_mod(
                        &polynomial,
                        root.residue + digit * root.modulus,
                        root.modulus * 7,
                    ) == Some(0)
                })
                .count();
            k.fact(lifts == 1, "one admissible next digit");
        }
    }
    k.fact(
        crate::padic::lift_simple_root(&[-1, 0, 1], 2, 1, 2)
            == Err(crate::padic::LiftError::SingularRoot),
        "multiple root is outside the simple-root algorithm",
    );
    k
}

// ---- T48 From Hankel rank to the shortest recurrence and rational series --------
#[theorem(
    id = "T48",
    title = "Hankel 秩推導最短線性遞迴",
    statement = "s_n=2ⁿ+3ⁿ mod 101 的 Hankel 2×2 非零、3×3 為零；BM 從前八項推得 s_n=5s_{n−1}−6s_{n−2}，另 22 項驗證",
    tol = 1e-14
)]
pub fn t48_hankel_recurrence() -> Check {
    let mut k = Check::new();
    let field = crate::field::PrimeField::new(101).unwrap();
    let (mut a, mut b) = (1, 1);
    let mut samples = Vec::new();
    for _ in 0..30 {
        samples.push(field.add(a, b));
        a = field.mul(a, 2);
        b = field.mul(b, 3);
    }
    let recurrence = crate::hankel::minimal_recurrence(&samples[..8], 101).unwrap();
    k.fact(
        recurrence == [5, 95],
        "BM characteristic polynomial x²−5x+6",
    );
    k.fact(
        crate::hankel::determinant(&samples, 2, 101) != Ok(0),
        "Hankel rank at least 2",
    );
    k.fact(
        crate::hankel::determinant(&samples, 3, 101) == Ok(0),
        "Hankel rank at most 2",
    );
    let predicted = crate::hankel::extend_recurrence(&samples[..8], &recurrence, 22, 101).unwrap();
    for (n, (&want, &got)) in samples.iter().zip(predicted.iter()).enumerate().skip(8) {
        k.fact(got == want, &format!("held-out n={n}"));
    }
    // The closed form, not the finite data, proves the law for every n:
    // S(t)=(2−5t)/(1−5t+6t²) in F_101[[t]].
    k.note(format!(
        "由前 8 項猜測分母 1−{}t−{}t² (mod 101)；由 2ⁿ+3ⁿ 作代數證明。",
        recurrence[0], recurrence[1]
    ));
    k
}

// ---- T49 Geometric normalization repairs the quintic Yukawa coefficients ---------
#[theorem(
    id = "T49",
    title = "五重三維體：週期、判別式與 GW Lambert 係數",
    statement = "加入 B-model C_zzz=5/[z³(1−3125z)] 與 ω₀⁻² 後，K_A(q)=5+2875q+4876875q²+…；反演首四個 n_d 與獨立文獻值符合",
    tol = 1e-10
)]
pub fn t49_quintic_yukawa() -> Check {
    let mut k = Check::new();
    let kq = mirror::quintic_yukawa_in_q(5).unwrap();
    let numbers = mirror::quintic_instanton_numbers(5).unwrap();
    let expected = [2875.0, 609250.0, 317206375.0, 242467530000.0];
    k.cmp_real(kq.0[0], 5.0, "classical intersection κ=5");
    for m in 1..=4 {
        let coefficient: f64 = (1..=m)
            .filter(|&d| m % d == 0)
            .map(|d| expected[d - 1] * (d as f64).powi(3))
            .sum();
        k.cmp_real(
            kq.0[m],
            coefficient,
            &format!("[q^{m}] K_A from geometric periods"),
        );
        k.cmp_real(numbers[m - 1], expected[m - 1], &format!("quintic n_{m}"));
    }
    k.fact(
        (mirror::yukawa_in_q(mirror::quintic(), 5).unwrap().0[1] - kq.0[1]).abs() > 1000.0,
        "trial κ(dq/dz)³ is not the normalized Yukawa coupling",
    );
    k.note(format!("K_A(q) first coefficients = {:?}", &kq.0[..4]));
    k
}

// ---- T50 A monomial affine scheme, Hilbert series, and coordinate duality --------
#[theorem(
    id = "T50",
    title = "仿射節點 xy=0：Hilbert 級數與坐標對偶",
    statement = "K[x,y]/(xy) 的 h₀=1、h_d=2 (d>0)，H(t)=(1−t²)/(1−t)²=(1+t)/(1−t)；x↔y 保持分次維數",
    tol = 1e-14
)]
pub fn t50_affine_hilbert() -> Check {
    use crate::geometry::MonomialIdeal2;
    const NODE: MonomialIdeal2<1> = crate::monomial_ideal2!([1, 1]);
    let mut k = Check::new();
    k.fact(NODE.hilbert_numerator() == [1, 0, -1], "numerator 1−t²");
    for degree in 0..=30 {
        let expected = if degree == 0 { 1 } else { 2 };
        k.fact(
            NODE.hilbert_coefficient(degree) == Some(expected),
            &format!("coefficient d={degree}"),
        );
        k.fact(
            NODE.hilbert_function_direct(degree) == expected,
            "standard monomial basis",
        );
        k.fact(
            NODE.swap_axes().basis_of_degree(degree).len() == expected,
            "x↔y invariant",
        );
    }
    let staircase = crate::monomial_ideal2!([2, 0], [1, 1], [0, 3]);
    for degree in 0..=25 {
        k.fact(
            staircase.hilbert_coefficient(degree)
                == Some(staircase.hilbert_function_direct(degree)),
            "lcm inclusion-exclusion vs independent enumeration",
        );
        k.fact(
            staircase.swap_axes().hilbert_coefficient(degree)
                == staircase.hilbert_coefficient(degree),
            "graded isomorphism under swapping variables",
        );
    }
    k.note("歸納：正規單項式在 d>0 僅 x^d、y^d；對偶 x↔y 是基底上的雙射。一般 numerator 用 lcm 容斥推導。");
    k
}

// ---- T51 Symplectic polarity, nilpotent shear and Pfaffian invariant -------------
#[theorem(
    id = "T51",
    title = "四維辛對偶：Pfaffian、冪零平移與行列式",
    statement = "在奇素域 F_p⁴ 上 T_v,λ(x)=x+λω(x,v)v 滿足 TᵀJT=J、(T−I)²=0、T⁻¹=T_v,−λ；Pf(MᵀJM)=det(M)Pf(J) ⇒ det T=1",
    tol = 1e-14
)]
pub fn t51_symplectic_polarity() -> Check {
    use crate::symplectic::Symplectic4;
    let mut k = Check::new();
    for p in [3, 5, 101] {
        let sp = Symplectic4::new(p).unwrap();
        let f = sp.field();
        let j = sp.form();
        let mut composite = sp.identity();
        for seed in 0..20u32 {
            let v = [
                seed % p,
                (seed + 1) % p,
                (2 * seed + 1) % p,
                (3 * seed + 2) % p,
            ];
            let lambda = (seed + 1) % p;
            let t = sp.transvection(v, lambda);
            k.fact(
                sp.from_right_dual(sp.right_dual(v)) == v,
                "nondegenerate symplectic duality",
            );
            k.fact(sp.preserves_form(t), "transvection preserves the 2-form");
            k.fact(sp.determinant(t) == 1, "volume invariant det=1");
            k.fact(
                sp.compose(t, sp.transvection(v, f.sub(0, lambda))) == sp.identity(),
                "inverse coefficient −λ",
            );
            let nilpotent = std::array::from_fn(|i| {
                std::array::from_fn(|j| f.sub(t[i][j], sp.identity()[i][j]))
            });
            k.fact(sp.compose(nilpotent, nilpotent) == [[0; 4]; 4], "(T−I)²=0");
            composite = sp.compose(t, composite);
            k.fact(
                sp.preserves_form(composite),
                "induction on composition length",
            );
            k.fact(
                sp.pfaffian(sp.pullback(j, t))
                    == Some(f.mul(sp.determinant(t), sp.pfaffian(j).unwrap())),
                "Pfaffian congruence",
            );
        }
        let mut non_symplectic = sp.identity();
        non_symplectic[0][0] = 2;
        k.fact(
            !sp.preserves_form(non_symplectic),
            "det≠1 map is not symplectic",
        );
        k.fact(
            sp.pfaffian(sp.pullback(j, non_symplectic))
                == Some(f.mul(sp.determinant(non_symplectic), sp.pfaffian(j).unwrap())),
            "Pfaffian covariance for an arbitrary map",
        );
    }
    k.note("證明：交替性令 ω(v,v)=0，故交叉項相消且剪切平方為零；外代數 ω∧ω=2Pf(J)vol 導出 Pf(MᵀJM)=det(M)Pf(J)。");
    k
}

pub fn registry() -> Vec<(&'static crate::check::TheoremMeta, crate::check::TheoremFn)> {
    theorems!(
        t1_pochhammer,
        t2_universal_recurrence,
        t3_gauss_summation,
        t4_pfaff,
        t5_euler,
        t6_connection_one,
        t7_connection_infinity,
        t8_kummer_transform,
        t9_confluence,
        t10_euler_integral,
        t11_substitution_proof,
        t12_fuchs_macro,
        t13_monodromy_relation,
        t14_spectral_exponents,
        t15_reducibility,
        t16_schwarz,
        t17_kummer24,
        t18_meijer_2f1,
        t19_meijer_1f1,
        t20_meijer_inversion,
        t21_chu_vandermonde,
        t22_kummer_theorem,
        t23_saalschutz,
        t24_clausen,
        t25_quadratic,
        t26_agm,
        t27_log_case,
        t28_degeneracy_break,
        t29_wronskian,
        t30_tricomi,
        t31_dixon,
        t32_laguerre,
        t33_hermite,
        t34_wilson,
        t35_racah_duality,
        t36_rogers_szego,
        t37_q_gauss,
        t38_rogers_ramanujan,
        t39_q_askey,
        t40_carlson_shaffer,
        t41_elliptic,
        t42_legendre_periods,
        t43_mirror,
        t44_l_functions,
        t45_quaternion_lie,
        t46_jacobi_triple,
        t47_hensel,
        t48_hankel_recurrence,
        t49_quintic_yukawa,
        t50_affine_hilbert,
        t51_symplectic_polarity
    )
}
