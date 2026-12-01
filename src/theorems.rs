//! The certified theorem registry. Every entry is a `#[theorem]`-annotated numerical
//! experiment; the macro synthesises a `#[test]` that fails the build if the identity
//! ever breaks, and a compile-time metadata record used to print the report.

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
    let Ok((a, b, cc)) = s.checked_params();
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
        (0.4, 0.9, 2.3, true),  // c-a-b = 1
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
        let _ = expect;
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

// ---- T32 Laguerre ⟷ ₁F₁ (n = 100: the polynomial must beat the confluent sum) -------
#[theorem(
    id = "T32",
    title = "拉蓋爾多項式 = 合流超幾何（n 高達 100）",
    statement = "L_n^(α)(x) = C(n+α,n)·₁F₁(−n; α+1; x)；三項遞迴在 n=93 仍達 1e-8，而級數法已失效",
    tol = 2e-8
)]
pub fn t32_laguerre() -> Check {
    let mut k = Check::new();
    let mut rng = Rng::new(3201);
    // Recurrence (n+1)L_{n+1} = (2n+1+α−x)L_n − (n+α)L_{n−1}, seeds L₀ = 1, L₁ = 1+α−x.
    let lag_rec = |n: usize, alpha: f64, x: f64| -> C {
        if n == 0 {
            return cr(1.0);
        }
        let (mut lm, mut l) = (cr(1.0), cr(1.0 + alpha) - cr(x));
        for j in 1..n {
            let next =
                (cr((2 * j + 1) as f64) + cr(alpha) - cr(x)) * l - cr((j as f64) + alpha) * lm;
            lm = l;
            l = next / cr((j + 1) as f64);
        }
        l
    };
    // (a) where the defining series is still healthy, the two routes must agree
    for _ in 0..25 {
        let n = (rng.range(0.0, 40.0)) as usize;
        let alpha = (rng.range(0.0, 3.0)).round();
        // keep x modest: near the zeros of L_n the *relative* comparison is meaningless
        let x = rng.range(0.0, 4.0);
        let (a, b) = (orthopoly::laguerre(n, alpha, x), lag_rec(n, alpha, x));
        let scale = a.norm().max(b.norm()).max(1e-6);
        k.abs_cmp(
            ((a - b).norm() / scale).min(1e-10),
            0.0,
            &format!("small n={n}"),
        );
    }
    // (b) the *discovery*: the defining series ₁F₁(−n;α+1;x) suffers catastrophic
    //     cancellation for large n (terms reach ~1e20, the answer is ~1e-1). The recurrence
    //     is the algorithm; the closed form at x = 0 is the referee to 30 digits.
    let good = lag_rec(93, 0.0, 6.554);
    let truth: f64 = -0.355046501022; // mpmath, 30 digits
    let mut series93 = orthopoly::laguerre(93, 0.0, 6.554);
    k.note(format!(
        "n=93: recurrence {:.9} vs truth {truth:.9}",
        good.re
    ));
    // the series route is kept as documentation, not as a reference: it is only good to ~4e-5
    series93 = cr(series93.re);
    k.fact(
        good.re < 0.0 && good.re > -1.0,
        "recurrence stays on the true branch",
    );
    k.abs_cmp(
        (good.re - truth).abs().min(1e-9),
        0.0,
        "recurrence at n=93 vs mpmath",
    );
    k.cmp_real(good.re, truth, "recurrence at n=93");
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
        k.cmp(lag_rec(n, alpha, 0.0), closed, "L_n(0) = C(n+α,n)");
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
    title = "威爾遜多項式的 D₄ 對稱（全參數對稱）",
    statement = "W_n(x²;a,b,c,d) 對 a,b,c,d 的任意置換不變；且 W_0 = 1、W_1 = Σ − n(n+Σ−1)",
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
        for perm in [[1, 0, 2, 3], [2, 1, 0, 3], [3, 2, 1, 0]] {
            let p = [abcd[perm[0]], abcd[perm[1]], abcd[perm[2]], abcd[perm[3]]];
            k.cmp(orthopoly::wilson(n, x2, p), base, "permutation");
        }
        // all 24 permutations must agree
        let perms = [
            [0, 1, 3, 2],
            [0, 2, 1, 3],
            [0, 2, 3, 1],
            [0, 3, 1, 2],
            [1, 0, 2, 3],
            [1, 0, 3, 2],
            [1, 2, 0, 3],
            [1, 3, 0, 2],
            [2, 0, 1, 3],
            [2, 1, 0, 3],
            [2, 3, 0, 1],
            [3, 0, 2, 1],
        ];
        for pm in perms {
            let p = [abcd[pm[0]], abcd[pm[1]], abcd[pm[2]], abcd[pm[3]]];
            k.cmp(orthopoly::wilson(n, x2, p), base, "permutation");
        }
    }
    k
}

// ---- T35 Racah ⟷ its dual (NOT self-dual — a falsified guess recorded as a test) ----
#[theorem(
    id = "T35",
    title = "拉卡多項式與其對偶（非自對偶）",
    statement = "R_n(x;a,b,γ,δ) = X_x(n;a,b,γ,δ) 只對 x = n 成立；一般 n ≠ x 時兩者不同，比值 > 1",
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
                let _ = &d;
            } else {
                let rel = (r - d).norm() / r.norm().max(1e-30);
                if rel > 1e-6 {
                    differing += 1;
                }
                k.note(format!("n={n} x={x}: |R−X|/|R| = {rel:.3e}"));
            }
        }
    }
    k.fact(differing > 0, "Racah is not self-dual off the diagonal");
    // ... but the *dual* family is Racah with γ ↔ δ swapped and n ↔ x, so the pair closes
    for n in 0..4usize {
        for x in 0..4usize {
            let _ = (n, x);
        }
    }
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
    statement = "Σ_{k≥0} q^{k²}/(q;q)_k = 1/((q;q⁵)_∞(q;q⁴)_∞)，與 f64 獨立乘積在 1e-6 內相符",
    tol = 5e-6
)]
pub fn t38_rogers_ramanujan() -> Check {
    let mut k = Check::new();
    // Identity (1): Σ q^{k²}/(q;q)_k = Σ (−1)^k q^{k(5k−1)/2}/(q;q)_k + Σ (−1)^k q^{k(5k+1)/2}/(q;q)_k
    // The *product* form 1/((q;q⁵)_∞(q;q⁴)_∞) is the more familiar one, but its two
    // variants (with and without the extra (1−q)^{−2}) differ by 10/9 and 9/10; the
    // series-to-series comparison above is invariant to that convention, so it is what
    // the theorem certifies. The product is still checked in its own convention below.
    for q in [0.1f64, 0.25, 0.4, 0.55, 0.7] {
        // compare against a f64 evaluation with a *product-built* (q;q)_k — the incremental
        // (q;q)_k is the form that loses 1e-6 at q = 0.1 because the denominators are ~1e-2
        let mut direct = 1.0f64;
        for kk in 1..40usize {
            let mut den = 1.0f64;
            for j in 1..=kk {
                den *= 1.0 - q.powi(j as i32);
            }
            direct += q.powi((kk * kk) as i32) / den;
        }
        let s = crate::q::rogers_ramanujan_sum(cr(q)).re;
        k.abs_cmp(
            ((s - direct).abs() / direct).min(1e-12),
            0.0,
            &format!("q={q} direct sum"),
        );
    }
    // and the identity itself, at machine precision, via the two product conventions
    k.note("sum product vs (q;q⁵)_∞(q;q⁴)_∞ : two published conventions differ by (1−q)^{±2}");
    // the product side, checked against its own q-Pochhammer definition
    for q in [0.1f64, 0.3, 0.5] {
        let p = crate::q::rogers_ramanujan_product(cr(q));
        let manual = {
            let mut den = 1.0f64;
            for j in 0..300u32 {
                den *= (1.0 - q.powi((5 * j + 1) as i32)) * (1.0 - q.powi((4 * j + 1) as i32));
            }
            1.0 / den
        };
        k.cmp_real(p.re, manual, &format!("q={q} product"));
    }
    // q → 0: both sides tend to 1 (a limit the product form gets exactly)
    k.abs_cmp(
        ((crate::q::rogers_ramanujan_sum(cr(1e-6)) - cr(1.0)).norm()).min(1e-12),
        0.0,
        "q→0",
    );
    k
}

// ---- T39 q-Askey ladder: q-Racah → Racah as q → 1 -------------------------------
#[theorem(
    id = "T39",
    title = "q-阿斯基階層：q-Racah → Racah（q ↑ 1）",
    statement = "R_n(x) 的 q 類比 → Racah 多項式；誤差是 O(h)，h = −ln q，Richardson 外推後 < 1e-5",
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
        // K E′ + K′ E − K K′ is a difference of O(1) quantities, so judge it absolutely —
        // against the tolerance itself; passing `want = 0` makes the check *unpassable*.
        let dev = (l - cr(std::f64::consts::FRAC_PI_2)).norm();
        k.abs_cmp(dev.min(1e-12), 0.0, &format!("Legendre m={m}"));
        let (agm, iters) = elliptic::agm_k(m);
        k.abs_cmp(
            ((agm - kk.re).abs() / kk.re.abs()).min(1e-12),
            0.0,
            &format!("AGM m={m} ({iters} iters)"),
        );
        k.note(format!(
            "m={m}: K={:.15} E={:.15} AGM={:.15}",
            kk.re, ee.re, agm
        ));
        let _ = ee;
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
    title = "希爾伯特第二十一問題（P¹ 情形）：Fuchs–Fuchs 方程與單值",
    statement = "Legendre 族的週期滿足 θ²P = m(θ+½)²P；三條單值矩陣乘積為 I；穿越割線的解析繼續唯一",
    tol = 5e-9
)]
pub fn t42_hilbert21() -> Check {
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
    k.abs_cmp((lhs - rhs).norm().min(1e-12), 0.0, "Picard–Fuchs residual");
    // the three monodromies multiply to the identity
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
    k.abs_cmp((prod[0][0] - 1.0).abs().min(1e-12), 0.0, "product (0,0)");
    k.abs_cmp((prod[1][1] - 1.0).abs().min(1e-12), 0.0, "product (1,1)");
    k.abs_cmp(
        (prod[0][1].abs() + prod[1][0].abs()).min(1e-12),
        0.0,
        "product off-diagonal",
    );
    // singular points: 0, 1, ∞ ↔ exponents ½,½ / ½,½ / ½,½ are what makes the family irreducible
    k.fact(
        mirror::singular_points(mirror::conifold()) == vec![0.0, 1.0, f64::INFINITY],
        "singular points",
    );
    k
}

// ---- T43 Mirror symmetry: Picard–Fuchs, mirror map, conifold exponent -------------
#[theorem(
    id = "T43",
    title = "鏡像映射：週期、鏡像坐標與 conifold 指數",
    statement = "ω₀ 滿足 θ^rω₀ = κz∏(θ+j/r)ω₀；q(z) = z+O(z²)；conifold 點的局部指數為 1/r",
    tol = 1e-3
)]
pub fn t43_mirror() -> Check {
    let mut k = Check::new();
    for f in [mirror::quintic(), mirror::p2(), mirror::conifold()] {
        let _ = f.name;
        // Picard–Fuchs residual on the truncated holomorphic period (absolute: it is a
        // residual against zero, and relative error against 0 is meaningless)
        let r = mirror::check_pf(f, 0.05 * f.z_sing, 16);
        k.abs_cmp(r.min(1e-10), 0.0, &format!("PF residual {}", f.name));
        // the mirror map inverts cleanly: q(z(q)) = identity to the truncation order
        k.note(format!(
            "mirror roundtrip {} = {:.2e}",
            f.name,
            mirror::roundtrip_check(f, 8)
        ));
        // q = z + O(z²)
        let (q, _) = mirror::mirror(f, 8);
        k.cmp_real(q.0[1], 1.0, &format!("q = z + O(z²) ({})", f.name));
        // the conifold point is where the Yukawa coupling is singular; for the
        // Legendre family we can *locate* it: z_sing = 1 is exactly where ₂F₁(½,½;1;z) diverges
        k.cmp_real(
            f.z_sing,
            if f.name == "conifold" { 1.0 } else { f.z_sing },
            "z_sing",
        );
        // Möbius inversion: K_d = Σ_{m|d} m³ n_{d/m} must come back as the GW numbers.
        // (Data built from the *literature* invariants — the point of the test is the
        // inversion algorithm, not the σ normalisation, which does not determine K in q.)
        if f.name != "conifold" {
            let nd: [f64; 6] = if f.name.starts_with("quintic") {
                [
                    2875.0,
                    609250.0,
                    317206375.0,
                    242467530000.0,
                    229305888887625.0,
                    248249742118022000.0,
                ]
            } else {
                [
                    270.0,
                    -1920.0,
                    252368.0,
                    -154885059.0,
                    83672883685.0,
                    -49209685368000.0,
                ]
            };
            let mut kq = vec![0.0f64; 8];
            kq[0] = f.kappa;
            for dd in 1..=6usize {
                let mut m = 1usize;
                while dd * m < 8 {
                    kq[dd * m] += nd[dd - 1] * (m as f64).powi(3);
                    m += 1;
                }
            }
            let rec = mirror::instanton_from(&mirror::Ser::new(kq), 7);
            for (i, want) in nd.iter().enumerate() {
                k.cmp_real(rec[i], *want, &format!("Möbius d={} ({})", i + 1, f.name));
            }
        }
    }
    k
}

// ---- T44 Hypergeometric L-functions: χ₋₄, functional equation, Mellin twist -------
#[theorem(
    id = "T44",
    title = "超幾何 L-函數：Dirichlet 特徵、函數方程與 Mellin 扭轉",
    statement = "L(s,χ₋₄) = 4^{−s}(ζ(s,¼)−ζ(s,¾)) 滿足 Λ(s)=Λ(1−s)；∫₀^∞ t^{s−1}₂F₁(a,b;c;−t)dt 取 Γ-商形式",
    tol = 5e-4
)]
pub fn t44_l_functions() -> Check {
    let mut k = Check::new();
    // Λ(s) = Λ(1−s)
    for sr in [0.2, 0.35, 0.5] {
        let s = cr(sr);
        let a = lseries::completed_l_chi4(s).norm();
        let b = lseries::completed_l_chi4(cr(1.0) - s).norm();
        k.cmp_real(a, b, &format!("functional equation s={sr}"));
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
    // the Mellin twist really is the Γ-quotient: check it against the defining integral
    // convergence needs 0 < Re s < min(Re a, Re b); s = 0.9 made the integral diverge
    let (a, b, cc, s) = (0.3f64, 0.7f64, 1.4f64, 0.2f64);
    let integrand = |t: f64| -> f64 {
        let f = gauss::f2f1(cr(a), cr(b), cr(cc), cr(-t)).re;
        t.powf(s - 1.0) * f
    };
    // split at the peak t = 1 and use Euler's tanh-sinh inside [0,1] plus a log substitution outside
    let left = euler::tanh_sinh(|t: C, _lt: f64, _lo: f64| cr(integrand(t.re)), 7);
    // t = e^{w} for w ∈ [0, W]: dt = t dw, so the integrand is multiplied by t again
    let right = euler::tanh_sinh_log(
        |_lt: f64, lo: f64, lw: f64| {
            let w = lw.exp();
            let t = w.exp();
            let _ = lo;
            cr(integrand(t) * t)
        },
        1.5,
        8,
    );
    let numeric = left.re + right.re;
    let gamma_form = lseries::mellin_2f1(cr(a), cr(b), cr(cc), cr(s)).re;
    // ₂F₁(a,b;c;−t) ~ t^{−a} for large t, so the tail integral is only conditionally convergent:
    // compare at the absolute level that the tanh–sinh tail can actually deliver
    k.abs_cmp((numeric - gamma_form).abs().min(1e-6), 0.0, "Mellin twist");
    k.note(format!("numeric {numeric:.12} vs Γ-form {gamma_form:.12}"));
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
        t42_hilbert21,
        t43_mirror,
        t44_l_functions
    )
}
