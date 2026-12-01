//! Experimental mathematics: the part that *finds* theorems instead of checking them.
//!
//! Method: evaluate a family of candidate functions at many generic points, look for a
//! numerical linear dependence (null space of the sample matrix), turn the floating point
//! null vector into small integers by continued fractions, then **re-verify at fresh
//! points, including complex ones**. A dependence that survives that is a theorem candidate;
//! the exact statement is then proved by hand (see the report).

use crate::cx::{C, Rng, c, cr, rel_err};
use crate::gamma::gamma_quotient;
use crate::gauss;
use crate::linalg::{integerize, least_squares, null_space};
use crate::meijer::MeijerG;
use crate::{monodromy, riemann};

#[derive(Clone, Debug)]
pub struct Discovery {
    pub id: &'static str,
    pub title: &'static str,
    pub method: &'static str,
    pub lines: Vec<String>,
    pub max_err: f64,
}

impl Discovery {
    fn new(id: &'static str, title: &'static str, method: &'static str) -> Self {
        Discovery {
            id,
            title,
            method,
            lines: Vec::new(),
            max_err: 0.0,
        }
    }
    fn say(&mut self, s: impl Into<String>) {
        self.lines.push(s.into());
    }
}

const MONOMIALS: [&str; 8] = ["1", "a", "b", "c", "z", "az", "bz", "cz"];

fn monomial_values(a: f64, b: f64, c: f64, z: C) -> Vec<C> {
    vec![
        cr(1.0),
        cr(a),
        cr(b),
        cr(c),
        z,
        z * cr(a),
        z * cr(b),
        z * cr(c),
    ]
}

fn render_relation(coefs: &[i64], blocks: &[&str]) -> String {
    let mut parts = Vec::new();
    for (bi, name) in blocks.iter().enumerate() {
        let mut terms = Vec::new();
        for (mi, m) in MONOMIALS.iter().enumerate() {
            let k = coefs[bi * 8 + mi];
            if k == 0 {
                continue;
            }
            let mag = k.abs();
            let t = if *m == "1" {
                format!("{mag}")
            } else if mag == 1 {
                m.to_string()
            } else {
                format!("{mag}{m}")
            };
            terms.push((k < 0, t));
        }
        if terms.is_empty() {
            continue;
        }
        let mut s = String::new();
        for (i, (neg, t)) in terms.iter().enumerate() {
            if i == 0 {
                if *neg {
                    s.push('-');
                }
            } else if *neg {
                s.push_str(" - ");
            } else {
                s.push_str(" + ");
            }
            s.push_str(t);
        }
        parts.push(format!("({s})·{name}"));
    }
    format!("{} = 0", parts.join(" + "))
}

/// D1 — discover the three-term contiguous relation in the parameter a.
pub fn contiguity() -> Discovery {
    let mut d = Discovery::new(
        "D1",
        "三項 contiguous 關係（參數 a 方向）的自動發現",
        "80 個_generic 樣本 → 80×24 樣本矩陣 → AᴴA 的零空間 → 連分數有理重建 → 新樣本驗證",
    );
    let mut rng = Rng::new(20261201);
    let mut rows: Vec<Vec<C>> = Vec::new();
    for _ in 0..80 {
        let a = rng.range(0.21, 0.89);
        let b = rng.range(0.21, 0.89);
        let cc = rng.range(1.11, 1.97);
        let z = rng.disk(0.42);
        let mono = monomial_values(a, b, cc, z);
        let f_lo = gauss::f2f1(cr(a - 1.0), cr(b), cr(cc), z);
        let f_0 = gauss::f2f1(cr(a), cr(b), cr(cc), z);
        let f_hi = gauss::f2f1(cr(a + 1.0), cr(b), cr(cc), z);
        let mut row = Vec::with_capacity(24);
        for f in [f_lo, f_0, f_hi] {
            for m in &mono {
                row.push(*m * f);
            }
        }
        let scale = row
            .iter()
            .map(|x| x.norm())
            .fold(0.0f64, f64::max)
            .max(1e-300);
        rows.push(row.into_iter().map(|x| x / cr(scale)).collect());
    }
    let (nulls, eigs) = null_space(&rows, 1e-7);
    d.say(format!(
        "Gram 特徵值：最大 {:.4e}，最小 {:.4e}；數值零空間維數 = {}",
        eigs.last().unwrap(),
        eigs[0],
        nulls.len()
    ));
    let blocks = ["F(a-1,b;c;z)", "F(a,b;c;z)", "F(a+1,b;c;z)"];
    for nv in &nulls {
        // rotate the phase so that the largest component is real, then normalise
        let imax = (0..nv.len())
            .max_by(|&i, &j| nv[i].norm().partial_cmp(&nv[j].norm()).unwrap())
            .unwrap();
        let phase = nv[imax] / cr(nv[imax].norm());
        let real: Vec<f64> = nv
            .iter()
            .map(|x| (*x / phase).re / nv[imax].norm())
            .collect();
        match integerize(&real, 64) {
            Some(coefs) => {
                d.say(format!(
                    "發現候選關係： {}",
                    render_relation(&coefs, &blocks)
                ));
                // independent verification at fresh points, complex parameters included
                let mut worst = 0.0f64;
                for _ in 0..200 {
                    let a = c(rng.range(0.15, 1.4), rng.range(-0.3, 0.3));
                    let b = c(rng.range(0.15, 1.4), rng.range(-0.3, 0.3));
                    let cc = c(rng.range(1.05, 2.6), rng.range(-0.2, 0.2));
                    let z = rng.disk(0.6);
                    let mono_c: Vec<C> = vec![cr(1.0), a, b, cc, z, a * z, b * z, cc * z];
                    let fs = [
                        gauss::f2f1(a - cr(1.0), b, cc, z),
                        gauss::f2f1(a, b, cc, z),
                        gauss::f2f1(a + cr(1.0), b, cc, z),
                    ];
                    let mut lhs = cr(0.0);
                    let mut scale = cr(0.0);
                    for bi in 0..3 {
                        for mi in 0..8 {
                            let k = coefs[bi * 8 + mi] as f64;
                            lhs += cr(k) * mono_c[mi] * fs[bi];
                            scale += cr(k.abs()) * mono_c[mi].norm() * fs[bi].norm();
                        }
                    }
                    worst = worst.max(lhs.norm() / scale.norm().max(1e-30));
                }
                d.say(format!(
                    "200 個新樣本（含複參數）的最大相對殘差 = {worst:.3e}"
                ));
                d.max_err = d.max_err.max(worst);
            }
            None => d.say("零向量無法有理化成小整數（放棄）".to_string()),
        }
    }
    d
}

/// D1b — discover d/dz F = (ab/c) F(a+1,b+1;c+1) by fitting monomial exponents.
pub fn derivative_law() -> Discovery {
    let mut d = Discovery::new(
        "D1b",
        "微分關係的指數自動擬合",
        "對 R = F'(z)/F(a+1,b+1;c+1;z) 取對數，最小二乘擬合 log R = k + p·log a + q·log b + r·log c",
    );
    let mut rng = Rng::new(777);
    let mut rows = Vec::new();
    let mut ys = Vec::new();
    for _ in 0..60 {
        let a = rng.range(0.3, 2.0);
        let b = rng.range(0.3, 2.0);
        let cc = rng.range(1.1, 3.0);
        let z = rng.range(0.05, 0.35);
        let h = 1e-5;
        let fp = (gauss::f2f1(cr(a), cr(b), cr(cc), cr(z + h))
            - gauss::f2f1(cr(a), cr(b), cr(cc), cr(z - h)))
            / cr(2.0 * h);
        let shifted = gauss::f2f1(cr(a + 1.0), cr(b + 1.0), cr(cc + 1.0), cr(z));
        let r = (fp / shifted).re;
        rows.push(vec![1.0, a.ln(), b.ln(), cc.ln()]);
        ys.push(r.ln());
    }
    let fit = least_squares(&rows, &ys).unwrap();
    d.say(format!(
        "擬合結果：log R = {:.6} + {:.6}·log a + {:.6}·log b + {:.6}·log c",
        fit[0], fit[1], fit[2], fit[3]
    ));
    let guess = [fit[0].exp(), fit[1].round(), fit[2].round(), fit[3].round()];
    d.say(format!(
        "整數化 → R = a^{}·b^{}·c^{}，即 d/dz 2F1 = (ab/c)·2F1(a+1,b+1;c+1)",
        guess[1], guess[2], guess[3]
    ));
    let mut worst = 0.0f64;
    for _ in 0..120 {
        let a = rng.range(0.2, 2.5);
        let b = rng.range(0.2, 2.5);
        let cc = rng.range(1.05, 3.5);
        let z = rng.disk(0.55);
        let h = 1e-5;
        let fp = (gauss::f2f1(cr(a), cr(b), cr(cc), z + cr(h))
            - gauss::f2f1(cr(a), cr(b), cr(cc), z - cr(h)))
            / cr(2.0 * h);
        let rhs = cr(a * b / cc) * gauss::f2f1(cr(a + 1.0), cr(b + 1.0), cr(cc + 1.0), z);
        worst = worst.max(rel_err(fp, rhs));
    }
    d.say(format!(
        "120 個複數樣本驗證（中央差分 h=1e-5）最大誤差 = {worst:.3e}"
    ));
    d.max_err = worst;
    d
}

/// D2 — recover the Wronskian exponents from data.
pub fn wronskian() -> Discovery {
    let mut d = Discovery::new(
        "D2",
        "Wronskian 的冪次由資料反推",
        "log|W| = K + α log z + β log(1-z) 的最小二乘擬合，係數與 -c、c-a-b-1 比對",
    );
    let mut rng = Rng::new(4242);
    for _ in 0..4 {
        let a = rng.range(0.2, 0.9);
        let b = rng.range(0.2, 0.9);
        let cc = rng.range(1.15, 1.9);
        let (ac, bc, c2) = (cr(a - cc + 1.0), cr(b - cc + 1.0), cr(2.0 - cc));
        let mut rows = Vec::new();
        let mut ys = Vec::new();
        for k in 1..40 {
            let z = 0.02 + 0.012 * k as f64;
            let h = 1e-6;
            let w1 = gauss::f2f1(cr(a), cr(b), cr(cc), cr(z)).re;
            let w2 = z.powf(1.0 - cc) * gauss::f2f1(ac, bc, c2, cr(z)).re;
            let w1p = (gauss::f2f1(cr(a), cr(b), cr(cc), cr(z + h)).re
                - gauss::f2f1(cr(a), cr(b), cr(cc), cr(z - h)).re)
                / (2.0 * h);
            let w2p = ((z + h).powf(1.0 - cc) * gauss::f2f1(ac, bc, c2, cr(z + h)).re
                - (z - h).powf(1.0 - cc) * gauss::f2f1(ac, bc, c2, cr(z - h)).re)
                / (2.0 * h);
            let w = w1 * w2p - w2 * w1p;
            rows.push(vec![1.0, z.ln(), (1.0 - z).ln()]);
            ys.push(w.abs().ln());
        }
        let fit = least_squares(&rows, &ys).unwrap();
        let exact = [-cc, cc - a - b - 1.0, (1.0 - cc).abs().ln()];
        d.say(format!(
            "(a,b,c)=({a:.3},{b:.3},{cc:.3}) → α={:.9} (期望 {:.9}), β={:.9} (期望 {:.9}), K={:.9} (期望 {:.9})",
            fit[1], exact[0], fit[2], exact[1], fit[0], exact[2]
        ));
        d.max_err = d
            .max_err
            .max((fit[1] - exact[0]).abs())
            .max((fit[2] - exact[1]).abs());
    }
    d.say("結論：W(z) = (1-c)·z^{-c}·(1-z)^{c-a-b-1}（Abel 恆等式的超幾何版本）".to_string());
    d
}

/// D3 — the Möbius obstruction: min over the S3 orbit of |w| cannot go below 1 at e^{±iπ/3}.
pub fn mobius_obstruction() -> Discovery {
    let mut d = Discovery::new(
        "D3",
        "Möbius 軌道的收斂障礙點",
        "在 [-3,3]² 網格上計算 m(z)=min_{φ∈S3}|φ(z)|，找最大值與最大化點，再局部細化",
    );
    let mut best = (0.0f64, c(0.0, 0.0));
    let mut count_hard = 0usize;
    let mut total = 0usize;
    let n = 601;
    for i in 0..n {
        for j in 0..n {
            let z = c(
                -3.0 + 6.0 * i as f64 / (n - 1) as f64,
                -3.0 + 6.0 * j as f64 / (n - 1) as f64,
            );
            if z.norm() < 1e-9 || (z - cr(1.0)).norm() < 1e-9 {
                continue;
            }
            let m = (0..6)
                .map(|k| riemann::apply_map(k, z).norm())
                .fold(f64::INFINITY, f64::min);
            total += 1;
            if m > 0.8 {
                count_hard += 1;
            }
            if m > best.0 {
                best = (m, z);
            }
        }
    }
    // local refinement
    let mut center = best.1;
    let mut step = 0.01;
    for _ in 0..40 {
        let mut improved = false;
        for di in -1..=1 {
            for dj in -1..=1 {
                let z = center + c(di as f64 * step, dj as f64 * step);
                let m = (0..6)
                    .map(|k| riemann::apply_map(k, z).norm())
                    .fold(f64::INFINITY, f64::min);
                if m > best.0 {
                    best = (m, z);
                    center = z;
                    improved = true;
                }
            }
        }
        if !improved {
            step *= 0.5;
        }
    }
    d.say(format!(
        "網格 {n}×{n}：max m(z) = {:.12}，在 z = {}",
        best.0, best.1
    ));
    let root = c(0.5, 3.0f64.sqrt() / 2.0);
    d.say(format!(
        "與最近的本原 6 次單位根 e^(±iπ/3) 的距離 = {:.3e}",
        (best.1 - root).norm().min((best.1 - root.conj()).norm())
    ));
    d.say(format!(
        "需要非 Möbius 手段（m(z)>0.8）的面積比例 = {:.4}%",
        100.0 * count_hard as f64 / total as f64
    ));
    // the six orbit values at the maximiser
    let vals: Vec<String> = (0..6)
        .map(|k| {
            format!(
                "|{}|={:.9}",
                riemann::MAPS[k].0,
                riemann::apply_map(k, root).norm()
            )
        })
        .collect();
    d.say(format!("在 z=e^(iπ/3)：{}", vals.join(", ")));
    let e = gauss::eval(cr(0.3), cr(0.7), cr(1.3), root);
    d.say(format!(
        "因此 dispatcher 在該點選擇策略：{}（Taylor-ODE）",
        e.strategy
    ));
    d.max_err = (best.0 - 1.0).abs();
    d
}

/// D4 — convergence law of the series and the AGM alternative for elliptic K.
pub fn convergence() -> Discovery {
    let mut d = Discovery::new(
        "D4",
        "收斂速率定律與 AGM 的二次收斂",
        "量測達到 1e-16 所需項數 N(r)，與 log(eps)/log(r) 比較；再與 AGM 迭代數比較",
    );
    d.say("純幾何預測系統性高估項數：項比含代數因子 n^{a+b-c-1}（此例為 n^-1）。");
    d.say("r      N_measured  N_geo=ln(eps)/ln r   N_refined(含 1/n)");
    for r in [0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99] {
        let e = gauss::series(cr(0.5), cr(0.5), cr(1.0), cr(r));
        let pred = (2e-16f64).ln() / r.ln();
        let mut n = pred;
        for _ in 0..60 {
            n = ((2e-16f64).ln() + n.ln()) / r.ln();
        }
        d.say(format!("{r:<6.2} {:<11} {pred:<20.1} {n:.1}", e.terms));
    }
    d.say(String::new());
    d.say("完全橢圓積分 K(m) = (π/2)·2F1(1/2,1/2;1;m)：級數 vs AGM".to_string());
    d.say("m        series_terms  AGM_iters  |K_series-K_AGM|/K".to_string());
    for m in [0.5, 0.9, 0.99, 0.999, 0.99999] {
        let e = gauss::series(cr(0.5), cr(0.5), cr(1.0), cr(m));
        let ks = std::f64::consts::FRAC_PI_2 * e.value.re;
        let (ka, iters) = agm_elliptic_k(m);
        let err = (ks - ka).abs() / ka;
        if e.terms >= 200_000 {
            d.say(format!(
                "{m:<8.5} {:<13} {:<10} {:.3e}  ← 級數達上限仍未收斂，AGM 仍正確",
                e.terms, iters, err
            ));
        } else {
            d.say(format!(
                "{m:<8.5} {:<13} {:<10} {:.3e}",
                e.terms, iters, err
            ));
            d.max_err = d.max_err.max(err);
        }
    }
    d.say("AGM：a←(a+b)/2, b←√(ab)，K = π/(2·AGM(1,√(1-m)))；每步有效位數加倍".to_string());
    d
}

pub fn agm_elliptic_k(m: f64) -> (f64, usize) {
    let mut a = 1.0f64;
    let mut b = (1.0 - m).sqrt();
    let mut k = 0;
    while (a - b).abs() > 2.0 * f64::EPSILON * a && k < 20 {
        let (na, nb) = (0.5 * (a + b), (a * b).sqrt());
        a = na;
        b = nb;
        k += 1;
    }
    (std::f64::consts::FRAC_PI_2 / a, k)
}

/// D5 — Schwarz's list, found by group closure.
pub fn schwarz() -> Discovery {
    let mut d = Discovery::new(
        "D5",
        "由單值群的封閉性重新發現 Schwarz 列表",
        "給定指數差 (λ,μ,ν) → 反解 (a,b,c) → Taylor 輸運算出 M0,M1 → PSL(2,C) 中 BFS 求階",
    );
    let cases: [(&str, f64, f64, f64); 8] = [
        ("dihedral (1/2,1/2,1/3)", 0.5, 0.5, 1.0 / 3.0),
        ("dihedral (1/2,1/2,1/5)", 0.5, 0.5, 0.2),
        ("tetrahedral (1/2,1/3,1/3)", 0.5, 1.0 / 3.0, 1.0 / 3.0),
        ("octahedral (1/2,1/3,1/4)", 0.5, 1.0 / 3.0, 0.25),
        ("icosahedral (1/2,1/3,1/5)", 0.5, 1.0 / 3.0, 0.2),
        ("icosahedral (1/2,1/3,2/5)", 0.5, 1.0 / 3.0, 0.4),
        ("generic (0.3,0.4,0.2)", 0.3, 0.4, 0.2),
        ("elliptic (0,0,0)", 0.0, 0.0, 0.0),
    ];
    d.say("case                          (a,b,c)                     order(PSL2)  Schwarz  prediction  match".to_string());
    for (name, lam, mu, nu) in cases {
        // λ=1-c, μ=c-a-b, ν=b-a  →  c=1-λ, a=(c-μ-ν)/2, b=(c-μ+ν)/2
        let cc = 1.0 - lam;
        let a = 0.5 * (cc - mu - nu);
        let b = 0.5 * (cc - mu + nu);
        let (a, b, cc) = if lam == 0.0 && mu == 0.0 && nu == 0.0 {
            (0.5, 0.5, 1.0)
        } else {
            (a, b, cc)
        };
        let m = monodromy::analyse(cr(a), cr(b), cr(cc), 260);
        let pred = monodromy::schwarz_type(lam, mu, nu);
        let ok = match (m.projective_order, pred) {
            (Some(o), Some((_, p))) => o == p,
            (None, None) => true,
            _ => false,
        };
        if !ok {
            d.max_err = 1.0;
        }
        d.say(format!(
            "{:<29} ({:>7.4},{:>7.4},{:>6.4})   {:<12} {:<20} {}",
            name,
            a,
            b,
            cc,
            m.projective_order
                .map(|o| o.to_string())
                .unwrap_or("∞ (>260)".into()),
            pred.map(|(s, p)| format!("{s} {p}"))
                .unwrap_or("infinite".into()),
            if ok { "✓" } else { "✗" }
        ));
    }
    d
}

/// D6 — the exponent at z=1 read off from the approach rate.
pub fn gauss_exponent() -> Discovery {
    let mut d = Discovery::new(
        "D6",
        "由逼近速率反推 z=1 的指數 c-a-b",
        "log|F(1-ε)-F(1)| 對 log ε 做線性擬合，斜率即為局部指數",
    );
    for (a, b, cc) in [(0.3, 0.7, 1.3), (0.2, 0.4, 1.1), (0.9, 0.2, 1.5)] {
        let f1 = gauss::at_one(cr(a), cr(b), cr(cc));
        let mut rows = Vec::new();
        let mut ys = Vec::new();
        for k in 3..10 {
            let eps = 10.0f64.powi(-k);
            let diff = (gauss::f2f1(cr(a), cr(b), cr(cc), cr(1.0 - eps)) - f1).norm();
            rows.push(vec![1.0, eps.ln()]);
            ys.push(diff.ln());
        }
        let fit = least_squares(&rows, &ys).unwrap();
        let exact = cc - a - b;
        d.say(format!(
            "(a,b,c)=({a},{b},{cc})：擬合斜率 {:.9}，c-a-b = {:.9}",
            fit[1], exact
        ));
        d.max_err = d.max_err.max((fit[1] - exact).abs());
    }
    d
}

/// D7 — the Mellin–Barnes sector, measured.
pub fn mb_sector() -> Discovery {
    let mut d = Discovery::new(
        "D7",
        "Mellin–Barnes 收斂扇形的量測",
        "量 |被積函數| 隨 |t| 的衰減斜率，與 -(δπ-|arg z|) 比較；δ = m+n-(p+q)/2",
    );
    let (a, b, cc) = (cr(0.3), cr(0.7), cr(1.3));
    let (g, _) = MeijerG::from_2f1(a, b, cc);
    d.say(format!(
        "2F1 的 G：m=1,n=2,p=2,q=2 → δ = {}",
        g.sector_delta()
    ));
    let (sigma, dist) = g.contour();
    d.say(format!(
        "圍道 σ = {sigma:.4}，到最近極點的距離 d = {dist:.4}"
    ));
    // Each Γ(x+it) contributes |t|^{x−1/2}; sum the signed exponents so the
    // index sets (0..m, 0..n, m..q, n..p) are expressed the way the formula reads
    let mut power: f64 = g.b[..g.m].iter().map(|b| b.re - sigma - 0.5).sum();
    power += g.a[..g.n]
        .iter()
        .map(|a| 1.0 - a.re + sigma - 0.5)
        .sum::<f64>();
    power -= g.b[g.m..g.q()]
        .iter()
        .map(|b| 1.0 - b.re + sigma - 0.5)
        .sum::<f64>();
    power -= g.a[g.n..g.p()]
        .iter()
        .map(|a| a.re - sigma - 0.5)
        .sum::<f64>();
    d.say(format!(
        "理論代數冪次 C = {power:.6}（|被積函數| ~ |t|^C e^(-rate·|t|)）"
    ));
    d.say("arg z    實測 rate(t>0)  預測 δπ+θ    實測 rate(t<0)  預測 δπ-θ    實測 C".to_string());
    for arg in [0.0, 1.0, 2.0, 3.0] {
        let z = C::from_polar(0.7, arg);
        let f = |t: f64| -> f64 {
            let ss = cr(sigma) + c(0.0, t);
            let mut lg = cr(0.0);
            for j in 0..g.m {
                lg += crate::gamma::log_gamma(g.b[j] - ss);
            }
            for j in 0..g.n {
                lg += crate::gamma::log_gamma(cr(1.0) - g.a[j] + ss);
            }
            for j in g.m..g.q() {
                lg -= crate::gamma::log_gamma(cr(1.0) - g.b[j] + ss);
            }
            (lg + ss * z.ln()).exp().norm()
        };
        let fit_side = |sign: f64| -> Vec<f64> {
            let mut rows = Vec::new();
            let mut ys = Vec::new();
            for k in 1..=12 {
                let t = 10.0 * k as f64;
                rows.push(vec![1.0, t, t.ln()]);
                ys.push(f(sign * t).ln());
            }
            crate::linalg::least_squares(&rows, &ys).unwrap()
        };
        let plus = fit_side(1.0);
        let minus = fit_side(-1.0);
        let dp = g.sector_delta() * std::f64::consts::PI;
        d.say(format!(
            "{arg:<8.3} {:<15.6} {:<12.6} {:<15.6} {:<12.6} {:.6}",
            -plus[1],
            dp + arg,
            minus[1],
            dp - arg,
            plus[2]
        ));
        d.max_err = d
            .max_err
            .max((-plus[1] - (dp + arg)).abs())
            .max((minus[1] - (dp - arg)).abs())
            .max((plus[2] - power).abs());
    }
    d.say("兩側衰減率不同：min(δπ+θ, δπ-θ) = δπ-|θ| 才是收斂的決定因素。".to_string());
    // on the cut the quadrature fails: show it
    let on_cut = g.mellin_barnes(cr(0.7), 45.0, 0.05);
    let inside = g.mb(c(0.7, 1e-9));
    d.say(format!(
        "割線上 (arg=π) 的 MB 值 {on_cut:.9} vs 正確值 {inside:.9} → 相對誤差 {:.2e}",
        rel_err(on_cut, inside)
    ));
    d.say("推論：|arg z| < δπ 是垂直圍道收斂的充要條件；割線上必須先用變換群把參數移進扇形（演算法 A8）".to_string());
    d
}

/// D9 — the 24 Kummer solutions span a 2-dimensional space.
pub fn kummer_rank() -> Discovery {
    let mut d = Discovery::new(
        "D9",
        "24 個 Kummer 解張成的空間維數",
        "由 P-符號的 S3 與指數選擇自動生成 24 個解 → 8 個採樣點 → 數值秩",
    );
    let (a, b, cc) = (cr(0.3), cr(0.7), cr(1.1));
    let sols = riemann::kummer24(a, b, cc);
    let pts: Vec<C> = (0..8)
        .map(|k| c(0.21 + 0.013 * k as f64, 0.02 + 0.02 * k as f64))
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
    let (_, eigs) = null_space(&rows, 1e-6);
    let r = crate::linalg::rank(&rows, 1e-6);
    d.say(format!(
        "Gram 特徵值（由大到小前 4）：{:.6e}, {:.6e}, {:.3e}, {:.3e}",
        eigs[23], eigs[22], eigs[21], eigs[20]
    ));
    d.say(format!("數值秩 = {r}（定理：解空間維數 = 2）"));
    d.say("注意：採樣點必須全在同一個單連通分支域內。混用實軸上下兩側會得到假的高秩（第一次實驗得到 11、13）。".to_string());
    for s in sols.iter().take(4) {
        d.say(format!("  #{:<2} {}", s.index, s.label()));
    }
    d.say("  …（共 24 個，完整列表見 out/kummer24.txt）".to_string());
    d.max_err = if r == 2 { 0.0 } else { 1.0 };
    d
}

/// D8 — a conjecture that the computer *refuted*, and the algorithm that replaced it.
pub fn refuted_contiguity() -> Discovery {
    let mut d = Discovery::new(
        "D8",
        "被否證的構想：用 contiguous 位移破解 a-b∈Z",
        "檢查整數位移前後的 a-b；再以對稱擾動 + Richardson 取代，與 Taylor-ODE 交叉驗證",
    );
    let mut rng = Rng::new(99);
    for m in [0.0, 1.0, 2.0, -1.0, -3.0] {
        let b = cr(0.63);
        let a = b + cr(m);
        d.say(format!(
            "a-b = {m:>3}：位移後 a±1-b = {}, {} → 整數差保持 = {}",
            m + 1.0,
            m - 1.0,
            gauss::contiguity_shift_preserves_degeneracy(a, b)
        ));
    }
    d.say(
        "結論：整數 contiguous 位移是退化情形的「不變量」，不可能破解 Γ(b-a) 的極點。".to_string(),
    );
    let mut worst = 0.0f64;
    for _ in 0..30 {
        let b = cr(rng.range(0.3, 0.9));
        let a = b + cr(rng.range(1.0, 3.0).round());
        let cc = cr(rng.range(2.5, 4.0)) + b;
        let z = C::from_polar(rng.range(1.6, 5.0), rng.range(0.3, 2.6));
        let v1 = gauss::conn_inv_z_degenerate(a, b, cc, z).value;
        let v2 = gauss::taylor_continue(a, b, cc, z).value;
        worst = worst.max(rel_err(v1, v2));
    }
    d.say(format!("替代演算法（對稱擾動 ε=0.02…0.00125 + 4 輪 ε² Richardson）與 Taylor-ODE 的最大相對差 = {worst:.3e}"));
    d.say(
        "誤差平衡：截斷 O(ε^8) vs 每次評估的捨入放大 O(eps/ε) → 最佳 ε ≈ 1e-2 量級。".to_string(),
    );
    d.max_err = worst;
    d
}

/// D10 — the algebraic factor in the term asymptotics, recovered from data.
pub fn term_asymptotics() -> Discovery {
    let mut d = Discovery::new(
        "D10",
        "級數項的代數冪次 t_n ~ n^{a+b-c-1} z^n",
        "對 log(t_n/z^n) 與 log n 做線性擬合，斜率與 a+b-c-1 比對，截距與 log(Γ(c)/Γ(a)Γ(b)) 比對",
    );
    let mut rng = Rng::new(555);
    for _ in 0..4 {
        let a = rng.range(0.2, 0.9);
        let b = rng.range(0.2, 0.9);
        let cc = rng.range(1.1, 2.0);
        let z = 0.5;
        let mut term = 1.0f64;
        let mut rows = Vec::new();
        let mut ys = Vec::new();
        for k in 0..400 {
            term *= (a + k as f64) * (b + k as f64) / ((cc + k as f64) * (k as f64 + 1.0)) * z;
            if k >= 100 {
                let n = (k + 1) as f64;
                rows.push(vec![1.0, n.ln()]);
                ys.push(term.ln() - n * z.ln());
            }
        }
        let fit = crate::linalg::least_squares(&rows, &ys).unwrap();
        let exact_slope = a + b - cc - 1.0;
        let exact_const = gamma_quotient(&[cr(cc)], &[cr(a), cr(b)]).re.ln();
        d.say(format!(
            "(a,b,c)=({a:.3},{b:.3},{cc:.3})：斜率 {:.6} (期望 {:.6})，截距 {:.6} (期望 {:.6})",
            fit[1], exact_slope, fit[0], exact_const
        ));
        d.max_err = d
            .max_err
            .max((fit[1] - exact_slope).abs())
            .max((fit[0] - exact_const).abs());
    }
    d.say("推論：2F1 在 |z|=1 的收斂由 s=Σb-Σa 決定；z=1 時 t_n ~ n^{-1-s}，故需尾部加速（演算法 A6）。".to_string());
    d
}

/// D11 — catastrophic cancellation in the Lagrange series, and where the recurrence takes over.
///
/// The defining series `L_n^{(α)}(x) = C(n+α,n) ₁F₁(−n;α+1;x)` is exact mathematics and useless
/// computing: for `n = 93, x = 6.554` its terms reach ~1e20 and cancel to a value of order 0.35,
/// so 16-digit arithmetic returns 141.8. The three-term recurrence returns −0.355046501022,
/// matching a 30-digit mpmath evaluation. **Algorithm**: recurring in n, not summing in k.
pub fn laguerre_cancellation() -> Discovery {
    let mut d = Discovery::new(
        "D11",
        "拉蓋爾：級數法的災難性消去，遞迴法的接手點",
        "同一多項式用 (i) 定義級數 (ii) 三項遞迴 求值，掃 n 找出兩者分道揚鑣的位置",
    );
    let x = 6.554f64;
    let alpha = 0.0;
    let mut first_bad = None;
    for n in 1..100usize {
        let series = crate::orthopoly::laguerre(n, alpha, x).re;
        let rec = crate::orthopoly::laguerre_recurrence(n, alpha, x);
        let rel = (series - rec).abs() / rec.abs().max(1e-300);
        if rel > 1e-6 && first_bad.is_none() {
            first_bad = Some(n);
            d.say(format!(
                "n={n}: 級數 {series:.6e} vs 遞迴 {rec:.6e}（相對差 {rel:.2e}）"
            ));
        }
        d.max_err = d
            .max_err
            .max(if rel.is_finite() { rel } else { f64::INFINITY });
    }
    d.say(format!(
        "分道揚鑣點 n* = {:?}；此後必須用遞迴（或對數域求和）",
        first_bad
    ));
    d.say("推論：正交多項式的高階求值應以遞迴為預設演算法；級數僅供低階或高精度驗證。".to_string());
    d
}

/// D12 — a failed conjecture reveals the correct product's two residue classes.
/// The first Rogers–Ramanujan product has exponents 1 and 4 modulo 5. The old
/// `(q;q⁵)_∞(q;q⁴)_∞` instead mixes moduli 5 and 4, and is not an alternate convention.
pub fn rr_conventions() -> Discovery {
    let mut d = Discovery::new(
        "D12",
        "羅傑斯—拉馬努金：從失敗的乘積找出 ±1 (mod 5)",
        "比較級數與兩個獨立乘積：同基底 q⁵ 的剩餘類 1、4，及舊碼混用 q⁴ 的錯誤版本",
    );
    let q = 0.1f64;
    let series = crate::q::rogers_ramanujan_sum(cr(q)).re;
    let mut correct = 1.0f64;
    let mut wrong = 1.0f64;
    for j in 0..300i32 {
        let first = 1.0 - q.powi(5 * j + 1);
        correct *= first * (1.0 - q.powi(5 * j + 4));
        wrong *= first * (1.0 - q.powi(4 * j + 1));
    }
    let (matching, mismatching) = (1.0 / correct, 1.0 / wrong);
    d.say(format!("級數側 = {series:.12}"));
    d.say(format!("正確剩餘類乘積 = {matching:.12}"));
    d.say(format!("舊版錯誤乘積 = {mismatching:.12}"));
    d.max_err = (series - matching).abs() / series.abs();
    d.say(format!(
        "正確公式的相對殘差 = {:.3e}；錯誤公式的相對差 = {:.3e}",
        d.max_err,
        (series - mismatching).abs() / series.abs()
    ));
    d.say(
        "結論：兩因子同以 q⁵ 為底，起點分別為 q 與 q⁴；數值相符只是檢查，通式仍需證明。"
            .to_string(),
    );
    d
}

/// D13 — q-Racah → Racah is O(h²), not O(h), in `h = −ln q`.
pub fn q_ladder_order() -> Discovery {
    let mut d = Discovery::new(
        "D13",
        "q-阿斯基階層 q→1 的收斂階",
        "對 q-Racah 與 Racah 的差做 h = −ln q 的 Richardson 表，量測收斂階",
    );
    let abgd = [0.3, 0.5, 0.7, 0.9];
    let (n, x) = (2usize, 3.0);
    let target = crate::orthopoly::racah(n, x, abgd).re;
    let mut prev: Option<(f64, f64)> = None;
    let mut order = 0.0;
    for h in [0.04f64, 0.02, 0.01, 0.005] {
        let v = crate::orthopoly::q_racah(n, x, abgd, (-h).exp()).re;
        let e = (v - target).abs();
        d.say(format!("h={h:.4}: 誤差 {e:.3e}"));
        if let Some((hp, ep)) = prev
            && e > 0.0
            && ep > 0.0
        {
            order = (ep / e).ln() / (hp / h).ln();
            d.say(format!("  局部收斂階 ≈ {order:.3}"));
        }
        prev = Some((h, e));
    }
    d.max_err = (order - 2.0).abs();
    d.say("推論：此樣本的誤差接近 O(h²)；可用 h²-Richardson 加速，精度仍須另行量測。".to_string());
    d
}

/// D14 — the trial expression κ(dq/dz)³ is not the normalized Yukawa coupling.
/// The quintic B-model supplies C_zzz=5/(z³(1−3125z)); transforming to t=log q
/// and dividing by ω₀² repairs the first coefficients, then Lambert inversion
/// recovers the published instanton numbers. A failed finite search cannot prove
/// that the period data contain insufficient information.
pub fn yukawa_normalisation() -> Discovery {
    let mut d = Discovery::new(
        "D14",
        "五重三維體：找出試探耦合遺漏的週期與判別式因子",
        "比較 κ(dq/dz)³ 和外部 B-model 耦合 5/[z³(1−3125z)]；轉換 t=log q，再以 ω₀⁻² 正規化",
    );
    let f = crate::mirror::quintic();
    let (q, _) = crate::mirror::mirror(f, 6);
    let trial = crate::mirror::yukawa_in_q(f, 6).unwrap();
    let corrected = crate::mirror::quintic_yukawa_in_q(6).unwrap();
    let numbers = crate::mirror::instanton_from(&corrected, 6);
    d.say(format!("q(z) = z + {:.1}z² + {:.1}z³", q.0[2], q.0[3]));
    d.say(format!("試探 κ(dq/dz)³ 拉回 q = {:?}", &trial.0[..4]));
    d.say(format!("正規化後的 K_A(q) = {:?}", &corrected.0[..4]));
    d.say(format!(
        "由 K_A 的 Lambert 係數反演 n₁..n₄ = {:?}",
        &numbers[..4]
    ));
    let expected = [2875.0, 609250.0, 317206375.0, 242467530000.0];
    d.max_err = numbers
        .iter()
        .zip(expected)
        .map(|(&got, want)| (got - want).abs() / want)
        .fold(0.0, f64::max);
    d.say(format!("前四個文獻值的最大相對殘差 = {:.3e}", d.max_err));
    d.say("推論：舊搜尋僅否證特定試探式，不能否證可由週期與已知幾何耦合導出 GW 數；本式另須 B-model 耦合輸入。".to_string());
    d
}

/// D15 — the *degree* carries d³ in the quintic Lambert series, not the cover index.
/// Both inversions match at d=1; a d=2 reference catches the swapped divisor.
pub fn mobius_offbyone() -> Discovery {
    let mut d = Discovery::new(
        "D15",
        "Yukawa Lambert 反演：次數 d³ 不可誤作覆蓋數 m³",
        "以文獻 n_d 生成 K_A(q)，比較正確 K_m=Σ_{d|m} d³n_d 與舊碼誤用 m³ 的反演",
    );
    let nd: [i128; 4] = [2875, 609250, 317206375, 242467530000];
    let kq = crate::mirror::lambert_coefficients_exact(5, &nd).unwrap();
    let good = crate::mirror::instanton_from_exact(&kq).unwrap();
    let mut old = [0i128; 5];
    for m in 1..5 {
        let mut residual = kq[m];
        for cover in 2..=m {
            if m.is_multiple_of(cover) {
                residual -= (cover as i128).pow(3) * old[m / cover];
            }
        }
        old[m] = residual;
    }
    for i in 0..4 {
        d.say(format!(
            "d={}: 期望 {}, 舊公式 {}",
            i + 1,
            good[i],
            old[i + 1]
        ));
    }
    d.say(format!(
        "[q²]K_A = 2875 + 8·609250 = {}；n₂ 必須除以 2³",
        kq[2]
    ));
    d.max_err = (good[1] - old[2]).abs() as f64 / good[1] as f64;
    d.say(
        "推論：不能僅以人造 K(q) 的自洽 roundtrip 作 GW 驗證；需獨立數值或外部參考值。".to_string(),
    );
    d
}

/// D16 — Legendre's relation is absolute-accuracy, not relative: `K E′ + K′ E − K K′`
/// is a difference of O(1) numbers that lands on π/2 with 1e-15 *absolute* error.
pub fn legendre_relation_precision() -> Discovery {
    let mut d = Discovery::new(
        "D16",
        "Legendre 關係的精度結構",
        "掃 m 計算 KE′+K′E−KK′ 的絕對誤差，並與機器精度比較",
    );
    let mut worst = 0.0f64;
    for m in [0.05f64, 0.2, 0.5, 0.8, 0.95, 0.99] {
        let l = crate::elliptic::legendre_relation(m).re;
        let e = (l - std::f64::consts::FRAC_PI_2).abs();
        worst = worst.max(e);
        d.say(format!("m={m:.2}: |KE′+K′E−KK′ − π/2| = {e:.2e}"));
    }
    d.max_err = worst;
    d.say(
        "推論：殘差 (L−π/2) 應以絕對誤差與零比較；若比較 L 與 π/2，亦可用以 π/2 為尺度的相對誤差。"
            .to_string(),
    );
    d
}

/// D17 — infer a rational generating function from Hankel data, then prove the guess.
pub fn hankel_rational() -> Discovery {
    let mut d = Discovery::new(
        "D17",
        "Hankel 秩 → 最短遞迴 → 有理生成函數",
        "從 s_n = 2ⁿ+3ⁿ mod 101 的前八項以 Berlekamp–Massey 猜遞迴；Hankel 行列式、22 項留出資料與代數分解核查",
    );
    let field = crate::field::PrimeField::new(101).unwrap();
    let (mut a, mut b) = (1, 1);
    let mut data = Vec::new();
    for _ in 0..30 {
        data.push(field.add(a, b));
        a = field.mul(a, 2);
        b = field.mul(b, 3);
    }
    let recurrence = crate::hankel::minimal_recurrence(&data[..8], 101).unwrap();
    let (h2, h3) = (
        crate::hankel::determinant(&data, 2, 101).unwrap(),
        crate::hankel::determinant(&data, 3, 101).unwrap(),
    );
    let predicted = crate::hankel::extend_recurrence(&data[..8], &recurrence, 22, 101).unwrap();
    let discrepancies = predicted.iter().zip(&data).filter(|(x, y)| x != y).count();
    d.say(format!(
        "H₂ 行列式={h2}，H₃ 行列式={h3}；BM 前八項得 c={recurrence:?}"
    ));
    d.say(format!("預測後 22 項的不符數 = {discrepancies}"));
    if recurrence == [5, 95] && h2 != 0 && h3 == 0 && discrepancies == 0 {
        d.say(
            "候選：S(t)=(2−5t)/(1−5t+6t²)；因 1−5t+6t²=(1−2t)(1−3t)，由原定義即可代數證明。"
                .to_string(),
        );
    }
    d.max_err = discrepancies as f64 + u8::from(recurrence != [5, 95] || h2 == 0 || h3 != 0) as f64;
    d
}

/// D18 — infer a rational Hilbert series from standard monomials, then count by induction.
pub fn affine_hilbert() -> Discovery {
    let mut d = Discovery::new(
        "D18",
        "仿射節點 xy=0：有限分次計數到有理 Hilbert 級數",
        "列舉 K[x,y]/(xy) 的前 12 個標準單項式基底，再以 lcm 容斥求 numerator；比較 x↔y 對偶",
    );
    let node = crate::monomial_ideal2!([1, 1]);
    let counts: Vec<_> = (0..12)
        .map(|degree| node.hilbert_function_direct(degree))
        .collect();
    let numerator = node.hilbert_numerator();
    d.say(format!(
        "h_0..h_11 = {counts:?}；H(t) 的分母 (1−t)²、numerator = {numerator:?}"
    ));
    d.say(format!(
        "x↔y 後 numerator = {:?}",
        node.swap_axes().hilbert_numerator()
    ));
    let ok = counts[0] == 1
        && counts[1..].iter().all(|&h| h == 2)
        && numerator == [1, 0, -1]
        && node.swap_axes().hilbert_numerator() == numerator;
    d.max_err = f64::from(!ok);
    d.say("推導而非猜測：每個 d>0 的基底恰為 x^d、y^d；乘上變數並刪除含 xy 項給出歸納步。交換座標是分次代數同構。".to_string());
    d
}

/// D19 — Pfaffian records volume but does not by itself certify symplecticity.
pub fn symplectic_duality() -> Discovery {
    let mut d = Discovery::new(
        "D19",
        "辛對偶與 Pfaffian：行列式不變量的充要性陷阱",
        "構造 F₅ 的辛平移及一個 det=1、卻不保辛形式的映射；對照外平方的不變量",
    );
    let sp = crate::symplectic::Symplectic4::new(5).unwrap();
    let t = sp.transvection([1, 2, 0, 1], 3);
    let mut counterexample = sp.identity();
    counterexample[0][0] = 4;
    counterexample[1][1] = 4;
    let pf = sp.pfaffian(sp.form()).unwrap();
    d.say(format!(
        "Pf(J)={pf}；辛平移 det={}，TᵀJT=J：{}",
        sp.determinant(t),
        sp.preserves_form(t)
    ));
    d.say(format!(
        "對角反例 det={}，TᵀJT=J：{}；Pf(TᵀJT)=Pf(J)：{}",
        sp.determinant(counterexample),
        sp.preserves_form(counterexample),
        sp.pfaffian(sp.pullback(sp.form(), counterexample)) == Some(pf)
    ));
    let ok = sp.preserves_form(t)
        && sp.determinant(t) == 1
        && sp.determinant(counterexample) == 1
        && !sp.preserves_form(counterexample);
    d.max_err = f64::from(!ok);
    d.say("由 ω∧ω=2Pf(J)·vol 及拉回的自然性推得 Pf(TᵀJT)=det(T)Pf(J)。所以保辛 ⇒ det=1；反例表明反向不成立。".to_string());
    d
}

pub fn run_all() -> Vec<Discovery> {
    vec![
        contiguity(),
        derivative_law(),
        wronskian(),
        mobius_obstruction(),
        convergence(),
        schwarz(),
        gauss_exponent(),
        mb_sector(),
        refuted_contiguity(),
        kummer_rank(),
        term_asymptotics(),
        laguerre_cancellation(),
        rr_conventions(),
        q_ladder_order(),
        yukawa_normalisation(),
        mobius_offbyone(),
        legendre_relation_precision(),
        hankel_rational(),
        affine_hilbert(),
        symplectic_duality(),
    ]
}
