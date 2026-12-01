//! Run finite/numerical regression checks and discovery experiments, then report
//! their evidence in out/. A passing sample set is not a formal proof.

use hypergeom::cx::{c, cr};
use hypergeom::{discover, gauss, riemann, theorems};
use std::fmt::Write as _;
use std::fs;
use std::mem::DropGuard;
use std::time::Instant;

fn main() {
    fs::create_dir_all("out").expect("create out/");
    let t0 = Instant::now();
    println!("=== hypergeom laboratory ===");
    println!("rustc: {}", rustc_version());

    // ---------------- computational checks ----------------
    let reg = theorems::registry();
    assert!(!reg.is_empty(), "theorem registry is empty");
    let mut md = String::from("# 數值／有限精確檢查（通過不等於通式的形式證明）\n\n");
    md.push_str(
        "| id | 命題／檢查 | 樣本數 | 最大誤差指標 | 允收上限 | 判定 |\n|---|---|---:|---:|---:|:--:|\n",
    );
    let mut json = String::from("[\n");
    let mut pass = 0usize;
    let mut details = String::new();
    println!(
        "\n{:<5} {:<44} {:>8} {:>12} {:>10} {:>6}",
        "id", "title", "samples", "max_err", "tol", "verdict"
    );
    for (i, (meta, f)) in reg.iter().enumerate() {
        let t = Instant::now();
        let r = f();
        let ok = r.passed(meta.tol);
        if ok {
            pass += 1;
        }
        println!(
            "{:<5} {:<44} {:>8} {:>12.3e} {:>10.1e} {:>6}  ({:.0} ms)",
            meta.id,
            meta.title,
            r.samples,
            r.max_err,
            meta.tol,
            if ok { "PASS" } else { "FAIL" },
            t.elapsed().as_secs_f64() * 1000.0
        );
        let _ = writeln!(
            md,
            "| {} | {} | {} | {:.3e} | {:.1e} | {} |",
            meta.id,
            meta.title,
            r.samples,
            r.max_err,
            meta.tol,
            if ok { "✅" } else { "❌" }
        );
        let _ = writeln!(
            details,
            "\n### {} {}\n\n**敘述**：{}\n\n**最大誤差指標**：{:.3e}（上限 {:.1e}，{} 個樣本；依各檢查使用相對、絕對或布林指標）\n",
            meta.id, meta.title, meta.statement, r.max_err, meta.tol, r.samples
        );
        if !r.detail.is_empty() {
            details.push_str("```\n");
            details.push_str(&r.detail);
            details.push_str("```\n");
        }
        if !r.worst.is_empty() && !ok {
            let _ = writeln!(details, "最差樣本：`{}`\n", r.worst);
        }
        let error = if r.max_err.is_finite() {
            format!("{:e}", r.max_err)
        } else {
            "null".to_string()
        };
        let _ = writeln!(
            json,
            "  {{\"id\":{},\"title\":{},\"samples\":{},\"max_err\":{},\"tol\":{:e},\"pass\":{}}}{}",
            json_string(meta.id),
            json_string(meta.title),
            r.samples,
            error,
            meta.tol,
            ok,
            if i + 1 < reg.len() { "," } else { "" }
        );
    }
    json.push_str("]\n");
    md.push_str(&format!("\n**{}/{} 條通過。**\n", pass, reg.len()));
    md.push_str(&details);
    fs::write("out/theorems.md", &md).unwrap();
    fs::write("out/theorems.json", &json).unwrap();

    // ---------------- discovery experiments ----------------
    let mut dmd = String::from("# 計算發現日誌（候選關係需獨立推導或證明）\n\n");
    println!("\n=== discovery ===");
    for d in discover::run_all() {
        println!("\n--- {} {} ---", d.id, d.title);
        let _ = writeln!(
            dmd,
            "## {} {}\n\n**方法**：{}\n\n```",
            d.id, d.title, d.method
        );
        for l in &d.lines {
            println!("{l}");
            dmd.push_str(l);
            dmd.push('\n');
        }
        dmd.push_str("```\n\n");
        let _ = writeln!(dmd, "殘差/誤差指標：{:.3e}\n", d.max_err);
    }
    fs::write("out/discoveries.md", &dmd).unwrap();

    // ---------------- full Kummer list ----------------
    let (a, b, cc) = (cr(0.3), cr(0.7), cr(1.1));
    let mut kl =
        String::from("# 24 個 Kummer 解（由 P-符號自動生成），(a,b,c) = (0.3, 0.7, 1.1)\n\n");
    for s in riemann::kummer24(a, b, cc) {
        let v = s.value(c(0.25, 0.03), a, b, cc);
        let _ = writeln!(
            kl,
            "#{:<2} {:<74} 值(0.25+0.03i) = {:.12}",
            s.index,
            s.label(),
            v
        );
    }
    fs::write("out/kummer24.txt", &kl).unwrap();

    // ---------------- strategy map over the complex plane ----------------
    let mut csv = String::from("re,im,strategy_id,orbit_min_abs,value_re,value_im\n");
    let ids = [
        "exact",
        "polynomial",
        "series",
        "Euler",
        "Pfaff",
        "conn(1-z)",
        "conn(1/z)",
        "log",
        "contiguity",
        "Taylor-ODE",
    ];
    let n = 241;
    for i in 0..n {
        for j in 0..n {
            let z = c(
                -3.0 + 6.0 * i as f64 / (n - 1) as f64,
                -3.0 + 6.0 * j as f64 / (n - 1) as f64,
            );
            if z.norm() < 0.05 || (z - cr(1.0)).norm() < 0.05 {
                continue;
            }
            let e = gauss::eval(cr(0.3), cr(0.7), cr(1.3), z);
            let sid = ids
                .iter()
                .position(|s| e.strategy.starts_with(s))
                .unwrap_or(9);
            let m = (0..6)
                .map(|k| riemann::apply_map(k, z).norm())
                .fold(f64::INFINITY, f64::min);
            let _ = writeln!(
                csv,
                "{:.4},{:.4},{},{:.6},{:.10},{:.10}",
                z.re, z.im, sid, m, e.value.re, e.value.im
            );
        }
    }
    fs::write("out/strategy_map.csv", &csv).unwrap();

    println!(
        "\n=== wrote out/theorems.md, out/theorems.json, out/discoveries.md, out/kummer24.txt, out/strategy_map.csv ==="
    );
    println!("total {:.1} s", t0.elapsed().as_secs_f64());

    // Stable DropGuard writes the summary as the scope closes, before process::exit.
    let code = {
        let _guard = DropGuard::new((pass, reg.len(), t0), |(p, n, t)| {
            fs::write(
                "out/summary.txt",
                format!(
                    "theorems {p}/{n} passed\nelapsed {:.2} s\n",
                    t.elapsed().as_secs_f64()
                ),
            )
            .expect("write summary");
        });
        if pass == reg.len() { 0 } else { 1 }
    };
    std::process::exit(code);
}

fn rustc_version() -> String {
    let rustc = std::path::Path::new(env!("CARGO")).with_file_name("rustc");
    std::process::Command::new(rustc)
        .arg("--version")
        .output()
        .or_else(|_| {
            std::process::Command::new("rustc")
                .arg("--version")
                .output()
        })
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        .unwrap_or_else(|_| "unknown".into())
}

fn json_string(value: &str) -> String {
    let mut result = String::from("\"");
    for ch in value.chars() {
        match ch {
            '"' => result.push_str("\\\""),
            '\\' => result.push_str("\\\\"),
            '\n' => result.push_str("\\n"),
            '\r' => result.push_str("\\r"),
            '\t' => result.push_str("\\t"),
            c if c <= '\u{001f}' => {
                let _ = write!(result, "\\u{:04x}", c as u32);
            }
            c => result.push(c),
        }
    }
    result.push('"');
    result
}

#[cfg(test)]
mod tests {
    use super::json_string;

    #[test]
    fn json_metadata_escapes_special_characters() {
        assert_eq!(json_string("a\"b"), "\"a\\\"b\"");
        assert_eq!(json_string("\\\n"), "\"\\\\\\n\"");
        assert_eq!(json_string("\u{0001}"), "\"\\u0001\"");
    }
}
