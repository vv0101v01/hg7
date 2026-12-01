# hypergeom

用 Rust 程序宏實作數學結構，並**由計算**悟出定理與演算法：
每個宣稱都是一個可執行的數值實驗，通過就等於一張證書，失敗則 build 紅。

[![CI](https://github.com/vv0101v01/hg7/actions/workflows/ci.yml/badge.svg)](https://github.com/vv0101v01/hg7/actions/workflows/ci.yml)

## 目前狀態

| 項目 | 數量 |
|---|---|
| `#[theorem]` 認證定理 | **44 / 44 通過** |
| 由計算得到的「發現」實驗 | **16** |
| 單元 / 整合測試 | **60 通過** |
| `cargo clippy --all-targets -D warnings` | **0 警告** |
| `cargo fmt --check` | **乾淨** |
| 編譯期否證（故意編不過的範例） | 3，且 CI 會檢查它們**仍然**編不過 |

## 結構

```
src/
  cx.rs         複數與誤差工具（C、Rng、rel_err）
  gamma.rs      log Γ（反射公式 + Lanczos；非正整數極點回傳 +∞）
  pochhammer.rs (a)_n
  series.rs     ₚF_q 的項比遞迴求值
  gauss.rs      ₂F₁ 派送：Taylor-ODE / 連接公式 / ε²-Richardson / z=1 尾部加速
  confluent.rs  ₁F₁、Tricomi U、Bessel
  euler.rs      歐拉積分、對數域 tanh–sinh（A11）
  meijer.rs     Meijer G 的 Mellin–Barnes 圍道積分（A8）
  monodromy.rs  單值群、解析繼續（A7）
  ode.rs        超幾何方程、Fuchs 型
  riemann.rs    黎曼 P-符號
  q.rs          q-波赫哈默、₂φ₁、q-高斯求和、羅傑斯–西格爾、羅傑斯–拉馬努金、θ₃
  orthopoly.rs  拉蓋爾、埃爾米特、威爾遜、拉卡、q-拉卡、連續 q-埃爾米特
  elliptic.rs   K、E、AGM、Landen、Legendre 關係
  mirror.rs     週期、鏡像映射（Lagrange–Bürmann 反演）、Yukawa、Möbius 反演、單值
  lseries.rs    赫維茲 ζ（Euler–Maclaurin）、L(s,χ₋₄)、函數方程、Mellin 扭轉
  discover.rs   D1–D16：由數據反推結構
  theorems.rs   T1–T44：`#[theorem]` 註冊表
  check.rs      證書格式
  bin/lab.rs    實驗室驅動器 → out/
macros/src/lib.rs  ceval、#[theorem]、theorems!、riemann_p!、pfq!
demos/          獨立套件：巨集正確用法 + 三個「應該編不過」的反例
report/         中文報告（含第二階段 §11）
out/            lab 產生的定理表、發現日誌、總結
```

## 執行

```bash
cargo test --release        # 60 個測試
cargo run --release --bin lab   # 44/44 定理 + 16 個發現 → out/
cargo clippy --all-targets --release
(cd demos && cargo run --release --bin xcheck)   # 與 mpmath 的獨立對照
```

## 值得一提的結果

* **T43 鏡像映射**：五重三維體 `q = z + 770z² + 1014275z³`，Möbius 反演給出
  `n_d = 2875, 609250, 317206375, 242467530000, 229305888887625`（整數）。
* **D14（反面發現）**：`κ(dq/dz)³` 拉回平坦座標後**不是** GW 級數
  （`5 + 23100q` vs `5 + 2875q`）；對 16³ 個自然因子乘積的窮舉搜索無解 ⇒
  `(c_n, σ_n)` 不足以決定 GW 不變量，缺的是度量正規化。
* **T32 / D11**：拉蓋爾的定義級數在 n = 93 給 141.8，真值 −0.355046501；
  三項遞迴才是演算法。
* **T38 / D12**：羅傑斯–拉馬努金乘積形式有兩種讀法，差 `(1−q)^{∓2}`。

## CI

`.github/workflows/ci.yml` 每次 push 執行：`rustfmt --check` → `clippy --workspace
--all-targets --release`（`RUSTFLAGS=-D warnings`）→ 60 個測試 → `lab` 產生 `out/` 並
**以 `theorems 44/44 passed` 為門檻** → 檢查 `demos/` 的三個反例仍然編不過 → 上傳 artifact。
若任何一條定理退步，CI 直接紅。

## 授權

MIT（見 `LICENSE`）。
