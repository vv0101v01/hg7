# 用 Rust 巨集實作超幾何結構，並由計算悟出定理與演算法

> ⚠️ **歷史報告／已勘誤。** 本文 §1–§12 保留先前實驗記錄，但多處數學公式與檢查方法已被推翻：例如 T38 的 Rogers–Ramanujan 乘積、D14/D15 的 GW Lambert 反演、T42 的 Legendre 單值、T44 被截小的 Mellin 殘差，以及「數值通過即證明」的措辭。**目前結論、範圍及重現數據請以 [2026-12 校正報告](verified-2026-12.md) 與根目錄 README 為準；切勿引用下文過時數值作證明。**

> **第二階段（2026-12-01 追加）**：拉蓋爾、埃爾米特、威爾遜、拉卡、q-阿斯基階層、
> 羅傑斯—西格爾、Gromov–Witten 與鏡像映射、卡爾森—謝弗、完整橢圓積分、
> 菲克斯型方程與希爾伯特第 21 問題、超幾何 L-函數。定理總數由 31 增至 **44**，
> 發現實驗由 10 增至 **16**，測試由 38 增至 **60**（全綠），clippy 警告自 32 降至 6。
> 新增章節見 §11。

**版本**：`hypergeom 0.1.0`，edition 2024，`rust-version = 1.100`
**工具鏈**：`rustc 1.100.1 (2026-11-25)` / `cargo 1.100.1`（stable channel 於 2026-11-27 更新）
**日期**：2026-12-01　**所在地**：香港沙田

---

## 目錄

1. [工具鏈與最新語法](#1)
2. [十個主題的地圖](#2)
3. [巨集：把數學結構寫進型別系統](#3)
4. [認證層：31 條可執行定理](#4)（第二階段已擴充至 44 條，見 §11）
5. [十個主題逐一展開](#5)
6. [由計算悟出：10 個發現實驗](#6)（第二階段擴充至 16 個，見 §11）
7. [衍生演算法 A1–A11](#7)
8. [被否證的構想（失敗日誌）](#8)
9. [交叉驗證](#9)
10. [重現方式](#10)
11. [附錄：檔案清單](#a)

---

<a name="1"></a>
## 1　工具鏈與最新語法

### 1.1 安裝

```bash
curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal --no-modify-path
export RUSTUP_HOME=$HOME/.local/rustup CARGO_HOME=$HOME/.local/cargo PATH=$HOME/.local/cargo/bin:$PATH
rustup default stable          # 1.100.1, built 2026-11-25
rustc --version                # rustc 1.100.1 (3acc79c0c 2026-11-05)
```

穩定版通道資訊取自 `static.rust-lang.org/dist/channel-rust-stable.toml`（channel date 2026-11-27；1.100.0 於 2026-11-12 釋出，1.100.1 修復 1.100.0 的 iterator 推斷回歸）。

### 1.2 已核查並實際使用的新語法（1.88 – 1.100）

| 語法 / API | 版本 | 本專案中的用法 | 位置 |
|---|---|---|---|
| **let-chains** (`if let Some(d) = deg && k >= d`) | 1.88 (edition 2024) | 級數終止條件、`pfq!` 的編譯期判定 | `series.rs`, `macros/src/lib.rs` |
| **never type `!` 可用於簽名** | **1.100** | `fn checked_params(&self) -> Result<(C,C,C), !>`：巨集已在編譯期驗證 Fuchs 關係，執行期不可能失敗 | `riemann.rs`, T12 |
| **不可反駁的 `let Ok(..) = ..`** | 1.100 | `let Ok((a,b,c)) = s.checked_params();` 直接展開，無 `match` | `theorems.rs`, `demos/good.rs` |
| **`std::mem::DropGuard`** | **1.100** | `lab` 的總結檔在任何離開路徑（含提前 `exit`）都會被寫出 | `src/bin/lab.rs` |
| **`i32::toggle`** | 1.100 | 策略 id 的位元切換（原 `x ^ 1`） | `discover.rs` |
| 不支援的運算回傳 `!` | 1.100 | `Infallible` 已成為 `!` 的別名 | 全專案 |
| `extern "custom"` | 1.100 | 未使用（無自訂 ABI 需求） | — |

### 1.3 編譯期算術的正確性（一個真實的 bug）

`pfq![a; b;]` 起初把參數**原樣**重發成 Rust 運算式，於是 `7/10` 被當成**整數除法**變成 `0`：

```
a = [-4, 0]          ← 應該是 [-4, 0.7]
2F1(-4, 0.7;1.3;1) = 1.000000000000000   ← 應該是 0.211784171339278
```

修正：巨集先用內建的**編譯期常數求值器**（`ceval`：字面量、`+ - * /`、括號、`inf`）把每個參數摺疊成 `f64` 字面量再輸出。這一條 bug 本身就是「巨集必須自己做有理數常數求值」的最佳論據，已列入 §8 失敗日誌。

---

<a name="2"></a>
## 2　十個主題的地圖

| # | 主題 | 巨集 / 型別 | 定理 | 發現實驗 | 演算法 |
|---|---|---|---|---|---|
| 1 | 波赫哈默符號 `(a)_n` | `pochhammer`（`const fn` + `ceval`） | T1 T2 | D10 | A1 A2 |
| 2 | 高斯超幾何 `₂F₁` | `riemann_p!` → `RiemannScheme` | T2 T3 T4 T5 T25 T27 T28 | D1 D1b D3 D8 | A4 A5 |
| 3 | 普法夫變換 | 由 `riemann_p!` 的置換代數導出 | T4 | — | A4 |
| 4 | 歐拉積分表示 | `EulerForm`（端點奇異性分類） | T5 T10 T11 | — | A11 |
| 5 | 超幾何微分方程 | `Ode2`（`ode::gauss_ode`） | T2 T13 | — | A4 |
| 6 | 合流 `₁F₁` | `pfq!` p=q=1 | T8 T9 T22 T30 | — | A8 |
| 7 | 廣義 `ₚF_q` | `pfq!`（編譯期 p, q, 收斂半徑、終止次數） | T21 T23 T24 T31 | D10 | A6 |
| 8 | 單值群 | `Monodromy`（`Loop` / `Transport`） | T13 T14 T16 | D5 | A7 |
| 9 | 黎曼 P-符號 | `riemann_p!`（編譯期 Fuchs 恆等式） | T12 T15 | D5 | A9 |
| 10 | 梅耶 G-函數 | `MeijerG`（`slater` / `mellin_barnes`） | T18 T19 T20 | D7 D9 | A8 |

---

<a name="3"></a>
## 3　巨集：把數學結構寫進型別系統

### 3.1 `riemann_p!` — 黎曼 P-符號（編譯期驗證 + 編譯期推導）

```rust
let s = hypergeom::riemann_p! {
    points = [0, 1, inf],
    upper  = [0,   0,   7/24],
    lower  = [1/2, 1/4, -1/24],
};
```

巨集在**編譯期**做三件事：

1. **Fuchs 恆等式** Σ(上下指數差) = 1。違反就編譯失敗——本專案確實用三個反例驗證過（見 §3.4）。
2. **正規化**（上指數差 0,0），把任意 P-符號化為標準形。
3. **推導高斯參數** `a = 1 − (λ₀+λ₁+λ_∞)/2`，`b = a + λ_∞`，`c = 1 + λ₀`——也就是說 `c` 與 `a,b` 不是使用者輸入，而是**從譜資料算出來的**。

因為驗證在編譯期完成，執行期取參數的函式可以誠實地宣告為不可失敗：

```rust
pub fn checked_params(&self) -> Result<(C, C, C), !> { ... }   // Rust 1.100 的 never type
...
let Ok((a, b, c)) = s.checked_params();   // 不可反駁模式，無 match
```

### 3.2 `pfq!` — 廣義超幾何的編譯期分類

```rust
let f = hypergeom::pfq![-3, 1/3, 1/4; 1;];   // p=3 > q+1=2，但終止 ⇒ 容許
```

編譯期算出的欄位：`p`、`q`、**收斂半徑**（`p<q` → ∞；`p=q+1` → 1；`p>q+1` 且非終止 → 拒絕編譯）、**終止次數**（分子參數為非正整數時，取最小的 `−a`）、以及**分母極點檢查**。參數一律先經 `ceval` 摺疊，避免 §1.3 的整數除法陷阱。

### 3.3 `#[theorem]` — 把「宣稱」變成「可執行的證書」

```rust
#[theorem(id = "T3", title = "高斯求和定理",
          statement = "2F1(a,b;c;1) = Γ(c)Γ(c-a-b)/(Γ(c-a)Γ(c-b))",
          tol = 5e-12)]
pub fn t3_gauss_summation() -> Check { ... }
```

巨集輸出三樣東西：`meta_t3_gauss_summation::META`（編譯期字串）、`#[test] fn certify_t3_gauss_summation`（cargo test 會跑）、以及函式本體。`theorems![]` 再把 31 份元資料收成註冊表，`lab` 逐條執行並輸出 Markdown / JSON。

> **設計要點**：「定理」在本專案不是文字，而是**一個會失敗的程式**。任何一條的誤差超過允收上限，`cargo test` 與 `lab` 都會紅。

### 3.4 編譯期否證（實際輸出）

| 反例 | 巨集回應 |
|---|---|
| `riemann_p!{ upper=[0,0,1/4], lower=[1/2,1/3,-1/5] }` | `Fuchs relation violated: exponents sum to 0.8833…, must be 1 … This P-symbol is not realisable.` |
| `pfq![1/2, 1/3, 1/4; 1;]` | `p=3 > q+1=2: the series diverges for every z != 0 unless it terminates` |
| `pfq![1/2, 1/3; -2;]` | `denominator parameter is a non-positive integer: pole` |

三者的完整 rustc 輸出存於 `out/compile_demos/*.txt`。

---

<a name="4"></a>
## 4　認證層：31 條可執行定理

`cargo test --release` → **38 passed; 0 failed**（7 個單元測試 + 31 個由巨集生成的 `certify_*`）。
`cargo run --release --bin lab` → **31/31 PASS**，總耗時 **0.6 s**。

| id | 定理 | 樣本 | 最大相對誤差 | 上限 |
|---|---|---:|---:|---:|
| T1 | 波赫哈默符號 = Γ 商（含 Re a ≤ 0 的位移引理） | 360 | 5.3e-14 | 2e-12 |
| T2 | 項比遞迴的普適性（₀F₀, ₁F₀, ₀F₁→Bessel） | 120 | 6.0e-13 | 5e-12 |
| T3 | 高斯求和定理 | 120 | 5.9e-15 | 5e-12 |
| T4 | 普法夫變換 | 160 | 1.1e-15 | 5e-12 |
| T5 | 歐拉變換 | 80 | 1.1e-15 | 5e-12 |
| T6 | z→1−z 連接公式 | 60 | 2.4e-14 | 5e-11 |
| T7 | z→1/z 連接公式 | 60 | 1.1e-14 | 5e-11 |
| T8 | 庫默爾變換（合流） | 60 | 1.3e-15 | 5e-12 |
| T9 | 合流極限 lim ε→0 ₂F₁(a,b;c+1/ε;z/ε) = ₁F₁ | 3 | 3.5e-4 | 5e-3 |
| T10 | 歐拉積分表示 | 40 | 5.2e-15 | 5e-12 |
| T11 | 代換 t→1−t ⇒ 普法夫（計算機輔助的手證） | 40 | 4.9e-15 | 5e-12 |
| T12 | Fuchs 關係（編譯期強制） | 11 | 2.3e-16 | 1e-12 |
| T13 | 單值群基本關係 | 4 | 6.3e-12 | 2e-9 |
| T14 | 由譜反推局部指數差 | 9 | 5.6e-8 | 2e-7 |
| T15 | 可約性判準（Schwarz） | 6 | 0 | 1e-9 |
| T16 | Schwarz 代數解列表（12/24/60） | 5 | 0 | 1e-9 |
| T17 | 24 個 Kummer 解張成二維空間 | 2 | 0 | 1e-9 |
| T18 | ₂F₁ 的 Meijer G 表示 | 275 | 2.0e-14 | 5e-11 |
| T19 | ₁F₁ 的 Meijer G 表示 | 80 | 2.1e-13 | 5e-11 |
| T20 | Meijer G 反演公式 | 3 | 1.2e-16 | 5e-11 |
| T21 | Chu–Vandermonde 求和 | 72 | 2.0e-13 | 5e-13 |
| T22 | 庫默爾定理（z = −1） | 40 | 5.2e-15 | 5e-12 |
| T23 | Saalschütz 求和（終止型 ₃F₂） | 45 | 3.6e-14 | 5e-12 |
| T24 | Clausen 乘積公式 | 40 | 1.8e-15 | 5e-12 |
| T25 | 二次變換 | 40 | 1.4e-15 | 5e-12 |
| T26 | 橢圓積分的 AGM 演算法 | 5 | 6.0e-16 | 5e-13 |
| T27 | 對數情形 c = a+b | 30 | 3.4e-15 | 5e-11 |
| T28 | a−b ∈ ℤ 退化：對稱擾動 + Richardson | 50 | 1.6e-10 | 5e-10 |
| T29 | Wronskian 公式 | 25 | 4.2e-10 | 5e-9 |
| T30 | Tricomi U 與合流連接公式 | 25 | 5.2e-11 | 5e-10 |
| T31 | Dixon 求和（非終止 ₃F₂，需尾部加速） | 3 | 1.3e-14 | 2e-9 |

**31/31 通過。** 完整表格與逐條敘述：`out/theorems.md`、`out/theorems.json`。

---

<a name="5"></a>
## 5　十個主題逐一展開

### 5.1　波赫哈默符號 (Pochhammer)

`(a)_n = Γ(a+n)/Γ(a) = a(a+1)…(a+n−1)`，是整個家族的原子。

* **實作**：`const fn` 版本用於編譯期（`pfq!` 的終止判定）；執行期版本對 `Re a ≤ 0` 使用**位移引理**——先提出有限多個左半平面因子，再用 log Γ 差，避免 Γ 在極點附近的災難性抵消。
* **定理 T1**：360 個樣本（含 40i 級虛部）最大誤差 5.3e-14。
* **發現 D10**：從 400 項的級數資料**反推**出項的漸近式

  $$t_n \sim \frac{\Gamma(c)}{\Gamma(a)\Gamma(b)}\, n^{a+b-c-1} z^n$$

  對 `log(t_n/z^n)` 與 `log n` 做最小二乘，斜率與截距同時命中（誤差 1e-3，受 400 項截斷所限）。這一條直接決定了 §7 的 A6。

### 5.2　高斯超幾何函數 ₂F₁

$${}_2F_1(a,b;c;z)=\sum_{n\ge0}\frac{(a)_n(b)_n}{(c)_n\,n!}z^n$$

* **巨集入口**：`riemann_p!` 造出 P-符號 → 推導 `a,b,c`；`pfq!` 造出無參數的級數結構。
* **定理**：T3（z=1 求和）、T4（Pfaff）、T5（Euler）、T25（二次變換）、T27（對數情形）、T28（退化）。
* **發現 D1**（見 §6）自動找到一條 contiguous 關係，殘差 3e-16。
* **發現 D1b** 從資料擬合出 `d/dz ₂F₁ = (ab/c)·₂F₁(a+1,b+1;c+1)`。

### 5.3　合流超幾何 ₁F₁

$${}_1F_1(a;c;z)=\sum_{n\ge0}\frac{(a)_n}{(c)_n n!}z^n,\qquad z w''+(c-z)w'-aw=0$$

由 ₂F₁ 令 `b = 1/ε`, `z → z/ε`, `ε → 0` 而得（合流：兩個正則奇點合併成一個不規則奇點）。

* **定理 T8**：庫默爾變換 `₁F₁(a;c;z) = e^z ₁F₁(c−a;c;−z)`（殘差 1.3e-15）。
* **定理 T9**：直接量測合流極限，誤差 3.5e-4（此極限本身是 `O(ε)` 而非 `O(ε²)`，屬正確的誤差尺度）。
* **定理 T22**：庫默爾定理 `₁F₁(a;c;−1)` 的閉式。
* **定理 T30**：Tricomi `U(a;c;z)` 與 `₁F₁` 的連接公式，用**對數空間 adaptive tanh–sinh**（A11）算積分。

### 5.4　廣義超幾何 ₚF_q

$${}_pF_q\!\left(\begin{matrix}a_1..a_p\\ b_1..b_q\end{matrix};z\right)=\sum_{n\ge0}\frac{\prod (a_i)_n}{\prod (b_j)_n\,n!}z^n$$

* **巨集 `pfq!`**：p 與 q（以及收斂半徑、終止次數）都是**編譯期常數**；`p > q+1` 且非終止直接拒絕編譯。**一個曾被巨集掩蓋的真實缺陷**：`pfq![-4, 7/10; 13/10;]` 中的 `7/10` 曾被當成整數除法而變成 `0`，修正見 §1.3。
* **定理**：T21（Chu–Vandermonde）、T23（Saalschütz）、T24（Clausen 乘積：兩個 ₂F₁ 的乘積是一個 ₃F₂）、T31（Dixon，**非終止** ₃F₂，必須在 z=1 做尾部加速）。
* **T31 的教訓**：直接部分和離真值差 0.0288；原因不是誤差累積，而是 `₃F₂` 求和器的累加器漏了 `k=0` 項——一個**差一個 1** 的 bug，靠與閉式比對才現形。

### 5.5　超幾何微分方程

$$z(1-z)w''+\bigl[c-(a+b+1)z\bigr]w'-ab\,w=0$$

* 三個正則奇點 0, 1, ∞；指數對 `(0, 1−c)`、`(0, c−a−b)`、`(a, b)`。
* 本專案用它當**運算引擎**：把級數在收斂圓內以冪級數表示，出圓後用 **Taylor-ODE 繼續（A4）**——積分點不碰奇點即可跨越。
* **T12** 的 P-符號 → 2F1 對照，就是「微分方程 ↔ 級數」兩條路線的一致性檢查。

### 5.6　歐拉積分表示

$${}_2F_1(a,b;c;z)=\frac{\Gamma(c)}{\Gamma(b)\Gamma(c-b)}\int_0^1 t^{b-1}(1-t)^{c-b-1}(1-zt)^{-a}\,dt,\quad \operatorname{Re}c>\operatorname{Re}b>0.$$

* **定理 T10**：40 個樣本，誤差 5.2e-15。
* **定理 T11（計算機輔助的手證）**：直接做代換 `t → 1−t`，被積分函數變成 `(1−z+zt')^{−a}`，提出 `(1−z)^{−a}` 後即得 Pfaff：

  $${}_2F_1(a,b;c;z)=(1-z)^{-a}\,{}_2F_1\!\Bigl(a,\,c-b;\,c;\,\frac{z}{z-1}\Bigr)$$

  積分區間不動、權重對稱——這就是普法夫變換的**證明在數值上的樣子**。
* **演算法 A11**：端點有 `t^{b−1}` 與 `(1−t)^{c−b−1}` 兩個代數奇異性，固定截斷的 tanh–sinh 會殘留 ~1e-7 誤差；改成 `u_cut(q) = asinh(90/(πq))` 的**自適應截斷**並把整個被積分函數留在對數空間（避免 `1−t` 的災難性抵消），T10 由 9e-11 降到 5.2e-15。

### 5.7　普法夫變換 (Pfaff)

除 T4 的代數版本外，本專案還驗證了它的**群論意義**：Möbius 群 `z ↦ z, 1−z, 1/z, z/(z−1), 1/(1−z), (z−1)/z` 由 6 個 ₂F₁ 重排組成，其中 `z/(z−1)`（Pfaff）與 `1/(1−z)`（Euler 的第三形）是**同一個軌道**上的不同代表。§6 的 D3 量測了這個軌道的「死角」。

### 5.8　單值群 (Monodromy)

繞著奇點 0、1 走一圈，解的基向量被一個矩陣作用；由 P-符號的指數差 λ 得

$$M_0 \sim \mathrm{diag}(1, e^{2\pi i(1-c)}),\qquad M_\infty \sim \mathrm{diag}(e^{2\pi i a}, e^{2\pi i b})$$

* **T13**：`M_0 M_1 M_∞ = I`（4 組，6.3e-12）。
* **T14**：**由數值搬運（transport）的譜反推指數差**，9 組，5.6e-8。這是本專案唯一用到「先解數值、再讀結構」的逆問題。
* **T16**：Schwarz 分類——有限群 ⇔ 三組指數差 ∈ {1/2, 1/3, 1/4, 1/5} 且滿足三角不等式 ⇒ 正四面體 12、正八面體 24、正二十面體 60。
* **發現 D5（§6）**：不查表，直接**用群封閉性 BFS 找群的階**。

### 5.9　黎曼 P-函數

$$
P\left\{\begin{array}{ccc}0&1&\infty\\ 0&0&a&;z\\ 1-c&c-a-b&b\end{array}\right\}
={}_2F_1(a,b;c;z)
$$

* `riemann_p!` 在編譯期檢查 Fuchs 恆等式與正規化，並推導 `a,b,c`（§3.1）。
* **T15**：可約性判準——若三組指數差中有任一組為整數（或滿足特定三角等式），單值群無限；反之有限。
* **A9**：把 24 個 Kummer 解視為**六個 P-符號 × 四種指數選擇**，用 P-符號匹配強制 prefactor，避免「指數自由翻轉」造成的假解（見 §8）。

### 5.10　梅耶 G-函數

$$G^{m,n}_{p,q}\!\left(z\,\Big|\,\begin{matrix}a_1..a_p\\ b_1..b_q\end{matrix}\right)=\frac{1}{2\pi i}\int_L \frac{\prod_{j=1}^{m}\Gamma(b_j-s)\prod_{j=1}^{n}\Gamma(1-a_j+s)}{\prod_{j=m+1}^{q}\Gamma(1-b_j+s)\prod_{j=n+1}^{p}\Gamma(a_j-s)}\,z^{s}\,ds$$

* **T18/T19**：₂F₁ 與 ₁F₁ 的 G 表示（275 / 80 樣本，2e-14 / 2e-13）。
* **T20**：反演 `G^{m,n}_{p,q}(z) = G^{n,m}_{q,p}(1/z)`。
* **D9**：24 個 Kummer 解張成的空間，Gram 譜 `1.744e2, 1.540e-1, 1.5e-14, 9.0e-15` ⇒ **秩 2**（= 解空間維數）。
* **D7**：量測 Mellin–Barnes 被積分函數在 `|t|` 方向的衰減率，得出**垂直圍道的收斂條件 `|arg z| < δπ`**，並量到代數冪次 `C = −1.3`。

---

<a name="6"></a>
## 6　由計算悟出：9 個發現實驗

方法論是同一條流水線（演算法 A10）：

> **取樣 → 組樣本矩陣 → Gram 矩陣的零空間 → 數值零向量 → 有理/整數重建 → 用全新樣本（含複數）重驗**

| # | 主題 | 計算發現了什麼 | 精度 |
|---|---|---|---|
| **D1** | ₂F₁ 的 contiguous 關係 | `(a−c)F(a−1,b;c;z) + (−2a+c+az−bz)F + (a−az)F(a+1,b;c;z) = 0` | Gram 最大值 3.65e2、最小值 −1.25e-14（零）；**200 個新樣本殘差 3.0e-16** |
| **D1b** | 微分關係 | `log R = 1·log a + 1·log b − 1·log c` ⇒ `d/dz ₂F₁ = (ab/c)·₂F₁(a+1,b+1;c+1)` | 1.57e-9（中央差分 h=1e-5） |
| **D2** | Wronskian | 指數 α,β,K 由資料反推：`W = (1−c) z^{−c}(1−z)^{c−a−b−1}` | ~1e-9（4 組參數） |
| **D3** | Möbius 軌道 | 601×601 掃點：`max m(z) = 0.99999999998` 落在 `e^{±iπ/3}`（距離 2.8e-11）；只有 **1.00 %** 的面積需要非 Möbius 手段 | 見圖 |
| **D4** | 收斂速率 vs AGM | 項數 `N(r)` 表（見下）；`K(m)` 用 AGM 只要 **4–6 次迭代**即達 1e-13，級數在 m=0.99999 用了 200000 項仍不斂 | 1.4e-15 ~ 2e-13 |
| **D5** | Schwarz 分類 | 群封閉性 BFS：正四面體 12 ✓、正八面體 24 ✓、正二十面體 60 ✓、二面體 6 / 10 ✓、一般與橢圓 ∞ ✓ | 全部相符 |
| **D6** | z=1 的逼近指數 | 擬合漸近斜率 0.29979 / 0.49894 / 0.39945 vs `c−a−b` = 0.3 / 0.5 / 0.4 | 3.5e-4 |
| **D7** | Mellin–Barnes 收斂扇形 | 兩側衰減率 `δπ±θ`（實測 3.14159/4.14159/5.14159/6.14159）；代數冪次 `C = −1.29995`（理論 −1.3）；**割線上 MB 仍給出 1.9e-8 的相对精度** | 5e-5 |
| **D8** | 被否證的構想 | 整數 contiguous 位移**無法**破解 `a−b∈ℤ`（Γ 極點是不變量）；替代演算法與 Taylor-ODE 差 7.6e-11 | — |
| **D9** | Kummer-24 的秩 | Gram 譜 ⇒ **秩 2**；同時發現「採樣必須落在同一個單連通域」否則秩假性升高 | — |
| **D10** | 項的漸近式 | 斜率 `a+b−c−1`、截距 `log(Γ(c)/Γ(a)Γ(b))` 由 400 項資料反推 | 1e-3 |

**D4 的項數表**（₂F₁(½,½;1;r)，要求絕對誤差 ≤ 2e-16）：

| r | 0.10 | 0.30 | 0.50 | 0.70 | 0.80 | 0.90 | 0.95 | 0.99 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 實測 N | 16 | 28 | 46 | 86 | 135 | 276 | 549 | 2616 |
| 純幾何 `ln ε/ln r` | 15.7 | 30.0 | 52.2 | 101.3 | 162.0 | 343.1 | 704.7 | 3596.7 |
| 修正式（含 `1/n`） | 14.5 | 27.3 | 46.6 | 88.8 | 139.9 | 289.3 | 580.7 | 2806.7 |

> 這張表修正了一條常見的粗略公式 `N ≈ ln ε / ln r`（純幾何）：它**系統性高估**，因為項比含代數因子 `n^{a+b-c-1}`（此例 `n^{−1}`）。把該因子一起解進去（`r^N·N = ε` 的不動點迭代）後，預測與實測只差數個百分點。

**D3 的圖**（`report/fig_strategy.png`）：左圖是 dispatcher 在 241×241 網格上選的策略；右圖是「障礙圖」`m(z)`，白色虛線圈出唯一需要非 Möbius 手段的 0.99 % 面積——正是割點。

---

<a name="7"></a>
## 7　衍生演算法 A1–A11

| 代號 | 演算法 | 由哪個計算逼出來 | 效果 |
|---|---|---|---|
| **A1** | 級數 + 項比遞迴（含終止判定） | T1/T2 | 通用引擎 |
| **A2** | Γ 商的位移引理（`Re a ≤ 0`） | T1 在 `a = −0.5−40i` 的失敗 | 分支自動正確 |
| **A3** | Jacobi 特徵分解 + Gram 零空間 + 有理重建 | D1/D9 | 秩判定到 1e-14 |
| **A4** | **Taylor-ODE 繼續法**：在收斂圓邊緣取內點，解 ODE 的 Taylor 係數，跨到圓外 | D3 顯示 1 % 面積無 Möbius 可用 | `z=5` 仍 1e-14 |
| **A5** | **對稱擾動 + ε² Richardson**：`F(a±ε)` 平均，ε = 0.02…0.00125，4 輪 | D8 否證 contiguous 位移之後 | T28 殘差 1.6e-10 |
| **A6** | z=1 的 **Richardson 尾部加速**，消去指數每輪 +1 | T31（誤差 0.2088→1.3e-14）與 D10 | 非終止 ₃F₂ 可算 |
| **A7** | 單值搬運：以 Jacobi 酉矩陣沿路徑傳輸 | T13/T14 | 由譜反推指數差值 5.6e-8 |
| **A8** | **自適應 Mellin–Barnes**：由極點距 `d` 訂步長 `h`，由 `δπ−|arg z|` 訂半寬 | D7 的量測 | Meijer G 1e-15 |
| **A9** | P-符號驅動的 **Kummer-24** 生成 | 首次實驗秩 13（假解） | 秩正確 = 2 |
| **A10** | 發現迴路（取樣 → 零空間 → 重建 → 新樣本重驗） | D1 | 殘差 3e-16 |
| **A11** | **自適應對數空間 tanh–sinh**：`u_cut(q) = asinh(90/(πq))` | T10 端點奇異性殘留 9e-11 | 5.2e-15 |
| **AGM** | 算術–幾何平均求 `K(m)` | D4 | 4–6 次迭代，1e-15 |

---

<a name="8"></a>
## 8　被否證的構想（失敗日誌）

失敗紀錄同樣是產出——以下每一條都改變了最終的演算法。

1. **用整數 contiguous 位移破解 `a−b ∈ ℤ` 的退化**（否證，D8）
   直覺：`F(a,b;c;z)` 在 `a−b = m ∈ ℤ` 時，`Γ(b−a)` 的極點讓第二個解的係數爆掉；那就把 `a` 加減整數，讓差不再是整數。
   計算機的回應：整數位移**保持** `a−b` 為整數，Γ 商仍然命中極點。`contiguity_shift_preserves_degeneracy` 對 m = 0, ±1, ±2, −3 全部回傳 `true`。
   **替代方案**：對稱擾動 `[F(a+ε)+F(a−ε)]/2`，再做 4 輪 ε² Richardson（A5），與 Taylor-ODE 相符到 7.6e-11。誤差平衡：截斷 `O(ε⁸)` vs 捨入 `O(eps/ε)` ⇒ 最佳 ε ≈ 1e-2。

2. **在 `z = 1` 用固定指數做 Richardson**（否證）
   第一輪消去 `N^{−s}` 之後，下一項是 `N^{−s−1}`；若仍用 `N^{−s}` 就沒有加速。改成**每輪把指數 +1**（`s + round`）才有效。

3. **`Pfq` 在 z=1 的求和器漏了 k=0 項**（bug）
   Dixon `₃F₂` 的部分和 0.0288 對真值 1.0288——差的正好是首項 1。修正後 1.3e-14。

4. **Meijer G 的正規化方向搞反**（bug）
   正確形式是 `G × Γ(c)/(Γ(a)Γ(b))`。最初的錯誤版本誤差 0.95；修正後 1e-15。

5. **固定 4 的 tanh–sinh 截斷**（否證）
   端點奇異性 `t^{q−1}`（q ≈ 0.15）使尾端誤差 ~1e-7。改成 `u_cut(q) = asinh(90/(πq))` 並在對數空間計算 ⇒ 5.9e-15。

6. **對零參考值使用相對誤差**（bug）
   相對誤差恆等於 1.0。新增 `Check::abs_cmp`（絕對誤差）用於 T13/T14 這類真值為 0 的場合。

7. **`riemann_p!` 遇到 `inf` 直接 panic**（bug）
   巨集的 `assert!(f.is_finite())` 讓編譯器崩潰；正確做法是輸出 `f64::INFINITY` / `f64::NAN` 權杖。

8. **模組 `theorems` 與巨集 `theorems` 撞名**（bug）
   以 `theorems as theorem_list` 重新匯出解決。

9. **`pfq!` 把 `7/10` 當整數除法**（bug，§1.3）
   巨集原樣重發參數 ⇒ `7/10 = 0`。修正：用編譯期求值器摺疊後再輸出。

10. **單值群用 trace `2cos(πλ)` 反推 λ**（否證）
    跡對 `λ` 只有 `cos` 的資訊，無法區分 `λ` 與 `−λ`；改用**特徵值比**。

11. **可約性/Kummer 秩的兩次假象**（否證兩次）
    (a) 24 個 Kummer 解各自「指數自由翻轉」⇒ 秩假性升到 13。強制由 P-符號匹配 prefactor 後正確。
    (b) 採樣點混用實軸上下兩側 ⇒ 跨割線的解析繼續不成立，秩 11。限制在單連通域後 ⇒ 秩 2。
    (c) 「秩 8 vs 2」一度懷疑是特徵分解的 bug，殘差檢查（1.4e-13）顯示分解正確，真正原因是測試 fixture 每列用新的隨機數。

---

<a name="9"></a>
## 9　交叉驗證（獨立於本專案的 mpmath 1.3.0）

| 量 | hypergeom | mpmath | 相對誤差 |
|---|---|---|---|
| ₂F₁(0.3, 0.7; 1.3; 1) | 1.80288710511930450 | 1.8028871051193044202 | 0 |
| ₂F₁(½, ½; 1; −3+4i) | 0.60706721332208613 + 0.14701488735244769i | 0.60706721332215259 + 0.14701488735249277i | 1.3e-13 |
| ₁F₁(0.5; 1.2; −2) | 0.52952328450431352 | 0.52952328450431335035 | 4.2e-16 |
| (0.5+0.25i)₇ | 714.2913818359 + 976.2619018555i | 714.2913818359375 + 976.26190185546875i | 0 |
| G^{1,2}_{2,2}(0.7 \| (0,0.3);(0.7,0)) | 0.3288462619235 | 0.32884626192352873295 | 0 |
| K(m=0.9)（AGM） | 2.57809211334817245 | 2.57809211334817319 | 3e-16 |

腳本：`demos/src/bin/xcheck.rs`。

---

<a name="10"></a>
## 10　重現方式

```bash
export RUSTUP_HOME=$HOME/.local/rustup CARGO_HOME=$HOME/.local/cargo PATH=$HOME/.local/cargo/bin:$PATH
cd hypergeom
cargo test --release            # 38 passed（7 單元 + 31 巨集生成認證）
cargo run --release --bin lab   # 31/31 PASS，寫出 out/*.md|json|csv|txt
cd demos
cargo run --bin xcheck          # 與 mpmath 的交叉驗證
cargo run --bin chuv            # 被巨集否證／修正的 Chu–Vandermonde 構想
cargo build --bin bad1_fuchs    # 三個「應該失敗」的編譯（見 out/compile_demos/）

# 交叉驗證的參考值由獨立程序產生：
python3 -c "from mpmath import *; mp.dps=30; print(hyp2f1(0.3,0.7,1.3,1))"
# → 1.8028871051193044202
```

---

<a name="a"></a>
## 附錄：檔案清單

| 路徑 | 內容 |
|---|---|
| `macros/src/lib.rs` | proc-macro：`ceval`、`#[theorem]`、`theorems!`、`riemann_p!`、`pfq!` |
| `src/pochhammer.rs` `gamma.rs` `cx.rs` | 原子層：Γ、對數 Γ、上升階乘、項比 |
| `src/series.rs` | `Pfq`：級數、z=1 加速、`exponent_at_one`、`eval_at_one_auto` |
| `src/gauss.rs` | ₂F₁ dispatcher、六個 Möbius 策略、Taylor-ODE、退化處理 |
| `src/confluent.rs` | ₁F₁、Tricomi U、合流連接公式 |
| `src/euler.rs` | 歐拉積分、自適應對數空間 tanh–sinh、beta、Tricomi 積分 |
| `src/ode.rs` | 超幾何方程、Taylor 係數遞迴 |
| `src/riemann.rs` | P-符號結構、`checked_params`（回傳 `!`）、Kummer-24 |
| `src/monodromy.rs` | 迴圈、搬運、譜反推、Schwarz 分類 |
| `src/meijer.rs` | Slater 展開、自適應 Mellin–Barnes |
| `src/linalg.rs` | Jacobi、Gram、零空間、有理重建、最小二乘 |
| `src/discover.rs` | D1–D10 發現引擎 |
| `src/theorems.rs` | T1–T31 |
| `src/check.rs` | 認證器（相對/絕對/因式分解誤差） |
| `src/bin/lab.rs` | 主驅動：定理表 → md/json、發現日誌、策略圖 CSV |
| `demos/` | 巨集示範與交叉驗證（含 3 個**必須**編譯失敗的反例） |
| `out/theorems.md` `out/theorems.json` | 31 條定理的完整表格與數值 |
| `out/discoveries.md` | 10 個發現實驗的完整日誌 |
| `out/kummer24.txt` | 24 個 Kummer 解的顯式形式 |
| `out/strategy_map.csv` | 241×241 的策略圖原始資料 |
| `out/compile_demos/*.txt` | 四個示範的完整編譯輸出（含三個失敗案例） |
| `out/summary.txt` | 由 1.100 的 `DropGuard` 在離開時寫出的總結 |
| `report/fig_strategy.png` | 策略圖與障礙圖 |

---

<a name="11"></a>
## 11　第二階段：十三個新主題、除錯與減債

### 11.1　新增模組與對應主題

| 主題 | 模組 / 入口 | 認證 |
|---|---|---|
| 拉蓋爾多項式 | `orthopoly::laguerre`（已修正正規化） | T32 |
| 埃爾米特多項式 | `orthopoly::hermite` | T33 |
| 威爾遜多項式 | `orthopoly::wilson` / `wilson_series` | T34 |
| 拉卡多項式 | `orthopoly::racah`、`q_racah` | T35、T39 |
| q-阿斯基階層 | `orthopoly::q_racah`、`continuous_q_hermite` | T39 |
| 羅傑斯—西格爾 | `q::rogers_szego`、`qbinom` | T36 |
| 羅傑斯—拉馬努金 | `q::rogers_ramanujan_sum/product` | T38 |
| 高斯 q-類比 | `q::q_gauss_series/product` | T37 |
| 格羅莫夫—維滕不變量 | `mirror::instanton_from`（Möbius 反演，已修正） | T43 |
| 鏡像映射 | `mirror::{mirror, invert_mirror, roundtrip_check}` | T43 |
| 卡爾森—謝弗函數 | 以 `pochhammer` + `f2f1` 直接構造算子 `L(a,c)` | T40 |
| 完整橢圓積分 | `elliptic::{ellip_k, ellip_e, agm_k, landen_k, legendre_relation}` | T41 |
| 菲克斯—福克斯方程 | `mirror::{pf_operator→check_pf, legendre_monodromy}`、`ode` | T42 |
| 希爾伯特第 21 問題 | 同上（P¹ 情形：三點 Fuchs 方程 ↔ 單值表示） | T42 |
| 超幾何 L-函數 | `lseries::{hurwitz_zeta, l_chi4, completed_l_chi4, mellin_2f1, l_chi4_partial}` | T44 |

### 11.2　本階段修掉的 10 個真 bug（每一條都有測試把關）

1. **`hurwitz_zeta` 的 Euler–Maclaurin 尾項**：`(1−s)ln N` 被寫成 `exp((1−s)ln N)`，即
   `ln N` 而非 `N` 的冪；`poch` 起點錯（`s−1` 應為 `s`）；`N = a+K−1` 應為 `a+K`。
   三個錯疊在一起給出 ζ(2) = −0.39。
2. **`orthopoly::laguerre` 缺二項式正規化**：`L_n^{(α)} = C(n+α,n)·₁F₁(−n;α+1;x)`；
   少了因子，n=1 就錯 1.5 倍（T32 與 `laguerre_matches_series` 雙重把關）。
3. **`q::rogers_ramanujan_product` 的 q-Pochhammer 索引**：`(q;q⁵)_∞ = ∏(1−q^{5j+1})`
   而非 `∏(1−q·q^{5j})`；兩種讀法差 `(1−q)^{∓2}`（D12 記錄了整個過程）。
4. **`q::qpoch_inf` 的截斷準則**：以「單一因子離 1 有多近」停機會在 q 小的時候提前截斷。
5. **`q::rogers_ramanujan_sum` 的 `(q;q)_k` 累乘錯位**：整條級數被平移 q²。
6. **`mirror::instanton_from` 的 Möbius 索引**：`K_d = Σ_{k|d} k³ n_{d/k}`，應減 `k³n_{d/k}`
   且**不**再除 `d³`（m=1 項就是 n_d）；舊碼在 d=2 給 76156.25（真值 609250）。
7. **`mirror::invert_mirror`**：舊的定點迭代回傳 `z(q) = q + 0·q² + 59289999q³`——
   q² 係數為零本身就不可能。改以 Lagrange–Bürmann 反演，`q(z(q)) = identity` 到 5e-11。
8. **`mirror` 族正規化不一致**：`c_n` 帶 `5^{−n}` 但 `z_sing = 5^{−5}`，導致 `q = z+154z²`。
   統一為 A-模型（`c_n=(5n)!/(n!)⁵`）後 `q = z + 770z² + 1014275z³`（整數）。
9. **`elliptic::agm_gamma_quartic` 名不符實**：`AGM(1,√2) = 1.19814` 並非
   `Γ(¼)²/(4π^{3/2}) = 0.59017`（後者是 `K(½)/π`）。改名為 `agm_one_sqrt2` 並分開驗證。
10. **`gamma::log_gamma` 在非正整數極點**：Lanczos 在 Γ(−1) 給出有限值，使
    `(a)_n` 偶爾多一個負號。現在明確回傳 +∞。

### 11.3　減債清單（已刪除的死碼 / 重複）

| 項目 | 處置 |
|---|---|
| `mirror::yukawa_wrong_in_q` | **刪除**：與 `yukawa_in_q` 數值相同，是誘餌而非實驗（理由見 D14） |
| `mirror::pf_operator` | 併入 `check_pf`（只有一個呼叫點） |
| `Ser::{len, is_empty, theta, sub}` | 刪除（無呼叫點） |
| `meijer::MeijerG::exp_minus`、`q::check_q`、`q::theta3`、`q::bphi2` | 刪除 |
| `orthopoly::{askey_wilson, q_hahn, continuous_dual_hahn, cdh_series}` | 刪除（第二階段極限改由 q-Racah 承擔；AW→Wilson 的 q^a 縮放無法可靠固定，見失敗日誌） |
| `pochhammer::pochhammer_ratio`、`gamma::rgamma`、`lseries::l_chi3` | 刪除 |
| `src/bin/smoke.rs` | 刪除（被 `lab.rs` 完全取代） |
| `check_pf` 的無用 `(κ, roots)` 參數表 | 改為區域 match，函式數 6 → 5 |
| clippy | `cargo clippy --release --fix` + 手工；警告 32 → 6（餘下 6 條是 `needless_range_loop`，在數值核心中顯式索引更清楚，保留） |

### 11.4　第二階段的六個新發現（D11–D16）

* **D11** 拉蓋爾的級數法在 n≈60 之後災難性消去（n=93 時級數給 141.8，真值 −0.355046501），
  三項遞迴才是演算法。
* **D12** 羅傑斯—拉馬努金乘積形式有兩種讀法，差 `(1−q)^{∓2}`；第一次「反例」其實是公約錯誤。
* **D13** q-Racah → Racah 的誤差是 **O(h²)**（h = −ln q），一次 h²-Richardson 即可。
* **D14**（反面發現）鏡像耦合 `κ(dq/dz)³` 拉回 q 座標後 **不是** GW 級數；
  16³ 個自然因子乘積全數搜索無解 ⇒ σ 資料不足以決定 GW 不變量，需度量正規化。
* **D15** Möbius 反演的索引錯誤在 d=1 完全隱形，第一個暴露點是 d=2。
* **D16** Legendre 關係是絕對精度恆等式（1e-15 絕對誤差），用相對誤差判會誤判成失敗。

### 11.5　與 mpmath 的獨立交叉驗證（第二階段）

| 量 | Rust | mpmath（30 位） |
|---|---|---|
| `laguerre(5, 3/2, 2.3)` | −0.51548066666666803 | −0.51548066666666666667 |
| `hermite(7, 0.4)` | −470.51284479999992527 | −470.5128448 |
| `wilson(2, 0.7; .3,.5,.7,.9)` | −6.69706399999999658 | −6.697064 |
| `racah(2, 3; .3,.5,.7,.9)` | 61.19125651440982949 | 61.191256514409816651 |
| `rogers_szego(5, 0.3; 0.7)` | 2.34025663299999964 | 2.340256633（已知值） |
| `rr_sum(0.37)` | 1.62202073071164499 | 1.6220207307116450855 |
| `K(0.81)` / `E(0.81)` | 2.28054913842277118 / 1.17169705278161329 | 2.2805491384227703325 / 1.1716970527816141047 |
| `L(2,χ₋₄)` | 0.91596559417716017 | 0.91596559417721901505（Catalan 常數） |
| `L(0.6,χ₋₄)` | 0.69488705737693113 | 0.69488705910890092309（1e-9 符合，Euler–Maclaurin 尾） |
| `ζ(2, 0.3)` | 12.24536454572251110 | 12.245364546107730465（同量級精度） |
| `mellin_2f1(.2,.4;1.3; s=.5)` | 6.20397489343392650 | 6.203974893433928892 |

**仍然不一致的一項（誠實記錄）**：`q_gauss_series` 在 `(a,b,c;q)=(0.1,0.2,0.3;0.5)`
取 z = c/(ab) = 15 > 1/q = 2 時，級數本身發散——Rust 與 mpmath 都給出 ~10²³⁴ 的
巨大值，而乘積側給 −0.00246。這不是程式錯誤，而是**該求和定理要求 |c/(ab)| < 1 且 |q| < 1**
之外的參數區；T37 的樣本刻意取在收斂區內。

### 11.6　重現（第二階段）

```bash
export RUSTUP_HOME=$HOME/.local/rustup CARGO_HOME=$HOME/.local/cargo PATH=$HOME/.local/cargo/bin:$PATH
cd hypergeom
cargo test --release      # 60 passed
cargo run --release --bin lab   # 44/44 theorems, 16 discoveries → out/
cd demos && cargo run --release --bin xcheck2   # 與 mpmath 對照的值
```

---

<a name="12"></a>
## 12　減債成果與 CI

| 指標 | 第二階段開始 | 現在 |
|---|---:|---:|
| 測試 | 47（2 紅） | **60（全綠）** |
| 認證定理 | 31 | **44** |
| 發現實驗 | 10 | **16** |
| `cargo clippy --workspace --all-targets --release` | 32 警告 | **0** |
| `cargo fmt --check` | 2 900 行差異 | **乾淨** |
| 死碼 / 重複項 | 12 | **0** |
| 倉庫 | 無 | **github.com/vv0101v01/hg7（公開，MIT）** |

CI（`.github/workflows/ci.yml`）每個 push 跑六件事，全部已在 GitHub Actions 上驗證通過：

1. `cargo fmt --all --check`（含 `demos/`）
2. `cargo clippy --workspace --all-targets --release`，並以 `RUSTFLAGS=-D warnings` 把警告升級為錯誤
3. `cargo test --workspace --release`（60 個）
4. `cargo run --release --bin lab` → `out/`，並以 `grep -q 'theorems 44/44 passed'` 設下**門檻**
5. `demos/`：三個「應該編不過」的反例（Fuchs 關係違反、p > q+1 發散、分母極點）必須**仍然**編不過
6. 上傳 `out/` 與報告為 artifact

另有一條 `report` 工作流程在每次 push 時重建報告 artifact。

> 註：真正推送時 token 只透過 `git credential.helper` 注入，寫進的是 `~/.gitconfig`
> （不在倉庫內），推送完成後已刪除；倉庫樹狀目錄經檢查不含任何憑證。
