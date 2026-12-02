# hg7 / hypergeom

用 Rust 2024 edition 的巨集與數值／整數實驗研究超幾何函數及其鄰近結構。**`#[theorem]` 是回歸檢查，不是形式證明**：浮點樣本只能反駁錯誤或支持候選；有限多項式的整數係數比較是精確的，但也不能單憑有限個階數證明所有階數。

截至 2026-12-01，本地以 **rustc 1.100.1**（stable）執行：51/51 個註冊檢查、89 個測試（86 library + 1 binary + 2 macro）、20 個發現日誌條目（D1、D1b、D2–D19），`cargo fmt --check` 與嚴格 Clippy 無警告。版本資訊見 [Rust 1.100.1 公告](https://blog.rust-lang.org/2026/11/27/Rust-1.100.1/)；最低版本記錄在 `Cargo.toml`。

## 本次可重現的數學範圍

| 領域 | 具體構造與限制 |
|---|---|
| 複四元數／李代數／外代數 | `algebra::{Quaternion, Vector3, Bivector3, Lie3}`；`lie3!` 以整數結構常數在編譯期檢查 3 維 Jacobi 恆等式；`[u,v]=2⋆(u∧v)`，`H⊗C≅M₂(C)`。複數點積是**雙線性**，非 Hermitian 內積。 |
| Jacobi θ／q 級數 | `theta::finite_product` 與 `finite_sum` 用不同演算法、以 `u128` 逐係數核對有限 Jacobi 三重積；`jacobi_series` 與 `jacobi_product` 在 `|q|<1, z≠0` 作浮點比較。`q::rogers_ramanujan_product` 已改正為兩個**同以 q⁵ 為底**的乘積。 |
| p-進（有限精度） | `padic::lift_simple_root` 以 Hensel 每次提升一個 p-進位，檢查素數、簡單根及模數溢位；這不是 Dwork 上同調或任意精度 p-進型別。 |
| Hankel／有理生成函數 | `hankel::{determinant, minimal_recurrence, extend_recurrence}` 在素域上以 Berlekamp–Massey 從前綴猜最短遞迴，再以留出項核對。有限資料本身不能證明無窮級數恆等式。 |
| 仿射簇／Hilbert **級數** | `monomial_ideal2!` 建立 `K[x,y]/I` 的最小單項式理想；以 lcm 容斥導出有理 Hilbert 級數，並由 `x↔y` 的分次同構證明維數不變。這不同於 Hilbert **內積空間**。 |
| 有限域辛對偶／冪零剪切 | `symplectic::Symplectic4` 以非退化交替型 `ω` 實作 `V≅V*`、`T_v,λ`、Pfaffian 與行列式；證明 `TᵀJT=J ⇒ det T=1`，但逆命題不成立。不是超辛概形。 |
| 五重三維體鏡像映射 | `mirror::quintic_yukawa_in_q` **另輸入 B-model 耦合** `5/[z³(1−3125z)]`，以週期 `ω₀`、鏡像坐標 `q` 正規化；`instanton_from_exact` 以 `i128` 精確反演 Lambert 係數。前四項由浮點週期重算並對照文獻；六項整數 round-trip 只驗證反演算法。 |

既有的 `series`、`gauss`、`confluent`、`riemann`、`meijer`、`elliptic`、`orthopoly`、`lseries` 等模組仍可用。大型研究方向（例如費曼積分、Dwork 餘極上同調、超辛概形、非交換射影模的全射）尚**沒有**在本倉庫建立嚴格定義或實作；本次不宣稱已解決。

## 由計算到推導：六個例子

1. **Jacobi 三重積。** 精確展開與 q-Pascal 遞迴核對
   `(-z;q)_N(-q/z;q)_N = Σ_{k=-N}^N z^k q^{k(k-1)/2} [2N choose N+k]_q`（測試 `N=0..8`）。一般式由**有限 q-二項式定理**推導；取 `N→∞`（`|q|<1`）得到 `θ(z;q)=(q;q)_∞(-z;q)_∞(-q/z;q)_∞`。數值 θ 的停止準則不是嚴格的尾差上界。
2. **李括號。** 複四元數乘法給出 `uv−vu=2(u×v)`；結合律蘊含 Jacobi 恆等式。`lie3!` 對基底唯一獨立的 Jacobiator 作 `i128` 精確檢查，交替三線性使它延伸到任意向量；不合法的結構常數在編譯期拒絕。
3. **Hankel → 遞迴 → 有理式。** `s_n=2^n+3^n (mod 101)` 的 Hankel 2×2 行列式非零、3×3 為零；前 8 項推出 `s_n=5s_{n-1}−6s_{n-2}`，另 22 項核對。通式不是由有限檢查「證明」：它是由 `S(t)=1/(1−2t)+1/(1−3t)=(2−5t)/(1−5t+6t²)` 直接代數推得。
4. **五重三維體與 Lambert 反演。** 單用試探式 `5(dq/dz)³` 得 `5+23100q+…`，不等於 GW 耦合。給定幾何 B-model 耦合後，`K_A(q)=5/[(1−3125z)ω₀(z)²]·[q/(z·dq/dz)]³|_{z=z(q)}`，得到 `5+2875q+4876875q²+…`。因 `K_A(q)=5+Σ_d n_d d³q^d/(1−q^d)`，應為 `K_m=Σ_{d|m}d³n_d`、`n_m=(K_m−Σ_{d|m,d<m}d³n_d)/m³`；舊碼誤把 `d³` 換成覆蓋數立方。
5. **仿射節點的 Hilbert 級數。** 在 `K[x,y]/(xy)` 中，`d=0` 的標準單項式為 `1`，`d>0` 恰為 `x^d,y^d`；以歸納法得 `h_d=2`，故 `H(t)=(1−t²)/(1−t)²=(1+t)/(1−t)`。一般二變數單項式理想由 lcm 容斥求分子；交換 `x↔y` 給出保持分次維數的對偶同構。
6. **辛對偶與 Pfaffian。** 在奇素域 `F_p⁴`，交替型 `ω` 誘導 `V→V*`；冪零平移 `T_v,λ(x)=x+λω(x,v)v` 保 `ω`，所以任意有限乘積由歸納法也保 `ω`。外平方給出 `Pf(MᵀJM)=det(M)Pf(J)`；因 `Pf(J)≠0`，保辛蘊含 `det=1`。`det=1` 的非辛對角映射提供逆命題反例。

## 巨集與驗證

```rust
const LIE: hypergeom::algebra::Lie3 = hypergeom::lie3! {
    xy = [0, 0, 2], yz = [2, 0, 0], zx = [0, 2, 0]
};
let polynomial = hypergeom::pfq![-2; -2;]; // 先終止才遇到分母的零點
assert_eq!(polynomial.degree_hint, Some(2));
assert!(polynomial.radius_hint.is_infinite());
const NODE: hypergeom::geometry::MonomialIdeal2<1> =
    hypergeom::monomial_ideal2!([1, 1]); // K[x,y]/(xy)
assert_eq!(NODE.hilbert_numerator(), vec![1, 0, -1]);
```

`riemann_p!` 僅接受標準座標 `[0,1,inf]` 的常數指數；運行期改動 P-符號後，`gauss_parameters()` 會重新驗證正規形。`demos/` 的 8 個反例由 CI **檢查預期的診斷文字**，不是把任意編譯錯誤當成成功。

```bash
cargo fmt --all --check
cargo fmt --manifest-path demos/Cargo.toml --check
cargo test --workspace --release
cargo clippy --workspace --all-targets --release -- -D warnings
cargo run --release --bin lab           # out/theorems.{md,json}、out/discoveries.md 等
cargo run --release --manifest-path demos/Cargo.toml --bin mir3
```

`out/theorems.json` 含每條檢查的樣本數、誤差和閾值；`out/discoveries.md` 記錄發現**候選**與失敗例子。完整報告（全部 51 條檢查現狀、找到並修正的 11 個問題、新增的 7 個數學結構）只有一份：[`report/report.md`](report/report.md)。範例的過時備份 `demos_src_backup/` 已移除。

## 參考

- [Rust 1.100.1](https://blog.rust-lang.org/2026/11/27/Rust-1.100.1/)、[Rust Reference：程序宏](https://doc.rust-lang.org/stable/reference/procedural-macros.html)、[Rust 2024 巨集規則](https://doc.rust-lang.org/stable/reference/macros-by-example.html)。
- [NIST DLMF §17.8：Jacobi 三重積](https://dlmf.nist.gov/17.8)、[有限版本與 q-二項式定理](https://www.emis.de/journals/EJC/Volume_1/Texfiles/v1i1r10.tex)。
- [Quintic B-model Yukawa 耦合與判別式](https://arxiv.org/pdf/1207.0496)、[五重三維體 Lambert 展開與曲線數](https://arxiv.org/pdf/1704.00164)。
- [單項式理想的 lcm／Hilbert 級數](https://math.berkeley.edu/~bernd/gsm211.pdf)、[辛平移與生成](https://math.mit.edu/~dav/sympgen.pdf)、[Pfaffian 的行列式證明](https://vesta.astro.amu.edu.pl/~breiter/lectures/mech/detsymp.pdf)。

MIT 授權，見 `LICENSE`。
