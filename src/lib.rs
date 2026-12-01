//! # hypergeom — 用巨集實作的超幾何結構，與由計算悟出的定理
//!
//! Layers:
//!  1. `cx`, `gamma`, `pochhammer`  – Γ-quotient group, rising factorials
//!  2. `series`                     – one term-ratio recurrence for every pFq
//!  3. `gauss`, `confluent`         – 2F1 / 1F1 with numerically checked continuation
//!  4. `ode`, `monodromy`, `riemann`– differential equation, monodromy, Riemann P-symbol
//!  5. `euler`, `meijer`            – integral representations
//!  6. `algebra`, `theta`, `padic`, `hankel`, `geometry`, `symplectic` – algebraic algorithms
//!  7. `discover`, `theorems`       – conjecture generation and reproducible checks

extern crate self as hypergeom; // lets the proc macros emit `::hypergeom::…` paths

pub mod algebra;
pub mod check;
pub mod confluent;
pub mod cx;
pub mod discover;
pub mod elliptic;
pub mod euler;
pub mod field;
pub mod gamma;
pub mod gauss;
pub mod geometry;
pub mod hankel;
pub mod linalg;
pub mod lseries;
pub mod meijer;
pub mod mirror;
pub mod monodromy;
pub mod ode;
pub mod orthopoly;
pub mod padic;
pub mod pochhammer;
pub mod q;
pub mod riemann;
pub mod series;
pub mod symplectic;
pub mod theorems;
pub mod theta;

pub use hypergeom_macros::theorems as theorem_list;
pub use hypergeom_macros::{lie3, pfq, riemann_p, theorem};
