//! Procedural macros that turn *mathematical structure* into Rust types.
//!
//! * `#[theorem(...)]`  – attaches a statement + tolerance to a finite/numerical check,
//!   synthesising a regression `#[test]` and metadata (not a general proof).
//! * `theorems!(f, g, ...)` – builds the registry of certified theorems.
//! * `riemann_p!{...}` – a Riemann P-symbol. The **Fuchs relation** (sum of all exponents
//!   equals 1 for a second-order equation with three regular singular points) is checked
//!   *at compile time*; the Gauss parameters (a, b, c) are *derived* at compile time.
//! * `pfq![a..; b..; ]` – generalised hypergeometric series; the macro computes p, q, the
//!   convergence class and the termination degree of a terminating series at compile time.
//! * `lie3!{xy=..., yz=..., zx=...}` – antisymmetric 3D bracket with an exact
//!   compile-time Jacobi check on the basis (trilinearity extends it to all vectors).

use proc_macro::TokenStream;
use quote::{format_ident, quote};
use syn::parse::{Parse, ParseStream, Parser};
use syn::punctuated::Punctuated;
use syn::{Expr, Ident, ItemFn, Lit, Meta, Token, parse_macro_input};

// ---------------------------------------------------------------------------
// tiny compile-time constant evaluator (literals, + - * /, parentheses, `inf`)
// ---------------------------------------------------------------------------
fn ceval(e: &Expr) -> Result<f64, syn::Error> {
    match e {
        Expr::Lit(l) => match &l.lit {
            Lit::Float(f) => f.base10_parse::<f64>(),
            Lit::Int(i) => Ok(i.base10_parse::<i64>()? as f64),
            other => Err(syn::Error::new_spanned(other, "expected numeric literal")),
        },
        Expr::Unary(u) => match u.op {
            syn::UnOp::Neg(_) => Ok(-ceval(&u.expr)?),
            _ => Err(syn::Error::new_spanned(u, "unsupported unary op")),
        },
        Expr::Binary(b) => {
            let (l, r) = (ceval(&b.left)?, ceval(&b.right)?);
            Ok(match b.op {
                syn::BinOp::Add(_) => l + r,
                syn::BinOp::Sub(_) => l - r,
                syn::BinOp::Mul(_) => l * r,
                syn::BinOp::Div(_) => l / r,
                _ => return Err(syn::Error::new_spanned(b, "unsupported binary op")),
            })
        }
        Expr::Paren(p) => ceval(&p.expr),
        Expr::Group(g) => ceval(&g.expr),
        Expr::Path(p) => {
            let s = p
                .path
                .get_ident()
                .map(|i| i.to_string())
                .unwrap_or_default();
            match s.as_str() {
                "inf" | "INF" | "infty" => Ok(f64::INFINITY),
                _ => Err(syn::Error::new_spanned(
                    p,
                    "only `inf` is allowed as a symbol",
                )),
            }
        }
        other => Err(syn::Error::new_spanned(
            other,
            "not a compile-time constant",
        )),
    }
}

// ---------------------------------------------------------------------------
// #[theorem(id = "..", title = "..", statement = "..", tol = 1e-12)]
// ---------------------------------------------------------------------------
#[proc_macro_attribute]
pub fn theorem(attr: TokenStream, item: TokenStream) -> TokenStream {
    let f = parse_macro_input!(item as ItemFn);
    let args = match syn::punctuated::Punctuated::<Meta, Token![,]>::parse_terminated.parse(attr) {
        Ok(a) => a,
        Err(e) => return e.to_compile_error().into(),
    };
    let (mut id, mut title, mut statement) = (None, None, None);
    let mut tol: f64 = 1e-11;
    let mut seen = std::collections::BTreeSet::new();
    for m in args {
        let Meta::NameValue(nv) = m else {
            return syn::Error::new_spanned(m, "expected a name = value attribute")
                .to_compile_error()
                .into();
        };
        let key = nv
            .path
            .get_ident()
            .map(|i| i.to_string())
            .unwrap_or_default();
        if !seen.insert(key.clone()) {
            return syn::Error::new_spanned(nv, "duplicate theorem attribute")
                .to_compile_error()
                .into();
        }
        match key.as_str() {
            "id" | "title" | "statement" => {
                let Expr::Lit(l) = &nv.value else {
                    return syn::Error::new_spanned(&nv.value, "expected a nonempty string")
                        .to_compile_error()
                        .into();
                };
                let Lit::Str(s) = &l.lit else {
                    return syn::Error::new_spanned(l, "expected a nonempty string")
                        .to_compile_error()
                        .into();
                };
                if s.value().trim().is_empty() {
                    return syn::Error::new_spanned(s, "theorem metadata cannot be empty")
                        .to_compile_error()
                        .into();
                }
                match key.as_str() {
                    "id" => id = Some(s.value()),
                    "title" => title = Some(s.value()),
                    _ => statement = Some(s.value()),
                }
            }
            "tol" => {
                tol = match ceval(&nv.value) {
                    Ok(value) if value.is_finite() && value > 0.0 => value,
                    _ => {
                        return syn::Error::new_spanned(
                            &nv.value,
                            "tolerance must be a finite positive constant",
                        )
                        .to_compile_error()
                        .into();
                    }
                };
            }
            _ => {
                return syn::Error::new_spanned(nv, "unknown theorem attribute")
                    .to_compile_error()
                    .into();
            }
        }
    }
    let (Some(id), Some(title), Some(statement)) = (id, title, statement) else {
        return syn::Error::new_spanned(&f.sig.ident, "theorem needs id, title and statement")
            .to_compile_error()
            .into();
    };
    let name = &f.sig.ident;
    let meta_mod = format_ident!("meta_{}", name);
    let test_name = format_ident!("certify_{}", name);
    let out = quote! {
        #f

        #[allow(non_snake_case)]
        pub mod #meta_mod {
            pub const META: ::hypergeom::check::TheoremMeta = ::hypergeom::check::TheoremMeta {
                id: #id,
                title: #title,
                statement: #statement,
                tol: #tol,
            };
        }

        #[cfg(test)]
        #[test]
        fn #test_name() {
            let r = #name();
            assert!(
                r.passed(#tol),
                "{} failed: {} samples, max error {:.3e} (limit {:.1e}); worst: {}\n{}",
                #id, r.samples, r.max_err, #tol, r.worst, r.detail
            );
        }
    };
    out.into()
}

// ---------------------------------------------------------------------------
// theorems!(f, g, ...)  ->  Vec<(&TheoremMeta, fn() -> Check)>
// ---------------------------------------------------------------------------
struct Names(Punctuated<Ident, Token![,]>);
impl Parse for Names {
    fn parse(input: ParseStream) -> syn::Result<Self> {
        Ok(Names(Punctuated::parse_terminated(input)?))
    }
}

#[proc_macro]
pub fn theorems(input: TokenStream) -> TokenStream {
    let Names(names) = parse_macro_input!(input as Names);
    let entries = names.iter().map(|n| {
        let m = format_ident!("meta_{}", n);
        quote! { (&self::#m::META, #n as fn() -> ::hypergeom::check::Check) }
    });
    quote! { ::std::vec![ #(#entries),* ] }.into()
}

// ---------------------------------------------------------------------------
// riemann_p!{ points = [0, 1, inf], upper = [0, 0, a], lower = [1-c, c-a-b, b] }
// ---------------------------------------------------------------------------
struct RiemannInput {
    points: Vec<Expr>,
    upper: Vec<Expr>,
    lower: Vec<Expr>,
}

fn bracketed_list(input: ParseStream, key: &str) -> syn::Result<Vec<Expr>> {
    let k: Ident = input.parse()?;
    if k != key {
        return Err(syn::Error::new(k.span(), format!("expected `{key}`")));
    }
    let _: Token![=] = input.parse()?;
    let content;
    syn::bracketed!(content in input);
    let items = Punctuated::<Expr, Token![,]>::parse_terminated(&content)?;
    Ok(items.into_iter().collect())
}

impl Parse for RiemannInput {
    fn parse(input: ParseStream) -> syn::Result<Self> {
        let points = bracketed_list(input, "points")?;
        let _: Option<Token![,]> = input.parse()?;
        let upper = bracketed_list(input, "upper")?;
        let _: Option<Token![,]> = input.parse()?;
        let lower = bracketed_list(input, "lower")?;
        let _: Option<Token![,]> = input.parse()?;
        Ok(RiemannInput {
            points,
            upper,
            lower,
        })
    }
}

#[proc_macro]
pub fn riemann_p(input: TokenStream) -> TokenStream {
    let RiemannInput {
        points,
        upper,
        lower,
    } = parse_macro_input!(input as RiemannInput);
    let err = |e: syn::Error| e.to_compile_error().into();
    if points.len() != 3 || upper.len() != 3 || lower.len() != 3 {
        return err(syn::Error::new(
            proc_macro2::Span::call_site(),
            "a Riemann P-symbol for 2F1 needs exactly 3 singular points and 2 exponent rows of length 3",
        ));
    }
    let pv: Vec<f64> = match points.iter().map(ceval).collect() {
        Ok(v) => v,
        Err(e) => return err(e),
    };
    let up: Vec<f64> = match upper.iter().map(ceval).collect() {
        Ok(v) => v,
        Err(e) => return err(e),
    };
    let lo: Vec<f64> = match lower.iter().map(ceval).collect() {
        Ok(v) => v,
        Err(e) => return err(e),
    };
    // The parameter extraction below assumes the standard coordinate (0, 1, ∞).
    if pv != [0.0, 1.0, f64::INFINITY] {
        return err(syn::Error::new(
            proc_macro2::Span::call_site(),
            "normal form needs points = [0, 1, inf] (in that order)",
        ));
    }
    if up.iter().chain(&lo).any(|x| !x.is_finite()) {
        return err(syn::Error::new(
            proc_macro2::Span::call_site(),
            "P-symbol exponents must be finite",
        ));
    }
    // --- Fuchs relation: sum of the six exponents must equal 1 -----------------
    let total: f64 = up.iter().chain(&lo).sum();
    if (total - 1.0).abs() > 1e-12 {
        return err(syn::Error::new(
            proc_macro2::Span::call_site(),
            format!(
                "Fuchs relation violated: exponents sum to {total:.17}, must be 1 \
                 (second order, three regular singular points). This P-symbol is not realisable."
            ),
        ));
    }
    // --- normal form check: upper exponents at 0 and 1 are 0 -------------------
    if up[0].abs() > 1e-14 || up[1].abs() > 1e-14 {
        return err(syn::Error::new(
            proc_macro2::Span::call_site(),
            "normal form expected: upper exponents at the first two points must be 0 \
             (use an exponent shift z^rho (1-z)^sigma first)",
        ));
    }
    let c = 1.0 - lo[0];
    let a = up[2];
    let b = lo[2];
    if (lo[1] - (c - a - b)).abs() > 1e-12 {
        return err(syn::Error::new(
            proc_macro2::Span::call_site(),
            format!(
                "inconsistent scheme: lower exponent at 1 is {:.17} but c-a-b = {:.17}",
                lo[1],
                c - a - b
            ),
        ));
    }
    let pts = pv.iter().map(|x| {
        if x.is_infinite() {
            quote! { f64::INFINITY }
        } else if x.is_nan() {
            quote! { f64::NAN }
        } else {
            quote! { #x }
        }
    });
    let ups = up.iter().map(|x| quote! { #x });
    let los = lo.iter().map(|x| quote! { #x });
    quote! {
        ::hypergeom::riemann::RiemannScheme {
            points: [#(#pts),*],
            upper: [#(#ups),*],
            lower: [#(#los),*],
            a: #a, b: #b, c: #c,
            fuchs_sum: #total,
        }
    }
    .into()
}

// ---------------------------------------------------------------------------
// pfq![a1, a2 ; b1 ; ]  – compile-time structure of a pFq
// ---------------------------------------------------------------------------
struct PfqInput {
    a: Vec<Expr>,
    b: Vec<Expr>,
}
impl Parse for PfqInput {
    fn parse(input: ParseStream) -> syn::Result<Self> {
        let a = Punctuated::<Expr, Token![,]>::parse_separated_nonempty(input)?;
        let _: Token![;] = input.parse()?;
        let b = if input.peek(Token![;]) {
            Punctuated::<Expr, Token![,]>::new()
        } else {
            Punctuated::<Expr, Token![,]>::parse_separated_nonempty(input)?
        };
        let _: Token![;] = input.parse()?;
        Ok(PfqInput {
            a: a.into_iter().collect(),
            b: b.into_iter().collect(),
        })
    }
}

// A runtime parameter may be complex, but an arithmetic constant must be finite.
fn finite_literal(e: &Expr) -> syn::Result<Option<f64>> {
    if matches!(e, Expr::Unary(u) if matches!(u.op, syn::UnOp::Not(_))) {
        return Err(syn::Error::new_spanned(e, "`!` is not arithmetic negation"));
    }
    match ceval(e) {
        Ok(value) if value.is_finite() => Ok(Some(value)),
        Ok(_) => Err(syn::Error::new_spanned(e, "parameter must be finite")),
        Err(_) => Ok(None),
    }
}

fn nonpositive_integer(value: f64, e: &Expr) -> syn::Result<Option<usize>> {
    if value > 0.0 || value.fract() != 0.0 {
        return Ok(None);
    }
    // Beyond 2^53, f64 cannot distinguish adjacent integer degrees.
    if -value > (1u64 << 53) as f64 || -value >= usize::MAX as f64 {
        return Err(syn::Error::new_spanned(
            e,
            "integer parameter is too large to classify exactly",
        ));
    }
    Ok(Some((-value) as usize))
}

#[proc_macro]
pub fn pfq(input: TokenStream) -> TokenStream {
    let PfqInput { a, b } = parse_macro_input!(input as PfqInput);
    let av: Vec<Option<f64>> = match a.iter().map(finite_literal).collect() {
        Ok(v) => v,
        Err(e) => return e.to_compile_error().into(),
    };
    let bv: Vec<Option<f64>> = match b.iter().map(finite_literal).collect() {
        Ok(v) => v,
        Err(e) => return e.to_compile_error().into(),
    };
    let (p, q) = (a.len(), b.len());
    let mut degree: Option<usize> = None;
    for (e, v) in a.iter().zip(&av) {
        if let Some(v) = v {
            match nonpositive_integer(*v, e) {
                Ok(Some(d)) => degree = Some(degree.map_or(d, |old| old.min(d))),
                Ok(None) => (),
                Err(err) => return err.to_compile_error().into(),
            }
        }
    }
    if p > q + 1 && degree.is_none() {
        return syn::Error::new(
            proc_macro2::Span::call_site(),
            format!(
                "p={p} > q+1={}: the series diverges for every z != 0 unless it terminates",
                q + 1
            ),
        )
        .to_compile_error()
        .into();
    }
    for (e, v) in b.iter().zip(&bv) {
        if let Some(v) = v {
            match nonpositive_integer(*v, e) {
                Ok(Some(pole)) if degree.is_none_or(|d| d > pole) => {
                    return syn::Error::new_spanned(
                        e,
                        "denominator parameter is a non-positive integer: pole before termination",
                    )
                    .to_compile_error()
                    .into();
                }
                Ok(_) => (),
                Err(err) => return err.to_compile_error().into(),
            }
        }
    }
    // Folding rational constants avoids Rust integer division (`7/10` would be 0).
    // Nonconstant expressions are evaluated by Rust at runtime in their own types.
    let folded = |(e, v): (&Expr, &Option<f64>)| -> proc_macro2::TokenStream {
        match v {
            Some(v) => {
                let lit = proc_macro2::Literal::f64_unsuffixed(*v);
                quote! { ::hypergeom::cx::IntoC::into_c(#lit) }
            }
            None => quote! { ::hypergeom::cx::IntoC::into_c(#e) },
        }
    };
    let aa = a.iter().zip(&av).map(folded);
    let bb = b.iter().zip(&bv).map(folded);
    let deg = match degree {
        Some(d) => quote! { ::core::option::Option::Some(#d) },
        None => quote! { ::core::option::Option::None },
    };
    let radius = if degree.is_some() || p <= q {
        quote! { f64::INFINITY }
    } else if p == q + 1 {
        quote! { 1.0 }
    } else {
        quote! { 0.0 }
    };
    if av.iter().chain(&bv).all(Option::is_some) {
        quote! {
            ::hypergeom::series::Pfq {
                a: ::std::vec![ #(#aa),* ],
                b: ::std::vec![ #(#bb),* ],
                degree_hint: #deg,
                radius_hint: #radius,
            }
        }
    } else {
        // When parameters are dynamic, infer the hints from their *runtime* values.
        quote! { ::hypergeom::series::Pfq::new(&[ #(#aa),* ], &[ #(#bb),* ]) }
    }
    .into()
}

// ---------------------------------------------------------------------------
// lie3! { xy = [a,b,c], yz = [...], zx = [...] }
// Antisymmetry is built in; checking the (x,y,z) Jacobiator suffices in 3D.
// ---------------------------------------------------------------------------
struct Lie3Input {
    xy: [i32; 3],
    yz: [i32; 3],
    zx: [i32; 3],
}

fn signed_i32(e: &Expr) -> syn::Result<i32> {
    let value = match e {
        Expr::Lit(l) => match &l.lit {
            Lit::Int(i) => i.base10_parse::<i64>()?,
            _ => {
                return Err(syn::Error::new_spanned(
                    e,
                    "expected an integer coefficient",
                ));
            }
        },
        Expr::Unary(u) if matches!(u.op, syn::UnOp::Neg(_)) => {
            let Expr::Lit(l) = u.expr.as_ref() else {
                return Err(syn::Error::new_spanned(
                    e,
                    "expected an integer coefficient",
                ));
            };
            let Lit::Int(i) = &l.lit else {
                return Err(syn::Error::new_spanned(
                    e,
                    "expected an integer coefficient",
                ));
            };
            -i.base10_parse::<i64>()?
        }
        _ => {
            return Err(syn::Error::new_spanned(
                e,
                "expected an integer coefficient",
            ));
        }
    };
    i32::try_from(value).map_err(|_| syn::Error::new_spanned(e, "coefficient exceeds i32"))
}

fn lie_row(input: ParseStream, key: &str) -> syn::Result<[i32; 3]> {
    let ident: Ident = input.parse()?;
    if ident != key {
        return Err(syn::Error::new(ident.span(), format!("expected `{key}`")));
    }
    let _: Token![=] = input.parse()?;
    let arr: syn::ExprArray = input.parse()?;
    if arr.elems.len() != 3 {
        return Err(syn::Error::new_spanned(
            arr,
            "expected exactly three coefficients",
        ));
    }
    let values: Vec<i32> = arr
        .elems
        .iter()
        .map(signed_i32)
        .collect::<syn::Result<_>>()?;
    Ok([values[0], values[1], values[2]])
}

impl Parse for Lie3Input {
    fn parse(input: ParseStream) -> syn::Result<Self> {
        let xy = lie_row(input, "xy")?;
        let _: Token![,] = input.parse()?;
        let yz = lie_row(input, "yz")?;
        let _: Token![,] = input.parse()?;
        let zx = lie_row(input, "zx")?;
        let _: Option<Token![,]> = input.parse()?;
        Ok(Self { xy, yz, zx })
    }
}

fn jacobiator(b: &Lie3Input) -> [i128; 3] {
    let (xy, yz, zx) = (&b.xy, &b.yz, &b.zx);
    std::array::from_fn(|i| {
        (yz[1] as i128 - zx[0] as i128) * xy[i] as i128
            + (zx[2] as i128 - xy[1] as i128) * yz[i] as i128
            + (xy[0] as i128 - yz[2] as i128) * zx[i] as i128
    })
}

#[proc_macro]
pub fn lie3(input: TokenStream) -> TokenStream {
    let b = parse_macro_input!(input as Lie3Input);
    let j = jacobiator(&b);
    if j != [0; 3] {
        return syn::Error::new(
            proc_macro2::Span::call_site(),
            format!("Jacobi identity violated: [x,[y,z]] + [y,[z,x]] + [z,[x,y]] = {j:?}"),
        )
        .to_compile_error()
        .into();
    }
    let (xy, yz, zx) = (b.xy, b.yz, b.zx);
    quote! {
        ::hypergeom::algebra::Lie3 {
            xy: [#(#xy),*], yz: [#(#yz),*], zx: [#(#zx),*],
        }
    }
    .into()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constant_evaluator_rejects_bitwise_not_and_division_by_zero() {
        let not: Expr = syn::parse_str("!1").unwrap();
        assert!(ceval(&not).is_err());
        assert!(finite_literal(&not).is_err());
        let div: Expr = syn::parse_str("1/0").unwrap();
        assert!(finite_literal(&div).is_err());
        let rational: Expr = syn::parse_str("7/10").unwrap();
        assert_eq!(finite_literal(&rational).unwrap(), Some(0.7));
    }

    #[test]
    fn jacobi_check_detects_non_lie_brackets() {
        let quaternion = Lie3Input {
            xy: [0, 0, 2],
            yz: [2, 0, 0],
            zx: [0, 2, 0],
        };
        assert_eq!(jacobiator(&quaternion), [0, 0, 0]);
        let invalid = Lie3Input {
            xy: [1, 0, 0],
            yz: [0, 1, 0],
            zx: [0, 0, 0],
        };
        assert_ne!(jacobiator(&invalid), [0, 0, 0]);
    }
}
