//! Procedural macros that turn *mathematical structure* into Rust types.
//!
//! * `#[theorem(...)]`  – attaches a statement + tolerance to a numerical experiment and
//!   synthesises a `#[test]` that certifies it, plus a compile-time metadata record.
//! * `theorems!(f, g, ...)` – builds the registry of certified theorems.
//! * `riemann_p!{...}` – a Riemann P-symbol. The **Fuchs relation** (sum of all exponents
//!   equals 1 for a second-order equation with three regular singular points) is checked
//!   *at compile time*; the Gauss parameters (a, b, c) are *derived* at compile time.
//! * `pfq![a..; b..; ]` – generalised hypergeometric series; the macro computes p, q, the
//!   convergence class and the termination degree of a terminating series at compile time.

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
            syn::UnOp::Not(_) => Ok(-ceval(&u.expr)?),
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
    let (mut id, mut title, mut statement) = (String::new(), String::new(), String::new());
    let mut tol: f64 = 1e-11;
    for m in args {
        if let Meta::NameValue(nv) = m {
            let key = nv
                .path
                .get_ident()
                .map(|i| i.to_string())
                .unwrap_or_default();
            match (key.as_str(), &nv.value) {
                ("id", Expr::Lit(l)) => {
                    if let Lit::Str(s) = &l.lit {
                        id = s.value()
                    }
                }
                ("title", Expr::Lit(l)) => {
                    if let Lit::Str(s) = &l.lit {
                        title = s.value()
                    }
                }
                ("statement", Expr::Lit(l)) => {
                    if let Lit::Str(s) = &l.lit {
                        statement = s.value()
                    }
                }
                ("tol", Expr::Lit(l)) => {
                    if let Lit::Float(s) = &l.lit {
                        tol = s.base10_parse().unwrap_or(tol)
                    }
                }
                _ => {}
            }
        }
    }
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
                r.max_err <= #tol,
                "{} failed: max relative error {:.3e} > {:.1e}\n{}",
                #id, r.max_err, #tol, r.detail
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
    // --- Fuchs relation: sum of the six exponents must equal 1 -----------------
    let total: f64 = up.iter().chain(lo.iter()).filter(|x| x.is_finite()).sum();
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

#[proc_macro]
pub fn pfq(input: TokenStream) -> TokenStream {
    let PfqInput { a, b } = parse_macro_input!(input as PfqInput);
    let (p, q) = (a.len(), b.len());
    // termination degree, when a numerator parameter is a non-positive integer literal
    let mut degree: Option<i64> = None;
    for e in &a {
        if let Ok(v) = ceval(e)
            && v <= 0.0
            && (v - v.round()).abs() < 1e-14
            && let Some(d) = degree.take().or(Some(-v as i64))
        {
            degree = Some(d.min(-v as i64));
        }
    }
    let terminating = degree.is_some();
    if p > q + 1 && !terminating {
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
    for e in &b {
        if let Ok(v) = ceval(e)
            && v <= 0.0
            && (v - v.round()).abs() < 1e-14
            && !terminating
        {
            return syn::Error::new_spanned(
                e,
                "denominator parameter is a non-positive integer: pole",
            )
            .to_compile_error()
            .into();
        }
    }
    // Fold every parameter with the compile-time evaluator. Emitting the source
    // expression verbatim would let Rust's *integer* division turn `7/10` into 0 —
    // a real bug caught by the demo in demos/src/bin/chuv.rs.
    let folded = |e: &Expr| -> proc_macro2::TokenStream {
        match ceval(e) {
            Ok(v) => {
                let lit = proc_macro2::Literal::f64_unsuffixed(v);
                quote! { ::hypergeom::cx::IntoC::into_c(#lit) }
            }
            Err(_) => quote! { ::hypergeom::cx::IntoC::into_c(#e) },
        }
    };
    let aa = a.iter().map(folded);
    let bb = b.iter().map(folded);
    let deg = match degree {
        Some(d) => quote! { ::core::option::Option::Some(#d as usize) },
        None => quote! { ::core::option::Option::None },
    };
    let radius = if p <= q {
        quote! { f64::INFINITY }
    } else if p == q + 1 {
        quote! { 1.0 }
    } else {
        quote! { 0.0 }
    };
    quote! {
        ::hypergeom::series::Pfq {
            a: ::std::vec![ #(#aa),* ],
            b: ::std::vec![ #(#bb),* ],
            degree_hint: #deg,
            radius_hint: #radius,
        }
    }
    .into()
}
