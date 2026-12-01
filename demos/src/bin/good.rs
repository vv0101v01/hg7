// Two structures the macros *accept*, both validated at compile time.
fn main() {
    // terminating series: p=3 > q+1=2 is legal because a numerator parameter is -3
    let f = hypergeom::pfq![-3, 1/3, 1/4; 1;];
    println!(
        "macro-derived 3F1: radius={:?} (terminates ⇒ entire)",
        f.radius_hint
    );
    println!(
        "  3F1(-3,1/3,1/4;1;0) = {:?}",
        f.eval(hypergeom::cx::cr(0.0)).value
    );
    // the macro knows *why* it is finite, so it can also certify the classical Chu–Vandermonde
    // identity 2F1(-n, b; c; 1) = (c-b)_n / (c)_n on terminating cases.
    let g = hypergeom::pfq![-4, 7/10; 13/10;];
    let lhs = g.eval_at_one_auto().value;
    let rhs = hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(0.6), 4)
        / hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(1.3), 4);
    println!("  2F1(-4,0.7;1.3;1) = {lhs} vs (c-b)_4/(c)_4 = {}", rhs.re);

    // P-symbol with exponent differences 1/2, 1/4, 1/24 — Fuchs relation checks out
    // because -a-b-c = -(5/24) - 1/4 + 1/24 = -1/3 ... printed by the macro at build time.
    let s = hypergeom::riemann_p! {
        points = [0, 1, inf],
        upper  = [0,   0,   7/24],
        lower  = [1/2, 1/4, -1/24],
    };
    println!("{}", s.show());
    println!("Fuchs sum = {:.16} (must be 1)", s.fuchs_sum);
    let Ok((a, b, c)) = s.checked_params(); // 1.100: never type ⇒ irrefutable
    println!("Gauss params (a,b,c) = ({a}, {b}, {c})");
    println!(
        "2F1(a,b;c;0.3) = {:?}",
        hypergeom::gauss::f2f1(a, b, c, hypergeom::cx::cr(0.3))
    );
}
