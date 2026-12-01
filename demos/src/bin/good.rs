// Accepted macros and finite algebraic structures; numerical checks are not proofs.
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
    // Compile-time folding makes 7/10 a real rational constant rather than integer division;
    // the resulting finite sum can be compared with Chu–Vandermonde.
    let g = hypergeom::pfq![-4, 7/10; 13/10;];
    let lhs = g.eval_at_one_auto().value;
    let rhs = hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(0.6), 4)
        / hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(1.3), 4);
    println!("  2F1(-4,0.7;1.3;1) = {lhs} vs (c-b)_4/(c)_4 = {}", rhs.re);

    // P-symbol at 0,1,∞ with exponent sum 1; the macro derives (a,b,c)
    // from the two rows after checking the Fuchs relation.
    let s = hypergeom::riemann_p! {
        points = [0, 1, inf],
        upper  = [0,   0,   7/24],
        lower  = [1/2, 1/4, -1/24],
    };
    println!("{}", s.show());
    println!("Fuchs sum = {:.16} (must be 1)", s.fuchs_sum);
    let (a, b, c) = s.gauss_parameters().expect("normal P-symbol");
    println!("Gauss params (a,b,c) = ({a}, {b}, {c})");
    println!(
        "2F1(a,b;c;0.3) = {:?}",
        hypergeom::gauss::f2f1(a, b, c, hypergeom::cx::cr(0.3))
    );

    let safe = hypergeom::pfq![-2; -2;]; // pole is beyond the terminating degree
    assert_eq!(safe.degree_hint, Some(2));
    assert!(safe.radius_hint.is_infinite());
    println!(
        "  1F1(-2;-2;1) (terminated) = {}",
        safe.eval(hypergeom::cx::cr(1.0)).value
    );

    let lie = hypergeom::lie3! {
        xy = [0, 0, 2], yz = [2, 0, 0], zx = [0, 2, 0]
    };
    println!("complex quaternion Lie bracket: {lie:?}");

    const NODE: hypergeom::geometry::MonomialIdeal2<1> = hypergeom::monomial_ideal2!([1, 1]);
    assert_eq!(NODE.hilbert_numerator(), vec![1, 0, -1]);
    println!(
        "K[x,y]/(xy): h₀..h₄ = {:?}",
        (0..5)
            .map(|d| NODE.hilbert_coefficient(d).unwrap())
            .collect::<Vec<_>>()
    );

    let sp = hypergeom::symplectic::Symplectic4::new(5).unwrap();
    let shear = sp.transvection([1, 2, 0, 1], 3);
    assert!(sp.preserves_form(shear));
    println!(
        "symplectic shear over F₅ has determinant {}",
        sp.determinant(shear)
    );
}
