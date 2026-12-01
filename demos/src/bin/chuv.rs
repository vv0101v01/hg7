// Chu–Vandermonde holds for either b; the old demo's "counterexample" was a typo.
fn main() {
    let small_b = hypergeom::pfq![-4, 1/10; 13/10;];
    let large_b = hypergeom::pfq![-4, 7/10; 13/10;];
    for (b, f) in [(0.1, small_b), (0.7, large_b)] {
        let lhs = f.eval_at_one_auto().value.re;
        let rhs = hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(1.3 - b), 4).re
            / hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(1.3), 4).re;
        assert!((lhs - rhs).abs() < 1e-12);
        println!("2F1(-4,{b};1.3;1) = {lhs:.15}; (1.3−b)_4/(1.3)_4 = {rhs:.15}");
    }
}
